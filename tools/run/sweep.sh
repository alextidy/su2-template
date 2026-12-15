#!/usr/bin/env bash
# =====================================================================================
# sweep.sh -- run a sequence of SU2 cases that differ in one or more parameters, each through
# tools/run/run.sh (so every point is a normal run folder sim/<prefix>_<NAME><value>/).
#
# Built from run.sh as the project rule requires; copy this script for other studies
# (mesh-convergence series, multi-parameter grids, adaptive steps...).
#
# Usage
#   tools/run/sweep.sh <prefix> --var NAME=v1,v2,... [--var NAME2=...] [options]
#                      [run.sh options and KEY=VALUE overrides...]
#
#   <prefix>          run names are <prefix>_<NAME><value>[_<NAME2><value2>] (characters other
#                     than letters, digits and . _ + - are dropped from the value).
#   --var NAME=LIST   values of one sweep variable, comma-separated. Several --var with the
#                     same number of values are swept together (zip), not as a grid.
#                     NAME is used in two ways:
#                       - written as {NAME} inside any KEY=VALUE override, it is replaced by the
#                         point's value, e.g.  --var P=110000,115000 "MARKER_OUTLET=( Outlet, {P} )"
#                       - if no override uses {NAME}, NAME must be a config option and is set
#                         directly, e.g.  --var AOA=0,2,4,6
#   --chain           restart each point from the previous successful point
#                     (run.sh --restart-from), the usual way to march along a polar or a
#                     compressor speedline. The first point uses --restart-from if given.
#   --stop-on-fail    stop the sweep at the first point that does not exit 0 (default: go on;
#                     with --chain the next point restarts from the last successful one).
#   --monitor [MIN]   run each point with run.sh --monitor MIN: text reports every MIN minutes
#                     and on alerts (for an agent watching the sweep), one point after the other.
#   --background      run the whole sweep detached (nohup); its own log is
#                     sim/<prefix>.sweep.log (one line per point).
#   --dry-run         write every point's config.cfg and print the commands; run nothing.
#   all other arguments (--mesh, --cfg, --np, --threads, --set-file, --restart-from, --force,
#   KEY=VALUE, ZONE.cfg:KEY=VALUE ...) are passed to run.sh for every point.
#
# Examples
#   # angle-of-attack polar, each point started from the previous one
#   tools/run/sweep.sh wing_rans --var AOA=0,2,4,6 --chain --mesh mesh/wing.cgns --np 8 ITER=3000
#   # compressor speedline: outlet static pressure raised point by point
#   tools/run/sweep.sh rotor_sl --var P=100000,105000,110000,115000 --chain --stop-on-fail \
#       --mesh mesh/rotor.cgns --np 8 "MARKER_OUTLET=( Outlet, {P} )"
#
# Output: one line per point on stdout (and in sim/<prefix>.sweep.log with --background):
#   point i/n <run>: exit <rc> after <s> s  [restart from <run>]
# Post-process the series with the class scripts in tools/postprocess/ (polar, speedline).
# =====================================================================================
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)
RUN_SH="$SCRIPT_DIR/run.sh"

die()  { echo "sweep.sh: error: $*" >&2; exit 1; }
usage() { sed -n '2,/^# =====/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//; /^=====/d'; }

PREFIX=""; VARS=(); CHAIN=0; STOP=0; MONITOR=""; BG=0; DRY=0; RESTART0=""; PASS=()
[ $# -eq 0 ] && { usage; exit 1; }
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --var) [[ "$2" =~ ^[A-Za-z_][A-Za-z0-9_]*=[^=[:space:](){}]+$ ]] \
                   || { echo "sweep.sh: --var '$2': expected NAME=v1,v2,... (NAME an identifier; values without spaces, braces or parentheses -- put those in an override using {NAME})" >&2; exit 2; }
               VARS+=("$2"); shift 2 ;;
        --chain) CHAIN=1; shift ;;
        --stop-on-fail) STOP=1; shift ;;
        --monitor)
            if [[ "${2:-}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then MONITOR=$2; shift 2; else MONITOR=5; shift; fi ;;
        --background) BG=1; shift ;;
        --dry-run) DRY=1; PASS+=("--dry-run"); shift ;;
        --restart-from) RESTART0=$2; shift 2 ;;
        --mesh|--cfg|--set-file|--np|--threads|--su2|--wait-mem|--post) PASS+=("$1" "$2"); shift 2 ;;
        --force) PASS+=("$1"); shift ;;
        --attach|--background-run) die "$1 is not supported in a sweep" ;;
        --*) die "unknown option $1 (see --help)" ;;
        *=*) PASS+=("$1"); shift ;;
        *) [ -z "$PREFIX" ] && PREFIX=$1 || die "unexpected argument '$1'"; shift ;;
    esac
done
[ -n "$PREFIX" ] || die "no prefix given"
[ ${#VARS[@]} -gt 0 ] || die "no --var given"

# ---- parse the variables (names, value lists; all lists the same length)
NAMES=(); declare -A VALS
N=-1
for v in "${VARS[@]}"; do
    name=${v%%=*}; list=${v#*=}
    [[ "$name" =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]] || die "bad variable name '$name'"
    IFS=',' read -r -a arr <<< "$list"
    [ $N -lt 0 ] && N=${#arr[@]}
    [ ${#arr[@]} -eq $N ] || die "--var $name has ${#arr[@]} values, the others $N"
    NAMES+=("$name"); VALS[$name]=$list
done

if [ $BG -eq 1 ]; then
    LOG="$PROJECT_ROOT/sim/$PREFIX.sweep.log"
    cmd=("$0" "$PREFIX")
    for v in "${VARS[@]}"; do cmd+=(--var "$v"); done
    [ $CHAIN -eq 1 ] && cmd+=(--chain)
    [ $STOP -eq 1 ] && cmd+=(--stop-on-fail)
    [ -n "$RESTART0" ] && cmd+=(--restart-from "$RESTART0")
    cmd+=("${PASS[@]+"${PASS[@]}"}")
    nohup "${cmd[@]}" > "$LOG" 2>&1 &
    echo "sweep.sh: started in background, PID $! -- log: sim/$PREFIX.sweep.log"
    exit 0
fi

value_of() { local name=$1 i=$2; IFS=',' read -r -a arr <<< "${VALS[$name]}"; echo "${arr[$i]}"; }
clean() { echo "$1" | tr -cd 'A-Za-z0-9._+-'; }

PREV="$RESTART0"; FAILED=0
for ((i = 0; i < N; i++)); do
    run="$PREFIX"; overrides=(); used=()
    for name in "${NAMES[@]}"; do
        val=$(value_of "$name" "$i")
        run+="_${name}$(clean "$val")"
    done
    for a in "${PASS[@]+"${PASS[@]}"}"; do
        b=$a
        for name in "${NAMES[@]}"; do
            if [[ "$b" == *"{$name}"* ]]; then
                b=${b//\{$name\}/$(value_of "$name" "$i")}
                used+=("$name")
            fi
        done
        overrides+=("$b")
    done
    for name in "${NAMES[@]}"; do
        if ! printf '%s\n' "${used[@]+"${used[@]}"}" | grep -qx "$name"; then
            overrides+=("$name=$(value_of "$name" "$i")")
        fi
    done
    extra=()
    if [ $CHAIN -eq 1 ] && [ -n "$PREV" ]; then extra+=(--restart-from "$PREV"); fi
    if [ $CHAIN -eq 0 ] && [ -n "$RESTART0" ]; then extra+=(--restart-from "$RESTART0"); fi
    [ -n "$MONITOR" ] && extra+=(--monitor "$MONITOR")

    t0=$SECONDS; rc=0
    echo "sweep.sh: $(date +%T) point $((i + 1))/$N $run ${extra[*]+${extra[*]}}"
    if [ -n "$MONITOR" ] || [ $DRY -eq 1 ]; then
        "$RUN_SH" "$run" "${overrides[@]}" "${extra[@]+"${extra[@]}"}" || rc=$?
    else
        "$RUN_SH" "$run" "${overrides[@]}" "${extra[@]+"${extra[@]}"}" > /dev/null || rc=$?
    fi
    echo "sweep.sh: point $((i + 1))/$N $run: exit $rc after $((SECONDS - t0)) s"
    if [ $rc -eq 0 ]; then
        [ $DRY -eq 1 ] || PREV=$run
    else
        FAILED=$((FAILED + 1))
        [ $STOP -eq 1 ] && { echo "sweep.sh: stopping (--stop-on-fail)"; exit $rc; }
    fi
done
echo "sweep.sh: done, $N point(s), $FAILED failed"
[ $FAILED -eq 0 ]
