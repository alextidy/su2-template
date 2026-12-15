#!/usr/bin/env bash
# =====================================================================================
# run.sh -- set up and run ONE SU2 case under sim/<run_name>/.
#
# This is the root orchestration script of the project. Every other orchestration script
# (sweeps, queues, restarts, mesh-convergence studies...) should be built starting from a
# copy of this one, or call it, so that every run is created the same way:
#
#   sim/<run_name>/config.cfg   the config actually run (base cfg + overrides + header)
#   sim/<run_name>/su2.log      SU2's screen output
#   sim/<run_name>/...          SU2's own outputs (history.csv, restart_flow.dat, flow.vtu...)
#
# Nothing else is written into the run folder: the mesh stays in mesh/ and is referenced by
# a relative path; restarts read the source run's restart file in place.
#
# Usage
#   tools/run/run.sh <run_name> --mesh <mesh file> [options] [KEY=VALUE ...]
#
#   <run_name>              folder name under sim/. Name it after the settings that define
#                           the run, e.g. euler_M0.8_A2_b30w6 (see docs/README.md).
#   --mesh FILE             mesh file, normally mesh/<name>.su2|.cgns. MESH_FILENAME is set to
#                           its path relative to the run folder, MESH_FORMAT from the extension.
#   --cfg FILE              base config (default sim/template/base_config.cfg). Any other run's
#                           config.cfg may be used to clone that run.
#   KEY=VALUE               config overrides, applied in order (e.g. MACH_NUMBER=0.8
#                           "MARKER_FAR=( farfield )"). A KEY already set in the cfg is replaced
#                           in place; a new KEY is appended.
#   ZONE.cfg:KEY=VALUE      override in one zone config of a multizone case (see below).
#   --zone-mesh ZONE.cfg=FILE   mesh of one zone (multizone with MULTIZONE_MESH= NO): sets
#                           MESH_FILENAME (relative to the run folder) and MESH_FORMAT there.
#   --set-file FILE         read further KEY=VALUE overrides from FILE (one per line, # comments)
#   --restart-from RUN      restart from sim/RUN/restart_flow.dat (RESTART_SOL=YES,
#                           SOLUTION_FILENAME pointing into that run).
#   --np N                  MPI ranks (default 1). N > 1 runs "$MPIRUN -np N $SU2_CFD".
#   --threads T             OpenMP threads per rank, passed as "SU2_CFD -t T" (default 1).
#   --su2 PATH              SU2_CFD executable (default: $SU2_CFD, else the build's
#                           $SU2_RUN/SU2_CFD, else SU2_CFD on PATH).
#   --build NAME            SU2 build to use: sources $SU2_BUILDS_DIR/NAME.env (SU2_RUN,
#                           SU2_HOME, SU2_EXTRA_LD, MPIRUN, MPIRUN_ARGS, SU2_BUILD_NOTE). Default
#                           NAME: $SU2_BUILD, else "default" if default.env exists. Builds are
#                           kept outside the project (SU2_BUILDS_DIR, below). The build name and
#                           note are recorded in su2.log (read by the report) and a non-default
#                           build in docs/HISTORY.md.
#   --mem-floor MB          memory guard: stop SU2 cleanly (SIGTERM: output and restart written)
#                           if MemAvailable stays below MB for 30 s (default 300; 0 = off).
#   --ilu-swap MB           ILU fallback: while LINEAR_SOLVER_PREC= ILU, if swap in use grows
#                           by more than MB since the start, stop SU2, set LU_SGS (no factorised
#                           Jacobian copy, ~15-25 % less memory) and start again, once
#                           (default 2500; 0 = off). Both write to sim/<run>/memguard.log.
#   --wait-mem GB           wait until MemAvailable >= GB before starting (shared machines).
#   --background            detach (setsid nohup); prints the PID. Follow with
#                           tools/diagnostics/resids.py sim/<run_name> --follow
#   --monitor [MIN]         start detached (as --background), then stay in the foreground and
#                           print a text diagnostic report every MIN minutes (default 5): state,
#                           progress / rate / ETA, residual levels and trends, convergence
#                           criterion, monitored quantities, CFL, linear solver, memory. A new
#                           ALERT (divergence, NaN, stall, CFL collapse, log errors, crash, hang,
#                           low memory) is printed at once. Exits when SU2 ends (0 finished,
#                           1 failed/stopped). Every report is also appended to
#                           sim/<run_name>/monitor.log. Made for an agent (Claude Code): run it
#                           as a Monitor / background command, each report arrives as an event.
#                           Stopping the monitor does NOT stop SU2.
#   --attach                do not start anything: monitor the existing sim/<run_name> (use with
#                           --monitor [MIN]; without it, prints one report and exits). Use it to
#                           re-arm a monitor that timed out, or to watch a run started earlier.
#   History: when SU2 ends, an entry (changes on the command line, broad result) is appended to
#   docs/HISTORY.md by tools/diagnostics/resids.py --history. Edit its result afterwards.
#   --post "CMD"            run CMD after SU2 finishes (RUN_DIR, PROJECT_ROOT exported).
#   --force                 reuse an existing run folder (its config.cfg and su2.log are
#                           overwritten; other outputs are kept until SU2 overwrites them).
#   --dry-run               write sim/<run_name>/config.cfg and print the command; do not run.
#   -h | --help             this text.
#
# Multizone cases (turbomachinery stages, CHT, ...)
#   When the base config has an active CONFIG_LIST= ( zone_1.cfg, zone_2.cfg ... ), the zone
#   configs it lists (paths relative to the base config) are copied into the run folder next to
#   config.cfg, and ZONE.cfg:KEY=VALUE overrides are applied to them. --mesh and plain
#   KEY=VALUE overrides go to the master config.
#
# Examples
#   tools/run/run.sh euler_coarse --mesh mesh/wing_ext_base30_wall5_nobl.cgns --np 4 \
#       SOLVER=EULER MACH_NUMBER=0.8 AOA=2 ITER=500
#   tools/run/run.sh euler_coarse_cont --cfg sim/euler_coarse/config.cfg \
#       --mesh mesh/wing_ext_base30_wall5_nobl.cgns --restart-from euler_coarse ITER=2000
#   tools/run/run.sh rans_fine --mesh mesh/wing_ext_base45_wall6_bl20.cgns --np 8 --monitor 10
#   tools/run/run.sh rans_fine --attach --monitor 10
#
# Environment (override in the shell or in the ENVIRONMENT block below)
#   SU2_CFD, SU2_RUN, SU2_HOME, MPIRUN, MPIRUN_ARGS (extra mpirun flags), SU2_VENV (python
#   venv activated if it exists), SU2_EXTRA_LD (extra LD_LIBRARY_PATH entries), SU2_BUILD
#   (default --build), SU2_BUILDS_DIR (folder of the build files NAME.env; default
#   ~/dev/SU2/builds). A build file overrides these.
# =====================================================================================
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/../.." && pwd)

# ----------------------------------------------------------------------- ENVIRONMENT --
# Machine-specific defaults. Edit here (or export before calling) for another machine.
: "${SU2_HOME:=$HOME/dev/SU2/src/SU2}"
: "${SU2_RUN:=$HOME/dev/SU2/mpp/install/bin}"
: "${SU2_VENV:=$HOME/dev/SU2/.venv}"
: "${MPIRUN:=$( [ -x /opt/openmpi/bin/mpirun ] && echo /opt/openmpi/bin/mpirun || echo mpirun )}"
: "${SU2_EXTRA_LD:=/opt/openmpi/lib:$HOME/dev/SU2/mpp/build/subprojects/Mutationpp}"
# Open MPI: pass the library paths to every rank (needed by builds outside the system paths)
: "${MPIRUN_ARGS:=-x LD_LIBRARY_PATH -x MPP_DATA_DIRECTORY -x OMP_NUM_THREADS -x PATH}"
: "${SU2_BUILD_NOTE:=}"
# SU2 builds (NAME.env files) live outside the project, shared by all projects.
: "${SU2_BUILDS_DIR:=$HOME/dev/SU2/builds}"

load_build() {   # --build NAME: $SU2_BUILDS_DIR/NAME.env overrides the defaults above
    local f="$SU2_BUILDS_DIR/${BUILD}.env"
    if [ -z "$BUILD" ]; then
        [ -f "$SU2_BUILDS_DIR/default.env" ] && BUILD=default || return 0
        f="$SU2_BUILDS_DIR/default.env"
    fi
    [ -f "$f" ] || die "--build $BUILD: $f not found (SU2_BUILDS_DIR=$SU2_BUILDS_DIR; builds: $(ls "$SU2_BUILDS_DIR" 2>/dev/null | sed -n 's/\.env$//p' | tr '\n' ' '))"
    # shellcheck disable=SC1090
    source "$f"
}

setup_env() {
    load_build
    # Same as the interactive `setSU2` setup (aliases do not expand in scripts).
    if [ -f "$SU2_VENV/bin/activate" ]; then
        # shellcheck disable=SC1091
        set +u; source "$SU2_VENV/bin/activate"; set -u
    fi
    export SU2_RUN SU2_HOME
    export PATH="$PATH:$SU2_RUN"
    export PYTHONPATH="${PYTHONPATH:-}:$SU2_RUN"
    export MPP_DATA_DIRECTORY="$SU2_HOME/subprojects/Mutationpp/data"
    export LD_LIBRARY_PATH="$SU2_EXTRA_LD:${LD_LIBRARY_PATH:-}"
    export OMP_NUM_THREADS="$THREADS"
}

# -------------------------------------------------------------------------- HELPERS --
die()  { echo "run.sh: error: $*" >&2; exit 1; }
info() { echo "run.sh: $*"; }
usage() { sed -n '2,/^# =====/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//; /^=====/d'; }

relpath() { python3 -c 'import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))' "$1" "$2"; }

mem_available_gb() { awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo; }

# set_cfg FILE KEY VALUE: replace the active "KEY= ..." line (not a % comment), else append.
set_cfg() {
    local file=$1 key=$2 value=$3
    python3 - "$file" "$key" "$value" <<'PY'
import re, sys
path, key, value = sys.argv[1:]
lines = open(path).read().splitlines()
pat = re.compile(r"^\s*" + re.escape(key) + r"\s*=")
hits = [i for i, l in enumerate(lines) if pat.match(l)]
new = f"{key}= {value}"
if hits:
    lines[hits[0]] = new
    for i in reversed(hits[1:]):        # SU2 refuses duplicated options
        del lines[i]
else:
    lines += ["", "% ---- added by tools/run/run.sh ----", new] if not any(
        l.startswith("% ---- added by tools/run/run.sh") for l in lines) else [new]
open(path, "w").write("\n".join(lines) + "\n")
PY
}

mesh_format() {
    case "${1,,}" in
        *.su2) echo SU2 ;;
        *.cgns) echo CGNS ;;
        *.msh) echo UNSUPPORTED ;;   # Fluent .msh is not read by SU2
        *) echo "" ;;
    esac
}

# ---------------------------------------------------------------------- ARGUMENTS --
RUN_NAME=""; MESH=""; CFG="$PROJECT_ROOT/sim/template/base_config.cfg"
NP=1; THREADS=1; SU2_BIN="${SU2_CFD:-}"; WAIT_MEM=0; BACKGROUND=0; POST=""; BUILD="${SU2_BUILD:-}"
MEM_FLOOR=300; ILU_SWAP=2500
FORCE=0; DRY=0; RESTART_FROM=""; OVERRIDES=(); CLI_OVR=(); SET_FILES=(); ZONE_OVERRIDES=(); ZONE_MESHES=(); MONITOR=""; ATTACH=0

[ $# -eq 0 ] && { usage; exit 1; }
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --mesh) MESH=$2; shift 2 ;;
        --cfg) CFG=$2; shift 2 ;;
        --set-file)
            SET_FILES+=("$2")
            while IFS= read -r line || [ -n "$line" ]; do
                line="${line%%#*}"; line="$(echo "$line" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')"
                [ -n "$line" ] && OVERRIDES+=("$line")
            done < "$2"; shift 2 ;;
        --restart-from) RESTART_FROM=$2; shift 2 ;;
        --np) NP=$2; shift 2 ;;
        --threads) THREADS=$2; shift 2 ;;
        --su2) SU2_BIN=$2; shift 2 ;;
        --wait-mem) WAIT_MEM=$2; shift 2 ;;
        --build) BUILD=$2; shift 2 ;;
        --mem-floor) MEM_FLOOR=$2; shift 2 ;;
        --ilu-swap) ILU_SWAP=$2; shift 2 ;;
        --background) BACKGROUND=1; shift ;;
        --monitor)
            if [[ "${2:-}" =~ ^[0-9]+([.][0-9]+)?$ ]]; then MONITOR=$2; shift 2; else MONITOR=5; shift; fi ;;
        --attach) ATTACH=1; shift ;;
        --zone-mesh) ZONE_MESHES+=("$2"); shift 2 ;;
        --post) POST=$2; shift 2 ;;
        --force) FORCE=1; shift ;;
        --dry-run) DRY=1; shift ;;
        --*) die "unknown option $1 (see --help)" ;;
        *=*) if [[ "${1%%=*}" == *.cfg:* ]]; then ZONE_OVERRIDES+=("$1"); else OVERRIDES+=("$1"); fi
             CLI_OVR+=("$1"); shift ;;
        *) [ -z "$RUN_NAME" ] && RUN_NAME=$1 || die "unexpected argument '$1'"; shift ;;
    esac
done

[ -n "$RUN_NAME" ] || die "no run name given"
[[ "$RUN_NAME" =~ ^[A-Za-z0-9._+-]+$ ]] || die "run name '$RUN_NAME' may only use letters, digits and . _ + -"
[ "$RUN_NAME" != "template" ] || die "'template' is reserved for sim/template"
[ -f "$CFG" ] || die "config '$CFG' not found"
CFG=$(realpath "$CFG")
RUN_DIR="$PROJECT_ROOT/sim/$RUN_NAME"

monitor_run() {   # foreground text reports until the run ends (resids.py --monitor)
    exec python3 "$PROJECT_ROOT/tools/diagnostics/resids.py" "$RUN_DIR" --monitor "$1"
}
if [ $ATTACH -eq 1 ]; then
    [ -d "$RUN_DIR" ] || die "sim/$RUN_NAME does not exist (nothing to attach to)"
    setup_env
    if [ -n "$MONITOR" ]; then monitor_run "$MONITOR"; fi
    exec python3 "$PROJECT_ROOT/tools/diagnostics/resids.py" "$RUN_DIR" --status
fi
[ -z "$MONITOR" ] || BACKGROUND=1

if [ -d "$RUN_DIR" ] && [ "$(ls -A "$RUN_DIR")" ] && [ $FORCE -eq 0 ] && [ $DRY -eq 0 ]; then
    die "sim/$RUN_NAME exists and is not empty (use --force to reuse it, or pick another name)"
fi
[ "$CFG" != "$RUN_DIR/config.cfg" ] || die "--cfg is the run's own config.cfg; clone into a new run name"

# --------------------------------------------------------------------- BUILD CONFIG --
mkdir -p "$RUN_DIR"
TMP_CFG=$(mktemp)
{
    echo "% ==== run: $RUN_NAME"
    echo "% created $(date -Iseconds) by tools/run/run.sh on $(hostname)"
    echo "% base config: $(relpath "$CFG" "$PROJECT_ROOT")"
    printf '%% command: tools/run/run.sh'; printf ' %q' "$RUN_NAME"
    [ -n "$MESH" ] && printf ' --mesh %q' "$MESH"
    [ -n "$RESTART_FROM" ] && printf ' --restart-from %q' "$RESTART_FROM"
    printf ' --np %s --threads %s' "$NP" "$THREADS"
    for o in "${OVERRIDES[@]+"${OVERRIDES[@]}"}"; do printf ' %q' "$o"; done; echo
    echo "%"
    grep -v '^% ==== run: \|^% created .* by tools/run/run.sh\|^% base config: \|^% command: tools/run/run.sh' "$CFG" \
        | sed '1{/^%$/d}'
} > "$TMP_CFG"

if [ -n "$MESH" ]; then
    MESH_ABS=$(realpath -m "$MESH")
    [ -f "$MESH_ABS" ] || die "mesh '$MESH' not found"
    case "$MESH_ABS" in "$PROJECT_ROOT/mesh/"*) ;; *) info "warning: mesh is not under mesh/ (project rule: all meshes live in mesh/)";; esac
    set_cfg "$TMP_CFG" MESH_FILENAME "$(relpath "$MESH_ABS" "$RUN_DIR")"
    FMT=$(mesh_format "$MESH_ABS")
    [ "$FMT" = "UNSUPPORTED" ] && die "SU2 cannot read Fluent .msh; write .su2 or .cgns"
    [ -n "$FMT" ] && set_cfg "$TMP_CFG" MESH_FORMAT "$FMT"
fi

if [ -n "$RESTART_FROM" ]; then
    SRC_RUN="$PROJECT_ROOT/sim/$RESTART_FROM"
    [ -d "$SRC_RUN" ] || die "restart source sim/$RESTART_FROM not found"
    RST=$(ls "$SRC_RUN"/restart_flow.dat "$SRC_RUN"/restart_flow.csv "$SRC_RUN"/restart*.dat 2>/dev/null | head -1 || true)
    [ -n "$RST" ] || die "no restart file in sim/$RESTART_FROM"
    set_cfg "$TMP_CFG" RESTART_SOL YES
    set_cfg "$TMP_CFG" SOLUTION_FILENAME "$(relpath "$RST" "$RUN_DIR")"
fi

for o in "${OVERRIDES[@]+"${OVERRIDES[@]}"}"; do
    key=$(echo "${o%%=*}" | sed 's/[[:space:]]//g'); val=$(echo "${o#*=}" | sed 's/^[[:space:]]*//')
    [ -n "$key" ] || die "bad override '$o'"
    set_cfg "$TMP_CFG" "$key" "$val"
done
mv "$TMP_CFG" "$RUN_DIR/config.cfg"
info "wrote sim/$RUN_NAME/config.cfg"

# Multizone: copy the zone configs CONFIG_LIST names, then apply ZONE.cfg:KEY=VALUE overrides.
ZONES=$(python3 - "$RUN_DIR/config.cfg" <<'PY'
import re, sys
for line in open(sys.argv[1]):
    line = line.split("%", 1)[0]
    m = re.match(r"\s*CONFIG_LIST\s*=\s*\(?([^)]*)\)?", line)
    if m:
        print("\n".join(z.strip() for z in m.group(1).split(",") if z.strip()))
PY
)
CFG_DIR=$(dirname "$CFG")
for z in $ZONES; do
    src="$CFG_DIR/$z"
    [ -f "$src" ] || die "zone config $z (CONFIG_LIST of $(relpath "$CFG" "$PROJECT_ROOT")) not found"
    [ "$(realpath "$src")" = "$(realpath -m "$RUN_DIR/$z")" ] || cp "$src" "$RUN_DIR/$z"
    info "copied zone config $z"
done
for zm in "${ZONE_MESHES[@]+"${ZONE_MESHES[@]}"}"; do
    zf=${zm%%=*}; zmesh=$(realpath -m "${zm#*=}")
    [ -f "$RUN_DIR/$zf" ] || die "--zone-mesh '$zm': $zf is not a zone config of this run"
    [ -f "$zmesh" ] || die "--zone-mesh '$zm': mesh not found"
    set_cfg "$RUN_DIR/$zf" MESH_FILENAME "$(relpath "$zmesh" "$RUN_DIR")"
    FMT=$(mesh_format "$zmesh")
    [ -n "$FMT" ] && [ "$FMT" != UNSUPPORTED ] && set_cfg "$RUN_DIR/$zf" MESH_FORMAT "$FMT"
done
for o in "${ZONE_OVERRIDES[@]+"${ZONE_OVERRIDES[@]}"}"; do
    zf=${o%%:*}; kv=${o#*:}
    [ -f "$RUN_DIR/$zf" ] || die "override '$o': $zf is not a zone config of this run (CONFIG_LIST: ${ZONES//$'\n'/ })"
    key=$(echo "${kv%%=*}" | sed 's/[[:space:]]//g'); val=$(echo "${kv#*=}" | sed 's/^[[:space:]]*//')
    set_cfg "$RUN_DIR/$zf" "$key" "$val"
done

# ---------------------------------------------------------------------- RESOLVE SU2 --
setup_env
if [ -z "$SU2_BIN" ]; then
    if [ -x "$SU2_RUN/SU2_CFD" ]; then SU2_BIN="$SU2_RUN/SU2_CFD"; else SU2_BIN=$(command -v SU2_CFD || true); fi
fi
[ -x "$SU2_BIN" ] || [ $DRY -eq 1 ] || die "SU2_CFD not found/executable at '$SU2_BIN' (use --su2 or SU2_CFD=...)"

CMD=()
read -ra MPI_EXTRA <<< "$MPIRUN_ARGS"
[ "$NP" -gt 1 ] && CMD+=("$MPIRUN" "${MPI_EXTRA[@]}" -np "$NP")
CMD+=("$SU2_BIN")
[ "$THREADS" -gt 1 ] && CMD+=(-t "$THREADS")
CMD+=(config.cfg)
info "command (in sim/$RUN_NAME): ${CMD[*]}"
[ $DRY -eq 1 ] && { info "dry run: not started"; exit 0; }

# ----------------------------------------------------------------------------- RUN --
if [ "$WAIT_MEM" -gt 0 ]; then
    info "$(date +%T) waiting for ${WAIT_MEM} GB available (now $(mem_available_gb) GB)"
    while [ "$(mem_available_gb)" -lt "$WAIT_MEM" ]; do sleep 60; done
fi

# Hardware / software of this run, written at the top of su2.log (read by the report).
os_name=$( (. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME") || uname -s)
grep -qi microsoft /proc/version 2>/dev/null && os_name="$os_name (WSL2)"
cpu=$(awk -F': ' '/model name/ {print $2; exit}' /proc/cpuinfo 2>/dev/null)
mem=$(awk '/MemTotal/ {printf "%.1f", $2/1048576}' /proc/meminfo 2>/dev/null)
mpi_v=$( [ "$NP" -gt 1 ] && "$MPIRUN" --version 2>/dev/null | head -1 || echo "none (serial)")
ENV_INFO="run.sh: host $(hostname); os $os_name; kernel $(uname -r)
run.sh: cpu ${cpu:-unknown}; logical cores $(nproc --all); memory ${mem:-?} GB
run.sh: parallel np $NP, threads $THREADS; mpi $mpi_v
run.sh: su2 $SU2_BIN
run.sh: build ${BUILD:-none}${SU2_BUILD_NOTE:+: $SU2_BUILD_NOTE}"
# The run's entry in docs/HISTORY.md: what differs from the base config (written at the end)
base_rel=$(relpath "$CFG" "$PROJECT_ROOT")
CHANGES=""
[ "$base_rel" != "sim/template/base_config.cfg" ] && CHANGES="base $base_rel; "
[ -n "$RESTART_FROM" ] && CHANGES+="restart from $RESTART_FROM; "
[ -n "$MESH" ] && CHANGES+="mesh $(basename "$MESH"); "
for f in "${SET_FILES[@]+"${SET_FILES[@]}"}"; do CHANGES+="set-file $(basename "$f"); "; done
for zm in "${ZONE_MESHES[@]+"${ZONE_MESHES[@]}"}"; do CHANGES+="zone mesh $zm; "; done
for o in "${CLI_OVR[@]+"${CLI_OVR[@]}"}"; do CHANGES+="$o; "; done
[ -n "$BUILD" ] && [ "$BUILD" != default ] && CHANGES+="SU2 build $BUILD; "
CHANGES+="np $NP x $THREADS"
export RUN_DIR PROJECT_ROOT ENV_INFO CHANGES MEM_FLOOR ILU_SWAP

# Memory guard, run beside SU2 (PID $1). Writes memguard.log; exit 0 when SU2 ended by itself,
# 2 when it stopped SU2 for low memory, 3 when it stopped SU2 for the ILU fallback.
memguard() {
    local pid=$1 low=0 sw0 sw av
    sw0=$(awk '/SwapTotal/{t=$2} /SwapFree/{f=$2} END{print int((t-f)/1024)}' /proc/meminfo)
    echo "$(date '+%F %T') guard on PID $pid: floor ${MEM_FLOOR} MB, ILU swap limit ${ILU_SWAP} MB (swap at start ${sw0} MB)" >> memguard.log
    while kill -0 "$pid" 2>/dev/null; do
        sleep 5
        av=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
        sw=$(awk '/SwapTotal/{t=$2} /SwapFree/{f=$2} END{print int((t-f)/1024)}' /proc/meminfo)
        if [ "$ILU_SWAP" -gt 0 ] && [ $((sw - sw0)) -gt "$ILU_SWAP" ] && grep -Eq '^\s*LINEAR_SOLVER_PREC\s*=\s*ILU' config.cfg; then
            echo "$(date '+%F %T') swap grew by $((sw - sw0)) MB with ILU (MemAvailable ${av} MB): stopping for LU_SGS" >> memguard.log
            kill -TERM "$pid"; return 3
        fi
        if [ "$MEM_FLOOR" -gt 0 ] && [ "$av" -lt "$MEM_FLOOR" ]; then low=$((low + 1)); else low=0; fi
        if [ $low -ge 6 ]; then
            echo "$(date '+%F %T') MemAvailable ${av} MB < ${MEM_FLOOR} MB for 30 s (swap ${sw} MB): stopping SU2 (SIGTERM)" >> memguard.log
            kill -TERM "$pid"
            for _ in $(seq 60); do kill -0 "$pid" 2>/dev/null || return 2; sleep 2; done
            echo "$(date '+%F %T') still running 120 s after SIGTERM: SIGKILL" >> memguard.log; kill -KILL "$pid"; return 2
        fi
    done
    echo "$(date '+%F %T') SU2 ended; peak swap seen $(awk '/SwapTotal/{t=$2} /SwapFree/{f=$2} END{print int((t-f)/1024)}' /proc/meminfo) MB" >> memguard.log
    return 0
}

run_case() {
    cd "$RUN_DIR"
    local t0=$SECONDS rc=0 g=0 pid attempt
    for attempt in 1 2; do
        [ $attempt -eq 1 ] && : > su2.log
        echo "run.sh: $(date -Iseconds) start: ${CMD[*]}" >> su2.log
        echo "$ENV_INFO" >> su2.log
        "${CMD[@]}" >> su2.log 2>&1 &
        pid=$!
        g=0; memguard "$pid" || g=$?
        rc=0; wait "$pid" || rc=$?
        if [ $g -eq 3 ] && [ $attempt -eq 1 ]; then
            for i in $(seq 30); do kill -0 "$pid" 2>/dev/null || break; sleep 2; done
            mv su2.log su2_ilu_attempt.log
            set_cfg config.cfg LINEAR_SOLVER_PREC LU_SGS
            echo "run.sh: $(date -Iseconds) memory guard: restarted with LINEAR_SOLVER_PREC= LU_SGS (ILU attempt: su2_ilu_attempt.log)" > su2.log
            CHANGES+="; memory guard: ILU -> LU_SGS"
            continue
        fi
        [ $g -eq 2 ] && { echo "run.sh: memory guard stopped SU2 (see memguard.log)" >> su2.log; CHANGES+="; stopped by the memory guard"; }
        break
    done
    echo "run.sh: $(date -Iseconds) end: exit $rc after $((SECONDS - t0)) s" >> su2.log
    python3 "$PROJECT_ROOT/tools/diagnostics/resids.py" "$RUN_DIR" --history "$CHANGES" > /dev/null 2>&1 \
        || echo "run.sh: could not append to docs/HISTORY.md" >> su2.log
    if [ -n "$POST" ]; then
        (cd "$PROJECT_ROOT" && bash -c "$POST") || echo "run.sh: post command failed" >> su2.log
    fi
    return $rc
}

if [ $BACKGROUND -eq 1 ]; then
    export -f run_case
    export POST
    CMD_STR=$(printf '%q ' "${CMD[@]}")
    # setsid: own session and process group, so stopping the caller (a monitor, a terminal) does not stop SU2
    setsid nohup bash -c "CMD=($CMD_STR); $(declare -f set_cfg memguard run_case); run_case" > /dev/null 2>&1 < /dev/null &
    info "started in background, PID $! -- log: sim/$RUN_NAME/su2.log"
    info "follow: python3 tools/diagnostics/resids.py sim/$RUN_NAME --follow"
    if [ -n "$MONITOR" ]; then sleep 2; monitor_run "$MONITOR"; fi
else
    info "$(date +%T) running; log: sim/$RUN_NAME/su2.log"
    ( run_case ) & PID=$!
    # Echo the log to the terminal while SU2 runs.
    tail -n +1 --pid=$PID -F "$RUN_DIR/su2.log" 2>/dev/null &
    TAIL=$!
    rc=0; wait $PID || rc=$?
    sleep 0.5; kill $TAIL 2>/dev/null || true
    info "$(date +%T) SU2 exit $rc"
    exit $rc
fi
