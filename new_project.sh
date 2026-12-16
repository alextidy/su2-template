#!/usr/bin/env bash
# =====================================================================================
# new_project.sh -- create a new SU2 project from this template.
#
#   ./new_project.sh <destination> [--class general|external_aero|turbomachinery]
#                    [--overlay NAME|DIR ...] [--force]
#   ./new_project.sh --list-overlays
#
# Copies the general template (everything here except classes/, new_project.sh, .git and
# Python caches) to <destination>, then, for a geometry class, lays classes/<class>/ over it: each
# file there replaces or adds the file at the same path in the project (e.g. the class's
# sim/template/base_config.cfg replaces the general one). The class's README_CLASS.md is
# appended to the project's docs/README.md, so the project's README holds the general rules
# and the class-specific ones; likewise its CLAUDE_CLASS.md is appended to CLAUDE.md (the
# agent instructions Claude Code reads at the start of every session). classes/<class>/REMOVE lists general files (one project path
# per line, # comments) that do not apply to the class and are deleted from the project.
#
#   general         any simulation; nothing class-specific (the default)
#   external_aero   bodies in a far field: wings, aircraft, vehicles, half models
#   turbomachinery  blade rows: periodic passages in a rotating frame, stages
#
# Overlays (--overlay, repeatable, applied in the order given after the class) add tools
# kept outside the template: a mesher backend, a geometry source, geometry tools, docs.
# A NAME is looked up in the folders of $SU2T_OVERLAYS (colon-separated; default: the folder
# "overlays" next to this template); a DIR is used as it is. An overlay folder holds:
#   overlay.json        {"description": "...", "kind": "mesher|geometry|tools",
#                        "classes": [...] (only with these classes), "requires": [...] (other
#                        overlays that must be given too), "mesh_config": {"settings": {...},
#                        "mesh": {...}, "backend_options": {...}}, "class_mesh_config":
#                        {"<class>": {...}}}; the mesh_config parts are merged into the
#                        project's tools/mesh/mesh_config.json (settings.hooks are appended)
#   README_OVERLAY.md   appended to docs/README.md
#   CLAUDE_OVERLAY.md   appended to CLAUDE.md (short agent notes)
#   REMOVE              project files deleted (as for a class)
#   classes/<class>/    the same control files plus files, applied only with that class
#   anything else       copied into the project at the same path (as for a class)
# docs/context/TEMPLATE_ORIGIN.txt records the class and each overlay with its version.
#
# The new project does not contain classes/ or this script. It is not tied to the template
# afterwards: improvements to the template are copied over by hand.
# =====================================================================================
set -euo pipefail
TEMPLATE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
die() { echo "new_project.sh: error: $*" >&2; exit 1; }
usage() { sed -n '2,/^# =====/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//; /^=====/d'; }

DEST=""; CLASS=general; FORCE=0; OVERLAYS=()
: "${SU2T_OVERLAYS:=$(dirname "$TEMPLATE")/overlays}"
find_overlay() {   # NAME|DIR -> overlay folder
    case "$1" in */*) [ -f "$1/overlay.json" ] && { realpath "$1"; return; }; die "overlay $1: no overlay.json there" ;; esac
    local d; IFS=: read -ra dirs <<< "$SU2T_OVERLAYS"
    for d in "${dirs[@]}"; do [ -f "$d/$1/overlay.json" ] && { realpath "$d/$1"; return; }; done
    die "overlay '$1' not found in SU2T_OVERLAYS=$SU2T_OVERLAYS"
}
list_overlays() {
    local d o; IFS=: read -ra dirs <<< "$SU2T_OVERLAYS"
    for d in "${dirs[@]}"; do for o in "$d"/*/overlay.json; do [ -f "$o" ] || continue
        python3 -c 'import json,sys,os; j=json.load(open(sys.argv[1])); print(f"{os.path.basename(os.path.dirname(sys.argv[1])):18s} {j.get("kind",""):9s} {j.get("description","")}")' "$o"
    done; done
}
[ $# -eq 0 ] && { usage; exit 1; }
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --list-overlays) list_overlays; exit 0 ;;
        --overlay) OVERLAYS+=("$2"); shift 2 ;;
        --class) CLASS=$2; shift 2 ;;
        --force) FORCE=1; shift ;;
        --*) die "unknown option $1" ;;
        *) [ -z "$DEST" ] && DEST=$1 || die "unexpected argument $1"; shift ;;
    esac
done
[ -n "$DEST" ] || die "no destination given"
if [ "$CLASS" != general ]; then
    [ -d "$TEMPLATE/classes/$CLASS" ] || die "unknown class '$CLASS' (have: general $(ls "$TEMPLATE/classes" | tr '\n' ' '))"
fi
OV_DIRS=()
for o in "${OVERLAYS[@]}"; do OV_DIRS+=("$(find_overlay "$o")"); done
# overlay conditions: classes, requires
for d in "${OV_DIRS[@]}"; do
    python3 - "$d" "$CLASS" "${OV_DIRS[@]}" <<'PY' || exit 1
import json, os, sys
d, cls, given = sys.argv[1], sys.argv[2], [os.path.basename(x) for x in sys.argv[3:]]
j, n = json.load(open(os.path.join(d, "overlay.json"))), os.path.basename(d)
if j.get("classes") and cls not in j["classes"]:
    sys.exit(f"new_project.sh: error: overlay {n} applies only to class(es) {j['classes']}, not {cls}")
missing = [r for r in j.get("requires") or [] if r not in given]
if missing:
    sys.exit(f"new_project.sh: error: overlay {n} needs overlay(s) {missing} as well")
PY
done
DEST=$(realpath -m "$DEST")
case "$DEST/" in "$TEMPLATE/"*) die "the destination may not be inside the template" ;; esac
if [ -e "$DEST" ] && [ "$(ls -A "$DEST" 2>/dev/null)" ] && [ $FORCE -eq 0 ]; then
    die "$DEST exists and is not empty (--force to copy into it)"
fi
mkdir -p "$DEST"

# 1. the general template
tar -C "$TEMPLATE" --exclude=./classes --exclude=./new_project.sh --exclude=./.git --exclude='__pycache__' \
    --exclude='*.pyc' -cf - . | tar -C "$DEST" -xf -

# lay a folder over the project: copy its files (minus the control files and the folders
# given as further arguments), delete what its REMOVE lists, append its README
lay_over() {   # SRC README_NAME CLAUDE_NAME [EXCLUDED_DIR ...]
    local src=$1 readme=$2 claude=$3; shift 3
    local ex=() x; for x in "$@"; do ex+=(! -path "./$x/*"); done
    (cd "$src" && find . -type f ! -name "$readme" ! -name "$claude" ! -name REMOVE ! -name overlay.json \
        ! -path './.git/*' ! -path '*/__pycache__/*' ! -name '*.pyc' "${ex[@]}") | while read -r f; do
        mkdir -p "$DEST/$(dirname "$f")"
        cp -p "$src/$f" "$DEST/$f"
    done
    if [ -f "$src/REMOVE" ]; then
        grep -v '^\s*\(#\|$\)' "$src/REMOVE" | while read -r f; do rm -f "$DEST/$f"; done
    fi
    if [ -f "$src/$readme" ]; then
        { echo; echo; cat "$src/$readme"; } >> "$DEST/docs/README.md"
    fi
    if [ -f "$src/$claude" ]; then
        cat "$src/$claude" >> "$DEST/CLAUDE.md"
    fi
}

# 2. the class
[ "$CLASS" != general ] && lay_over "$TEMPLATE/classes/$CLASS" README_CLASS.md CLAUDE_CLASS.md

# 3. the overlays, in order: files (all classes, then this class), then mesh config parts
ORIGIN="template: $TEMPLATE; class: $CLASS; created: $(date -Iseconds)"
for d in "${OV_DIRS[@]}"; do
    lay_over "$d" README_OVERLAY.md CLAUDE_OVERLAY.md classes
    [ -d "$d/classes/$CLASS" ] && lay_over "$d/classes/$CLASS" README_OVERLAY.md CLAUDE_OVERLAY.md
    if git -C "$d" rev-parse --git-dir >/dev/null 2>&1; then
        ver="git $(git -C "$d" describe --always --dirty 2>/dev/null)"
    else
        ver="sha256 $(cd "$d" && find . -type f ! -path '*/__pycache__/*' ! -name '*.pyc' -print0 | sort -z | xargs -0 sha256sum | sha256sum | cut -c1-12)"
    fi
    ORIGIN+=$'\n'"overlay: $(basename "$d") ($ver) from $d"
done
if [ ${#OV_DIRS[@]} -gt 0 ]; then
    python3 - "$DEST/tools/mesh/mesh_config.json" "$CLASS" "${OV_DIRS[@]}" <<'PY'
import json, os, sys
from pathlib import Path
cfg_path, cls, dirs = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
cfg = json.loads(cfg_path.read_text()) if cfg_path.is_file() else {"settings": {}, "mesh": {}, "backend_options": {}}
def merge(dst, src, path=""):
    for k, v in src.items():
        if path == "settings" and k == "hooks":
            dst[k] = list(dst.get(k) or []) + [h for h in v if h not in (dst.get(k) or [])]
        elif isinstance(v, dict) and isinstance(dst.get(k), dict):
            merge(dst[k], v, k if not path else path + "." + k)
        else:
            if path == "settings" and k in dst and dst[k] != v and dst[k] is not None:
                print(f"new_project.sh: mesh config settings.{k}: {dst[k]!r} -> {v!r} ({who})")
            dst[k] = v
changed = False
for d in dirs:
    j, who = json.load(open(os.path.join(d, "overlay.json"))), os.path.basename(d)
    for part in (j.get("mesh_config"), (j.get("class_mesh_config") or {}).get(cls)):
        if part:
            merge(cfg, part); changed = True
if changed:
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    cfg_path.write_text(json.dumps(cfg, indent=1) + "\n")
PY
fi
# a project records where it came from
echo "$ORIGIN" > "$DEST/docs/context/TEMPLATE_ORIGIN.txt"
echo "new_project.sh: created $DEST (class: $CLASS${OVERLAYS:+; overlays: ${OVERLAYS[*]}})"
echo "  next: read $DEST/docs/README.md, fill in the \"This project\" block of $DEST/CLAUDE.md,"
echo "        put the geometry in geom/main/, then mesh (tools/mesh/)"
