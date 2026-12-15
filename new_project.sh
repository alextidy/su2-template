#!/usr/bin/env bash
# =====================================================================================
# new_project.sh -- create a new SU2 project from this template.
#
#   ./new_project.sh <destination> [--class general|external_aero|turbomachinery] [--force]
#
# Copies the general template (everything here except classes/, new_project.sh and Python
# caches) to <destination>, then, for a geometry class, lays classes/<class>/ over it: each
# file there replaces or adds the file at the same path in the project (e.g. the class's
# sim/template/base_config.cfg replaces the general one). The class's README_CLASS.md is
# appended to the project's docs/README.md, so the project's README holds the general rules
# and the class-specific ones. classes/<class>/REMOVE lists general files (one project path
# per line, # comments) that do not apply to the class and are deleted from the project.
#
#   general         any simulation; nothing class-specific (the default)
#   external_aero   bodies in a far field: wings, aircraft, vehicles, half models
#   turbomachinery  blade rows: periodic passages in a rotating frame, stages
#
# The new project does not contain classes/ or this script. It is not tied to the template
# afterwards: improvements to the template are copied over by hand.
# =====================================================================================
set -euo pipefail
TEMPLATE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
die() { echo "new_project.sh: error: $*" >&2; exit 1; }
usage() { sed -n '2,/^# =====/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//; /^=====/d'; }

DEST=""; CLASS=general; FORCE=0
[ $# -eq 0 ] && { usage; exit 1; }
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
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
DEST=$(realpath -m "$DEST")
case "$DEST/" in "$TEMPLATE/"*) die "the destination may not be inside the template" ;; esac
if [ -e "$DEST" ] && [ "$(ls -A "$DEST" 2>/dev/null)" ] && [ $FORCE -eq 0 ]; then
    die "$DEST exists and is not empty (--force to copy into it)"
fi
mkdir -p "$DEST"

# 1. the general template
tar -C "$TEMPLATE" --exclude=./classes --exclude=./new_project.sh --exclude='__pycache__' \
    --exclude='*.pyc' -cf - . | tar -C "$DEST" -xf -

# 2. the class overlay
if [ "$CLASS" != general ]; then
    SRC="$TEMPLATE/classes/$CLASS"
    (cd "$SRC" && find . -type f ! -name README_CLASS.md ! -name REMOVE ! -path '*/__pycache__/*' ! -name '*.pyc') | while read -r f; do
        mkdir -p "$DEST/$(dirname "$f")"
        cp -p "$SRC/$f" "$DEST/$f"
    done
    if [ -f "$SRC/REMOVE" ]; then
        grep -v '^\s*\(#\|$\)' "$SRC/REMOVE" | while read -r f; do rm -f "$DEST/$f"; done
    fi
    if [ -f "$SRC/README_CLASS.md" ]; then
        { echo; echo; cat "$SRC/README_CLASS.md"; } >> "$DEST/docs/README.md"
    fi
fi
# a project records where it came from
echo "template: $TEMPLATE; class: $CLASS; created: $(date -Iseconds)" > "$DEST/docs/context/TEMPLATE_ORIGIN.txt"
echo "new_project.sh: created $DEST (class: $CLASS)"
echo "  next: read $DEST/docs/README.md, put the geometry in geom/main/, then mesh (tools/mesh/)"
