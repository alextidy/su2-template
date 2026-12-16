#!/usr/bin/env python3
"""
Bring geometry into the project from a SOURCE, with a record of where it came from.

    python3 tools/geom/import_geometry.py SOURCE [source arguments] [--force] [--dry-run]
    python3 tools/geom/import_geometry.py --list
    python3 tools/geom/import_geometry.py SOURCE --help        (the source's own arguments)

A source is a small Python file that knows one kind of geometry origin: a CAD file, the output
folder of a geometry generator, a download... It decides which file goes where:
    geom/main/          the geometry to mesh (one file directly here; derived or original
                        versions in subfolders such as geom/main/cad/)
    geom/patch/         surfaces that select boundary faces into a patch
    geom/refinement/    refinement bodies
    docs/geom/          parameters, build logs and the import record
SOURCE is a name (tools/geom/sources/<name>.py) or a path to a .py file. Sources shipped with
the template:
    cad      a CAD or surface file (STEP, IGES, BREP, STL, OBJ, ...), copied in as it is or
             tessellated to STL with gmsh (tools/geom/sources/cad.py)
Overlays (new_project.sh --overlay) may add others. tools/geom/sources/README.md describes
the interface.

The record docs/geom/import_<name>.json holds the source, its version, the arguments, and for
every file its origin, destination and sha256. Files that exist are not overwritten without
--force. --dry-run prints the plan without copying.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIR = Path(__file__).resolve().parent / "sources"
ROLES = {"main": "geom/main", "patch": "geom/patch", "refinement": "geom/refinement", "doc": "docs/geom"}


def log(msg: str) -> None:
    print(f"[import_geometry {dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def proj_path(p) -> Path:
    p = Path(str(p)).expanduser()
    return p if p.is_absolute() else PROJECT_ROOT / p


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_source(spec: str):
    path = SOURCE_DIR / f"{spec}.py" if "/" not in spec and not spec.endswith(".py") else proj_path(spec)
    if not path.is_file():
        have = sorted(p.stem for p in SOURCE_DIR.glob("*.py")) if SOURCE_DIR.is_dir() else []
        sys.exit(f"geometry source {path} not found (have: {', '.join(have) or 'none'})")
    spec_ = importlib.util.spec_from_file_location(f"geom_source_{path.stem}", path)
    mod = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(mod)
    for attr in ("NAME", "add_arguments", "run"):
        if not hasattr(mod, attr):
            sys.exit(f"geometry source {path} has no {attr} (tools/geom/sources/README.md)")
    mod.__file__ = str(path)
    return mod


class Context:
    """What a source gets: where things go, and place() to put a file there."""

    def __init__(self, dry_run: bool, force: bool):
        self.project_root, self.dry_run, self.force, self.log = PROJECT_ROOT, dry_run, force, log
        self.placed: list[dict] = []
        self.work_dir = PROJECT_ROOT / ".import_tmp"     # scratch for converted files; removed at the end

    def dest(self, role: str, name: str) -> Path:
        if role not in ROLES:
            raise ValueError(f"unknown role {role!r}; known: {list(ROLES)}")
        return PROJECT_ROOT / ROLES[role] / name

    def place(self, src: Path, role: str, name: str | None = None, note: str = "") -> Path:
        """Copy src to the role's folder (name may contain a subfolder). Returns the destination."""
        src = Path(src)
        dst = self.dest(role, name or src.name)
        if dst.exists() and not self.force and not self.dry_run:
            raise FileExistsError(f"{dst.relative_to(PROJECT_ROOT)} exists (--force to overwrite)")
        entry = {"from": str(src), "to": str(dst.relative_to(PROJECT_ROOT)), "role": role}
        if note:
            entry["note"] = note
        if not self.dry_run:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            entry["sha256"] = sha256(dst)
            entry["bytes"] = dst.stat().st_size
        self.placed.append(entry)
        log(f"{'would place' if self.dry_run else 'placed'} {entry['to']}" + (f"  ({note})" if note else ""))
        return dst


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if argv[0] == "--list":
        for p in sorted(SOURCE_DIR.glob("*.py")):
            m = load_source(str(p))
            print(f"{m.NAME:12s} {getattr(m, 'DESCRIPTION', '')}")
        return 0
    src = load_source(argv[0])
    ap = argparse.ArgumentParser(prog=f"import_geometry.py {src.NAME}",
                                 description=getattr(src, "DESCRIPTION", ""))
    ap.add_argument("--name", default=None, help="record name (docs/geom/import_<name>.json); default from the source")
    ap.add_argument("--force", action="store_true", help="overwrite existing files")
    ap.add_argument("--dry-run", action="store_true", help="print the plan, copy nothing")
    src.add_arguments(ap)
    a = ap.parse_args(argv[1:])

    ctx = Context(a.dry_run, a.force)
    version = src.version() if hasattr(src, "version") else None
    try:
        res = src.run(a, ctx) or {}
    except (FileExistsError, FileNotFoundError, ValueError, RuntimeError) as e:
        sys.exit(f"import_geometry: {e}")
    finally:
        shutil.rmtree(ctx.work_dir, ignore_errors=True)

    name = a.name or res.get("name") or (Path(ctx.placed[0]["to"]).stem if ctx.placed else src.NAME)
    rec = {"source": src.NAME, "source_file": src.__file__, "version": version,
           "imported": dt.datetime.now().isoformat(timespec="seconds"),
           "arguments": {k: v for k, v in vars(a).items() if k not in ("force", "dry_run")},
           "files": ctx.placed, "details": res.get("details") or {}}
    if res.get("next"):
        rec["next"] = res["next"]
    rec_path = PROJECT_ROOT / "docs" / "geom" / f"import_{name}.json"
    if a.dry_run:
        print(json.dumps(rec, indent=1, default=str))
        return 0
    rec_path.parent.mkdir(parents=True, exist_ok=True)
    rec_path.write_text(json.dumps(rec, indent=1, default=str) + "\n")
    log(f"record {rec_path.relative_to(PROJECT_ROOT)}")
    for line in res.get("next") or []:
        print(f"  next: {line}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
