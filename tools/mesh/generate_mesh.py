#!/usr/bin/env python3
"""
Build a mesh with a mesher backend and deliver it into mesh/, ready for SU2.

    <python> tools/mesh/generate_mesh.py [--geom FILE] [--name NAME] [--config FILE.json]
        [--backend FILE.py|NAME] [--mesh key=JSON ...] [--set key=JSON ...] [--option key=JSON ...]
        [--dry-run] [--force] [--list-options] [--markers MESH]

Python: one that can import the mesher the backend drives (the backend's docstring says
which). --markers only reads a record and runs with any Python 3.9+.

HOW IT WORKS
    The script is mesher-neutral. It describes the mesh (MESH below), hands that description
    to a BACKEND, a small Python file that drives one particular mesher, then does everything
    SU2 needs with the result: writes one named
    marker per boundary (tools/mesh/su2_mesh_prep.py), scales to SI, checks the boundary,
    writes the SU2 marker lines and keeps a record of how the mesh was made.

    The backend is, in this order: --backend, SETTINGS["backend"] (the mesh config), or the
    environment variable SU2T_MESH_BACKEND. A value without "/" that does not end in .py names
    a file in tools/mesh/backends/; other values are paths (relative to the project root, ~
    allowed). Backends shipped with the template:
        gmsh           unstructured tetrahedral meshes with Gmsh (pip install gmsh; the
                       SU2 venv has it): CAD or STL geometry, box or internal domains,
                       periodic faces, size fields (tools/mesh/backends/gmsh.py)
        import_cgns    takes a CGNS mesh made elsewhere (any mesher) and delivers it with named
                       markers (tools/mesh/backends/import_cgns.py)
    tools/mesh/backends/README.md describes the interface for writing another one.
    Optional hooks (SETTINGS["hooks"], tools/mesh/hooks/README.md) run before and after the
    backend, e.g. to map a mesh made in transformed coordinates back to physical space.

SETTINGS
    Three blocks, each overridden key by key by the mesh config JSON ("settings", "mesh",
    "backend_options") and then by --set / --mesh / --option on the command line:
      SETTINGS          where things are and how the mesh is delivered to SU2 (below)
      MESH              what mesh is wanted, in mesher-neutral terms (below)
      backend_options   passed to the backend unchanged (see the backend's docstring)
    Without --config, tools/mesh/mesh_config.json is used when it exists (the geometry-class
    templates ship one). Relative paths are taken from the project root.

WHAT COMES OUT
    mesh/<name>.<ext>      the mesh (cgns -> .cgns, fluent -> .msh, vtk -> .vtk, inp -> .inp,
                           aflr3_ugrid -> .lb8.ugrid (+ .mapbc), openfoam -> .polyMesh.tar.gz)
    mesh/<name>.json       the mesh record: backend and mesher version, settings and mesh
                           description used, timings, cell / patch counts, quality metrics, the
                           backend's reports, the SU2 preparation result and the SU2 marker lines.
    The work folder (logs, intermediate meshes) is kept outside the project, in
    SETTINGS["work_root"]/<name>/, and its path is written in the record. Delete it when the
    mesh is final.

    <name> defaults to a name built from the description:
        <geom>_<ext|int|both>_base<base_cells>_wall<wall_level>[_edge<levels>][_reg<regions>][_bl<n>|_nobl]
    e.g. wing_ext_base30_wall5_edge1_nobl. Pass --name to choose it, but keep it descriptive.

SU2 MARKERS
    Each patch of MESH["patches"] has a "name" (the SU2 marker name) and an "su2" key (its
    SU2 marker option, e.g. MARKER_FAR); the wall (every boundary face no patch claims) gets
    SETTINGS["wall_name"] and SETTINGS["wall_marker"], or is split by SETTINGS["wall_split"].
    The record holds the config lines for the options that take marker names only (FAR, SYM,
    EULER, HEATFLUX with 0.0, PERIODIC with its transform, PLOTTING / MONITORING = the walls).
    Options that need values (INLET, OUTLET, RIEMANN, ISOTHERMAL...) are listed in the
    record's su2_marker_notes and set in the config. Feed the lines to run.sh:
        tools/run/run.sh <run> --mesh mesh/<name>.cgns \\
            --set-file <(python3 tools/mesh/generate_mesh.py --markers mesh/<name>.cgns)

OTHER MODES
    --dry-run        let the backend check the description (and build its mesher objects when
                     it can), print the plan and the mesh name, but do not mesh.
    --list-options   print the backend's own option list (backend_options).
    --markers MESH   print the SU2 marker lines stored in MESH's record.
"""
from __future__ import annotations

import argparse
import copy
import datetime as dt
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
BACKEND_DIR = PROJECT_ROOT / "tools" / "mesh" / "backends"
HOOK_DIR = PROJECT_ROOT / "tools" / "mesh" / "hooks"
BACKEND_ENV = "SU2T_MESH_BACKEND"

# ======================================================================================
# SETTINGS -- where things are and how the mesh is delivered.
# ======================================================================================
SETTINGS = {
    "backend": None,              # backend name or path; None = $SU2T_MESH_BACKEND
    # Geometry file. None = the only geometry file in geom/main/ (backends that need none,
    # such as import_cgns, ignore it).
    "geometry": None,
    # Parent of the work folders (one per mesh name). Outside the project on purpose.
    "work_root": "~/.cache/su2_mesh_work/{project}",
    "clean_work_dir": True,       # empty an existing work folder of the same name first
    # Delivered format: "cgns" (SU2 reads it natively), "openfoam", "fluent", "vtk", "inp",
    # "aflr3_ugrid", as far as the backend can write them.
    "output_format": "cgns",
    # SU2 marker option for the wall (the boundary faces no patch claims), e.g.
    # MARKER_EULER (inviscid; matches the general base config's SOLVER= EULER),
    # MARKER_HEATFLUX (adiabatic viscous wall; written with 0.0 heat flux).
    # None = not written into the marker lines.
    "wall_marker": "MARKER_EULER",
    "wall_name": "wall",          # SU2 marker name of the wall after su2_prep
    # Appended to every marker name (patch names, wall_name, wall_split names), e.g. "_R" /
    # "_S" for the rows of a stage: SU2 multizone cases need names unique across zones.
    "marker_suffix": "",
    # ---- after meshing (CGNS only); run with prep_python, which needs h5py + numpy -------------
    # su2_prep: rewrite the delivered CGNS with ONE marker per patch, named by the patch's
    # "name" and wall_name (tools/mesh/su2_mesh_prep.py). Without it, SU2 sees the mesher's
    # own element-section names (often several per patch, machine names).
    "su2_prep": True,
    "prep_python": "~/dev/SU2/.venv/bin/python",
    # Coordinate scale applied by su2_prep (e.g. 0.001: mm -> m). Most meshers write the mesh
    # in the geometry's units, so a mm CAD needs 0.001 here for SU2's SI reference values.
    # Check the bbox printed by su2_mesh_prep.py --list.
    "prep_scale": 1.0,
    # Split the wall into several markers (su2_mesh_prep split rules), e.g. turbomachinery:
    # {"split_radial": {"hub": "Hub", "casing": "Casing", "other": "Blade", "tol": 0.5, "dz": 1.0}}
    "wall_split": None,
    # Rotation axis for split_radial (mesh units): origin and direction. A backend may also
    # return them (e.g. from its own geometry transform); these settings win.
    "axis_origin": None,          # e.g. [0, 0, 0]
    "axis_dir": None,             # e.g. [0, 0, 1]
    # MARKER_PERIODIC transform for the two periodic patches ("su2": "MARKER_PERIODIC"):
    # [cx, cy, cz, rx, ry, rz (deg), tx, ty, tz], centre in SU2 units (after prep_scale). None =
    # the backend's, if it returns one (its centre in mesh units, scaled by prep_scale here).
    "periodic_transform": None,
    # ---- hooks: Python files that adapt the mesh step to a geometry workflow, e.g. meshing a
    # transformed geometry and mapping the mesh back before su2_prep. A name without "/" that
    # does not end in .py names tools/mesh/hooks/<name>.py. Each hook may define
    # before_mesh(job) and after_mesh(job, result) (tools/mesh/hooks/README.md); its options
    # are hook_options[<its NAME>].
    "hooks": [],
    "hook_options": {},
}

# ======================================================================================
# MESH -- the mesh wanted, in mesher-neutral terms. None = the backend's default. The terms
# fit octree / Cartesian-cut-cell meshers most directly; a backend maps what it can and says
# (in its docstring and in the record) what it ignores.
# ======================================================================================
MESH = {
    # Where the fluid is: "external" (around the geometry), "internal" (inside it), "both".
    "region": None,
    # The box around the geometry, one of:
    #   {"body_lengths": {"x": [10, 20], "y": [{"abs": 0.0}, 10], "z": [10, 10]}}
    #       each side k x the body's LARGEST dimension outward, or at an absolute coordinate
    #   {"relative": {"x": [1.0, 2.5], ...}}   each side k x the body's length on that axis
    #   {"bounds": {"x": [xmin, xmax], "y": [...], "z": [...]}}   absolute coordinates
    # None = the backend's automatic box.
    "domain": None,
    "cut_planes": None,           # CAD cut open at these planes, e.g. ["y=0"] for a half model
    "periodic": None,             # periodic axes of the box, e.g. ["y"]
    "geometry_unit": None,        # length of one geometry unit in metres (0.001 = mm), if the mesher wants it
    # ---- resolution
    "base_cells": None,           # level-0 cells across the box along x
    "wall_level": None,           # refinement levels toward the wall (wall cell = base cell / 2**level)
    "layers_per_level": None,     # cells per level in the refined band, e.g. [3, 3, 3, 3, 3, 3]
    # Extra levels at sharp edges and/or thin walls: {"sharp_edges": true, "thin_walls": true, "levels": 1}
    "edge_refinement": None,
    # Refinement regions, each one of
    #   {"file": "geom/refinement/wake.stl", "kind": "volume"|"surface", "level": 3}
    #   {"box": {"min": [x, y, z], "max": [x, y, z]}, "level": 3}
    #   {"sphere": {"center": [x, y, z], "radius": r}, "level": 3}
    #   {"cylinder": {"p0": [x, y, z], "p1": [x, y, z], "radius": r}, "level": 3}
    "refinement_regions": None,
    # Prism layers on the walls: any three of first_layer, num_layers, growth_rate,
    # total_thickness, last_layer; "units": "cell" (finest cell size) or "geometry".
    "boundary_layer": None,
    # ---- boundaries. Each patch: "name" (SU2 marker name), "su2" (SU2 marker option), and
    #   "faces": ["xmin", ...]       box faces (xmin xmax ymin ymax zmin zmax), or
    #   "surface": "geom/patch/x.stl" (+ "both_sides": true for a thin sheet)  faces touching it
    # optional "boundary_layer": true/false (prism layers on this patch).
    # Every boundary face no patch claims is the wall (SETTINGS wall_name / wall_marker).
    "patches": [],
}

GEOM_EXT = (".stl", ".obj", ".ply", ".vdb", ".step", ".stp", ".iges", ".igs", ".brep", ".brp")
FORMAT_EXT = {"cgns": ".cgns", "fluent": ".msh", "vtk": ".vtk", "inp": ".inp",
              "aflr3_ugrid": ".lb8.ugrid", "ugrid": ".lb8.ugrid", "openfoam": ".polyMesh.tar.gz"}
PATH_KEYS = {"file", "surface"}


# ----------------------------------------------------------------------- utilities --
def log(msg: str) -> None:
    print(f"[generate_mesh {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def proj_path(p) -> str:
    p = Path(os.path.expanduser(str(p)))
    return str(p if p.is_absolute() else PROJECT_ROOT / p)


def resolve_paths(value):
    """Relative file paths in the mesh description -> project paths."""
    if isinstance(value, dict):
        return {k: (proj_path(v) if k in PATH_KEYS and isinstance(v, str) and v else resolve_paths(v))
                for k, v in value.items()}
    if isinstance(value, list):
        return [resolve_paths(v) for v in value]
    return value


def jsonable(x):
    try:
        json.dumps(x)
        return x
    except TypeError:
        if isinstance(x, dict):
            return {str(k): jsonable(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [jsonable(v) for v in x]
        if hasattr(x, "to_dict"):
            return jsonable(x.to_dict())
        return repr(x)


def load_backend(spec: str | None):
    if not spec:
        have = sorted(p.stem for p in BACKEND_DIR.glob("*.py")) if BACKEND_DIR.is_dir() else []
        sys.exit(f"no mesher backend: pass --backend, set 'backend' in the mesh config's settings, or "
                 f"export {BACKEND_ENV}=<file.py>. Shipped: {', '.join(have) or 'none'} "
                 f"(tools/mesh/backends/README.md)")
    if "/" not in spec and not spec.endswith(".py"):
        path = BACKEND_DIR / f"{spec}.py"
    else:
        path = Path(proj_path(spec))
    if not path.is_file():
        sys.exit(f"mesher backend {path} not found")
    mod_spec = importlib.util.spec_from_file_location(f"mesh_backend_{path.stem}", path)
    mod = importlib.util.module_from_spec(mod_spec)
    mod_spec.loader.exec_module(mod)
    for attr in ("NAME", "version", "build"):
        if not hasattr(mod, attr):
            sys.exit(f"mesher backend {path} has no {attr} (tools/mesh/backends/README.md)")
    mod.__file__ = str(path)
    return mod


def load_hook(spec: str):
    path = HOOK_DIR / f"{spec}.py" if "/" not in spec and not spec.endswith(".py") else Path(proj_path(spec))
    if not path.is_file():
        sys.exit(f"mesh hook {path} not found")
    mod_spec = importlib.util.spec_from_file_location(f"mesh_hook_{path.stem}", path)
    mod = importlib.util.module_from_spec(mod_spec)
    mod_spec.loader.exec_module(mod)
    if not (hasattr(mod, "before_mesh") or hasattr(mod, "after_mesh")):
        sys.exit(f"mesh hook {path} defines neither before_mesh nor after_mesh (tools/mesh/hooks/README.md)")
    mod.NAME = getattr(mod, "NAME", path.stem)
    mod.__file__ = str(path)
    return mod


def find_geometry(given) -> Path:
    if given:
        p = Path(proj_path(given))
        if not p.is_file():
            sys.exit(f"geometry {p} not found")
        return p
    main = PROJECT_ROOT / "geom" / "main"
    cands = [p for p in sorted(main.iterdir()) if p.suffix.lower() in GEOM_EXT] if main.is_dir() else []
    if len(cands) != 1:
        sys.exit(f"give --geom: geom/main/ holds {len(cands)} geometry files "
                 f"({', '.join(p.name for p in cands) or 'none'})")
    return cands[0]


def auto_name(stem_src: str, mesh: dict) -> str:
    stem = re.sub(r"[^A-Za-z0-9]+", "", stem_src).lower()[:16] or "mesh"
    region = mesh.get("region")
    parts = [stem, {"external": "ext", "internal": "int", "both": "both"}.get(region, "reg")]
    parts.append(f"base{mesh['base_cells']}" if mesh.get("base_cells") else "basedef")
    parts.append(f"wall{mesh['wall_level']}" if mesh.get("wall_level") is not None else "walldef")
    er = mesh.get("edge_refinement")
    if er and (er.get("sharp_edges") or er.get("thin_walls")):
        parts.append(f"edge{er.get('levels') or 1}")
    if mesh.get("refinement_regions"):
        parts.append(f"reg{len(mesh['refinement_regions'])}")
    bl = mesh.get("boundary_layer")
    parts.append(f"bl{bl.get('num_layers', 'x')}" if bl else "nobl")
    return "_".join(str(p) for p in parts)


# --------------------------------------------------------------------- SU2 markers --
NAME_ONLY = {"MARKER_EULER", "MARKER_FAR", "MARKER_SYM", "MARKER_SHROUD", "MARKER_INTERNAL",
             "MARKER_CUSTOM", "MARKER_ANALYZE", "MARKER_PLOTTING", "MARKER_MONITORING",
             "MARKER_DESIGNING", "MARKER_DEFORM_MESH", "MARKER_MOVING", "MARKER_ZONE_INTERFACE"}


def marker_lines(groups: list[tuple[str, list[str]]], walls: list[str],
                 periodic: list[float] | None) -> tuple[list[str], list[str]]:
    """(config lines, notes): marker names grouped under their SU2 option.
    groups: [(SU2 option, [marker names])] in patch order; walls: the wall markers."""
    by_kind: dict[str, list[str]] = {}
    for kind, ms in groups:
        if kind and ms:
            by_kind.setdefault(kind, []).extend(ms)
    lines, notes = [], []
    for kind, ms in by_kind.items():
        if kind in NAME_ONLY:
            lines.append(f"{kind}=( {', '.join(ms)} )")
        elif kind == "MARKER_HEATFLUX":
            lines.append(f"{kind}=( {', '.join(f'{m}, 0.0' for m in ms)} )")
        elif kind == "MARKER_PERIODIC":
            if len(ms) == 2 and periodic and len(periodic) == 9:
                lines.append(f"{kind}=( {ms[0]}, {ms[1]}, {', '.join(f'{v:.10g}' for v in periodic)} )")
            else:
                notes.append(f"{kind}: {ms} -- needs exactly two markers (one per side) and "
                             f"SETTINGS['periodic_transform']; set it in the config")
        else:
            notes.append(f"{kind}: {', '.join(ms)} -- needs values; set this option in the config")
    if walls:
        lines.append(f"MARKER_PLOTTING=( {', '.join(walls)} )")
        lines.append(f"MARKER_MONITORING=( {', '.join(walls)} )")
    return lines, notes


def run_post_step(py: str, args: list) -> None:
    py = os.path.expanduser(py)
    log(f"$ {Path(py).name} {' '.join(str(a) for a in args)}")
    r = subprocess.run([py, *map(str, args)], capture_output=True, text=True)
    if r.stdout.strip():
        print(r.stdout.rstrip()[-3000:])
    if r.returncode != 0:
        print(r.stderr[-3000:], file=sys.stderr)
        raise RuntimeError(f"{Path(args[0]).name} failed (exit {r.returncode})")


def print_markers(mesh: str) -> int:
    p = Path(proj_path(mesh))
    stem = p.name
    for ext in sorted(set(FORMAT_EXT.values()), key=len, reverse=True):
        if stem.endswith(ext):
            stem = stem[: -len(ext)]
            break
    rec = p.with_name(stem + ".json")
    if not rec.is_file():
        sys.exit(f"no mesh record {rec}")
    for line in json.loads(rec.read_text()).get("su2_marker_lines", []):
        print(line)
    return 0


def check_mesh(mesh: dict) -> None:
    """Catch mistakes in the description before the backend sees it."""
    unknown = set(mesh) - set(MESH)
    if unknown:
        sys.exit(f"unknown mesh key(s) {sorted(unknown)}; known: {list(MESH)}")
    names = set()
    for i, p in enumerate(mesh.get("patches") or []):
        if not p.get("name"):
            sys.exit(f"patch {i} has no name")
        if p["name"] in names:
            sys.exit(f"patch name {p['name']} used twice")
        names.add(p["name"])
        if bool(p.get("faces")) == bool(p.get("surface")):
            sys.exit(f"patch {p['name']}: give exactly one of 'faces' and 'surface'")
        bad = set(p.get("faces") or []) - {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}
        if bad:
            sys.exit(f"patch {p['name']}: unknown box faces {sorted(bad)}")


# ---------------------------------------------------------------------------- main --
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geom", default=None, help="geometry file (default SETTINGS / geom/main/)")
    ap.add_argument("--name", default=None, help="mesh name (default: built from the description)")
    ap.add_argument("--config", type=Path, default=None,
                    help="JSON with 'settings' / 'mesh' / 'backend_options' overrides")
    ap.add_argument("--backend", default=None, help=f"backend name or file (default: settings, ${BACKEND_ENV})")
    ap.add_argument("--mesh", action="append", default=[], metavar="KEY=JSON", help="override one MESH key")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=JSON", help="override one SETTINGS key")
    ap.add_argument("--option", action="append", default=[], metavar="KEY=JSON",
                    help="override one backend option")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true", help="overwrite mesh/<name>.* if they exist")
    ap.add_argument("--list-options", action="store_true")
    ap.add_argument("--markers", metavar="MESH", help="print the SU2 marker lines of a delivered mesh")
    a = ap.parse_args(argv)

    if a.markers:
        return print_markers(a.markers)

    settings, mesh, options = dict(SETTINGS), copy.deepcopy(MESH), {}
    default_cfg = PROJECT_ROOT / "tools" / "mesh" / "mesh_config.json"
    if a.config is None and default_cfg.is_file():
        a.config = default_cfg
        log(f"settings from {default_cfg.relative_to(PROJECT_ROOT)} (default; --config to change)")
    if a.config:
        cfg = json.loads(Path(proj_path(a.config)).read_text())
        settings.update(cfg.get("settings", {}))
        mesh.update(cfg.get("mesh", {}))
        options.update(cfg.get("backend_options", {}))
    for dest, pairs in ((settings, a.set), (mesh, a.mesh), (options, a.option)):
        for s in pairs:
            k, v = s.split("=", 1)
            dest[k] = json.loads(v)
    if a.geom:
        settings["geometry"] = a.geom
    check_mesh(mesh)

    backend = load_backend(a.backend or settings.get("backend") or os.environ.get(BACKEND_ENV))
    if a.list_options:
        print(backend.list_options() if hasattr(backend, "list_options")
              else f"{backend.NAME}: no option list (see {backend.__file__})")
        return 0

    hooks = [load_hook(h) for h in settings.get("hooks") or []]
    needs_geom = getattr(backend, "NEEDS_GEOMETRY", True)
    geom = find_geometry(settings["geometry"]) if needs_geom or settings["geometry"] else None
    stem_src = geom.stem if geom else str(options.get("name_stem") or "mesh")
    name = a.name or auto_name(stem_src, mesh)
    fmt = settings["output_format"].lower()
    out_mesh = PROJECT_ROOT / "mesh" / f"{name}{FORMAT_EXT[fmt]}"
    out_rec = PROJECT_ROOT / "mesh" / f"{name}.json"
    if (out_mesh.exists() or out_rec.exists()) and not (a.force or a.dry_run):
        sys.exit(f"mesh/{out_mesh.name} or its record exists; use --force or another --name")
    work = Path(os.path.expanduser(settings["work_root"].format(project=PROJECT_ROOT.name))) / name
    if work.exists() and settings["clean_work_dir"] and not a.dry_run:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)

    mesher_version = backend.version()
    log(f"backend {backend.NAME} ({mesher_version}); geometry "
        f"{(geom.relative_to(PROJECT_ROOT) if geom.is_relative_to(PROJECT_ROOT) else geom) if geom else '-'}")
    log(f"mesh name {name}; work folder {work}")
    job = {"geometry": geom, "mesh": resolve_paths(mesh), "options": options, "work_dir": work,
           "name": name, "output_format": fmt, "dry_run": a.dry_run, "project_root": PROJECT_ROOT,
           "settings": dict(settings), "log": log,
           "run_python": lambda args: run_post_step(settings["prep_python"], args)}
    hook_info = {}
    for h in hooks:
        job["hook_options"] = (settings.get("hook_options") or {}).get(h.NAME, {})
        if hasattr(h, "before_mesh"):
            hook_info[h.NAME] = {"before_mesh": h.before_mesh(job) or {}}
            log(f"hook {h.NAME}: before_mesh done")
    job.pop("hook_options", None)
    t0 = time.time()
    res = backend.build(job) or {}
    wall = time.time() - t0

    if a.dry_run:
        log("dry run: description accepted; not meshing")
        print(json.dumps({"name": name, "backend": backend.NAME, "geometry": str(geom), "output": str(out_mesh),
                          "mesh": {k: v for k, v in mesh.items() if v not in (None, [])},
                          "backend_options": options, "hooks": jsonable(hook_info),
                          "plan": jsonable(res.get("plan"))},
                         indent=1, default=str))
        return 0

    ok = bool(res.get("ok"))
    log(f"backend returned {ok} after {wall:.0f} s")
    for h in hooks:
        if ok and res.get("product") and Path(res["product"]).exists() and hasattr(h, "after_mesh"):
            job["hook_options"] = (settings.get("hook_options") or {}).get(h.NAME, {})
            try:
                out = h.after_mesh(job, res) or {}
            except (RuntimeError, OSError, KeyError, ValueError) as e:
                log(f"hook {h.NAME}: after_mesh failed: {e}")
                ok, out = False, {"error": repr(e)}
            for k in ("product", "periodic_transform", "axis_origin", "axis_dir"):
                if out.get(k) is not None:
                    res[k] = out[k]
            hook_info.setdefault(h.NAME, {})["after_mesh"] = out
            log(f"hook {h.NAME}: after_mesh done")
    product = res.get("product")

    patches = mesh.get("patches") or []
    sfx = settings.get("marker_suffix") or ""
    p_name = {p["name"]: p["name"] + sfx for p in patches}
    wall_name = (settings.get("wall_name") or "wall") + sfx
    wall_split = settings.get("wall_split")
    if wall_split and sfx:
        wall_split = {rule: {k: (v + sfx if k in ("hub", "casing", "other") else v) for k, v in args.items()}
                      for rule, args in wall_split.items()}
    split_names = ([n for rule in wall_split.values() for n in (rule.get("hub"), rule.get("casing"),
                                                                 rule.get("other")) if n]
                   if wall_split else [])

    delivered, prep_info = None, {}
    periodic = settings.get("periodic_transform")
    if periodic is None and res.get("periodic_transform"):
        periodic = [float(v) for v in res["periodic_transform"]]
        periodic[:3] = [v * float(settings.get("prep_scale") or 1.0) for v in periodic[:3]]
    axis_origin = settings.get("axis_origin") or res.get("axis_origin")
    axis_dir = settings.get("axis_dir") or res.get("axis_dir")
    if ok and product and Path(product).exists() and fmt == "cgns" and settings.get("su2_prep"):
        out_mesh.parent.mkdir(exist_ok=True)
        tools = PROJECT_ROOT / "tools"
        try:
            pmap = {}
            for pname, srcs in (res.get("patch_sources") or {}).items():
                for s in srcs:
                    pmap[s] = p_name.get(pname, pname + sfx)
            for s in res.get("wall_sources") or []:
                pmap[s] = wall_split if wall_split else wall_name
            mp = work / "su2_patch_map.json"
            mp.write_text(json.dumps({"patches": pmap}, indent=1))
            args = [tools / "mesh" / "su2_mesh_prep.py", product, out_mesh, "--map", mp,
                    "--scale", settings.get("prep_scale") or 1.0, "--report", work / "su2_prep.json"]
            if axis_origin:
                args += ["--axis-origin", *axis_origin]
            if axis_dir:
                args += ["--axis-dir", *axis_dir]
            run_post_step(settings["prep_python"], args)
            prep_info.update(json.loads((work / "su2_prep.json").read_text()))
            delivered = out_mesh
        except (RuntimeError, OSError, KeyError, ValueError) as e:
            log(f"post-processing failed: {e}")
            prep_info["error"] = repr(e)
    elif ok and product and Path(product).exists():
        out_mesh.parent.mkdir(exist_ok=True)
        if fmt == "openfoam" and Path(product).is_dir():
            with tarfile.open(out_mesh, "w:gz") as t:
                t.add(product, arcname="polyMesh")
        else:
            shutil.copy2(product, out_mesh)
            mapbc = Path(product).with_name(Path(product).name.replace(".lb8.ugrid", ".mapbc"))
            if fmt in ("aflr3_ugrid", "ugrid") and mapbc.exists():
                shutil.copy2(mapbc, out_mesh.with_name(f"{name}.mapbc"))
        delivered = out_mesh

    # marker names per patch: after su2_prep the patch names; else the mesher's own sections
    if delivered and prep_info.get("markers"):
        markers = prep_info["markers"]
        names = {p["name"]: [p_name[p["name"]]] for p in patches if p_name[p["name"]] in markers}
        walls = [m for m in split_names if m in markers] if wall_split else \
                ([wall_name] if wall_name in markers else [])
    else:
        raw = res.get("raw_sections") or {}
        names = {p["name"]: list(raw.get(p["name"], [])) for p in patches}
        walls = list(raw.get("__wall__", []))
        markers = sorted({m for v in names.values() for m in v} | set(walls))
    groups = [(p.get("su2"), names.get(p["name"], [])) for p in patches]
    if settings.get("wall_marker"):
        groups.append((settings["wall_marker"], walls))
    lines, notes = marker_lines(groups, walls if settings.get("wall_marker") else [], periodic) \
        if markers else ([], [])

    rec = {
        "name": name, "ok": bool(ok and delivered), "created": dt.datetime.now().isoformat(timespec="seconds"),
        "mesher": {"backend": backend.NAME, "version": mesher_version, "file": backend.__file__},
        "geometry": str(geom) if geom else None, "wall_time_s": round(wall, 1), "work_dir": str(work),
        "raw_mesh": product, "delivered": str(delivered) if delivered else None,
        "settings": settings, "mesh": {k: v for k, v in mesh.items() if v not in (None, [])},
        "backend_options": options,
        "hooks": {h.NAME: {"file": h.__file__, **hook_info.get(h.NAME, {})} for h in hooks},
        "stats": res.get("stats") or {}, "quality": res.get("quality") or {},
        "patch_face_counts": res.get("patch_face_counts"), "checks": res.get("checks") or {},
        "backend_report": res.get("details") or {},
        "su2_prep": prep_info,
        "su2_markers": markers, "su2_marker_kinds": {p["name"]: p.get("su2") for p in patches} |
                                                    {"__wall__": settings.get("wall_marker")},
        "su2_marker_names": names | {"__wall__": walls},
        "su2_marker_lines": lines, "su2_marker_notes": notes,
    }
    out_rec.parent.mkdir(exist_ok=True)
    out_rec.write_text(json.dumps(jsonable(rec), indent=1, default=str))

    # ----- summary
    q, st = rec["quality"], rec["stats"]
    print("\n" + "=" * 70)
    print(f"mesh      : {delivered.relative_to(PROJECT_ROOT) if delivered else 'NOT DELIVERED'}")
    print(f"record    : {out_rec.relative_to(PROJECT_ROOT)}")
    print(f"cells     : {st.get('cells')}   points: {st.get('points')}   time: {wall:.0f} s")
    if q:
        print(f"quality   : sj_min {q.get('sj_min')}  neg cells {q.get('sj_neg_cells')}  "
              f"skew max {q.get('skewness_max')}  non-ortho max {q.get('non_ortho_max')} deg")
    print(f"patches   : {rec['patch_face_counts']}")
    for k, v in rec["checks"].items():
        print(f"check     : {k}: {v}")
    if prep_info.get("check"):
        print(f"su2 prep  : markers {prep_info.get('markers')}  scale {prep_info.get('scale')}  "
              f"boundary check {'OK' if prep_info['check'].get('ok') else prep_info['check']}")
    if lines and delivered:
        print("SU2 config lines (also: --markers " + str(delivered.relative_to(PROJECT_ROOT)) + "):")
        for line in lines:
            print("    " + line)
    for n in notes:
        print("    note: " + n)
    print("=" * 70)
    if not ok:
        print(f"meshing failed: {res.get('error') or 'see the backend log'}; work folder {work}", file=sys.stderr)
    elif not delivered:
        print(f"meshed, but not delivered: {prep_info.get('error') or 'a step after meshing failed (see above)'}; "
              f"work folder {work}", file=sys.stderr)
    return 0 if rec["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
