"""
Mesher backend: import a CGNS mesh made elsewhere (any mesher, by hand or by another script)
and deliver it through generate_mesh.py: named SU2 markers, SI scaling, boundary check, record.

    python3 tools/mesh/generate_mesh.py --backend import_cgns \\
        --option 'file="~/meshes/wing.cgns"' --name wing_ext_gmsh_fine

Needs h5py + numpy (the SU2 venv). The mesh must be single-zone unstructured CGNS/HDF5.

backend_options
    "file"          the CGNS mesh to import (required; relative = project root)
    "wall_sources"  patches of the file that form the wall (default: every patch that no
                    MESH patch claims)
    "name_stem"     first part of the automatic mesh name (default: the file's stem)

MESH
    Only "patches" is used. Each patch names the file's patches it takes in "sources" (ZoneBC
    or element-section names, as `su2_mesh_prep.py FILE --list` prints them), e.g.
        {"name": "farfield", "su2": "MARKER_FAR", "faces": ["xmin"], "sources": ["FarField"]}
    "faces" / "surface" are not used here, but one of them must be given (any box face will
    do) so the description stays valid for meshing backends. The other MESH keys are
    recorded but ignored, and so is the geometry.
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

NAME = "import_cgns"
NEEDS_GEOMETRY = False


def _prep():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import su2_mesh_prep            # noqa: E402 -- tools/mesh/su2_mesh_prep.py
    return su2_mesh_prep


def version() -> str:
    return "import (no mesher)"


def list_options() -> str:
    return __doc__


def build(job: dict) -> dict:
    opts, log = job["options"], job["log"]
    if not opts.get("file"):
        raise SystemExit("import_cgns: backend option 'file' (the CGNS mesh) is required")
    src = Path(str(opts["file"])).expanduser()
    if not src.is_absolute():
        src = job["project_root"] / src
    if not src.is_file():
        raise SystemExit(f"import_cgns: {src} not found")
    if job["output_format"] != "cgns":
        raise SystemExit("import_cgns delivers CGNS only (settings output_format: cgns)")

    prep = _prep()
    mesh = prep.CgnsMesh.read(src)
    have = list(mesh.patches)
    patch_sources = {}
    for p in job["mesh"].get("patches") or []:
        srcs = p.get("sources") or []
        missing = [s for s in srcs if s not in have]
        if not srcs or missing:
            raise SystemExit(f"import_cgns: patch {p['name']} needs 'sources' among the file's patches "
                             f"{have} (missing: {missing or 'none given'})")
        patch_sources[p["name"]] = srcs
    claimed = {s for v in patch_sources.values() for s in v}
    walls = opts.get("wall_sources") or [s for s in have if s not in claimed]
    plan = {"file": str(src), "file_patches": have, "patch_sources": patch_sources, "wall_sources": walls}
    log(f"import {src}: patches {have}")
    if job["dry_run"]:
        return {"plan": plan}

    dst = job["work_dir"] / f"{job['name']}.cgns"
    shutil.copy2(src, dst)
    counts = {n: int(sum(len(s.vtk) for s in secs)) for n, secs in mesh.patches.items()}
    return {
        "ok": True, "product": str(dst),
        "patch_sources": patch_sources, "wall_sources": walls,
        "raw_sections": {**{k: [s.name for v in srcs for s in mesh.patches[v]] for k, srcs in patch_sources.items()},
                         "__wall__": [s.name for v in walls for s in mesh.patches[v]]},
        "stats": {"cells": int(sum(len(s.vtk) for s in mesh.volume)), "points": int(len(mesh.coords))},
        "patch_face_counts": counts,
        "details": plan,
    }
