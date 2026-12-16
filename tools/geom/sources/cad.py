"""
Geometry source "cad": one CAD or surface file brought into the project.

    python3 tools/geom/import_geometry.py cad FILE [--role main|patch|refinement] [--as NAME]
                                          [--stl [--mesh-size H] [--min-size h]]

Without --stl the file is copied as it is to geom/<role>/ (meshers that read CAD take it from
there). With --stl it is tessellated with gmsh (the `gmsh` command, or the gmsh module of
the Python running this script) into geom/<role>/<stem>.stl, and the original goes to
geom/<role>/cad/ so geom/main/ still holds one meshing geometry. --mesh-size / --min-size set
gmsh's largest / smallest triangle edge in the CAD's units: keep them well below the smallest
feature the mesh must see. Units are not changed: a mm CAD stays in mm (set prep_scale when
meshing).
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

NAME = "cad"
DESCRIPTION = "a CAD or surface file (STEP, IGES, BREP, STL, OBJ, ...), copied or tessellated to STL"
CAD_EXT = {".step", ".stp", ".iges", ".igs", ".brep", ".brp"}


def _gmsh() -> list[str] | None:
    if shutil.which("gmsh"):
        return ["gmsh"]
    try:
        import gmsh  # noqa: F401
        return None   # module available; used through the API
    except ImportError:
        raise RuntimeError("--stl needs gmsh: the `gmsh` command or the gmsh Python module")


def version() -> str:
    if shutil.which("gmsh"):
        r = subprocess.run(["gmsh", "--version"], capture_output=True, text=True)
        return f"gmsh {(r.stdout or r.stderr).strip()}"
    return "copy only (no gmsh command)"


def add_arguments(ap) -> None:
    ap.add_argument("file", type=Path, help="the CAD or surface file")
    ap.add_argument("--role", default="main", choices=["main", "patch", "refinement"])
    ap.add_argument("--as", dest="as_name", default=None, help="file name in the project (default: the same)")
    ap.add_argument("--stl", action="store_true", help="tessellate a CAD file to STL with gmsh")
    ap.add_argument("--mesh-size", type=float, default=None, help="largest triangle edge (CAD units)")
    ap.add_argument("--min-size", type=float, default=None, help="smallest triangle edge (CAD units)")


def tessellate(src: Path, out: Path, hmax, hmin, log) -> None:
    cmd = _gmsh()
    if cmd:
        args = cmd + [str(src), "-2", "-format", "stl", "-o", str(out)]
        if hmax:
            args += ["-clmax", str(hmax)]
        if hmin:
            args += ["-clmin", str(hmin)]
        log("$ " + " ".join(args))
        r = subprocess.run(args, capture_output=True, text=True)
        if r.returncode != 0 or not out.is_file():
            raise RuntimeError(f"gmsh failed: {(r.stderr or r.stdout)[-1500:]}")
        return
    import gmsh
    gmsh.initialize()
    try:
        gmsh.model.occ.importShapes(str(src))
        gmsh.model.occ.synchronize()
        if hmax:
            gmsh.option.setNumber("Mesh.MeshSizeMax", hmax)
        if hmin:
            gmsh.option.setNumber("Mesh.MeshSizeMin", hmin)
        gmsh.model.mesh.generate(2)
        gmsh.write(str(out))
    finally:
        gmsh.finalize()


def run(a, ctx) -> dict:
    src = Path(a.file).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"{src} not found")
    name = a.as_name or src.name
    details = {"input_suffix": src.suffix.lower()}
    if not a.stl:
        dst = ctx.place(src, a.role, name, "copied as is")
        return {"name": Path(name).stem, "details": details,
                "next": [f"mesh it: tools/mesh/generate_mesh.py --geom {dst.relative_to(ctx.project_root)}"]
                if a.role == "main" else []}
    if src.suffix.lower() not in CAD_EXT:
        raise ValueError(f"--stl tessellates CAD files ({', '.join(sorted(CAD_EXT))}), not {src.suffix}")
    ctx.place(src, a.role, f"cad/{name}", "original CAD")
    stl_name = Path(name).with_suffix(".stl").name
    if ctx.dry_run:
        ctx.log(f"would tessellate to {ctx.dest(a.role, stl_name).relative_to(ctx.project_root)}")
        return {"name": Path(name).stem, "details": details}
    ctx.work_dir.mkdir(parents=True, exist_ok=True)
    tmp = ctx.work_dir / stl_name
    tessellate(src, tmp, a.mesh_size, a.min_size, ctx.log)
    details |= {"tessellated": True, "mesh_size": a.mesh_size, "min_size": a.min_size}
    ctx.place(tmp, a.role, stl_name, f"tessellated by gmsh from cad/{name}")
    return {"name": Path(name).stem, "details": details}
