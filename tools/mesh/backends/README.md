# Mesher backends

`tools/mesh/generate_mesh.py` is mesher-neutral: it describes the mesh, hands the
description to a **backend** that drives one mesher, and then delivers the result to SU2
(named markers, scaling, boundary check, marker lines, record). A backend is one
Python file. Shipped here:

| Backend | What it does |
|---|---|
| `gmsh.py` | Unstructured tetrahedral meshes with Gmsh (Python API, `pip install gmsh`): CAD (OpenCASCADE, booleans, half models) or STL geometry, external or internal domains, translational and rotational periodicity, wall / edge / region size fields. No prism layers. Its docstring maps every MESH key. |
| `import_cgns.py` | Takes a single-zone CGNS mesh made elsewhere and delivers it with named markers. Needs h5py + numpy. |

To use another mesher, write a backend for it. It can live here, or anywhere outside the
project: point `generate_mesh.py` at it with
`--backend PATH`, `"backend": PATH` in the mesh config's `settings`, or
`export SU2T_MESH_BACKEND=PATH`.

## Interface

A backend module defines:

| Name | Required | Purpose |
|---|---|---|
| `NAME` | yes | Short name, written into the mesh record. |
| `version()` | yes | The mesher's version string, written into the record. |
| `build(job)` | yes | Makes the mesh (or, with `job["dry_run"]`, only checks the description). |
| `NEEDS_GEOMETRY` | no | `False` if the backend needs no geometry file (default `True`). |
| `list_options()` | no | Text printed by `generate_mesh.py --list-options`: the backend's own options. |

`job` holds:

| Key | Value |
|---|---|
| `geometry` | `Path` of the geometry file (or `None`) |
| `mesh` | the mesh description (`MESH` in `generate_mesh.py`, merged with the config), relative file paths already made absolute |
| `options` | the config's `backend_options`, unchanged |
| `work_dir` | an empty folder outside the project for the backend's files |
| `name` | the mesh name |
| `output_format` | `cgns`, `openfoam`, `fluent`, `vtk`, `inp` or `aflr3_ugrid` |
| `dry_run` | `True`: check, build what can be built without meshing, return `{"plan": ...}` |
| `project_root`, `settings`, `log` | project root `Path`, a copy of the delivery settings, a logging function |

`build` returns a dict:

| Key | Value |
|---|---|
| `ok` | `True` if a mesh was made |
| `product` | path of the mesh file (an OpenFOAM `polyMesh` folder for `openfoam`) |
| `patch_sources` | `{patch name: [CGNS ZoneBC or element-section names in the product]}`: what `su2_mesh_prep.py` renames to the patch's marker |
| `wall_sources` | `[CGNS names]` that form the wall |
| `raw_sections` | `{patch name: [section names], "__wall__": [...]}`: the markers SU2 sees without `su2_prep` |
| `stats` | `{"cells": n, "points": n}` |
| `quality` | any of `sj_min`, `sj_neg_cells`, `skewness_max`, `non_ortho_max` |
| `patch_face_counts` | `{name: faces}` |
| `checks` | `{check name: verdict}`, printed in the summary |
| `periodic_transform` | optional: SU2 `MARKER_PERIODIC` transform `[cx, cy, cz, rx, ry, rz, tx, ty, tz]`, centre in mesh units (used when the settings give none) |
| `axis_origin`, `axis_dir` | optional: rotation axis in mesh units, for `wall_split` `split_radial` (used when the settings give none) |
| `details` | anything else worth keeping (JSON-serialisable); stored in the record |
| `error` | a message when `ok` is false |
| `plan` | dry run only: what would be done |

A backend maps the mesh description onto its mesher as far as the mesher allows, and states
in its docstring what it ignores. Mesher-specific settings that have no neutral form go in
`backend_options`.
