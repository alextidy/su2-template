# Geometry sources

`tools/geom/import_geometry.py SOURCE ...` brings geometry into the project through a source:
a small Python file that knows one kind of geometry origin. The template ships `cad`;
overlays (`new_project.sh --overlay`) may add more here (e.g. the output of a geometry
generator). `import_geometry.py --list` shows what a project has.

## Interface

| Name | Required | What |
|---|---|---|
| `NAME` | yes | the source name |
| `DESCRIPTION` | no | one line for `--list` and `--help` |
| `version()` | no | the source's tool version, for the record |
| `add_arguments(parser)` | yes | add the source's arguments to an `argparse` parser |
| `run(args, ctx)` | yes | put the files in place; return `{"name": record name, "details": {...}, "next": [hint lines]}` |

`ctx` gives `project_root`, `dry_run`, `force`, `log(msg)`, `work_dir` (scratch, removed
afterwards), `dest(role, name)` and `place(src, role, name=None, note="")`, which copies a file to
the role's folder and records its origin and sha256. Roles: `main` (`geom/main/`), `patch`
(`geom/patch/`), `refinement` (`geom/refinement/`), `doc` (`docs/geom/`); a name may include a
subfolder. Raise `FileNotFoundError`, `ValueError` or `RuntimeError` with a clear message on
failure. Keep exactly one meshing geometry directly in `geom/main/` (others in subfolders):
`generate_mesh.py` picks that one when no geometry is named.
