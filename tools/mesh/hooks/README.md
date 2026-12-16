# Mesh hooks

A hook adapts the mesh step of `tools/mesh/generate_mesh.py` to a geometry workflow without
touching the driver or the backend: for example, meshing a geometry in transformed
coordinates and mapping the mesh back to physical space before the SU2 preparation.
The template ships no hooks; overlays (`new_project.sh --overlay`) may add some here.

Turn hooks on in the mesh config, in order:

```json
"settings": {
  "hooks": ["my_hook"],
  "hook_options": {"my_hook": {"some_option": 1}}
}
```

A name without `/` that does not end in `.py` is `tools/mesh/hooks/<name>.py`; anything else is
a path (relative to the project root, `~` allowed).

## Interface

A hook is a Python file that defines `NAME` (optional; default the file name) and one or both
of these functions:

| Function | Called | May |
|---|---|---|
| `before_mesh(job)` | after the description is checked, before the backend runs (also in `--dry-run`) | change `job["mesh"]` (e.g. set `domain` to `{"bounds": ...}`), check files, return a dict for the record |
| `after_mesh(job, result)` | after a successful backend run, before `su2_prep` | rewrite the raw mesh and return a dict; the keys `product` (the new raw mesh path), `periodic_transform`, `axis_origin`, `axis_dir` replace the backend's; everything returned goes in the record under `hooks` |

`job` is the backend's job (`tools/mesh/backends/README.md`) plus `hook_options` (this hook's
options) and `run_python(args)`, which runs a script with `prep_python` (h5py + numpy) and
raises `RuntimeError` on failure. `result` is what the backend returned. An exception from
`after_mesh` marks the mesh as failed; the work folder is kept.
