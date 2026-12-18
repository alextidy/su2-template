# CLAUDE.md

Instructions for Claude Code (and other coding agents) working in this project. Claude Code
reads this file at the start of every session; keep it short and current. The full rules are
in `docs/README.md`: the project's own part first (Goal, Workflow, Setup, Progress), then the
template rules (§1–§11), then the class and overlay sections. Read the project part and
§1 *General rules* before changing files, and the section of any tool before using it.

## This project

<!-- Fill in at the first session, one line each; details belong in docs/README.md (Setup). -->
- Goal: [one line]
- Geometry and units: [file in geom/main/, unit, reference values]
- Mesher: [backend and the Python that runs generate_mesh.py]
- SU2 build: [--build NAME, or the default]
- Machine limits: [cores, memory, disk]

## Rules

- **One home per file** (tables in docs/README.md §2–§7). Nothing at the project root but the
  template's folders and this file.
- **Scripts only in `tools/<job>/`**, with a docstring header, finding the project root from
  their own path (`Path(__file__).resolve().parents[2]`); no absolute project paths.
- **Never edit generated files** (meshes, run output, figures): change the script or its
  settings and run it again.
- **Settings, not edits.** Mesh settings: `tools/mesh/mesh_config.json` (or another JSON
  passed with `--config`); run-wide settings: `sim/template/base_config.cfg`; per-run
  settings: the `run.sh` command line or a `.set` file in `sim/template/`. Before editing a
  general tool, check whether a setting does the job; if it must change, keep it general.
- **Raw sources stay unchanged** (CAD, experimental data, papers); a modified version gets a
  new name and the script that made it lives in `tools/`.
- **Names describe settings**; **marker names are meaningful**; **SU2 configs are SI** (a mm
  mesh is scaled at delivery: check with `tools/mesh/su2_mesh_prep.py mesh/<mesh>.cgns --list`).

## Commands

```bash
<mesher python> tools/mesh/generate_mesh.py --dry-run          # check the mesher calls first
<mesher python> tools/mesh/generate_mesh.py [--name N] [--mesh KEY=JSON] [--set KEY=JSON]
python3 tools/mesh/generate_mesh.py --markers mesh/<mesh>.cgns > sim/template/<mesh>_markers.set
tools/run/run.sh <run> --mesh mesh/<mesh>.cgns --set-file sim/template/<mesh>_markers.set --np N --monitor 10
tools/run/run.sh <run> --attach --monitor 10                   # re-arm a monitor
<su2 python> tools/diagnostics/resids.py sim/<run> [--status]  # plots / one-off status
python3 tools/out/report_template.py --title "..." --author "..."
```

## Running meshes and SU2

- **Memory first.** Before a large mesh or run, compare its expected memory with MemAvailable
  (SU2: about 3.8 GB per million cells for SA RANS with ILU, 3.1 GB with LU_SGS). Mesh one at
  a time.
- **Disk.** Delete failed or trial meshes, their work folders and failed runs once their
  lesson is recorded; meshes and run output are large.
- **Monitoring.** Start runs with `--monitor MIN` as a background command (in Claude Code:
  the Monitor tool). A monitor expiring or being stopped never stops SU2; stop SU2 only by
  the PIDs the monitor report shows. Alerts and what to do about them: docs/README.md §11.
- **Builds.** Choose an SU2 build with `--build NAME` (build files live outside the project,
  in `$SU2_BUILDS_DIR`); never copy SU2 builds or patches into the project.

## Record keeping

- **Reports** follow the report rules in docs/README.md §4.7: no host names, kernels,
  executable paths or build names; no internal run or mesh folder names; no script locations;
  no empty rows; only the figures the reader needs.
- Every mesh has its record `mesh/<name>.json`, every run its config header; keep both.
- After each run, turn its *auto* entry in `docs/HISTORY.md` into a short judgement.
- Update the README's **Progress** section (dated): what was run, what was found, decisions
  and their reasons. Update **Workflow** when the chain of commands changes.
