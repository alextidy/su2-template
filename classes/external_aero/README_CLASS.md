---

# Class: external aerodynamics

This project was created with `new_project.sh --class external_aero`. Everything above this
line (the general rules) still applies. This part says what the class adds or changes, and
what is specific to a body in an external flow (wings, aircraft, vehicles, bluff bodies).

## C1. What the class provides

| File | Replaces / adds | Purpose |
|---|---|---|
| `sim/template/base_config.cfg` | replaces | Steady RANS (SA) about a body: free stream from Mach, AoA, sideslip, Reynolds number and temperature (`INIT_OPTION= REYNOLDS`); reference length, area and moment centre; markers `wall` (adiabatic no-slip, `MARKER_HEATFLUX`), `farfield` (`MARKER_FAR`), `symmetry` (`MARKER_SYM`); JST, CFL adaptation, force output (`AERO_COEFF`, `SURFACE_CSV`, `WRT_FORCES_BREAKDOWN`). Values marked `[example]` are the M6 case, in metres. |
| `tools/mesh/mesh_config.json` | adds (read by default) | Mesh settings for a body in a box: region external (fluid outside the body), the box sized in multiples of the body (`body_lengths`), one symmetry face, the other five faces far field, wall refinement level and edge refinement. |
| `tools/postprocess/aero_coefficients.py` | adds | Converged coefficients (mean and spread of the last N rows) for one or many runs; polars (CL, CD, CM against AoA / Mach..., and CL against CD) when the runs form a series; `--ref` overlays reference data. |
| `tools/postprocess/surface_cp.py` | adds | Cp along sections of the body at given stations (fraction of span or absolute coordinate), cut from `surface_flow.vtu`; overlays measured Cp (CSV or Tecplot, `--exp-cols`), prints the rms difference per station. |

## C2. Workflow

```bash
# geometry: the body (STEP/IGES/STL), half model cut at the symmetry plane
cp <body>.stp geom/main/
# mesh: tools/mesh/mesh_config.json is read by default
<mesher python> tools/mesh/generate_mesh.py --dry-run      # backend: $SU2T_MESH_BACKEND
<mesher python> tools/mesh/generate_mesh.py
# base config: Mach, AoA, Re, T, reference values (sim/template/base_config.cfg)
tools/run/run.sh rans_M0.8_A2_b30w5 --mesh mesh/<mesh>.cgns --np 8 --monitor 10
# polar: one run per AoA, each restarted from the previous
tools/run/sweep.sh wing_rans --var AOA=0,2,4,6 --chain --mesh mesh/<mesh>.cgns --np 8
~/dev/SU2/.venv/bin/python tools/postprocess/aero_coefficients.py 'sim/wing_rans_AOA*' --ref docs/experiment/<polar>.csv
~/dev/SU2/.venv/bin/python tools/postprocess/surface_cp.py sim/<run> --stations 0.2,0.5,0.8,0.95 \
    --axis y --exp docs/experiment/<cp data> --exp-cols station=Section,x=X/L,cp=CP
```

## C3. What is specific to this class

- **Units.** CAD is usually in mm. Meshers usually write the mesh in the CAD's units
  (`geometry_unit` only tells the mesher the unit); `prep_scale: 0.001` in `mesh_config.json` converts the mesh to
  metres in `su2_mesh_prep.py`, so the SI reference values in the base config apply. With a
  mesh in mm and the config in metres, SU2 runs but the Reynolds number and the coefficients
  are wrong by large factors (CL of order 10⁵ is the symptom). Check the bounding box with
  `su2_mesh_prep.py mesh/<mesh>.cgns --list`.
- **Reference values.** `REF_LENGTH` (mean aerodynamic chord), `REF_AREA` (the area of the
  half model for a half model), `REF_ORIGIN_MOMENT_*` and `REYNOLDS_LENGTH` set the
  coefficients; record their source in the project README.
- **Half models.** The symmetry plane must be a plane of the CAD (`"cut_planes":
  ["y=0"]` keeps the cut open there), and it must be the box face `ymin`
  (`domain` `body_lengths` with `y: [{"abs": 0.0}, k]`). AoA rotates the flow in the x–z
  plane, so the span is along y.
- **Domain size.** `body_lengths` gives each box side as k times the largest body dimension
  (default 10–20 upstream/downstream). Check sensitivity of CD to the far-field distance
  for a validation case.
- **Wall resolution.** The default mesh has no boundary layer (`_nobl`): fine for Euler and for
  a plumbing check, not for RANS skin friction or shock position. For RANS, add
  `boundary_layer` (see the `_comment` in `mesh_config.json`) and check y⁺ (the
  history column or the surface output), or use `MARKER_WALL_FUNCTIONS`.
- **Numerics.** JST is a central scheme: `MUSCL_FLOW= NO` with it (SU2 refuses YES). For
  sharper shocks switch to `ROE` with `MUSCL_FLOW= YES` and `SLOPE_LIMITER_FLOW=
  VENKATAKRISHNAN`.
- **Convergence.** Judge a run by the coefficients, not only by the residuals: the monitor
  reports CL/CD with their spread over the window; a polar point is converged when the spread
  of CL is below about 1e-4 and the residuals have dropped 5–6 orders.
- **Validation data.** Measured Cp goes in `docs/experiment/` as CSV or Tecplot ASCII; pass
  its station positions to `surface_cp.py --stations` and name its columns with `--exp-cols`.
