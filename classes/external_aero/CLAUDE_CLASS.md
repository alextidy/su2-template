
## Class: external aerodynamics (docs/README.md, "Class: external aerodynamics")

- Units: CAD is usually mm; `prep_scale: 0.001` delivers metres. A mesh left in mm with SI
  reference values gives CL of order 1e5: check the bounding box before the first run.
- Half models: the symmetry plane is a CAD plane (`cut_planes ["y=0"]`) and the box face
  `ymin`; the span is along y, AoA turns the flow in x–z. `REF_AREA` is the half-model area.
- Record the source of `REF_LENGTH`, `REF_AREA`, `REF_ORIGIN_MOMENT_*` in the README (Setup).
- JST needs `MUSCL_FLOW= NO`. Judge convergence by the CL/CD spread (below about 1e-4) as
  well as the residual drop.
- Polars: one run per AoA, each restarted from the previous (`sweep.sh`); coefficients with
  `tools/postprocess/aero_coefficients.py`, sectional Cp with `surface_cp.py`.
