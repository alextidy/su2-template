
## Class: turbomachinery (docs/README.md, "Class: turbomachinery")

- Axis: rotation about +z through the origin, in the mesh (metres) and the configs; move the
  CAD onto it before meshing.
- Markers: Inlet, Outlet, PeriodicLow, PeriodicHigh, Hub, Casing, Blade (stages: suffixes
  `_R` / `_S`). Take `MARKER_PERIODIC` from `generate_mesh.py --markers`, never by hand.
- Mesh checks: equal face counts on PeriodicLow / PeriodicHigh, the Hub/Casing/Blade face
  counts of the wall split, and the boundary check of `su2_mesh_prep`.
- Start-up: first order, low CFL, outlet pressure below target; raise it in steps
  (`sweep.sh --chain`), each point from the previous. Converged: Inlet/Outlet mass-flow
  imbalance below 0.5 %, PR and efficiency steady. A run that will not converge near stall
  marks the end of the speedline.
- Performance and profiles: `tools/postprocess/turbo_performance.py`, `spanwise_profiles.py`.
