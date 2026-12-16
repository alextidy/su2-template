---

# Class: turbomachinery (blade rows and stages)

This project was created with `new_project.sh --class turbomachinery`. Everything above this
line (the general rules) still applies. This part says what the class adds or changes, and
what is specific to blade rows: one periodic passage per row, run in a rotating frame,
judged by mass flow, pressure ratio and efficiency.

## T1. What the class provides

| File | Replaces / adds | Purpose |
|---|---|---|
| `tools/mesh/mesh_config.json` | adds (read by default) | Meshes one passage: the fluid domain `geom/main/passage.stl` (region internal, mm), patches Inlet / Outlet / PeriodicLow / PeriodicHigh selected by STLs in `geom/patch/`; the wall is split by radius into Hub / Casing / Blade (`wall_split`), scaled mm → m (`prep_scale 0.001`), `periodic_transform` = the passage angle about z. |
| `sim/template/base_config.cfg` | replaces | Single row, steady RANS (SA) in the rotating frame (`GRID_MOVEMENT= ROTATING_FRAME`, `ROTATION_RATE` about z), total conditions at the inlet, static pressure at the outlet, rotational periodicity, `MARKER_SHROUD` (casing at rest in the absolute frame), `MARKER_ANALYZE` on Inlet/Outlet (mass-flux averages of Pt, Tt and mass flow in the history). `[set]` values are placeholders. |
| `sim/template/stage_config.cfg`, `stage_zone_1.cfg`, `stage_zone_2.cfg` | add | Rotor–stator stage: multizone master (shared physics, every marker, `MARKER_TURBOMACHINERY`, mixing plane, Giles BCs, `TURBO_PERF`) and one config per row (grid motion, mesh). |
| `tools/run/inlet_profile.py` | adds | Radial inlet profile (Pt, Tt, flow direction) from a measured survey, written into SU2's inlet-file format (`SPECIFIED_INLET_PROFILE`). |
| `tools/postprocess/turbo_performance.py` | adds | Mass flow (annulus), corrected mass flow, PR, TR, isentropic efficiency (compressor or turbine), mass-flow imbalance, SU2's `TURBO_PERF` columns; the characteristic (PR and η against corrected mass flow) for a speedline. |
| `tools/postprocess/spanwise_profiles.py` | adds | Pitch-averaged radial profiles (mass-averaged Pt, Tt, flow angle; area-averaged p) at axial stations from `flow.vtu`, against measured radial surveys. |

## T2. Workflow (one blade row)

```bash
# 1. geometry (mm, axis +z): the passage's fluid domain and its boundary surfaces
cp <passage>.stl geom/main/passage.stl
cp inlet.stl outlet.stl periodic_low.stl periodic_high.stl geom/patch/
# 2. mesh (tools/mesh/mesh_config.json; set periodic_transform to the passage angle)
<mesher python> tools/mesh/generate_mesh.py --dry-run      # backend: $SU2T_MESH_BACKEND
<mesher python> tools/mesh/generate_mesh.py
# the exact marker lines of this mesh
python3 tools/mesh/generate_mesh.py --markers mesh/<mesh>.cgns > sim/template/<row>_markers.set
# 3. first-order start-up, then second order from it
tools/run/run.sh <row>_o1 --mesh mesh/<mesh>.cgns --set-file sim/template/<row>_markers.set \
    --np 8 MUSCL_FLOW=NO ITER=500 --monitor 10
tools/run/run.sh <row>_o2 --mesh mesh/<mesh>.cgns --set-file sim/template/<row>_markers.set \
    --np 8 --restart-from <row>_o1 --monitor 10
# 4. speedline: back pressure raised point by point, each from the previous
tools/run/sweep.sh <row>_sl --var P=100000,104000,108000,112000 --chain --stop-on-fail \
    --mesh mesh/<mesh>.cgns --set-file sim/template/<row>_markers.set --np 8 --restart-from <row>_o2 \
    "MARKER_OUTLET=( Outlet, {P} )"
# 5. performance and profiles
~/dev/SU2/.venv/bin/python tools/postprocess/turbo_performance.py 'sim/<row>_sl_P*' --ref docs/experiment/<map>.csv
~/dev/SU2/.venv/bin/python tools/postprocess/spanwise_profiles.py sim/<run> \
    --station Station1=<z1> --station Station2=<z2> \
    --exp Station1=docs/experiment/<survey_1>.csv \
    --exp Station2=docs/experiment/<survey_2>.csv \
    --exp-cols r=r_cm,pt=ptotal_over_pref,tt=ttotal_over_tref,ps=pstatic_over_pref,angle=flow_angle_deg \
    --exp-scale r=0.01,pt=101325,tt=288.15,ps=101325
```

## T3. Conventions specific to this class

- **Axis.** The rotation axis is +z through the origin in the mesh (metres) and in the
  configs (`ROTATION_RATE= 0 0 ω`, `MARKER_PERIODIC` rotation about z). Move the CAD
  onto that axis before meshing; the post-processing scripts assume +z through the origin.
- **Passage geometry.** `geom/main/passage.stl` is the closed fluid volume of one passage
  (or of `passages` blade pitches): hub and casing surfaces, the blade surfaces, the two
  periodic sides and the axial inlet and outlet. The periodic sides must be exact copies
  of each other turned by the passage angle (SU2 matches their points). For a stage, keep
  one folder per row (`geom/main/<row>/`, `geom/patch/<row>/`).
- **Marker names.** Inlet, Outlet, PeriodicLow, PeriodicHigh, Hub, Casing, Blade. For a stage,
  mesh each row with `--set marker_suffix='"_R"'` (rotor) / `'"_S"'` (stator) so every name
  is unique across zones (Inlet_R, ..., Blade_S), as `stage_config.cfg` expects.
- **Wall split.** The wall (every face no patch claims, in one or several mesher patches) is
  split together by `split_radial` into Hub
  (r near the hub radius at that z), Casing (near the casing radius) and Blade (the rest),
  with `tol` / `dz` / `band` in mesh units before scaling. Check the face counts printed by
  the generator: a few Hub/Casing faces counted as Blade near the fillets do no harm; whole
  end-walls in the wrong marker do (shroud motion, `MARKER_SHROUD`).
- **Periodic angle.** `MARKER_PERIODIC` is the passage angle (`passages × 360 / blades`)
  about z through the origin (`periodic_transform`); `generate_mesh.py --markers` prints it.
  Low → High must be the rotation direction SU2 expects; if SU2 reports unmatched periodic
  points, swap the two names or the sign of the angle.
- **With the gmsh backend.** Give the passage as CAD (`--set geometry='"geom/main/passage.step"'`):
  the two periodic sides are then meshed node for node (`periodic_transform` also drives
  the meshing). From an STL the sides are rebuilt in pieces that need not match, and the
  periodic mesh is refused. Gmsh makes tetrahedra without prism layers: resolve the walls
  with `wall_level` (or use a wall-function setup).
- **Mesh checks.** Check the boundary check of `su2_mesh_prep`, the marker face counts and
  the periodic sides (equal face counts on PeriodicLow and PeriodicHigh).
- **Inlet profile.** A measured radial inlet profile replaces the uniform total conditions:
  probe SU2's inlet template with a 1-iteration run (`SPECIFIED_INLET_PROFILE=YES
  INLET_FILENAME=inlet.dat ITER=1` writes `example_inlet.dat`), fill it with
  `tools/run/inlet_profile.py` into `sim/template/<row>_inlet.dat`, and run with
  `SPECIFIED_INLET_PROFILE=YES INLET_FILENAME=../template/<row>_inlet.dat`. Inlet files are
  run inputs: they live in `sim/template/` like the base config, and are re-probed after a
  remesh (rows follow the mesh nodes).
- **Start-up.** Start first order (`MUSCL_FLOW=NO`) with a low CFL and at an outlet pressure
  below the target; raise it in steps (`sweep.sh --chain`). Starting at a high back pressure
  stalls the rotor. The first 50 iterations are a transient: the monitor does not raise
  divergence or stall alerts before row 50.
- **Convergence.** Judge by the mass-flow imbalance between Inlet and Outlet
  (`Avg_Massflow(...)`, reported by the monitor and `turbo_performance.py`; below 0.5 %), the
  drift of PR and η over the last few hundred iterations, and the residual drop. Near stall
  a steady run may not converge at all: that marks the end of the speedline.
- **Mass flow.** History mass flows are per passage (negative at the outlet); the
  post-processing multiplies by blades / passages from the `MARKER_PERIODIC` angle.
  Corrected mass flow uses 101325 Pa / 288.15 K.

## T4. Stages (multizone)

`stage_config.cfg` is the master; `CONFIG_LIST` names the zone configs. `run.sh` copies the
zone configs into the run folder, `--zone-mesh ZONE.cfg=FILE` sets each row's mesh, and
`ZONE.cfg:KEY=VALUE` changes one zone:

```bash
tools/run/run.sh stage_o1 --cfg sim/template/stage_config.cfg \
    --zone-mesh stage_zone_1.cfg=mesh/<rotor>.cgns --zone-mesh stage_zone_2.cfg=mesh/<stator>.cgns \
    --np 8 MUSCL_FLOW=NO OUTER_ITER=500 stage_zone_1.cfg:ROTATION_RATE="0 0 -1000" --monitor 10
```

- The two rows meet at the mixing plane: the rotor's Outlet and the stator's Inlet on the
  same axial plane with the same radial extent (the rotor passage's z-max = the stator
  passage's z-min).
- Boundary conditions are Giles (`MARKER_GILES`) on the stage inlet, outlet and both sides
  of the mixing plane; SU2 writes the stage performance (`TURBO_PERF`) to the history and
  per-row spanwise files to `sim/<run>/TURBOMACHINERY/`.
- SU2 names the multizone history after the master config (`config.csv`), with `bgs[...][zone]`
  residuals and `Outer_Iter`; `resids.py` and the monitor find it and use these automatically.
- Check the first run's log for marker and interface errors.
