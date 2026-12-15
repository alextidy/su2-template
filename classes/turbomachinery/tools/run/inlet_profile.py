#!/usr/bin/env python3
"""
Radial inlet profile for SU2 (SPECIFIED_INLET_PROFILE): fills SU2's inlet file with total
temperature, total pressure and flow direction interpolated in radius from a measured survey.

    python3 tools/run/inlet_profile.py SU2_TEMPLATE SURVEY OUT [--cols r=..,pt=..,tt=..]
        [--scale r=..,pt=..,tt=..] [--dir 0,0,1] [--turb V ...]

    SU2_TEMPLATE  the inlet file SU2 writes itself when SPECIFIED_INLET_PROFILE= YES and
                  INLET_FILENAME does not exist yet (it writes example_<INLET_FILENAME> with
                  one row per inlet node and stops / runs with uniform values). Get it with a
                  1-iteration run:
                    tools/run/run.sh inlet_probe --mesh M ... SPECIFIED_INLET_PROFILE=YES ITER=1
                  -> sim/inlet_probe/example_inlet.dat
    SURVEY        CSV with a header row (# comment lines skipped): radius, total pressure,
                  total temperature columns (e.g. docs/experiment/<station1>.csv)
    OUT           the inlet file to write: sim/template/<name>_inlet.dat (a run input, kept
                  with the base config; runs reference it with
                  INLET_FILENAME= ../template/<name>_inlet.dat)
    --cols        survey column names (default r=r,pt=pt,tt=tt)
    --scale       factors to SI (e.g. r=0.01 for cm, pt=101325 for p/p_ref, tt=288.15)
    --dir         unit flow direction, the same at every node (default axial 0,0,1)
    --turb V ...  values of the turbulence columns, if the template has them (SA: nu_tilde;
                  SST: k, omega). Default: keep the template's values.

Radius about the z axis through the origin (the class convention); outside the survey's
range the end values are held. The node rows keep SU2's order and coordinates, so the file
matches the mesh it was probed on: re-probe after remeshing.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np


def kv(s: str) -> dict:
    return dict(x.split("=", 1) for x in s.split(",") if "=" in x) if s else {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("template", type=Path)
    ap.add_argument("survey", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cols", default="r=r,pt=pt,tt=tt")
    ap.add_argument("--scale", default="")
    ap.add_argument("--dir", default="0,0,1")
    ap.add_argument("--turb", type=float, nargs="*", default=None)
    a = ap.parse_args(argv)

    cols, scale = kv(a.cols), {k: float(v) for k, v in kv(a.scale).items()}
    lines = [l for l in a.survey.read_text().splitlines() if l.strip() and not l.lstrip().startswith("#")]
    head = [h.strip() for h in lines[0].split(",")]
    data = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    try:
        r, pt, tt = (data[:, head.index(cols[k])] * scale.get(k, 1.0) for k in ("r", "pt", "tt"))
    except (KeyError, ValueError) as e:
        sys.exit(f"survey columns {head}: {e} (set --cols)")
    o = np.argsort(r)
    r, pt, tt = r[o], pt[o], tt[o]
    d = np.array([float(v) for v in a.dir.split(",")])
    d /= np.linalg.norm(d)

    out, nodes, marker = [], 0, None
    for line in a.template.read_text().splitlines():
        t = line.split()
        if not t or line.startswith(("NMARK", "MARKER_TAG", "NROW", "NCOL", "%", "#")) or len(t) < 8:
            if line.startswith("MARKER_TAG"):
                marker = line.split("=", 1)[1].strip()
            out.append(line)
            continue
        x, y, z = map(float, t[:3])
        rad = np.hypot(x, y)
        row = [x, y, z, float(np.interp(rad, r, tt)), float(np.interp(rad, r, pt)), *d]
        extra = [float(v) for v in t[8:]]
        if a.turb is not None:
            extra = list(a.turb) + extra[len(a.turb):]
        out.append("\t".join(f"{v:.10g}" for v in row + extra))
        nodes += 1
    if not nodes:
        sys.exit(f"{a.template}: no node rows (x y z Tt Pt nx ny nz ...) found")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"wrote {a.out}: {nodes} nodes (marker {marker}); survey r {r[0]:.4g}..{r[-1]:.4g}, "
          f"Pt {pt.min():.6g}..{pt.max():.6g} Pa, Tt {tt.min():.5g}..{tt.max():.5g} K")
    return 0


if __name__ == "__main__":
    sys.exit(main())
