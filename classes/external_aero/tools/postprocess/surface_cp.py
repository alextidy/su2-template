#!/usr/bin/env python3
"""
Surface pressure coefficient along sections of a body (wing span stations, fuselage stations),
from SU2's surface output, optionally compared with measured Cp.

    python3 tools/postprocess/surface_cp.py sim/<run> [sim/<run2> ...] --stations 0.2,0.44,0.65
        [--axis y] [--normalise span|abs] [--span L] [--chord-axis x] [--up-axis z]
        [--exp FILE --exp-cols station=Section,x=X/L,cp=CP [--exp-station index|value]]
        [--name NAME]

    runs           run folders holding surface_flow.vtu (SURFACE_PARAVIEW output); several are
                   overlaid.
    --stations     section positions along --axis: fractions of the span (--normalise span,
                   default: 0 = root / symmetry plane, 1 = tip, the span being the wall's
                   extent along --axis from its minimum) or coordinates (--normalise abs).
    --axis         axis normal to the section planes (default y: spanwise on a wing whose
                   x is chordwise and z up).
    --chord-axis   chordwise axis (default x): x/c = (x - x_LE) / (x_TE - x_LE) per section.
    --up-axis      axis separating upper and lower surface (default z): a point is "upper"
                   when it lies above the straight line from leading to trailing edge.
    --exp FILE     measured Cp: a CSV (header row) or Tecplot ASCII (VARIABLES line) table.
    --exp-cols     which columns hold the station, x/c and Cp (names from the header), and
                   optionally z (tap height: > 0 = upper surface); without z each tap is
                   matched to the nearer of the two SU2 surface curves.
    --exp-station  "index": the station column counts the sections 1, 2, ... in the order of
                   --stations (e.g. a "Section" column); "value": it holds the station
                   position in the --normalise units (default index).
    --name         figure name (default: the run name, or <run1>_vs_<run2>).

Writes out/figures/<name>_cp.png (one panel per station) and prints, per station and run,
the number of surface points cut and, with --exp, the RMS of (SU2 - measured) Cp at the
taps (each surface interpolated on its own).

Example (a wing, the measured data file in docs/experiment/):
    python3 tools/postprocess/surface_cp.py sim/wing_rans \\
        --stations 0.2,0.5,0.8,0.95 \\
        --exp docs/experiment/<cp data>.dat --exp-cols station=Section,x=X/L,z=Z/L,cp=CP

Needs numpy, matplotlib and vtk (the SU2 venv has them).
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
AX = {"x": 0, "y": 1, "z": 2}


def read_surface(run: Path):
    """(points (n,3), {field: (n,)}) of surface_flow.vtu (point data)."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    f = run / "surface_flow.vtu" if run.is_dir() else run
    if not f.is_file():
        raise FileNotFoundError(f"{f} not found (OUTPUT_FILES needs SURFACE_PARAVIEW)")
    rd = vtk.vtkXMLUnstructuredGridReader()
    rd.SetFileName(str(f))
    rd.Update()
    return rd.GetOutput()


def cut(grid, axis: int, pos: float):
    """Points and Cp of the plane cut {coord[axis] = pos} of the surface grid."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    plane = vtk.vtkPlane()
    origin = [0.0, 0.0, 0.0]
    normal = [0.0, 0.0, 0.0]
    origin[axis], normal[axis] = pos, 1.0
    plane.SetOrigin(origin)
    plane.SetNormal(normal)
    c = vtk.vtkCutter()
    c.SetCutFunction(plane)
    c.SetInputData(grid)
    c.Update()
    out = c.GetOutput()
    if out.GetNumberOfPoints() == 0:
        return np.empty((0, 3)), np.empty(0)
    pts = vtk_to_numpy(out.GetPoints().GetData())
    arr = out.GetPointData().GetArray("Pressure_Coefficient")
    if arr is None:
        raise KeyError("surface_flow.vtu has no Pressure_Coefficient")
    return pts, vtk_to_numpy(arr)


def section_curves(pts, cp, chord: int, up: int):
    """x/c and Cp of the upper and lower surface of one section, sorted along the chord."""
    x, zz = pts[:, chord], pts[:, up]
    i_le, i_te = int(np.argmin(x)), int(np.argmax(x))
    xle, xte = x[i_le], x[i_te]
    xc = (x - xle) / max(xte - xle, 1e-30)
    zline = zz[i_le] + (zz[i_te] - zz[i_le]) * xc
    upper = zz >= zline
    out = {}
    for name, m in (("upper", upper), ("lower", ~upper)):
        o = np.argsort(xc[m])
        out[name] = (xc[m][o], cp[m][o])
    return out


def read_table(path: Path) -> dict[str, np.ndarray]:
    text = path.read_text(errors="replace").splitlines()
    header, rows = None, []
    if any(l.strip().upper().startswith("VARIABLES") for l in text[:20]):
        for l in text:
            s = l.strip()
            if s.upper().startswith("VARIABLES"):
                header = [h.strip().strip('"') for h in re.split(r"[,\s]+", s.split("=", 1)[1].strip()) if h.strip().strip('"')]
            elif header and s and not s.upper().startswith(("ZONE", "TITLE", "#")):
                try:
                    rows.append([float(v) for v in re.split(r"[,\s]+", s) if v])
                except ValueError:
                    pass
    else:
        rd = list(csv.reader(text))
        header = [h.strip() for h in rd[0]]
        for r in rd[1:]:
            try:
                rows.append([float(v) for v in r])
            except ValueError:
                pass
    arr = np.array([r for r in rows if len(r) == len(header)])
    return {h: arr[:, i] for i, h in enumerate(header)}


def rms_error(curves, exp_x, exp_cp, exp_upper) -> float | None:
    err = []
    for name, m in (("upper", exp_upper), ("lower", ~exp_upper)):
        xc, c = curves[name]
        if len(xc) < 5 or not m.any():
            continue
        err.append(np.interp(exp_x[m], xc, c) - exp_cp[m])
    return float(np.sqrt(np.mean(np.concatenate(err) ** 2))) if err else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--stations", required=True)
    ap.add_argument("--axis", default="y", choices="xyz")
    ap.add_argument("--normalise", default="span", choices=("span", "abs"))
    ap.add_argument("--span", type=float, default=None, help="span length (default: the wall's extent)")
    ap.add_argument("--chord-axis", default="x", choices="xyz")
    ap.add_argument("--up-axis", default="z", choices="xyz")
    ap.add_argument("--exp", type=Path, default=None)
    ap.add_argument("--exp-cols", default="station=Section,x=X/L,cp=CP")
    ap.add_argument("--exp-station", default="index", choices=("index", "value"))
    ap.add_argument("--name", default=None)
    a = ap.parse_args(argv)

    stations = [float(v) for v in a.stations.split(",")]
    axis, chord, up = AX[a.axis], AX[a.chord_axis], AX[a.up_axis]
    exp = None
    if a.exp:
        cols = dict(kv.split("=", 1) for kv in a.exp_cols.split(","))
        t = read_table(a.exp)
        missing = [v for v in cols.values() if v not in t]
        if missing:
            sys.exit(f"{a.exp}: no column(s) {missing}; has {list(t)}")
        exp = {k: t[v] for k, v in cols.items()}

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(stations)
    ncol = min(4, n)
    nrow = (n + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(4.3 * ncol, 3.6 * nrow), squeeze=False)
    axs = axs.ravel()
    for ax in axs[n:]:
        ax.set_visible(False)
    errors = {}
    for ri, run in enumerate(a.runs):
        grid = read_surface(run)
        from vtk.util.numpy_support import vtk_to_numpy
        allp = vtk_to_numpy(grid.GetPoints().GetData())
        lo, hi = allp[:, axis].min(), allp[:, axis].max()
        span = a.span or (hi - lo)
        for k, st in enumerate(stations):
            pos = lo + st * span if a.normalise == "span" else st
            pos = min(max(pos, lo + 1e-6 * span), hi - 1e-6 * span)
            pts, cp = cut(grid, axis, pos)
            ax = axs[k]
            if len(cp) < 5:
                print(f"{run.name}: station {st}: {len(cp)} points (outside the body?)")
                continue
            curves = section_curves(pts, cp, chord, up)
            for si, (sname, (xc, c)) in enumerate(curves.items()):
                ax.plot(xc, c, "-", color=f"C{ri}", lw=1.2, alpha=1.0 if si == 0 else 0.7,
                        label=run.name if (k == 0 and si == 0) else None)
            msg = f"{run.name}: station {st} ({a.axis} = {pos:.5g}): {len(cp)} points"
            if exp is not None:
                sel = (exp["station"] == (k + 1)) if a.exp_station == "index" else np.isclose(exp["station"], st)
                if sel.any():
                    ex, ec = exp["x"][sel], exp["cp"][sel]
                    # taps: upper/lower from the measured order is not known -> by the SU2 section
                    # (Cp is matched to the nearer of the two surface curves at each tap's x/c)
                    eu = np.zeros(len(ex), bool)
                    for i, (xx, cc) in enumerate(zip(ex, ec)):
                        du = abs(np.interp(xx, *curves["upper"]) - cc) if len(curves["upper"][0]) > 1 else np.inf
                        dl = abs(np.interp(xx, *curves["lower"]) - cc) if len(curves["lower"][0]) > 1 else np.inf
                        eu[i] = du <= dl
                    if "z" in exp:
                        eu = exp["z"][sel] > 0
                    e = rms_error(curves, ex, ec, eu)
                    errors[(run.name, st)] = e
                    if ri == 0:
                        ax.plot(ex, ec, "ko", mfc="none", ms=4, label="experiment" if k == 0 else None)
                    msg += f", rms dCp {e:.3f}" if e is not None else ""
            print(msg)
    for k, st in enumerate(stations):
        ax = axs[k]
        errs = [f"{errors[(r.name, st)]:.3f}" for r in a.runs if errors.get((r.name, st)) is not None]
        ax.set_title(f"{a.axis} station {st}" + (f"   rms dCp {', '.join(errs)}" if errs else ""), fontsize=9)
        ax.invert_yaxis()
        ax.set_xlabel("x/c")
        ax.set_ylabel("Cp")
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=7)
    name = a.name or "_vs_".join(r.name for r in a.runs)
    fig.suptitle(f"{name}: pressure coefficient at {len(stations)} stations")
    fig.tight_layout()
    out = PROJECT_ROOT / "out" / "figures" / f"{name}_cp.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")
    valid = [v for v in errors.values() if v is not None]
    if valid:
        print(f"mean rms dCp over stations and runs: {np.mean(valid):.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
