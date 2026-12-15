#!/usr/bin/env python3
"""
Pitch-averaged spanwise (radial) profiles at axial stations of a blade-row passage, from the
volume solution, optionally against measured radial surveys.

    python3 tools/postprocess/spanwise_profiles.py sim/<run> [sim/<run2> ...] --station NAME=Z [...]
        [--exp NAME=FILE ...] [--exp-cols r=..,pt=..,tt=..,ps=..,angle=..]
        [--exp-scale r=..,pt=..,tt=..,ps=..] [--ref-p P --ref-t T] [--name NAME]

    runs           run folders holding flow.vtu (VOLUME_OUTPUT with PRIMITIVE: Velocity,
                   Pressure, Temperature, Density). Several are overlaid.
    --station      an axial station: name and z (mesh units, i.e. metres after su2_prep); a
                   station on the inlet / outlet plane is moved just inside the domain.
    --exp          measured survey for a station: CSV with a header row (# comment lines
                   skipped), e.g. --exp Station1=docs/experiment/station1.csv
    --exp-cols     the CSV columns holding radius, total pressure / temperature, static
                   pressure, flow angle (deg from the meridional direction); omit what is
                   not measured. Default: r=r,pt=pt,tt=tt,ps=ps,angle=angle
    --exp-scale    factors to SI (e.g. r=0.01 for cm, pt=101325 for p/p_ref)
    --ref-p/--ref-t  plot pressures / temperatures divided by these (default 101325 / 288.15)
    --blades N     blade count (default 360 / the MARKER_PERIODIC angle of the run's config)
    --nr / --nt    radial / pitchwise samples (default 60 / 90)

Method: on the plane z = Z, an r-theta grid covering one pitch is probed in the solution; a
sample outside the meshed passage is turned by whole pitches until it falls inside (the
solution is periodic), and its velocity turned back. Per radius: Pt, Tt and the flow angle
are mass-flux averaged (weight rho * Vz), the static pressure area averaged. Totals use the
velocity SU2 writes (in a rotating frame: the absolute velocity), cp from GAMMA_VALUE and
GAS_CONSTANT of the config. Rotation axis: +z through the origin (as the class meshes are).
Also printed per station: mass flow through the annulus and the mass-averaged Pt, Tt.

Writes out/figures/<name>_spanwise.png (rows: stations; columns: Pt, Tt, ps, angle against
percent span). Needs numpy, matplotlib and vtk (SU2 venv).
"""
from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "tools" / "diagnostics"))
from resids import read_cfg  # noqa: E402

FIELDS = ["Velocity", "Temperature", "Pressure", "Density"]


def load_grid(run: Path):
    import vtk
    f = run / "flow.vtu" if run.is_dir() else run
    if not f.is_file():
        raise FileNotFoundError(f"{f} not found (OUTPUT_FILES needs PARAVIEW)")
    rd = vtk.vtkXMLUnstructuredGridReader()
    rd.SetFileName(str(f))
    rd.Update()
    return rd.GetOutput()


def probe(grid, pts: np.ndarray):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
    vp = vtk.vtkPoints()
    vp.SetData(numpy_to_vtk(np.ascontiguousarray(pts, dtype=float), deep=True))
    poly = vtk.vtkPolyData()
    poly.SetPoints(vp)
    pf = vtk.vtkProbeFilter()
    pf.SetSourceData(grid)
    pf.SetInputData(poly)
    pf.Update()
    out = pf.GetOutput()
    valid = vtk_to_numpy(out.GetPointData().GetArray(pf.GetValidPointMaskArrayName())).astype(bool)
    arrs = {}
    for n in FIELDS:
        a = out.GetPointData().GetArray(n)
        if a is None:
            raise KeyError(f"flow.vtu has no '{n}' (VOLUME_OUTPUT needs PRIMITIVE)")
        arrs[n] = vtk_to_numpy(a)
    return valid, arrs


def station_profile(grid, z: float, pitch: float, gamma: float, R: float, omega_sign: float,
                    nr: int, nt: int) -> dict:
    b = grid.GetBounds()
    zc = min(max(z, b[4] + 1e-4 * (b[5] - b[4])), b[5] - 1e-4 * (b[5] - b[4]))
    pts = None
    from vtk.util.numpy_support import vtk_to_numpy
    allp = vtk_to_numpy(grid.GetPoints().GetData())
    near = allp[np.abs(allp[:, 2] - zc) < 0.02 * (b[5] - b[4])]
    rr_all = np.hypot(near[:, 0], near[:, 1]) if len(near) else np.hypot(allp[:, 0], allp[:, 1])
    th_all = np.arctan2(near[:, 1], near[:, 0]) if len(near) else np.arctan2(allp[:, 1], allp[:, 0])
    r_lo, r_hi = rr_all.min(), rr_all.max()
    th0 = float(np.median(th_all))
    rr = r_lo + (r_hi - r_lo) * np.linspace(0.02, 0.98, nr)   # off the walls (no-slip values)
    th = th0 + np.linspace(-0.5, 0.5, nt, endpoint=False) * pitch
    RR, TH = np.meshgrid(rr, th, indexing="ij")
    vals = {n: np.full((RR.size, 3 if n == "Velocity" else 1), np.nan) for n in FIELDS}
    found = np.zeros(RR.size, bool)
    for k in (0, -1, 1, -2, 2):
        todo = ~found
        if not todo.any():
            break
        t = TH.ravel()[todo] + k * pitch
        pts = np.stack([RR.ravel()[todo] * np.cos(t), RR.ravel()[todo] * np.sin(t), np.full(todo.sum(), zc)], 1)
        valid, a = probe(grid, pts)
        if not valid.any():
            continue
        idx = np.flatnonzero(todo)[valid]
        c, s = math.cos(-k * pitch), math.sin(-k * pitch)
        v = a["Velocity"][valid]
        vals["Velocity"][idx] = np.stack([c * v[:, 0] - s * v[:, 1], s * v[:, 0] + c * v[:, 1], v[:, 2]], 1)
        for n in ("Temperature", "Pressure", "Density"):
            vals[n][idx, 0] = a[n][valid]
        found[idx] = True
    V = vals["Velocity"].reshape(nr, nt, 3)
    T, p, rho = (vals[n].reshape(nr, nt) for n in ("Temperature", "Pressure", "Density"))
    x, y = RR * np.cos(TH), RR * np.sin(TH)
    vr = (V[..., 0] * x + V[..., 1] * y) / RR
    vt = omega_sign * (-V[..., 0] * y + V[..., 1] * x) / RR
    vz = V[..., 2]
    cp = gamma * R / (gamma - 1)
    tt = T + (V ** 2).sum(-1) / (2 * cp)
    pt = p * (tt / T) ** (gamma / (gamma - 1))
    w = rho * vz
    ok = np.isfinite(w)
    W = np.where(ok, w, 0.0)
    den = np.where(np.sum(W, 1) != 0, np.sum(W, 1), np.nan)
    mavg = lambda f: np.nansum(np.where(ok, f, 0) * W, 1) / den  # noqa: E731
    aavg = lambda f: np.nanmean(np.where(ok, f, np.nan), 1)        # noqa: E731
    vm = np.hypot(vz, vr)
    dA = np.gradient(rr)[:, None] * RR * (pitch / nt)
    mdot_pitch = np.nansum(W * dA)
    prof = {"r": rr, "r_hub": r_lo, "r_tip": r_hi, "z": zc, "pt": mavg(pt), "tt": mavg(tt), "ps": aavg(p),
            "angle": np.degrees(np.arctan2(mavg(vt), mavg(vm))), "coverage": ok.mean(1),
            "mdot_per_pitch": mdot_pitch,
            "pt_mean": np.nansum(np.where(ok, pt, 0) * W * dA) / mdot_pitch,
            "tt_mean": np.nansum(np.where(ok, tt, 0) * W * dA) / mdot_pitch}
    return prof


def read_survey(path: Path, cols: dict, scale: dict) -> dict:
    lines = [l for l in path.read_text().splitlines() if l.strip() and not l.lstrip().startswith("#")]
    head = [h.strip() for h in lines[0].split(",")]
    data = np.array([[float(v) for v in l.split(",")] for l in lines[1:]])
    out = {}
    for key, col in cols.items():
        if col in head:
            out[key] = data[:, head.index(col)] * scale.get(key, 1.0)
    return out


def kv(s: str) -> dict:
    return dict(x.split("=", 1) for x in s.split(",") if "=" in x) if s else {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--station", action="append", required=True, metavar="NAME=Z")
    ap.add_argument("--exp", action="append", default=[], metavar="NAME=FILE")
    ap.add_argument("--exp-cols", default="r=r,pt=pt,tt=tt,ps=ps,angle=angle")
    ap.add_argument("--exp-scale", default="")
    ap.add_argument("--ref-p", type=float, default=101325.0)
    ap.add_argument("--ref-t", type=float, default=288.15)
    ap.add_argument("--blades", type=float, default=None)
    ap.add_argument("--nr", type=int, default=60)
    ap.add_argument("--nt", type=int, default=90)
    ap.add_argument("--name", default=None)
    a = ap.parse_args(argv)

    stations = [(s.split("=", 1)[0], float(s.split("=", 1)[1])) for s in a.station]
    exps = {k: Path(v) for k, v in (e.split("=", 1) for e in a.exp)}
    cols = kv(a.exp_cols)
    scale = {k: float(v) for k, v in kv(a.exp_scale).items()}

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    keys = [("pt", "Pt / p_ref", a.ref_p), ("tt", "Tt / T_ref", a.ref_t), ("ps", "p / p_ref", a.ref_p),
            ("angle", "flow angle [deg]", 1.0)]
    fig, axs = plt.subplots(len(stations), 4, figsize=(17, 4.2 * len(stations)), squeeze=False)
    for ri, run in enumerate(a.runs):
        cfg = read_cfg(run)
        gamma = float(cfg.get("GAMMA_VALUE", "1.4").split()[0])
        R = float(cfg.get("GAS_CONSTANT", "287.058").split()[0])
        m = re.findall(r"[-\d.eE+]+", cfg.get("ROTATION_RATE", "0 0 1"))
        omega_sign = -1.0 if m and float(m[-1]) < 0 else 1.0
        blades = a.blades
        if not blades:
            toks = [t.strip() for t in cfg.get("MARKER_PERIODIC", "").strip("() ").split(",")]
            try:
                blades = 360.0 / max(abs(float(t)) for t in toks[5:8])
            except (ValueError, IndexError):
                sys.exit(f"{run}: give --blades (no MARKER_PERIODIC angle in the config)")
        pitch = 2 * math.pi / blades
        grid = load_grid(run)
        for si, (sname, z) in enumerate(stations):
            prof = station_profile(grid, z, pitch, gamma, R, omega_sign, a.nr, a.nt)
            span = (prof["r"] - prof["r_hub"]) / (prof["r_tip"] - prof["r_hub"]) * 100
            print(f"{run.name} {sname} (z = {prof['z']:.5g}): r {prof['r_hub']:.4g}..{prof['r_tip']:.4g}, "
                  f"coverage {100 * np.mean(prof['coverage']):.0f} %, mass flow {prof['mdot_per_pitch'] * blades:.5g} kg/s "
                  f"(annulus), Pt {prof['pt_mean']:.6g} Pa, Tt {prof['tt_mean']:.6g} K (mass averages)")
            for ci, (k, lab, ref) in enumerate(keys):
                ax = axs[si, ci]
                ax.plot(prof[k] / ref, span, "-", color=f"C{ri}", label=run.name)
                if ri == 0 and sname in exps:
                    e = read_survey(exps[sname], cols, scale)
                    if k in e and "r" in e:
                        es = (e["r"] - prof["r_hub"]) / (prof["r_tip"] - prof["r_hub"]) * 100
                        ax.plot(e[k] / ref, es, "ko", mfc="none", ms=4, label="experiment")
                ax.set_xlabel(lab)
                ax.set_ylabel("percent span")
                ax.set_title(f"{sname} (z = {z:g})", fontsize=9)
                ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=8)
    name = a.name or "_vs_".join(r.name for r in a.runs)
    fig.suptitle(f"{name}: pitch-averaged spanwise profiles")
    fig.tight_layout()
    out = PROJECT_ROOT / "out" / "figures" / f"{name}_spanwise.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
