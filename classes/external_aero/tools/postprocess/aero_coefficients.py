#!/usr/bin/env python3
"""
Force and moment coefficients of external-aerodynamics runs: a table of converged values and,
for a series (an AoA polar, a Mach sweep), the polar plots.

    python3 tools/postprocess/aero_coefficients.py sim/<run> [sim/<run> ...] [options]
    python3 tools/postprocess/aero_coefficients.py 'sim/wing_rans_AOA*'          (glob, quoted)

    --avg N          average the last N history rows (default 100; the spread over them is
                     reported too, as a convergence check)
    --x KEY          config option on the x axis of the polars (default: the first of AOA,
                     MACH_NUMBER, SIDESLIP_ANGLE, REYNOLDS_NUMBER that differs between runs)
    --ref FILE       reference data to overlay (CSV with a header row; columns named like the
                     coefficients and the x key, e.g. AOA,CL,CD,CMy), e.g. docs/experiment/polar.csv
    --name NAME      figure / table name (default: the common prefix of the run names)
    --table FILE     also write the table as CSV (e.g. out/report/<name>_coefficients.csv)
    --no-plot        table only

Writes out/figures/<name>_polar.png when the runs form a series (two or more x values):
CL(x), CD(x), CM(x) and the drag polar CL(CD), with the reference data if given.

Reads each run's config.cfg (the x value) and history.csv (CL, CD, CSF, CMx, CMy, CMz, CEff,
CFx, CFy, CFz as written by HISTORY_OUTPUT AERO_COEFF). Needs numpy and matplotlib.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "tools" / "diagnostics"))
from resids import find_history, read_cfg, read_history  # noqa: E402

COEFFS = ["CL", "CD", "CSF", "CMx", "CMy", "CMz", "CEff", "CFx", "CFy", "CFz"]
X_CANDIDATES = ["AOA", "MACH_NUMBER", "SIDESLIP_ANGLE", "REYNOLDS_NUMBER"]
RES = "rms[Rho]"


def expand(args: list[str]) -> list[Path]:
    out = []
    for a in args:
        hits = sorted(glob.glob(a)) if any(ch in a for ch in "*?[") else [a]
        out += [Path(h) for h in hits if Path(h).is_dir()]
    return out


def collect(runs: list[Path], navg: int) -> list[dict]:
    rows = []
    for r in runs:
        try:
            h = read_history(find_history(r))
        except FileNotFoundError:
            print(f"skip {r}: no history", file=sys.stderr)
            continue
        if not h:
            continue
        cfg = read_cfg(r)
        n = min(navg, len(next(iter(h.values()))))
        row = {"run": r.name, "iter": int(h.get("Inner_Iter", h.get("Outer_Iter", [len(next(iter(h.values())))]))[-1]),
               "cfg": cfg}
        for c in COEFFS:
            if c in h:
                seg = h[c][-n:]
                row[c] = float(seg.mean())
                row[c + "_spread"] = float(seg.max() - seg.min())
        if RES in h:
            row[RES] = float(h[RES][-1])
        rows.append(row)
    return rows


def x_value(cfg: dict, key: str) -> float | None:
    try:
        return float(cfg.get(key, "nan").split()[0])
    except ValueError:
        return None


def pick_x(rows: list[dict], key: str | None) -> str | None:
    if key:
        return key
    for k in X_CANDIDATES:
        vals = {r["cfg"].get(k) for r in rows}
        if len(vals) > 1:
            return k
    return None


def common_prefix(names: list[str]) -> str:
    p = os.path.commonprefix(names).rstrip("_-.")
    return p or "runs"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--avg", type=int, default=100)
    ap.add_argument("--x", default=None)
    ap.add_argument("--ref", type=Path, default=None)
    ap.add_argument("--name", default=None)
    ap.add_argument("--table", type=Path, default=None)
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args(argv)

    rows = collect(expand(a.runs), a.avg)
    if not rows:
        print("no runs with a history", file=sys.stderr)
        return 1
    xkey = pick_x(rows, a.x)
    if xkey:
        rows.sort(key=lambda r: (x_value(r["cfg"], xkey) is None, x_value(r["cfg"], xkey) or 0.0))
    present = [c for c in COEFFS if any(c in r for r in rows)]
    name = a.name or common_prefix([r["run"] for r in rows])

    head = ["run"] + ([xkey] if xkey else []) + ["iter", RES] + present
    print(f"coefficients: mean of the last {a.avg} rows (spread = max - min over them)")
    print("  ".join(f"{h:>12s}" if i else f"{h:<28s}" for i, h in enumerate(head)))
    table = []
    for r in rows:
        vals = [r["run"]] + ([r["cfg"].get(xkey, "--")] if xkey else []) + [str(r["iter"]), f"{r.get(RES, float('nan')):.2f}"]
        vals += [f"{r[c]:.5f}" if c in r else "--" for c in present]
        table.append(vals)
        print("  ".join(f"{v:>12s}" if i else f"{v:<28s}" for i, v in enumerate(vals)))
        spread = ", ".join(f"{c} {r[c + '_spread']:.1e}" for c in ("CL", "CD", "CMy") if c + "_spread" in r)
        if spread:
            print(f"{'':28s}  spread: {spread}")
    if a.table:
        a.table.parent.mkdir(parents=True, exist_ok=True)
        with open(a.table, "w", newline="") as fh:
            csv.writer(fh).writerows([head] + table)
        print(f"wrote {a.table}")

    xs = [x_value(r["cfg"], xkey) for r in rows] if xkey else []
    if a.no_plot or not xkey or len({x for x in xs if x is not None}) < 2:
        if not a.no_plot:
            print("single operating point (or no varying AOA / MACH_NUMBER...): no polar plot")
        return 0

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = None
    if a.ref:
        with open(a.ref) as fh:
            rd = list(csv.DictReader(fh))
        ref = {k: np.array([float(d[k]) for d in rd if d.get(k) not in (None, "")]) for k in rd[0]} if rd else None
    x = np.array(xs, float)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    panels = [("CL", axs[0, 0]), ("CD", axs[0, 1]), ("CMy" if "CMy" in present else "CMz", axs[1, 0])]
    for c, ax in panels:
        if c not in present:
            ax.set_visible(False)
            continue
        y = np.array([r.get(c, np.nan) for r in rows])
        ax.plot(x, y, "o-", label="SU2")
        if ref is not None and c in ref and xkey in ref:
            ax.plot(ref[xkey], ref[c], "ks", mfc="none", label=f"reference ({a.ref.name})")
        ax.set_xlabel(xkey)
        ax.set_ylabel(c)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    ax = axs[1, 1]
    if "CL" in present and "CD" in present:
        ax.plot([r.get("CD", np.nan) for r in rows], [r.get("CL", np.nan) for r in rows], "o-", label="SU2")
        if ref is not None and "CL" in ref and "CD" in ref:
            ax.plot(ref["CD"], ref["CL"], "ks", mfc="none", label="reference")
        ax.set_xlabel("CD")
        ax.set_ylabel("CL")
        ax.set_title("drag polar")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle(f"{name}: coefficients against {xkey} (mean of last {a.avg} iterations)")
    fig.tight_layout()
    out = PROJECT_ROOT / "out" / "figures" / f"{name}_polar.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
