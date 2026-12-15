#!/usr/bin/env python3
"""
Overall performance of turbomachinery runs from their history: mass flow, total pressure and
temperature ratio, isentropic efficiency, mass-flow balance; and, for a series (a speedline
walked with tools/run/sweep.sh), the characteristic plots.

    python3 tools/postprocess/turbo_performance.py sim/<run> [sim/<run> ...] [options]
    python3 tools/postprocess/turbo_performance.py 'sim/rotor_sl_P*'            (glob, quoted)

    --inlet NAME / --outlet NAME   MARKER_ANALYZE markers (default Inlet / Outlet)
    --kind compressor|turbine      efficiency definition (default compressor)
    --blades N        blade count, to scale the passage mass flow to the full annulus
                      (default 360 / the MARKER_PERIODIC angle of the run's config)
    --gamma G         ratio of specific heats (default GAMMA_VALUE of the config, else 1.4)
    --avg N           average the last N history rows (default 100)
    --ref FILE        reference performance (CSV with header: columns among
                      massflow, pr, tr, eta, corrected_massflow), overlaid on the plots
    --name NAME       figure / table name (default: common prefix of the run names)
    --table FILE      also write the table as CSV (e.g. out/report/<name>_performance.csv)
    --no-plot

Definitions (mass-flux averages from SU2's MARKER_ANALYZE with MARKER_ANALYZE_AVERAGE=
MASSFLUX; totals in the absolute frame):
    PR = Pt_out / Pt_in,  TR = Tt_out / Tt_in
    compressor: eta = (PR^((g-1)/g) - 1) / (TR - 1);  turbine: eta = (1 - TR) / (1 - PR^((g-1)/g))
    mass flow (annulus) = |Avg_Massflow(inlet)| * blades / passages
    corrected mass flow = m * sqrt(Tt_in / 288.15) / (Pt_in / 101325)
    imbalance = | |m_in| - |m_out| | / |m_in|   (a converged passage: well below 0.5 %)
With MARKER_TURBOMACHINERY (stages), SU2's own TURBO_PERF columns (TotalTotalEfficiency,
PressureRatio...) are listed too when present in the history.

Writes out/figures/<name>_performance.png (PR and efficiency against corrected mass flow)
when the runs form a series. Needs numpy and matplotlib.
"""
from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "tools" / "diagnostics"))
from resids import find_history, read_cfg, read_history  # noqa: E402

P_STD, T_STD = 101325.0, 288.15
TURBO_COLS = r"(TotalTotalEfficiency|TotalStaticEfficiency|PressureRatio|TotalPressureLoss|EntropyGen|MassFlowIn|MassFlowOut).*"


def expand(args):
    out = []
    for a in args:
        hits = sorted(glob.glob(a)) if any(ch in a for ch in "*?[") else [a]
        out += [Path(h) for h in hits if Path(h).is_dir()]
    return out


def blades_from_cfg(cfg: dict) -> float | None:
    v = cfg.get("MARKER_PERIODIC", "")
    toks = [t.strip() for t in v.strip("() ").split(",")]
    if len(toks) >= 11:
        try:
            ang = max(abs(float(t)) for t in toks[5:8])
            return 360.0 / ang if ang > 0 else None
        except ValueError:
            return None
    return None


def performance(run: Path, a) -> dict | None:
    try:
        h = read_history(find_history(run))
    except FileNotFoundError:
        print(f"skip {run}: no history", file=sys.stderr)
        return None
    cfg = read_cfg(run)
    n = min(a.avg, len(next(iter(h.values()))))
    m = lambda c: float(np.mean(h[c][-n:])) if c in h else float("nan")  # noqa: E731
    spread = lambda c: float(np.ptp(h[c][-n:])) if c in h else float("nan")  # noqa: E731
    i, o = a.inlet, a.outlet
    need = [f"Avg_TotalPress({i})", f"Avg_TotalPress({o})", f"Avg_TotalTemp({i})", f"Avg_TotalTemp({o})",
            f"Avg_Massflow({i})"]
    if not all(c in h for c in need):
        print(f"{run.name}: history lacks {[c for c in need if c not in h]} "
              f"(MARKER_ANALYZE= ( {i}, {o} ) and HISTORY_OUTPUT FLOW_COEFF_SURF needed)", file=sys.stderr)
        return None
    g = a.gamma or float(cfg.get("GAMMA_VALUE", "1.4").split()[0])
    pr = m(f"Avg_TotalPress({o})") / m(f"Avg_TotalPress({i})")
    tr = m(f"Avg_TotalTemp({o})") / m(f"Avg_TotalTemp({i})")
    k = (g - 1) / g
    eta = (pr ** k - 1) / (tr - 1) if a.kind == "compressor" else (1 - tr) / (1 - pr ** k)
    blades = a.blades or blades_from_cfg(cfg) or 1.0
    min_, mout = m(f"Avg_Massflow({i})"), m(f"Avg_Massflow({o})")
    mdot = abs(min_) * blades
    row = {"run": run.name, "iter": int(h.get("Inner_Iter", [len(next(iter(h.values())))])[-1]),
           "massflow": mdot, "corrected_massflow": mdot * math.sqrt(m(f"Avg_TotalTemp({i})") / T_STD)
           / (m(f"Avg_TotalPress({i})") / P_STD),
           "pr": pr, "tr": tr, "eta": eta, "imbalance": abs(abs(min_) - abs(mout)) / max(abs(min_), 1e-30),
           "pr_spread": spread(f"Avg_TotalPress({o})") / m(f"Avg_TotalPress({i})"),
           "p_out": None, "blades": blades}
    mo = re.search(rf"{re.escape(o)}\s*,\s*([-\d.eE+]+)", cfg.get("MARKER_OUTLET", ""))
    if mo:
        row["p_out"] = float(mo.group(1))
    for c in h:
        if re.fullmatch(TURBO_COLS, c):
            row[c] = m(c)
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--inlet", default="Inlet")
    ap.add_argument("--outlet", default="Outlet")
    ap.add_argument("--kind", choices=("compressor", "turbine"), default="compressor")
    ap.add_argument("--blades", type=float, default=None)
    ap.add_argument("--gamma", type=float, default=None)
    ap.add_argument("--avg", type=int, default=100)
    ap.add_argument("--ref", type=Path, default=None)
    ap.add_argument("--name", default=None)
    ap.add_argument("--table", type=Path, default=None)
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args(argv)

    rows = [r for r in (performance(p, a) for p in expand(a.runs)) if r]
    if not rows:
        print("no runs with the MARKER_ANALYZE history columns", file=sys.stderr)
        return 1
    rows.sort(key=lambda r: (r["p_out"] is None, r["p_out"] or 0.0))
    pre = os.path.commonprefix([r["run"] for r in rows])
    if len(rows) > 1 and "_" in pre:
        pre = pre[:pre.rfind("_")]          # rotor_sl_P100000, rotor_sl_P104000 -> rotor_sl
    name = a.name or (pre.rstrip("_-.") or "runs")
    head = ["run", "iter", "p_out", "massflow", "corrected_massflow", "pr", "tr", "eta", "imbalance"]
    extra = sorted({c for r in rows for c in r if re.fullmatch(TURBO_COLS, c)})
    print(f"performance: mean of the last {a.avg} rows; mass flow for {rows[0]['blades']:.4g} blades")
    print(f"{'run':<28s} {'iter':>6s} {'p_out':>10s} {'m [kg/s]':>10s} {'m_corr':>10s} {'PR':>8s} {'TR':>8s} "
          f"{'eta':>7s} {'imbal.':>8s}" + "".join(f" {c[:14]:>14s}" for c in extra))
    table = []
    for r in rows:
        vals = [r["run"], str(r["iter"]), f"{r['p_out']:.6g}" if r["p_out"] else "--", f"{r['massflow']:.5g}",
                f"{r['corrected_massflow']:.5g}", f"{r['pr']:.5f}", f"{r['tr']:.5f}", f"{r['eta']:.4f}",
                f"{100 * r['imbalance']:.2f}%"] + [f"{r.get(c, float('nan')):.5g}" for c in extra]
        table.append(vals)
        print(f"{vals[0]:<28s} {vals[1]:>6s} {vals[2]:>10s} {vals[3]:>10s} {vals[4]:>10s} {vals[5]:>8s} "
              f"{vals[6]:>8s} {vals[7]:>7s} {vals[8]:>8s}" + "".join(f" {v:>14s}" for v in vals[9:]))
        warn = []
        if r["imbalance"] > 0.005:
            warn.append(f"mass-flow imbalance {100 * r['imbalance']:.2f} % (not converged)")
        if r["pr_spread"] > 1e-3:
            warn.append(f"PR still moving ({r['pr_spread']:.1e} over the last {a.avg} rows)")
        if warn:
            print(f"{'':28s} warning: " + "; ".join(warn))
    if a.table:
        a.table.parent.mkdir(parents=True, exist_ok=True)
        with open(a.table, "w", newline="") as fh:
            csv.writer(fh).writerows([head + extra] + table)
        print(f"wrote {a.table}")
    if a.no_plot or len(rows) < 2:
        if not a.no_plot:
            print("single operating point: no characteristic plot")
        return 0

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = None
    if a.ref:
        with open(a.ref) as fh:
            rd = list(csv.DictReader(fh))
        ref = {k: np.array([float(d[k]) for d in rd if d.get(k) not in (None, "")]) for k in rd[0]} if rd else None
    x = np.array([r["corrected_massflow"] for r in rows])
    fig, axs = plt.subplots(2, 1, figsize=(7, 8), sharex=True)
    for ax, key, lab in ((axs[0], "pr", "total pressure ratio"), (axs[1], "eta", "isentropic efficiency")):
        ax.plot(x, [r[key] for r in rows], "o-", label="SU2")
        for r, xx in zip(rows, x):
            ax.annotate(r["run"].replace(name, "").strip("_"), (xx, r[key]), fontsize=6, alpha=0.7)
        if ref is not None and key in ref:
            rx = ref.get("corrected_massflow", ref.get("massflow"))
            if rx is not None:
                ax.plot(rx, ref[key], "ks", mfc="none", label=f"reference ({a.ref.name})")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[1].set_xlabel("corrected mass flow [kg/s]")
    fig.suptitle(f"{name}: {a.kind} characteristic (mean of last {a.avg} iterations)")
    fig.tight_layout()
    out = PROJECT_ROOT / "out" / "figures" / f"{name}_performance.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
