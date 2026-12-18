#!/usr/bin/env python3
"""
Plot the convergence of SU2 runs: residuals plus project-specific diagnostics (forces,
CFL, linear solver...), once or live while the run is going.

    python3 tools/diagnostics/resids.py sim/<run> [sim/<run2> ...] [options]

    sim/<run>             a run folder (its history.csv / history.dat is used) or a history
                          file itself. Several runs are overlaid for comparison.
    --follow [N]          keep running and redraw every N new iterations (default N = 10).
                          With a display, a live window; without one, the PNG is rewritten.
                          Stops by itself when the run's su2.log reports the end of the run
                          (or with Ctrl-C).
    --poll S              seconds between file checks in --follow mode (default 2).
    --history CHANGES     append the run's entry to docs/HISTORY.md (run.sh does this at the
                          end of every run) and exit; --result-line prints just the result.
    --kind K              residual family: auto (default: rms, or bgs for multizone runs),
                          rms, max, relrms, bgs, all.
    --x COL               x-axis column (default: Inner_Iter; Time_Iter for unsteady runs
                          whose Inner_Iter restarts).
    --skip N              drop the first N rows (start-up transients).
    --norm N              plot each residual relative to its largest value in the first N
                          iterations of the history (default 5): log10(r / max r[0:N]), so all
                          equations start near 0 and the curves show orders of reduction.
                          --norm 0 plots the raw log10 residuals. Text reports are not affected.
    --size WxH            window / figure size in pixels (default: just under half the screen
                          width and most of its height, read from the display; 1920x1080 assumed
                          without one). The PNG has the same layout at 1.3x the pixels.
    --window N            iterations over which the convergence summary measures the change
                          of each monitored quantity (default 100).
    --panels LIST         comma-separated diagnostic panels to show (default: all that have
                          data). Names: see PROJECT_PANELS below; "none" = residuals only.
    --label NAME          display name of a run in the plot (repeat, in run order).
    --out FILE            PNG path (default out/figures/<run>_resids.png; for several runs
                          out/figures/<run1>_vs_<run2>_resids.png).
    --show                open a window (single plot mode).
    --status              print one text report (state, progress, residuals, memory, alerts).
    --monitor [MIN]       text report every MIN minutes (default 5) and at once on a new alert,
                          until the run ends. Read-only and independent of how the run was
                          started: the SU2 processes are found by their working directory in
                          /proc, never signalled, so stopping the monitor never touches SU2.
    --running             watch every run that has an SU2_CFD process now (no folder needed):
                          python3 tools/diagnostics/resids.py --running --monitor 10
    --no-save             do not write a PNG.

Project-specific convergence diagnostics
    Add panels to PROJECT_PANELS (just below). Each panel names the history columns it plots
    (exact names or regular expressions) and how. Panels whose columns are absent from a run's
    history are skipped, so the generic panels can stay in every project. Typical additions:
    a monitored force at a probe, mass-flow balance between inlet and outlet, efficiency...
    Panels marked "external": True (CL/CD/CSF, L/D, body-axis forces) are external-aero
    quantities: they are hidden for internal flows (a config without MARKER_FAR, e.g. a blade
    passage, where SU2 still writes them if HISTORY_OUTPUT has AERO_COEFF, normalised by
    free-stream reference values that mean nothing there). --panels aero,eff,forces shows them.
    For quantities SU2 does not write to the history, set HISTORY_OUTPUT / CUSTOM_OUTPUTS in
    the run's config.

Needs numpy and matplotlib.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]

# --------------------------------------------------------------------------------------
# PROJECT-SPECIFIC DIAGNOSTICS -- edit this list for the project.
#   name       panel key (for --panels) and title
#   columns    exact column names or regex patterns (full match) to plot
#   ylabel     axis label
#   log        log-scale y axis
#   robust     y limits from the last 90 % of the iterations (start-up spikes are clipped
#              so the converged tail stays readable); default True for linear axes
#   monitor    include these columns in the printed convergence summary (last value and
#              its range over the last --window iterations)
# --------------------------------------------------------------------------------------
PROJECT_PANELS = [
    {"name": "Lift / drag / side force", "key": "aero", "external": True,
     "columns": ["CL", "CD", "CSF"], "ylabel": "coefficient", "log": False, "monitor": True},
    {"name": "Moment coefficients", "key": "moments",
     "columns": ["CMx", "CMy", "CMz"], "ylabel": "coefficient", "log": False, "monitor": True},
    {"name": "Efficiency L/D", "key": "eff", "external": True,
     "columns": ["CEff"], "ylabel": "CL / CD", "log": False, "monitor": True},
    {"name": "Force coefficients (body axes)", "key": "forces", "external": True,
     "columns": ["CFx", "CFy", "CFz"], "ylabel": "coefficient", "log": False, "monitor": True},
    # MARKER_ANALYZE outputs (internal flows, any class): one column per analysed marker.
    {"name": "Mass flow (MARKER_ANALYZE)", "key": "massflow",
     "columns": [r"Avg_Massflow\(.*\)"], "ylabel": "kg/s", "log": False, "monitor": True},
    {"name": "Total pressure (MARKER_ANALYZE)", "key": "ptot",
     "columns": [r"Avg_TotalPress\(.*\)"], "ylabel": "Pa", "log": False, "monitor": True},
    {"name": "Total temperature (MARKER_ANALYZE)", "key": "ttot",
     "columns": [r"Avg_TotalTemp\(.*\)"], "ylabel": "K", "log": False, "monitor": True},
    # TURBO_PERF outputs (MARKER_TURBOMACHINERY set): losses, efficiency, flow per row/stage.
    {"name": "Turbomachinery performance", "key": "turbo",
     "columns": [r"TotalPressureLoss.*", r"KineticEnergyLoss.*", r"EntropyGen.*",
                 r"TotalStaticEfficiency.*", r"TotalTotalEfficiency.*", r"PressureRatio.*",
                 r"MassFlowIn.*", r"MassFlowOut.*"],
     "ylabel": "value", "log": False, "monitor": True},
    {"name": "Heat transfer", "key": "heat",
     "columns": ["HF", "MaxHF", "TotalHeatflux", "MaximumHeatflux"], "ylabel": "value",
     "log": False, "monitor": True},
    {"name": "CFL", "key": "cfl",
     "columns": ["Avg CFL", "Min CFL", "Max CFL", "Avg_CFL", "Min_CFL", "Max_CFL"],
     "ylabel": "CFL", "log": True, "monitor": False},
    {"name": "Linear solver residual", "key": "linres",
     "columns": ["LinSolRes", "LinSolResTurb"], "ylabel": "log10 residual", "log": False,
     "monitor": False},
    {"name": "Linear solver iterations", "key": "linit",
     "columns": ["Linear_Solver_Iterations", "LinSolIterTurb"], "ylabel": "iterations",
     "log": False, "robust": False, "monitor": False},
]

RESIDUAL_PATTERNS = {
    "auto": r"(rms|bgs)\[.*\]",        # resolved per history by resolve_kind()
    "rms": r"rms\[.*\]",
    "max": r"max\[.*\]",
    "relrms": r"relrms\[.*\]",
    "bgs": r"bgs\[.*\]",
    "all": r"(rms|max|relrms|bgs)\[.*\]",
}


# ----------------------------------------------------------------------- reading --
def find_history(path: Path) -> Path:
    if path.is_file():
        return path
    if path.is_dir():
        for name in ("history.csv", "history.dat"):
            if (path / name).is_file():
                return path / name
        cands = sorted(path.glob("history*.csv")) + sorted(path.glob("history*.dat"))
        if cands:
            return max(cands, key=lambda p: p.stat().st_mtime)
        # multizone runs: SU2 names the master history after the config (config.csv)
        for c in sorted(path.glob("*.csv")):
            try:
                with open(c, errors="replace") as fh:
                    head = fh.readline()
            except OSError:
                continue
            if "Outer_Iter" in head or "Inner_Iter" in head:
                return c
        raise FileNotFoundError(f"no history.csv / history.dat in {path} (yet)")
    raise FileNotFoundError(f"{path} does not exist")


def read_history(path: Path) -> dict[str, np.ndarray]:
    """SU2 history as {column: array}. CSV (TABULAR_FORMAT= CSV) or Tecplot .dat."""
    text = path.read_text(errors="replace").splitlines()
    if not text:
        return {}
    if path.suffix == ".dat" or text[0].lstrip().upper().startswith(("TITLE", "VARIABLES")):
        header, rows = None, []
        for line in text:
            s = line.strip()
            if s.upper().startswith("VARIABLES"):
                header = [h.strip().strip('"') for h in s.split("=", 1)[1].split(",")]
            elif header and s and not s.upper().startswith(("ZONE", "TITLE")):
                rows.append([v.strip() for v in s.split(",")])
    else:
        reader = csv.reader(text)
        header = [h.strip().strip('"').strip() for h in next(reader)]
        rows = list(reader)
    if not header:
        return {}
    # Drop a last row being written right now (wrong length or unparsable).
    data = []
    for r in rows:
        if len(r) != len(header):
            continue
        try:
            data.append([float(v) for v in r])
        except ValueError:
            continue
    arr = np.array(data, dtype=float).reshape(-1, len(header))
    return {h: arr[:, i] for i, h in enumerate(header)}


def resolve_kind(hist: dict, kind: str) -> str:
    """'auto': rms residuals when the history has them, else bgs (multizone)."""
    if kind != "auto":
        return kind
    return "rms" if any(re.fullmatch(RESIDUAL_PATTERNS["rms"], c) for c in hist) else "bgs"


def match_columns(hist: dict, patterns) -> list[str]:
    out = []
    for p in patterns:
        if p in hist:
            if p not in out:
                out.append(p)
            continue
        rx = re.compile(p)
        out += [c for c in hist if rx.fullmatch(c) and c not in out]
    return out


def pick_x(hist: dict, xcol: str | None) -> str:
    if xcol:
        if xcol not in hist:
            raise KeyError(f"x column '{xcol}' not in history ({', '.join(hist)})")
        return xcol
    inner = hist.get("Inner_Iter")
    if inner is not None and len(inner) > 1 and np.all(inner == inner[0]) and "Outer_Iter" in hist:
        return "Outer_Iter"            # multizone steady: one inner iteration per outer
    if inner is not None and len(inner) > 1 and np.any(np.diff(inner) < 0):
        for c in ("Time_Iter", "Outer_Iter"):
            if c in hist:
                return c
    for c in ("Inner_Iter", "Outer_Iter", "Time_Iter", "Iteration", "ITER"):
        if c in hist:
            return c
    return next(iter(hist))


# ------------------------------------------------------------------------ status --
def run_finished(run_path: Path) -> str | None:
    """A short reason string when the run's log says it has ended, else None."""
    d = run_path if run_path.is_dir() else run_path.parent
    log = d / "su2.log"
    if not log.is_file():
        return None
    try:
        with open(log, "rb") as fh:
            fh.seek(max(0, log.stat().st_size - 20000))
            tail = fh.read().decode(errors="replace")
    except OSError:
        return None
    for marker in ("run.sh: ", "Exit Success", "Error in ", "SU2 has a segmentation", "MPI_ABORT"):
        if marker in tail:
            if marker == "run.sh: " and " end: exit" not in tail:
                continue
            return marker.strip()
    return None


def summary(label: str, hist: dict, xcol: str, kind: str, window: int, panels) -> str:
    x = hist[xcol]
    lines = [f"[{label}] {len(x)} rows, {xcol} {x[0]:.0f}..{x[-1]:.0f}"]
    kind = resolve_kind(hist, kind)
    res = match_columns(hist, [RESIDUAL_PATTERNS[kind]])
    for c in res:
        y = hist[c]
        lines.append(f"  {c:<22s} last {y[-1]:9.3f}  drop {y.max() - y[-1]:6.2f} orders  "
                     f"min {y.min():8.3f}")
    n = min(window, len(x) - 1)
    for p in panels:
        if not p.get("monitor"):
            continue
        for c in match_columns(hist, p["columns"]):
            y = hist[c]
            if n > 0:
                seg = y[-n - 1:]
                rel = (seg.max() - seg.min()) / max(abs(y[-1]), 1e-30)
                lines.append(f"  {c:<22s} last {y[-1]: .6e}  range over last {n}: {seg.max() - seg.min():.3e}"
                             f" ({rel:.2e} relative)")
            else:
                lines.append(f"  {c:<22s} last {y[-1]: .6e}")
    return "\n".join(lines)


# ---------------------------------------------------------------- status / monitor --
# Text diagnostics for a person or an agent (Claude Code) watching a run: --status prints one
# report; --monitor MIN prints one every MIN minutes and at once when a new alert appears, and
# exits when the run ends. tools/run/run.sh --monitor wraps the latter.

ERROR_MARKERS = ("Error in ", "ERROR", "error:", "SU2 has a segmentation", "MPI_ABORT", "Killed",
                 "Segmentation fault", "std::bad_alloc", "terminate called", "Signal: ")
ALERT_RISE = 1.0        # orders of magnitude a residual may rise above its window minimum
STALL_SLOPE = 0.02      # |orders per 100 iterations| below which an unconverged residual "stalls"
LOW_MEM_GB = 1.0        # MemAvailable below this is reported
STARTUP_ROWS = 50       # no divergence / stall alerts in the first rows (start-up transient)


def read_cfg(run_dir: Path) -> dict[str, str]:
    cfg = run_dir / "config.cfg"
    if not cfg.is_file():
        cands = sorted(run_dir.glob("*.cfg"))
        if not cands:
            return {}
        cfg = cands[0]
    out = {}
    for line in cfg.read_text(errors="replace").splitlines():
        line = line.split("%", 1)[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip().upper()] = v.strip()
    return out


def log_tail(run_dir: Path, nbytes: int = 60000) -> str:
    log = run_dir / "su2.log"
    if not log.is_file():
        return ""
    with open(log, "rb") as fh:
        fh.seek(max(0, log.stat().st_size - nbytes))
        return fh.read().replace(b"\0", b"").decode(errors="replace")


def log_start(run_dir: Path) -> float | None:
    """Start time (epoch) from run.sh's first log line, else the log's creation proxy."""
    log = run_dir / "su2.log"
    if not log.is_file():
        return None
    with open(log, "rb") as fh:
        first = fh.readline().decode(errors="replace")
    m = re.match(r"run\.sh: (\S+) start:", first)
    if m:
        try:
            import datetime as _dt
            return _dt.datetime.fromisoformat(m.group(1)).timestamp()
        except ValueError:
            pass
    return None


def su2_processes(run_dir: Path) -> list[int]:
    """PIDs of the SU2_CFD processes (one per MPI rank) whose working directory is the run
    folder, identified by their executable, not by any PID a launcher recorded: works for runs
    started by run.sh, by hand or by another script. Only /proc is read; nothing is signalled."""
    pids = []
    target = str(run_dir.resolve())
    for d in Path("/proc").glob("[0-9]*"):
        try:
            if os.readlink(d / "cwd") != target:
                continue
            exe = os.path.basename(os.readlink(d / "exe"))
            cmd = (d / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
        except OSError:
            continue
        if exe.startswith("SU2_") or "pysu2" in cmd or exe.startswith("python") and "SU2_" in cmd:
            pids.append(int(d.name))
    return sorted(pids)


def swap_used_gb() -> float:
    m = {}
    try:
        for line in open("/proc/meminfo"):
            k, v = line.split(":", 1)
            m[k] = int(v.split()[0])
    except OSError:
        return 0.0
    return (m.get("SwapTotal", 0) - m.get("SwapFree", 0)) / 1048576


def proc_rss_gb(pid: int) -> float:
    """Resident memory of one process (SU2_CFD ranks; mpirun's own is negligible)."""
    try:
        for line in open(f"/proc/{pid}/status"):
            if line.startswith("VmRSS"):
                return int(line.split()[1]) / 1048576
    except OSError:
        pass
    return 0.0


def running_runs() -> list[Path]:
    """Run folders that have an SU2_CFD process now (by the process's working directory), so
    a monitor can attach to runs however they were started. Read-only: /proc is only read."""
    dirs = set()
    for d in Path("/proc").glob("[0-9]*"):
        try:
            exe = os.path.basename(os.readlink(d / "exe"))
            if not exe.startswith("SU2_"):
                continue
            dirs.add(Path(os.readlink(d / "cwd")))
        except OSError:
            continue
    return sorted(dirs)


def mem_available_gb() -> float | None:
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable"):
                return int(line.split()[1]) / 1048576
    except OSError:
        pass
    return None


def run_state(run_dir: Path) -> tuple[str, str]:
    """(state, detail): waiting | running | finished | failed | stopped."""
    tail = log_tail(run_dir, 4000)
    m = re.search(r"run\.sh: \S+ end: exit (\d+) after (\d+) s", tail)
    if m:
        rc = int(m.group(1))
        return ("finished" if rc == 0 else "failed"), f"exit {rc} after {fmt_dt(int(m.group(2)))}"
    pids = su2_processes(run_dir)
    if pids:
        return "running", f"pids {','.join(map(str, pids[:4]))}"
    log = run_dir / "su2.log"
    if not log.is_file():
        return "waiting", "no su2.log yet"
    if time.time() - log.stat().st_mtime < 30:
        return "running", "starting"
    if "Exit Success" in tail:
        return "finished", "Exit Success (not started by run.sh)"
    return "stopped", "no SU2 process and no end line in su2.log (killed, crashed or run elsewhere)"


def fmt_dt(sec: float) -> str:
    sec = int(max(sec, 0))
    h, r = divmod(sec, 3600)
    return f"{h}h{r // 60:02d}m" if h else f"{r // 60}m{r % 60:02d}s"


def slope_per_100(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(y)
    if ok.sum() < 3 or np.ptp(x[ok]) == 0:
        return 0.0
    return float(np.polyfit(x[ok], y[ok], 1)[0] * 100.0)


def status_report(run: Path, window: int = 100, kind: str = "rms") -> tuple[str, list[str], str]:
    """(report text, alert keys, state) for one run folder."""
    run_dir = run if run.is_dir() else run.parent
    state, detail = run_state(run_dir)
    cfg = read_cfg(run_dir)
    now = time.time()
    t0 = log_start(run_dir)
    head = f"[monitor] {run_dir.name}  {time.strftime('%Y-%m-%d %H:%M')}  state={state} ({detail})"
    if t0 and state == "running":
        head += f"  elapsed {fmt_dt(now - t0)}"
    lines, alerts = [head], []

    try:
        hist = read_history(find_history(run_dir))
    except FileNotFoundError:
        hist = {}
    if hist and len(next(iter(hist.values()))) == 0:
        hist = {}                      # header written, no iteration yet
    tail = log_tail(run_dir)

    if hist:
        xcol = pick_x(hist, None)
        x = hist[xcol]
        it = x[-1]
        n_target = None
        keys = {"Outer_Iter": ("OUTER_ITER",), "Time_Iter": ("TIME_ITER",)}.get(
            xcol, ("ITER", "INNER_ITER", "EXT_ITER", "OUTER_ITER", "TIME_ITER"))
        for key in keys:
            if key in cfg:
                try:
                    n_target = int(float(cfg[key].split()[0]))
                    break
                except ValueError:
                    pass
        first_it = x[0]
        prog = f"  progress: {xcol} {it:.0f}"
        if n_target:
            prog += f" / {n_target} ({100 * (it - first_it + 1) / max(n_target, 1):.0f} %)"
        hist_age = now - find_history(run_dir).stat().st_mtime
        if t0 and it > first_it:
            rate = (it - first_it + 1) / max(now - t0 if state == "running" else
                                             (find_history(run_dir).stat().st_mtime - t0), 1)
            prog += f", {rate:.2f} it/s"
            if n_target and state == "running":
                prog += f", ETA {fmt_dt((n_target - (it - first_it + 1)) / max(rate, 1e-9))}"
        prog += f"; history updated {fmt_dt(hist_age)} ago"
        lines.append(prog)
        if state == "running" and hist_age > 600:
            alerts.append("hung: history not written for " + fmt_dt(hist_age))

        n = min(window, len(x) - 1)
        kind = resolve_kind(hist, kind)
        res = match_columns(hist, [RESIDUAL_PATTERNS[kind]])
        parts = []
        for c in res:
            y = hist[c]
            short = c.split("[", 1)[-1].rstrip("]").replace("][", "/")
            if not np.all(np.isfinite(y[-max(n, 1):])):
                alerts.append(f"non-finite {c}")
            slope = slope_per_100(x[-n - 1:], y[-n - 1:]) if n >= 2 else 0.0
            # divergence is judged only on rows after the start-up transient (from free stream the
            # momentum residuals always climb 2-3 orders from their iteration-0 value)
            m = min(n, len(x) - 1 - STARTUP_ROWS)
            rise = y[-1] - np.nanmin(y[-m - 1:]) if m >= 1 else 0.0
            flag = ""
            if m >= 10 and rise > ALERT_RISE and slope > 0:
                alerts.append(f"diverging {c}: +{rise:.1f} orders over last {m} it")
                flag = " RISING"
            parts.append(f"{short} {y[-1]:.2f} (drop {np.nanmax(y) - y[-1]:.1f}, {slope:+.2f}/100it{flag})")
        if parts:
            lines.append(f"  residuals ({kind}, log10): " + "; ".join(parts))

        conv = cfg.get("CONV_FIELD", "").split(",")[0].strip("() ").upper()
        minval = cfg.get("CONV_RESIDUAL_MINVAL")
        col = {"RMS_DENSITY": "rms[Rho]", "REL_RMS_DENSITY": "relrms[Rho]",
               "RMS_ENERGY": "rms[RhoE]", "RMS_PRESSURE": "rms[P]"}.get(conv)
        if col and col in hist and minval:
            togo = hist[col][-1] - float(minval)
            lines.append(f"  convergence: {conv} {hist[col][-1]:.2f} vs CONV_RESIDUAL_MINVAL {minval}"
                         + (" -> reached" if togo <= 0 else f" ({togo:.2f} orders to go)"))
            m = min(n, len(x) - 1 - STARTUP_ROWS)      # judged after the start-up transient only
            if m >= 50 and togo > 0 and abs(slope_per_100(x[-m - 1:], hist[col][-m - 1:])) < STALL_SLOPE:
                alerts.append(f"stalled {col}: slope below {STALL_SLOPE} orders/100 it over {m} it")
        elif conv:
            lines.append(f"  convergence: CONV_FIELD {conv} (Cauchy / other criterion; see the history)")

        mon, nonfinite = [], []
        first = ("massflow", "ptot", "ttot", "turbo")          # internal-flow quantities first
        for p in sorted(PROJECT_PANELS, key=lambda q: q["key"] not in first):
            if not p.get("monitor") or (p.get("external") and cfg and "MARKER_FAR" not in cfg):
                continue
            for c in match_columns(hist, p["columns"]):
                y = hist[c]
                if not np.isfinite(y[-1]):
                    nonfinite.append(c)
                    continue
                if n > 0:
                    seg = y[-n - 1:]
                    half = (seg.max() - seg.min()) / 2
                    rel = half / max(abs(y[-1]), 1e-30)
                    mon.append(f"{c} {y[-1]:.6g} ±{half:.2g}" + (f" ({100 * rel:.2g} %)" if rel < 1 else ""))
                else:
                    mon.append(f"{c} {y[-1]:.6g}")
        if nonfinite:
            res_ok = all(np.isfinite(hist[c][-1]) for c in res)
            alerts.append(f"non-finite monitored values: {', '.join(nonfinite)}"
                          + (" (residuals finite: a NaN contribution in SU2's integration, e.g. wall-function "
                             "friction at a few wall points; the solution itself is unaffected)" if res_ok else ""))
        if mon:
            lines.append(f"  monitored (last value ± half its range over the last {n} it): " + "; ".join(mon[:12])
                         + (f"; +{len(mon) - 12} more" if len(mon) > 12 else ""))
        mf = [c for c in match_columns(hist, [r"Avg_Massflow\(.*\)"])]
        if len(mf) >= 2:
            a, b = hist[mf[0]][-1], hist[mf[1]][-1]
            imb = abs(abs(a) - abs(b)) / max(abs(a), 1e-30)
            lines.append(f"  mass balance: {mf[0]} {a:.5g}, {mf[1]} {b:.5g} -> imbalance {100 * imb:.2f} %")

        cfl = [c for c in ("Avg CFL", "Avg_CFL") if c in hist]
        bits = []
        if cfl:
            yc = hist[cfl[0]]
            bits.append(f"CFL avg {yc[-1]:.3g}")
            adapt = cfg.get("CFL_ADAPT_PARAM", "").strip("() ").split(",")
            if cfg.get("CFL_ADAPT", "NO").upper() == "YES" and len(adapt) >= 3:
                try:
                    cmin = float(adapt[2])
                    if n >= 20 and np.all(yc[-20:] <= cmin * 1.01) and yc.max() > cmin * 1.5:
                        alerts.append(f"CFL collapsed to its minimum {cmin:g} (solver struggling)")
                except ValueError:
                    pass
        li = [c for c in ("Linear_Solver_Iterations", "LinSolIter") if c in hist]
        if li:
            yl = hist[li[0]]
            cap = cfg.get("LINEAR_SOLVER_ITER")
            bits.append(f"linear solver {yl[-1]:.0f} it" + (f" (cap {cap})" if cap else ""))
            if cap and n >= 20 and np.mean(yl[-20:] >= float(cap)) > 0.9:
                bits.append("at the cap most iterations")
        if "LinSolRes" in hist:
            bits.append(f"lin. residual {hist['LinSolRes'][-1]:.2f}")
        if bits:
            lines.append("  solver: " + ", ".join(bits))
    else:
        lines.append("  no history yet")

    # errors in the log (last 60 kB): error markers, or a nan/inf printed as a value
    err_lines = []
    for ln in tail.splitlines():
        if re.search(r"(?i)warning", ln):
            continue
        # NaN in the screen table ('|  12| ...') is already judged from history.csv above
        if any(mk in ln for mk in ERROR_MARKERS) or (mk_nan(ln) and not ln.lstrip().startswith("|")):
            err_lines.append(ln.strip()[:160])
    if err_lines:
        alerts.append("log errors: " + " | ".join(dict.fromkeys(err_lines[-3:])))
    if state == "stopped":
        alerts.append("SU2 is not running and su2.log has no end line")
    if state == "failed":
        alerts.append("SU2 exited with an error: " + detail)
    mem = mem_available_gb()
    if state == "running" and mem is not None and mem < LOW_MEM_GB:
        alerts.append(f"low memory: {mem:.1f} GB available")
    if state == "running" and mem is not None:
        swap = swap_used_gb()
        rss = sum(proc_rss_gb(pid) for pid in su2_processes(run_dir))
        lines.append(f"  machine: {mem:.1f} GB available, swap used {swap:.1f} GB, SU2 RSS {rss:.1f} GB, "
                     f"load {os.getloadavg()[0]:.1f} on {os.cpu_count()} cores")
    guard = run_dir / "memguard.log"
    if guard.is_file():
        last = guard.read_text(errors="replace").strip().splitlines()[-1:]
        if last and "stopping" in last[0]:
            alerts.append("memory guard: " + last[0])
    lines.append("  alerts: " + ("none" if not alerts else ""))
    for a in alerts:
        lines.append(f"  ALERT {a}")
    return "\n".join(lines), alerts, state


HISTORY_HEAD = """# Simulation history

Every attempted run of this project, one entry each, oldest first: what was changed and the
broad result. `tools/run/run.sh` appends an entry (marked *auto*) when a run ends; edit its
result into a few words of judgement (converged / diverged at ..., CL off by ..., superseded by
...). Entries stay when a run folder is deleted: this file is the record of deleted runs.
Format: `- **<run>** (<date>) - changes: <what differs from the base config or the run it
started from>. Result: <broad outcome>.`

"""


def result_line(run_dir: Path) -> str:
    """One-line broad result of a run: state, iterations, residual drop, main quantities."""
    state, detail = run_state(run_dir)
    parts = [f"{state} ({detail})"]
    try:
        hist = read_history(find_history(run_dir))
    except FileNotFoundError:
        hist = {}
    if hist and len(next(iter(hist.values()))):
        xcol = pick_x(hist, None)
        parts.append(f"{hist[xcol][-1]:.0f} it")
        res = match_columns(hist, [RESIDUAL_PATTERNS[resolve_kind(hist, "auto")]])
        if res:
            y = hist[res[0]]
            ok = y[np.isfinite(y)]
            if len(ok):
                parts.append(f"{res[0]} {ok[-1]:.2f} (drop {np.nanmax(y) - ok[-1]:.1f} orders)")
            if not np.all(np.isfinite(y)):
                parts.append("NaN in residuals")
        keys = [c for c in ("CL", "CD", "CMy") if c in hist]
        keys += [c for c in hist if c.startswith(("Avg_Massflow(", "Avg_TotalPress("))][:2]
        keys += [c for c in hist if re.match(r"(TotalTotalEfficiency|PressureRatio)", c)][:2]
        if keys:
            parts.append(", ".join(f"{k} {hist[k][-1]:.5g}" for k in keys))
    return "; ".join(parts)


def history_entry(run_dir: Path, changes: str, history: Path | None = None) -> Path:
    """Append an auto entry for run_dir to docs/HISTORY.md (created with its header)."""
    history = history or run_dir.resolve().parents[1] / "docs" / "HISTORY.md"
    if not history.exists():
        history.parent.mkdir(parents=True, exist_ok=True)
        history.write_text(HISTORY_HEAD)
    line = (f"- **{run_dir.name}** ({time.strftime('%Y-%m-%d %H:%M')}, auto) - changes: "
            f"{changes.strip() or 'base config as is'}. Result: {result_line(run_dir)}.\n")
    with open(history, "a") as fh:
        fh.write(line)
    return history


def mk_nan(line: str) -> bool:
    """A nan / inf printed as a value (e.g. '|  -nan |'), not part of a word."""
    return bool(re.search(r"(?<![A-Za-z_])-?(nan|inf)(?![A-Za-z_])", line, re.I))


def monitor(runs: list[Path], minutes: float, window: int, kind: str, poll: float = 20.0,
            log_name: str = "monitor.log") -> int:
    """Print a status report every `minutes` and at once on a new alert; return the exit
    code at the end of the run(s): 0 finished, 1 failed/stopped."""
    every = max(minutes, 0.05) * 60
    seen: set[str] = set()
    last = -np.inf
    print(f"[monitor] watching {', '.join(str(r) for r in runs)}: report every {minutes:g} min, "
          f"alerts at once (checked every {poll:.0f} s)", flush=True)
    def safe_report(r):
        try:
            return status_report(r, window, kind)
        except Exception as e:                                  # noqa: BLE001 -- never die
            return (f"[monitor] {r.name}  {time.strftime('%Y-%m-%d %H:%M')}  report failed: {e!r}",
                    [], run_state(r if r.is_dir() else r.parent)[0])

    while True:
        reports = [safe_report(r) for r in runs]
        states = [st for _, _, st in reports]
        new = [a for _, al, _ in reports for a in al if a.split(":")[0] + a.split(" ")[0] not in seen]
        done = all(st in ("finished", "failed", "stopped") for st in states)
        if time.time() - last >= every or new or done:
            text = "\n".join(r for r, _, _ in reports)
            if done:
                text += "\n[monitor] run ended: " + ", ".join(f"{r.name} {st}" for r, st in zip(runs, states))
            print(text, flush=True)
            for r in runs:
                d = r if r.is_dir() else r.parent
                try:
                    with open(d / log_name, "a") as fh:
                        fh.write(text + "\n")
                except OSError:
                    pass
            last = time.time()
            for _, al, _ in reports:
                seen.update(a.split(":")[0] + a.split(" ")[0] for a in al)
        if done:
            return 0 if all(st == "finished" for st in states) else 1
        time.sleep(poll)


# ---------------------------------------------------------------------- plotting --
def screen_size() -> tuple[int, int]:
    """Pixel size of the display (Tk), else 1920 x 1080."""
    try:
        import tkinter
        root = tkinter.Tk()
        root.withdraw()
        w, h = root.winfo_screenwidth(), root.winfo_screenheight()
        root.destroy()
        if w > 0 and h > 0:
            return w, h
    except Exception:                                           # noqa: BLE001 -- no display / no Tk
        pass
    return 1920, 1080


def default_size(has_display: bool) -> tuple[int, int]:
    """Just under half the screen width and most of its height (room for title bar and taskbar),
    so the plot can sit beside a terminal or the run's log."""
    sw, sh = screen_size() if has_display else (1920, 1080)
    return int(sw * 0.48), int(sh * 0.86)


DPI = 100


def build_figure(plt, n_panels: int, size_px: tuple[int, int] = (920, 930)):
    """Residual panel across the full width at the top, the diagnostic panels two per row
    below it (one per row if there is only one)."""
    w, h = size_px
    fig = plt.figure(figsize=(w / DPI, h / DPI), dpi=DPI)
    others = n_panels - 1
    ncols = 2 if others > 1 else 1
    rows = (others + ncols - 1) // ncols
    gs = fig.add_gridspec(1 + rows, ncols, height_ratios=[1.6] + [1] * rows)
    axes = [fig.add_subplot(gs[0, :])]
    for i in range(others):
        axes.append(fig.add_subplot(gs[1 + i // ncols, i % ncols]))
    try:                                                         # TkAgg: size and place the window
        fig.canvas.manager.window.wm_geometry(f"{w}x{h}+0+0")
    except Exception:                                            # noqa: BLE001 -- other backends / Agg
        pass
    return fig, axes


def set_robust_ylim(ax, tail: float = 0.9, pad: float = 0.15):
    """Y limits from the 1st-99th percentiles of the last `tail` share of every line, widened
    to include the whole final 20 %, so start-up transients and isolated spikes are clipped
    while the converged tail is always fully visible."""
    lo, hi = np.inf, -np.inf
    for line in ax.lines:
        y = np.asarray(line.get_ydata(), dtype=float)
        y = y[np.isfinite(y)]
        if not y.size:
            continue
        body = y[int(len(y) * (1 - tail)):]
        end = y[int(len(y) * 0.8):]
        p1, p99 = np.percentile(body, [1, 99])
        lo = min(lo, p1, end.min())
        hi = max(hi, p99, end.max())
    if np.isfinite(lo) and np.isfinite(hi):
        span = (hi - lo) or max(abs(hi), 1e-12) * 0.1
        ax.set_ylim(lo - pad * span, hi + pad * span)


def draw(fig, axes, runs, kind, xcol_opt, skip, panels, norm: int = 5):
    styles = ["-", "--", ":", "-."]
    for ax in axes:
        ax.clear()
    ax_res = axes[0]
    title_bits = []
    for ri, (label, hist) in enumerate(runs):
        if not hist:
            continue
        xcol = pick_x(hist, xcol_opt)
        x = hist[xcol][skip:]
        ls = styles[ri % len(styles)]
        tag = f"{label}: " if len(runs) > 1 else ""
        for c in match_columns(hist, [RESIDUAL_PATTERNS[resolve_kind(hist, kind)]]):
            y = hist[c]
            if norm > 0:          # log10(r / max of the first `norm` iterations of this history)
                ref = np.nanmax(y[:norm]) if np.isfinite(y[:norm]).any() else 0.0
                y = y - ref
            ax_res.plot(x, y[skip:], ls, lw=1.1, label=f"{tag}{c}")
        for ax, p in zip(axes[1:], panels):
            for c in match_columns(hist, p["columns"]):
                y = hist[c][skip:]
                ax.plot(x, y, ls, lw=1.2, label=f"{tag}{c}")
        title_bits.append(f"{label} (it {hist[xcol][-1]:.0f})")
    kind = next((resolve_kind(h, kind) for _, h in runs if h), kind)
    if norm > 0:
        ax_res.set_title(f"Residuals ({kind}), relative to their max over the first {norm} iterations",
                         fontsize=9)
        ax_res.set_ylabel("log10(r / r_max,start)")
    else:
        ax_res.set_title(f"Residuals ({kind}, log10)", fontsize=9)
        ax_res.set_ylabel("log10 residual")
    for ax, p in zip(axes[1:], panels):
        ax.set_title(p["name"], fontsize=9)
        ax.set_ylabel(p["ylabel"], fontsize=8)
        if p.get("log"):
            ax.set_yscale("log")
        elif p.get("robust", True):
            set_robust_ylim(ax)
    for ax in axes:
        ax.set_xlabel(xcol_opt or "iteration", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(True, alpha=0.3)
        if ax.lines:
            ax.legend(fontsize=6.5, ncol=2 if len(ax.lines) > 4 else 1, loc="best")
    fig.suptitle("   |   ".join(title_bits), fontsize=9)
    fig.tight_layout()


def default_out(paths: list[Path]) -> Path:
    names = []
    for p in paths:
        d = p if p.is_dir() else p.parent
        names.append(d.name)
    return PROJECT_ROOT / "out" / "figures" / ("_vs_".join(names) + "_resids.png")


def internal_flow(paths) -> bool:
    """True when every run's config has no MARKER_FAR (internal flow: duct, passage...)."""
    cfgs = [read_cfg(p if p.is_dir() else p.parent) for p in paths or []]
    return bool(cfgs) and all(c and "MARKER_FAR" not in c for c in cfgs)


def active_panels(runs, wanted, paths=None):
    if wanted == "none":
        return []
    keys = None if wanted in (None, "all") else {k.strip() for k in wanted.split(",")}
    hide_external = keys is None and internal_flow(paths)
    out = []
    for p in PROJECT_PANELS:
        if keys is not None and p["key"] not in keys:
            continue
        if hide_external and p.get("external"):
            continue
        # only panels with some finite data (all-NaN columns, e.g. SU2's forces when one wall
        # point has NaN friction, would give empty axes)
        if any(np.isfinite(h[c]).any() for _, h in runs if h for c in match_columns(h, p["columns"])):
            out.append(p)
    return out


# ---------------------------------------------------------------------------- main --
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="*", type=Path, help="run folders or history files")
    ap.add_argument("--running", action="store_true",
                    help="add every run folder with an SU2_CFD process now (found via /proc)")
    ap.add_argument("--follow", nargs="?", type=int, const=10, default=None, metavar="N",
                    help="redraw every N new iterations (default 10)")
    ap.add_argument("--poll", type=float, default=2.0)
    ap.add_argument("--kind", choices=sorted(RESIDUAL_PATTERNS), default="auto")
    ap.add_argument("--x", dest="xcol", default=None)
    ap.add_argument("--skip", type=int, default=0)
    ap.add_argument("--norm", type=int, default=5, metavar="N",
                    help="normalise residuals by their max over the first N iterations (0: raw)")
    ap.add_argument("--size", default=None, metavar="WxH", help="figure/window size in pixels")
    ap.add_argument("--window", type=int, default=100)
    ap.add_argument("--panels", default=None)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--label", action="append", default=[], help="display name of a run, in run order (repeat)")
    ap.add_argument("--show", action="store_true")
    ap.add_argument("--no-save", action="store_true")
    ap.add_argument("--status", action="store_true",
                    help="print a text status report of each run (no plot) and exit")
    ap.add_argument("--monitor", nargs="?", type=float, const=5.0, default=None, metavar="MIN",
                    help="text reports every MIN minutes (default 5) and on new alerts, until the run ends")
    ap.add_argument("--history", metavar="CHANGES", default=None,
                    help="append an entry for the run to docs/HISTORY.md (changes: CHANGES) and exit")
    ap.add_argument("--result-line", action="store_true", help="print the one-line result of each run")
    a = ap.parse_args(argv)
    try:                                    # progress lines must arrive at once through pipes / logs
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass
    if a.running:
        a.runs = list(dict.fromkeys([*a.runs, *running_runs()]))
        if not a.runs:
            print("no SU2_CFD process running", file=sys.stderr)
            return 1
    if not a.runs:
        ap.error("give run folders or --running")

    if a.history is not None:
        for r in a.runs:
            print(f"history: {history_entry(r if r.is_dir() else r.parent, a.history)}")
        return 0
    if a.result_line:
        for r in a.runs:
            print(f"{r.name}: {result_line(r if r.is_dir() else r.parent)}")
        return 0

    if a.status:
        rc = 0
        for r in a.runs:
            text, alerts, st = status_report(r, a.window, a.kind)
            print(text)
            rc = max(rc, 1 if alerts else 0)
        return rc
    if a.monitor is not None:
        return monitor(a.runs, a.monitor, a.window, a.kind)

    has_display = bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")) or sys.platform in ("win32", "darwin")
    interactive = (a.show or a.follow is not None) and has_display
    import matplotlib
    if not interactive:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = a.out or default_out(a.runs)
    labels = [(p if p.is_dir() else p.parent).name for p in a.runs]
    if a.label:  # display names, in run order
        labels = a.label + labels[len(a.label):]

    def load():
        runs = []
        for lab, p in zip(labels, a.runs):
            try:
                runs.append((lab, read_history(find_history(p))))
            except FileNotFoundError as e:
                if a.follow is None:
                    raise
                print(f"waiting: {e}")
                runs.append((lab, {}))
        return runs

    def save(fig):
        if a.no_save:
            return
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=130)

    if a.size:
        try:
            size_px = tuple(int(v) for v in a.size.lower().split("x"))
            assert len(size_px) == 2
        except (ValueError, AssertionError):
            ap.error("--size takes WxH in pixels, e.g. 900x950")
    else:
        size_px = default_size(has_display)

    runs = load()
    panels = active_panels(runs, a.panels, a.runs)
    fig, axes = build_figure(plt, 1 + len(panels), size_px)

    if a.follow is None:
        if not any(h for _, h in runs):
            print("no data in history yet", file=sys.stderr)
            return 1
        draw(fig, axes, runs, a.kind, a.xcol, a.skip, panels, a.norm)
        for lab, h in runs:
            if h:
                print(summary(lab, h, pick_x(h, a.xcol), a.kind, a.window, panels))
        save(fig)
        if not a.no_save:
            print(f"wrote {out}")
        if a.show and interactive:
            plt.show()
        return 0

    # --------------------------------------------------------------- follow mode --
    every = max(1, a.follow)
    if interactive:
        plt.ion()
        fig.show()
    last_drawn = -np.inf
    print(f"following {', '.join(labels)}: redraw every {every} iterations (Ctrl-C to stop)")
    try:
        while True:
            runs = load()
            n_now = max((len(h[pick_x(h, a.xcol)]) for _, h in runs if h), default=0)
            # ended: an end line in su2.log, or no SU2 process left (killed or crashed runs too)
            done = all(run_finished(p) or run_state(p if p.is_dir() else p.parent)[0]
                       in ("finished", "failed", "stopped") for p in a.runs)
            if n_now and (n_now >= last_drawn + every or done):
                new_panels = active_panels(runs, a.panels, a.runs)
                if [p["key"] for p in new_panels] != [p["key"] for p in panels]:
                    plt.close(fig)
                    panels = new_panels
                    fig, axes = build_figure(plt, 1 + len(panels), size_px)
                    if interactive:
                        fig.show()
                draw(fig, axes, runs, a.kind, a.xcol, a.skip, panels, a.norm)
                if interactive:
                    fig.canvas.draw_idle()
                save(fig)
                last_drawn = n_now
                its = ", ".join(f"{lab}: {h[pick_x(h, a.xcol)][-1]:.0f}" for lab, h in runs if h)
                print(f"{time.strftime('%H:%M:%S')}  iteration {its}" + ("" if a.no_save else f"  -> {out}"))
            if done:
                why = [run_finished(p) or run_state(p if p.is_dir() else p.parent)[1] for p in a.runs]
                print("run ended (" + ", ".join(why) + ")")
                for lab, h in runs:
                    if h:
                        print(summary(lab, h, pick_x(h, a.xcol), a.kind, a.window, panels))
                if interactive:
                    plt.ioff()
                    plt.show()
                return 0
            if interactive:
                # keep the window responsive without re-rendering it (plt.pause redraws the
                # whole figure on every call; the figure is redrawn only when data arrive)
                fig.canvas.flush_events()
                fig.canvas.start_event_loop(a.poll)
            else:
                time.sleep(a.poll)
    except KeyboardInterrupt:
        print("stopped")
        return 0


if __name__ == "__main__":
    sys.exit(main())
