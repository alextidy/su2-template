#!/usr/bin/env python3
"""
Build the project's report templates under out/report/: a LaTeX report and a Word report
with the sections Introduction, Setup, Results and Conclusions.

    python3 tools/out/report_template.py [--title T] [--author A] [--force] [...]

What goes in
  - Title page fields (title, author, affiliation, date).
  - Introduction: placeholders for aim, background and the benchmark/experiment used.
  - Setup, in two parts, filled automatically where the project holds the information:
      Computational setup (hardware and software): OS, CPU, cores, memory (from the
        header run.sh writes into each sim/<run>/su2.log; the report machine otherwise), SU2
        version (SU2's banner in su2.log), MPI (when known), ranks x threads, mesher and
        version (mesh/*.json records), Python. Host names, kernels, executable paths and build
        names are left out on purpose (report rules, docs/README.md §4.7).
      Physical setup: geometry; domain and boundary conditions (table of every MARKER_* of
        the reference run); physical models (solver, turbulence, fluid, reference conditions,
        rotation...); mesh (records of the meshes the runs use); numerical methods; and the
        cases table: one row per sim/<run>, fixed columns plus every config option whose
        value differs between runs (so it fits any kind of simulation).
    The reference run is the first run folder (alphabetical); without runs, the base config.
  - Results: one figure per PNG/PDF in out/figures/ (or --figures), with the file name as a
    placeholder caption, in the order of their names; then placeholders for discussion.
  - Conclusions: placeholders.

What comes out (in --outdir, default out/report/)
  report.tex       LaTeX source; figures referenced from ../figures/ via \\graphicspath, so
                   regenerated figures appear on the next compile without editing the .tex.
                   Compile with: cd out/report && latexmk -pdf report.tex (or pdflatex+bibtex).
  references.bib   BibTeX database (SU2 reference entry included).
  report.docx      Word document with the same structure; the figures are embedded copies
                   (re-run this script to refresh them).

Content (--content FILE.json): the text of the report, so it can be regenerated without
losing the writing. Keys (all optional):
    "abstract": "text",
    "sections": {"Introduction": [[level, "subtitle or null", [item, ...]], ...], ...}
A section given here replaces the placeholder outline of that section. An item is a
paragraph string; a table key of the automatic tables (HW_TABLE, SW_TABLE, BC_TABLE,
PHYSICS_TABLE, MESH_TABLE, NUMERICS_TABLE, RUN_TABLE); "FIGURES" (every figure in --figures);
{"figure": "path from the project root", "caption": "...", "width": 0.9 (of the text width)};
{"table": {"caption": "...", "header": [...], "rows": [[...], ...]}}; or
{"bullets": ["...", ...]}.
Optional further keys: "labels": {"<run or mesh name>": "display name"} (internal folder and
mesh names are working labels, not report text: every automatic-table cell equal to a key, or to
a key's file stem, is replaced); "omit_rows": ["Host", ...] (rows of the automatic tables to leave out,
by their first cell); "table_captions": {"HW_TABLE": "...", ...} (replace a table's caption);
"mesher": "name and version" (for mesh records without a mesher block);
"reference_run": "<run>" (the run whose config fills the physics,
numerics and boundary-condition tables; default the first run), and "run_info":
{"<run>": {"np": "10", "threads": "1", "su2_bin": "...", "mpi": "...", "su2_build": "...",
"su2_build_note": "..."}} for runs whose logs do not record their parallel layout, executable
or SU2 build.
--runs a,b,c limits the runs (cases table, setup) to those folders; runs whose config sets no
SOLVER are always left out.

Existing files are not overwritten unless --force is given (the .tex/.docx are where the
writing happens, so regenerating them would destroy that work). Use --only tex|docx to
(re)build one of them.

Standard library only (the .docx is written as Office Open XML directly).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import struct
import sys
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SECTIONS = ("Introduction", "Setup", "Results", "Conclusions")

# Columns always shown in the cases table (label, key(s) tried in order). Further columns are
# added automatically for every config option whose value differs between the runs (up to
# MAX_VARYING), so the table shows what defines each run for any kind of simulation.
RUN_TABLE = [
    ("Solver", ("SOLVER",)),
    ("Turb. model", ("KIND_TURB_MODEL",)),
    ("Mesh", ("MESH_FILENAME",)),
    ("Iter.", ("ITER", "TIME_ITER", "EXT_ITER")),
]
MAX_VARYING = 6
# Options never shown as "varying" (bookkeeping, file names, output control).
NOT_VARYING = {"MESH_FILENAME", "SOLUTION_FILENAME", "RESTART_FILENAME", "RESTART_SOL", "CONV_FILENAME",
               "VOLUME_FILENAME", "SURFACE_FILENAME", "OUTPUT_FILES", "OUTPUT_WRT_FREQ", "SCREEN_OUTPUT",
               "HISTORY_OUTPUT", "VOLUME_OUTPUT", "SCREEN_WRT_FREQ_INNER", "TABULAR_FORMAT",
               "INLET_FILENAME", "BREAKDOWN_FILENAME", "SOLUTION_ADJ_FILENAME", "MESH_FORMAT",
               "MARKER_PLOTTING", "MARKER_MONITORING", "ITER", "SOLVER", "KIND_TURB_MODEL"}

# Physical-model and numerics options tabulated from the reference run's config (when present).
PHYSICS_KEYS = [
    ("Solver", "SOLVER"), ("Turbulence model", "KIND_TURB_MODEL"), ("SA options", "SA_OPTIONS"),
    ("SST options", "SST_OPTIONS"), ("Transition model", "KIND_TRANS_MODEL"),
    ("Time domain", "TIME_DOMAIN"), ("Time step [s]", "TIME_STEP"), ("Unsteady scheme", "TIME_MARCHING"),
    ("Fluid model", "FLUID_MODEL"), ("Gamma", "GAMMA_VALUE"), ("Gas constant [J/kg K]", "GAS_CONSTANT"),
    ("Viscosity model", "VISCOSITY_MODEL"), ("Reference viscosity [Pa s]", "MU_REF"),
    ("Conductivity model", "CONDUCTIVITY_MODEL"), ("Prandtl (lam. / turb.)", ("PRANDTL_LAM", "PRANDTL_TURB")),
    ("Mach number", "MACH_NUMBER"), ("Angle of attack [deg]", "AOA"), ("Sideslip [deg]", "SIDESLIP_ANGLE"),
    ("Reynolds number", "REYNOLDS_NUMBER"), ("Reynolds length", "REYNOLDS_LENGTH"),
    ("Free-stream pressure [Pa]", "FREESTREAM_PRESSURE"), ("Free-stream temperature [K]", "FREESTREAM_TEMPERATURE"),
    ("Turbulence intensity", "FREESTREAM_TURBULENCEINTENSITY"), ("Initialisation", "INIT_OPTION"),
    ("Non-dimensionalisation", "REF_DIMENSIONALIZATION"),
    ("Incompressible density / velocity", ("INC_DENSITY_INIT", "INC_VELOCITY_INIT")),
    ("Grid motion", "GRID_MOVEMENT"), ("Rotation rate [rad/s]", "ROTATION_RATE"), ("Motion origin", "MOTION_ORIGIN"),
    ("Reference length / area", ("REF_LENGTH", "REF_AREA")),
    ("Moment reference point", ("REF_ORIGIN_MOMENT_X", "REF_ORIGIN_MOMENT_Y", "REF_ORIGIN_MOMENT_Z")),
    ("Multizone", "MULTIZONE"), ("Zones", "CONFIG_LIST"),
]
NUMERICS_KEYS = [
    ("Convective scheme (flow)", "CONV_NUM_METHOD_FLOW"), ("MUSCL reconstruction (flow)", "MUSCL_FLOW"),
    ("Slope limiter", "SLOPE_LIMITER_FLOW"), ("Venkatakrishnan coefficient", "VENKAT_LIMITER_COEFF"),
    ("JST coefficients", "JST_SENSOR_COEFF"), ("Gradients", "NUM_METHOD_GRAD"),
    ("Time integration (flow)", "TIME_DISCRE_FLOW"), ("Convective scheme (turb.)", "CONV_NUM_METHOD_TURB"),
    ("MUSCL (turb.)", "MUSCL_TURB"), ("CFL", "CFL_NUMBER"), ("CFL adaptation", ("CFL_ADAPT", "CFL_ADAPT_PARAM")),
    ("Linear solver", ("LINEAR_SOLVER", "LINEAR_SOLVER_PREC")),
    ("Linear solver tolerance / iterations", ("LINEAR_SOLVER_ERROR", "LINEAR_SOLVER_ITER")),
    ("Multigrid levels", "MGLEVEL"), ("Iterations", ("ITER", "TIME_ITER", "INNER_ITER")),
    ("Convergence field", "CONV_FIELD"), ("Residual target (log10)", "CONV_RESIDUAL_MINVAL"),
    ("Cauchy criterion", ("CONV_CAUCHY_ELEMS", "CONV_CAUCHY_EPS")),
]
BC_LABELS = {
    "MARKER_EULER": "inviscid (slip) wall", "MARKER_HEATFLUX": "no-slip wall, heat flux [W/m2]",
    "MARKER_ISOTHERMAL": "no-slip wall, temperature [K]", "MARKER_FAR": "far field",
    "MARKER_SYM": "symmetry", "MARKER_INLET": "inlet", "MARKER_OUTLET": "outlet, static pressure [Pa]",
    "MARKER_RIEMANN": "Riemann (characteristic)", "MARKER_GILES": "Giles (non-reflecting)",
    "MARKER_PERIODIC": "periodic (centre, angles, translation)", "MARKER_SHROUD": "stationary wall in rotating frame",
    "MARKER_SUPERSONIC_INLET": "supersonic inlet", "MARKER_SUPERSONIC_OUTLET": "supersonic outlet",
    "MARKER_INTERNAL": "internal", "MARKER_NEARFIELD": "near field", "MARKER_ZONE_INTERFACE": "zone interface",
    "MARKER_MIXINGPLANE_INTERFACE": "mixing plane", "MARKER_TURBOMACHINERY": "turbomachinery row (inflow, outflow)",
    "MARKER_ENGINE_INLET": "engine inlet", "MARKER_ENGINE_EXHAUST": "engine exhaust",
    "MARKER_ACTDISK": "actuator disk", "MARKER_CHT_INTERFACE": "conjugate heat transfer interface",
    "MARKER_SMOLUCHOWSKI_MAXWELL": "slip wall (rarefied)", "MARKER_WALL_FUNCTIONS": "wall function",
    "MARKER_CUSTOM": "custom", "MARKER_DISPLACEMENT": "displacement", "MARKER_LOAD": "load",
}
BC_SKIP = {"MARKER_PLOTTING", "MARKER_MONITORING", "MARKER_ANALYZE", "MARKER_DESIGNING",
           "MARKER_DEFORM_MESH", "MARKER_FLUID_LOAD", "MARKER_MOVING", "MARKER_ANALYZE_AVERAGE",
           "MARKER_INLET_TURBULENT", "MARKER_INLET_SPECIES", "MARKER_SOBOLEVBC", "MARKER_PYTHON_CUSTOM",
           "MARKER_FLUID_LOAD", "MARKER_CFL_ADAPT"}


# ------------------------------------------------------------------------- content --
def read_cfg(path: Path) -> dict[str, str]:
    out = {}
    for line in path.read_text(errors="replace").splitlines():
        line = line.split("%", 1)[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip().upper()] = v.strip()
    return out


def run_cfg_path(d: Path) -> Path | None:
    cfg = d / "config.cfg"
    if cfg.is_file():
        return cfg
    cands = sorted(d.glob("*.cfg"))
    return cands[0] if cands else None


RUN_FILTER: list[str] | None = None      # --runs


def run_dirs(sim: Path) -> list[Path]:
    if not sim.is_dir():
        return []
    out = []
    for d in sorted(p for p in sim.iterdir() if p.is_dir()):
        if d.name in ("template", "templates") or not run_cfg_path(d):
            continue
        if RUN_FILTER is not None and d.name not in RUN_FILTER:
            continue
        if "SOLVER" not in read_cfg(run_cfg_path(d)):       # empty or partial config: not a run
            continue
        out.append(d)
    if RUN_FILTER:
        out.sort(key=lambda d: RUN_FILTER.index(d.name))
    return out


def cfg_value(c: dict, keys) -> str | None:
    keys = (keys,) if isinstance(keys, str) else keys
    vals = [c[k] for k in keys if k in c]
    return " / ".join(vals) if vals else None


def collect_runs(sim: Path) -> tuple[list[str], list[tuple[str, list[str]]]]:
    """(header, rows): one row per run folder; fixed RUN_TABLE columns, the parallel layout,
    then the options whose values differ between runs."""
    dirs = run_dirs(sim)
    cfgs = {d.name: read_cfg(run_cfg_path(d)) for d in dirs}
    varying = []
    if len(cfgs) > 1:
        keys = sorted(set().union(*cfgs.values()) - NOT_VARYING)
        for k in keys:
            if len({c.get(k, "--") for c in cfgs.values()}) > 1:
                varying.append(k)
    varying = varying[:MAX_VARYING]
    header = [h for h, _ in RUN_TABLE] + ["Ranks x threads"] + varying
    rows = []
    for d in dirs:
        c = cfgs[d.name]
        vals = []
        for _, keys in RUN_TABLE:
            v = cfg_value(c, keys) or "--"
            if keys[0] == "MESH_FILENAME":
                v = Path(v).name
            vals.append(v)
        info = log_info(d)
        vals.append(f"{info.get('np', '?')} x {info.get('threads', '?')}" if info else "--")
        vals += [c.get(k, "--") for k in varying]
        rows.append((d.name, vals))
    return header, rows


def log_info(run_dir: Path) -> dict:
    """Hardware / software of a run from its su2.log (run.sh header lines + SU2 banner),
    else the parallel layout from the config header written by run.sh."""
    info = {}
    log = run_dir / "su2.log"
    if log.is_file():
        with open(log, "rb") as fh:
            head = fh.read(20000).replace(b"\0", b"").decode(errors="replace")
        for pat, keys in ((r"run\.sh: host (.*?); os (.*?); kernel (\S+)", ("host", "os", "kernel")),
                          (r"run\.sh: cpu (.*?); logical cores (\d+); memory (\S+) GB", ("cpu", "cores", "memory_gb")),
                          (r"run\.sh: parallel np (\d+), threads (\d+); mpi (.*)", ("np", "threads", "mpi")),
                          (r"run\.sh: su2 (.*)", ("su2_bin",)),
                          (r"run\.sh: build ([^:\n]+)(?:: (.*))?", ("su2_build", "su2_build_note")),
                          (r'Release (\S+) "([^"]+)"', ("su2_version", "su2_name"))):
            m = re.search(pat, head)
            if m:
                info.update((k, g.strip()) for k, g in zip(keys, m.groups()) if g)
    if "threads" not in info:                 # runs not started by run.sh: the command line
        for f in (run_dir / "time.log", log):
            if f.is_file():
                txt = f.read_bytes()[:20000].decode(errors="replace")
                m = re.search(r"SU2_CFD\S*\s+-t\s+(\d+)", txt)
                n = re.search(r"mpirun\S*\s+(?:\S+\s+)*?-np?\s+(\d+)", txt)
                if m:
                    info.setdefault("threads", m.group(1))
                    info.setdefault("np", n.group(1) if n else "1")
                    b = re.search(r"(\S*SU2_CFD)\s", txt)
                    if b:
                        info.setdefault("su2_bin", b.group(1).strip("\"'"))
                    break
    info.update((CONTENT.get("run_info") or {}).get(run_dir.name, {}))
    cfgp = run_cfg_path(run_dir)
    if cfgp and "np" not in info:
        m = re.search(r"^% command: .*--np (\d+) --threads (\d+)", cfgp.read_text(errors="replace"), re.M)
        if m:
            info["np"], info["threads"] = m.groups()
    return info


def this_machine() -> dict:
    """Hardware / software of the machine the report is built on (fallback)."""
    import platform
    info = {"host": platform.node(), "kernel": platform.release(), "cores": str(os.cpu_count())}
    try:
        osr = dict(l.split("=", 1) for l in Path("/etc/os-release").read_text().splitlines() if "=" in l)
        info["os"] = osr.get("PRETTY_NAME", platform.system()).strip('"')
    except OSError:
        info["os"] = f"{platform.system()} {platform.release()}"
    if "microsoft" in platform.release().lower():
        info["os"] += " (WSL2)"
    try:
        for l in open("/proc/cpuinfo"):
            if l.startswith("model name"):
                info["cpu"] = l.split(":", 1)[1].strip()
                break
        for l in open("/proc/meminfo"):
            if l.startswith("MemTotal"):
                info["memory_gb"] = f"{int(l.split()[1]) / 1048576:.1f}"
    except OSError:
        pass
    info["python"] = platform.python_version()
    return info


def mesh_records(sim: Path) -> list[dict]:
    """Mesh records (mesh/<name>.json from tools/mesh/generate_mesh.py) of the meshes the
    runs use, else of every mesh in mesh/."""
    used = set()
    for d in run_dirs(sim):
        m = read_cfg(run_cfg_path(d)).get("MESH_FILENAME")
        if m:
            used.add(Path(m).name)
    recs = []
    for rp in sorted((PROJECT_ROOT / "mesh").glob("*.json")):
        try:
            r = json.loads(rp.read_text())
        except (OSError, ValueError):
            continue
        delivered = Path(r.get("delivered") or "").name or rp.with_suffix(".cgns").name
        if used and delivered not in used:
            continue
        recs.append(r)
    return recs


def build_tables(sim: Path) -> dict:
    """All automatic tables: {key: (caption, header, rows)}."""
    dirs = run_dirs(sim)
    tables = {}
    # ---- computational setup
    infos = {d.name: log_info(d) for d in dirs}
    ref = next((i for i in infos.values() if "host" in i), None)
    src = ""
    if ref is None:
        ref, src = this_machine(), " (of the machine the report was built on)"
    # Report rule (docs/README.md §4.7): no host names, kernels, executable paths or build names.
    hw = [["Operating system", ref.get("os", "--")], ["CPU", ref.get("cpu", "--")],
          ["Logical cores", ref.get("cores", "--")], ["Memory [GB]", ref.get("memory_gb", "--")]]
    hosts = {i.get("host") for i in infos.values() if i.get("host")}
    if len(hosts) > 1:
        hw.append(["Note", f"runs made on {len(hosts)} machines"])
    tables["HW_TABLE"] = (f"Hardware{src}.", ["Item", "Value"], hw)

    su2v = sorted({f"{i['su2_version']} \"{i.get('su2_name', '')}\"" for i in infos.values() if i.get("su2_version")})
    layouts = sorted({f"{i.get('np')} MPI rank(s) x {i.get('threads')} thread(s)" for i in infos.values() if i.get("np")})
    mpis = sorted({i["mpi"] for i in infos.values() if i.get("mpi") and not i["mpi"].startswith("none")})
    recs = mesh_records(sim)
    cmv = sorted({(r.get("mesher") or {}).get("version") for r in recs if (r.get("mesher") or {}).get("version")})
    if not cmv and CONTENT.get("mesher"):  # records without a mesher block
        cmv = [CONTENT["mesher"]]
    sw = [["Flow solver", "SU2 " + (", ".join(su2v) if su2v else "[version]")],
          *([["MPI", ", ".join(mpis)]] if mpis else []),
          ["Parallel layout", "; ".join(layouts) or "--"],
          ["Mesh generator", ", ".join(cmv) if cmv else "[mesher and version]"],
          ["Operating system", ref.get("os", "--")],
          ["Post-processing", f"Python {this_machine()['python']}"]]
    tables["SW_TABLE"] = ("Software.", ["Item", "Value"], sw)

    # ---- physical setup (reference run: the first run; else the base config)
    if dirs:
        refd = next((d for d in dirs if d.name == CONTENT.get("reference_run")), dirs[0])
        ref_name, refc = refd.name, read_cfg(run_cfg_path(refd))
    else:
        base = PROJECT_ROOT / "sim" / "template" / "base_config.cfg"
        ref_name, refc = "sim/template/base_config.cfg", read_cfg(base) if base.is_file() else {}
    note = (" Values of the reference run; the cases table lists what changes between runs."
            if len(dirs) > 1 else "")

    def kv_rows(spec):
        return [[label, v] for label, keys in spec if (v := cfg_value(refc, keys)) is not None]
    tables["PHYSICS_TABLE"] = ("Physical models and reference conditions." + note, ["Item", "Value"],
                               kv_rows(PHYSICS_KEYS) or [["[model]", "[value]"]])
    tables["NUMERICS_TABLE"] = ("Numerical methods and convergence control." + note, ["Item", "Value"],
                                kv_rows(NUMERICS_KEYS) or [["[scheme]", "[value]"]])
    bc_rows = []
    for k, v in refc.items():
        if not k.startswith("MARKER_") or k in BC_SKIP or v.upper() in ("NONE", "( NONE )", "(NONE)"):
            continue
        toks = [t.strip() for t in v.strip("() ").split(",") if t.strip()]
        groups, cur = [], None
        for t in toks:
            try:
                float(t)
                if cur is not None:
                    cur[1].append(t)
            except ValueError:
                if t.upper() == "NONE":
                    continue
                if t.upper().endswith("WALL_FUNCTION") and cur is not None:  # MARKER_WALL_FUNCTIONS pairs
                    cur[1].append(t)
                    continue
                cur = [t, []]
                groups.append(cur)
        for name, vals in groups:
            bc_rows.append([name, BC_LABELS.get(k, k), ", ".join(vals) or "--"])
    tables["BC_TABLE"] = ("Boundary conditions." + note, ["Marker", "Type", "Values"],
                          bc_rows or [["[marker]", "[type]", "[values]"]])
    mrows = []
    for r in recs:
        st = r.get("stats") if isinstance(r.get("stats"), dict) else {}
        if not st and isinstance(r.get("final_mesh"), dict):  # records that keep the counts under "final_mesh"
            st = r["final_mesh"]
        q = r.get("quality") if isinstance(r.get("quality"), dict) else {}
        mrows.append([r.get("name", "?"), str(st.get("cells") if st.get("cells") is not None else "--"),
                      str(st.get("points") if st.get("points") is not None else "--"),
                      str(q.get("sj_min") if q.get("sj_min") is not None else "--"),
                      str(q.get("sj_neg_cells") if q.get("sj_neg_cells") is not None else "--"),
                      ", ".join(r.get("su2_markers") or []) or "--"])
    tables["MESH_TABLE"] = ("Meshes.",
                            ["Mesh", "Cells", "Points", "Min. scaled Jacobian", "Neg. cells", "Markers"],
                            mrows or [["[mesh]", "--", "--", "--", "--", "--"]])
    header, rows = collect_runs(sim)
    tables["RUN_TABLE"] = ("Simulations.", ["Run"] + header,
                           [[n, *v] for n, v in rows] or [["[run name]"] + ["--"] * len(header)])
    # content overrides: display names for internal run/mesh names, rows to drop (by their
    # first cell), captions
    labels = CONTENT.get("labels") or {}
    omit = set(CONTENT.get("omit_rows") or [])
    caps = CONTENT.get("table_captions") or {}

    def lab(v):
        v = str(v)
        return labels.get(v) or labels.get(Path(v).stem) or v
    for k, (cap, head, rws) in list(tables.items()):
        tables[k] = (caps.get(k, cap), head, [[lab(x) for x in r] for r in rws if r[0] not in omit])
    return tables


def collect_figures(figdir: Path) -> list[Path]:
    if not figdir.is_dir():
        return []
    return sorted(p for p in figdir.iterdir() if p.suffix.lower() in (".png", ".pdf", ".jpg", ".jpeg"))


def caption_from(p: Path) -> str:
    return re.sub(r"[_\-]+", " ", p.stem).strip().capitalize() + ". [Describe what is shown.]"


# Placeholder text per section: list of (level, title or None, [paragraphs]). Level 2 is a
# subsection, 3 a sub-subsection. A paragraph that is a key of build_tables() is replaced by
# that table; "FIGURES" by the figures.
CONTENT: dict = {}                        # --content


def outline(project: str):
    base = _outline(project)
    base.update({k: v for k, v in (CONTENT.get("sections") or {}).items() if k in base})
    return base


def abstract() -> str:
    return CONTENT.get("abstract") or "[Summary of aim, method, key results and conclusion in under 200 words.]"


def _outline(project: str):
    return {
        "Introduction": [
            (2, None, [f"[Purpose of the {project} study: the question the CFD analysis answers.]"]),
            (2, "Background", ["[Physical problem, prior work and the references the methods are based on "
                               "(see docs/context/).]"]),
            (2, "Objectives", ["[Numbered objectives / acceptance criteria.]"]),
            (2, "Validation data", ["[Experimental or reference data used for comparison (docs/experiment/): "
                                    "source, conditions, uncertainty.]"]),
        ],
        "Setup": [
            (2, "Computational setup (hardware and software)",
             ["[Where and how the simulations were run: machine, parallel layout, run times.]"]),
            (3, "Hardware", ["HW_TABLE"]),
            (3, "Software", ["SW_TABLE"]),
            (2, "Physical setup", ["[The physical problem as modelled: what is simulated, the assumptions "
                                   "made and why.]"]),
            (3, "Geometry", ["[CAD source (docs/geom/, geom/main/), simplifications, units, reference "
                             "lengths and areas.]"]),
            (3, "Computational domain and boundary conditions",
             ["[Domain extent and the boundary conditions applied on each boundary.]", "BC_TABLE"]),
            (3, "Physical models", ["[Governing equations, turbulence model, fluid properties, reference "
                                    "conditions.]", "PHYSICS_TABLE"]),
            (3, "Mesh", ["[Mesher settings (tools/mesh/), refinement regions (geom/refinement/), quality, "
                         "y+ target, mesh independence.]", "MESH_TABLE"]),
            (3, "Numerical methods", ["[Discretisation, solver and convergence criteria "
                                      "(sim/template/base_config.cfg).]", "NUMERICS_TABLE"]),
            (3, "Cases", ["RUN_TABLE"]),
        ],
        "Results": [
            (2, "Convergence", ["[Residual drop and convergence of the monitored quantities for each case "
                                "(tools/diagnostics/resids.py).]"]),
            (2, "Flow field", ["FIGURES"]),
            (2, "Comparison with experiment", ["[Quantitative comparison against docs/experiment/ data, "
                                               "error metrics.]"]),
            (2, "Discussion", ["[Interpretation, sources of discrepancy, sensitivity.]"]),
        ],
        "Conclusions": [
            (2, None, ["[Answer to the question posed in the Introduction.]",
                       "[Key quantitative findings.]",
                       "[Limitations and recommended further work.]"]),
        ],
    }


# --------------------------------------------------------------------------- LaTeX --
TEX_SPECIAL = {"&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
               "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "\\": r"\textbackslash{}"}


def tex(s: str) -> str:
    return "".join(TEX_SPECIAL.get(ch, ch) for ch in s)


def build_tex(meta, tables, figures, outdir: Path, figdir: Path) -> str:
    rel_fig = Path(os.path.relpath(figdir, outdir))
    L = [r"\documentclass[11pt,a4paper]{article}",
         r"\usepackage[utf8]{inputenc}", r"\usepackage[T1]{fontenc}", r"\usepackage{lmodern}",
         r"\usepackage[margin=25mm]{geometry}", r"\usepackage{graphicx}", r"\usepackage{booktabs}",
         r"\usepackage{amsmath}", r"\usepackage{siunitx}", r"\usepackage{float}",
         r"\usepackage{tabularx}", r"\usepackage[hidelinks]{hyperref}", r"\usepackage[numbers]{natbib}",
         rf"\graphicspath{{{{{rel_fig.as_posix()}/}}}}",
         "",
         rf"\title{{{tex(meta['title'])}}}",
         rf"\author{{{tex(meta['author'])}\\ \small {tex(meta['affiliation'])}}}",
         rf"\date{{{tex(meta['date'])}}}",
         "", r"\begin{document}", r"\maketitle",
         r"\begin{abstract}", tex(abstract()),
         r"\end{abstract}", r"\tableofcontents", ""]
    for sec in SECTIONS:
        L += [rf"\section{{{sec}}}", rf"\label{{sec:{sec.lower()}}}", ""]
        for level, sub, paras in outline(meta["project"])[sec]:
            if sub:
                L += [rf"\{'sub' * (level - 1)}section{{{tex(sub)}}}", ""]
            for p in paras:
                if isinstance(p, dict):
                    L += tex_item(p, outdir)
                elif p in tables:
                    L += tex_table(p, *tables[p])
                elif p == "FIGURES":
                    L += tex_figures(figures)
                else:
                    L += [tex(p), ""]
    L += [r"\bibliographystyle{unsrtnat}", r"\bibliography{references}", "", r"\end{document}", ""]
    return "\n".join(L)


def tex_item(p: dict, outdir: Path) -> list[str]:
    if "figure" in p:
        f = (PROJECT_ROOT / p["figure"]).resolve()
        rel = Path(os.path.relpath(f, outdir)).as_posix()
        return [r"\begin{figure}[H]", r"\centering",
                rf"\includegraphics[width={float(p.get('width', 0.9))}\textwidth]{{{rel}}}",
                rf"\caption{{{tex(p.get('caption', caption_from(f)))}}}", r"\end{figure}", ""]
    if "table" in p:
        t = p["table"]
        return tex_table("TAB_" + re.sub(r"\W+", "_", t.get("caption", "x"))[:20], t.get("caption", ""),
                         t["header"], t["rows"])
    if "bullets" in p:
        return [r"\begin{itemize}"] + [rf"\item {tex(b)}" for b in p["bullets"]] + [r"\end{itemize}", ""]
    return []


def tex_table(key, caption, header, rows):
    wide = len(header) > 2
    cols = ("l" * len(header)) if wide else "lX"
    env = "tabular" if wide else "tabularx"
    width = "" if wide else r"{\textwidth}"
    L = [r"\begin{table}[H]", r"\centering", r"\small" if wide else r"\normalsize",
         rf"\resizebox{{\ifdim\width>\textwidth\textwidth\else\width\fi}}{{!}}{{%" if wide else "",
         rf"\begin{{{env}}}{width}{{{cols}}}", r"\toprule",
         " & ".join(tex(h) for h in header) + r" \\", r"\midrule"]
    L += [" & ".join(tex(str(x)) for x in r) + r" \\" for r in rows]
    L += [r"\bottomrule", rf"\end{{{env}}}" + ("}" if wide else ""),
          rf"\caption{{{tex(caption)}}}", rf"\label{{tab:{key.lower().replace('_table', '')}}}",
          r"\end{table}", ""]
    return [x for x in L if x != ""] + [""]


def tex_figures(figures):
    if not figures:
        return [r"\begin{figure}[H]", r"\centering",
                r"\fbox{\parbox[c][5cm][c]{0.8\textwidth}{\centering [figure from out/figures/]}}",
                r"\caption{[Caption.]}", r"\label{fig:placeholder}", r"\end{figure}", ""]
    L = []
    for f in figures:
        L += [r"\begin{figure}[H]", r"\centering",
              rf"\includegraphics[width=0.9\textwidth]{{{f.name}}}",
              rf"\caption{{{tex(caption_from(f))}}}", rf"\label{{fig:{re.sub(r'[^A-Za-z0-9]+', '-', f.stem)}}}",
              r"\end{figure}", ""]
    return L


BIB = r"""@article{economon2016su2,
  author  = {Economon, Thomas D. and Palacios, Francisco and Copeland, Sean R. and Lukaczyk, Trent W. and Alonso, Juan J.},
  title   = {{SU2}: An Open-Source Suite for Multiphysics Simulation and Design},
  journal = {AIAA Journal},
  volume  = {54},
  number  = {3},
  pages   = {828--846},
  year    = {2016},
  doi     = {10.2514/1.J053813}
}
"""


# ---------------------------------------------------------------------------- DOCX --
W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
EMU_PER_INCH = 914400


def image_size(p: Path) -> tuple[int, int] | None:
    """Pixel (width, height) of a PNG or JPEG, None otherwise."""
    b = p.read_bytes()
    if b[:8] == b"\x89PNG\r\n\x1a\n":
        return struct.unpack(">II", b[16:24])
    if b[:2] == b"\xff\xd8":
        i = 2
        while i < len(b):
            if b[i] != 0xFF:
                i += 1
                continue
            marker = b[i + 1]
            if marker in (0xC0, 0xC1, 0xC2):
                h, w = struct.unpack(">HH", b[i + 5:i + 9])
                return w, h
            i += 2 + struct.unpack(">H", b[i + 2:i + 4])[0]
    return None


def w_par(text: str, style: str | None = None, italic=False, bold=False, align=None) -> str:
    ppr = ""
    if style or align:
        ppr = "<w:pPr>" + (f'<w:pStyle w:val="{style}"/>' if style else "") + \
              (f'<w:jc w:val="{align}"/>' if align else "") + "</w:pPr>"
    rpr = ""
    if italic or bold:
        rpr = "<w:rPr>" + ("<w:b/>" if bold else "") + ("<w:i/>" if italic else "") + "</w:rPr>"
    return f'<w:p>{ppr}<w:r>{rpr}<w:t xml:space="preserve">{xml_escape(text)}</w:t></w:r></w:p>'


def w_table(header: list[str], rows: list[list[str]]) -> str:
    def cell(t, bold=False):
        return (f'<w:tc><w:tcPr><w:tcW w:w="0" w:type="auto"/></w:tcPr>'
                f'{w_par(t, bold=bold)}</w:tc>')
    x = ['<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="5000" w:type="pct"/>'
         '<w:tblBorders>' + "".join(f'<w:{s} w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
                                    for s in ("top", "left", "bottom", "right", "insideH", "insideV")) +
         '</w:tblBorders></w:tblPr><w:tblGrid>' + '<w:gridCol/>' * len(header) + '</w:tblGrid>']
    x.append("<w:tr>" + "".join(cell(h, True) for h in header) + "</w:tr>")
    for r in rows:
        x.append("<w:tr>" + "".join(cell(v) for v in r) + "</w:tr>")
    x.append("</w:tbl>")
    return "".join(x)


def w_image(rid: str, idx: int, name: str, cx: int, cy: int) -> str:
    return (f'<w:p><w:pPr><w:jc w:val="center"/></w:pPr><w:r><w:drawing>'
            f'<wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/>'
            f'<wp:docPr id="{idx}" name="{xml_escape(name)}"/>'
            f'<a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
            f'<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            f'<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            f'<pic:nvPicPr><pic:cNvPr id="{idx}" name="{xml_escape(name)}"/><pic:cNvPicPr/></pic:nvPicPr>'
            f'<pic:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
            f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic>'
            f'</a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>')


STYLES = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="{W_NS}">
 <w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>
  <w:sz w:val="22"/></w:rPr></w:rPrDefault>
  <w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="276" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>
 <w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style>
 <w:style w:type="paragraph" w:styleId="Title"><w:name w:val="Title"/><w:basedOn w:val="Normal"/><w:qFormat/>
  <w:pPr><w:jc w:val="center"/><w:spacing w:before="1200" w:after="240"/></w:pPr><w:rPr><w:b/><w:sz w:val="48"/></w:rPr></w:style>
 <w:style w:type="paragraph" w:styleId="Subtitle"><w:name w:val="Subtitle"/><w:basedOn w:val="Normal"/><w:qFormat/>
  <w:pPr><w:jc w:val="center"/></w:pPr><w:rPr><w:sz w:val="26"/></w:rPr></w:style>
 <w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/>
  <w:pPr><w:keepNext/><w:spacing w:before="360" w:after="120"/><w:outlineLvl w:val="0"/></w:pPr><w:rPr><w:b/><w:sz w:val="32"/></w:rPr></w:style>
 <w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/>
  <w:pPr><w:keepNext/><w:spacing w:before="240" w:after="80"/><w:outlineLvl w:val="1"/></w:pPr><w:rPr><w:b/><w:sz w:val="26"/></w:rPr></w:style>
 <w:style w:type="paragraph" w:styleId="Heading3"><w:name w:val="heading 3"/><w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/>
  <w:pPr><w:keepNext/><w:spacing w:before="200" w:after="60"/><w:outlineLvl w:val="2"/></w:pPr><w:rPr><w:b/><w:i/><w:sz w:val="23"/></w:rPr></w:style>
 <w:style w:type="paragraph" w:styleId="Caption"><w:name w:val="caption"/><w:basedOn w:val="Normal"/><w:qFormat/>
  <w:pPr><w:jc w:val="center"/></w:pPr><w:rPr><w:i/><w:sz w:val="20"/></w:rPr></w:style>
 <w:style w:type="table" w:styleId="TableGrid"><w:name w:val="Table Grid"/>
  <w:tblPr><w:tblCellMar><w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tblCellMar></w:tblPr></w:style>
</w:styles>
"""


def build_docx(meta, tables, figures, path: Path) -> None:
    body, rels, media = [], [], []
    body += [w_par(meta["title"], "Title"), w_par(meta["author"], "Subtitle"),
             w_par(meta["affiliation"], "Subtitle"), w_par(meta["date"], "Subtitle"),
             w_par("Abstract", "Heading1"),
             w_par(abstract())]
    fig_no, img_id, tab_no = 0, 1, 0
    max_w_in = 6.0
    for sec_no, sec in enumerate(SECTIONS, 1):
        body.append(w_par(f"{sec_no}  {sec}", "Heading1"))
        sub_no = subsub_no = 0
        for level, sub, paras in outline(meta["project"])[sec]:
            if sub and level == 2:
                sub_no += 1
                subsub_no = 0
                body.append(w_par(f"{sec_no}.{sub_no}  {sub}", "Heading2"))
            elif sub:
                subsub_no += 1
                body.append(w_par(f"{sec_no}.{sub_no}.{subsub_no}  {sub}", "Heading3"))
            for p in paras:
                if isinstance(p, dict) and "figure" in p:
                    f = (PROJECT_ROOT / p["figure"]).resolve()
                    size = image_size(f) if f.is_file() else None
                    if not size:
                        body.append(w_par(f"[missing figure {p['figure']}]", italic=True))
                        continue
                    fig_no += 1
                    rid = f"rIdImg{fig_no}"
                    target = f"media/fig{fig_no}{f.suffix.lower()}"
                    rels.append((rid, target))
                    media.append((target, f))
                    w_in = max_w_in * float(p.get("width", 0.9)) / 0.9
                    w_in = min(w_in, max_w_in)
                    h_in = w_in * size[1] / size[0]
                    if h_in > 8.0:
                        h_in, w_in = 8.0, 8.0 * size[0] / size[1]
                    body.append(w_image(rid, img_id, f.name, int(w_in * EMU_PER_INCH), int(h_in * EMU_PER_INCH)))
                    img_id += 1
                    body.append(w_par(f"Figure {fig_no}. {p.get('caption', caption_from(f))}", "Caption"))
                elif isinstance(p, dict) and "table" in p:
                    t = p["table"]
                    tab_no += 1
                    body.append(w_table(t["header"], [[str(x) for x in r] for r in t["rows"]]))
                    body.append(w_par(f"Table {tab_no}. {t.get('caption', '')}", "Caption"))
                elif isinstance(p, dict) and "bullets" in p:
                    body += [w_par("\u2022  " + b) for b in p["bullets"]]
                elif isinstance(p, dict):
                    continue
                elif p in tables:
                    caption, header, rows = tables[p]
                    tab_no += 1
                    body.append(w_table(header, rows))
                    body.append(w_par(f"Table {tab_no}. {caption}", "Caption"))
                elif p == "FIGURES":
                    shown = [f for f in figures if f.suffix.lower() in (".png", ".jpg", ".jpeg")]
                    if not shown:
                        body.append(w_par("[Figure from out/figures/]", align="center", italic=True))
                        body.append(w_par("Figure 1. [Caption.]", "Caption"))
                    for f in shown:
                        size = image_size(f)
                        if not size:
                            continue
                        fig_no += 1
                        rid = f"rIdImg{fig_no}"
                        target = f"media/fig{fig_no}{f.suffix.lower()}"
                        rels.append((rid, target))
                        media.append((target, f))
                        w_in = max_w_in
                        h_in = w_in * size[1] / size[0]
                        if h_in > 8.0:
                            h_in, w_in = 8.0, 8.0 * size[0] / size[1]
                        body.append(w_image(rid, img_id, f.name, int(w_in * EMU_PER_INCH), int(h_in * EMU_PER_INCH)))
                        img_id += 1
                        body.append(w_par(f"Figure {fig_no}. {caption_from(f)} (source: out/figures/{f.name})", "Caption"))
                else:
                    body.append(w_par(p))
    body.append(w_par("References", "Heading1"))
    body.append(w_par("[1] T. D. Economon, F. Palacios, S. R. Copeland, T. W. Lukaczyk, J. J. Alonso, "
                      "“SU2: An Open-Source Suite for Multiphysics Simulation and Design,” "
                      "AIAA Journal 54(3), 828–846, 2016. doi:10.2514/1.J053813"))
    sect = ('<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>'
            '<w:pgMar w:top="1418" w:right="1418" w:bottom="1418" w:left="1418" w:header="709" w:footer="709" w:gutter="0"/>'
            '</w:sectPr>')
    document = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                f'<w:document xmlns:w="{W_NS}" xmlns:r="{R_NS}" '
                f'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing">'
                f'<w:body>{"".join(body)}{sect}</w:body></w:document>')
    exts = {Path(t).suffix.lstrip(".") for t, _ in media}
    ctypes = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
              '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
              '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
              '<Default Extension="xml" ContentType="application/xml"/>' +
              "".join(f'<Default Extension="{e}" ContentType="image/{"jpeg" if e in ("jpg", "jpeg") else e}"/>'
                      for e in sorted(exts)) +
              '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
              '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
              '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
              '</Types>')
    root_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
                 '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
                 '</Relationships>')
    doc_rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>' +
                "".join(f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="{t}"/>'
                        for rid, t in rels) + '</Relationships>')
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
            f'<dc:title>{xml_escape(meta["title"])}</dc:title><dc:creator>{xml_escape(meta["author"])}</dc:creator>'
            f'<dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>'
            f'<dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified></cp:coreProperties>')
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", ctypes)
        z.writestr("_rels/.rels", root_rels)
        z.writestr("docProps/core.xml", core)
        z.writestr("word/document.xml", document)
        z.writestr("word/styles.xml", STYLES)
        z.writestr("word/_rels/document.xml.rels", doc_rels)
        for target, src in media:
            z.write(src, "word/" + target)


# ---------------------------------------------------------------------------- main --
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--title", default=None, help="default: '<project> CFD analysis'")
    ap.add_argument("--author", default="[Author]")
    ap.add_argument("--affiliation", default="[Affiliation]")
    ap.add_argument("--date", default=dt.date.today().isoformat())
    ap.add_argument("--project", default=PROJECT_ROOT.name, help="project name (default: project folder name)")
    ap.add_argument("--outdir", type=Path, default=PROJECT_ROOT / "out" / "report")
    ap.add_argument("--figures", type=Path, default=PROJECT_ROOT / "out" / "figures")
    ap.add_argument("--sim", type=Path, default=PROJECT_ROOT / "sim")
    ap.add_argument("--only", choices=("tex", "docx"), default=None)
    ap.add_argument("--force", action="store_true", help="overwrite existing report files")
    ap.add_argument("--content", type=Path, default=None,
                    help="JSON with the report text (abstract, sections); see the docstring")
    ap.add_argument("--runs", default=None, help="comma-separated run folders to report (default: all)")
    a = ap.parse_args(argv)
    global RUN_FILTER, CONTENT
    if a.runs:
        RUN_FILTER = [r.strip() for r in a.runs.split(",") if r.strip()]
    if a.content:
        CONTENT = json.loads(a.content.read_text())

    meta = {"title": a.title or f"{a.project}: CFD analysis", "author": a.author,
            "affiliation": a.affiliation, "date": a.date, "project": a.project}
    outdir = a.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    tables = build_tables(a.sim.resolve())
    figures = collect_figures(a.figures.resolve())

    targets = []
    if a.only in (None, "tex"):
        targets += [("report.tex", lambda p: p.write_text(build_tex(meta, tables, figures, outdir, a.figures.resolve()))),
                    ("references.bib", lambda p: p.write_text(BIB))]
    if a.only in (None, "docx"):
        targets += [("report.docx", lambda p: build_docx(meta, tables, figures, p))]
    rc = 0
    for name, write in targets:
        p = outdir / name
        if p.exists() and not a.force:
            print(f"kept {p} (exists; --force to overwrite)")
            continue
        write(p)
        print(f"wrote {p}")
    print(f"{len(tables['RUN_TABLE'][2])} run(s) tabulated, {len(figures)} figure(s) included; "
          f"software: {'; '.join(v for _, v in tables['SW_TABLE'][2][:1] + tables['SW_TABLE'][2][4:5])}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
