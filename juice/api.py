"""
juice.py — JUICE from code
==========================

Everything the JUICE windows do, as plain Python calls.  The windows themselves use the same
functions, so an experiment built here and one built by clicking produce the same files.

    import juice

    exp = juice.new_experiment("isoprene_day", chamber="SAPHIR")
    c = exp.conditions
    c.date, c.start, c.end = "2024-07-09", "06:00", "18:00"
    c.source = "manual"                      # manual | archive | file
    c.roof_open = [("08:00", "16:00")]
    exp.precursors = ["C5H8"]                # MCM names: the mechanism subset is cut from the full MCM
    exp.injections = [juice.Injection(name="NO", products="NO", total_ppb="5", start="07:30"),
                      juice.Injection(name="isoprene", products="C5H8", total_ppb="10", start="08:30")]

    run = juice.run(exp, r"D:\\runs\\isoprene_day", solver="fast")   # write -> prepare -> solve
    print(run.summary())
    o3 = run.results().ppb("O3")

The four steps can also be called one by one (what juice.run does):

    files   = juice.write(exp, out_dir)                    # <name>.enz, <name>.easy, chemistry/, <name>.experiment.json
    json    = juice.prepare(exp, out_dir, solver="fast")   # + EASY -> ELOG -> <name>.json (the solver input)
    cs      = juice.solve(json)                            # scenario_runner in its own process -> <name>.cs
    results = juice.results(cs)                            # the .cs as a table

What to choose from:

    juice.chambers()     chamber profiles (SAPHIR, generic_lamps, ...)
    juice.mechanisms()   base mechanisms and add-ons
    juice.solvers()      solver profiles with what each one costs
    juice.templates()    the experiment templates of the Start step
    juice.OPTIONS        the allowed values of the fields that take a keyword

Field cases (site, plume, Lagrangian parcel) work the same way with juice.new_field_case().

Every experiment the windows prepare also gets a <name>_run.py next to its files (juice.write_script):
the same experiment written out as code, which runs it from start to end when executed.
"""
from __future__ import annotations
from juice._root import ROOT as _JUICE_ROOT

import datetime as _dt
import os
import subprocess
import sys
from dataclasses import fields, is_dataclass
from typing import Dict, List, Optional, Tuple, Union

HERE = _JUICE_ROOT
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from juice.core import experiment_spec as es                                    # noqa: E402
from juice.core import field_spec as fs                                         # noqa: E402
from juice.chemistry import mechanism_registry as mreg                               # noqa: E402
from juice.core import scenario_prep as sp                                      # noqa: E402

from juice.core.experiment_spec import (ExperimentSpec, Conditions, ChamberEffects,  # noqa: E402,F401
                             InjectionEvent as Injection)
from juice.core.field_spec import FieldSpec                                # noqa: E402,F401

Spec = Union[ExperimentSpec, FieldSpec]

# the fields that take one of a few keywords: shown in the generated scripts and in the tutorial
OPTIONS: Dict[str, Tuple[str, ...]] = {
    "solver": tuple(sp.SOLVER_PROFILES),
    "conditions.source": ("manual", "archive", "file"),
    "conditions.temperature_mode": ("enz", "const"),
    "conditions.j_source": ("measured", "clear_sky"),
    "gecko_core": ("gecko", "mcm"),
    "field.run_type": tuple(fs.RUN_TYPES),
    "field.dilution": tuple(fs.DILUTION_SOURCES),
}


# ── what to choose from ───────────────────────────────────────────────────────────────────────────
def chambers() -> Dict[str, str]:
    """Chamber profile id -> its name (setups/chambers/*.chamber.json)."""
    from juice.core import chambers as ch
    return {k: (getattr(p, "name", "") or k) for k, p in ch.load_dir().items()}


def mechanisms() -> Dict[str, Dict[str, str]]:
    """{'bases': {id: name}, 'addons': {id: name}} of the mechanism registry."""
    return {"bases": {k: getattr(b, "name", k) for k, b in mreg.load_bases().items()},
            "addons": {k: getattr(a, "name", k) for k, a in mreg.load_addons().items()}}


def solvers(toml: str = "") -> Dict[str, str]:
    """Solver profile -> one-line summary (with the numbers of the settings file applied)."""
    return {k: str(v.get("summary", "")) for k, v in sp.solver_profiles(toml or default_toml()).items()}


def templates() -> Dict[str, str]:
    """Template name -> path (setups/templates/*.experiment.json)."""
    return es.list_templates()


def default_toml() -> str:
    """The settings file the windows use: GG_GUI.toml, else settings.toml next to JUICE ('' if none)."""
    return sp.pick_toml([])


def paths(toml: str = "") -> Dict[str, str]:
    """[paths] of the settings file: include_dir (the include files), output_root, easy_root."""
    return sp.load_paths(toml or default_toml())


# ── building an experiment ───────────────────────────────────────────────────────────────────────
def new_experiment(name: str = "experiment", chamber: str = "SAPHIR", template: str = "") -> ExperimentSpec:
    """A chamber experiment with the defaults of `chamber` (what picking the chamber on the Start step
    does), or a copy of a template (templates() lists them; the template's own chamber is kept)."""
    if template:
        path = templates().get(template, template)
        _t, _d, spec = es.load_template(path)
        spec.name = name
        return spec
    spec = ExperimentSpec(name=name)
    es.apply_chamber(spec, chamber)
    return spec


def new_field_case(name: str = "field_case", run_type: str = "constrained", table: str = "") -> FieldSpec:
    """A field case of one kind of run (constrained | plume | lagrangian) reading `table`, with the
    dilution that kind of run uses by default (what the first step of the field window does)."""
    if run_type not in fs.RUN_TYPES:
        raise ValueError(f"run_type must be one of {', '.join(fs.RUN_TYPES)}")
    return FieldSpec(name=name, run_type=run_type, table=os.path.abspath(table) if table else "",
                     dilution=fs.DEFAULT_DILUTION[run_type])


def load(path: str) -> Spec:
    """An experiment (.experiment.json) or field case (.field.json) saved by JUICE."""
    return fs.load_spec(path) if path.lower().endswith(fs.SPEC_SUFFIX) else es.load_spec(path)


def save(spec: Spec, path: str) -> str:
    return fs.save_spec(spec, path) if isinstance(spec, FieldSpec) else es.save_spec(spec, path)


def check(spec: Spec, out_dir: str = "", toml: str = "") -> List[Tuple[str, str]]:
    """[(level, message)], level 'error' | 'warning' | 'info': the checks of the review panel.
    juice.write refuses an experiment with errors."""
    if isinstance(spec, FieldSpec):
        _table, rep = fs.check(spec)
        return ([("error", m) for m in rep.errors] + [("warning", m) for m in rep.warnings]
                + [("info", m) for m in rep.info])
    known = es.known_species_for(spec, paths(toml)["include_dir"], out_dir)
    return list(es.validate(spec, known))


# ── the four steps ───────────────────────────────────────────────────────────────────────────────
def write(spec: Spec, out_dir: str, toml: str = "") -> dict:
    """Write the input files: <name>.enz, <name>.easy, the mechanism subset in chemistry/ and the saved
    spec (<name>.experiment.json or .field.json).  Returns {'enz', 'easy', 'spec_path', 'notes', ...}."""
    out_dir = os.path.abspath(out_dir)
    if isinstance(spec, FieldSpec):
        from juice.core import field_scenario as fsc
        table, rep = fs.check(spec)
        if not rep.ok or table is None:
            raise ValueError("the field case has errors:\n" + rep.text())
        return fsc.write_case(spec, table, out_dir)
    errors = [m for lvl, m in check(spec, out_dir, toml) if lvl == "error"]
    if errors:
        raise ValueError("the experiment has errors:\n  " + "\n  ".join(errors))
    res = es.write_experiment(spec, out_dir)
    res["spec_path"] = es.save_spec(spec, os.path.join(out_dir, spec.name + ".experiment.json"))
    return res


RUN_OPTIONS = {"live_settings": "True (default): settings that depend on species or time (RO2, COA) are evaluated "
                               "at every step of the solver; False: held for an output step, as EASY <= 6.00",
               "ode_threads": "cores for the reaction kernels of mechanisms with at least ode_threads_min_reactions, "
                              "for this run (without it: the number chosen in JUICE, box 'Cores' / juice.core.cores, "
                              "else that of the settings file, else 4; never more than the computer has)",
               "ode_threads_min_reactions": "below this many reactions one core is used (default 20000)",
               "atol_floor": "absolute tolerance floor in molecules cm-3 (default 100)",
               "output_format": "cs (default): text .cs/.kv/.pd; h5: one compact <name>.cs.h5 that holds the three "
                                "tables (one block per column, float32); both.  The viewer and the readers find a "
                                "table in the .cs.h5 under the name of its text file",
               "h5_dtype": "float32 (default) or float64 for the .cs.h5",
               "h5_compress": "True: zlib in the .cs.h5 (smaller, slower)",
               "rate_tables": "True / False: write the rate tables .kv and .pd (without it: as export_kv_pd says)",
               "rate_npz": "True / False: write <name>_kinetics.npz and <name>_reactions.csv, the rate files the viewer "
                           "reads for Process Analysis, Reactivity and Pathways when the rate tables are not in a "
                           "compact file (without it: as export_kv_pd says, and not written when the compact file "
                           "<name>.cs.h5 holds the rate tables: the viewer reads the rates from there)",
               "koh_column": "True: the OH reactivity [1/s] as column KOH of the results (needs no rate files)",
               "rates_in_run": "True (default): rate constants and turnovers of the rate output are taken during the "
                               "run, after each output row, from the buffers of the solver (TWOSTEP and warm BDF); "
                               "False: all are evaluated again after the run, from the results",
               "local_write": "auto (default): for a run folder on a network drive the result files are written on this "
                              "computer first and moved to the run folder at the end, when the space is there; "
                              "True: always; False: always straight into the run folder",
               "local_write_dir": "folder on this computer for local_write (default: the system's temporary folder)",
               "koh_species": "name of the OH radical for koh_column and the kOH of the .pd (default OH, else GHO)"}


def prepare(spec: Spec, out_dir: str, solver: Optional[str] = None, toml: str = "", kv_pd: bool = True,
            files: Optional[dict] = None, options: Optional[dict] = None) -> str:
    """Write the files (unless `files` from write() is given) and turn them into the solver input
    <name>.json: EASY -> ELOG -> scenario JSON, with the solver profile `solver` (None = the settings
    file's).  kv_pd: also export reaction rates and the k/v tables (slower, needed for Process Analysis).
    options: run options on top of the profile for this run only, e.g. {'live_settings': False} (RUN_OPTIONS).
    Returns the JSON path."""
    toml = toml or default_toml()
    res = files or write(spec, out_dir, toml)
    if isinstance(spec, FieldSpec):
        extra, version = list((spec.chemistry or {}).get("include_dirs") or []), ""
    else:
        extra, version = list(spec.include_dirs), (spec.easy_version or None)
    return sp.prepare_scenario(res, paths(toml)["include_dir"], kv_pd, toml, extra_dirs=extra,
                               easy_version=version, solver={**sp.solver_from_toml(toml, solver), **(options or {})})


def solve(json_path: str, toml: str = "", log: Optional[str] = None) -> str:
    """Run the solver (scenario_runner.py, in its own process, as the Run step does) on a prepared
    <name>.json.  log: a file for the solver output (None = <name>_run.log next to the JSON,
    '' = the console).  Returns the path of the results file <name>.cs; raises if the run fails."""
    toml = toml or default_toml()
    args = [sys.executable, "-u", "-m", "juice.core.scenario_runner", json_path] + (["--toml", toml] if toml else [])
    env = {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONUTF8": "1"}
    if log is None:
        log = json_path[:-5] + "_run.log"
    if log:
        with open(log, "w", encoding="utf-8") as fh:
            rc = subprocess.run(args, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=HERE).returncode
    else:
        rc = subprocess.run(args, env=env, cwd=HERE).returncode
    cs = json_path[:-5] + ".cs"
    if rc != 0 or not (os.path.isfile(cs) or os.path.isfile(cs + ".h5")):     # .cs.h5: run option output_format = h5
        raise RuntimeError(f"the solver stopped (exit code {rc})" + (f"; see {log}" if log else ""))
    return cs


class Results:
    """A results file (.cs) as a table: .df has TIME (s since 2000-01-01 UTC) and one column per species
    in molecules cm-3; .utc and .hour give the time axis; .ppb(name) converts with the air density."""

    def __init__(self, cs_path: str, pressure_hPa: float = 1013.25, temperature_K: float = 298.0, spec=None):
        from juice.tools.run_benchmark import parse_cs_file
        self.path = cs_path
        self.df = parse_cs_file(cs_path)
        self.M = pressure_hPa * 100.0 / (1.380649e-23 * temperature_K) * 1e-6     # molecules cm-3
        self.spec = spec

    @property
    def species(self) -> List[str]:
        return [c for c in self.df.columns if c != "TIME"]

    @property
    def utc(self):
        epoch = _dt.datetime(2000, 1, 1, tzinfo=_dt.timezone.utc)
        return [epoch + _dt.timedelta(seconds=float(t)) for t in self.df["TIME"]]

    @property
    def hour(self):
        """Hours since midnight UTC of the first output time."""
        t = self.df["TIME"].to_numpy(float)
        return (t - (t[0] // 86400.0) * 86400.0) / 3600.0

    def __getitem__(self, name: str):
        return self.df[name].to_numpy(float)

    def ppb(self, name: str):
        """Mixing ratio in ppb, with the model's own air density (the M column of the results file; the
        pressure and temperature given only when a file has no M column)."""
        M = self.df["M"].to_numpy(float) if "M" in self.df.columns else self.M
        return self[name] / M * 1e9

    def plot(self, species: List[str], path: str = "", show: Optional[bool] = None):
        """One panel per species against the hour of the day (UTC). Radicals (RADICALS) in molecules cm-3,
        everything else in ppb. For a chamber experiment the hours with the roof open or the lights on are
        shaded. path: also save the figure there (.png, .pdf, .svg). show: open the window (default: only
        when nothing is saved). Returns the matplotlib figure."""
        import matplotlib.pyplot as plt
        missing = [s for s in species if s not in self.df.columns]
        if missing:
            raise KeyError(f"not in the results: {', '.join(missing)} (r.species lists what is)")
        n = len(species)
        ncols = 1 if n <= 3 else 2
        nrows = -(-n // ncols)
        fig, axes = plt.subplots(nrows, ncols, sharex=True, squeeze=False, figsize=(5.5 * ncols, 2.2 * nrows + 0.6))
        h = self.hour
        lit = [(_hours(a), _hours(b)) for a, b in self.spec.conditions.roof_open] if isinstance(self.spec, ExperimentSpec) else []
        for ax, name in zip(axes.flat, species):
            radical = name in RADICALS
            ax.plot(h, self[name] if radical else self.ppb(name), lw=1.4)
            ax.set_ylabel(f"{name}\n[{'cm$^{-3}$' if radical else 'ppb'}]")
            for a, b in lit:
                ax.axvspan(a, b, color="gold", alpha=0.15, lw=0)
            ax.grid(alpha=0.3)
        for ax in axes.flat[n:]:
            ax.set_visible(False)
        for ax in axes[-1]:
            ax.set_xlabel("hour of the day (UTC)")
        name = getattr(self.spec, "name", "") or os.path.splitext(os.path.basename(self.path))[0]
        fig.suptitle(name + ("   (shaded: " + ("lights on" if _lamp_chamber(self.spec) else "roof open") + ")" if lit else ""))
        fig.tight_layout()
        if path:
            fig.savefig(path, dpi=150)
        if show if show is not None else not path:
            plt.show()
        return fig


# species that Results.plot shows in molecules cm-3 instead of ppb
RADICALS = {"OH", "HO2", "NO3", "O", "O1D", "O3P", "RO2", "CH3O2", "HO"}


def _hours(hhmm: str) -> float:
    hh, mm = hhmm.split(":")
    return int(hh) + int(mm) / 60.0


def _lamp_chamber(spec) -> bool:
    if not isinstance(spec, ExperimentSpec):
        return False
    try:
        from juice.core import chambers as chm
        return chm.chamber(spec.conditions.chamber_name).light_type == "lamps"
    except Exception:
        return False


def results(cs_path: str, spec: Optional[Spec] = None) -> Results:
    """Read a results file; with the experiment given, ppb() uses its pressure and temperature and plot()
    shades the hours the roof was open or the lights on."""
    if isinstance(spec, ExperimentSpec):
        return Results(cs_path, spec.conditions.pressure_hPa, spec.conditions.temperature_K, spec)
    return Results(cs_path, spec=spec)


def skill(case: FieldSpec, cs_path: str) -> Tuple[List[dict], str]:
    """Field case: the model against the O_ columns of its table, per species: n, means, bias, normalised
    mean bias, RMSE and R² (ppb, the model interpolated to the table's times).  Writes <name>_skill.csv next
    to the results, as the field window's Run step does.  Returns (rows, path); path '' without O_ columns."""
    from juice.core import field_scenario as fsc
    table, rep = fs.check(case)
    if table is None:
        raise ValueError("the field case has errors:\n" + rep.text())
    return fsc.skill_table(cs_path, table), fsc.write_skill(cs_path, table)


class Run:
    """What juice.run returns: the files of one run and its results (and, for a field case, the skill
    table: .skill_path)."""

    def __init__(self, spec: Spec, out_dir: str, files: dict, json_path: str, cs_path: str, seconds: float):
        self.spec, self.out_dir, self.files, self.json, self.cs, self.seconds = spec, out_dir, files, json_path, cs_path, seconds
        self.skill_path = ""

    def results(self) -> Results:
        return results(self.cs, self.spec)

    def summary(self) -> str:
        r = self.results()
        lines = [f"{self.spec.name}: {len(r.df)} output times, {len(r.species)} species, {self.seconds:.0f} s",
                 f"  results  {self.cs}", f"  inputs   {os.path.dirname(self.json)}"]
        for n in ("O3", "NO", "NO2", "OH", "HO2"):
            if n in r.df.columns:
                v = r[n]
                lines.append(f"  {n:4s} start {v[0]:.3e}  end {v[-1]:.3e}  max {v.max():.3e} molec/cm3")
        return "\n".join(lines)


def run(spec: Spec, out_dir: str = "", solver: Optional[str] = None, toml: str = "", kv_pd: bool = True,
        log: Optional[str] = None, script: bool = True, options: Optional[dict] = None) -> Run:
    """write -> prepare -> solve.  out_dir: the run folder ('' = <output_root>/<name>, output_root from the
    settings file, runs/ by default).  script: also write <name>_run.py (this experiment as code).
    options: run options for this run only, e.g. {'live_settings': False} (RUN_OPTIONS).
    Returns a Run (files, JSON, results file, run time)."""
    import time
    toml = toml or default_toml()
    out_dir = out_dir or os.path.join(paths(toml)["output_root"], spec.name)
    t0 = time.time()
    files = write(spec, out_dir, toml)
    if script:
        write_script(spec, os.path.join(os.path.abspath(out_dir), spec.name + "_run.py"), solver=solver, toml=toml, kv_pd=kv_pd)
    js = prepare(spec, out_dir, solver, toml, kv_pd, files=files, options=options)
    cs = solve(js, toml, log)
    out = Run(spec, os.path.abspath(out_dir), files, js, cs, time.time() - t0)
    if isinstance(spec, FieldSpec):                    # the field window's Run step writes it too
        out.skill_path = skill(spec, cs)[1]
    return out


# ── an experiment as code ────────────────────────────────────────────────────────────────────────
# <name>_run.py follows the steps of the window. It writes what the experiment sets, i.e. every field that
# differs from what new_experiment(name, chamber) gives, with what it means; so it rebuilds the experiment exactly
# and stays short. The layouts below give the order and the comments.
# A layout entry is ("# text", None) for a comment line, ("", None) for an empty line, or (field, comment).

_RULE = "# " + "═" * 100

_CHAMBER_LAYOUT = {
    "conditions": [
        ("# Which day and window (UTC); with typed conditions the date only sets the sun's position.", None),
        ("date", "YYYY-MM-DD, UTC"),
        ("start", "HH:MM UTC"),
        ("end", "HH:MM UTC"),
        ("step_s", "output step in seconds: one ENZ row and one result row per step"),
        ("", None),
        ("# Where the physical conditions come from. 'file': a CSV/Excel table you prepare (columns T, p, H2O or RH,",
         None),
        ("#   flow, roof, jNO2/jO1D/..., NO/NO2/O3; missing ones fall back to the constants below). An empty, documented",
         None),
        ("#   table: import measured_inputs; measured_inputs.write_template('my_conditions.csv'). An ENZ file works too.",
         None),
        ("source", "manual | file | archive (the SAPHIR data archive of that day)"),
        ("input_file", "the table for source 'file' (full path)"),
        ("archive_root", "the archive drive for source 'archive'"),
        ("", None),
        ("# Constants: used for anything the file or archive does not give.", None),
        ("temperature_K", "K"),
        ("temperature_mode", "const = temperature_K | enz = the T column of the file/archive"),
        ("pressure_hPa", "hPa"),
        ("h2o_percent", "water vapour, vol-%"),
        ("flow_m3h", "replenishment flow, m3/h: sets the dilution"),
        ("", None),
        ("# Light: roof open (lamp chamber: lights on) as [(open, close), ...]; a 'roof' column of the file wins.",
         None),
        ("roof_open", "[(HH:MM, HH:MM), ...]"),
        ("j_source", "clear_sky = the mechanism's clear-sky J | measured = jNO2, jO1D, ... of the file/archive"),
        ("", None),
        ("# Held to measurements at every step (NO, NO2, O3; needs source 'file' or 'archive' with those columns).",
         None),
        ("constrain_species", "e.g. ['NO2', 'O3']"),
        ("chamber_name", "the chamber profile (set by new_experiment above)"),
    ],
    "chemistry": [
        ("base_mechanism", "juice.mechanisms()['bases']: MCM_v3.3.1 | CRACMM2 | CRACMM1_aq | RACM2 | a GECKO-A base"),
        ("precursors", "MCM names of the compounds; the MCM subset is cut from them (empty for a lumped base)"),
        ("addons", "juice.mechanisms()['addons'], e.g. ['NOAA_BB']"),
        ("inorganic_only", "True: inorganic chemistry and chamber sources only, no VOC"),
        ("mechanism_stem", "instead of precursors: an existing EASY include set (with include_dirs)"),
        ("include_dirs", "folders searched for #include files (your own chemistry, an imported experiment's)"),
        ("extra_includes", "your own EASY include files, loaded after the mechanism"),
        ("gecko_core", "GECKO-A base only: gecko (its own inorganic core) | mcm (MCM core + measured-J include)"),
        ("gecko_partitioning", "GECKO-A base only: load the gas-particle-wall partitioning include"),
        ("partitioning", "MCM with precursors: True writes the gas-particle-wall partitioning of every closed-shell organic"),
        ("volatility_method", "C* for it: simpol | nannoolal | evaporation | li_evap | li2016 | donahue2011"),
        ("partition_cstar_max", "leave out species with C* above this (ug m-3); 0 = every species"),
        ("partition_cw_cap", "wall capacity C_w held constant above this C* (ug m-3), e.g. 1e4; 0 = it rises with C*^0.6 without limit"),
        ("particles", "none (walls only) | mono (particle_d_nm, particle_n_cm3) | file (particle_file: a size distribution)"),
        ("", None),
        ("# Initial values: everything starts at initial_all molecules cm-3; initials are expressions inside CONST()",
         None),
        ("#   (M = air density, so '20e-9*M' is 20 ppb).", None),
        ("initial_all", "molecules cm-3 for every species not listed in initials"),
        ("initials", "[(species, expression), ...], e.g. [('O3', '30e-9*M')]"),
        ("", None),
        ("# Rate changes: (reaction as the mechanism writes it, new rate in EASY notation or '0' to remove, comment).",
         None),
        ("reaction_adjustments", "e.g. [('OH + NO2 --> HNO3', '1.1*KMT08', 'test: +10 %')]"),
    ],
    "chamber": [
        ("# Each process: a switch and its EASY expressions (they use the ENZ inputs: HV_in = roof, T_in, jno2, FLOW).",
         None),
        ("hono", "HONO wall source under light"),
        ("hono_lhs", None), ("hono_rhs", None), ("hono_const", "strength"), ("hono_rate", None),
        ("hcho", "HCHO wall source under light"),
        ("hcho_lhs", None), ("hcho_rhs", None), ("hcho_const_name", None), ("hcho_const", "strength"), ("hcho_rate", None),
        ("bgreac", "background OH reactivity 'Y'"),
        ("y_name", None), ("y_product", "what Y + OH makes"), ("y_ppb", "CO-equivalents, ppb"),
        ("y_expr", "a full expression instead of y_ppb"), ("y_rate", None),
        ("dilution", "dilution by the replenishment flow"),
        ("dilute_expr", "the dilution rate, 1/s"), ("dil_value", None), ("dil_flow_const", "a constant flow instead of the ENZ column"),
        ("tracer_dilution", "tracers that only dilute"),
        ("walldep", "wall deposition of HNO3, HONO, H2O2, HO2, O3, N2O5 (saphir.walldep.incl)"),
        ("walldep_value", "factor on it"),
        ("dark_hono", "HONO source in the dark"),
        ("dark_hono_rhs", None), ("dark_hono_rate", None),
        ("light_source", "NO2 source under light"),
        ("light_source_rhs", None), ("light_source_rate", None), ("light_source_initial", None),
        ("wall_loss", "first-order wall losses of the chamber profile"),
        ("wall_loss_s1", "species -> k, 1/s"),
    ],
    "easy": [
        ("# Settings of the EASY file. Change only if you know why.", None),
        ("hmax", "longest internal time step, s"),
        ("outstep", None),
        ("mech_incl_suffix", None),
        ("use_anorg", "load the MCM inorganic include set"),
        ("use_j_clear_sky_incl", "load j_clear_sky.incl (PHTFKT)"),
        ("overrides", "EASY statements written verbatim after everything else (last definition wins)"),
        ("", None),
        ("# Provenance: what the experiment came from (kept so that this file rebuilds it exactly).", None),
        ("template", None), ("easy_version", "EASY of the FACSIMILE run it came from"),
        ("reference_cs", "FACSIMILE results to compare with"), ("import_notes", None),
    ],
}

_FIELD_LAYOUT = {
    "case": [
        ("# One input table, one row per time (UTC): T, p, RH or H2O, h, kdil, jNO2..., and species columns", None),
        ("#   E_<sp> emission, B_<sp> background, C_<sp> held, O_<sp> observed only (units in [brackets]).", None),
        ("#   An empty table with the columns of this kind of run: field_spec.write_template(path, run_type).", None),
        ("description", None),
        ("date", "YYYY-MM-DD, needed when the table gives HH:MM or hours of day"),
        ("site", None),
        ("lat", "degrees, when the table has no lat column"),
        ("lon", "degrees, when the table has no lon column"),
        ("step_s", "output step in seconds"),
        ("spin_up_days", "constrained site: repeat the first day this many times before the output"),
        ("generic_lifetime_h", "constrained site: first-order loss of everything neither held nor deposited"),
    ],
    "chemistry": [
        ("# The Chemistry step: base_mechanism, precursors, addons, inorganic_only, mechanism_stem, include_dirs,", None),
        ("#   reaction_adjustments (the same meaning as for a chamber experiment).", None),
        ("chemistry", None),
    ],
    "sources": [
        ("# Held species are the C_ columns, observed-only species the O_ columns.", None),
        ("held", "against the column, per species: {species: False} compares a C_ column only, {species: True} holds an O_ column"),
        ("off", "inputs this case leaves out: " + ", ".join(fs.SWITCHES)),
        ("default_emission_unit", "unit of E_ columns without [unit]: ppb/s, molec/cm3/s, molec/cm2/s, mol/km2/s, mol/km2/h, mol/s, molec/s"),
        ("area_km2", "footprint A of E/(h*A); needed by mol/s and molec/s"),
        ("emission_scale", "factor on the E_ columns: {species | 'NOX' | 'VOC' | 'ALL': factor}"),
    ],
    "mixing": [
        ("# Background air the parcel is diluted towards: the B_ columns of the table.", None),
        ("dilution", " | ".join(fs.DILUTION_SOURCES) + " (pbl: growth of h; table: kdil column; tracer: decay of a held tracer)"),
        ("k_dil_per_h", "dilution 'constant', 1/h"),
        ("k_collapse_per_h", "dilution 'pbl': rate while the layer does not grow, 1/h"),
        ("tracer", "dilution 'tracer': a species with a C_ column"),
        ("deposition_velocity_cm_s", "{species: cm/s}; loss = v/h"),
        ("deposition_lifetime_h", "{species: h}; loss = 1/lifetime"),
        ("# Ambient aerosol, used when the chemistry partitions between gas and particles (no walls in the field).", None),
        ("condensation_sink_s1", "condensation sink, 1/s, when the table has no CS column"),
        ("organic_aerosol_ug_m3", "organic aerosol the vapours partition into, ug/m3, when the table has no OA column (0: 0.5)"),
        ("particle_lifetime_h", "deposition lifetime of the condensed species, h (0: none)"),
        ("initials", "ppb at the start: {species: ppb}"),
    ],
}


def _diff(obj, base) -> List[str]:
    """Field names of a dataclass whose value differs from `base`."""
    return [f.name for f in fields(obj) if getattr(obj, f.name) != getattr(base, f.name)]


def _emit(target: str, obj, layout, done: set, base=None, rename: Optional[Dict[str, str]] = None,
          keep: Tuple[str, ...] = ()) -> List[str]:
    """The fields of `layout` as code, each with what it means.  With `base` (what new_experiment or
    new_field_case gives) only the fields that differ from it, and those in `keep`: the script then says
    what this experiment sets, and everything it does not mention is the chamber's (or the kind of run's)
    default."""
    L = []
    for name, cmt in layout:
        if name.startswith("#") or name == "":
            if base is None:
                L.append(name)
            continue
        if not hasattr(obj, name):
            continue
        done.add(name)
        if base is not None and name not in keep and getattr(obj, name) == getattr(base, name):
            continue
        text = f"{target}.{(rename or {}).get(name, name)} = {getattr(obj, name)!r}"
        L.append(text + (f"    # {cmt}" if cmt else ""))
    return L


def _rest(target: str, obj, done: set, base=None) -> List[str]:
    """Fields the layout does not name (a newer JUICE may have more): written so the rebuild stays exact."""
    return [f"{target}.{f.name} = {getattr(obj, f.name)!r}" for f in fields(obj) if f.name not in done
            and f.name not in ("name", "conditions", "chamber", "injections")
            and (base is None or getattr(obj, f.name) != getattr(base, f.name))]


def _step(n: int, title: str, what: str) -> List[str]:
    return ["", _RULE, f"# STEP {n} — {title}", f"# {what}", _RULE]


def _injection_code(ev: Injection) -> List[str]:
    base = Injection(name=ev.name, products=ev.products)
    args = [f"name={ev.name!r}", f"products={ev.products!r}"] + [f"{k}={getattr(ev, k)!r}" for k in _diff(ev, base)]
    return ["    juice.Injection(" + ",\n                    ".join(args) + "),"]


def _light_note(chamber_id: str) -> List[str]:
    """Comment lines on where the light of a lamp or dark chamber comes from (it is set in the profile,
    not in the experiment)."""
    from juice.core import chambers as chm
    p = chm.chamber(chamber_id)
    if p.light_type == "lamps":
        lt = p.light
        what = (f"spectrum file {lt['spectrum']}" if lt.get("spectrum") else
                f"built-in spectrum {lt['spectrum_builtin']}" if lt.get("spectrum_builtin") else
                "solar-like" if lt.get("solar_like") else "no spectrum given (clear-sky ratios)")
        return [f"# The light of this chamber is set in its profile, setups/chambers/{p.id}.chamber.json, not here: lamps",
                f"#   '{lt.get('lamps', '')}', jNO2 at full power {lt.get('jno2_full_s1', 0)} 1/s, {what}; every other J is",
                "#   jNO2 x the ratio of that spectrum (lamp_photolysis.py). Change it in the chamber editor or that file.",
                "#   c.lights_on below is when they are on (the same field as roof_open); a 'lights' column (0-1)",
                "#   of a conditions file dims them.", ""]
    if p.light_type == "dark":
        return [f"# This chamber has no light source (profile setups/chambers/{p.id}.chamber.json): all J values are 0.", ""]
    return []


_UNCHANGED = "# Nothing set here: {what}."


def experiment_code(spec: ExperimentSpec) -> List[str]:
    """The body of build(): code that rebuilds `spec` exactly, step by step as in the window.  Only what
    differs from juice.new_experiment(name, chamber) is written: everything else is the chamber's default."""
    from juice.core import chambers as chm
    chamber = spec.conditions.chamber_name
    try:
        base = new_experiment(spec.name, chamber=chamber)
    except Exception:                                    # a profile that is gone: compare with the dataclass defaults
        base = ExperimentSpec(name=spec.name)
    try:
        lamps = chm.chamber(chamber).light_type == "lamps"
    except Exception:
        lamps = False
    rename = {"roof_open": "lights_on"} if lamps else None
    L = _step(1, "EXPERIMENT: which chamber, when, and where the conditions come from",
              "The chamber profile sets the volume, the dilution and the chamber processes; juice.chambers() lists them.")
    L += [f"exp = juice.new_experiment({spec.name!r}, chamber={chamber!r})"]
    if spec.title:
        L += [f"exp.title = {spec.title!r}"]
    L += [""] + _light_note(chamber)
    L += ["# Only what differs from the chamber's defaults is written below; docs/juice_from_code.md lists every field.",
          "c = exp.conditions"]
    done_c: set = set()
    L += (_emit("c", spec.conditions, _CHAMBER_LAYOUT["conditions"], done_c, base.conditions, rename,
                keep=("date", "start", "end"))
          + _rest("c", spec.conditions, done_c, base.conditions))

    L += _step(2, "CHEMISTRY: which mechanism, which compounds",
               "juice.mechanisms() lists the bases and the add-ons.")
    done_s = {"title"}
    L += [f"exp.base_mechanism = {spec.base_mechanism!r}"]       # always: which chemistry is the first thing to see
    done_s.add("base_mechanism")
    L += _emit("exp", spec, _CHAMBER_LAYOUT["chemistry"], done_s, base)

    L += _step(3, "INJECTIONS: what goes into the chamber, how much, when",
               "One Injection per event: total_ppb = the whole amount, spread over duration_min from start (HH:MM UTC).")
    L += ["# products: a species or a split ('0.9*X + 0.1*Y'); empty = recorded in the ENZ only. Further arguments:",
          "#   column / switch (ENZ column, EASY switch), extra_channels=[(products, ppb)] impurities,",
          "#   chain=[(lhs, rhs, rate)] a delayed release, comment, action, delivery (how the amount was derived).",
          "# From a liquid volume or a flow: injection_calc.ppb_liquid / ppb_mfc / ppb_gas_syringe.",
          "exp.injections = ["]
    for ev in spec.injections:
        L += _injection_code(ev)
    L += ["]"]

    L += _step(4, "CHAMBER: what the chamber adds on its own",
               f"The {chamber} profile sets these; switch a process off or change its expressions here.")
    done_ch: set = set()
    ch = _emit("ch", spec.chamber, _CHAMBER_LAYOUT["chamber"], done_ch, base.chamber) + _rest("ch", spec.chamber, done_ch, base.chamber)
    L += (["ch = exp.chamber"] + ch) if ch else [f"# The processes of the {chamber} profile, unchanged "
                                                 "(e.g. exp.chamber.hono = False switches the HONO wall source off)."]

    easy = _emit("exp", spec, _CHAMBER_LAYOUT["easy"], done_s, base) + _rest("exp", spec, done_s, base)
    if easy:
        L += ["", _RULE, "# EASY SETTINGS AND PROVENANCE", _RULE] + easy
    return L


def field_code(spec: FieldSpec) -> List[str]:
    """The body of build() for a field case, step by step as in the field window."""
    L = _step(1, "FIELD CASE: which kind of run, which table",
              f"run_type: {' | '.join(fs.RUN_TYPES)} (constrained site, plume or transect, Lagrangian parcel).")
    L += [f"case = juice.new_field_case({spec.name!r}, run_type={spec.run_type!r},",
          f"                            table={spec.table!r})",
          "# Only what differs from the defaults of this kind of run is written below; docs/juice_from_code.md lists every field."]
    base = new_field_case(spec.name, spec.run_type)
    base.table = spec.table
    done: set = {"name", "run_type", "table"}

    def section(key, what):
        lines = _emit("case", spec, _FIELD_LAYOUT[key], done, base)
        return lines or [_UNCHANGED.format(what=what)]
    L += _emit("case", spec, _FIELD_LAYOUT["case"], done, base)
    L += _step(2, "CHEMISTRY", "Any base mechanism: the MCM subset, a lumped mechanism or a GECKO-A base.")
    L += section("chemistry", "the default chemistry of a field case")
    L += _step(3, "EMISSIONS AND CONSTRAINTS", "Emissions are the E_ columns, held species the C_ columns of the table.")
    L += section("sources", "everything comes from the table's E_ and C_ columns, in their own units")
    L += _step(4, "MIXING AND DEPOSITION", "How the air mass is diluted, and what deposits.")
    L += section("mixing", f"dilution {spec.dilution!r} (the default of this kind of run), no deposition, no initial values")
    rest = _rest("case", spec, done, base)
    if rest:
        L += ["", "# other fields"] + rest
    return L


_SCRIPT = '''"""
{name} — this JUICE {what} as code.

Written by JUICE {version} on {when} from {origin}. It follows the steps of the window and writes
out what this {what} sets; everything it does not mention keeps its default. Running this file rebuilds
the {what}, writes its input files into OUT, runs the solver and prints a summary:

    python {fname}

Change anything in build() and run it again. juice.chambers(), juice.mechanisms(), juice.solvers() and
juice.OPTIONS list what can be chosen; docs/juice_from_code.md explains the rest. Note: running it in
this folder overwrites the run that is here; set OUT to another folder to keep both.
"""
import os
import sys

sys.path.insert(0, {here!r})          # the JUICE folder
import juice                                                           # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))   # where the input files and results go
TOML = {toml!r}         # settings file (paths, solver numbers); '' = JUICE's default

# The run files in OUT: <name>.enz (time table), <name>.easy (FACSIMILE master file), chemistry/ (mechanism
# include files), <name>.{suffix} (this {what} as data), <name>.json (solver input), <name>.cs (results),
# <name>_run.log (solver output). The .enz and .easy run in FACSIMILE unchanged.


def build():
{body}
    return {var}


def main():
    {var} = build()

    {rule}
    # STEP 5 — RUN
    {rule}
    # The review panel's checks: errors stop the run, warnings and notes are worth reading.
    for level, message in juice.check({var}, OUT, TOML):
        if level != "info":
            print(level + ":", message)

    # The solver (juice.solvers() says what each costs):
    #   "fast"     BDF with the exact Jacobian (the default)
    #   "precise"  the same at a tighter tolerance: the closest agreement with FACSIMILE
    #   "twostep"  Jacobian-free: very large mechanisms (GECKO-A) and the complete MCM
    #   None       the profile of the settings file
    solver = {solver!r}
    kv_pd = {kv_pd!r}        # also write reaction rates (.kv) and production/destruction (.pd) for Process Analysis

    # The four steps, one by one, so that you can stop in between:
    files = juice.write({var}, OUT, TOML)                                    # 1  input files
    #   <-- here you may edit the .easy or .enz by hand; the next step reads them from disk
    json_path = juice.prepare({var}, OUT, solver=solver, toml=TOML, kv_pd=kv_pd, files=files)   # 2  solver input
    cs_path = juice.solve(json_path, TOML)                                   # 3  the solver (log: <name>_run.log)
    r = juice.results(cs_path, {var})                                         # 4  results as a table

    # r["OH"] molecules cm-3, r.ppb("O3"), r.hour (hours of the day, UTC), r.species, r.df (pandas).
    # The viewer: python -m juice.gui.results_viewer <cs_path>
    print(f"{{len(r.df)}} output times, {{len(r.species)}} species -> {{cs_path}}")
    for n in ("O3", "NO", "NO2", "OH", "HO2"):
        if n in r.species:
            print(f"  {{n:4s}} start {{r[n][0]:.3e}}  end {{r[n][-1]:.3e}}  max {{r[n].max():.3e}} molec/cm3")
{after}


if __name__ == "__main__":
    main()
'''


def script_text(spec: Spec, solver: Optional[str] = None, toml: str = "", kv_pd: bool = True, origin: str = "the JUICE window") -> str:
    try:
        from juice.version import __version__ as ver
    except Exception:
        ver = ""
    field = isinstance(spec, FieldSpec)
    body = field_code(spec) if field else experiment_code(spec)
    return _SCRIPT.format(name=spec.name, what="field case" if field else "experiment", version=ver,
                          when=_dt.datetime.now().strftime("%Y-%m-%d %H:%M"), origin=origin,
                          fname=f"{spec.name}_run.py", here=HERE, solver=solver, toml=toml, kv_pd=bool(kv_pd),
                          suffix="field.json" if field else "experiment.json", rule=_RULE,
                          body="\n".join(("    " + l) if l else "" for l in body),
                          var="case" if field else "exp", after=_FIELD_AFTER if field else "")


_FIELD_AFTER = '''
    # The model against the O_ columns of the table (bias, NMB, RMSE, R2 in ppb) -> <name>_skill.csv.
    # A constrained site with spin_up_days > 0 starts that many days before the table; r.hour counts from there.
    rows, skill_path = juice.skill(case, cs_path)
    for row in rows:
        if row.get("n", 0) >= 2:
            print(f"  {row['species']:8s} observed {row['obs_mean']:.3g} ppb, modelled {row['model_mean']:.3g} ppb, "
                  f"NMB {row['nmb']:+.0%}, R2 {row['r2']:.2f}")
    if skill_path:
        print("  skill table:", skill_path)'''


def write_script(spec: Spec, path: str, solver: Optional[str] = None, toml: str = "", kv_pd: bool = True,
                 origin: str = "the JUICE window") -> str:
    """Write `spec` as a runnable Python file (<name>_run.py).  build() in that file returns a spec equal
    to `spec`, field by field; running the file writes, prepares and solves it."""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(script_text(spec, solver, toml, kv_pd, origin))
    return path


def build_from_script(path: str) -> Spec:
    """build() of a <name>_run.py, without running it."""
    import importlib.util
    s = importlib.util.spec_from_file_location("_juice_script", path)
    mod = importlib.util.module_from_spec(s)
    s.loader.exec_module(mod)
    return mod.build()


if __name__ == "__main__":
    print(__doc__)
