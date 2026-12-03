"""
scenario_prep.py — from the written experiment files to the scenario JSON the runner reads (no Qt).

Shared by the step-by-step GUI (juice_gui), the study runner (many runs) and the command line:

    paths  = load_paths(toml_path)                 # [paths] of the settings TOML (+ .local overlay)
    solver = solver_from_toml(toml_path)           # the validated [solver] keys the runner expects in the JSON
    json   = prepare_scenario(res, include_dir, export_kv_pd, toml_path, extra_dirs=[...])

`res` is write_experiment's result dict ('easy', 'enz').  The JSON stem = the EASY stem, so the
runner writes <stem>.cs next to it.
"""
from __future__ import annotations
from juice._root import ROOT as _JUICE_ROOT

import json
import re
import os
import tomllib
from typing import Dict, Iterable, List

HERE = _JUICE_ROOT


def toml_layers(toml_path: str) -> list:
    """The files that make up the settings, later ones winning: the TOML, then its machine-local overlay
    <name>.local.toml (never committed).  FR_GUI.local.toml, the overlay's name before the settings file was
    renamed, is still read when settings.local.toml does not exist."""
    if not toml_path:
        return []
    if not toml_path.endswith(".toml"):
        return [toml_path]
    local = toml_path[:-5] + ".local.toml"
    legacy = os.path.join(os.path.dirname(toml_path), "FR_GUI.local.toml")
    if os.path.basename(toml_path) == "settings.toml" and not os.path.isfile(local) and os.path.isfile(legacy):
        local = legacy
    return [toml_path, local]


def load_paths(toml_path: str) -> Dict[str, str]:
    """[paths] of the TOML (+ .local.toml overlay); defaults relative to this file."""
    base = {"easy_root": os.path.join(HERE, "validation", "IDL Input"),
            "include_dir": os.path.join(HERE, "validation", "IDL Input", "include files"),
            "output_root": os.path.join(HERE, "runs"),
            "last_easy_dir": ""}
    for p in toml_layers(toml_path):
        if p and os.path.isfile(p):
            try:
                with open(p, "rb") as fh:
                    base.update({k: str(v) for k, v in tomllib.load(fh).get("paths", {}).items()})
            except Exception as e:
                print(f"[scenario_prep] could not read {p}: {e}")
    return base


def easy_dirs(easy_path: str = "") -> List[str]:
    """Folders for include files that are named outside the windows (F. Rohrer, 30 Nov 2026), in search order:
    the lines ';EASY_DIR=dir1;dir2' of the .easy itself (a comment for EASY and FACSIMILE; names that are not
    absolute are relative to the folder of the .easy), then the environment variable EASY_DIR (folders separated
    by ';').  Only folders that exist; every folder below them is searched too, as for all include folders."""
    out: List[str] = []

    def add(names, base=""):
        for n in names:
            n = n.strip().strip('"')
            if not n:
                continue
            p = os.path.normpath(n if os.path.isabs(n) or not base else os.path.join(base, n))
            if os.path.isdir(p) and p not in out:
                out.append(p)
    if easy_path and os.path.isfile(easy_path):
        base = os.path.dirname(os.path.abspath(easy_path))
        try:
            with open(easy_path, encoding="latin-1") as fh:
                for line in fh:
                    m = re.match(r"^\s*;\s*EASY_DIR\s*=\s*(.+?)\s*$", line, re.I)
                    if m:
                        add(m.group(1).split(";"), base)
        except OSError:
            pass
    add(os.environ.get("EASY_DIR", "").split(";"))
    return out


def project_root(paths: Dict[str, str]) -> str:
    """The folder new experiments go to: output_root of the settings, created when it is not there yet.  When it
    cannot be created, a folder 'JUICE runs' in the user's home.  Never a folder of the JUICE repository other than
    runs/: until 1.0 the windows took the folder of the reference scenes (validation/IDL Input) when runs/ did not
    exist, which is the case after a fresh clone, so results landed among the reference experiments (F. Rohrer)."""
    for folder in (paths.get("output_root") or os.path.join(HERE, "runs"),
                   os.path.join(os.path.expanduser("~"), "JUICE runs")):
        try:
            os.makedirs(folder, exist_ok=True)
            return folder
        except OSError as e:
            print(f"[scenario_prep] the project folder {folder} cannot be created: {e}")
    return os.path.expanduser("~")


def pick_toml(argv) -> str:
    """-t/--toml <file> from argv, else GG_GUI.toml, else settings.toml next to this file, else ''."""
    argv = list(argv)
    for i, a in enumerate(argv):
        if a in ("-t", "--toml") and i + 1 < len(argv):
            p = argv[i + 1]
            return p if os.path.isabs(p) else os.path.join(HERE, p)
    for name in ("GG_GUI.toml", "settings.toml", "FR_GUI.toml"):      # FR_GUI.toml: the name before JUICE 4.1
        if os.path.isfile(os.path.join(HERE, name)):
            return os.path.join(HERE, name)
    return ""


# ── Solver profiles ──────────────────────────────────────────────────────────
# Three validated ways to run the same chemistry.  All agree with FACSIMILE far inside the 2 % benchmark
# tolerance for every species that reaches 1 ppt (benchmark 2026-11-04 / 2026-11-09, scenes 04-09); they
# differ in run time and in how tightly they track FACSIMILE.  'fast' and 'precise' are scipy BDF with
# the exact Jacobian; 'twostep' is Verwer's TWOSTEP (twostep_solver.py, F. Rohrer), which needs no Jacobian
# and therefore scales to GECKO-A mechanisms with 1e5 species.  The TOML may override the numbers in
# [solver.profiles.<name>]; the names and these defaults are the reference.
SOLVER_PROFILES: Dict[str, dict] = {
    "fast": {
        "rtol": 1e-4, "perstep_warm": True,
        "label": "Fast (rtol 1e-4, warm continuation)",
        "summary": "About half the run time of 'precise'. Every species above 1 ppt within 0.6 % of FACSIMILE, "
                   "O3, NOx, OH and HO2 within 0.25 %; trace species below 1e-6 ppt at most 7 % off. "
                   "For O3, SOA and product studies, sweeps and isopleths.",
    },
    "precise": {
        "rtol": 1e-6, "perstep_warm": False,
        "label": "Precise (rtol 1e-6, cold restart per ENZ row)",
        "summary": "About twice the run time. In large mechanisms (scene_06-09) O3, NOx, OH and HO2 within 0.03 % "
                   "of FACSIMILE (5-10x tighter than 'fast'), every species above 1 ppt within 0.35 % (scene_09: 0.06 %). "
                   "Rare large relative excursions (up to 5x) in species below 0.01 ppt. "
                   "For validation against FACSIMILE and reference runs.",
    },
    "twostep": {
        "rtol": 1e-3, "perstep_warm": False,
        "solver_method": "TWOSTEP", "twostep_numit": 3, "twostep_numit_max": 10, "twostep_conv": 0.1, "twostep_dtmin": 1e-4,
        "label": "TWOSTEP (Verwer 1994, rtol 1e-3, no Jacobian)",
        "summary": "For large mechanisms (GECKO-A, above ~10 000 species): no Jacobian and no LU factorisation, "
                   "so the run time grows with the number of reactions, not with the fill-in of the Jacobian "
                   "(toluene GECKO-A with 79 000 species: 73 min instead of 15 h). BDF2 with 3 to 10 fixed-point "
                   "sweeps per step (more until the iterate has converged), cold restart at every ENZ row. Against "
                   "FACSIMILE every species above 1 ppt within 0.7 % (scenes 04-09). Species below ~30 x the atol "
                   "floor (3000 molecules/cm3, 1e-13 ppb) are numerical zero in its output: after each restart the "
                   "BDF2 history carries the last increment on, within what atol allows. In MCM-sized mechanisms "
                   "faster than 'fast' (scene_06 9x); the profile for mechanisms BDF cannot run.",
    },
}
DEFAULT_PROFILE = "fast"
PROFILE_KEYS = ("solver_method", "twostep_numit", "twostep_numit_max", "twostep_conv", "twostep_dtmin")   # beyond rtol / perstep_warm


def _tobool(v) -> bool:
    return v if isinstance(v, bool) else str(v).strip().lower() in ("1", "true", "yes", "on")


def _read_solver_section(toml_path: str) -> dict:
    sol: dict = {}
    for p in toml_layers(toml_path):
        if p and os.path.isfile(p):
            try:
                with open(p, "rb") as fh:
                    sol.update(tomllib.load(fh).get("solver", {}))
            except Exception as e:
                print(f"[scenario_prep] could not read {p}: {e}")
    return sol


def resolve_profile(sol: dict, profile: str | None = None) -> dict:
    """{'solver_profile', 'rtol', 'perstep_warm'} from a [solver] section.

    `profile` (or the section's `profile` key) names one of SOLVER_PROFILES, with the numbers of
    [solver.profiles.<name>] on top.  A section without a `profile` key and with rtol_default is a
    settings file from before profiles existed: its rtol_default / perstep_warm are used as written
    (profile 'custom'), so an old TOML reproduces exactly what it did."""
    name = (profile or sol.get("profile") or "").strip().lower()
    if not name and "rtol_default" in sol:
        return {"solver_profile": "custom", "rtol": float(sol["rtol_default"]),
                "perstep_warm": _tobool(sol.get("perstep_warm", False))}
    name = name or DEFAULT_PROFILE
    if name not in SOLVER_PROFILES:
        raise ValueError(f"unknown solver profile '{name}' (choose {', '.join(SOLVER_PROFILES)})")
    p = dict(SOLVER_PROFILES[name])
    p.update((sol.get("profiles", {}) or {}).get(name, {}))
    out = {"solver_profile": name, "rtol": float(p["rtol"]), "perstep_warm": _tobool(p["perstep_warm"])}
    if "solver_method" in p:
        out["solver_method"] = str(p["solver_method"]).strip().upper()
    if "twostep_numit" in p:
        out["twostep_numit"] = int(float(p["twostep_numit"]))
    if "twostep_numit_max" in p:
        out["twostep_numit_max"] = int(float(p["twostep_numit_max"]))
    if "twostep_conv" in p:
        out["twostep_conv"] = float(p["twostep_conv"])
    if "twostep_dtmin" in p:
        out["twostep_dtmin"] = float(p["twostep_dtmin"])
    return out


def solver_profiles(toml_path: str = "") -> Dict[str, dict]:
    """The profiles with the TOML's numbers applied: {name: {rtol, perstep_warm, label, summary}}."""
    sol = _read_solver_section(toml_path)
    out = {}
    for name, p in SOLVER_PROFILES.items():
        out[name] = {**p, **resolve_profile({"profiles": sol.get("profiles", {})}, name)}
    return out


def default_profile(toml_path: str = "") -> str:
    """The profile a run uses when nobody chooses: [solver] profile, else 'custom' for a pre-profile TOML."""
    return resolve_profile(_read_solver_section(toml_path))["solver_profile"]


def solver_from_toml(toml_path: str, profile: str | None = None) -> dict:
    """The solver keys scenario_runner reads from the scenario JSON (not from the TOML),
    taken from the TOML's [solver] section so every run uses a validated set.
    `profile` ('fast' | 'precise' | 'twostep') overrides the TOML's [solver] profile.
    Fallbacks are the validated values, never the runner's own (python / linear / 1e-2)."""
    sol = _read_solver_section(toml_path)

    def _f(key, default):
        try:
            return float(sol.get(key, default))
        except (TypeError, ValueError):
            return default
    return {"ode_backend": str(sol.get("ode_backend", "numba")),
            "solver_method": str(sol.get("solver_method", "BDF")),
            "jac_mode": str(sol.get("jac_mode", "analytic")),
            "interpolation": str(sol.get("interpolation", "piecewise")),
            "first_step": _f("first_step", 1e-6),
            **resolve_profile(sol, profile)}                 # a profile may bring its own solver_method (twostep)


def prepare_scenario(res: dict, include_dir: str, export_kv_pd: bool = True, toml_path: str = "",
                     extra_dirs: Iterable[str] = (), solver: dict | None = None,
                     easy_version: str | None = None) -> str:
    """EASY + ENZ (from write_experiment) → canonical elog → scenario JSON next to them.
    `extra_dirs` are searched for include files after the run folder and before include_dir
    (a study run uses its base experiment's chemistry folder).  `solver` replaces the TOML's
    [solver] keys when given (a study freezes them once for all its runs).
    `easy_version` is the EASY that made the FACSIMILE run to reproduce ('5.96b', '6.00'); it sets
    how redefined FUNCTION macros apply.  None = read it from a .fac/.out in the run folder or
    extra_dirs; '' or not found = EASY 6.00 rules (JUICE's own experiments).  Returns the JSON path."""
    from juice.core.elog_generator import generate_both, easy_version as _easy_version, function_scope_for
    from juice.core.idl_parser import parse_idl_easy
    out = os.path.dirname(res["easy"])
    extra = [d for d in extra_dirs if d]
    dirs = [out, os.path.join(out, "chemistry")] + extra + [include_dir]
    if easy_version is None:
        stem = os.path.splitext(os.path.basename(res["easy"]))[0]
        easy_version = _easy_version(out, *extra, stem=stem)
    scope = function_scope_for(easy_version)
    print(f"[scenario_prep] EASY version {easy_version or '(none: JUICE rules = 6.00)'}: "
          f"FUNCTION scope '{scope}'")
    raw, canon = generate_both(res["easy"], search_dirs=dirs, output_dir=out, function_scope=scope)
    # A missing include is an error in EASY/FACSIMILE: without it the run would integrate a fragment of the mechanism
    # and report success (a study run on 7 Nov 2026 ran 3 reactions and gave NaN metrics).
    missing = sorted({m.group(1).strip() for m in re.finditer(r"^;#include\s+(.+?)\s*!\s*NOT FOUND\s*$",
                                                                 open(raw, encoding="latin-1").read(), re.M)})
    if missing:
        raise FileNotFoundError(f"include file(s) not found: {', '.join(missing)} (searched {', '.join(d for d in dirs if d)}); "
                                f"the experiment's chemistry folder may be missing or incomplete - write the experiment again")
    # Species that differ only in case (GECKO-A codes written as they are): EASY keeps them apart, JUICE reads names
    # without regard to case.  In JUICE's own two elog files the spellings with a lower-case letter get a name of
    # their own (x -> _X, the rule of gecko_to_easy.py); the script of the user is not touched.  Until JUICE keeps the
    # case itself (F. Rohrer, 3 Dec 2026: a colleague's GECKO-A nonanal script, 4998 pairs merged into one each).
    from juice.core.elog_generator import case_variants, species_case_map, apply_case_map, make_canonical_elog
    case_names = species_case_map(raw)
    if case_names:
        n_raw = apply_case_map(raw, case_names)
        # the canonical file again, from the renamed one: its 'last definition wins' compares names without regard to
        # case, and had taken the rate constants of 'A + GDK901o' and 'A + GDK901O' for two definitions of one
        canon = make_canonical_elog(raw, output_path=canon, function_scope=scope)
        a, b = next(iter(case_names.items()))
        print(f"[scenario_prep] {len(case_names)} species are written like another one but for upper and lower case. "
              f"They are kept apart, as in EASY: in JUICE's files and in the output a lower-case letter x reads _X "
              f"('{a}' is '{b}'; {n_raw} places). Your script is not changed.")
    for name, spellings in case_variants(raw).items():
        print(f"[scenario_prep] WARNING: {' and '.join(spellings)} — FACSIMILE keeps these as different species, "
              f"JUICE as one ({name})")
    from juice.core.elog_generator import physical_case_warnings
    for text in physical_case_warnings(raw):             # after the list above, which can have thousands of lines
        print(f"[scenario_prep] WARNING: {text}")
    cfg = parse_idl_easy(canon, enz_path=res["enz"], chemistry_folder=out, include_fallbacks=dirs[1:])
    cfg.update({"folder": out, "enz_path": res["enz"], "elog_path": canon, "export_kv_pd": bool(export_kv_pd),
                "easy_version": easy_version or "", "function_scope": scope})
    if case_names:
        cfg["case_names"] = case_names                   # {name in the script: name in JUICE's files and output}
    cfg.update(solver if solver is not None else solver_from_toml(toml_path))
    name = os.path.splitext(os.path.basename(res["easy"]))[0]
    path = os.path.join(out, name + ".json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=1, default=str)
    return path
