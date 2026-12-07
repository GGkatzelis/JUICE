"""Run an existing EASY or elog file as it is.

    python -m juice.core.easy_direct <file.easy | file.elog> [--enz FILE] [--out DIR] [--include DIR ...]
                                     [--toml FILE] [--solver fast|precise|twostep] [--run]
                                     [--output text|h5|both] [--no-tables] [--no-npz] [--no-kvpd] [--koh]

What a run writes is chosen in three independent parts: the kind of result files (--output: text .cs/.kv/.pd, one
compact <stem>.cs.h5 that holds the same tables, or both), whether the rate tables .kv and .pd are written
(--no-tables: results only), and whether the rate files of the viewer are written (--no-npz: no
<stem>_kinetics.npz / <stem>_reactions.csv, which Process Analysis, Reactivity and Pathways read).  --no-kvpd is
both --no-tables and --no-npz.  The choices are written into the scenario JSON, so a later run of the JSON alone
writes the same files.

The file is handed to the solver's preparation unchanged: nothing is translated into an experiment description and
written again.  That is what a script outside the SAPHIR template of the IDL tools needs (the chemistry written in the
master file, other names for roof and light, injection columns that carry amounts, species held to measured columns):
"Import a FACSIMILE experiment" rebuilds such a file from the template, and the result is another model
(F. Rohrer, 2 Dec 2026, on JUICE 1.0.1 with a GECKO-A nonanal experiment).

What happens:
  1. the run folder (--out) is by default the folder of the file, as with EASY and FACSIMILE: a scenario folder holds
     the .easy and the .enz, and all output appears there (F. Rohrer, 2 Dec 2026: the first version refused the
     folder of the file always; the reason for a refusal is only a FACSIMILE run of the same name, whose <stem>.cs
     a run of JUICE would replace).  The file and its ENZ are never changed.  When another run folder is chosen,
     both are COPIED into it and the folder of the file stays as it was.  A folder that holds a FACSIMILE run of
     the same name is refused as run folder; when that is the folder of the file, the default is
     <output_root>/<stem>;
  2. the file is prepared as every run is (scenario_prep.prepare_scenario: EASY -> elog -> scenario JSON), with the
     EASY version rule of the .fac / .out next to the original;
  3. the scenario records what it was built from (files with their SHA-256), so verify() can tell later whether an
     input changed;
  4. with --run the solver runs it.

An .elog holds its include files inline and needs no include folders; an .easy finds its include files in its own
folder, its chemistry/ subfolder, the folders given with --include and JUICE's include folder.  A missing include
file stops the preparation.

The idea, the guard against a FACSIMILE folder and the record of the inputs are F. Rohrer's scenario_from_easy.py
(MCM_SAPHIR_Tool, branch easy-start-gui), adapted to the JUICE package.  No Qt here: gui/easy_run_window.py is the
window.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import shutil
import subprocess
import sys
from typing import Callable, Dict, Iterable, List, Optional

from juice.core import scenario_prep as sp

FACSIMILE_MARKERS = (".sav", ".fac", ".hd", ".out")   # with the stem of the start file: a folder EASY / FACSIMILE ran in
#   (.sav is written first, before the deck; while EASY still sorts a large mechanism none of them exists yet)
GENERATOR = "juice.core.easy_direct"


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_enz(start_file: str) -> str:
    """The ENZ of a start file: the one FILES[ENZ] names, else <stem>.enz, else the only .enz of the folder; ''."""
    from juice.importers.facsimile_import import enz_name_in, find_enz as _find
    folder = os.path.dirname(os.path.abspath(start_file))
    stem = os.path.splitext(os.path.basename(start_file))[0]
    return _find(folder, stem, enz_name_in(start_file))


def _is_facsimile_result(path: str) -> bool:
    try:
        with open(path, encoding="latin-1") as fh:
            return "facsimile" in fh.read(400).lower()
    except OSError:
        return False


def facsimile_files(folder: str, stem: str) -> List[str]:
    """Files of a FACSIMILE run with this stem in the folder: a JUICE run there would replace its results."""
    out = [stem + ext for ext in FACSIMILE_MARKERS if os.path.isfile(os.path.join(folder, stem + ext))]
    cs = os.path.join(folder, stem + ".cs")
    if os.path.isfile(cs) and _is_facsimile_result(cs):
        out.append(stem + ".cs")
    return out


def default_out_dir(start_file: str, toml: str = "") -> str:
    """Where a file runs when nothing is chosen: its own folder (the scenario folder, as with EASY), unless a
    FACSIMILE run of the same name is there; then <output_root>/<stem>."""
    src_dir = os.path.dirname(os.path.abspath(start_file))
    stem = os.path.splitext(os.path.basename(start_file))[0]
    if not facsimile_files(src_dir, stem):
        return src_dir
    return os.path.abspath(os.path.join(sp.project_root(sp.load_paths(toml)), stem))


def prepare(start_file: str, out_dir: str = "", enz: str = "", include_dirs: Iterable[str] = (), toml: str = "",
            solver: Optional[str] = None, kv_pd: bool = True, log: Callable[[str], None] = print,
            options: Optional[Dict] = None) -> Dict:
    """Prepare the scenario of the start file (.easy or .elog) in `out_dir`: in the folder of the file itself
    (nothing is copied, the output appears next to it), or in another folder, into which the file and its ENZ are
    copied first.  Returns {"json", "out_dir", "stem", "easy", "enz", "in_place", "summary", "built_from"}.  Raises
    FileNotFoundError for a missing input or include file, RuntimeError when the run folder holds a FACSIMILE run
    of the same name.  `options` are run options written into the scenario (output_format, rate_tables, rate_npz,
    koh_column, …), so that the scenario file alone repeats the run with the same output."""
    start_file = os.path.abspath(start_file)
    if not os.path.isfile(start_file):
        raise FileNotFoundError(start_file)
    src_dir = os.path.dirname(start_file)
    stem = os.path.splitext(os.path.basename(start_file))[0]
    enz = os.path.abspath(enz) if enz else find_enz(start_file)
    if not enz or not os.path.isfile(enz):
        raise FileNotFoundError(f"no ENZ file for {os.path.basename(start_file)}: FILES[ENZ] of the file, {stem}.enz and "
                                f"the folder {src_dir} were tried; name it with --enz")
    out_dir = os.path.abspath(out_dir or default_out_dir(start_file, toml))
    in_place = os.path.normcase(out_dir) == os.path.normcase(src_dir)
    there = facsimile_files(out_dir, stem) if os.path.isdir(out_dir) else []
    if there:
        raise RuntimeError(f"The run folder {out_dir} {'(the folder of the file) ' if in_place else ''}holds a FACSIMILE "
                           f"run of the same name ({', '.join(there)}); the JUICE run would replace {stem}.cs. "
                           "Choose another run folder.")
    os.makedirs(out_dir, exist_ok=True)
    from juice.core.elog_generator import easy_version
    version = easy_version(src_dir, stem=stem)       # the rule of the EASY that wrote the FACSIMILE run, if there was one
    log(f"[easy_direct] file  : {start_file}")
    log(f"[easy_direct] ENZ   : {enz}")
    if in_place:                                      # the scenario folder: output next to the input, as EASY does
        easy_copy, enz_copy = start_file, enz
        log(f"[easy_direct] run in: {out_dir} (the folder of the file: nothing is copied, the output appears next to it)")
    else:
        easy_copy = os.path.join(out_dir, os.path.basename(start_file))
        enz_copy = os.path.join(out_dir, os.path.basename(enz))
        shutil.copy2(start_file, easy_copy)
        shutil.copy2(enz, enz_copy)
        log(f"[easy_direct] run in: {out_dir} (copies; the folder of the file is not changed)")
    named = sp.easy_dirs(start_file)                   # ';EASY_DIR=' lines of the file, then the environment variable
    if named:
        log(f"[easy_direct] EASY_DIR: {'; '.join(named)}")
    extra = (([] if in_place else [src_dir, os.path.join(src_dir, "chemistry")]) + named
             + [os.path.abspath(d) for d in include_dirs if d])
    extra = [d for i, d in enumerate(extra) if d not in extra[:i]]
    paths = sp.load_paths(toml)
    js = sp.prepare_scenario({"easy": easy_copy, "enz": enz_copy}, paths["include_dir"], export_kv_pd=kv_pd,
                             toml_path=toml, extra_dirs=extra, solver=sp.solver_from_toml(toml, solver),
                             easy_version=version)
    with open(js, encoding="utf-8") as fh:
        cfg = json.load(fh)
    toml_abs = os.path.abspath(toml) if toml else ""
    built = {"generator": GENERATOR, "generated": datetime.datetime.now().isoformat(timespec="seconds"),
             "source": "an existing EASY or elog file, run as it is (not translated into an experiment description)",
             "start_file": start_file, "start_file_sha256": sha256(start_file),
             "enz": enz, "enz_sha256": sha256(enz),
             "toml": toml_abs, "toml_sha256": sha256(toml_abs) if toml_abs and os.path.isfile(toml_abs) else "",
             "include_dirs": extra + [paths["include_dir"]], "easy_version": version or ""}
    cfg["built_from"] = built
    for k, v in (options or {}).items():
        cfg[k] = v
    with open(js, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=1, default=str)
    summary = summarize(cfg)
    summary["includes"] = includes_used(os.path.join(out_dir, stem + "_juice.elog"), extra + [paths["include_dir"]])
    for line in summary_lines(summary) + include_lines(summary["includes"]):
        log("[easy_direct] " + line)
    return {"json": js, "out_dir": out_dir, "stem": stem, "easy": easy_copy, "enz": enz_copy, "in_place": in_place,
            "summary": summary, "built_from": built}


def summarize(cfg: Dict) -> Dict:
    """What the parser made of the file: the numbers a user checks before the run."""
    def n(key):
        v = cfg.get(key)
        return len(v) if hasattr(v, "__len__") else 0
    return {"reactions": n("custom_reactions") + n("injection_reactions") + n("idl_dilution_reactions") + n("chamber_source_reactions"),
            "injections": n("burst_injections") + n("continuous_sources"),
            "held_species": sorted((cfg.get("held_species") or {}).keys()),
            "enz_columns": sorted((cfg.get("env_map") or {}).keys()),
            "initial_values": n("initials"), "settings": n("idl_parameters"),
            "solver": f"{cfg.get('solver_profile', '')} ({cfg.get('solver_method', '')}, rtol {cfg.get('rtol', '')})",
            "easy_version": cfg.get("easy_version", "")}


def includes_used(raw_elog: str, search_dirs: Iterable[str] = ()) -> List[Dict]:
    """The include files of a prepared file with the folder each was taken from (the ';#include NAME ! folder'
    lines the preparation writes), and the other folders among `search_dirs` that hold a file of the same name."""
    import re
    if not os.path.isfile(raw_elog):
        return []
    used: List[Dict] = []
    with open(raw_elog, encoding="latin-1") as fh:
        for line in fh:
            m = re.match(r"^;#include\s+(.+?)\s*!\s*(.+?)\s*$", line)
            if m and m.group(2).upper() not in ("NOT FOUND", "CIRCULAR INCLUDE SKIPPED"):
                entry = {"name": m.group(1).strip(), "folder": os.path.normpath(m.group(2).strip()), "also_in": []}
                if not any(u["name"].lower() == entry["name"].lower() for u in used):
                    used.append(entry)
    if not used:
        return used
    wanted = {os.path.basename(u["name"]).lower(): u for u in used}
    for d in search_dirs:
        if not d or not os.path.isdir(d):
            continue
        for root, _dirs, files in os.walk(d):
            for f in files:
                u = wanted.get(f.lower())
                if u is not None and os.path.normcase(os.path.normpath(root)) != os.path.normcase(u["folder"])                         and os.path.normpath(root) not in u["also_in"]:
                    u["also_in"].append(os.path.normpath(root))
    return used


def include_lines(used: List[Dict]) -> List[str]:
    if not used:
        return ["include files: none (the file holds everything itself)"]
    out = [f"include files: {len(used)}, taken from {len({u['folder'] for u in used})} folder(s)"]
    for u in used:
        out.append(f"  {u['name']}  <-  {u['folder']}"
                   + (f"   (the same name is also in {'; '.join(u['also_in'][:3])}: the first folder searched was taken)" if u["also_in"] else ""))
    return out


def summary_lines(s: Dict) -> List[str]:
    held = s["held_species"]
    return [f"reactions: {s['reactions']}; settings: {s['settings']}; initial values: {s['initial_values']}",
            f"injections: {s['injections']}; species held to measurements: {len(held)}" + (f" ({', '.join(held[:12])}{' …' if len(held) > 12 else ''})" if held else ""),
            f"ENZ columns used: {len(s['enz_columns'])}" + (f" ({', '.join(s['enz_columns'][:20])}{' …' if len(s['enz_columns']) > 20 else ''})" if s["enz_columns"] else ""),
            f"solver: {s['solver']}; EASY rules: {s['easy_version'] or '6.00 (no .fac/.out next to the file)'}"]


def verify(json_path: str) -> List[str]:
    """Do the files the scenario was built from still match what was recorded?  [] = unchanged."""
    with open(json_path, encoding="utf-8") as fh:
        built = json.load(fh).get("built_from") or {}
    if not built:
        return ["no record of the inputs (the scenario was not prepared by easy_direct)"]
    out = []
    for key in ("start_file", "enz", "toml"):
        p, h = built.get(key, ""), built.get(key + "_sha256", "")
        if not p:
            continue
        if not os.path.isfile(p):
            out.append(f"{key} is gone: {p}")
        elif h and sha256(p) != h:
            out.append(f"{key} changed since the scenario was prepared: {p}")
    return out


def result_file(out_dir: str, stem: str) -> str:
    """The results of a run: <stem>.cs, or <stem>.cs.h5 when the run wrote only that (output format h5)."""
    cs = os.path.join(out_dir, stem + ".cs")
    h5 = cs + ".h5"
    if os.path.isfile(h5) and (not os.path.isfile(cs) or os.path.getmtime(h5) > os.path.getmtime(cs)):
        return h5
    return cs


def run(json_path: str, toml: str = "", solver: Optional[str] = None, log: Callable[[str], None] = print,
        options: Optional[Dict] = None) -> int:
    """Run the solver on a prepared scenario, its output line by line to `log`.  `options` are run options for this
    run only (output_format, koh_column, …: the runner's --set).  Returns the exit code."""
    args = [sys.executable, "-u", "-m", "juice.core.scenario_runner", json_path]
    if toml:
        args += ["--toml", toml]
    if solver:
        args += ["--solver", solver]
    for k, v in (options or {}).items():
        args += ["--set", f"{k}={v}"]
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUTF8="1")
    proc = subprocess.Popen(args, cwd=sp.HERE, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding="utf-8", errors="replace", bufsize=1)
    assert proc.stdout is not None
    for line in proc.stdout:
        log(line.rstrip("\n"))
    return proc.wait()


def main(argv=None) -> int:
    import argparse
    if sys.platform == "win32" and hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description="Run an existing EASY or elog file as it is (nothing is translated or rewritten).")
    ap.add_argument("file", help=".easy or .elog")
    ap.add_argument("--enz", default="", help="ENZ file (default: FILES[ENZ] of the file, <stem>.enz, the folder's only .enz)")
    ap.add_argument("--out", default="", help="run folder (default: the folder of the file; <output_root>/<stem> when a FACSIMILE run of the same name is there)")
    ap.add_argument("--include", action="append", default=[], metavar="DIR", help="folder with include files (repeatable; an .elog needs none)")
    ap.add_argument("-t", "--toml", default="", help="settings file (default: JUICE's settings.toml)")
    ap.add_argument("--solver", choices=["fast", "precise", "twostep"], default=None, help="solver profile (default: the settings file's)")
    ap.add_argument("--no-kvpd", action="store_true", help="no reaction rates at all: neither the tables .kv / .pd nor the rate files of the viewer")
    ap.add_argument("--output", choices=["text", "h5", "both"], default="text",
                    help="result files: text = .cs/.kv/.pd (default); h5 = one compact <stem>.cs.h5 that holds the "
                         "same tables; both")
    ap.add_argument("--tables", dest="tables", action="store_true", default=None, help="write the rate tables .kv and .pd (default, unless --no-kvpd)")
    ap.add_argument("--no-tables", dest="tables", action="store_false", help="results only: no .kv and .pd tables")
    ap.add_argument("--npz", dest="npz", action="store_true", default=None,
                    help="write the rate files of the viewer, <stem>_kinetics.npz and <stem>_reactions.csv (default "
                         "unless --no-kvpd; not by default when a compact file holds the rate tables: the viewer "
                         "reads the rates from it)")
    ap.add_argument("--no-npz", dest="npz", action="store_false",
                    help="no rate files of the viewer (without rate tables in a compact file, Process Analysis, "
                         "Reactivity and Pathways then stay empty)")
    ap.add_argument("--koh", action="store_true", help="write the OH reactivity as column KOH of the results")
    ap.add_argument("--local-write", dest="local_write", action="store_true", default=None,
                    help="write the result files on this computer first and move them to the run folder at the end, "
                         "whatever the run folder is (default: only for a run folder on a network drive, when the space is there)")
    ap.add_argument("--no-local-write", dest="local_write", action="store_false",
                    help="write the result files straight into the run folder, also on a network drive")
    ap.add_argument("--run", action="store_true", help="run the solver after the preparation")
    a = ap.parse_args(argv)
    toml = a.toml or sp.pick_toml([])
    say = lambda s: print(s, flush=True)
    tables = (not a.no_kvpd) if a.tables is None else a.tables
    if a.npz is not None:
        npz = a.npz
    else:               # not said: None = the runner's rule (written, but not next to rate tables in a compact file)
        npz = None if (tables and not a.no_kvpd) else (not a.no_kvpd)
    options = {}
    if npz is not None and (a.npz is not None or npz != tables):   # chosen apart; otherwise export_kv_pd says it
        options["rate_tables"] = tables
        options["rate_npz"] = npz
    if a.output != "text":
        options["output_format"] = a.output
    if a.koh:
        options["koh_column"] = True
    if a.local_write is not None:
        options["local_write"] = a.local_write
    try:
        res = prepare(a.file, a.out, a.enz, a.include, toml, a.solver, tables or bool(npz), log=say, options=options)
    except (FileNotFoundError, RuntimeError) as e:
        say(f"[easy_direct] NOT PREPARED: {e}")
        return 2
    say(f"[easy_direct] scenario: {res['json']}")
    if not a.run:
        return 0
    rc = run(res["json"], toml, a.solver, log=say)
    say(f"[easy_direct] solver exit code {rc}; results: {result_file(res['out_dir'], res['stem'])}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
