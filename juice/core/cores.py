"""How many cores a calculation uses: ONE choice of the user for all of JUICE.

The choice is kept per user in ~/.juice/settings.json (key "cores") and is set in the start window or in a run
window (gui/cores_box.py); both say how many cores this computer has.  Without a choice: DEFAULT (4), or all cores
of a computer that has fewer.

Who uses it: the reaction terms of a run (scenario_runner with parallel_kernels, for mechanisms with at least
ode_threads_min_reactions reactions; a smaller mechanism is faster on one core).  Anything else that is put on
several cores later takes its number from here too (resolve()).  The order, first found wins:

    1. ode_threads of the scenario file or of the command line (--threads): a deliberate setting of that run
    2. the choice of the user (this module)
    3. ode_threads in [solver] of the settings file
    4. DEFAULT

The number is never larger than the cores of this computer.  The results do not depend on it: the kernels on
several cores give bit-identical results to one core.

Not this number: how many runs of a study or of a field case are made side by side (their windows have their own
box "Parallel runs"; each of those runs then uses one core).

    python -m juice.core.cores            what is chosen and what this computer has
    python -m juice.core.cores 6          choose 6 cores;   python -m juice.core.cores default   forget the choice
"""
from __future__ import annotations

import json
import os
from typing import Optional, Tuple

DEFAULT = 4
USER_FILE = os.path.join(os.path.expanduser("~"), ".juice", "settings.json")


def available() -> int:
    """The cores (logical processors) this process may use on this computer; at least 1."""
    n = None
    try:
        n = os.process_cpu_count()                  # Python 3.13: respects a restriction of the process
    except AttributeError:
        pass
    return max(1, int(n or os.cpu_count() or 1))


def default() -> int:
    """DEFAULT, or all cores of a computer that has fewer."""
    return min(DEFAULT, available())


def _number(value) -> Optional[int]:
    """A number of cores from a setting ('4', 4, 4.0); None for nothing, 'auto' or anything that is not a number."""
    if value is None or isinstance(value, bool):
        return None
    try:
        n = int(float(str(value).strip()))
    except (TypeError, ValueError):
        return None
    return n if n >= 1 else None


def _read() -> dict:
    try:
        with open(USER_FILE, encoding="utf-8") as fh:
            d = json.load(fh)
        return d if isinstance(d, dict) else {}
    except Exception:
        return {}


def stored() -> Optional[int]:
    """The choice of the user as it is stored (not limited to this computer), or None when nothing was chosen."""
    return _number(_read().get("cores"))


def from_settings(toml: str = "") -> Optional[int]:
    """ode_threads of [solver] of the settings file a run reads (the file given, else JUICE's own), or None."""
    try:
        import tomllib
        if not toml:
            from juice.core.scenario_prep import pick_toml
            toml = pick_toml([])
        with open(toml, "rb") as fh:
            return _number(tomllib.load(fh).get("solver", {}).get("ode_threads"))
    except Exception:
        return None


def chosen(toml: str = "") -> int:
    """The number of cores a run uses when its scenario names none: the choice of the user, else ode_threads of the
    settings file, else default(); never more than available()."""
    return resolve(None, from_settings(toml))[0]


def choose(n, toml: str = "") -> int:
    """Store the choice of the user (None or 'default': forget it).  Returns the number then in force."""
    d = _read()
    n = _number(n)
    if n is None:
        d.pop("cores", None)
    else:
        d["cores"] = max(1, min(n, available()))
    try:
        os.makedirs(os.path.dirname(USER_FILE), exist_ok=True)
        with open(USER_FILE, "w", encoding="utf-8") as fh:
            json.dump(d, fh, indent=1)
    except OSError:
        pass
    return chosen(toml)


def resolve(run_value=None, settings_value=None) -> Tuple[int, str]:
    """(number of cores, where the number comes from) for a calculation.  `run_value`: ode_threads of the scenario
    file or of the command line; `settings_value`: ode_threads of [solver] of the settings file."""
    have = available()
    for value, where in ((_number(run_value), "ode_threads of the scenario or the command line"),
                         (stored(), "chosen in JUICE: Cores"),
                         (_number(settings_value), "ode_threads of the settings file"),
                         (DEFAULT, "the default")):
        if value is not None:
            if value > have:
                return have, f"{where}: {value}, this computer has {have}"
            return value, where
    return 1, "one core"


def describe(toml: str = "") -> str:
    """One sentence: what is chosen and what this computer has."""
    s, have = stored(), available()
    if s is None:
        why = "ode_threads of the settings file" if from_settings(toml) is not None else "the default"
        return f"{chosen(toml)} of the {have} cores of this computer ({why}; nothing was chosen)"
    return f"{chosen(toml)} of the {have} cores of this computer (chosen)" + (f"; stored: {s}" if s > have else "")


def main(argv=None) -> int:
    import sys
    args = list(sys.argv[1:] if argv is None else argv)
    if args:
        if args[0].lower() != "default" and _number(args[0]) is None:
            print("usage: python -m juice.core.cores [number | default]")
            return 2
        choose(None if args[0].lower() == "default" else args[0])
    print("Cores for a calculation: " + describe())
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
