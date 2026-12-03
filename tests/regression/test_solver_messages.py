"""Two messages of the solver that a user of an own script meets (F. Rohrer, 2 Dec 2026, section 8 of his note
on running an EASY file as it is): both read like errors of the run and were none."""
import contextlib
import io
import os

import exact_small
from juice.core import scenario_prep as sp

EXTRA = """
GAA + AIN --> AAA
k[GAA + AIN --> AAA] = CONST(1.)
INITIAL[GAA] = CONST(1.E9)
INITIAL[AIN] = CONST(1.)
S + U --> V
k[S + U --> V] = CONST(1.)
ZZ = CONST(1./(T-1.))
"""


def _run(folder, extra):
    os.makedirs(folder, exist_ok=True)
    easy = os.path.join(folder, "exact_small.easy")
    with open(easy, "w", encoding="latin-1") as fh:
        fh.write(exact_small.EASY.replace("INITIAL[A] = CONST(1.E9)", extra + "\nINITIAL[A] = CONST(1.E9)"))
    with open(os.path.join(folder, "exact_small.enz"), "w", encoding="latin-1") as fh:
        fh.write(exact_small.enz_text())
    with contextlib.redirect_stdout(io.StringIO()):
        js = sp.prepare_scenario({"easy": easy, "enz": os.path.join(folder, "exact_small.enz")},
                                 sp.load_paths(exact_small.TOML)["include_dir"], export_kv_pd=False,
                                 toml_path=exact_small.TOML, solver=sp.solver_from_toml(exact_small.TOML, "fast"))
    return exact_small.run(js, with_log=True)


def test_set_up_test_and_rate_check_say_what_is_and_what_is_not_a_problem(tmp_path):
    df, log = _run(str(tmp_path / "run"), EXTRA)
    # 1. A setting that divides by zero only with the placeholder inputs of the set-up test (every ENZ column = 1):
    #    until 1.0.1 "[WARNING] 1 variables failed to evaluate and will default to 0.0!", although the run has it.
    assert "failed to evaluate and will default to 0.0" not in log
    assert "[NOTE] 1 setting(s) could not be tried with the placeholder inputs" in log and "  ZZ: " in log
    assert "This is not an error of the run" in log
    # 2. A transfer between phases written with a counter species (GECKO-A) has a rate constant of order 1: it is a
    #    first-order rate, not a bimolecular one.  Until 1.0.1 every such line was warned as beyond physical values.
    assert "rate check: 1 transfer(s) between phases" in log
    warned = [line for line in log.splitlines() if "[WARNING] the rate of" in line]
    assert len(warned) == 1 and "S + U --> V" in warned[0] and "order 2" in warned[0]      # a real one is still named
    assert "GAA + AIN" not in " ".join(warned)
    assert ">>> WARNING: 1 reaction rate(s)" in log
    # the transfer itself ran (in this toy case the counter AIN starts at 1 and is used up, so little goes over)
    assert float(df["AAA"].iloc[-1]) > 1.0 and float(df["AIN"].iloc[-1]) < 1.0
    assert exact_small.worst_deviation(df)[0] < 5e-3                                        # the rest is untouched


def test_a_plain_run_has_neither_message(tmp_path):
    _df, log = _run(str(tmp_path / "run"), "")
    assert "[NOTE]" not in log and "rate check:" not in log and "[WARNING] the rate of" not in log
