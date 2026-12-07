"""The rate constant and the turnover of every reaction at every output time are taken during the run (run option
rates_in_run, the default): after each output row the rate evaluation of the solver is called once more at the
state that is written, and what its buffers hold is the row of the rate tables.  Before, all settings and all rate
expressions were evaluated a second time after the run, from the results.

On the exact-answer experiment (tests/exact_small.py) both ways must give the same files, value for value: the
results, the rate table .kv, the production / destruction table .pd and the reactivity column KOH.  The row-by-row
modes TWOSTEP and warm BDF take the rows during the run; every other mode calculates the rates after the run."""
import os

import pytest

from exact_small import prepare, run

pytestmark = pytest.mark.slow

IN_RUN = "were taken during the run"
AFTER = "Computing reaction kinetics (k-values + turnovers)"


def _body(path):
    """the lines of a result file without its first one (it carries the date of the run)"""
    with open(path, "rb") as fh:
        return fh.read().split(b"\n")[1:]


@pytest.mark.parametrize("profile", ["fast", "twostep"])
def test_the_rates_taken_during_the_run_are_those_calculated_after_it(tmp_path, profile):
    opt = {"koh_column": True, "koh_species": "A"}
    on = prepare(tmp_path / "in_run", profile, opt, rates=True)
    off = prepare(tmp_path / "after", profile, {**opt, "rates_in_run": False}, rates=True)
    _, log_on = run(on, with_log=True)
    _, log_off = run(off, with_log=True)
    assert IN_RUN in log_on and AFTER not in log_on
    assert AFTER in log_off and IN_RUN not in log_off
    for ext in ("cs", "kv", "pd"):
        a, b = _body(f"{on[:-5]}.{ext}"), _body(f"{off[:-5]}.{ext}")
        assert len(a) > 100 and a == b, ext


@pytest.mark.parametrize("profile", ["fast", "twostep"])
def test_the_reactivity_column_alone_is_taken_during_the_run_too(tmp_path, profile):
    """Without rate files only the rate constants of the reactions of the radical are kept, no turnovers."""
    opt = {"koh_column": True, "koh_species": "A"}
    on = prepare(tmp_path / "in_run", profile, opt, rates=False)
    off = prepare(tmp_path / "after", profile, {**opt, "rates_in_run": False}, rates=False)
    _, log_on = run(on, with_log=True)
    _, log_off = run(off, with_log=True)
    assert "rate constants of the 121 output rows were taken during the run" in log_on
    assert "Computing the rate constants of the reactions of OH" in log_off and IN_RUN not in log_off
    assert not os.path.isfile(on[:-5] + ".kv") and _body(on[:-5] + ".cs") == _body(off[:-5] + ".cs")


def test_a_mode_that_is_not_row_by_row_with_a_kept_solver_calculates_the_rates_after_the_run(tmp_path):
    """profile precise = BDF started anew in every row: no rows are taken, the rates are calculated as before."""
    js = prepare(tmp_path, "precise", rates=True)
    _, log = run(js, with_log=True)
    assert AFTER in log and IN_RUN not in log and os.path.isfile(js[:-5] + ".kv")


def test_a_run_without_rate_output_takes_no_rows(tmp_path):
    _, log = run(prepare(tmp_path, "twostep"), with_log=True)
    assert IN_RUN not in log and AFTER not in log and "kv/pd export skipped" in log
