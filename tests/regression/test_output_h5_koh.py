"""The results of a run as one compact file (<stem>.cs.h5, run option output_format) and the reactivity of a radical
as a column of the results (run option koh_column), on the exact-answer experiment (tests/exact_small.py).

output_format = h5 | both writes the tables of .cs, .kv and .pd into one HDF5 file with one block per column
(juice/core/juice_h5.py); the readers find a table there under the name of its text file.  koh_column writes
sum(k x the other reactants) over the reactions that consume the radical, from the same rate constants as the rate
files, so it equals D_X / [X] of the .pd and needs no rate files."""
import os

import numpy as np
import pytest

from exact_small import prepare, run
from juice.core import column_file_reader as cfr
from juice.core import juice_h5 as h5

pytestmark = pytest.mark.slow


def _text(path):
    """the text file itself, never the h5 next to it"""
    return cfr._read_enz(path, 0)


def test_the_compact_file_holds_what_the_text_files_hold(tmp_path):
    js = prepare(tmp_path, "fast", {"output_format": "both"}, rates=True)
    df, log = run(js, with_log=True)
    stem = js[:-5]
    assert "h5 cs:" in log and "h5 kv:" in log and "h5 pd:" in log
    with h5.H5Run(stem + ".cs.h5") as r:
        assert {"cs", "kv", "pd"} <= set(r.groups) and "Calculated by JUICE" in r.header
    for ext in ("cs", "kv", "pd"):
        a, b = _text(f"{stem}.{ext}"), h5.load_frame(stem + ".cs.h5", ext)
        assert list(map(str, a.columns)) == list(map(str, b.columns)), ext
        assert np.array_equal(a.index.values.astype(float), b.index.values.astype(float)), ext
        av, bv = a.values.astype(float), b.values.astype(float)
        assert np.allclose(bv, av, rtol=2e-6, atol=1e-30), ext                       # float32 in the file


def test_a_run_with_the_compact_file_only_is_read_under_the_name_of_its_text_file(tmp_path):
    js = prepare(tmp_path, "fast", {"output_format": "h5"}, rates=True)
    df, log = run(js, with_log=True)                                     # run() reads <stem>.cs: found in the h5
    stem = js[:-5]
    assert "text .cs not written" in log
    assert not any(os.path.isfile(f"{stem}.{e}") for e in ("cs", "kv", "pd")) and os.path.isfile(stem + ".cs.h5")
    assert os.path.isfile(stem + "_kinetics.npz") and os.path.isfile(stem + "_reactions.csv")   # what the viewer reads
    assert all(h5.available(f"{stem}.{e}") for e in ("cs", "kv", "pd"))
    assert h5.text_path(stem + ".cs.h5") == stem + ".cs"
    assert {"A", "B", "M"} <= set(df.columns) and len(df) > 10
    from juice.gui.experiment_plots import read_columns
    t, cols = read_columns(stem + ".cs", ["A", "B"])
    assert len(t) == len(df) and np.allclose(cols["A"], df["A"].values)
    pdf = cfr.load_column_file(stem + ".pd")
    assert "D_A" in pdf.columns
    from juice.core.run_rates import RunRates
    assert RunRates.load(stem + ".cs").turnovers.shape[0] == len(df)     # the rate files are not taken for stale


def test_the_reactivity_column_equals_the_loss_of_the_pd_file_and_needs_no_rate_files(tmp_path):
    """exact_small has no OH: koh_species names the species whose reactivity is written (A decays to B)."""
    opt = {"koh_column": True, "koh_species": "A"}
    js = prepare(tmp_path / "rates", "fast", opt, rates=True)
    df, log = run(js, with_log=True)
    assert "[KOH] OH reactivity of A" in log and "KOH" in df.columns
    pdf = _text(js[:-5] + ".pd")
    assert np.array_equal(df["KOH"].values, pdf["kOH"].values)           # the same numbers as the .pd column
    a = df["A"].values
    ok = a > 1e3
    assert np.allclose(df["KOH"].values[ok], pdf["D_A"].values[ok] / a[ok], rtol=1e-5)
    js2 = prepare(tmp_path / "no_rates", "fast", opt, rates=False)
    df2, log2 = run(js2, with_log=True)
    assert "rate constants of the reactions of OH" in log2 and not os.path.isfile(js2[:-5] + ".kv")
    assert np.allclose(df2["KOH"].values, df["KOH"].values, rtol=1e-12)


def test_without_the_options_nothing_changes(tmp_path):
    df, log = run(prepare(tmp_path, "fast", rates=True), with_log=True)
    assert "KOH" not in df.columns and "[KOH]" not in log and "h5" not in log
    assert not os.path.isfile(os.path.join(str(tmp_path), "exact_small.cs.h5"))
