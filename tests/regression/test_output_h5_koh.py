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
    # the viewer reads the rates from the compact file: no npz file, no list of the reactions next to it
    assert not os.path.isfile(stem + "_kinetics.npz") and not os.path.isfile(stem + "_reactions.csv")
    assert "the viewer reads the rates from the table kv of exact_small.cs.h5" in log and "h5 reactions:" in log
    assert all(h5.available(f"{stem}.{e}") for e in ("cs", "kv", "pd"))
    assert h5.text_path(stem + ".cs.h5") == stem + ".cs"
    assert {"A", "B", "M"} <= set(df.columns) and len(df) > 10
    from juice.gui.experiment_plots import read_columns
    t, cols = read_columns(stem + ".cs", ["A", "B"])
    assert len(t) == len(df) and np.allclose(cols["A"], df["A"].values)
    pdf = cfr.load_column_file(stem + ".pd")
    assert "D_A" in pdf.columns
    from juice.core.run_rates import RunRates
    r = RunRates.load(stem + ".cs")
    assert r.source == stem + ".cs.h5" and r.turnovers.shape == (len(df), 8)
    r.close()


def test_the_rates_of_the_compact_file_are_those_of_the_npz_file(tmp_path):
    """The viewer reads the rates from the table kv of the compact file, one reaction at a time, and from the npz
    file only when there is no such table.  Both hold the same numbers (float32) of the same calculation."""
    from juice.core import run_rates as rr
    js = prepare(tmp_path, "fast", {"output_format": "h5", "rate_npz": True}, rates=True)
    df = run(js)
    stem = js[:-5]
    a = rr.RunRates.load(stem + ".cs.h5")                                 # any name of the run finds it
    assert a.source == stem + ".cs.h5" and rr.run_base(stem + ".cs.h5") == rr.run_base(js) == stem
    with np.load(stem + "_kinetics.npz") as z:
        t, v, k = z["time_s"], z["turnovers"], z["k_values"]
    assert np.array_equal(a.time_s, t) and a.turnovers.shape == v.shape == (len(df), 8) and len(a.k_values) == len(df)
    for i in range(8):
        assert np.array_equal(a.turnovers[:, i], v[:, i]) and np.array_equal(a.k_values[:, i], k[:, i])
        assert np.array_equal(a.turnover(i), v[:, i].astype(np.float64))
    assert np.array_equal(a.k_values[:, -1], k[:, 7]) and np.array_equal(np.asarray(a.turnovers), v)
    assert np.array_equal(a.turnovers[3:5], v[3:5])
    with h5.H5Run(stem + ".cs.h5") as r:
        text = r.reactions_csv()
    assert text.splitlines()[1] == "index,label,reactants,products,rate_expression" and len(text.splitlines()) == 10
    # the same reactions, the same labels and the same budget as from the npz file
    b = rr.RunRates(t, v, k, rr._reactions_of(__import__("pandas").read_csv(stem + "_reactions.csv", comment="#", dtype=str,
                                                                           keep_default_na=False)), "npz")
    assert [x.label for x in a.reactions] == [x.label for x in b.reactions]
    assert all(np.array_equal(a.net_rate(s), b.net_rate(s)) for s in "ABCDEFG")
    a.close()
    # a compact file of a JUICE before 1.0.3 has the table kv but not the list of the reactions: the list next to it
    # is taken; without it the npz file is read, and without that the message says what is missing
    import netCDF4
    old = str(tmp_path / "old.cs.h5")
    with netCDF4.Dataset(stem + ".cs.h5") as src, netCDF4.Dataset(old, "w") as dst:
        dst.setncatts({k_: src.getncattr(k_) for k_ in src.ncattrs()})
        dst.createDimension("time", len(src.dimensions["time"]))
        dst.createVariable("time", "f8", ("time",))[:] = src.variables["time"][:]
        g, s = dst.createGroup("kv"), src.groups["kv"]
        g.createDimension("col", len(s.dimensions["col"]))
        g.createVariable("data", "f4", ("col", "time"))[:] = s.variables["data"][:]
        g.createVariable("name", str, ("col",))[:] = s.variables["name"][:]
    with pytest.raises(rr.RatesMissing, match="holds the rate table kv but not the list of the reactions"):
        rr.RunRates.load(old)
    os.replace(stem + "_reactions.csv", str(tmp_path / "old_reactions.csv"))
    c = rr.RunRates.load(old)
    assert c.source == old and np.array_equal(c.turnovers[:, 2], v[:, 2])
    c.close()
    # a compact file older than the text results next to it holds the rates of an earlier run
    open(str(tmp_path / "old.cs"), "w").write("# Calculated by JUICE\n")
    late = os.path.getmtime(old) + 600
    os.utime(str(tmp_path / "old.cs"), (late, late))
    with pytest.raises(rr.RatesMissing, match="older than old.cs: its rate table is that of an earlier run"):
        rr.RunRates.load(old)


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
    assert "rate constants of the 121 output rows were taken during the run" in log2      # only those of A's reactions
    assert not os.path.isfile(js2[:-5] + ".kv")
    assert np.allclose(df2["KOH"].values, df["KOH"].values, rtol=1e-12)


def test_without_the_options_nothing_changes(tmp_path):
    df, log = run(prepare(tmp_path, "fast", rates=True), with_log=True)
    assert "KOH" not in df.columns and "[KOH]" not in log and "h5" not in log
    assert not os.path.isfile(os.path.join(str(tmp_path), "exact_small.cs.h5"))


def test_the_rate_tables_and_the_rate_files_of_the_viewer_are_chosen_apart(tmp_path):
    """rate_tables = the tables .kv / .pd; rate_npz = <stem>_kinetics.npz + <stem>_reactions.csv, what the viewer
    reads.  Without the two options both follow export_kv_pd (the other tests of this file)."""
    js = prepare(tmp_path / "tables", "fast", {"output_format": "h5", "rate_tables": True, "rate_npz": False}, rates=True)
    df, log = run(js, with_log=True)
    stem = js[:-5]
    assert h5.available(stem + ".kv") and h5.available(stem + ".pd")
    assert not os.path.isfile(stem + "_kinetics.npz") and not os.path.isfile(stem + "_reactions.csv")
    assert "the viewer reads the rates from the table kv" in log
    js = prepare(tmp_path / "npz", "fast", {"rate_tables": False, "rate_npz": True}, rates=True)
    df, log = run(js, with_log=True)
    stem = js[:-5]
    assert os.path.isfile(stem + "_kinetics.npz") and os.path.isfile(stem + "_reactions.csv")
    assert not os.path.isfile(stem + ".kv") and not os.path.isfile(stem + ".pd") and os.path.isfile(stem + ".cs")
    assert "option rate_tables is off" in log
    from juice.core.run_rates import RunRates
    assert RunRates.load(stem + ".cs").turnovers.shape[0] == len(df)
    # the options also switch the rate output on for a scenario prepared without it
    js = prepare(tmp_path / "on", "fast", {"rate_npz": True}, rates=False)
    run(js)
    assert os.path.isfile(js[:-5] + "_kinetics.npz") and not os.path.isfile(js[:-5] + ".kv")
