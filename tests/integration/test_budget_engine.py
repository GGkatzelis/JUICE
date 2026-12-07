"""The budget engine behind Process Analysis and Reactivity (results_viewer.BudgetEngine), on the run of the
exact-answer experiment (tests/exact_small.py): every production and loss term there has a value that can be
written down.  Rates are in ppb per hour, reactivities in 1/s.  The engine shows the rates the run wrote
(juice.core.run_rates) and calculates none itself."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

from exact_small import M
from juice.gui import results_viewer as rv

PPB_H = 1e9 * 3600.0 / M              # molecules cm-3 s-1 -> ppb per hour


@pytest.fixture(scope="module")
def engine_and_run(exact_small_run):
    js, df = exact_small_run
    engine = rv.BudgetEngine()
    engine.load(js)
    return engine, df


def at(series, df, t):
    return float(series[list(df.index).index(float(t))])


def test_the_engine_holds_each_reaction_once(engine_and_run):
    engine, _df = engine_and_run
    labels = sorted(r.label for r in engine.rates.reactions)
    assert labels == ["A → B", "C → D", "D → C", "E + F → G", "H → I", "L + DIL → ", "N → O", "QJ → J"]


def test_first_order_loss_and_the_matching_production(engine_and_run):
    engine, df = engine_and_run
    prod, dest = engine.compute("A", df)
    assert prod == {} and list(dest) == ["A → B"]
    assert dest["A → B"] == pytest.approx(1e-4 * df["A"].to_numpy() * PPB_H, rel=1e-6)
    prod_b, dest_b = engine.compute("B", df)
    assert dest_b == {} and prod_b["A → B"] == pytest.approx(dest["A → B"])


def test_both_directions_of_an_equilibrium(engine_and_run):
    engine, df = engine_and_run
    prod, dest = engine.compute("C", df)
    assert at(dest["C → D"], df, 0) == pytest.approx(2e-4 * 3e9 * PPB_H)        # all of C at the start
    assert at(prod["D → C"], df, 0) == 0.0
    assert at(prod["D → C"], df, 7200) == pytest.approx(1e-4 * at(df["D"].to_numpy(), df, 7200) * PPB_H)


def test_second_order_reaction_counts_for_both_reactants(engine_and_run):
    engine, df = engine_and_run
    rate = 1e-13 * df["E"].to_numpy() * df["F"].to_numpy() * PPB_H
    assert engine.compute("E", df)[1]["E + F → G"] == pytest.approx(rate, rel=1e-6)
    assert engine.compute("F", df)[1]["E + F → G"] == pytest.approx(rate, rel=1e-6)
    assert engine.compute("G", df)[0]["E + F → G"] == pytest.approx(rate, rel=1e-6)


def test_photolysis_like_loss_only_in_the_rows_with_light(engine_and_run):
    engine, df = engine_and_run
    loss = engine.compute("H", df)[1]["H → I"]
    assert at(loss, df, 1200) == 0.0 and at(loss, df, 6600) == 0.0
    assert at(loss, df, 3000) == pytest.approx(5e-4 * at(df["H"].to_numpy(), df, 3000) * PPB_H)


def test_injection_and_dilution_terms(engine_and_run):
    engine, df = engine_and_run
    prod, _dest = engine.compute("J", df)
    injection = prod["QJ → J"]
    assert injection.max() == pytest.approx(8.0 / 60.0 * 0.5 * 3600.0)           # 8 ppb over two minutes = 240 ppb/h
    assert at(injection, df, 3000) == 0.0
    loss = engine.compute("L", df)[1]["L + DIL → "]
    assert at(loss, df, 3000) == 0.0                                            # no flow yet
    assert at(loss, df, 6000) == pytest.approx(27.6 / (276.0 * 3600.0) * at(df["L"].to_numpy(), df, 6000) * PPB_H)


def test_rate_constant_follows_the_temperature_of_the_row(engine_and_run):
    engine, df = engine_and_run
    loss = engine.compute("N", df)[1]["N → O"]
    n = df["N"].to_numpy()
    assert at(loss, df, 3000) == pytest.approx(1e-2 * np.exp(-1000.0 / 250.0) * at(n, df, 3000) * PPB_H)
    assert at(loss, df, 6000) == pytest.approx(1e-2 * np.exp(-1000.0 / 500.0) * at(n, df, 6000) * PPB_H)


def test_reactivity_is_the_rate_without_the_species_itself(engine_and_run):
    engine, df = engine_and_run
    assert engine.compute_reactivity("A", df)["A → B"] == pytest.approx(np.full(len(df), 1e-4))
    assert engine.compute_reactivity("E", df)["E + F → G"] == pytest.approx(1e-13 * df["F"].to_numpy())
    assert engine.compute_reactivity("B", df) == {}                              # B reacts with nothing


def test_species_that_is_not_in_the_run_and_an_engine_that_is_not_loaded(engine_and_run):
    engine, df = engine_and_run
    assert engine.compute("NOSUCH", df) == ({}, {})
    empty = rv.BudgetEngine()
    assert empty.compute("A", df) == ({}, {}) and empty.compute_reactivity("A", df) == {}


def test_pathway_source_gives_the_producers_of_a_species(engine_and_run):
    engine, df = engine_and_run
    producers, hours = engine.pathway_source(df)
    assert len(hours) == len(df)
    (from_e_and_f,) = producers("g")
    assert from_e_and_f.label == "E + F → G" and from_e_and_f.rate_ppb_h == pytest.approx(engine.compute("G", df)[0]["E + F → G"])
    assert (from_e_and_f.reactants, from_e_and_f.yield_, from_e_and_f.photolysis) == ([(1.0, "E"), (1.0, "F")], 1.0, False)
    assert producers("A") == []


# ── the rates are those of the run (30 Nov 2026, F. Rohrer's remark 4 on v1.0) ───────────────────────────────────

def test_the_rates_are_the_runs_own_and_they_close_the_balance(engine_and_run):
    """Until 30 Nov 2026 the viewer evaluated every setting and rate a second time from the .cs, with its own rules
    for INPUT(), O1D and RH: in a run of F. Rohrer 2027 of 7734 turnovers differed from the run's.  Now the turnover
    of every reaction is read from the run's files, and for every species the change over the run is the time
    integral of (coefficient as product - coefficient as reactant) x turnover."""
    engine, df = engine_and_run
    r = engine.rates
    assert r.turnovers.shape == (len(df), 8) and list(r.time_s) == list(df.index)
    t = np.asarray(df.index, dtype=float)
    for sp in "ABCDEFGHIJLNO":
        net = r.net_rate(sp)
        integral = float(np.sum(0.5 * (net[1:] + net[:-1]) * np.diff(t)))
        change = float(df[sp].iloc[-1] - df[sp].iloc[0])
        gross = float(np.sum(0.5 * (np.abs(net[1:]) + np.abs(net[:-1])) * np.diff(t)))
        assert abs(integral - change) <= 0.02 * max(gross, 1e6), (sp, integral, change)
    # what Process Analysis shows is that turnover, in ppb per hour
    i = next(x.index for x in r.reactions if x.label == "E + F → G")
    assert engine.compute("G", df)[0]["E + F → G"] == pytest.approx(r.turnover(i) * PPB_H, rel=1e-6)


def test_without_the_rate_files_nothing_is_shown_and_the_reason_is_given(exact_small_run, tmp_path):
    import shutil
    from juice.core import run_rates as rr
    js, df = exact_small_run
    for ext in (".json", ".cs"):
        shutil.copy2(js[:-5] + ext, tmp_path / ("exact_small" + ext))
    engine = rv.BudgetEngine()
    assert engine.load(str(tmp_path / "exact_small.json")) is False and not engine._ready
    assert "exact_small_kinetics.npz" in engine.note and "Also write the reaction rates" in engine.note
    assert engine.compute("A", df) == ({}, {}) and engine.compute_reactivity("A", df) == {}
    assert engine.pathway_source(df)[0]("B") == []
    # rate files of an earlier run of the same experiment are not taken for this one
    npz, man = rr.rate_files(js)
    shutil.copy2(npz, tmp_path); shutil.copy2(man, tmp_path)
    old = os.path.getmtime(tmp_path / "exact_small.cs") - 3600
    os.utime(tmp_path / "exact_small_kinetics.npz", (old, old))
    assert engine.load_rates(str(tmp_path / "exact_small.cs")) is False and "older than exact_small.cs" in engine.note
    now = os.path.getmtime(tmp_path / "exact_small.cs") + 1
    os.utime(tmp_path / "exact_small_kinetics.npz", (now, now))
    assert engine.load_rates(str(tmp_path / "exact_small.cs")) is True and engine.note == ""
    with pytest.raises(rr.RatesMissing, match="not of the same run"):
        engine.compute("A", df.iloc[:-3])


def test_rate_files_of_a_run_written_as_the_compact_file_are_its_own(tmp_path):
    """With the compact file the rate tables kv and pd are added to <stem>.cs.h5 after the npz file, minutes later
    for a large mechanism.  1.0.2 compared the dates of the files and refused the npz file as 'older than the
    results', so Process Analysis, Reactivity and Pathways were empty for such a run (a GECKO-A nonanal run:
    npz 23:33:06, compact file finished 23:36:00).  The results count from the time their table was written.
    (Since 1.0.3 the rates of such a run are read from the table kv of the compact file itself; the npz file is
    read when the file has no rate tables, which is the run made here.)"""
    import time
    import netCDF4
    import exact_small
    from juice.core import run_rates as rr
    js = exact_small.prepare(tmp_path, "fast", {"output_format": "h5", "rate_tables": False, "rate_npz": True}, rates=True)
    exact_small.run(js)
    h5 = js[:-5] + ".cs.h5"
    npz, _man = rr.rate_files(js)
    with netCDF4.Dataset(h5) as ds:
        created = time.mktime(time.strptime(ds.getncattr("created"), "%Y-%m-%d %H:%M:%S"))
    assert rr.results_written(h5) <= created
    late = os.path.getmtime(npz) + 600                      # the rate tables finished ten minutes after the npz file
    os.utime(h5, (late, late))
    engine = rv.BudgetEngine()
    assert engine.load_rates(js[:-5] + ".cs") is True and engine.note == ""
    # rate files of an earlier run are still told apart: older than the time the results table was written
    old = created - 3600
    os.utime(npz, (old, old))
    assert engine.load_rates(js[:-5] + ".cs") is False and "older than exact_small" in engine.note


def test_reactions_that_read_the_same_stay_apart_and_na_is_a_species(tmp_path):
    from juice.core import run_rates as rr
    assert rr.parse_side("OH + 2*HO2 + 0.5*ch3o2") == [(1.0, "OH"), (2.0, "HO2"), (0.5, "CH3O2")]
    assert rr.parse_side("(none)") == [] and rr.parse_side("") == []
    (tmp_path / "x_reactions.csv").write_text(
        "# header\nindex,label,reactants,products,rate_expression\n"
        "0,R00000,N2O5,2*NA,K1\n1,R00001,N2O5,2*NA,K2\n2,R00002,OH + OH,(none),K3\n", encoding="utf-8")
    v = np.array([[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]], dtype=np.float32)
    np.savez_compressed(tmp_path / "x_kinetics.npz", time_s=np.array([0.0, 60.0]), k_values=v, turnovers=v,
                        reaction_labels=np.array(["R00000", "R00001", "R00002"]))
    r = rr.RunRates.load(str(tmp_path / "x.cs"))
    assert [x.label for x in r.reactions] == ["N2O5 → 2 NA  [R00000]", "N2O5 → 2 NA  [R00001]", "OH + OH → "]
    assert r.net_rate("NA") == pytest.approx([6.0, 6.0]) and r.net_rate("OH") == pytest.approx([-6.0, -6.0])
    import pandas as pd
    df = pd.DataFrame({"M": [2.5e19, 2.5e19], "NA": [1.0, 1.0], "OH": [2.0, 0.0]}, index=[0.0, 60.0])
    engine = rv.BudgetEngine(); engine.load_rates(str(tmp_path / "x.cs"))
    prod, _ = engine.compute("NA", df)
    assert sorted(prod) == ["N2O5 → 2 NA  [R00000]", "N2O5 → 2 NA  [R00001]"]
    # the radical twice on the reactant side: counted once per reactant; no concentration, no reactivity
    assert engine.compute_reactivity("OH", df)["OH + OH → "] == pytest.approx([3.0, 0.0])
