"""The small functions of the results viewer that need no window: species classes of the nitrogen and carbon
budgets, atom counts, colours, the time axis, stoichiometry and labels."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

from juice.core.mechanism import Reaction
from juice.gui import results_viewer as rv


@pytest.mark.parametrize("species, group", [
    ("NO", "NOx"), ("no2", "NOx"), ("NO3", "NOx"),
    ("HNO3", "HNO3"), ("HO2NO2", "HNO3"),
    ("HONO", "HONO"), ("N2O5", "N2O5"),
    ("PAN", "PANs"), ("MPAN", "PANs"), ("C5PAN5", "PANs"), ("PPN", "PANs"), ("CH3CO3NO2", "PANs"),
    ("CH3NO3", "Org. Nitrates"), ("ISOPBNO3", "Org. Nitrates"), ("CH3O2NO2", "Org. Nitrates"), ("C2H5ONO2", "Org. Nitrates"),
    ("CLNO2", "Other N"), ("CLONO2", "Other N"), ("NA", "Other N"), ("NH3", "Other N"),
])
def test_nitrogen_budget_groups(species, group):
    assert rv._nitrogen_class(species) == group


def test_pernitric_acid_and_halogen_nitrates_are_not_organic_nitrates():
    """Bug of 24 Nov 2026: HO2NO2 (the MCM's name of HNO4) and ClNO2 / ClONO2 were drawn as organic nitrates."""
    assert "Org. Nitrates" not in {rv._nitrogen_class(s) for s in ("HO2NO2", "CLNO2", "CLONO2", "BRONO2")}


@pytest.mark.parametrize("species, group", [
    ("C5H8", "Parent VOC"), ("CO", "CO"), ("CO2", "Other"), ("HNO3", "Other"), ("HO2NO2", "Other"), ("O3", "Other"),
    ("PAN", "PANs"), ("CH3CO3NO2", "PANs"), ("CH3NO3", "Org. Nitrates"), ("CH3O2NO2", "Org. Nitrates"),
    ("CH3CO3H", "Hydroperoxides"), ("CH3CO3", "Acyl Peroxy"), ("CH3O2", "Peroxy Radicals"), ("ISOPBO2", "Peroxy Radicals"),
    ("CH3OOH", "Hydroperoxides"), ("CH3CO2H", "Carboxylic Acids"), ("HCOOH", "Carboxylic Acids"),
    ("HCHO", "Aldehydes"), ("CH3CHO", "Aldehydes"), ("PINAL", "Aldehydes"),
    ("CH3COCH3", "Ketones"), ("NOPINONE", "Ketones"), ("C2H5OH", "Alcohols"), ("ETHGLY", "Alcohols"), ("CH4", "Other"),
])
def test_carbon_budget_groups(species, group):
    assert rv._carbon_class(species, parent_voc={"C5H8"}) == group


def test_formic_acid_is_an_acid_and_the_cooh_names_of_the_mcm_are_hydroperoxides():
    """Bug of 24 Nov 2026: HCOOH was drawn with the hydroperoxides, because names ending in OOH were tested first."""
    assert rv._carbon_class("HCOOH") == "Carboxylic Acids"
    assert rv._carbon_class("APINCOOH") == "Hydroperoxides" and rv._carbon_class("BZEMUCOOH") == "Hydroperoxides"


def test_an_injected_compound_is_a_parent_only_when_it_is_named_as_one():
    assert rv._carbon_class("C2H5OH", parent_voc={"C2H5OH"}) == "Parent VOC"
    assert rv._carbon_class("C2H5OH") == "Alcohols"
    assert rv._carbon_class("HNO3", parent_voc={"HNO3"}) == "Other"            # an inorganic species never is


def test_atom_counts_from_the_species_table_or_from_the_name(monkeypatch):
    if rv.MCM_DB.get("APINENE") is not None:
        assert rv._carbon_count("APINENE") == 10 and rv._nitrogen_count("PAN") == 1 and rv._carbon_count("O3") == 0
    monkeypatch.setattr(rv, "MCM_DB", {})                                       # a species the table does not have
    assert rv._carbon_count("C5H8") == 5 and rv._carbon_count("CH3CHO") == 2 and rv._carbon_count("Cl2") == 0
    assert rv._nitrogen_count("N2O5") == 2 and rv._nitrogen_count("CH3CO3NO2") == 1 and rv._nitrogen_count("HONO") == 1
    assert rv._nitrogen_count("XONO2NO3") == 2 and rv._nitrogen_count("NO") == 1 and rv._nitrogen_count("CH3NO") == 1
    # bug of 24 Nov 2026: the letters NO inside a name were counted as a nitrogen atom
    assert rv._nitrogen_count("ETHANOL") == 0 and rv._nitrogen_count("NOPINONE") == 0


@pytest.mark.parametrize("hours, text", [(0.0, "00:00"), (9.5, "09:30"), (13.999, "14:00"), (24.25, "00:15"), (-0.5, "23:30")])
def test_time_axis_labels(hours, text):
    assert rv._fmt_hhmm(hours, None) == text


def test_colours_are_distinct_and_other_is_grey():
    labels = [f"reaction {i}" for i in range(30)] + ["Other (12)"]
    colours = rv._distinct_colors(labels)
    assert colours[-1] == "#9a9a9a" and len({tuple(c) for c in colours[:-1]}) == 30
    assert rv._distinct_colors(["other", "a"])[1] == rv._distinct_colors(["a"])[0]     # 'other' does not use up a colour


def test_shades_of_one_colour_run_from_light_to_dark():
    base = (0.2, 0.4, 0.8)
    assert rv._shade(base, 0, 1) == pytest.approx(base)                         # a single member keeps the colour
    shades = [rv._shade(base, k, 5) for k in range(5)]
    brightness = [sum(s) for s in shades]
    assert brightness == sorted(brightness, reverse=True) and shades[2] == pytest.approx(base)
    assert all(0.0 <= v <= 1.0 for s in shades for v in s)


def test_juice_result_is_told_from_a_facsimile_one(tmp_path):
    juice = tmp_path / "a.cs"
    juice.write_text("# Calculated by JUICE v4.0\nCOLUMN 1=TIME\n", encoding="latin-1")
    facsimile = tmp_path / "b.cs"
    facsimile.write_text(" * Facsimile-Output / EASY Ver. 6.00\n", encoding="latin-1")
    assert rv._is_juice_output(str(juice)) and not rv._is_juice_output(str(facsimile))
    assert not rv._is_juice_output(str(tmp_path / "missing.cs"))


def test_stoichiometry_and_reaction_labels():
    assert rv.BudgetEngine._parse_stoich(["oh", " 2*HO2 ", "0.5*ch3o2", "C2H5OH*X"]) == \
        [(1.0, "OH"), (2.0, "HO2"), (0.5, "CH3O2"), (1.0, "C2H5OH")]
    # coefficients are part of the label, and a cut side says how many terms it leaves out (30 Nov 2026: labels
    # without coefficients, cut after two reactants and three products without a count)
    assert rv.BudgetEngine._make_label(Reaction(["OH", "2*HO2"], ["H2O", "O2"], "k")) == "OH + 2 HO2 → H2O + O2"
    assert rv.BudgetEngine._make_label(Reaction([], ["HONO"], "k")) == "(no reactant) → HONO"
    assert rv.BudgetEngine._make_label(Reaction(["N2O5"], ["2*NA"], "k")) == "N2O5 → 2 NA"
    long = rv.BudgetEngine._make_label(Reaction(["A", "B", "C", "X"], ["D", "E", "F", "G", "H", "I"], "k"))
    assert long == "A + B + C + … (1 more) → D + E + F + G + … (2 more)"


def test_no_code_uses_functions_that_current_matplotlib_removed():
    """matplotlib 3.11 removed cm.get_cmap.  The viewer used it in seven places; on a fresh install the budgets
    crashed and the Phases tab aborted the program (on GitHub the test run hung from 15 to 25 Nov 2026)."""
    import pathlib
    root = pathlib.Path(rv.__file__).resolve().parents[1]
    users = [str(p.relative_to(root)) for p in root.rglob("*.py") if "get_cmap(" in p.read_text(encoding="utf-8")]
    assert users == []
    assert rv._colormap("tab20")(0) == pytest.approx((0.12156862745098039, 0.4666666666666667, 0.7058823529411765, 1.0))


# ── what the viewer no longer calculates on its own (audit of 1 Dec 2026) ────────────────────────────────────────

def test_chamber_sources_of_the_overview_are_the_runs_own():
    """Until 1.0.1 the Overview always evaluated SAPHIR's source formulas from the chamber settings; a run whose
    source reactions are others (an imported FACSIMILE experiment) was shown with the standard ones."""
    import numpy as np
    import juice
    from juice.core import run_rates as rr
    from juice.gui import experiment_plots as ep

    def reaction(i, lhs, rhs):
        a, b = rr.parse_side(lhs), rr.parse_side(rhs)
        return rr.RunReaction(i, f"R{i:05d}", a, b, "K", rr.reaction_label(a, b))
    reactions = [reaction(0, "SHONO + HV", "HONO + XNOY"), reaction(1, "QSHCHO + HV", "HCHO"),
                 reaction(2, "H2O", "HONO + XNOY"), reaction(3, "OH + NO2", "HNO3")]
    v = np.array([[1e5, 2e5, 3e3, 9e9], [2e5, 4e5, 6e3, 9e9]], dtype=np.float32)
    rates = rr.RunRates(np.array([0.0, 60.0]), v, v, reactions)
    M = np.array([2.5e19, 2.5e19])
    spec = juice.new_experiment("x", "SAPHIR")
    out = ep.chamber_sources_of_run(spec, rates, M)
    f = 1e9 * 3600.0 / 2.5e19
    assert out["HONO wall source"] == pytest.approx([1e5 * f, 2e5 * f]) and out["HCHO wall source"] == pytest.approx([2e5 * f, 4e5 * f])
    assert out["dark HONO"] == pytest.approx([3e3 * f, 6e3 * f])
    spec.chamber.hono_lhs, spec.chamber.hcho = "WALLX+HV", False             # another source reaction; one switched off
    out = ep.chamber_sources_of_run(spec, rates, M)
    assert sorted(out) == ["dark HONO"]                                       # no reaction of that name in the run: left out


class _Volatility:
    """The volatility part of the viewer without its window."""
    _cs_run_volatility = rv.ResultsViewer._cs_run_volatility
    _cs_logc = rv.ResultsViewer._cs_logc
    _cs_volatility_text = rv.ResultsViewer._cs_volatility_text
    _cs_calc_logc_star = rv.ResultsViewer._cs_calc_logc_star

    def __init__(self, csv_path):
        self.csv_path = csv_path


def test_volatility_shown_is_the_method_the_run_partitioned_with(tmp_path):
    """Until 1.0.1 the Chemical Space and Budgets tabs always drew Li et al. (2016), also for a run that had
    partitioned with SIMPOL; the two differ by orders of magnitude for many species."""
    import math
    import juice
    from juice.chemistry import volatility as vol
    from juice.chemistry.species_db import load_species_db
    from juice.core import experiment_spec as es
    db = load_species_db()
    pinic = db["PINIC"]
    # the viewer's own Li et al. formula is the one of the partitioning module
    for name in ("PINIC", "APINENE", "PAN"):
        e = db[name]
        li = vol.cstar_li(vol.Molecule(name, e.n_C, e.n_H, e.n_O, e.n_N, float(e.mass)))
        assert _Volatility("")._cs_calc_logc_star(e.n_C, e.n_O, e.n_N) == pytest.approx(math.log10(li), abs=1e-9), name
    plain = _Volatility(str(tmp_path / "none.cs"))                              # no experiment description: Li et al.
    assert plain._cs_logc("PINIC", pinic) == pytest.approx(plain._cs_calc_logc_star(pinic.n_C, pinic.n_O, pinic.n_N))
    assert plain._cs_volatility_text() == "C*: Li et al., ACP 16, 3327 (2016)"
    e = juice.new_experiment("part", "SAPHIR")
    e.precursors, e.partitioning, e.volatility_method = ["APINENE"], True, "simpol"
    (tmp_path / "part").mkdir()
    es.save_spec(e, str(tmp_path / "part" / "part.experiment.json"))
    run = _Volatility(str(tmp_path / "part" / "part.cs"))
    simpol = math.log10(vol.cstar_simpol(vol.Molecule("PINIC", pinic.n_C, pinic.n_H, pinic.n_O, pinic.n_N, float(pinic.mass), pinic.smiles)))
    assert run._cs_logc("PINIC", pinic) == pytest.approx(simpol)
    assert abs(simpol - plain._cs_logc("PINIC", pinic)) > 0.3                    # the methods differ
    assert "SIMPOL" in run._cs_volatility_text() and "as in the run's partitioning" in run._cs_volatility_text()
    e.partitioning = False                                                      # the same experiment without partitioning
    es.save_spec(e, str(tmp_path / "part" / "part.experiment.json"))
    assert _Volatility(str(tmp_path / "part" / "part.cs"))._cs_volatility_text() == "C*: Li et al., ACP 16, 3327 (2016)"


def test_carbon_and_nitrogen_numbers_come_from_the_species_table():
    """Until 1.0.1 they were counted from the letters of the name: APINENE had no carbon and two nitrogens."""
    count = rv.ResultsViewer._atom_count
    assert (count("APINENE", "C"), count("APINENE", "N")) == (10, 0)
    assert (count("PAN", "C"), count("PAN", "N")) == (2, 1)
    assert (count("C12H26X", "C"), count("XQN", "N")) == (12, 1)          # not in the table: the name as a formula


def test_a_time_axis_names_the_day_of_the_run():
    """Until 1.0.2 the time axes of the viewer said 'Time of Day (UTC)' and nothing in a plot named the day
    (F. Rohrer, 4 Dec 2026)."""
    from juice.gui import experiment_plots as ep
    day = ep._midnight_of("2012-08-18")
    assert ep.time_axis_label(day, 16.3) == "Time of Day (UTC), 2012-08-18"
    assert ep.time_axis_label(day, 24.0) == "Time of Day (UTC), 2012-08-18"                  # ends at midnight: one day
    assert ep.time_axis_label(day, 40.0, "hour of day (UTC)") == "hour of day (UTC), 2012-08-18 to 2012-08-19"
    assert ep.time_axis_label(day, 72.5) == "Time of Day (UTC), 2012-08-18 to 2012-08-21"
    # a run whose time is counted from zero has no day: nothing is invented
    assert ep.time_axis_label(ep.ENZ_EPOCH_UNIX, 12.0) == "Time of Day (UTC)"
    assert ep.time_axis_label(None) == "Time of Day (UTC)" and ep.time_axis_label(float("nan")) == "Time of Day (UTC)"

    class Viewer:
        _midnight_unix = day
        df = type("D", (), {"index": [6.0, 16.3]})()
    assert ep.viewer_time_label(Viewer()) == "Time of Day (UTC), 2012-08-18"
    assert ep.viewer_time_label(object(), "hour of day (UTC)") == "hour of day (UTC)"
    # the panel grids: a shorter text with the day (a panel can be narrow), the text as before without one
    from juice.gui.overview_tab import grid_time_label
    assert grid_time_label(Viewer()) == "hour (UTC), 2012-08-18" and grid_time_label(object()) == "hour of day (UTC)"
