"""The rate files of a real run (scene_06: a SAPHIR day with measured water, flow and photolysis
frequencies, about 750 species), checked against the results of the same run.

The viewer shows these rates in Process Analysis, Reactivity, Pathways and the Overview.  Until 1.0.1 it calculated
them a second time, and wrongly where a rate depends on water, the dilution or O1D (F. Rohrer, 30 Nov 2026); no test
compared the two, and the small exact-answer experiment has none of the three.  These tests need a scene that has
them all."""
import contextlib
import io
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCENE = "scene_06"


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    from juice.core import scenario_prep as sp
    from juice.core import run_rates as rr
    from juice.core.column_file_reader import load_column_file
    toml = os.path.join(ROOT, "settings.toml")
    src = os.path.join(ROOT, "validation", "IDL Input", SCENE)
    work = tmp_path_factory.mktemp(SCENE)
    for ext in (".easy", ".enz", ".fac", ".out"):
        if os.path.isfile(os.path.join(src, SCENE + ext)):
            shutil.copy2(os.path.join(src, SCENE + ext), work)
    with contextlib.redirect_stdout(io.StringIO()):
        js = sp.prepare_scenario({"easy": str(work / (SCENE + ".easy")), "enz": str(work / (SCENE + ".enz"))},
                                 sp.load_paths(toml)["include_dir"], export_kv_pd=True, toml_path=toml,
                                 solver=sp.solver_from_toml(toml, "fast"))
    subprocess.run([sys.executable, "-m", "juice.core.scenario_runner", js, "--toml", toml], capture_output=True, check=True)
    base = js[:-5]
    df = load_column_file(base + ".cs"); df.columns = [c.upper() for c in df.columns]
    return df, load_column_file(base + ".pd"), rr.RunRates.load(base + ".cs"), base


def test_every_computed_species_closes_its_balance(run):
    """Change of a species over the run = time integral of (production - loss) from the rate file, for every species
    the solver computes that rises above 10 ppt (first output time left out: it is the starting state)."""
    df, pd_, rates, _base = run
    t = np.asarray(df.index, dtype=float)[1:]
    M = df["M"].to_numpy(float)[1:]
    dt = np.diff(t)
    computed = [c[2:] for c in pd_.columns if c.startswith("P_")]              # the species the solver integrates
    checked, off = 0, []
    for sp in computed:
        if sp not in df.columns:
            continue
        c = df[sp].to_numpy(float)[1:]
        if np.nanmax(c / M) < 1e-11:
            continue
        net = rates.net_rate(sp)[1:]
        produced = np.asarray(pd_["P_" + sp], dtype=float)[1:]; lost = np.asarray(pd_["D_" + sp], dtype=float)[1:]
        turnover = max(float(np.sum(0.5 * (produced[1:] + produced[:-1]) * dt)), float(np.sum(0.5 * (lost[1:] + lost[:-1]) * dt)))
        integral = float(np.sum(0.5 * (net[1:] + net[:-1]) * dt))
        change = float(c[-1] - c[0])
        checked += 1
        if abs(integral - change) > 0.03 * max(turnover, abs(change), 1.0):
            off.append((sp, integral, change, turnover))
    assert checked > 80, checked
    assert not off, off[:10]


def test_oh_is_in_steady_state(run):
    """OH lives for a fraction of a second: its production and loss from the rate file must agree at every output
    time in the light.  With the viewer's old second calculation the net rate of OH was far from zero."""
    df, _pd, rates, _base = run
    lit = df["HV"].to_numpy(float) > 0 if "HV" in df.columns else np.ones(len(df), bool)
    lit[0] = False
    for sp in ("OH",):                                # HO2 lives for about a minute: it is not in steady state at sunrise
        produced = sum(c * rates.turnover(i) for i, c, is_product in rates.of(sp) if is_product)
        lost = sum(c * rates.turnover(i) for i, c, is_product in rates.of(sp) if not is_product)
        assert np.nanmax(np.abs(produced - lost)[lit] / np.maximum(produced, lost)[lit]) < 1e-2, sp


def test_pd_file_and_rate_file_say_the_same(run):
    df, pd_, rates, _base = run
    species = [sp for sp in ("OH", "HO2", "O3", "NO2", "NO", "HCHO", "HONO", "HNO3", "H2O2", "CO", "CH3O2", "PAN") if "P_" + sp in pd_.columns]
    assert len(species) >= 8, species
    for sp in species:
        produced = sum((c * rates.turnover(i) for i, c, is_product in rates.of(sp) if is_product), np.zeros(len(df)))
        lost = sum((c * rates.turnover(i) for i, c, is_product in rates.of(sp) if not is_product), np.zeros(len(df)))
        for mine, theirs in ((produced, pd_["P_" + sp]), (lost, pd_["D_" + sp])):
            theirs = np.asarray(theirs, dtype=float)
            assert np.nanmax(np.abs(mine - theirs)) <= 1e-5 * max(float(np.nanmax(np.abs(theirs))), 1.0), sp
    oh = df["OH"].to_numpy(float)
    loss = sum(c * rates.turnover(i) for i, c, is_product in rates.of("OH") if not is_product)
    there = oh > 1e5
    assert np.asarray(pd_["kOH"], dtype=float)[there] == pytest.approx((loss / np.where(there, oh, 1.0))[there], rel=1e-4)


def test_the_viewer_shows_the_runs_rates_for_water_dilution_and_o1d(run):
    """The three kinds of reaction the old calculation got wrong, through the engine the tabs use."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from juice.gui import results_viewer as rv
    df, _pd, rates, base = run
    engine = rv.BudgetEngine()
    assert engine.load(base + ".json") is True
    f = 1e9 * 3600.0 / df["M"].to_numpy(float)
    seen = set()
    for r in rates.reactions:
        names = [n for _c, n in r.reactants]
        kind = "dilution" if "DIL" in names else "water" if "H2O" in names else "O1D" if "O1D" in names else ""
        if not kind or kind in seen or not r.products and kind != "dilution":
            continue
        target = next((n for n in names if n in df.columns and n not in ("DIL", "H2O", "M")), None)
        if target is None:
            continue
        _prod, dest = engine.compute(target, df)
        assert dest[r.label] == pytest.approx(rates.turnover(r.index) * f * next(c for c, n in r.reactants if n == target), rel=1e-9)
        seen.add(kind)
    assert seen >= {"dilution", "O1D"}, seen
