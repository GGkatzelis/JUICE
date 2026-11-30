"""Particles of the gas-particle-wall partitioning: the condensation sink, the size-distribution file, the EASY lines
of a GECKO-A run, and the wall terms scaled to the chamber."""
import os

import numpy as np
import pytest

import juice
from juice.core import particles as pt
from juice.core.experiment_spec import enz_columns, partitioning_lines, render_easy, validate


def test_condensation_sink_values():
    assert pt.condensation_sink(160, 1800) == pytest.approx(4.33e-3, rel=0.01)      # the SAPHIR seed of the include
    assert pt.condensation_sink(100, 1e4) == pytest.approx(1.10e-2, rel=0.01)
    assert pt.condensation_sink(100, 0) == 0.0
    # continuum limit (large particles, Kn -> 0): beta -> 1
    assert pt.fuchs_sutugin(np.array([1e-3]))[0] == pytest.approx(1.0, abs=1e-3)


def test_size_distribution_file(tmp_path):
    f = tmp_path / "smps.csv"
    f.write_text("# made up\ntime;Dp_50 nm;Dp_100 nm;Dp_200 nm;flag\n09:00;2000;10000;2000;ok\n12:00;20000;100000;20000;ok\n")
    sd = pt.read_size_distribution(str(f), "2024-07-09")
    assert list(sd.d_nm) == [50, 100, 200]
    assert any("ignored" in n for n in sd.notes)                                     # the flag column
    w = pt._dlogdp(sd.d_nm)
    assert sd.n_cm3[0] == pytest.approx(np.array([2000, 10000, 2000]) * w)         # dN/dlogDp -> per bin
    cs = sd.cs()
    assert cs[1] == pytest.approx(10 * cs[0])
    grid = sd.times_s[0] + np.array([-600.0, 0.0, 5400.0, 10800.0, 12000.0])
    on = pt.cs_on_grid(str(f), "2024-07-09", grid)
    assert on[0] == pytest.approx(cs[0]) and on[-1] == pytest.approx(cs[1])        # held beyond the table
    assert on[2] == pytest.approx((cs[0] + cs[1]) / 2)


def _gecko(**kw):
    exp = juice.new_experiment("prt", kw.pop("chamber", "SAPHIR"))
    exp.base_mechanism = "GECKOA_ethanol"
    c = exp.conditions
    c.date, c.start, c.end = "2024-07-09", "09:00", "10:00"
    for k, v in kw.items():
        setattr(exp, k, v)
    return exp


def test_default_is_no_particles():
    exp = _gecko()
    assert exp.particles == "none"
    assert "KCOND = CONST(0.0000E+00)" in "\n".join(partitioning_lines(exp))
    assert "KCOND = CONST(0.0000E+00)" in render_easy(exp)


def test_one_size_and_file_lines(tmp_path):
    exp = _gecko(particles="mono", particle_d_nm=100.0, particle_n_cm3=1e4)
    cs = pt.condensation_sink(100, 1e4, exp.conditions.temperature_K)
    assert f"KCOND = CONST({cs:.4E})" in "\n".join(partitioning_lines(exp))
    f = tmp_path / "smps.csv"
    f.write_text("time,100\n09:00,30000\n10:00,30000\n")
    exp = _gecko(particles="file", particle_file=str(f))
    text = "\n".join(partitioning_lines(exp))
    assert "CS_in = input(CS)" in text and "KCOND = CONST(CS_in)" in text
    _grid, cols, _notes = enz_columns(exp)
    assert np.allclose(cols["CS"], pt.condensation_sink(100, 30000 * pt._dlogdp(np.array([100.0]))[0], exp.conditions.temperature_K))


def test_missing_file_is_an_error():
    exp = _gecko(particles="file", particle_file="no_such_file.csv")
    assert any(lvl == "error" and "size-distribution file" in m for lvl, m in validate(exp))


def test_walls_scale_with_the_chamber():
    assert not any(l.startswith(("KFWALL", "CW_SCALE")) for l in partitioning_lines(_gecko()))      # SAPHIR: as written
    lines = partitioning_lines(_gecko(chamber="CHARME"))
    s = (22.0 / 9.2) / (320.0 / 276.0)
    assert f"KFWALL = CONST({1e-3 * s:.4E})" in lines and f"CW_SCALE = CONST({s:.4g})" in lines
    exp = _gecko(chamber="AIDA")                                                                      # wall area unknown
    assert not any(l.startswith("KFWALL") for l in partitioning_lines(exp))
    assert any(lvl == "info" and "wall area" in m for lvl, m in validate(exp))


def test_mcm_runs_unchanged():
    exp = juice.new_experiment("prt", "SAPHIR")
    exp.precursors = ["C5H8"]
    exp.particles = "mono"
    assert "KCOND" not in render_easy(exp)


def test_particles_survive_a_script(tmp_path):
    exp = _gecko(particles="mono", particle_d_nm=150.0, particle_n_cm3=5e3)
    path = juice.write_script(exp, str(tmp_path / "prt_run.py"))
    back = juice.build_from_script(path)
    assert (back.particles, back.particle_d_nm, back.particle_n_cm3) == ("mono", 150.0, 5e3)


# ── the upper limit of the wall capacity (30 Nov 2026) ───────────────────────────────────────────────────────────

_TWO = [("LOWV", 150.0, 5, 3, 0, "1.0e+02", "SVOC"), ("HIGHV", 100.0, 5, 1, 0, "1.0e+06", "SVOC")]


def test_wall_capacity_by_hand():
    from juice.importers.make_soa_condensation import wall_capacity
    assert wall_capacity(0.01) == pytest.approx(16 / 3)                       # the plateau below C* = 1
    assert wall_capacity(1e6) == pytest.approx(16 / 3 * 1e6 ** 0.6)           # 21 232 µg m-3: no limit
    assert wall_capacity(1e6, 1e4) == pytest.approx(16 / 3 * 1e4 ** 0.6)      # 1 340 µg m-3: held at the limit
    assert wall_capacity(1e2, 1e4) == wall_capacity(1e2)                      # below the limit nothing changes
    assert wall_capacity(1e6, 0) == wall_capacity(1e6)


def test_the_include_is_unchanged_without_a_limit_and_capped_with_one(tmp_path):
    """Until 30 Nov 2026 the C*^0.6 rise of the wall capacity had no upper limit (Krechmer's cap is at 1e4 µg m-3),
    which took volatile compounds to the wall.  The limit is optional: without it the file is what it was."""
    from juice.importers.make_soa_condensation import emit_soa
    a, b, c = (str(tmp_path / n) for n in ("default.inc", "zero.inc", "cap.inc"))
    emit_soa(_TWO, a, seed=()); emit_soa(_TWO, b, seed=(), cw_cap=0.0); emit_soa(_TWO, c, seed=(), cw_cap=1e4)
    assert open(a, "rb").read() == open(b, "rb").read() and "CW_CAP_CSTAR" not in open(a).read()
    plain, capped = pt.read_soa_include(a), pt.read_soa_include(c)
    assert plain["CW_CAP"] == 0.0 and capped["CW_CAP"] == 1e4
    cw = {n: w for n, _c, w in plain["species"]}; cwc = {n: w for n, _c, w in capped["species"]}
    assert cw["HIGHV"] == pytest.approx(21232.4, rel=1e-3) and cwc["HIGHV"] == pytest.approx(1339.7, rel=1e-3)
    assert cw["LOWV"] == cwc["LOWV"] == pytest.approx(16 / 3 * 100 ** 0.6, rel=1e-3)
    # the lines that state the limit for a file written without it (a GECKO-A base)
    assert pt.capped_wall_lines(a, 1e4) == ["k[WALL_HIGHV-->HIGHV]=CONST(KFWALL*1.0e+06/(1340*CW_SCALE))"]
    assert pt.capped_wall_lines(a, 0) == [] and pt.capped_wall_lines(a, 1e7) == [] and pt.capped_wall_lines("", 1e4) == []
    g = str(tmp_path / "gecko.inc")
    emit_soa(_TWO, g, seed=(), cw_mode="gecko")                               # GECKO-A's own wall: no C*^0.6 to limit
    assert pt.capped_wall_lines(g, 1e4) == []


def test_a_gecko_base_states_the_limit_in_the_easy_file(tmp_path):
    assert not any("held constant" in l for l in partitioning_lines(_gecko()))            # off by default
    soa = pt.read_soa_include(__import__("juice.chemistry.mechanism_registry", fromlist=["x"]).base("GECKOA_ethanol").path("soa"))
    cap = sorted(c for _n, c, _w in soa["species"])[len(soa["species"]) // 2]             # half of the species lie above
    above = [n for n, c, _w in soa["species"] if c > cap]
    lines = partitioning_lines(_gecko(partition_cw_cap=cap))
    stated = [l for l in lines if l.startswith("k[WALL_")]
    assert above and len(stated) == len(above) and any(f"{len(above)} species" in l for l in lines)
    assert all(l in render_easy(_gecko(partition_cw_cap=cap)) for l in stated)
    path = juice.write_script(_gecko(partition_cw_cap=1e4), str(tmp_path / "cap_run.py"))
    assert juice.build_from_script(path).partition_cw_cap == 1e4
