"""Run option local_write: the result files are written into a folder on this computer first and moved to the run
folder at the end (for a run folder on a network drive: many small writes over the network take minutes, one copy of
the finished file does not).  The files are the same either way."""
import json
import os

import numpy as np
import pytest

from exact_small import prepare, run
from juice.core import scenario_runner as sr


def _runner(tmp_path, **options):
    """A runner on a scenario file that holds only the options (nothing is solved here)."""
    folder = tmp_path / "run"; folder.mkdir(exist_ok=True)
    js = folder / "case.json"
    js.write_text(json.dumps({"folder": str(folder), **options}))
    r = sr.ScenarioRunner(str(js))
    r._toml_path = str(tmp_path / "no_settings.toml")              # no settings file: the options above only
    return r, folder


def test_where_the_files_go(tmp_path, monkeypatch, capsys):
    local = tmp_path / "local"
    # auto: a run folder on a disk of this computer is written directly
    monkeypatch.setattr(sr, "_is_network_path", lambda p: False)
    r, folder = _runner(tmp_path, local_write_dir=str(local))
    r._stage_begin(100, 50, True, True)
    assert r._outdir() == str(folder) and "[OUTPUT]" not in capsys.readouterr().out
    # auto: a run folder on a network drive goes through the local folder
    monkeypatch.setattr(sr, "_is_network_path", lambda p: os.path.normcase(str(p)) == os.path.normcase(str(folder)))
    r._stage_begin(100, 50, True, True)
    stage = r._outdir()
    assert os.path.dirname(stage) == str(local) and os.path.basename(stage).startswith("juice_case_") and os.path.isdir(stage)
    assert "written on this computer first" in capsys.readouterr().out
    r._stage_abandon()
    assert not os.path.isdir(stage)
    # false: straight into the run folder also there;  true: the local folder also for a local run folder
    r, folder = _runner(tmp_path, local_write=False, local_write_dir=str(local))
    r._stage_begin(100, 50, True, True)
    assert r._outdir() == str(folder)
    monkeypatch.setattr(sr, "_is_network_path", lambda p: False)
    r, folder = _runner(tmp_path, local_write=True, local_write_dir=str(local))
    r._stage_begin(100, 50, True, True)
    assert os.path.dirname(r._outdir()) == str(local)
    r._stage_abandon()


def test_without_the_space_the_files_are_written_directly_and_the_log_says_so(tmp_path, monkeypatch, capsys):
    import shutil
    monkeypatch.setattr(sr, "_is_network_path", lambda p: "run" in os.path.basename(str(p)))
    usage = type("U", (), {"free": 1.5e9})()
    monkeypatch.setattr(shutil, "disk_usage", lambda p: usage)
    r, folder = _runner(tmp_path, local_write_dir=str(tmp_path / "local"), output_format="h5")
    r.mechanism = type("M", (), {"reactions": [0] * 129061})()
    r.solver = type("S", (), {"species": [0] * 22303})()
    need = r._output_bytes(620, 22762, True, True)
    assert 1.3e9 < need < 1.6e9                    # compact file 0.8 GB + npz 0.64 GB at most (the nonanal run: 0.84 + 0.32)
    r._stage_begin(620, 22762, True, True)
    out = capsys.readouterr().out
    assert r._outdir() == str(folder) and "written straight into the run folder" in out and "1.5 GB free" in out
    # the text files of the same run are 2.9 GB
    r.cfg["output_format"] = "cs"
    assert 3.3e9 < r._output_bytes(620, 22762, True, True) < 3.6e9
    # a local folder that is itself on a network drive is not used
    monkeypatch.setattr(sr, "_is_network_path", lambda p: True)
    r._stage_begin(620, 22762, False, False)
    assert r._outdir() == str(folder) and "is on a" in capsys.readouterr().out


def test_a_move_that_fails_keeps_the_complete_files_and_names_the_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(sr, "_is_network_path", lambda p: False)
    r, folder = _runner(tmp_path, local_write=True, local_write_dir=str(tmp_path / "local"))
    r._stage_begin(10, 5, False, False)
    stage = r._outdir()
    open(os.path.join(stage, "case.cs"), "w").write("results")
    blocked = tmp_path / "gone"; blocked.write_text("a file where the run folder should be")
    r.root = str(blocked)
    with pytest.raises(RuntimeError, match="could not be moved to the run folder") as e:
        r._stage_finish(os.path.join(stage, "case.cs"))
    assert stage in str(e.value) and open(os.path.join(stage, "case.cs")).read() == "results"
    r._stage_abandon()                                             # the complete files are not thrown away
    assert os.path.isfile(os.path.join(stage, "case.cs"))


def test_network_paths():
    assert sr._is_network_path("\\\\server\\share\\run") and sr._is_network_path("//server/share/run")
    assert not sr._is_network_path(os.getcwd()) or os.name == "nt"          # a local working folder (Windows: by its drive)


@pytest.mark.slow
def test_the_files_are_the_same_whichever_way_they_were_written(tmp_path):
    direct = prepare(tmp_path / "direct", "fast", {"local_write": False, "output_format": "both", "rate_npz": True}, rates=True)
    df_a, log_a = run(direct, with_log=True)
    local = tmp_path / "local"
    moved = prepare(tmp_path / "moved", "fast", {"local_write": True, "local_write_dir": str(local), "output_format": "both", "rate_npz": True}, rates=True)
    df_b, log_b = run(moved, with_log=True)
    assert "[OUTPUT]" not in log_a
    assert "written on this computer first" in log_b and "[OUTPUT] moved:" in log_b and "exact_small.cs.h5:" in log_b
    assert os.listdir(local) == []                                 # the local folder of the run is gone
    a, b = direct[:-5], moved[:-5]
    assert not [f for f in os.listdir(os.path.dirname(b)) if f.endswith(".part")]
    for ext in (".cs", ".kv", ".pd", "_reactions.csv"):
        ta, tb = open(a + ext, "rb").read().splitlines()[1:], open(b + ext, "rb").read().splitlines()[1:]
        assert ta == tb and len(ta) > 3, ext                       # byte for byte after the line with the date
    with np.load(a + "_kinetics.npz") as za, np.load(b + "_kinetics.npz") as zb:
        assert all(np.array_equal(za[k], zb[k]) for k in za.files)
    from juice.core import juice_h5 as h5
    for group in ("cs", "kv", "pd"):
        fa, fb = h5.load_frame(a + ".cs.h5", group), h5.load_frame(b + ".cs.h5", group)
        assert list(fa.columns) == list(fb.columns) and np.array_equal(fa.values, fb.values, equal_nan=True), group
    # the times of the files are those of their writing, so the rate files still belong to the results
    from juice.core import run_rates as rr
    assert len(rr.RunRates.load(b + ".cs").reactions) == len(rr.RunRates.load(a + ".cs").reactions)
    assert os.path.getmtime(b + "_kinetics.npz") >= os.path.getmtime(b + ".cs") - 5.0
