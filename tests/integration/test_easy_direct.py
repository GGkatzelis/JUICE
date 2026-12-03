"""An existing EASY or elog file run as it is (juice.core.easy_direct): the file goes to the solver's preparation
unchanged.  By default it runs in its own folder, as with EASY (the output next to the .easy and the ENZ); in
another run folder it runs from a copy.  The file and its ENZ are never changed, and nothing is written into a
folder that holds a FACSIMILE run of the same name.

Until 1.0.1 the only route for such a file in the windows was "Import a FACSIMILE experiment", which translates the
file into the SAPHIR template and writes a new EASY and ENZ; for a script outside the template the result is another
model (F. Rohrer, 2 Dec 2026)."""
import json
import os
import shutil

import pytest

import exact_small
from juice.core import easy_direct as ed

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCENE = os.path.join(HERE, "validation", "IDL Input", "scene_04")


def _quiet(_line):
    pass


def _own_script(folder):
    """A script that is not in the SAPHIR template: the chemistry in the master file, no include file."""
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "mine.easy"), "w", encoding="latin-1") as fh:
        fh.write(exact_small.EASY)
    with open(os.path.join(folder, "exact_small.enz"), "w", encoding="latin-1") as fh:   # named by FILES[ENZ] or found as the only one
        fh.write(exact_small.enz_text())
    return os.path.join(folder, "mine.easy")


def _snapshot(folder):
    return {f: (os.path.getsize(os.path.join(folder, f)), os.path.getmtime(os.path.join(folder, f))) for f in os.listdir(folder)}


def test_the_file_is_prepared_from_a_copy_and_the_original_folder_stays_as_it_was(tmp_path):
    start = _own_script(str(tmp_path / "original"))
    before = _snapshot(str(tmp_path / "original"))
    res = ed.prepare(start, str(tmp_path / "run"), toml=exact_small.TOML, solver="precise", kv_pd=False, log=_quiet)
    assert _snapshot(str(tmp_path / "original")) == before
    assert res["stem"] == "mine" and os.path.dirname(res["json"]) == str(tmp_path / "run")
    assert open(res["easy"], "rb").read() == open(start, "rb").read()              # the copy is the file, byte for byte
    cfg = json.load(open(res["json"], encoding="utf-8"))
    assert cfg["solver_profile"] == "precise" and cfg["export_kv_pd"] is False
    s = res["summary"]
    assert s["reactions"] == 8 and s["injections"] >= 1 and "precise" in s["solver"]
    assert any("reactions: 8" in line for line in ed.summary_lines(s))
    # the record of what the scenario was built from
    built = cfg["built_from"]
    assert built["start_file"] == start and built["start_file_sha256"] == ed.sha256(start) and built["enz_sha256"]
    assert ed.verify(res["json"]) == []
    with open(start, "a", encoding="latin-1") as fh:
        fh.write("; changed afterwards\n")
    assert any("start_file changed" in w for w in ed.verify(res["json"]))


@pytest.mark.slow
def test_the_run_gives_the_closed_form_answers(tmp_path):
    start = _own_script(str(tmp_path / "original"))
    out = str(tmp_path / "run")
    assert ed.main([start, "--out", out, "--toml", exact_small.TOML, "--solver", "precise", "--no-kvpd", "--run"]) == 0
    from juice.core.column_file_reader import load_column_file
    df = load_column_file(os.path.join(out, "mine.cs")); df.columns = [c.upper() for c in df.columns]
    assert exact_small.worst_deviation(df)[0] < 2e-3
    assert not os.path.exists(str(tmp_path / "original" / "mine.cs"))


def test_an_elog_needs_no_include_folder_and_an_easy_finds_its_own(tmp_path):
    for ext in (".elog", ".enz"):
        shutil.copy(os.path.join(SCENE, "scene_04" + ext), tmp_path / ("scene_04" + ext))
    empty = tmp_path / "no_includes_here"; empty.mkdir()
    (tmp_path / "settings.toml").write_text(f'[paths]\ninclude_dir = "{empty.as_posix()}"\noutput_root = "{(tmp_path / "runs").as_posix()}"\n')
    toml = str(tmp_path / "settings.toml")
    from_elog = ed.prepare(str(tmp_path / "scene_04.elog"), toml=toml, kv_pd=False, log=_quiet)
    assert from_elog["out_dir"] == str(tmp_path) and from_elog["in_place"]         # the default run folder: the file's own
    # the reference scene holds its FACSIMILE run: there the default is the project folder
    assert ed.default_out_dir(os.path.join(SCENE, "scene_04.easy"), toml) == str(tmp_path / "runs" / "scene_04")
    from_easy = ed.prepare(os.path.join(SCENE, "scene_04.easy"), str(tmp_path / "from_easy"), kv_pd=False, log=_quiet)
    assert from_elog["summary"]["reactions"] == from_easy["summary"]["reactions"] > 50
    assert from_elog["summary"]["enz_columns"] == from_easy["summary"]["enz_columns"]
    assert from_easy["summary"]["easy_version"]                                    # from scene_04.fac next to the original
    # an .easy whose include files are nowhere: the preparation stops
    shutil.copy(os.path.join(SCENE, "scene_04.easy"), tmp_path / "scene_04.easy")
    with pytest.raises(FileNotFoundError, match="include file"):
        ed.prepare(str(tmp_path / "scene_04.easy"), str(tmp_path / "alone"), toml=toml, kv_pd=False, log=_quiet)


def test_the_folder_of_the_file_is_the_run_folder_as_with_easy(tmp_path):
    """A scenario folder holds the .easy and the ENZ, and all output appears there (F. Rohrer, 2 Dec 2026: the first
    version refused the folder of the file always).  Nothing is copied and the two input files stay as they are."""
    scenario = tmp_path / "scenario"
    start = _own_script(str(scenario))
    inputs = {f: open(scenario / f, "rb").read() for f in ("mine.easy", "exact_small.enz")}
    assert ed.default_out_dir(start, exact_small.TOML) == str(scenario)
    said = []
    res = ed.prepare(start, toml=exact_small.TOML, solver="precise", kv_pd=False, log=said.append)
    assert res["in_place"] and res["out_dir"] == str(scenario) and res["easy"] == start
    assert res["enz"] == str(scenario / "exact_small.enz") and res["json"] == str(scenario / "mine.json")
    assert any("nothing is copied, the output appears next to it" in line for line in said)
    assert {f: open(scenario / f, "rb").read() for f in inputs} == inputs
    assert sorted(os.listdir(scenario)) == ["exact_small.enz", "mine.easy", "mine.json", "mine_juice.canonical.elog", "mine_juice.elog"]
    assert ed.verify(res["json"]) == []
    # the same scenario as from a copy in another run folder
    copy = ed.prepare(start, str(tmp_path / "run"), toml=exact_small.TOML, solver="precise", kv_pd=False, log=_quiet)
    assert not copy["in_place"] and copy["summary"] == res["summary"]
    # once FACSIMILE has run there, the folder is refused and the default goes to the project folder
    (scenario / "mine.out").write_text("* Facsimile-Output / EASY Ver. 6.00\n")
    assert os.path.dirname(ed.default_out_dir(start, exact_small.TOML)) != str(tmp_path) and ed.default_out_dir(start, exact_small.TOML).endswith("mine")
    with pytest.raises(RuntimeError, match=r"\(the folder of the file\) holds a FACSIMILE run of the same name \(mine.out\)"):
        ed.prepare(start, str(scenario), toml=exact_small.TOML, log=_quiet)


def test_nothing_is_written_over_a_facsimile_run(tmp_path, capsys):
    start = _own_script(str(tmp_path / "original"))
    fac = tmp_path / "facsimile_run"; fac.mkdir()
    (fac / "mine.fac").write_text("* Facsimile-Script / EASY Ver. 6.00\n")
    (fac / "mine.cs").write_text(" * Facsimile-Output / EASY Ver. 6.00\n")
    with pytest.raises(RuntimeError, match="FACSIMILE run of the same name"):
        ed.prepare(start, str(fac), toml=exact_small.TOML, log=_quiet)
    assert (fac / "mine.cs").read_text().startswith(" * Facsimile-Output")
    assert ed.facsimile_files(str(fac), "mine") == ["mine.fac", "mine.cs"] and ed.facsimile_files(str(fac), "other") == []
    with pytest.raises(FileNotFoundError):
        ed.prepare(str(tmp_path / "missing.easy"), str(tmp_path / "x"), log=_quiet)
    os.remove(tmp_path / "original" / "exact_small.enz")
    assert ed.find_enz(start) == ""
    assert ed.main([start, "--out", str(tmp_path / "y"), "--toml", exact_small.TOML]) == 2
    assert "NOT PREPARED: no ENZ file" in capsys.readouterr().out
