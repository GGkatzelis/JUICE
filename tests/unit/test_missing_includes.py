"""A missing include file stops the preparation (it used to run a fragment of the mechanism and report success), and a
study rebuilds a chemistry folder that a failed rebuild left empty behind its marker."""
import json
import os
import shutil

import pytest

import juice
from juice.core import scenario_prep as sp
from juice.core import study


def _exp(name="inc"):
    e = juice.new_experiment(name, chamber="SAPHIR")
    c = e.conditions
    c.source, c.date, c.start, c.end = "manual", "2024-07-09", "08:00", "08:30"
    c.temperature_mode, c.j_source, c.roof_open = "const", "clear_sky", [("08:10", "08:30")]
    e.precursors = ["C2H5OH"]
    e.injections = [juice.Injection(name="ethanol", products="C2H5OH", total_ppb="10", start="08:10")]
    return e


def test_missing_include_stops_the_preparation(tmp_path):
    e = _exp()
    files = juice.write(e, str(tmp_path))
    easy = files["easy"]
    text = open(easy, encoding="latin-1").read()
    open(easy, "w", encoding="latin-1").write(text.replace("#include saphir.walldep.incl", "#include no_such_file.incl"))
    with pytest.raises(FileNotFoundError, match="no_such_file.incl"):
        sp.prepare_scenario(files, sp.load_paths("")["include_dir"], export_kv_pd=False)
    open(easy, "w", encoding="latin-1").write(text)                     # the original prepares
    assert os.path.isfile(sp.prepare_scenario(files, sp.load_paths("")["include_dir"], export_kv_pd=False))


def test_study_rebuilds_an_empty_chemistry_folder(tmp_path):
    e = _exp("base")
    st = study.Study(name="s", folder=str(tmp_path / "study"))
    out = os.path.join(st.folder, "chemistry", e.name)
    os.makedirs(os.path.join(out, "chemistry"))
    json.dump({"mechanism_stem": "gone", "mech_incl_suffix": ".incl", "use_anorg": False, "extra_includes": [],
               "addons": []}, open(os.path.join(out, "chemistry.json"), "w"))          # a marker with nothing behind it
    chem, fields = study._chemistry_for(st, str(tmp_path / "base.experiment.json"), e)
    assert fields["mechanism_stem"] != "gone" and os.path.isfile(os.path.join(chem, fields["mechanism_stem"] + ".mech"))
    chem2, fields2 = study._chemistry_for(st, str(tmp_path / "base.experiment.json"), e)  # complete now: reused
    assert fields2 == fields


def test_the_project_folder_is_created_and_never_the_reference_scenes(tmp_path, monkeypatch):
    """Until 1.0 the windows wrote new experiments into validation/IDL Input when runs/ did not exist, which is the
    case after a fresh clone (F. Rohrer's remark 3 on v1.0)."""
    import os
    from juice.core import scenario_prep as sp
    wanted = tmp_path / "not there yet" / "runs"
    assert sp.project_root({"output_root": str(wanted), "easy_root": str(tmp_path / "scenes")}) == str(wanted)
    assert wanted.is_dir() and not (tmp_path / "scenes").exists()
    blocked = tmp_path / "a file"
    blocked.write_text("")
    monkeypatch.setattr(os.path, "expanduser", lambda p: str(tmp_path / "home") + p[1:])
    assert sp.project_root({"output_root": str(blocked / "runs")}) == str(tmp_path / "home" / "JUICE runs")
    assert (tmp_path / "home" / "JUICE runs").is_dir()


def test_a_network_drive_that_does_not_answer_is_not_waited_for(monkeypatch, capsys):
    """The SAPHIR archive drive, mapped but unreachable, made os.path.isdir wait for minutes: the experiment window
    froze when an experiment was loaded, and so did every test that opens it (2 Dec 2026)."""
    import os
    import time
    from juice.core import reachable
    reachable._silent.clear()
    asked = []

    def slow_isdir(path):
        asked.append(path)
        if path.startswith("Q:"):
            time.sleep(5.0)
        return path.endswith("there")
    monkeypatch.setattr(os.path, "isdir", slow_isdir)
    t0 = time.monotonic()
    assert reachable.isdir(r"Q:\archive\2024\07\09", timeout=0.2) is False
    assert time.monotonic() - t0 < 2.0 and "Q: does not answer" in capsys.readouterr().out
    assert reachable.isdir(r"Q:\archive\there", timeout=0.2) is False and len(asked) == 1      # not asked again for a while
    assert reachable.silent_drives() == ("Q:",)
    assert reachable.isdir(r"C:\somewhere\there") is True and reachable.isdir(r"C:\somewhere\else") is False
    assert reachable.isdir("") is False
    assert reachable.isdir(r"Q:\archive\there", timeout=0.2, remember=0.0) is False and len(asked) == 4   # asked again
    reachable._silent.clear()
