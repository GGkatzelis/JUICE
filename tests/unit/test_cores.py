"""The number of cores a calculation uses: one choice of the user for all of JUICE (juice/core/cores.py), set in the
box "Cores" of the start window and of the run windows, which also says how many cores the computer has."""
import json
import os

import pytest

from juice.core import cores


@pytest.fixture()
def user(tmp_path, monkeypatch):
    """A user without a choice, on a computer with 12 cores (user['cores'] sets another number), with a settings
    file that names no number (user['settings'] sets one)."""
    state = {"cores": 12, "settings": None}
    monkeypatch.setattr(cores, "USER_FILE", str(tmp_path / ".juice" / "settings.json"))
    monkeypatch.setattr(cores, "available", lambda: state["cores"])
    monkeypatch.setattr(cores, "from_settings", lambda toml="": state["settings"])
    return state


def test_the_default_is_four_or_what_the_computer_has(user):
    assert cores.stored() is None and cores.default() == 4 and cores.chosen() == 4
    assert "the default; nothing was chosen" in cores.describe()
    user["cores"] = 2
    assert cores.default() == 2 and cores.chosen() == 2
    user["cores"] = 1
    assert cores.chosen() == 1


def test_the_choice_is_kept_and_never_larger_than_the_computer(user):
    assert cores.choose(6) == 6 and cores.stored() == 6 and cores.chosen() == 6
    with open(cores.USER_FILE, encoding="utf-8") as fh:
        assert json.load(fh) == {"cores": 6}
    assert cores.choose(99) == 12 and cores.stored() == 12             # the largest number that can be chosen
    assert cores.choose("3") == 3
    user["cores"] = 2                                                  # the same user on a smaller computer
    assert cores.stored() == 3 and cores.chosen() == 2 and "stored: 3" in cores.describe()
    user["cores"] = 12
    assert cores.choose(None) == 4 and cores.stored() is None          # forgotten: the default again
    # other entries of the file stay
    with open(cores.USER_FILE, "w", encoding="utf-8") as fh:
        json.dump({"something": "else"}, fh)
    cores.choose(5)
    with open(cores.USER_FILE, encoding="utf-8") as fh:
        assert json.load(fh) == {"something": "else", "cores": 5}


def test_the_order_run_then_user_then_settings_file_then_default(user):
    assert cores.resolve(None, None) == (4, "the default")
    assert cores.resolve(None, "6") == (6, "ode_threads of the settings file")
    assert cores.resolve(None, "auto") == (4, "the default")
    cores.choose(8)
    assert cores.resolve(None, "6") == (8, "chosen in JUICE: Cores")   # the user's choice before the settings file
    assert cores.resolve(2, "6") == (2, "ode_threads of the scenario or the command line")
    assert cores.resolve("1", None)[0] == 1
    user["cores"] = 4
    n, why = cores.resolve(None, None)
    assert n == 4 and why == "chosen in JUICE: Cores: 8, this computer has 4"
    assert cores.resolve(64, None) == (4, "ode_threads of the scenario or the command line: 64, this computer has 4")


def test_the_number_of_the_settings_file_is_read_and_counts_when_nothing_is_chosen(user, tmp_path, monkeypatch):
    monkeypatch.undo()                                                 # the real reader of the settings file
    monkeypatch.setattr(cores, "USER_FILE", str(tmp_path / ".juice" / "settings.json"))
    monkeypatch.setattr(cores, "available", lambda: 12)
    toml = tmp_path / "s.toml"
    toml.write_text('[solver]\node_threads = "6"\n')
    assert cores.from_settings(str(toml)) == 6 and cores.chosen(str(toml)) == 6
    assert "6 of the 12 cores of this computer (ode_threads of the settings file; nothing was chosen)" == cores.describe(str(toml))
    toml.write_text('[solver]\nrtol = "1e-4"\n')
    assert cores.from_settings(str(toml)) is None and cores.chosen(str(toml)) == 4
    assert cores.from_settings(str(tmp_path / "missing.toml")) is None
    assert cores.from_settings("") == 4                                # JUICE's own settings file names 4
    cores.choose(2, str(toml))
    toml.write_text('[solver]\node_threads = "6"\n')
    assert cores.chosen(str(toml)) == 2                                # the user's choice comes first


def test_the_command_shows_and_sets_the_choice(user, capsys):
    assert cores.main([]) == 0 and "4 of the 12 cores of this computer (the default" in capsys.readouterr().out
    assert cores.main(["6"]) == 0 and "6 of the 12 cores of this computer (chosen)" in capsys.readouterr().out
    assert cores.main(["default"]) == 0 and cores.stored() is None
    assert cores.main(["many"]) == 2


def test_the_box_shows_the_choice_and_what_the_computer_has(user, monkeypatch):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from juice.gui.cores_box import CoresBox
    box = CoresBox()
    assert (box.spin.minimum(), box.spin.maximum(), box.value()) == (1, 12, 4)
    assert box.of.text() == "of 12 on this computer  (the default)"
    box.spin.setValue(7)
    assert cores.stored() == 7 and box.of.text() == "of 12 on this computer"
    other = CoresBox(dark=True, label="Cores for a calculation")       # another window: the same number
    assert other.value() == 7
    other.spin.setValue(3)
    box.refresh()                                                      # ... and the first one follows when it comes to the front
    assert box.value() == 3 and cores.stored() == 3
    cores.choose(None); user["settings"] = 6                           # nothing chosen: the number of the settings file
    box.refresh()
    assert box.value() == 6 and box.of.text() == "of 12 on this computer  (from the settings file)"
    cores.choose(3); box.refresh()
    # the start window and the run window carry the box
    from juice.gui import easy_run_window, juice_hub
    from juice.core import update_check as uc
    monkeypatch.setattr(juice_hub.Hub, "check_for_update", lambda self, force=False: None)      # no network here
    hub = juice_hub.Hub("")
    assert hub.cores_box.value() == 3 and hub.cores_box.label.text() == "Cores for a calculation"
    w = easy_run_window.EasyRunWindow()
    assert w.cores_box.value() == 3
    w.cores_box.spin.setValue(5)
    hub.cores_box.refresh()
    assert hub.cores_box.value() == 5


@pytest.mark.slow
def test_a_run_uses_the_number_chosen_and_says_so(tmp_path, monkeypatch):
    """The runner reads the choice of the user itself: a run started from any window or from the command line uses
    it.  A scenario that names ode_threads keeps its own number."""
    from exact_small import prepare, run
    home = tmp_path / "home"
    (home / ".juice").mkdir(parents=True)
    (home / ".juice" / "settings.json").write_text(json.dumps({"cores": 3}))
    monkeypatch.setenv("USERPROFILE", str(home)); monkeypatch.setenv("HOME", str(home))
    want = min(3, cores.available())
    _df, log = run(prepare(tmp_path / "user", "twostep", {"ode_threads_min_reactions": 1, "output_format": "h5"}), with_log=True)
    if want > 1:
        assert f"reaction kernels on {want} cores of {cores.available()} (chosen in JUICE: Cores" in log
        from juice.core import juice_h5
        with juice_h5.H5Run(str(tmp_path / "user" / "exact_small.cs.h5")) as r:
            assert json.loads(r.attrs()["options"])["cores_used"] == want
    _df, log = run(prepare(tmp_path / "own", "twostep", {"ode_threads_min_reactions": 1, "ode_threads": 1}), with_log=True)
    assert "reaction kernels on 1 core (ode_threads of the scenario or the command line)" in log
    _df, log = run(prepare(tmp_path / "small", "twostep"), with_log=True)
    assert "reaction kernels on 1 core (" in log and ("a mechanism of that size would use" in log or want == 1)
