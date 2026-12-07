"""Is there a newer JUICE (juice.core.update_check): what the start window tells the user.

The check asks the repository site, never the local copy.  Here the site is replaced: release_at and branch_state
are given answers, so no test touches the network (tests/conftest.py also switches the check of the windows off).
The line must always say one of three things: the check worked and this is the newest release, an update is
available and how to get it, or the check did not work and why (F. Rohrer, 3 Dec 2026)."""
import json

import pytest

from juice import version
from juice.core import update_check as uc


@pytest.fixture()
def site(monkeypatch, tmp_path):
    """A repository site that answers what the test sets: site['release'] (dict or CheckFailed), site['branch']."""
    state = {"release": {"version": version.__version__, "date": version.__date__}, "branch": None, "asked": 0}

    def release_at(repository, timeout=6.0):
        state["asked"] += 1
        if isinstance(state["release"], Exception):
            raise state["release"]
        return dict(state["release"])

    monkeypatch.setattr(uc, "release_at", release_at)
    monkeypatch.setattr(uc, "branch_state", lambda inst, timeout=8.0: state["branch"])
    monkeypatch.setattr(uc, "CACHE", str(tmp_path / "update_check.json"))
    monkeypatch.setenv("JUICE_UPDATE_CHECK", "on")
    return state


def test_the_newest_release_is_installed(site):
    res = uc.check()
    text, level = uc.message(res)
    assert res["state"] == "newest" and level == "ok"
    assert "Checked at github.com/GGkatzelis/JUICE" in text and "is the newest release" in text
    assert f"version {version.__version__} of {version.__date__}" in text


def test_an_update_is_available_and_the_line_says_how_to_get_it(site):
    site["release"] = {"version": "99.0", "date": "2099-01-01"}
    res = uc.check()
    text, level = uc.message(res)
    assert res["state"] == "update" and level == "update"
    assert "An update is available: version 99.0 of 2099-01-01" in text and f"Installed: version {version.__version__}" in text
    assert "CHANGELOG.md" in text and ("git pull" in text or "get it from" in text)


def test_the_check_did_not_work_and_the_line_says_why(site):
    site["release"] = uc.CheckFailed("URLError: no network")
    res = uc.check_cached()
    text, level = uc.message(res)
    assert res["state"] == "failed" and level == "failed"
    assert "did not work: URLError: no network" in text and f"Installed: version {version.__version__}" in text
    assert not uc._load()                                   # a failed check is not kept: the next start asks again


def test_a_copy_that_is_ahead_of_the_release_and_a_branch_that_moved(site):
    site["release"] = {"version": "0.1", "date": "2020-01-01"}
    text, level = uc.message(uc.check())
    assert "is ahead of it" in text and level == "ok"
    site["release"] = {"version": version.__version__, "date": version.__date__}
    site["branch"] = {"name": "dev", "remote": "origin", "newest": "abc1234", "contained": True}
    text, level = uc.message(uc.check())
    assert "follows the branch dev and has its newest state (abc1234)" in text and level == "ok"
    site["branch"] = {"name": "dev", "remote": "origin", "newest": "abc1234", "contained": False}
    text, level = uc.message(uc.check())
    assert "has commits that are not in this copy (newest abc1234)" in text and "git fetch origin" in text and level == "update"


def test_a_copy_of_the_branch_dev_is_ahead_of_the_last_release_and_behind_the_next(site, monkeypatch):
    monkeypatch.setattr(version, "__version__", "1.0.3.dev0")
    site["release"] = {"version": "1.0.2", "date": "2026-12-04"}
    text, level = uc.message(uc.check())
    assert "this copy (version 1.0.3.dev0" in text and "is ahead of it" in text and level == "ok"
    site["release"] = {"version": "1.0.3", "date": "2026-12-20"}
    res = uc.check()
    assert res["state"] == "update" and "An update is available: version 1.0.3 of 2026-12-20" in uc.message(res)[0]


def test_the_result_files_carry_the_version_of_the_code_that_wrote_them():
    from juice.core import scenario_runner as sr
    assert sr._juice_header("case").startswith(f"Calculated by JUICE v{version.__version__}  ")


def test_the_site_is_asked_once_per_interval_and_not_at_all_when_switched_off(site, monkeypatch):
    first = uc.check_cached()
    again = uc.check_cached()
    assert site["asked"] == 1 and again.get("cached") and again["when"] == first["when"]
    uc.check_cached(force=True)                             # "check now"
    assert site["asked"] == 2
    monkeypatch.setenv("JUICE_UPDATE_CHECK", "off")
    off = uc.check_cached()
    text, level = uc.message(off)
    assert off["state"] == "off" and site["asked"] == 2 and level == "off" and "switched off" in text
    uc.check_cached(force=True)                             # asked for by the user: also when switched off
    assert site["asked"] == 3


def test_versions_are_compared_as_numbers_and_the_settings_are_read(tmp_path, monkeypatch):
    assert uc._vtuple("1.0.10") > uc._vtuple("1.0.9") and uc._vtuple("v1.1") > uc._vtuple("1.0.12")
    assert uc._vtuple("1.0") == uc._vtuple("1.0.0") == uc._vtuple("v1.0.0")
    # the number of the branch dev between two releases: after the last release, before the next one
    assert uc._vtuple("1.0.2") < uc._vtuple("1.0.3.dev0") < uc._vtuple("1.0.3.dev1") < uc._vtuple("1.0.3") < uc._vtuple("1.0.4.dev0")
    toml = tmp_path / "settings.toml"
    toml.write_text('[updates]\ncheck = false\nrepository = "https://github.com/someone/JUICE.git"\ninterval_hours = 2\n')
    monkeypatch.setenv("JUICE_UPDATE_CHECK", "on")
    s = uc.settings(str(toml))
    assert s == {"check": False, "repository": "https://github.com/someone/JUICE", "interval_hours": 2.0}
    assert uc._raw_url(s["repository"], "main", "juice/version.py") == "https://raw.githubusercontent.com/someone/JUICE/main/juice/version.py"
    assert uc._raw_url("https://example.org/x/y", "main", "a") == ""


def test_the_start_window_shows_the_line(site):
    """The first window: the answer of the check as one line at the bottom, with 'check now'."""
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtWidgets import QApplication
    from juice.gui import juice_hub
    app = QApplication.instance() or QApplication([])
    hub = juice_hub.Hub("")
    assert "checking for a new version" in hub.update_line.text()
    hub._show_update(uc.check())
    assert "is the newest release" in hub.update_line.text() and "href='check'" in hub.update_line.text()
    site["release"] = {"version": "99.0", "date": "2099-01-01"}
    hub._show_update(uc.check())
    assert "An update is available" in hub.update_line.text() and "href='changelog'" in hub.update_line.text()
    assert f"version {version.__version__} of {version.__date__}" in hub._footer()
    hub.close()
