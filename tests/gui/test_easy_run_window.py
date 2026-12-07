"""The window that runs an EASY or elog file as it is (gui/easy_run_window.py), opened without a screen, and its
entry points: the Chambers menu and the import dialog, which now says in one sentence when its regenerated files
would differ from the user's (F. Rohrer, 2 Dec 2026)."""
import os
import shutil
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PyQt6.QtCore import QProcess, QSettings
from PyQt6.QtWidgets import QApplication, QLabel, QMessageBox

import exact_small
from juice.gui import easy_run_window as erw
from juice.importers import facsimile_import as fi

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
IDL = os.path.join(HERE, "validation", "IDL Input")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def settings(tmp_path, monkeypatch):
    ini = str(tmp_path / "settings.ini")
    for module in (erw, fi):
        monkeypatch.setattr(module, "QSettings", lambda *_a: QSettings(ini, QSettings.Format.IniFormat))
    return ini


def _script(folder):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "mine.easy"), "w", encoding="latin-1") as fh:
        fh.write(exact_small.EASY)
    with open(os.path.join(folder, "exact_small.enz"), "w", encoding="latin-1") as fh:
        fh.write(exact_small.enz_text())
    return os.path.join(folder, "mine.easy")


def test_choosing_a_file_fills_the_rest(app, settings, tmp_path):
    start = _script(str(tmp_path / "original"))
    w = erw.EasyRunWindow(start, exact_small.TOML)
    assert os.path.samefile(w.enz.text(), tmp_path / "original" / "exact_small.enz")
    assert w.out.text() == str(tmp_path / "original")            # the folder of the file, as with EASY
    assert "runs in the folder of the file" in w.found.text()
    assert "an .easy" in w.found.text() and "ENZ found" in w.found.text() and w.dirs.isEnabled()
    # a reference scene lies next to its FACSIMILE run: the window proposes another run folder and says why
    w.file.setText(os.path.join(IDL, "scene_04", "scene_04.easy")); w._file_changed(w.file.text())
    assert os.path.basename(w.out.text()) == "scene_04" and w.out.text() != os.path.join(IDL, "scene_04")
    assert "a FACSIMILE run of the same name is in the folder of the file (scene_04.fac, scene_04.out, scene_04.cs)" in w.found.text()
    w.file.setText(start); w._file_changed(start)
    assert [w.solver.itemData(i) for i in range(w.solver.count())] == ["fast", "precise", "twostep"]
    # what this window proposes: TWOSTEP, one compact file with the rate tables (the viewer reads the rates from it,
    # so no npz file), the KOH column and the log as a file
    assert w.solver.currentData() == "twostep" and w.output.currentData() == "h5+rates"
    assert not w.npz.isChecked() and w.koh.isChecked() and w.logbox.isChecked()
    for key, needed in (("text", True), ("h5", True), ("text+rates", True), ("both", True), ("both+rates", False), ("h5+rates", False)):
        w.output.setCurrentIndex(w.output.findData(key))
        assert w.npz.isChecked() is needed, key                    # the npz file: only where the viewer needs it
    assert w.local.isChecked() and "--no-local-write" not in w.command()       # local writing: the runner's default
    w.local.setChecked(False)
    assert w.command()[-1] == "--no-local-write"
    w.local.setChecked(True)
    assert w.log_path() == str(tmp_path / "original" / "mine_juice.log")
    assert [w.output.itemData(i) for i in range(w.output.count())] == ["text", "h5", "text+rates", "h5+rates", "both", "both+rates"]
    cmd = w.command()
    assert cmd[cmd.index("--solver") + 1] == "twostep" and cmd[cmd.index("--output") + 1] == "h5"
    assert "--tables" in cmd and "--no-npz" in cmd and "--koh" in cmd
    # every choice apart: the kind of file, the rate tables, the npz file, the KOH column
    w.out.setText(str(tmp_path / "run")); w.solver.setCurrentIndex(w.solver.findData("precise"))
    w.output.setCurrentIndex(w.output.findData("text")); w.npz.setChecked(False); w.koh.setChecked(False)
    cmd = w.command()
    assert cmd[0] == start and cmd[cmd.index("--out") + 1] == str(tmp_path / "run") and "--run" in cmd
    assert cmd[cmd.index("--solver") + 1] == "precise" and "--enz" in cmd
    assert cmd[cmd.index("--output") + 1] == "text" and "--no-tables" in cmd and "--no-npz" in cmd and "--koh" not in cmd
    w.output.setCurrentIndex(w.output.findData("both+rates")); w.npz.setChecked(True); w.koh.setChecked(True)
    cmd = w.command()
    assert cmd[cmd.index("--output") + 1] == "both" and "--tables" in cmd and "--npz" in cmd and "--koh" in cmd
    elog = tmp_path / "x.elog"
    shutil.copy(os.path.join(IDL, "scene_04", "scene_04.elog"), elog)
    w.file.setText(str(elog)); w._file_changed(str(elog))
    assert "an .elog" in w.found.text() and not w.dirs.isEnabled() and "no ENZ found" in w.found.text()
    assert "--include" not in w.command()
    w.close()


@pytest.mark.slow
def test_prepare_and_run_from_the_window(app, settings, tmp_path, monkeypatch):
    started = []
    monkeypatch.setattr(QMessageBox, "warning", staticmethod(lambda *a, **k: started.append(a[2])))
    w = erw.EasyRunWindow("", exact_small.TOML)
    w.start()
    assert started == ["Choose the .easy or .elog file first."]
    start = _script(str(tmp_path / "original"))
    w.file.setText(start); w._file_changed(start)
    w.out.setText(str(tmp_path / "run")); w.npz.setChecked(False)
    w.output.setCurrentIndex(w.output.findData("text")); w.solver.setCurrentIndex(w.solver.findData("fast"))
    w.start()
    assert not w.go.isEnabled() and w.stop_btn.isEnabled()
    limit = time.time() + 300
    while w._proc.state() != QProcess.ProcessState.NotRunning and time.time() < limit:
        app.processEvents(); time.sleep(0.05)
    app.processEvents()
    assert w.results_btn.isEnabled() and w.status.text().startswith("done: "), w.log.toPlainText()[-2000:]
    assert os.path.isfile(tmp_path / "run" / "mine.cs") and not os.path.exists(tmp_path / "original" / "mine.cs")
    log = w.log.toPlainText()
    assert "[easy_direct] reactions: 8" in log and "[idl_parser]   [OK]" not in log
    # the log of the window is in the run folder as a text file: the same lines, each with its time, and the end
    written = (tmp_path / "run" / "mine_juice.log").read_text(encoding="utf-8")
    assert written.startswith("JUICE ") and "command: python -u -m juice.core.easy_direct" in written
    body = [ln[10:] for ln in written.split("\n\n", 1)[1].splitlines()]
    assert [ln for ln in body if not ln.startswith("[window] ")] == [ln for ln in log.splitlines() if not ln.startswith("[window] ")]
    assert "[window] done: " in body[-1] and "s after the start)" in body[-1] and w._log_fh is None
    # a run folder that holds a FACSIMILE run of the same name is refused, with the reason in the log
    fac = tmp_path / "facsimile_run"; fac.mkdir(); (fac / "mine.out").write_text("* Facsimile-Output / EASY Ver. 6.00\n")
    w.out.setText(str(fac)); w.start()
    limit = time.time() + 120
    while w._proc.state() != QProcess.ProcessState.NotRunning and time.time() < limit:
        app.processEvents(); time.sleep(0.05)
    app.processEvents()
    assert w.status.text().startswith("✖ not prepared") and "NOT PREPARED" in w.log.toPlainText()
    assert sorted(os.listdir(fac)) == ["mine.out"]              # no log of JUICE in the folder of a FACSIMILE run
    w.close()


def test_the_chambers_menu_offers_the_route(app, monkeypatch):
    from juice.gui import juice_start as js
    menu = js.StartWindow()
    titles = [c.findChildren(QLabel)[0].text() for c in menu.findChildren(js._Choice)]
    assert "Run an EASY or elog file as it is" in titles and "Import a FACSIMILE experiment" in titles
    launched = []
    monkeypatch.setattr(js, "launch", lambda kind, args=(), toml="": launched.append((kind, list(args))) or True)
    monkeypatch.setattr(js.QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: ("C:/x/mine.easy", "")))
    assert menu._run_easy() is True and launched == [("easy", ["C:/x/mine.easy"])]
    assert js.SCRIPTS["easy"] == "juice.gui.easy_run_window"
    menu.close()


def test_names_that_differ_only_in_case_are_shown_above_the_log(app, settings, tmp_path):
    """A GECKO-A script written with GECKO-A's own codes has thousands of such pairs, and 'p = INPUT(p)' next to
    'P = CONST(1013.)' changes the air density: one red text above the log, not 5000 lines in it."""
    class Out:
        def __init__(self, text): self.text = text
        def readAllStandardOutput(self): return self.text.encode("utf-8")
    w = erw.EasyRunWindow(_script(str(tmp_path / "original")), exact_small.TOML)
    assert w.notice.isHidden()
    pairs = "".join(f"[scenario_prep] WARNING: G{i}A and G{i}a — FACSIMILE keeps these as different species, JUICE as one (G{i}A)\n" for i in range(25))
    w._proc = Out(pairs + "[scenario_prep] WARNING: P, M, T: the script writes 'p' in lower case (defined in 'p = INPUT(p)'). EASY keeps …\n"
                  "[idl_parser] done\n")
    w._on_output()
    assert not w.notice.isHidden() and "25 name(s) are written in more than one case" in w.notice.text()
    assert "P, M, T: the script writes 'p' in lower case" in w.notice.text()
    log = w.log.toPlainText()
    assert log.count("keeps these as different species") == 10 and "more names of this kind" in log and "[idl_parser] done" in log
    w._proc = None
    w.close()


def test_the_log_of_the_window_is_written_as_a_file_while_the_run_goes_on(app, settings, tmp_path):
    """The lines of the log window as <name>_juice.log in the run folder, each with its time, readable during the run
    (asked for to have the proceedings of a run looked at while it goes on; F. Rohrer, 3 Dec 2026)."""
    class Out:
        def __init__(self, text): self.text = text
        def readAllStandardOutput(self): return self.text.encode("utf-8")
    w = erw.EasyRunWindow(_script(str(tmp_path / "original")), exact_small.TOML)
    path = tmp_path / "original" / "mine_juice.log"
    assert w.logbox.isChecked() and w.log_path() == str(path)
    w._log_open(["x.easy", "--out", "a folder"])
    w._proc = Out("[easy_direct] file  : x.easy\n[idl_parser]   [OK] A + B --> C\n[idl_parser] done\n")
    w._on_output()
    during = path.read_text(encoding="utf-8")                   # read while the file is still open for the run
    assert w._log_fh is not None and 'command: python -u -m juice.core.easy_direct x.easy --out "a folder"' in during
    lines = during.split("\n\n", 1)[1].splitlines()
    assert [ln[10:] for ln in lines] == [f"[window] this log is also written to {path}", "[easy_direct] file  : x.easy", "[idl_parser] done"]
    assert all(ln[2] == ":" and ln[5] == ":" and ln[8:10] == "  " for ln in lines)
    assert w.log.toPlainText().splitlines() == [ln[10:] for ln in lines]
    w._proc = None
    w._on_finished(1, None)
    assert w._log_fh is None and "[window] ✖ the run ended with exit code 1" in path.read_text(encoding="utf-8").splitlines()[-1]
    w._say("a line after the run")                              # the comparison with FACSIMILE writes after the run
    assert path.read_text(encoding="utf-8").splitlines()[-1][10:] == "a line after the run"
    # box not ticked: no file; a folder with a FACSIMILE run of the same name: no file either
    other = tmp_path / "other"; w.out.setText(str(other)); w.logbox.setChecked(False)
    w._log_open([]); w._say("only in the window")
    assert not other.exists() and w._log_file == ""
    w.logbox.setChecked(True)
    fac = tmp_path / "facsimile_run"; fac.mkdir(); (fac / "mine.out").write_text("* Facsimile-Output / EASY Ver. 6.00\n")
    w.out.setText(str(fac)); w._log_open([]); w._say("only in the window")
    assert sorted(os.listdir(fac)) == ["mine.out"]
    w.close()


def test_the_experiment_step_has_the_button_next_to_the_import(app, monkeypatch):
    """The route was only in the File menu of the experiment window; the user looked for it where the import is,
    in the row 'Start from' of step 1 (F. Rohrer, 2 Dec 2026)."""
    from PyQt6.QtWidgets import QPushButton
    from juice.gui import juice_gui, juice_start as js
    launched = []
    monkeypatch.setattr(js, "launch", lambda kind, args=(), toml="": launched.append((kind, list(args))) or True)
    w = juice_gui.JuiceWindow("")
    row = [b.text() for b in w.page_start.findChildren(QPushButton)]
    assert row.index("Run an EASY or elog file as it is …") == row.index("Import a FACSIMILE experiment …") + 1
    w.page_start.run_as_is_btn.click()
    assert launched == [("easy", [])]                 # the window of the route, in a process of its own; it asks for the file
    w.close()


def test_the_import_dialog_says_when_its_files_would_differ_and_offers_the_route(app, settings, tmp_path):
    """Until 1.0.1 the report listed every difference between the user's files and the regenerated ones, but no line
    said what they mean, and the only button led on into the experiment window."""
    assert fi.differences("x\n⚠ EASY: last-wins differs for A:T: T=INPUT(T) vs T=CONST(T_IN)\nENZ: column qNO differs (max 3)\nRoof open: …") == 2
    assert fi.differences("my_scene: 2024-08-05\nInjections (3): …") == 0
    project = tmp_path / "project"; project.mkdir()
    # a reference scene in the template: nothing differs, no verdict
    d = fi.ImportDialog(path=os.path.join(IDL, "scene_09", "scene_09.easy"), project_root=str(project),
                        include_dir=os.path.join(IDL, "include files"))
    d.read()
    assert d.differences == 0 and d.verdict.isHidden()
    # a script outside the template: the verdict, and the button that hands the file on unchanged
    start = _script(str(tmp_path / "original"))
    d = fi.ImportDialog(path=start, project_root=str(project), include_dir=os.path.join(IDL, "include files"))
    d.read()
    assert d.differences > 0 and not d.verdict.isHidden()
    assert f"differ from yours in {d.differences} place(s)" in d.verdict.text() and "Run the file as it is" in d.verdict.text()
    assert d.as_is_btn.text() == "Run the file as it is …"
    d.as_is_btn.click()
    assert d.run_as_is == start and d.result() == 0                              # rejected: nothing is imported


@pytest.mark.slow
def test_compare_with_facsimile_after_a_run_of_a_reference_scene(app, settings, tmp_path):
    """The FACSIMILE results next to the original file are found, and after the run the two are set against each
    other; the report goes into the run folder, not next to the original."""
    scene = os.path.join(IDL, "scene_04")
    before = sorted(os.listdir(scene))
    w = erw.EasyRunWindow(os.path.join(scene, "scene_04.elog"), exact_small.TOML)
    assert w.reference_cs() == os.path.join(scene, "scene_04.cs") and "FACSIMILE results found" in w.found.text()
    assert not w.cmp_btn.isEnabled()
    w.out.setText(str(tmp_path / "run")); w.npz.setChecked(False)
    w.output.setCurrentIndex(w.output.findData("text")); w.solver.setCurrentIndex(w.solver.findData("fast"))
    w.start()
    limit = time.time() + 400
    while w._proc.state() != QProcess.ProcessState.NotRunning and time.time() < limit:
        app.processEvents(); time.sleep(0.05)
    app.processEvents()
    assert w.status.text().startswith("done: ") and w.cmp_btn.isEnabled(), w.log.toPlainText()[-2000:]
    w.compare()
    log = w.log.toPlainText()
    assert "JUICE vs FACSIMILE (scene_04.cs)" in log and ("the two runs agree" in log or "differences above the tolerance" in log)
    assert os.path.isfile(tmp_path / "run" / "scene_04_difference_JUICE_Facsimile.log")
    assert sorted(os.listdir(scene)) == before                                   # nothing written next to the original
    own = erw.EasyRunWindow("", exact_small.TOML)
    assert own.reference_cs() == ""
    w.close(); own.close()


def test_paths_are_written_in_one_way(app, settings, tmp_path, monkeypatch):
    """A path reads the same wherever it stands: with the separators of the system.  Qt's file dialogs return '/',
    os.path writes the system's; before, one window showed both (F. Rohrer, 3 Dec 2026)."""
    from PyQt6.QtWidgets import QFileDialog
    from juice.gui import juice_theme as theme
    start = _script(str(tmp_path / "original"))
    w = erw.EasyRunWindow(start.replace(os.sep, "/"), exact_small.TOML)          # as a file dialog of Qt gives it
    assert w.file.text() == os.path.normpath(start) and w.command()[0] == os.path.normpath(start)
    w.close()
    # every file dialog of JUICE: the four static functions are wrapped once by the theme
    slashed = str(tmp_path / "original" / "mine.easy").replace(os.sep, "/")
    monkeypatch.setattr(theme, "_NATIVE_DIALOGS", False)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (slashed, "")))
    monkeypatch.setattr(QFileDialog, "getOpenFileNames", staticmethod(lambda *a, **k: ([slashed, slashed], "")))
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: ("", "")))
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: os.path.dirname(slashed)))
    theme.native_file_dialogs()
    assert QFileDialog.getOpenFileName(None, "x")[0] == os.path.normpath(slashed)
    assert QFileDialog.getOpenFileNames(None, "x")[0] == [os.path.normpath(slashed)] * 2
    assert QFileDialog.getSaveFileName(None, "x") == ("", "")                     # a cancelled dialog stays empty
    assert QFileDialog.getExistingDirectory(None, "x") == os.path.normpath(os.path.dirname(slashed))


def test_the_loading_windows_name_the_version(app):
    """Right of the name JUICE, in brackets: the version and its date; a checkout that is ahead of the release says
    what it is in a small line below (the box of the viewer)."""
    from juice import version
    from juice.gui.loading_box import LoadingBox
    which = f"(version {version.__version__} of {version.__date__})"
    box = LoadingBox.start("opening results")
    assert which in box.title_label.text() and box.title_label.text().index("JUICE") < box.title_label.text().index(which)
    assert version.describe().startswith(f"version {version.__version__} of {version.__date__}")
    box.close()
    from juice.gui.juice_loading import LoadingWindow                     # the card "Opening the ... window"
    assert LoadingWindow.version_text() == which
