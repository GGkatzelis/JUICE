"""Run an existing EASY or elog file as it is: the window of core/easy_direct.py.

    python -m juice.gui.easy_run_window [file.easy | file.elog] [--toml FILE]

Pick the file, check the ENZ, the run folder and the solver, press "Prepare and run".  The file goes to the solver
unchanged (see easy_direct.py); the steps of the experiment window (chemistry, injections, chamber) do not apply to
such a run, so this window has none of them and shows what the parser found in the file.
"""
from __future__ import annotations

import os
import sys
import time

from PyQt6.QtCore import QProcess, QProcessEnvironment, QSettings, Qt
from PyQt6.QtWidgets import (QApplication, QCheckBox, QComboBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel, QLineEdit,
                             QListWidget, QMessageBox, QPlainTextEdit, QPushButton, QVBoxLayout, QWidget)

from juice.core import easy_direct as ed
from juice.core import scenario_prep as sp

FILE_FILTER = "EASY or elog file (*.easy *.elog);;All files (*)"


def _info(text: str) -> QLabel:
    lab = QLabel(text); lab.setWordWrap(True); lab.setStyleSheet("color: #666;")
    return lab


DEFAULT_SOLVER = "twostep"
# what a run writes: (key, label).  key = kind of file, '+rates' when the rate tables .kv / .pd are written too
OUTPUT_CHOICES = (
    ("text", "Results only, text  (.cs)"),
    ("h5", "Results only, compact  (.cs.h5)"),
    ("text+rates", "Results and rate tables, text  (.cs, .kv, .pd)"),
    ("h5+rates", "Results and rate tables, compact  (one .cs.h5 that holds cs, kv and pd)"),
    ("both", "Results only, text and compact  (.cs and .cs.h5)"),
    ("both+rates", "Everything: text and compact, results and rate tables"),
)
DEFAULT_OUTPUT = "h5+rates"
LOG_SUFFIX = "_juice.log"        # <run folder>/<name>_juice.log: the lines of the log window, each with its time


class EasyRunWindow(QWidget):
    def __init__(self, path: str = "", toml: str = ""):
        super().__init__()
        from juice.gui import juice_theme as theme
        self.toml = toml or sp.pick_toml([])
        self.settings = QSettings("JUICE", "JUICE")
        self._proc = None
        self._viewers = []
        self.cs_path = ""
        self.setWindowTitle("JUICE — run an EASY or elog file as it is"); self.setWindowIcon(theme.app_icon()); self.resize(980, 760)
        v = QVBoxLayout(self)
        v.addWidget(_info("The file is given to the solver unchanged: nothing is translated into an experiment description and "
                          "written again. Use this for a script of your own, also one that does not follow the SAPHIR "
                          "template. The run is made in the folder of the file, as with EASY: the output appears next to "
                          "the .easy and the ENZ. When you choose another run folder, the file and its ENZ are copied "
                          "into it. The file and its ENZ are never changed, and a folder that holds a FACSIMILE run of "
                          "the same name is never used."))
        g = QGridLayout(); r = 0
        g.addWidget(QLabel("File"), r, 0)
        self.file = QLineEdit(); self.file.setPlaceholderText(".easy or .elog (an .elog holds its include files and needs no include folders)")
        self.file.editingFinished.connect(lambda: self._file_changed(self.file.text()))
        g.addWidget(self.file, r, 1); b = QPushButton("Browse…"); b.clicked.connect(self._pick_file); g.addWidget(b, r, 2); r += 1
        g.addWidget(QLabel("ENZ"), r, 0)
        self.enz = QLineEdit(); self.enz.setPlaceholderText("found from FILES[ENZ] of the file")
        g.addWidget(self.enz, r, 1); b = QPushButton("Browse…"); b.clicked.connect(self._pick_enz); g.addWidget(b, r, 2); r += 1
        self.dirs_label = QLabel("Include folders")
        g.addWidget(self.dirs_label, r, 0, Qt.AlignmentFlag.AlignTop)
        self.dirs = QListWidget(); self.dirs.setMaximumHeight(70)
        self.dirs.setToolTip("Searched for the include files of an .easy, after its own folder and before JUICE's include folder.")
        g.addWidget(self.dirs, r, 1)
        dv = QVBoxLayout(); b = QPushButton("Add…"); b.clicked.connect(self._add_dir); dv.addWidget(b)
        b = QPushButton("Remove"); b.clicked.connect(self._remove_dir); dv.addWidget(b); dv.addStretch()
        g.addLayout(dv, r, 2); r += 1
        g.addWidget(QLabel("Run folder"), r, 0)
        self.out = QLineEdit(); self.out.setToolTip("All results go here. By default the folder of the file (nothing is copied). In another "
                                                    "folder the file and its ENZ are copied first. Not a folder with a FACSIMILE run of the same name.")
        g.addWidget(self.out, r, 1); b = QPushButton("Browse…"); b.clicked.connect(self._pick_out); g.addWidget(b, r, 2); r += 1
        g.addWidget(QLabel("Solver"), r, 0)
        row = QHBoxLayout()
        self.solver = QComboBox()
        for name, p in sp.solver_profiles(self.toml).items():
            self.solver.addItem(str(p.get("label", name)), name)
        # a script that comes here is usually large (GECKO-A): TWOSTEP is the profile that runs it in minutes
        i = self.solver.findData(DEFAULT_SOLVER)
        if i < 0:
            i = self.solver.findData(sp.default_profile(self.toml))
        self.solver.setCurrentIndex(max(0, i))
        row.addWidget(self.solver); row.addStretch()
        g.addLayout(row, r, 1, 1, 2); r += 1
        g.addWidget(QLabel("Cores"), r, 0)
        from juice.gui.cores_box import CoresBox
        self.cores_box = CoresBox(label="", toml=self.toml)             # the one choice of JUICE, as in the start window
        g.addWidget(self.cores_box, r, 1, 1, 2); r += 1
        g.addWidget(QLabel("Result files"), r, 0)
        row = QHBoxLayout()
        self.output = QComboBox()
        for key, label in OUTPUT_CHOICES:
            self.output.addItem(label, key)
        self.output.setCurrentIndex(self.output.findData(DEFAULT_OUTPUT))
        self.output.setToolTip("Results = the concentrations and settings (.cs). Rate tables = rate constant and turnover "
                               "of every reaction (.kv) and production and destruction of every species (.pd).\n"
                               "The compact file <name>.cs.h5 is ONE file that holds the tables cs, kv and pd (HDF5, one "
                               "block per column, numbers with 7 digits): a large run is written and read much faster "
                               "and takes a fraction of the space. The viewer opens either kind.\n"
                               "The comparison with FACSIMILE and programs outside JUICE need the text files.")
        row.addWidget(self.output); row.addStretch()
        g.addLayout(row, r, 1, 1, 2); r += 1
        g.addWidget(QLabel("Also write"), r, 0, Qt.AlignmentFlag.AlignTop)
        col = QVBoxLayout(); col.setSpacing(2)
        self.npz = QCheckBox("the reaction rates in a npz file (Process Analysis, Reactivity and Pathways of the viewer "
                             "need it only when the rate tables are not in a compact file)")
        self.npz.setToolTip("<name>_kinetics.npz (rate constant and turnover of every reaction at every output time) and "
                            "<name>_reactions.csv (the list of the reactions).\n"
                            "With the rate tables in the compact file <name>.cs.h5 the viewer reads the rates from that "
                            "file, one reaction at a time, and the npz file is not needed: the box is then not ticked.\n"
                            "With text files, or without rate tables, the viewer has the rates only from the npz file "
                            "(it does not read the text .kv for them): the box is then ticked.")
        col.addWidget(self.npz)
        self.output.currentIndexChanged.connect(self._output_changed); self._output_changed()
        self.koh = QCheckBox("the OH reactivity as a column of the results (KOH)")
        self.koh.setToolTip("Sum over the reactions of OH of rate constant × the other reactants, at every output time, "
                            "from the same rate constants as the rate files. Needs neither the rate tables nor the npz file.")
        self.koh.setChecked(True); col.addWidget(self.koh)
        self.logbox = QCheckBox("the log of this window as a text file (<name>_juice.log in the run folder)")
        self.logbox.setToolTip("Every line of the log below, with the time at which it came, written while the run goes on: "
                               "the file can be read during the run. A new run of the same file replaces it.")
        self.logbox.setChecked(True); col.addWidget(self.logbox)
        self.local = QCheckBox("write the result files on this computer first, then move them to the run folder "
                               "(used for a run folder on a network drive)")
        self.local.setToolTip("The compact file and the rate tables are written in many small pieces, which takes minutes "
                              "over a network; one copy of the finished file is much faster.\n"
                              "Ticked: for a run folder on a network drive the files are written into the temporary folder "
                              "of this computer and moved at the end, when that disk has the space for them (the log says "
                              "which way was taken and why). A run folder on a disk of this computer is written directly.\n"
                              "Not ticked: always straight into the run folder.")
        self.local.setChecked(True); col.addWidget(self.local)
        g.addLayout(col, r, 1, 1, 2); r += 1
        g.setColumnStretch(1, 1)
        v.addLayout(g)
        self.found = _info(""); v.addWidget(self.found)
        h = QHBoxLayout()
        self.go = QPushButton("Prepare and run"); self.go.setObjectName("primary"); self.go.clicked.connect(self.start)
        self.stop_btn = QPushButton("Stop"); self.stop_btn.clicked.connect(self.stop); self.stop_btn.setEnabled(False)
        self.results_btn = QPushButton("Open results"); self.results_btn.clicked.connect(self.open_results); self.results_btn.setEnabled(False)
        self.cmp_btn = QPushButton("Compare with FACSIMILE"); self.cmp_btn.clicked.connect(self.compare); self.cmp_btn.setEnabled(False)
        self.cmp_btn.setToolTip("This run against the FACSIMILE results (.cs) that lie next to the original file: every setting "
                                "and concentration over the run.")
        self.status = QLabel("")
        for w in (self.go, self.stop_btn, self.results_btn, self.cmp_btn):
            h.addWidget(w)
        h.addWidget(self.status, stretch=1)
        v.addLayout(h)
        # what makes the run another model than EASY's of the same script (names that differ only in case): in red,
        # above the log, because the log scrolls on for the whole run
        self.notice = QLabel(""); self.notice.setWordWrap(True); self.notice.setStyleSheet("color: #b00020;")
        self.notice.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse); self.notice.hide()
        self._case_pairs = 0; self._pmt = []
        self._log_fh = None; self._log_file = ""; self._t_start = 0.0
        v.addWidget(self.notice)
        self.log = QPlainTextEdit(); self.log.setReadOnly(True); self.log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        v.addWidget(self.log, stretch=1)
        for d in self.settings.value("facsimile/include_dirs", [], type=list) or []:   # the folders of the import dialog
            if d and os.path.isdir(d):
                self.dirs.addItem(os.path.normpath(d))
        if path:
            self.file.setText(path); self._file_changed(path)

    # ── the choices ──
    def _output_changed(self, *_):
        """The npz box follows the result files: not needed (not ticked) when a compact file holds the rate tables."""
        self.npz.setChecked(str(self.output.currentData()) not in ("h5+rates", "both+rates"))

    def _start_dir(self) -> str:
        return str(self.settings.value("facsimile/last_dir", "") or sp.load_paths(self.toml).get("easy_root", ""))

    def _pick_file(self):
        p, _ = QFileDialog.getOpenFileName(self, "EASY or elog file", os.path.dirname(self.file.text()) or self._start_dir(), FILE_FILTER)
        if p:
            self.file.setText(p); self._file_changed(p)

    def _pick_enz(self):
        p, _ = QFileDialog.getOpenFileName(self, "ENZ file", os.path.dirname(self.file.text()) or self._start_dir(), "ENZ (*.enz);;All files (*)")
        if p:
            self.enz.setText(os.path.normpath(p))

    def _pick_out(self):
        p = QFileDialog.getExistingDirectory(self, "Run folder", self.out.text() or sp.project_root(sp.load_paths(self.toml)))
        if p:
            self.out.setText(os.path.normpath(p))

    def _add_dir(self):
        p = QFileDialog.getExistingDirectory(self, "Folder with include files", os.path.dirname(self.file.text()) or self._start_dir())
        p = os.path.normpath(p) if p else p
        if p and p not in self.include_dirs():
            self.dirs.addItem(p); self._save_dirs()

    def _remove_dir(self):
        for it in self.dirs.selectedItems():
            self.dirs.takeItem(self.dirs.row(it))
        self._save_dirs()

    def _save_dirs(self):
        self.settings.setValue("facsimile/include_dirs", self.include_dirs())

    def include_dirs(self) -> list:
        return [self.dirs.item(i).text() for i in range(self.dirs.count())]

    def _file_changed(self, p: str):
        p = (p or "").strip().strip('"')
        if p:                                           # one spelling of a path in the whole window: the system's
            p = os.path.normpath(p)
            if self.file.text() != p:
                self.file.setText(p)
        if not p or not os.path.isfile(p):
            self.found.setText("" if not p else f"✖ {p} is not a file"); return
        self.settings.setValue("facsimile/last_dir", os.path.dirname(p))
        elog = p.lower().endswith(".elog")
        self.enz.setText(ed.find_enz(p))
        self.out.setText(ed.default_out_dir(p, self.toml))
        for w in (self.dirs_label, self.dirs):
            w.setEnabled(not elog)
        from juice.core.elog_generator import easy_version
        folder, stem = os.path.dirname(os.path.abspath(p)), os.path.splitext(os.path.basename(p))[0]
        ver = easy_version(folder, stem=stem)
        fac = ed.facsimile_files(folder, stem)
        named = [] if elog else sp.easy_dirs(p)
        ref = self.reference_cs()
        parts = [("an .elog: its include files are inside, no folders are searched" if elog else
                  "an .easy: include files are searched in its folder, "
                  + (f"the {len(named)} folder(s) of EASY_DIR, " if named else "")
                  + "the folders above and JUICE's include folder; a missing one stops the preparation"),
                 ("FACSIMILE results found next to it: 'Compare with FACSIMILE' after the run" if ref else "no FACSIMILE results next to it"),
                 f"EASY {ver} rules (from the .fac/.out next to it)" if ver else "no .fac/.out next to it: EASY 6.00 rules",
                 "ENZ found" if self.enz.text() else "✖ no ENZ found: choose it",
                 (f"a FACSIMILE run of the same name is in the folder of the file ({', '.join(fac)}): the run folder is another one"
                  if fac else "runs in the folder of the file: the output appears next to it")]
        self.found.setText(" · ".join(parts))
        self.results_btn.setEnabled(False); self.cmp_btn.setEnabled(False); self.cs_path = ""

    def reference_cs(self) -> str:
        """The FACSIMILE results of the same stem next to the original file, or ''."""
        p = self.file.text().strip().strip('"')
        ref = os.path.splitext(p)[0] + ".cs"
        return ref if p and os.path.isfile(ref) and ed._is_facsimile_result(ref) else ""

    def compare(self):
        """This run against the FACSIMILE results next to the original (tools/compare_juice_facsimile)."""
        import contextlib, io
        from juice.tools import compare_juice_facsimile as cjf
        from juice.gui.juice_gui import COMPARE_FLOOR, COMPARE_TOL
        ref = self.reference_cs()
        if not (ref and self.cs_path and os.path.isfile(self.cs_path)):
            return
        stem = os.path.splitext(os.path.basename(self.cs_path))[0]
        work = os.path.dirname(self.cs_path)
        report = os.path.join(work, f"{stem}_difference_JUICE_Facsimile.log")
        self.status.setText("comparing …"); QApplication.processEvents()
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                s = cjf.compare(stem, COMPARE_TOL, no_stop=True, floor=COMPARE_FLOOR, juice_dir_override=work,
                                fac_dir_override=os.path.dirname(ref), fac_stem=os.path.splitext(os.path.basename(ref))[0])
        except Exception as e:
            self._say(f"Comparison failed: {e}"); self.status.setText("✖ comparison failed: see the log"); return
        with open(report, "w", encoding="utf-8") as fh:
            fh.write(buf.getvalue())
        self._say(f"JUICE vs FACSIMILE ({os.path.basename(ref)}), ±{COMPARE_TOL * 100:g} % "
                                 f"(concentrations measured against at least {COMPARE_FLOOR:g} molec/cm³):")
        for label, g in (s.get("groups") or {}).items():
            worst = ", ".join(f"{n} {r * 100:.2g} %" for r, n in g["worst"][:3])
            self._say(f"  {label}: {g['n'] - g['n_exceed']}/{g['n']} within  ·  worst {worst}")
        self._say(("✔ the two runs agree" if s.get("ok") else "✖ differences above the tolerance")
                                 + f"  (full report: {os.path.basename(report)})")
        self.status.setText("agrees with FACSIMILE" if s.get("ok") else "differences from FACSIMILE: see the log")

    # ── the log as a file ──
    def log_path(self) -> str:
        """<run folder>/<name>_juice.log, or '' while file or run folder are not chosen."""
        stem = os.path.splitext(os.path.basename(self.file.text().strip().strip('"')))[0]
        out = self.out.text().strip()
        return os.path.join(os.path.normpath(out), stem + LOG_SUFFIX) if stem and out else ""

    def _log_open(self, args: list):
        """Start the log file of a run (box ticked).  Not in a folder with a FACSIMILE run of the same name: the
        preparation refuses that folder, and nothing of JUICE is written there."""
        self._log_close(); self._log_file = ""
        path = self.log_path()
        if not (self.logbox.isChecked() and path):
            return
        folder = os.path.dirname(path)
        if ed.facsimile_files(folder, os.path.basename(path)[:-len(LOG_SUFFIX)]):
            return
        try:
            os.makedirs(folder, exist_ok=True)
            self._log_fh = open(path, "w", encoding="utf-8", buffering=1)      # line by line: readable during the run
        except OSError as e:
            self.log.appendPlainText(f"[window] the log file could not be opened ({e}): the log is in this window only")
            return
        self._log_file = path
        try:
            from juice import version
            what = version.describe(short=True)
        except Exception:
            what = ""
        self._log_fh.write(f"JUICE {what}: run an EASY or elog file as it is\n"
                           f"started {time.strftime('%Y-%m-%d %H:%M:%S')}; the time in front of a line is the time at which "
                           "it reached the window\n"
                           "command: python -u -m juice.core.easy_direct " + " ".join(f'"{a}"' if " " in a else a for a in args) + "\n\n")
        self._say(f"[window] this log is also written to {path}")

    def _log_write(self, line: str):
        if not self._log_file:
            return
        text = time.strftime("%H:%M:%S") + "  " + line + "\n"
        try:
            if self._log_fh is not None:
                self._log_fh.write(text)
            else:                                           # after the run: lines of the comparison
                with open(self._log_file, "a", encoding="utf-8") as fh:
                    fh.write(text)
        except OSError as e:
            gone, self._log_file = self._log_file, ""
            self._log_close()
            self.log.appendPlainText(f"[window] the log file {gone} can no longer be written ({e}): the log goes on in this window only")

    def _log_close(self):
        if self._log_fh is not None:
            try:
                self._log_fh.close()
            except OSError:
                pass
            self._log_fh = None

    def _say(self, line: str):
        """One line into the log window and, with the box ticked, into the log file."""
        self.log.appendPlainText(line)
        self._log_write(line)

    # ── the run ──
    def command(self) -> list:
        """The arguments of `python -m juice.core.easy_direct` for the choices of the window."""
        args = [self.file.text().strip().strip('"'), "--out", self.out.text().strip(), "--toml", self.toml,
                "--solver", self.solver.currentData(), "--run"]
        if self.enz.text().strip():
            args += ["--enz", self.enz.text().strip()]
        if self.dirs.isEnabled():
            for d in self.include_dirs():
                args += ["--include", d]
        fmt, _, rates = str(self.output.currentData()).partition("+")
        args += ["--output", fmt, "--tables" if rates else "--no-tables", "--npz" if self.npz.isChecked() else "--no-npz"]
        if self.koh.isChecked():
            args.append("--koh")
        if not self.local.isChecked():
            args.append("--no-local-write")
        return args

    def start(self):
        p = self.file.text().strip().strip('"')
        if not p or not os.path.isfile(p):
            QMessageBox.warning(self, "JUICE", "Choose the .easy or .elog file first."); return
        if not self.out.text().strip():
            QMessageBox.warning(self, "JUICE", "Choose the run folder."); return
        self.log.clear(); self.cs_path = ""
        self._case_pairs = 0; self._pmt = []; self._show_notice()
        self.results_btn.setEnabled(False); self.cmp_btn.setEnabled(False); self.go.setEnabled(False); self.stop_btn.setEnabled(True)
        self.status.setText("preparing and running …")
        self.cores_box.refresh()                        # what the run will read: the number stored now
        args = self.command()
        self._t_start = time.time()
        self._log_open(args)
        self._proc = QProcess(self)
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8"); env.insert("PYTHONUTF8", "1")
        self._proc.setProcessEnvironment(env)
        self._proc.setWorkingDirectory(sp.HERE)
        self._proc.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self._proc.readyReadStandardOutput.connect(self._on_output)
        self._proc.finished.connect(self._on_finished)
        self._proc.start(sys.executable, ["-u", "-m", "juice.core.easy_direct"] + args)

    def stop(self):
        if self._proc is not None and self._proc.state() != QProcess.ProcessState.NotRunning:
            self._proc.kill()

    def _on_output(self):
        text = bytes(self._proc.readAllStandardOutput()).decode("utf-8", errors="replace")
        for line in text.splitlines():
            if "[idl_parser]   [OK]" in line:               # one line per reaction: tens of thousands for a large file
                continue
            if line.startswith("[scenario_prep] WARNING: P, M, T:"):
                self._pmt.append(line[len("[scenario_prep] WARNING: "):]); self._show_notice()
            elif line.startswith("[scenario_prep] WARNING:") and "keeps these as different species" in line:
                self._case_pairs += 1; self._show_notice()
                if self._case_pairs > 10:                   # a GECKO-A script written with its own codes: thousands
                    if self._case_pairs == 11:
                        self._say("[scenario_prep] WARNING: … more names of this kind: their number is above the log")
                    continue
            self._say(line)
            if line.startswith("[easy_direct] ") and ":" in line and not line.startswith("[easy_direct] solver exit"):
                self.status.setText(line[len("[easy_direct] "):][:160])

    def _show_notice(self):
        parts = list(self._pmt)
        if self._case_pairs:
            parts.append(f"{self._case_pairs} name(s) are written in more than one case (as 'GDK901O' and 'GDK901o'): EASY keeps "
                         "them apart as different species, JUICE makes one species of each group. The run is not the "
                         "model EASY makes from this script.")
        self.notice.setText("⚠ " + "\n⚠ ".join(parts)); self.notice.setVisible(bool(parts))

    def _on_finished(self, code, _status):
        self.go.setEnabled(True); self.stop_btn.setEnabled(False)
        stem = os.path.splitext(os.path.basename(self.file.text().strip().strip('"')))[0]
        cs = ed.result_file(self.out.text().strip(), stem)
        if code == 0 and os.path.isfile(cs):
            self.cs_path = cs
            self.results_btn.setEnabled(True)
            text_cs = not cs.lower().endswith(".h5")       # the comparison reads the text files
            self.cmp_btn.setEnabled(bool(self.reference_cs()) and text_cs)
            if self.reference_cs() and not text_cs:
                self._say("'Compare with FACSIMILE' needs the text files: choose a kind of result files "
                          "with 'text' and run again.")
            self.status.setText(f"done: {cs}")
        elif code == 2:
            self.status.setText("✖ not prepared: see the line 'NOT PREPARED' in the log")
        else:
            self.status.setText(f"✖ the run ended with exit code {code}: see the log")
        if self._log_file:                                  # the file also says how the run ended, and after what time
            m, s = divmod(int(round(time.time() - self._t_start)), 60)
            notes = [] if self.notice.isHidden() else self.notice.text().splitlines()
            for line in notes:                              # the red text above the log
                self._log_write("[window] " + line)
            self._log_write(f"[window] {self.status.text()}  ({m} min {s:02d} s after the start)")
        self._log_close()

    def open_results(self):
        if self.cs_path:
            p = QProcess(self); p.start(sys.executable, ["-m", "juice.gui.results_viewer", self.cs_path, "--toml", self.toml])
            self._viewers.append(p)

    def closeEvent(self, e):
        self.stop()
        self._log_close()
        super().closeEvent(e)


def main(argv=None) -> int:
    argv = list(sys.argv if argv is None else argv)
    from juice.gui import juice_theme as theme
    toml = sp.pick_toml(argv)
    skip = {i + 1 for i, a in enumerate(argv) if a in ("-t", "--toml")}
    files = [a for i, a in enumerate(argv[1:], 1) if i not in skip and not a.startswith("-")]
    theme.taskbar_identity()
    app = QApplication(argv); theme.apply_theme(app)
    w = EasyRunWindow(files[0] if files else "", toml)
    w.show(); theme.force_taskbar_icon(w)
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
