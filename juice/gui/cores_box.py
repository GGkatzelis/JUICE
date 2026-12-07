"""The box "Cores": how many cores a calculation uses (juice.core.cores), with the number this computer has.

One choice for all of JUICE, stored per user: the start window and the run windows show the same box, and a change
in one is what the others show the next time they come to the front.  The runner reads the stored number itself, so
a run started from any window, or from the command line, uses it.
"""
from __future__ import annotations

from PyQt6.QtCore import QEvent
from PyQt6.QtWidgets import QHBoxLayout, QLabel, QSpinBox, QWidget

from juice.core import cores

TOOLTIP = ("How many cores of this computer a calculation uses. One choice for all of JUICE, kept for the next start; "
           "every window shows the same number.\n"
           "Used by the reaction terms of a run with at least 20 000 reactions (a smaller mechanism is faster on one "
           "core, and runs on one). The results do not depend on the number.\n"
           "Without a choice: ode_threads of the settings file, else {default} (4, or all cores of a computer with "
           "fewer). A scenario file or a command line "
           "that names ode_threads itself keeps its own number; the log of the run says which number was used and why.\n"
           "Not this number: how many runs of a study are made side by side (box 'Parallel runs' of the study window).")


class CoresBox(QWidget):
    """'Cores  [4]  of 12 on this computer'.  `dark`: for the start window (light text on its dark background)."""

    def __init__(self, parent=None, dark: bool = False, label: str = "Cores", toml: str = ""):
        super().__init__(parent)
        self.toml = toml                    # the settings file of the window: its ode_threads counts when nothing is chosen
        h = QHBoxLayout(self); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(6)
        self.have = cores.available()
        self.label = QLabel(label) if label else None
        self.spin = QSpinBox(); self.spin.setRange(1, self.have); self.spin.setValue(cores.chosen(self.toml))
        self.spin.setFixedWidth(56)
        self.of = QLabel("")
        for w in (self.label, self.spin, self.of):
            if w is not None:
                h.addWidget(w)
        h.addStretch()
        self.setToolTip(TOOLTIP.format(default=cores.default()))
        if dark:
            for w in (self.label, self.of):
                if w is not None:
                    w.setStyleSheet("color: #9db4c8; background: transparent; font-size: 9pt;")
            self.spin.setStyleSheet("QSpinBox { color: #ffffff; background: #17486f; border: 1px solid #2a6da0; "
                                    "border-radius: 3px; padding: 1px 3px; font-size: 9pt; }")
        self._say()
        self.spin.valueChanged.connect(self._changed)
        self._watched = None

    def value(self) -> int:
        return int(self.spin.value())

    def _say(self):
        note = ("" if cores.stored() is not None else
                "  (from the settings file)" if cores.from_settings(self.toml) is not None else "  (the default)")
        self.of.setText(f"of {self.have} on this computer{note}")

    def _changed(self, n: int):
        cores.choose(n, self.toml)
        self._say()

    def refresh(self):
        """Show the stored choice (another window may have changed it)."""
        n = cores.chosen(self.toml)
        if n != self.spin.value():
            self.spin.blockSignals(True); self.spin.setValue(n); self.spin.blockSignals(False)
        self._say()

    # the window this box sits in comes to the front: show what is stored now
    def showEvent(self, e):
        super().showEvent(e)
        win = self.window()
        if win is not None and win is not self._watched:
            win.installEventFilter(self); self._watched = win
        self.refresh()

    def eventFilter(self, obj, e):
        if e.type() == QEvent.Type.WindowActivate:
            self.refresh()
        return False
