"""
juice_theme.py — one look for every JUICE window (step window, results viewer).

    from juice_theme import apply_theme, app_icon
    app = QApplication(argv); apply_theme(app)     # Fusion style, white palette, QSS, font, icon

Forced light theme: the operating system's dark mode never reaches a widget, every text is
dark on white, the accent is the JUICE purple.  The taskbar identity (AppUserModelID) is
set by `taskbar_identity()` before the QApplication exists.
"""
from __future__ import annotations
from juice._root import ROOT as _JUICE_ROOT

import os
import sys

from PyQt6.QtCore import QObject, QEvent
from PyQt6.QtGui import QColor, QFont, QIcon, QPalette, QPixmap
from PyQt6.QtWidgets import QComboBox

HERE = _JUICE_ROOT
LOGO = os.path.join(HERE, "JUICE Logo.png")
ICON = os.path.join(HERE, "JUICE.ico")          # multi-size icon: Windows takes the taskbar image from here
ACCENT, ACCENT_DARK, ACCENT_SOFT = "#6b3e85", "#4a3e85", "#efe6f7"
CHECK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "checkmark.png").replace("\\", "/")   # QSS wants '/'

QSS = f"""
QWidget {{ background: #ffffff; color: #222222; }}
QMainWindow, QScrollArea, QSplitter, QDockWidget {{ background: #ffffff; }}
QMenuBar, QMenu, QStatusBar, QToolBar {{ background: #ffffff; color: #222222; }}
QMenu::item:selected {{ background: {ACCENT_SOFT}; }}
QLabel {{ background: transparent; color: #222222; }}
QLineEdit, QPlainTextEdit, QTextEdit, QComboBox, QSpinBox, QDoubleSpinBox, QListWidget, QTableWidget, QTreeWidget, QTableView, QListView, QTreeView {{
    background: #ffffff; color: #222222; border: 1px solid #c8c8c8; border-radius: 3px; selection-background-color: {ACCENT_SOFT}; selection-color: #222222; }}
QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled {{ color: #999999; background: #f4f4f4; }}
QComboBox QAbstractItemView {{ background: #ffffff; color: #222222; selection-background-color: {ACCENT_SOFT}; }}
QHeaderView::section {{ background: #f0f0f0; color: #222222; border: 1px solid #d8d8d8; padding: 3px; }}
QTableWidget, QTableView {{ gridline-color: #e0e0e0; alternate-background-color: #fafafa; }}
QTableWidget::item:selected, QListWidget::item:selected, QTreeWidget::item:selected, QTableView::item:selected {{ background: {ACCENT_SOFT}; color: #222222; }}
QPushButton {{ background: #f3f3f3; color: #222222; border: 1px solid #c8c8c8; border-radius: 4px; padding: 5px 12px; }}
QPushButton:hover {{ background: #e9e9e9; }}
QPushButton:checked {{ background: {ACCENT_SOFT}; border-color: {ACCENT}; }}
QPushButton:disabled {{ color: #a0a0a0; background: #f7f7f7; }}
QPushButton#primary {{ background: {ACCENT}; color: #ffffff; font-weight: bold; padding: 8px 18px; border: none; }}
QPushButton#primary:hover {{ background: {ACCENT_DARK}; }}
QPushButton#primary:disabled {{ background: #c4c4c4; color: #ffffff; }}
QCheckBox, QRadioButton {{ background: transparent; color: #222222; }}
QCheckBox::indicator, QGroupBox::indicator, QTableView::indicator, QListView::indicator, QTreeView::indicator {{
    width: 14px; height: 14px; border: 1px solid #6e6e6e; border-radius: 2px; background: #ffffff; }}
QCheckBox::indicator:hover, QGroupBox::indicator:hover {{ border-color: {ACCENT}; }}
QCheckBox::indicator:checked, QGroupBox::indicator:checked, QTableView::indicator:checked, QListView::indicator:checked, QTreeView::indicator:checked {{
    background: {ACCENT}; border-color: {ACCENT}; image: url("{CHECK}"); }}
QCheckBox::indicator:indeterminate, QTreeView::indicator:indeterminate {{ background: {ACCENT_SOFT}; border-color: {ACCENT}; }}
QCheckBox::indicator:disabled, QGroupBox::indicator:disabled {{ border-color: #c0c0c0; background: #f1f1f1; }}
QCheckBox::indicator:checked:disabled, QGroupBox::indicator:checked:disabled {{ background: #b9a9c4; border-color: #b9a9c4; }}
QGroupBox {{ font-weight: bold; color: {ACCENT_DARK}; border: 1px solid #dddddd; border-radius: 6px; margin-top: 12px; background: #ffffff; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 10px; padding: 0 4px; background: #ffffff; }}
QListWidget#steps {{ background: #ffffff; border: none; font-size: 14px; }}
QListWidget#steps::item {{ padding: 10px 8px; border-bottom: 1px solid #eeeeee; color: #222222; }}
QListWidget#steps::item:selected {{ background: {ACCENT}; color: #ffffff; border-radius: 4px; }}
QLabel#title {{ font-size: 22px; font-weight: bold; color: {ACCENT_DARK}; }}
QLabel#subtitle {{ color: #666666; }}
QTabWidget::pane {{ border: 1px solid #dddddd; background: #ffffff; }}
QTabBar::tab {{ background: #f0f0f0; color: #222222; padding: 6px 12px; border: 1px solid #dddddd; border-bottom: none; }}
QTabBar::tab:selected {{ background: #ffffff; color: {ACCENT_DARK}; font-weight: bold; }}
QProgressBar {{ background: #f0f0f0; color: #222222; border: 1px solid #c8c8c8; border-radius: 3px; text-align: center; }}
QProgressBar::chunk {{ background-color: #2ecc40; }}
QScrollBar:vertical {{ background: #f4f4f4; width: 12px; }} QScrollBar::handle:vertical {{ background: #cccccc; border-radius: 4px; min-height: 20px; }}
QScrollBar:horizontal {{ background: #f4f4f4; height: 12px; }} QScrollBar::handle:horizontal {{ background: #cccccc; border-radius: 4px; min-width: 20px; }}
QSplitter::handle {{ background: #e6e6e6; }}
QToolTip {{ background: #ffffff; color: #222222; border: 1px solid #c8c8c8; }}
QLineEdit[missing="true"], QListWidget[missing="true"], QComboBox[missing="true"] {{ background: #fff4cc; border: 1px solid #e0b84a; }}
QRadioButton[missing="true"], QLabel[missing="true"] {{ color: #9a6b00; font-weight: bold; }}
"""


def mark_missing(widget, missing: bool) -> None:
    """Soft yellow on a field that still needs input; plain again once filled."""
    if widget is None or widget.property("missing") == missing:
        return
    widget.setProperty("missing", missing)
    widget.style().unpolish(widget); widget.style().polish(widget); widget.update()


def taskbar_identity(name: str = "FZJ.JUICE") -> None:
    """Own taskbar entry and icon instead of python.exe's (call before QApplication)."""
    if sys.platform.startswith("win"):
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(name)
        except Exception:
            pass


READY_ENV = "JUICE_READY_FILE"      # set by the window that started this process: a marker file to remove once on screen


def signal_ready() -> None:
    """Tell the window that started this process that ours is on screen: its "JUICE is opening …" card closes
    (juice_loading.py).  Done once, when the event loop runs, so the window has been drawn."""
    marker = os.environ.pop(READY_ENV, "")
    if not marker:
        return

    def done():
        try:
            os.remove(marker)
        except OSError:
            pass
    try:
        from PyQt6.QtCore import QTimer
        QTimer.singleShot(0, done)
    except Exception:
        done()


def force_taskbar_icon(widget) -> bool:
    """Windows: hand the .ico to the native window itself (WM_SETICON big + small, and the window
    class), independent of Qt's icon handling — the taskbar reads the icon from there.  Call after
    show().  Returns True when it was applied.  Every window calls this right after show(), so it is
    also where the window reports that it is there (signal_ready)."""
    signal_ready()
    if not sys.platform.startswith("win") or not os.path.isfile(ICON):
        return False
    try:
        import ctypes
        from ctypes import wintypes
        u32 = ctypes.windll.user32
        hwnd = int(widget.winId())
        if not hwnd:
            return False
        IMAGE_ICON, LR_LOADFROMFILE, LR_DEFAULTSIZE = 1, 0x10, 0x40
        WM_SETICON, ICON_SMALL, ICON_BIG, GCLP_HICON, GCLP_HICONSM = 0x80, 0, 1, -14, -34
        u32.LoadImageW.restype = wintypes.HANDLE
        u32.LoadImageW.argtypes = [wintypes.HINSTANCE, wintypes.LPCWSTR, wintypes.UINT, ctypes.c_int, ctypes.c_int, wintypes.UINT]
        big = u32.LoadImageW(None, ICON, IMAGE_ICON, 32, 32, LR_LOADFROMFILE)
        small = u32.LoadImageW(None, ICON, IMAGE_ICON, 16, 16, LR_LOADFROMFILE)
        if not big and not small:
            return False
        u32.SendMessageW.argtypes = [wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM]
        if big:
            u32.SendMessageW(hwnd, WM_SETICON, ICON_BIG, big)
        if small:
            u32.SendMessageW(hwnd, WM_SETICON, ICON_SMALL, small)
        setcl = getattr(u32, "SetClassLongPtrW", None) or u32.SetClassLongW
        setcl.argtypes = [wintypes.HWND, ctypes.c_int, ctypes.c_ssize_t]; setcl.restype = ctypes.c_ssize_t
        if big:
            setcl(hwnd, GCLP_HICON, big)
        if small:
            setcl(hwnd, GCLP_HICONSM, small)
        return True
    except Exception:
        return False


# ── figure text: presentation-friendly sizes for every figure JUICE draws (points) ──
PLOT_FONT = dict(base=13, title=14, label=13, tick=11, legend=11, small=10, readout=11)


def apply_plot_defaults() -> None:
    """matplotlib rcParams so that figures are readable on a slide without any change:
    larger text everywhere, thicker lines, no title/label clutter."""
    try:
        import matplotlib as mpl
        mpl.rcParams.update({
            "font.size": PLOT_FONT["base"], "axes.titlesize": PLOT_FONT["title"], "axes.labelsize": PLOT_FONT["label"],
            "xtick.labelsize": PLOT_FONT["tick"], "ytick.labelsize": PLOT_FONT["tick"], "legend.fontsize": PLOT_FONT["legend"],
            "figure.titlesize": PLOT_FONT["title"] + 1, "lines.linewidth": 1.8, "axes.linewidth": 0.9,
            "legend.framealpha": 0.85, "legend.borderpad": 0.3, "legend.labelspacing": 0.25, "legend.handlelength": 1.6,
            "savefig.facecolor": "white", "figure.facecolor": "white", "axes.facecolor": "white",
            "font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"],
            "svg.fonttype": "none",                       # text stays text in SVG (editable in Inkscape / PowerPoint)
        })
    except Exception:
        pass


def app_icon() -> QIcon:
    ico = QIcon(ICON) if os.path.isfile(ICON) else QIcon()
    if ico.isNull() and os.path.isfile(LOGO):
        ico = QIcon(QPixmap(LOGO))
    return ico


_FIT = None


class _ComboFit(QObject):
    """App-wide: every QComboBox is wide enough for its entries and its popup list is at least as
    wide as the longest entry — no more 'p…' in a narrow control row (Georgios 2026-10-22)."""
    MAX_CLOSED = 340            # px: wider entries only widen the popup, not the closed box

    def eventFilter(self, obj, ev):
        try:
            if isinstance(obj, QComboBox):
                t = ev.type()
                if t == QEvent.Type.Show and not obj.property("juice_fit"):
                    obj.setProperty("juice_fit", True)
                    if self._longest(obj) <= self.MAX_CLOSED and obj.minimumWidth() == 0 and obj.maximumWidth() >= 16777215:
                        obj.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
                elif t in (QEvent.Type.MouseButtonPress, QEvent.Type.KeyPress):
                    w = self._longest(obj) + 48
                    if obj.view() is not None and w > obj.view().minimumWidth():
                        obj.view().setMinimumWidth(w)
        except Exception:
            pass
        return False

    @staticmethod
    def _longest(combo) -> int:
        fm = combo.fontMetrics()
        return max((fm.horizontalAdvance(combo.itemText(i)) for i in range(min(combo.count(), 2000))), default=0)


_NATIVE_DIALOGS = False


def native_file_dialogs() -> None:
    """Every path a file dialog returns is written with the separators of the system (on Windows '\\').  Qt's
    dialogs return 'Z:/a/b.easy', the rest of JUICE (os.path) writes 'Z:\\a\\b': the same folder then stood in
    two spellings in one window.  Done once, for all windows, by wrapping the four static functions."""
    global _NATIVE_DIALOGS
    if _NATIVE_DIALOGS:
        return
    _NATIVE_DIALOGS = True
    from PyQt6.QtWidgets import QFileDialog

    def nat(v):
        if isinstance(v, str):
            return os.path.normpath(v) if v else v
        if isinstance(v, (list, tuple)):
            return type(v)(os.path.normpath(x) if isinstance(x, str) and x else x for x in v)
        return v

    def wrap_pair(fn):                      # getOpenFileName, getOpenFileNames, getSaveFileName: (path(s), filter)
        def f(*a, **k):
            r = fn(*a, **k)
            return (nat(r[0]),) + tuple(r[1:]) if isinstance(r, tuple) and r else r
        return staticmethod(f)

    def wrap_one(fn):                       # getExistingDirectory: path
        def f(*a, **k):
            return nat(fn(*a, **k))
        return staticmethod(f)

    for name in ("getOpenFileName", "getOpenFileNames", "getSaveFileName"):
        setattr(QFileDialog, name, wrap_pair(getattr(QFileDialog, name)))
    QFileDialog.getExistingDirectory = wrap_one(QFileDialog.getExistingDirectory)


def apply_theme(app) -> None:
    """Fusion style + white palette + QSS + font + icon on a QApplication."""
    app.setStyle("Fusion")
    native_file_dialogs()
    global _FIT
    if _FIT is None:                       # module-owned, no Qt parent: a filter parented to the app crashes at exit
        _FIT = _ComboFit(); app.installEventFilter(_FIT)
        app.aboutToQuit.connect(lambda: app.removeEventFilter(_FIT))
    pal = QPalette()
    for role, col in ((QPalette.ColorRole.Window, "#ffffff"), (QPalette.ColorRole.Base, "#ffffff"), (QPalette.ColorRole.AlternateBase, "#fafafa"),
                      (QPalette.ColorRole.Button, "#f3f3f3"), (QPalette.ColorRole.ToolTipBase, "#ffffff"), (QPalette.ColorRole.Highlight, ACCENT_SOFT)):
        pal.setColor(role, QColor(col))
    for role in (QPalette.ColorRole.WindowText, QPalette.ColorRole.Text, QPalette.ColorRole.ButtonText, QPalette.ColorRole.ToolTipText,
                 QPalette.ColorRole.HighlightedText, QPalette.ColorRole.PlaceholderText):
        pal.setColor(role, QColor("#222222" if role != QPalette.ColorRole.PlaceholderText else "#888888"))
    app.setPalette(pal)
    app.setStyleSheet(QSS)
    app.setFont(QFont("Segoe UI", 10))
    app.setWindowIcon(app_icon())
    apply_plot_defaults()
