"""The results viewer opened without a screen on the run of the exact-answer experiment (tests/exact_small.py):
every tab draws, and the budget and reactivity views show the terms the run has."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PyQt6.QtWidgets import QApplication

from juice.gui import results_viewer as rv

TABS = ["Timeseries", "Process Analysis", "Reactivity", "Pathways", "Comparison", "Budgets", "Chemical Space"]


@pytest.fixture(scope="module")
def viewer(exact_small_run):
    app = QApplication.instance() or QApplication([])                  # noqa: F841
    js, _df = exact_small_run
    cs = js[:-5] + ".cs"
    v = rv.ResultsViewer(rv.load_column_file(cs), csv_path=cs)
    yield v
    v.close()


def test_the_window_opens_with_its_tabs_and_the_species_of_the_run(viewer):
    names = [viewer.right_tabs.tabText(i) for i in range(viewer.right_tabs.count())]
    assert set(TABS) <= set(names)
    assert {"A", "B", "N", "O"} <= {c.upper() for c in viewer.df.columns}
    assert viewer.budget_engine._ready


@pytest.mark.parametrize("tab", TABS)
def test_every_tab_draws(viewer, tab):
    index = viewer._tab(tab)
    assert index >= 0
    viewer.right_tabs.setCurrentIndex(index)                           # draws on the first visit
    QApplication.processEvents()
    assert viewer.right_tabs.currentIndex() == index


def test_the_time_axes_name_the_day_of_the_run(viewer):
    """The label of every time axis comes from one place, viewer.time_label(), and carries the day when the run has
    one (the run of the test is timed from a calendar day or from zero: both are right as time_label says)."""
    import datetime as dt
    from juice.gui import experiment_plots as ep
    label = viewer.time_label()
    assert label == ep.viewer_time_label(viewer) and label.startswith("Time of Day (UTC)")
    day = dt.datetime.fromtimestamp(viewer._midnight_unix, dt.timezone.utc)
    assert (f"{day:%Y-%m-%d}" in label) == (day.year > 2000)
    viewer.right_tabs.setCurrentIndex(viewer._tab("Timeseries"))
    QApplication.processEvents()
    assert viewer.ax1.get_xlabel() == label
    for name in ("Overview", "Timeseries"):
        tab = viewer.right_tabs.widget(viewer._tab(name))
        group = getattr(tab, "group", None)
        if group is not None:
            from juice.gui.overview_tab import grid_time_label
            assert group.xlabel == grid_time_label(viewer)
            assert group.xlabel in (viewer.time_label("hour (UTC)"), "hour of day (UTC)")
            shown = [p.ax.get_xlabel() for p in group.panels if p.xlabel]
            assert all(x == group.xlabel for x in shown)


def test_budget_and_reactivity_of_a_species(viewer):
    viewer.right_tabs.setCurrentIndex(viewer._tab("Process Analysis"))
    viewer._update_budget("A")
    prod, dest = viewer.budget_engine.compute("A", viewer.df)
    assert prod == {} and list(dest) == ["A → B"]
    viewer.right_tabs.setCurrentIndex(viewer._tab("Reactivity"))
    viewer._update_reactivity()
    QApplication.processEvents()


def test_the_bars_are_the_mean_of_the_chosen_time_window(viewer):
    """Until 30 Nov 2026 the bar panel showed the mean of the whole run whatever the left panel was zoomed to, and
    nothing said which time the bars belonged to (F. Rohrer's remark 6 on v1.0).  Now the window is typed or zoomed,
    the title names it, and the first output time (the starting state) is in no mean."""
    import numpy as np
    from exact_small import M
    viewer.right_tabs.setCurrentIndex(viewer._tab("Process Analysis"))
    viewer._pa_whole_run()
    viewer._update_budget("A")
    t = viewer.df.index.values.astype(float)
    col = next(c for c in viewer.df.columns if c.upper() == "A")
    loss = 1e-4 * viewer.df[col].to_numpy() * 1e9 * 3600.0 / M                 # ppb per hour

    def bar():
        ax = viewer.pa_fig.axes[1]
        return ax.containers[0][0].get_width(), ax.get_title()

    width, title = bar()
    assert width == pytest.approx(loss[1:].mean(), rel=1e-5) and title.endswith("(whole run)")
    assert viewer.pa_from.text() == rv._fmt_hhmm(t[1], None) and viewer.pa_to.text() == rv._fmt_hhmm(t[-1], None)
    viewer.pa_from.setText(rv._fmt_hhmm(t[30], None)); viewer.pa_to.setText(rv._fmt_hhmm(t[60], None))
    viewer.pa_from.editingFinished.emit()
    width, title = bar()
    assert width == pytest.approx(loss[30:61].mean(), rel=1e-5)
    assert title == f"Mean {rv._fmt_hhmm(t[30], None)}–{rv._fmt_hhmm(t[60], None)}"
    assert viewer.pa_fig.axes[0].get_xlim() == pytest.approx((t[30], t[60]))
    viewer.pa_fig.axes[0].set_xlim(t[80], t[100])                              # zooming with the mouse does the same
    QApplication.processEvents()
    width, _title = bar()
    assert width == pytest.approx(loss[80:101].mean(), rel=1e-5) and viewer.pa_from.text() == rv._fmt_hhmm(t[80], None)
    viewer.pa_to.setText("nonsense"); viewer.pa_to.editingFinished.emit()      # not a time: the window stays
    assert viewer.pa_to.text() == rv._fmt_hhmm(t[100], None)
    viewer.pa_whole.click()
    assert bar()[1].endswith("(whole run)") and bar()[0] == pytest.approx(loss[1:].mean(), rel=1e-5)


def test_a_run_without_its_rates_says_so_in_the_three_tabs(exact_small_run, tmp_path):
    import shutil
    js, _df = exact_small_run
    for ext in (".json", ".cs"):
        shutil.copy2(js[:-5] + ext, tmp_path / ("exact_small" + ext))
    cs = str(tmp_path / "exact_small.cs")
    v = rv.ResultsViewer(rv.load_column_file(cs), csv_path=cs)
    try:
        assert not v.budget_engine._ready and "no reaction rates" in v.cfg_status.text()
        v.right_tabs.setCurrentIndex(v._tab("Process Analysis")); v._update_budget("A")
        v.right_tabs.setCurrentIndex(v._tab("Reactivity")); v._update_reactivity()
        for fig in (v.pa_fig, v.rx_fig):
            text = " ".join(x.get_text() for ax in fig.axes for x in ax.texts)
            assert "were not written" in text and "Also write the reaction rates" in text
    finally:
        v.close()


def test_net_line_of_a_species_held_to_measurements_says_so(viewer):
    viewer.right_tabs.setCurrentIndex(viewer._tab("Process Analysis"))
    viewer._pa_whole_run()

    def net_label():
        return [l for l in viewer.pa_fig.axes[0].get_legend_handles_labels()[1] if l.startswith("Net")][0]
    viewer._update_budget("A")
    assert net_label() == "Net dC/dt"
    viewer.budget_engine.cfg["held_species"] = {"A": "C_A*1e-9*M"}
    try:
        viewer._update_budget("A")
        assert net_label() == "Net of the reactions (not dC/dt: held to measurements)"
    finally:
        viewer.budget_engine.cfg["held_species"] = {}


@pytest.mark.slow
def test_a_run_written_as_one_compact_file_opens_like_any_other(tmp_path_factory):
    """Run option output_format = h5: no text .cs/.kv/.pd, one <stem>.cs.h5.  The viewer handles it under the name
    of the text file, so the scenario, the rate files and the .pd table are found as before (3 Dec 2026)."""
    import exact_small
    app = QApplication.instance() or QApplication([])                  # noqa: F841
    js = exact_small.prepare(tmp_path_factory.mktemp("h5_only"), "fast",
                             {"output_format": "h5", "koh_column": True, "koh_species": "A"}, rates=True)
    exact_small.run(js)
    cs = rv._h5_text_path(js[:-5] + ".cs.h5")
    assert cs == js[:-5] + ".cs" and not os.path.isfile(cs)
    assert rv._h5_available(cs) and rv._h5_available(js[:-5] + ".pd") and rv._is_juice_output(cs)
    v = rv.ResultsViewer(rv.load_column_file(cs), csv_path=cs)
    try:
        assert v.budget_engine._ready and "KOH" in {c.upper() for c in v.df.columns}
        for tab in ("Process Analysis", "Budgets", "Comparison"):
            v.right_tabs.setCurrentIndex(v._tab(tab)); QApplication.processEvents()
        v.right_tabs.setCurrentIndex(v._tab("Process Analysis"))
        v._update_budget("A")
        prod, dest = v.budget_engine.compute("A", v.df)
        assert prod == {} and list(dest) == ["A → B"]
    finally:
        v.close()
