"""Main window, settings, background jobs and saving, without a screen and without dialogs."""

import json
import os
import subprocess
import sys
import threading
import time

import numpy as np
import pytest
from PySide6.QtCore import QThread, QThreadPool, QTimer
from PySide6.QtWidgets import QApplication, QFileDialog, QInputDialog, QMessageBox

from gzero import simulation as sim, style
from gzero.gui import app as gui, base, widgets

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.fixture
def boxes(monkeypatch):
    """Texts of the message boxes, which don't open; questions are answered with Yes."""
    shown = []
    for kind, answer in (("warning", QMessageBox.Ok), ("information", QMessageBox.Ok),
                         ("critical", QMessageBox.Ok), ("question", QMessageBox.Yes)):
        monkeypatch.setattr(QMessageBox, kind,
                            lambda parent, title, text, *a, _r=answer: (shown.append(f"{title}: {text}"), _r)[1])
    return shown


@pytest.fixture
def slot_errors(monkeypatch):
    """Exceptions in Qt slots don't reach pytest: collect them, and fail if the test leaves any."""
    errors = []
    monkeypatch.setattr(sys, "excepthook", lambda cls, exc, tb: errors.append(f"{cls.__name__}: {exc}"))
    yield errors
    assert errors == []


@pytest.fixture
def win(qsettings, boxes, slot_errors):
    app = QApplication.instance() or QApplication([])
    w = gui.MainWindow()
    w.show()
    app.processEvents()
    yield w
    wait()
    w.close()
    w.deleteLater()
    app.processEvents()


def wait(timeout=60):
    """Until all background jobs have reported back."""
    end = time.monotonic() + timeout
    while widgets.active_workers():
        assert time.monotonic() < end, "a background job never reported back"
        QApplication.processEvents()
        time.sleep(0.002)
    QApplication.processEvents()
    assert QApplication.overrideCursor() is None


def small(n_cycles=8, **kw):
    return sim.simulate(sim.SimulationSettings(n_cycles=n_cycles, hold_s=0.2, **kw))


def load(w, *recs):
    w.project.add_recordings(list(recs))
    w.tab("Data & Traces").segment()
    wait()


def answer(monkeypatch, dialog, name, value):
    monkeypatch.setattr(dialog, name, staticmethod(lambda *a, **k: value))


# window and forms

def test_window_builds_with_all_tabs(win, boxes):
    assert win.tabs.count() == 16
    for i in range(win.tabs.count()):
        win.tabs.setCurrentIndex(i)
        QApplication.processEvents()
    assert boxes == []


def test_buttons_without_data_only_give_messages(win):
    for title, slot in (("Data & Traces", "segment"), ("Junction statistics", "update"), ("Correlation", "update"),
                        ("Flicker noise", "run"), ("Events", "run"), ("Blinking", "run"), ("Change points", "run"),
                        ("I-V", "run"), ("I-V", "run_models"), ("Piezo modulation", "run"),
                        ("EGaIn (ensemble)", "run"), ("EGaIn (ensemble)", "fit_beta"), ("Thermopower", "run"),
                        ("Histograms", "fit"), ("Plateau length", "update"), ("Convert TDMS", "preview"),
                        ("Convert TDMS", "convert_all"), ("Data & Traces", "overlay"),
                        ("Data & Traces", "remove_selected")):
        getattr(win.tab(title), slot)()
    win.tab("Clustering").run(False)
    win.tab("Data & Traces").mark(True)
    win.save_results()
    wait()
    assert not any(t.has_results() for t in win._tabs.values())


@pytest.mark.parametrize("value", [1000123.0, 0.1234567891, 1.5e-10, 25.0])
def test_number_field_keeps_all_digits(win, value):
    form = win.tab("Data & Traces").col_form
    s = form.value()
    s.series_resistance = value
    form.set_value(s)
    assert form.value().series_resistance == value


def test_number_field_uses_decimal_point_in_every_language(win):
    from PySide6.QtCore import QLocale
    from PySide6.QtGui import QValidator
    QLocale.setDefault(QLocale(QLocale.German))
    try:
        v = widgets.FloatEdit(0.5).validator()
        assert v.validate("0.25", 4)[0] == QValidator.Acceptable
        assert v.validate("0,25", 4)[0] == QValidator.Invalid
    finally:
        QLocale.setDefault(QLocale.c())


@pytest.mark.parametrize("title", ["I-V", "Blinking", "Piezo modulation"])
def test_unfinished_number_in_time_range(win, boxes, title):
    load(win, small(2))
    tab = win.tab(title)
    tab.t_from.setText("1e")
    tab.run()
    assert len(boxes) == 1 and "from" in boxes[0]


# settings

def test_settings_round_trip(win, boxes, monkeypatch, tmp_path):
    path = tmp_path / "settings.json"
    hist, noise = win.tab("Histograms").hist_form, win.tab("Flicker noise")
    hist.widgets["g_min"].setText("-7.25")
    noise.preset_morris()
    win.tab("Simulation").form.widgets["contact_atoms"].setText("2, 5")
    win.figure_settings.dpi = 300
    before = win.all_settings()
    answer(monkeypatch, QFileDialog, "getSaveFileName", (str(path), ""))
    win.save_settings()
    hist.widgets["g_min"].setText("-3")
    noise.preset_adak()
    win.tab("Simulation").form.widgets["contact_atoms"].setText("1, 1")
    win.figure_settings.dpi = 72
    answer(monkeypatch, QFileDialog, "getOpenFileName", (str(path), ""))
    win.load_settings()
    assert win.all_settings() == before
    assert boxes == []


def load_settings(win, monkeypatch, tmp_path, data):
    path = tmp_path / "in.json"
    path.write_bytes(data if isinstance(data, bytes) else json.dumps(data).encode())
    answer(monkeypatch, QFileDialog, "getOpenFileName", (str(path), ""))
    win.load_settings()


@pytest.mark.parametrize("data", [[1, 2], None, 3, {"settings": None}, b"{broken", b"\xff\xfe\x00"])
def test_file_without_settings_is_refused(win, boxes, monkeypatch, tmp_path, data):
    before = win.all_settings()
    load_settings(win, monkeypatch, tmp_path, data)
    assert len(boxes) == 1
    assert win.all_settings() == before


def test_damaged_settings_keep_the_valid_part(win, boxes, monkeypatch, tmp_path):
    load_settings(win, monkeypatch, tmp_path, {
        "Histograms": {"histogram": {"g_min": "abc", "g_max": 2, "z_bins": None, "bins_per_decade": 10 ** 12,
                                     "normalize": "density", "from_the_future": 1}, "fit": None},
        "Clustering": None, "Simulation": {"simulation": {"contact_atoms": ["a"], "seed": 5}},
        "Convert TDMS": {"conversion": {"bias_filter": 3, "module": 2}},
        "Figures": {"dpi": "abc", "font_size": 6, "new": 1}})
    assert boxes == []
    h = win.tab("Histograms").hist_form.value()
    assert (h.g_min, h.g_max, h.z_bins, h.bins_per_decade, h.normalize) == (-6.5, 2.0, 200, 100, "density")
    s = win.tab("Simulation").form.value()
    assert (s.contact_atoms, s.seed) == ((1, 4), 5)
    assert win.tab("Convert TDMS").form.value().module == 2
    assert (win.figure_settings.dpi, win.figure_settings.font_size) == (600, 6.0)


def test_load_settings_into_a_form_with_an_empty_field(win, boxes, monkeypatch, tmp_path):
    win.tab("Histograms").hist_form.widgets["g_min"].setText("")
    load_settings(win, monkeypatch, tmp_path, {"Histograms": {"histogram": {"g_min": -5.5}}})
    assert win.tab("Histograms").hist_form.value().g_min == -5.5
    assert boxes == []


@pytest.mark.parametrize("stored", ["null", "[1]", "{broken", '{"dpi": "abc", "width": 3, "later": 1}'])
def test_damaged_stored_figure_settings(qsettings, boxes, slot_errors, stored):
    QApplication.instance() or QApplication([])
    qsettings.setValue("figure_settings", stored)
    qsettings.sync()
    w = gui.MainWindow()
    assert w.figure_settings.dpi == 600
    widgets.SettingsForm("figures", w.figure_settings)
    w.close()


def test_save_settings_reports_problems(win, boxes, monkeypatch, tmp_path):
    answer(monkeypatch, QFileDialog, "getSaveFileName", (str(tmp_path / "no" / "such" / "folder.json"), ""))
    win.save_settings()
    assert len(boxes) == 1
    win.tab("Histograms").hist_form.widgets["g_min"].setText("")
    answer(monkeypatch, QFileDialog, "getSaveFileName", (str(tmp_path / "ok.json"), ""))
    win.save_settings()
    assert len(boxes) == 2 and "Histograms" in boxes[1]


# the whole way

def test_simulate_segment_analyse_save(win, boxes, monkeypatch, tmp_path):
    s = win.tab("Simulation")
    s.form.set_value(sim.SimulationSettings(n_cycles=25, hold_s=0.5))
    s.generate()
    wait()
    assert len(win.project.traces) == 25 and win.project.holds
    win.tab("Histograms").fit()
    win.tab("Junction statistics").update()
    win.tab("Correlation").update()
    win.tab("Clustering").run(True)
    for title in ("Flicker noise", "Events", "Change points"):
        win.tab(title).run()        # all at the same time
    wait()
    for i in range(win.tabs.count()):       # draws every plot
        win.tabs.setCurrentIndex(i)
        QApplication.processEvents()
    assert boxes == []
    assert win.project.n_clusters > 1

    win.figure_settings = style.FigureSettings(formats="svg")
    answer(monkeypatch, QFileDialog, "getExistingDirectory", str(tmp_path))
    answer(monkeypatch, QInputDialog, "getText", ("run 1", True))
    win.save_results()
    assert len(boxes) == 1 and boxes[0].startswith("Results saved")
    out = tmp_path / "run 1"
    names = {p.name for p in out.iterdir()}
    assert {"run 1_logHist.txt", "run 1_peak_fit.txt", "run 1_junctions.txt", "run 1_Correlation.txt",
            "run 1_Clustering_Results.txt", "run 1_Noise_summary.txt", "run 1_events.txt",
            "run 1_ruptures.txt", "run 1_config.json"} <= names
    assert len(list((out / "figures").glob("*.svg"))) > 20
    assert "Histograms" in json.loads((out / "run 1_config.json").read_text(encoding="utf-8"))["settings"]


def test_blinking_from_simulation_to_files(win, boxes, tmp_path):
    tab = win.tab("Blinking")
    tab.add_simulated()
    tab.run()
    wait()
    names = {os.path.basename(f) for f in tab.export(str(tmp_path), "x")}
    assert {"x_blinks.txt", "x_blinking_summary.txt"} <= names
    assert boxes == []


@pytest.mark.parametrize("name", ["a/b", "a:b", "..", "x?", "..\\up"])
def test_impossible_folder_names(win, boxes, monkeypatch, tmp_path, name):
    load(win, small(2))
    out = tmp_path / "out"
    out.mkdir()
    answer(monkeypatch, QFileDialog, "getExistingDirectory", str(out))
    answer(monkeypatch, QInputDialog, "getText", (name, True))
    before = set(tmp_path.iterdir())
    win.save_results()
    assert len(boxes) == 1 and "folder name" in boxes[0]
    assert list(out.iterdir()) == [] and set(tmp_path.iterdir()) == before


def test_save_when_every_trace_is_rejected(win, boxes, monkeypatch, tmp_path):
    load(win, small(4))
    for t in win.project.traces:
        t.manual = False
    win.tab("Histograms").update()
    win.figure_settings = style.FigureSettings(formats="svg")
    answer(monkeypatch, QFileDialog, "getExistingDirectory", str(tmp_path))
    answer(monkeypatch, QInputDialog, "getText", ("none", True))
    win.save_results()
    assert len(boxes) == 1 and boxes[0].startswith("Results saved")


# background jobs

def test_every_independent_job_reports_back(win):
    pool = QThreadPool.globalInstance()
    n = pool.maxThreadCount()
    pool.setMaxThreadCount(2)       # most of the jobs have to wait
    try:
        got = []
        for i in range(40):
            win.tab("Correlation").background(lambda i=i: (time.sleep(0.005), i)[1], on_done=got.append, key=None)
        wait()
    finally:
        pool.setMaxThreadCount(n)
    assert sorted(got) == list(range(40))


def test_newest_request_wins(win):
    got, started = [], []
    for i in range(10):
        win.tab("Correlation").background(lambda i=i: (started.append(i), time.sleep(0.05), i)[2], on_done=got.append)
    wait()
    assert got == [9] and started == [0, 9]


def test_results_are_delivered_in_the_gui_thread(win):
    where = {}
    win.project.traces_changed.connect(lambda: where.setdefault("signal", threading.get_ident()))
    win.tab("Data & Traces").background(threading.get_ident, key=None, on_done=lambda t: where.update(
        worker=t, done=threading.get_ident()))
    load(win, small(2))
    here = threading.get_ident()
    assert where["done"] == here and where["signal"] == here and where["worker"] != here


def test_worker_error_is_shown_once(win, boxes):
    def fail():
        raise RuntimeError("no luck")
    win.tab("Events").background(fail, on_done=lambda r: pytest.fail("no result expected"))
    wait()
    assert len(boxes) == 1 and "no luck" in boxes[0]
    win.tab("Events").background(lambda: 1, on_done=boxes.append)       # and the tab still works
    wait()
    assert boxes[-1] == 1


@pytest.mark.parametrize("title, start", [("Junction statistics", "update"), ("Flicker noise", "run"),
                                          ("Events", "run"), ("Change points", "run")])
def test_result_of_old_traces_is_dropped(win, title, start):
    load(win, small())
    getattr(win.tab(title), start)()
    win.tab("Data & Traces").clear_all()
    wait()
    assert not win.tab(title).has_results()


def test_old_cluster_labels_are_not_put_on_new_traces(win):
    load(win, small(20))
    win.tab("Clustering").run(False)
    win.project.set_traces(list(win.project.traces[:5]), [])
    wait()
    assert win.project.n_clusters == 0
    assert all(t.cluster == -1 for t in win.project.traces)


def test_recording_removed_while_traces_are_cut(win):
    a, b = small(3), small(4, seed=2)
    win.project.add_recordings([a, b])
    win.tab("Data & Traces").segment()
    win.project.remove_recording(a.name)
    wait()
    assert {t.rec_name for t in win.project.traces} == {b.name}
    assert len(win.project.traces) == 4


def test_model_fit_of_older_curves_is_dropped(win):
    tab = win.tab("I-V")
    tab.curves = old = [1]
    tab.curves = [2]
    tab._models_done(object(), old)
    assert tab.models is None


def test_failed_job_keeps_the_label_of_the_shown_result(win, monkeypatch):
    load(win, small())
    tab = win.tab("Junction statistics")
    tab.update()
    wait()
    from gzero import junctions
    monkeypatch.setattr(junctions, "analyse", lambda *a: 1 / 0)
    monkeypatch.setattr(tab.selector, "label", lambda: "cluster1")
    tab.update()
    wait()
    assert tab.label == "all"


# recordings and traces

def test_remove_several_recordings(win):
    load(win, *[small(2, seed=i) for i in range(4)])
    data = win.tab("Data & Traces")
    for i in (0, 1, 3):
        data.rec_list.item(i).setSelected(True)
    signals = []
    win.project.traces_changed.connect(lambda: signals.append(1))
    data.remove_selected()
    assert [r.name for r in win.project.recordings] == ["simulation_3"]
    assert {t.rec_name for t in win.project.traces} == {"simulation_3"}
    assert signals == [1]


def test_replacing_the_data_drops_the_old_traces(win):
    load(win, small(5))
    win.project.add_recordings([small(3)], replace=True)
    assert win.project.traces == [] and win.project.holds == []


def test_histograms_with_impossible_settings(win, boxes):
    load(win, small())
    tab = win.tab("Histograms")
    tab.fit()
    assert tab.res["peaks"] and tab.result_label.text()
    tab.hist_form.widgets["g_min"].setText("5")
    tab.update()
    assert len(boxes) == 1
    load(win, small(3, seed=4))         # new traces: the old histogram must not stay
    assert not tab.has_results()
    tab.hist_form.widgets["g_min"].setText("-6")
    tab.update()
    assert tab.has_results() and not tab.res["peaks"] and tab.result_label.text() == ""


def test_marking_a_trace_drops_the_old_peak_fit(win, boxes):
    load(win, small(20))
    hist, data = win.tab("Histograms"), win.tab("Data & Traces")
    hist.fit()
    assert boxes == [] and hist.res["peaks"]
    first = win.project.traces.index(win.project.selected()[0])
    data.idx.setValue(first)
    data.mark(True)                             # was accepted already: the fit is still right
    assert hist.res["peaks"]
    data.idx.setValue(first)
    data.mark(False)
    assert hist.res["peaks"] is None and "changed" in hist.result_label.text()


def test_marking_goes_to_the_next_trace(win):
    load(win, small(3))
    data = win.tab("Data & Traces")
    for _ in range(4):
        data.mark(False)
    assert data.idx.value() == 2
    assert [t.manual for t in win.project.traces] == [False] * 3
    assert "manual" in data.trace_info.text()


def test_hidden_plots_are_drawn_when_the_tab_opens(win):
    load(win, small())
    plot = win.tab("Histograms").plot
    assert plot.figure.axes == []
    win.show_tab("Histograms")
    assert len(plot.figure.axes) >= 2


# data sets of the EGaIn and thermopower tabs

@pytest.mark.parametrize("title", ["EGaIn (ensemble)", "Thermopower"])
def test_data_set_names_stay_unique(win, title):
    tab = win.tab(title)
    tab.add_simulated()
    tab.add_simulated()
    tab.table.selectRow(0)
    tab.remove()
    tab.add_simulated()
    assert len({d.name for d in tab.datasets}) == 2
    tab.run()
    wait()
    assert len(tab.results) == 2


@pytest.mark.parametrize("title", ["EGaIn (ensemble)", "Thermopower"])
def test_removed_data_set_leaves_no_results(win, title):
    tab = win.tab(title)
    tab.add_simulated()
    tab.run()
    tab.table.selectAll()
    tab.remove()                # while it is analysed
    wait()
    assert not tab.has_results()


def test_beta_goes_with_the_lengths_it_was_fitted_to(win, boxes):
    tab = win.tab("EGaIn (ensemble)")
    tab.add_simulated()
    tab.add_simulated()
    tab.run()
    tab.table.item(1, 0).setText("renamed")     # while it is analysed
    wait()
    assert set(tab.results) == {"sim C10", "renamed"}
    tab.fit_beta()
    assert tab.beta
    tab.table.item(0, 0).setText("renamed")     # taken
    assert set(tab.results) == {"renamed", "renamed_2"}
    assert {p[3] for p in tab.beta["points"]} == {"renamed", "renamed_2"}
    tab.table.item(1, 2).setText("10")
    assert tab.beta is None
    tab.fit_beta()                              # both sets have the same length now
    assert tab.beta is None and len(boxes) == 1
    tab.table.item(1, 2).setText("abc")
    assert tab.datasets[1].length is None and tab.table.item(1, 2).text() == ""


# converting TDMS files

@pytest.fixture
def tdms(tmp_path):
    from nptdms import ChannelObject, TdmsWriter
    from gzero import G0
    paths = []
    for k in (1, 2):
        rec = small(2, seed=k)
        folder = tmp_path / f"day{k}"
        folder.mkdir()
        paths.append(str(folder / "run.tdms"))
        props = {"wf_increment": 1.0 / rec.fs}
        with TdmsWriter(paths[-1]) as wr:
            wr.write_segment([ChannelObject("BJRawData", "M_E1", np.full(rec.n, 0.1), properties=props),
                              ChannelObject("BJRawData", "M_i1a", rec.G * G0 * 0.1 / 1e-5,
                                            properties={**props, "scale_factor": 1e-5}),
                              ChannelObject("BJRawData", "U_Piezo", rec.piezo, properties=props)])
    return paths


def test_convert_keeps_files_of_the_same_name_apart(win, boxes, monkeypatch, tmp_path, tdms):
    bad = tmp_path / "bad.tdms"
    bad.write_bytes(b"nothing")
    tab = win.tab("Convert TDMS")
    tab._add([str(bad), *tdms])
    tab.form.widgets["amplifier"].setCurrentText("single stage")
    tab.also_csv.setChecked(True)
    out = tmp_path / "out"
    out.mkdir()
    answer(monkeypatch, QFileDialog, "getExistingDirectory", str(out))
    tab.convert_all()
    wait()
    assert sorted(p.name for p in out.iterdir()) == ["run.csv", "run.cvr", "run_2.csv", "run_2.cvr"]
    assert (out / "run.cvr").read_bytes() != (out / "run_2.cvr").read_bytes()
    assert len(boxes) == 1 and "bad.tdms" in boxes[0]

    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a: QMessageBox.No))
    (out / "run.cvr").write_text("measured")
    tab.convert_all()
    wait()
    assert (out / "run.cvr").read_text() == "measured"


# program start and end

def test_unexpected_errors_are_logged_and_shown(boxes, monkeypatch, tmp_path):
    QApplication.instance() or QApplication([])
    log = tmp_path / "log" / "errors.log"
    monkeypatch.setattr(gui, "error_log", lambda: str(log))
    monkeypatch.setattr(sys, "stderr", None)        # as in the exe
    try:
        raise ValueError("hidden problem")
    except ValueError:
        gui._unexpected_error(*sys.exc_info())
    assert len(boxes) == 1 and "hidden problem" in boxes[0]
    assert "test_gui.py" in log.read_text(encoding="utf-8")


def test_closing_waits_for_a_running_job(qsettings, boxes, monkeypatch, tmp_path):
    app = QApplication.instance() or QApplication([])
    monkeypatch.setattr(sys, "excepthook", sys.excepthook)      # main() sets it
    done = tmp_path / "done.txt"
    late = []

    def job():
        time.sleep(0.5)
        done.write_text("complete")

    def close():
        w = next(x for x in app.topLevelWidgets() if isinstance(x, gui.MainWindow) and x.isVisible())
        w.tab("Events").background(job, on_done=late.append)
        w.close()

    QTimer.singleShot(50, close)
    assert gui.main([]) == 0
    assert done.read_text() == "complete"
    assert QThread.currentThread() == app.thread()
    app.processEvents()
    while app.overrideCursor():
        app.restoreOverrideCursor()


# self-test

def run_program(*args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run([sys.executable, os.path.join(ROOT, "GZero.py"), *args], env=env, timeout=300).returncode


def test_selftest_parts(tmp_path):
    report = tmp_path / "report.txt"
    assert run_program("--selftest", str(report), "--parts", "io,dwell") == 0
    lines = report.read_text().splitlines()
    assert lines[0].startswith("dwell time") and lines[-1] == "SELFTEST OK" and len(lines) == 6
    assert run_program("--selftest", str(report), "--parts", "nothing") == 1
    assert report.read_text().startswith("SELFTEST FAILED")


def test_selftest_failure_is_reported(tmp_path, monkeypatch):
    sys.path.insert(0, ROOT)
    import GZero

    def broken():
        raise RuntimeError("broken part")
    monkeypatch.setitem(GZero.PARTS, "noise", broken)
    report = tmp_path / "report.txt"
    assert GZero.selftest(str(report), ["dwell", "noise"], jobs=1) == 1
    text = report.read_text()
    assert text.startswith("SELFTEST FAILED") and "broken part" in text and "dwell time" in text
    assert "SELFTEST OK" not in text


def test_unique_name():
    assert base.unique_name("a b", []) == "a b"
    assert base.unique_name("a b", ["A_b", "a b_2"]) == "a b_3"
