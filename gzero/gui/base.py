"""Base class for the analysis tabs."""

from __future__ import annotations

import dataclasses
import os

from PySide6.QtWidgets import QApplication, QHBoxLayout, QWidget
from PySide6.QtCore import Qt

from .widgets import SettingsForm, active_workers, error_box, run_in_background


class AnalysisTab(QWidget):
    """A tab = left control column + right plot area.

    Subclasses fill self.forms (name -> SettingsForm) so settings are
    saved/loaded automatically, and implement export(folder).
    """

    title = "Tab"
    # results computed from the traces / recordings: cleared (with the plot) when those change,
    # so old results can't be saved under the name of new data. {attribute: empty value}
    reset_on_traces: dict = {}
    reset_on_recordings: dict = {}

    def __init__(self, project, main):
        super().__init__()
        self.project = project
        self.main = main
        self.forms = {}
        self.layout_ = QHBoxLayout(self)
        self.layout_.setContentsMargins(4, 4, 4, 4)
        self._running = set()       # keys of the jobs running now (see background)
        self._next = {}             # key -> newest request made while that job was running
        self._data_version = 0      # goes up when the data behind the results change

    # -- settings persistence ---------------------------------------------------
    def settings_dict(self) -> dict:
        out = {}
        for name, form in self.forms.items():
            try:
                out[name] = dataclasses.asdict(form.value())
            except ValueError:
                pass
        return out

    def apply_settings(self, d: dict):
        if not isinstance(d, dict):
            return
        for name, form in self.forms.items():
            if isinstance(d.get(name), dict):
                try:
                    current = form.value()
                except ValueError:
                    current = form.instance()
                form.set_value(from_dict(current, d[name]))

    def connect_resets(self):
        if self.reset_on_traces:
            self.project.traces_changed.connect(lambda *_: self.reset_results(self.reset_on_traces))
        if self.reset_on_recordings:
            self.project.recordings_changed.connect(lambda *_: self.reset_results(self.reset_on_recordings))

    def reset_results(self, attrs: dict):
        self._data_version += 1     # jobs still running on the old data: their results are dropped
        if not any(getattr(self, k, None) for k in attrs):
            return
        for k, v in attrs.items():
            setattr(self, k, v() if callable(v) else v)
        plot = getattr(self, "plot", None)
        if plot is not None:
            plot.show_panels([])
        for name in ("result_label", "model_label"):
            lab = getattr(self, name, None)
            if lab is not None:
                lab.setText("")

    # -- results ------------------------------------------------------------------
    def export(self, folder: str, prefix: str) -> list[str]:
        return []

    def export_panels(self) -> list:
        """Panels written as individual figures (default: the panels on screen)."""
        return getattr(self, "panels", lambda: [])()

    def figure_prefix(self, prefix: str) -> str:
        """Start of the figure file names (and Origin graph names)."""
        return prefix

    def export_figures(self, folder: str, prefix: str) -> list[str]:
        """Every panel as its own Nature-format figure in folder/figures."""
        from .. import style
        panels = self.export_panels()
        if not panels:
            return []
        return style.export_panels(panels, os.path.join(folder, "figures"), self.figure_prefix(prefix),
                                   self.main.figure_settings)

    def has_results(self) -> bool:
        return False

    # -- helpers ------------------------------------------------------------------
    def form_value(self, name):
        try:
            return self.forms[name].value()
        except ValueError as exc:
            error_box(self, "Invalid setting", exc)
            return None

    def status(self, msg: str):
        self.project.status.emit(msg)

    def background(self, fn, *args, on_done=None, busy="Working ...", key="run"):
        """Run fn in a worker thread with a busy cursor; on_done(result) in the GUI thread.

        Only one job per key runs at a time. Asked for again meanwhile (another click, new
        settings), the newest request runs next and the older result is dropped. key=None:
        every job runs and counts (loading files). A result is also dropped when the traces or
        recordings it came from have changed meanwhile (reset_on_traces / reset_on_recordings).
        """
        job = (fn, args, on_done, busy, self._data_version)
        if key is not None and key in self._running:
            self._next[key] = job
            self.status(busy)
        else:
            self._start(key, job)

    def running(self, key="run") -> bool:
        return key in self._running

    def _start(self, key, job):
        fn, args, on_done, busy, version = job
        self.status(busy)
        QApplication.setOverrideCursor(Qt.WaitCursor)
        if key is not None:
            self._running.add(key)

        def finish() -> bool:
            """True if the result is still wanted."""
            QApplication.restoreOverrideCursor()
            self._running.discard(key)
            newer = self._next.pop(key, None)
            if newer is not None:
                self._start(key, newer)
                return False
            if version != self._data_version:
                self.status("The data changed meanwhile: result dropped, run it again.")
                return False
            return True

        def done(res):
            if not finish():
                return
            if not active_workers():
                self.status("Ready")
            if on_done:
                try:
                    on_done(res)
                except Exception as exc:  # noqa: BLE001
                    error_box(self, self.title, exc)

        def failed(msg):
            if finish():
                self.status("Error")
                error_box(self, self.title, msg)

        run_in_background(fn, *args, on_done=done, on_error=failed)


def safe_name(name: str) -> str:
    """name as used in file names"""
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in name)


def unique_name(name: str, names) -> str:
    """name, or name_2, name_3 ... if it (or the file name made from it) is taken."""
    taken = {safe_name(n).lower() for n in names}
    out, k = name, 2
    while safe_name(out).lower() in taken:
        out = f"{name}_{k}"
        k += 1
    return out


def from_dict(current, d: dict):
    """Settings read from a file: fields missing in d get their default, fields with a value
    that doesn't fit (edited or damaged file) keep the one in current."""
    kwargs = {}
    for f in dataclasses.fields(current):
        if f.name not in d:
            continue
        v, cur = d[f.name], getattr(current, f.name)
        if dataclasses.is_dataclass(cur):
            v = from_dict(cur, v) if isinstance(v, dict) else cur
        else:
            try:
                v = _checked(v, *SettingsForm._parse_type(f.type))
            except (TypeError, ValueError, OverflowError):
                v = cur
        kwargs[f.name] = v
    return type(current)(**kwargs)


def _checked(v, base, optional):
    if v is None:
        if optional:
            return None
        raise TypeError("a value is required")
    if base is bool:
        if not isinstance(v, (bool, int)):
            raise TypeError("not a yes/no value")
        return bool(v)
    if base in (int, float):
        if isinstance(v, (str, bool)):
            raise TypeError("not a number")
        if base is int and abs(v) > 1e9:        # range of the spin boxes
            raise ValueError("too big")
        return base(v)
    if base is tuple:
        if not isinstance(v, (list, tuple)) or any(isinstance(x, (str, bool)) for x in v):
            raise TypeError("not a list of numbers")
        return tuple(x if isinstance(x, int) else float(x) for x in v)
    if base is str:
        if isinstance(v, (dict, list)):
            raise TypeError("not a text")
        return str(v)
    return v
