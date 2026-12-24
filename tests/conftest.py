"""Shared set-up: the package on the path, Qt without a screen, settings kept away from the user's."""

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["QT_QPA_PLATFORM"] = "offscreen"      # before Qt is loaded
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")      # before numpy is loaded, see gzero/gui/__init__.py


@pytest.fixture
def qsettings(tmp_path, monkeypatch):
    """The program's QSettings go to an ini file in the test folder instead of the registry."""
    from PySide6.QtCore import QSettings
    from gzero.gui import app

    def settings(org, name):
        return QSettings(str(tmp_path / "settings" / f"{org}-{name}.ini"), QSettings.IniFormat)

    monkeypatch.setattr(app, "QSettings", settings)
    return settings("GZero", "GZero")
