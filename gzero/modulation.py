"""Piezo modulation: lock-in of ln G and z at the modulation frequency.

beta = -d ln G / dz. For tunnelling that's about 2 kappa, on a molecular
plateau it's small.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

from .conversion import Recording


@dataclass
class ModulationSettings:
    f_mod: float = 0.0          # Hz; 0 = detect from the piezo spectrum
    periods_per_window: int = 4
    f_search_min: float = 10.0  # Hz, search range for automatic detection
    g_min: float = -6.0         # only report windows with mean log G in range
    g_max: float = 1.0
    displacement_ratio: float = 1.0   # junction nm per piezo nm

    def to_dict(self) -> dict:
        return asdict(self)


def spectrum(x: np.ndarray, fs: float):
    x = np.asarray(x, float) - np.mean(x)
    w = np.hanning(len(x))
    F = np.fft.rfft(x * w)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    amp = 2.0 * np.abs(F) / np.sum(w)
    return f, amp


def detect_frequency(piezo: np.ndarray, fs: float, f_min: float = 10.0,
                     min_peak_ratio: float = 20.0) -> float:
    """Strongest spectral line above f_min; 0 if there is no clear line.

    The piezo ramps and holds give a dense comb of harmonics that falls off
    with frequency, so a real modulation must stand out min_peak_ratio
    times above the spectrum in its own neighbourhood (not just globally).
    """
    n = min(len(piezo), int(fs * 2))  # 2 s is plenty
    f, a = spectrum(np.diff(piezo[:n]), fs)   # differentiate: suppress the ramps
    idx = np.flatnonzero(f >= f_min)
    if len(idx) < 10:
        return 0.0
    i = idx[np.argmax(a[idx])]
    lo, hi = max(idx[0], i - 60), min(len(a), i + 61)
    neighbours = np.r_[a[lo:max(lo, i - 3)], a[min(hi, i + 4):hi]]
    if len(neighbours) == 0 or a[i] == 0 or a[i] < min_peak_ratio * np.median(neighbours):
        return 0.0
    return float(f[i])


def lockin(rec: Recording, ms: ModulationSettings, start: int = 0, stop: int | None = None):
    """Return dict with per-window time, mean log G, amplitude of z and ln G, beta."""
    if rec.piezo is None:
        raise ValueError("Piezo modulation analysis needs a piezo channel.")
    stop = rec.n if stop is None else stop
    z = np.asarray(rec.piezo[start:stop], float) * ms.displacement_ratio
    lnG = np.log(np.clip(rec.G[start:stop], 1e-12, None))
    fm = ms.f_mod or detect_frequency(z, rec.fs, ms.f_search_min)
    if fm <= 0:
        raise ValueError("No piezo modulation was found in this recording (no clear spectral line). "
                         "Enter the modulation frequency if you know it.")
    per = rec.fs / fm
    w = max(8, int(round(ms.periods_per_window * per)))
    k = len(z) // w                       # whole windows, one per row
    n = k * w
    t = np.arange(n) / rec.fs
    c = np.cos(2 * np.pi * fm * t).reshape(k, w)
    s = np.sin(2 * np.pi * fm * t).reshape(k, w)
    x = np.arange(w) - (w - 1) / 2

    def demodulate(y):
        """Mean and complex amplitude at f_mod of every window, after taking out a straight line."""
        y = y[:n].reshape(k, w)
        m = y.mean(axis=1)
        y = y - m[:, None] - np.outer(y @ x / (x @ x), x)
        return m, 2 * np.mean(y * c, axis=1) + 2j * np.mean(y * s, axis=1)

    _, zc = demodulate(z)
    lg, gc = demodulate(lnG)
    lg = lg / np.log(10)
    # an amplitude at the rounding error of z means that the piezo stood still in that window
    still = 1e-12 * np.nanmax(np.abs(z), initial=0.0)
    keep = (lg >= ms.g_min) & (lg <= ms.g_max) & (np.abs(zc) > still)
    lg, zc, gc = lg[keep], zc[keep], gc[keep]
    ratio = gc / zc
    res = {"t": (start + np.flatnonzero(keep) * w + w / 2) / rec.fs, "logG": lg, "amp_z": np.abs(zc),
           "amp_lnG": np.abs(gc), "beta": -ratio.real,      # sign: G drops when z increases -> beta > 0
           "phase": np.degrees(np.angle(ratio))}
    res["f_mod"] = fm
    return res
