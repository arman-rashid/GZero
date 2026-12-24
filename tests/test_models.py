"""I-V models, piezo lock-in, EGaIn, thermopower, figure export and the Origin output."""

import os
import sys
from unittest.mock import MagicMock

import numpy as np
import pytest
from scipy.signal import fftconvolve

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gzero import G0, egain as eg, figures, iv, ivmodels as ivm, modulation as md, origin, style, thermo as th  # noqa: E402
from gzero.conversion import Recording  # noqa: E402


def sweeps(n=20000, amplitude=1.5):
    t = np.arange(n) / 1e4
    return amplitude * (2 / np.pi) * np.arcsin(np.sin(2 * np.pi * 2 * t))


def recording(G, z):
    return Recording("m", 1e4, G, z, 0.1, None)


# I-V curves

def test_no_bias_samples():
    assert iv.split_sweeps(np.array([]), np.array([]), iv.IVSettings()) == []


def test_constant_bias_is_not_a_sweep():
    V = np.round(sweeps() / 0.05) * 0.05          # staircase: every maximum is a flat step
    curves = iv.split_sweeps(V, V * 1e-9, iv.IVSettings())
    assert len(curves) == 9
    assert all(np.ptp(c.V) >= 0.05 for c in curves)


def test_missing_current_does_not_blank_the_mean():
    V = sweeps()
    I = ivm.slm_current(V, 0.8, 0.02)
    full = iv.mean_curve(iv.split_sweeps(V, I, iv.IVSettings()))["backward"][1]
    J = I.copy()
    J[1250:3750] = np.nan                         # one whole backward sweep missing
    m = iv.mean_curve(iv.split_sweeps(V, J, iv.IVSettings()))["backward"][1]
    np.testing.assert_allclose(m, full, rtol=1e-6, atol=1e-15)


def test_low_bias_conductance_with_missing_samples():
    V = np.linspace(-1, 1, 201)
    I = 1e-3 * G0 * V
    I[100] = np.nan
    assert ivm.low_bias_conductance(V, I) == pytest.approx(1e-3)
    assert np.isnan(ivm.low_bias_conductance(V, V * np.nan))


def test_nothing_to_fit():
    V = np.linspace(-1, 1, 100)
    assert not ivm.fit_slm(V, V * 0, ivm.IVModelSettings()).ok
    assert ivm.most_probable_curve([iv.IVCurve(0, "forward", V, V * np.nan)], ivm.IVModelSettings()) is None
    assert ivm.analyse([], ivm.IVModelSettings(), iv.mean_curve).summary_lines() == []


# single-level model

@pytest.mark.parametrize("T", [0.0, 300.0])
@pytest.mark.parametrize("method", ["trust region", "Levenberg-Marquardt"])
def test_fit_finds_known_parameters(T, method):
    V = np.linspace(-1.2, 1.2, 150)
    s = ivm.IVModelSettings(temperature=T, fit_method=method, fit_asymmetry=True)
    f = ivm.fit_slm(V, ivm.slm_current(V, 0.7, 0.015, 0.05, 1, T), s)
    assert (f.eps0, f.Gamma, f.a) == pytest.approx((0.7, 0.015, 0.05), rel=1e-4)


def grid_reference(V, eps0, Gamma, a, T, step, e_min, e_max):
    """The integral over the whole grid with a plain fftconvolve, as in version 1.5."""
    h = step * 1e-3
    E = np.arange(e_min, e_max + h / 2, h)
    tr = Gamma ** 2 / ((E - eps0) ** 2 + Gamma ** 2)
    C = np.concatenate([[0.0], np.cumsum(0.5 * (tr[1:] + tr[:-1]) * h)])
    kT = ivm.KB_EV * T
    if kT > 0:
        half = min(int(np.ceil(40 * kT / h)), len(E) // 2 - 1)
        u = np.arange(-half, half + 1) * h
        w = 1.0 / (4 * kT * np.cosh(u / (2 * kT)) ** 2) * h
        C = fftconvolve(C, w / w.sum(), mode="same")
    return G0 * (np.interp(V / 2 - a * V, E, C) - np.interp(-V / 2 - a * V, E, C))


@pytest.mark.parametrize("T, a, vmax, lim", [(300, 0, 1, 10), (300, 0.1, 1, 10), (0, 0.1, 1, 10), (4, 0, 1, 10),
                                             (300, 0, 1, 1.2), (300, 0, 3, 1.2)])
def test_energy_grid_window(T, a, vmax, lim):
    V = np.linspace(-vmax, vmax, 61)
    I = ivm.slm_current_grid(V, 0.8, 0.02, a, 1, T, 0.05, -lim, lim)
    ref = grid_reference(V, 0.8, 0.02, a, T, 0.05, -lim, lim)
    np.testing.assert_allclose(I, ref, atol=1e-11 * np.abs(ref).max())


# piezo modulation

def test_constant_piezo_has_no_modulation():
    rec = recording(np.full(40000, 1e-4), np.full(40000, 3.7))
    with pytest.raises(ValueError, match="No piezo modulation"):
        md.lockin(rec, md.ModulationSettings())
    noisy = recording(10 ** (-4 + 0.1 * np.random.default_rng(0).standard_normal(40000)), np.full(40000, 3.7))
    assert len(md.lockin(noisy, md.ModulationSettings(f_mod=100))["beta"]) == 0


def test_lockin_windows():
    t = np.arange(20000) / 1e4
    z = 0.05 * np.sin(2 * np.pi * 200 * t) + 0.1 * t
    G = np.exp(-9 - 5 * z + 0.02 * np.random.default_rng(1).standard_normal(len(t)))
    r = md.lockin(recording(G, z), md.ModulationSettings(f_mod=200))
    assert len(r["beta"]) == 100
    assert np.median(r["beta"]) == pytest.approx(5, rel=0.02)
    # one window worked out by hand with polyfit, as in version 1.5
    sl = slice(600, 800)
    ref = np.exp(-2j * np.pi * 200 * t[sl])
    amp = [2 * np.mean((y - np.polyval(np.polyfit(t[sl], y, 1), t[sl])) * ref.conj()) for y in (z[sl], np.log(G[sl]))]
    assert r["beta"][3] == pytest.approx(-(amp[1] / amp[0]).conjugate().real, rel=1e-9)
    assert r["amp_z"][3] == pytest.approx(abs(amp[0]), rel=1e-9)
    assert r["t"][3] == pytest.approx(0.07)


# EGaIn

def egain_set(junctions, length=None, **kw):
    return eg.analyse(eg.Dataset("d", junctions, length), eg.EGaInSettings(fit_slm=False, **kw))


@pytest.fixture(scope="module")
def js():
    return eg.simulate(8, p_short=0, seed=1)


def test_zero_current_is_left_out(js):
    r = egain_set(js, v_step=0.025)               # grid points between J(0) = 0 and the first bias
    assert np.nanmin(r.mu) > -10
    assert np.isnan(r.mu[r.at(0.025)])
    np.testing.assert_allclose(r.mu[r.at(0.05)], egain_set(js).mu[r.at(0.05) // 2])


def test_last_bias_survives_rounding(js):
    r = egain_set([eg.Junction(j.name, j.V * (1 - 1e-15), j.J) for j in js])
    np.testing.assert_allclose(r.mu, egain_set(js).mu)


def test_hold_before_the_first_sweep(js):
    held = [eg.Junction(j.name, np.r_[np.zeros(6), j.V], np.r_[np.full(6, 1e-9), j.J]) for j in js]
    assert len(egain_set(held).logJ) == len(egain_set(js).logJ)


def test_split_sweeps_with_repeated_values():
    V = np.array([0, 1, 1, 2, 3, 3, 2, 2, 1, 0, -1.0])
    assert eg.split_sweeps(V) == [(0, 6), (5, 11)]


def test_one_junction_has_no_confidence_interval(js):
    r = egain_set(js[:1])
    assert np.isnan(r.ci).all() and np.isfinite(r.mu).any()


def test_rectification_is_reported_at_the_grid_bias(js):
    text = "\n".join(egain_set(js, v_report=0.47).summary_lines())
    assert "at +0.45 V" in text and "log R at 0.45 V" in text


def test_gauss_fit_does_not_run_away():
    rng = np.random.default_rng(0)
    for _ in range(300):
        v = rng.normal(-3, 0.4, 4)
        assert eg.gauss_fit(v)[1] <= np.ptp(v) + 0.1 + 1e-9


def test_file_without_numbers(tmp_path):
    p = tmp_path / "empty.txt"
    p.write_text("V\tI\n" + "nan\tnan\n" * 5)
    with pytest.raises(ValueError):
        eg.load_junctions(str(p), eg.EGaInSettings())


def test_beta():
    sets = [egain_set(eg.simulate(30, length=L, seed=L), float(L)) for L in (10, 12, 14, 16)]
    b = eg.fit_beta(sets, 0.5)
    assert abs(b["beta"] - 0.9) < 3 * b["beta_err"] and b["v"] == 0.5


def test_beta_needs_two_lengths(js):
    assert eg.fit_beta([egain_set(js, 10.0), egain_set(js, 10.0)], 0.5) is None
    assert eg.fit_beta([], 0.5) is None


def test_beta_compares_the_same_bias():
    sets = [egain_set(eg.simulate(10, length=L, seed=L), float(L)) for L in (10, 12, 14)]
    short = [eg.Junction(j.name, j.V[np.abs(j.V) < 0.31], j.J[np.abs(j.V) < 0.31])
             for j in eg.simulate(10, length=14, seed=14)]
    b = eg.fit_beta(sets[:2] + [egain_set(short, 14.0)], 0.5)
    assert b["v"] == pytest.approx(0.3)
    assert b["beta"] == pytest.approx(eg.fit_beta(sets, 0.3)["beta"], rel=1e-3)


# thermopower

def thermo_set(files, **kw):
    return th.analyse(th.ThermoDataset("d", files), th.ThermoSettings(**{"bootstrap": 20, **kw}))


def test_seebeck():
    r = thermo_set(th.simulate(S=12.0, seed=3))
    assert abs(r.S - 12) < 3 * r.S_err


def test_one_temperature_difference():
    r = thermo_set(th.simulate(dTs=(10.0,)))
    text = "\n".join(r.summary_lines())
    assert r.S == pytest.approx(-r.v_peak[0] / 10)
    assert "V/dT" in text and "nan" not in text
    assert np.isnan(thermo_set(th.simulate(dTs=(0.0,))).S)


def test_no_minus_zero_kelvin():
    f = th.ThermoFile("a", np.random.default_rng(0).standard_normal(100), np.full(100, -0.2))
    assert "dT = 0 K" in thermo_set([f]).summary_lines()[1]


# figure files

def line_panel(name, bad=False):
    def draw(fig, ax):
        if bad:
            raise ValueError("boom")
        ax.plot([0, 1], [0, 1])
        ax.set_xlabel(r"log(G/G$_0$) $\beta$")
    return style.Panel(name, draw)


SMALL = style.FigureSettings(dpi=100)


def test_failed_figures_do_not_stop_the_export(tmp_path):
    (tmp_path / "x_a.pdf").mkdir()                # cannot be written, like a pdf open in a viewer
    (tmp_path / "x_d.png").mkdir()
    with pytest.raises(RuntimeError, match="boom") as err:
        style.export_panels([line_panel("a"), line_panel("b", True), line_panel("c"), line_panel("d")],
                            str(tmp_path), "x", SMALL)
    assert "x_a.pdf" in str(err.value) and "x_d.png" in str(err.value)
    assert {p.name for p in tmp_path.iterdir() if p.is_file()} == {"x_a.png", "x_c.pdf", "x_c.png", "x_d.pdf"}


def test_png_same_as_savefig(tmp_path):
    from matplotlib.figure import Figure
    files = style.export_panels([line_panel("a")], str(tmp_path), "x", SMALL)
    assert [os.path.basename(f) for f in files] == ["x_a.pdf", "x_a.png"]
    with style.nature_style(SMALL):
        fig = Figure(figsize=(SMALL.width_in(), SMALL.width_in() * 0.78), layout="constrained")
        fig.export = True
        line_panel("a").draw(fig, fig.add_subplot(111))
        fig.savefig(tmp_path / "ref.png", dpi=100, bbox_inches="tight", pad_inches=0.02)
    assert (tmp_path / "ref.png").read_bytes() == (tmp_path / "x_a.png").read_bytes()


def test_export_leaves_global_settings_alone(tmp_path):
    import matplotlib as mpl
    from fontTools.subset import Options
    rc, tables = dict(mpl.rcParams), list(Options._drop_tables_default)
    with pytest.raises(RuntimeError):
        style.export_panels([line_panel("b", True)], str(tmp_path), "x", SMALL)
    assert dict(mpl.rcParams) == rc and Options._drop_tables_default == tables


def test_format_list():
    assert style.FigureSettings(formats="PNG; .jpeg, png, doc").format_list() == ["png", "jpeg"]
    assert style.FigureSettings(formats="").format_list() == ["pdf"]


def test_save_figure_keeps_dots_in_names(tmp_path):
    from matplotlib.figure import Figure
    names = [os.path.basename(style.save_figure(Figure(), str(tmp_path / n))[0]) for n in ("s_0.5V_run", "b.png")]
    assert names == ["s_0.5V_run.png", "b.png"]


# Origin, with a stand-in for originpro

@pytest.fixture
def op(monkeypatch):
    fake = MagicMock()
    fake.po.LT_get_var.return_value = 600.0
    monkeypatch.setitem(sys.modules, "originpro", fake)
    monkeypatch.setattr(origin, "unavailable_reason", lambda: None)
    return fake


def test_origin_category_axis():
    p = style.Panel("bars", lambda fig, ax: ax.bar(["quiet", "flickering"], [40, 60]))
    d = origin.draw_panels([p], SMALL)[0]
    assert [lab[1] for lab in d.xticklabels] == ["quiet", "flickering"]


def test_origin_goes_on_after_a_bad_panel(op):
    with pytest.raises(RuntimeError, match="b: boom"):
        origin.send([("tab", "x", [line_panel("a"), line_panel("b", True), line_panel("c")])], SMALL, "p.opju")
    assert op.new_graph.call_count == 2
    op.save.assert_called_once_with("p.opju")
    op.detach.assert_called_once()


def test_origin_restored_when_saving_fails(op):
    op.save.side_effect = OSError("disk full")
    with pytest.raises(OSError):
        origin.send([("tab", "x", [line_panel("a")])], SMALL, "p.opju")
    assert any(c.args == ("@SDO = __gz_sdo;",) for c in op.lt_exec.call_args_list)
    op.detach.assert_called_once()


def test_panels_of_small_results(tmp_path, js):
    V = np.linspace(-1, 1, 200)
    curves = iv.split_sweeps(V, ivm.slm_current(V, 0.8, 0.02), iv.IVSettings())
    models = ivm.analyse(curves, ivm.IVModelSettings(), iv.mean_curve)
    panels = figures.iv(curves, iv.IVSettings(), iv.iv_hist2d, iv.mean_curve) \
        + figures.iv_models(models, ivm.slm_current, ivm.fowler_nordheim) \
        + figures.egain(egain_set(js[:1]), None, ivm.slm_current) \
        + figures.thermo(thermo_set(th.simulate(dTs=(10.0,), traces=5)))
    fs = style.FigureSettings(formats="png", dpi=60)
    assert len(style.export_panels(panels, str(tmp_path), "x", fs)) == len(panels)
