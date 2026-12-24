"""Trace statistics: histograms, junctions, change points, clustering, blinking, events, noise."""

import os
import sys

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gzero import (analysis as an, blinking as bk, changepoints as cp, clustering as cl, events as ev,  # noqa: E402
                   junctions as jn, noise as nz, simulation as sim, stationarity as st, traces as tr)

FS = 1e4


def trace(logG, z=None, fs=FS, index=0):
    y = np.asarray(logG, float)
    z = np.arange(len(y)) * 2e-4 if z is None else np.asarray(z, float)
    return tr.Trace(index, "break", "test", 0, len(y), z, y, fs)


def molecular(seed=0, level=-3.3):
    rng = np.random.default_rng(seed)
    y = np.r_[np.full(300, 0.2), np.linspace(0.2, -3, 30), level + rng.normal(0, 0.05, 1500),
              np.linspace(level - 0.1, -6, 600)]
    return trace(y, index=seed)


def hold(n=1500, level=-3.0, noise=0.02, seed=0, fs=FS):
    return trace(level + np.random.default_rng(seed).normal(0, noise, n), fs=fs, index=seed)


@pytest.fixture(scope="module")
def simulated():
    rec = sim.simulate(sim.SimulationSettings(n_cycles=80, hold_s=0.3))
    traces, holds = tr.extract_traces(rec, tr.SegmentSettings())
    return tr.selected(traces), holds


# Histograms and peaks

@pytest.mark.parametrize("kw", [{"g_min": 1.0, "g_max": -6.0}, {"g_min": 1.0, "g_max": 1.0}])
def test_reversed_histogram_range_is_named(kw):
    with pytest.raises(ValueError, match="log G max"):
        an.hist1d([molecular()], an.HistSettings(**kw))


@pytest.mark.parametrize("kw", [{"z_bins": 0}, {"z_min": 2.0, "z_max": 0.0}])
def test_bad_distance_axis_is_named(kw):
    with pytest.raises(ValueError, match="Distance max"):
        an.hist2d([molecular()], an.HistSettings(**kw))


def test_bin_index_follows_np_histogram():
    e = np.linspace(-6, 0.5, 131)
    x = np.r_[np.random.default_rng(0).uniform(-7, 1.5, 5000), e, np.nan, np.nextafter(e, -9)]
    i = an.bin_index(x, e)
    ok = (i >= 0) & (i < len(e) - 1)
    assert np.array_equal(np.bincount(i[ok], minlength=len(e) - 1), np.histogram(x[np.isfinite(x)], e)[0])


def test_fit_peaks_guesses():
    x = np.linspace(-5, -1, 400)
    y = 10 * np.exp(-0.5 * ((x + 3.5) / 0.2) ** 2) + 6 * np.exp(-0.5 * ((x + 2) / 0.2) ** 2)
    for guesses in ([-3.4], [-3.4, -0.5], None):         # too few, one outside the range, automatic
        peaks, *_ = an.fit_peaks(x, y, -4.5, -1.5, 2, guesses)
        assert [p.center for p in peaks] == pytest.approx([-3.5, -2.0], abs=1e-3)
    with pytest.raises(ValueError):
        an.fit_peaks(x, y, -4.5, -1.5, 0)


def test_tunnelling_decay():
    z = np.arange(400) * 1e-3
    good = trace(-1 - 5 * z, z)
    stuck = trace(np.linspace(-1, -5, 400), np.zeros(400))       # piezo channel without a signal
    r = an.tunnelling_decay([good, stuck], -5, -1)
    assert r["n"] == 1
    assert r["beta_median"] == pytest.approx(5 * np.log(10))


def test_line_slope_is_polyfit():
    rng = np.random.default_rng(0)
    x, y = np.sort(rng.random(200)) + 3, rng.random(200)
    assert an.line_slope(x, y) == pytest.approx(np.polyfit(x, y, 1)[0], rel=1e-9)


# Junction statistics

def test_no_flat_point_is_no_junction():
    blank = trace(np.linspace(0, -6, 300))
    r = jn.analyse([blank, molecular()], jn.JunctionSettings(min_plateau=0))
    assert r.junction.tolist() == [False, True]
    assert "nan" not in " ".join(r.summary_lines())
    with pytest.raises(ValueError):
        jn.analyse([blank], jn.JunctionSettings(slope_window=0))


def test_yield_and_change_points_of_simulated_traces(simulated):
    traces, _ = simulated
    s = sim.SimulationSettings()
    y, se = jn.analyse(traces, jn.JunctionSettings()).yield_()
    assert abs(y - s.p_molecule) < 3 * se
    r = cp.analyse(traces, cp.ChangePointSettings())
    assert np.median([x.logG_plateau for x in r.significant()]) == pytest.approx(s.molecule_logG, abs=0.15)
    assert len(cp.level_histogram(r)[1])


# Change points

def exhaustive(y, penalty, m, sg):
    n = len(y)
    F, last = np.full(n + 1, np.inf), np.zeros(n + 1, int)
    F[0] = -penalty
    for t in range(m, n + 1):
        v = [F[a] + (np.sum((y[a:t] - y[a:t].mean()) ** 2) / sg ** 2 + penalty) for a in range(t - m + 1)]
        last[t] = int(np.argmin(v))
        F[t] = v[last[t]]
    cps, t = [], n
    while t > 0:
        t = last[t]
        if t > 0:
            cps.append(int(t))
    return cps[::-1]


def test_pelt_is_exact():
    """94 is a series where pruning without the min_size delay missed the best segmentation."""
    for k in [94, *range(25)]:
        r = np.random.default_rng(k)
        n = int(r.integers(30, 120))
        y = np.cumsum(r.normal(0, 1, n) * (r.random(n) < 0.1)) + r.normal(0, 0.3, n)
        m = int(r.integers(2, 12))
        assert cp.pelt(y, 2 * np.log(n), m, 0.3) == exhaustive(y, 2 * np.log(n), m, 0.3), k


def test_pelt_with_pruning_on_a_long_series():
    y = np.repeat([-2.5, -3.5, -3.0, -4.5], 150) + np.random.default_rng(0).normal(0, 0.05, 600)
    assert cp.pelt(y, 2 * np.log(600), 5, 0.05) == [150, 300, 450]


def test_two_plateaus():
    y = np.r_[np.full(1600, -2.9), np.full(1600, -3.9)] + np.random.default_rng(0).normal(0, 0.05, 3200)
    f = cp.steps(trace(y), cp.ChangePointSettings())
    assert f.levels == pytest.approx([-2.9, -3.9], abs=0.01)
    assert f.lengths == pytest.approx([0.32, 0.32], abs=0.005)


def test_straight_line_has_no_rupture():
    for slope in (0.0, -0.4):
        r = cp.rupture(trace(-3 + slope * np.arange(500) * 2e-4), cp.ChangePointSettings())
        assert r.F == 0 and not r.significant


def test_change_point_window_edges():
    jump = trace([0.0, 0.0, -9.0, -9.0])           # crosses the whole window between two points
    r = cp.analyse([jump, trace([-3.0])], cp.ChangePointSettings(min_points=0))
    assert not r.ruptures
    with pytest.raises(ValueError):
        cp.analyse([molecular()], cp.ChangePointSettings(g_high=-5.5, g_low=-2.0))


# Clustering

@pytest.mark.parametrize("n", [3, 4])
def test_as_many_clusters_as_traces(n):
    r = cl.run([molecular(k, -3 - 0.3 * k) for k in range(n)], cl.ClusterSettings(n_clusters=n))
    assert sorted(r.labels) == list(range(n))
    assert np.isnan(r.silhouette)


def test_cluster_scan_matches_single_runs(simulated):
    traces = simulated[0]
    r = cl.run(traces, cl.ClusterSettings(k_scan=(2, 4)), scan_k=True)
    assert sorted(r.k_scan) == [2, 3, 4]
    for k, v in r.k_scan.items():
        assert cl.run(traces, cl.ClusterSettings(n_clusters=k)).silhouette == v


def test_cluster_range_reversed():
    with pytest.raises(ValueError, match="low to high"):
        cl.run([molecular(k) for k in range(4)], cl.ClusterSettings(g_min=1, g_max=-5))


# Blinking

def recording(n, blinks, fs=FS):
    y = np.full(n, -5.2)
    for a, b, level in blinks:
        y[a:b] = level
    return y + np.random.default_rng(0).normal(0, 0.05, n)


def test_short_last_block_does_not_lift_the_baseline():
    n = 10030                                             # 1.003 s, ends inside a blink
    y = recording(n, [(9300, 9500, -3.5), (9995, n, -3.5)])
    blinks, _, base, _ = bk.detect(y, FS, bk.BlinkSettings())
    assert np.all(np.abs(base + 5.2) < 0.1)
    assert len(blinks) == 1 and blinks[0].duration_s == pytest.approx(0.02, abs=1e-3)


def test_off_time_does_not_span_a_rejected_blink():
    y = recording(20000, [(3000, 3300, -3.5), (5000, 5500, 0.0), (7000, 7300, -3.5), (9000, 9300, -3.5)])
    r = bk.analyse([(y, FS)], bk.BlinkSettings())
    assert r.rejected == 1 and len(r.blinks) == 3
    assert r.off_times == pytest.approx([0.17], abs=2e-3)


def test_aligned_histogram_with_two_sampling_rates():
    y = recording(10000, [(3000, 3300, -3.5)])            # a 30 ms blink, at 10 kHz and at 20 kHz
    r = bk.analyse([(y, FS), (np.repeat(y, 2), 2 * FS)], bk.BlinkSettings())
    t, g, H = r.aligned
    assert np.allclose(H.sum(axis=1), 1)
    level = H @ g
    assert level[(t > 2) & (t < 28)] == pytest.approx(-3.5, abs=0.2)
    assert level[(t > 33) & (t < 49)] == pytest.approx(-5.2, abs=0.2)


def test_blink_edge_settings():
    y = recording(10000, [(3000, 3300, -3.5)])
    assert bk.analyse([(y, FS)], bk.BlinkSettings(align_before_ms=0, align_after_ms=0)).aligned == ()
    assert not bk.analyse([(np.zeros(0), FS)], bk.BlinkSettings()).blinks


def test_simulated_blinks():
    y, fs, truth = bk.simulate(seed=1)
    r = bk.analyse([(y, fs)], bk.BlinkSettings())
    assert len(r.blinks) > 0.9 * len(truth)
    assert r.peak[0] == pytest.approx(-3.5, abs=0.05)
    assert abs(r.tau_on[0] - 0.02) < 3 * r.tau_on[1]
    assert abs(r.tau_off[0] - 0.1) < 3 * r.tau_off[1]


# Events

def test_event_kinds_and_dt():
    rng = np.random.default_rng(0)
    step = np.r_[np.full(2500, 1e-3), np.full(2500, 3e-3)]
    flat = np.full(5000, 1e-3)
    segs = [trace(np.log10(g * (1 + rng.normal(0, 0.01, 5000)))) for g in (step, flat)]
    r = ev.analyse(segs, ev.EventSettings())
    assert r.kinds.tolist() == ["mechanical", "quiet"]
    assert abs(r.events[0].index - 2500) < 10
    with pytest.raises(ValueError, match="dt"):
        ev.analyse(segs, ev.EventSettings(dt_s=0))


def test_time_histogram_counts():
    holds = [hold(1000 + 37 * k, seed=k) for k in range(4)]
    s = ev.EventSettings(t_bins=50)
    _, _, H, mp, _ = ev.time_histogram(holds, s)
    te, ge = np.linspace(0, 1111 / FS, 51), np.linspace(-7, 0, 211)
    ref = sum(np.histogram2d(h.t, h.logG, [te, ge])[0] for h in holds) / 4
    assert np.array_equal(H, ref)
    assert np.nanmedian(mp) == pytest.approx(-3, abs=0.02)


# Stationarity

def test_adf_lag_and_statistic():
    """Against a plain least-squares search over the lags (AIC)."""
    for seed in range(5):
        x = np.random.default_rng(seed).normal(size=300)
        x = np.cumsum(x) if seed % 2 else x
        dx, maxlag = np.diff(x), int(np.ceil(12 * 3 ** 0.25))
        aic = []
        for lag in range(maxlag + 1):
            y = dx[maxlag:]
            X = np.column_stack([np.ones(len(y)), x[maxlag:-1]] + [dx[maxlag - j:len(dx) - j]
                                                                  for j in range(1, lag + 1)])
            res = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
            aic.append(len(y) * np.log(res @ res / len(y)) + 2 * X.shape[1])
        r = st.adfuller(x)
        assert r.usedlag == int(np.argmin(aic))
        assert (r.pvalue < 0.05) == (seed % 2 == 0)


# Flicker noise

def test_kurtosis_and_theil_sen_match_scipy():
    rng = np.random.default_rng(0)
    g = 10 ** rng.normal(-3, 0.1, 1500)
    assert nz._kurtosis(g) == pytest.approx(float(stats.kurtosis(g)), rel=1e-12)
    assert np.isnan(nz._kurtosis(np.full(100, 1e-3)))
    for decimals in (12, 1):                              # without and with ties
        x = np.round(rng.normal(-3, 0.5, 300), decimals)
        y = np.round(1.5 * x + rng.normal(0, 0.3, 300), decimals)
        r = nz.theil_sen(x, y)
        ref = stats.theilslopes(y, x, alpha=0.95)
        assert (r["slope"], r["intercept"], *r["ci95"]) == pytest.approx(tuple(ref), rel=1e-12)


def test_trim_longer_than_the_hold():
    ns = nz.NoiseSettings(cut_initial_ms=0, cut_final_ms=15, window_ms=0)
    assert nz._windows_from(hold(100), ns) == []          # 10 ms hold, 15 ms trimmed


def test_one_short_hold_does_not_stop_the_analysis():
    ns = nz.NoiseSettings(cut_initial_ms=0, window_ms=0, f_lo=100, f_hi=1000)
    good = [hold(1500, seed=k) for k in range(5)]
    r = nz.analyse([hold(18)] + good, ns)
    assert len(r.accepted()) == 5
    assert r.rejected_counts() == {"too short for the frequency band": 1}
    assert np.isfinite(r.alpha)
    with pytest.raises(ValueError, match="fewer than 2 frequency points"):
        nz.analyse([hold(18)], ns)


def test_mean_psd_does_not_depend_on_the_order_of_the_holds():
    holds = [hold(400, seed=99)] + [hold(1400 + 10 * k, seed=k) for k in range(12)]
    ns = nz.rashid2025_settings()
    a, b = nz.analyse(holds, ns), nz.analyse(holds[::-1], ns)
    assert np.array_equal(a.freqs, b.freqs)
    assert a.alpha == pytest.approx(b.alpha, rel=1e-9)


def test_band_from_zero_hertz():
    assert np.isfinite(nz.analyse([hold()], nz.NoiseSettings(f_lo=0, window_ms=0)).alpha)


def test_window_below_the_subtracted_floor_is_rejected():
    holds = [hold(level=lv, noise=1e-4 if k % 4 == 0 else 0.02, seed=k)
             for k, lv in enumerate(np.linspace(-4, -2, 40))]
    holds += [hold(level=-5.5, noise=0.3, seed=100 + k) for k in range(5)]
    ns = nz.NoiseSettings(subtract_floor=True, bootstrap=0)
    r = nz.analyse(holds, ns)
    G, NP = r.arrays()
    assert r.rejected_counts()["noise below the floor"] > 0
    assert NP.min() > 1e-20                                # it was 2e-308 and ruined the fit
    assert nz.scaling_exponent(G, NP, ns)["n_ols"] == pytest.approx(2, abs=0.15)


def scaling_data(n):
    rng = np.random.default_rng(0)
    G = 10 ** rng.normal(-3, 0.4, n)
    return G, G ** 1.5 * 10 ** rng.normal(0, 0.1, n)


def test_scaling_exponent():
    r = nz.scaling_exponent(*scaling_data(400), nz.NoiseSettings(bootstrap=50, n_step=0.1))
    for key in ("n_ols", "n_tse", "n_fit"):
        assert r[key] == pytest.approx(1.5, abs=0.06)


def test_scaling_exponent_says_which_estimator_was_used():
    data = scaling_data(100)
    r = nz.scaling_exponent(*data, nz.NoiseSettings(bootstrap=0, estimator="2D Gaussian", n_min=2.5, n_step=0.25))
    assert np.isnan(r["n_fit"]) and r["n_best"] == r["n_tse"]
    assert r["estimator"].startswith("Theil-Sen")
    for kw in ({"n_step": 0}, {"n_min": 3, "n_max": 1}):
        with pytest.raises(ValueError, match="n scan"):
            nz.scaling_exponent(*data, nz.NoiseSettings(**kw))


def test_bell_needs_more_points_than_parameters():
    x = np.random.default_rng(0).normal(-3, 0.4, 5)       # took 10 s per fit
    assert not nz.fit_bell(x, 1.5 * x, 1.0)[0].ok


def test_simulated_noise_exponent(simulated):
    ns = nz.NoiseSettings(g_min=-5.0, g_max=-2.0, bootstrap=0, n_step=0.25)
    r = nz.analyse(simulated[1], ns)
    sc = nz.scaling_exponent(*r.arrays(), ns)
    assert abs(sc["n_tse"] - 1.5) < 0.25
