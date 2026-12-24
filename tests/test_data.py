"""Reading files, conversion, trace cutting, streaming and export."""

import gzip
import json
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from gzero import G0, bj_io, conversion as cv, export as ex, simulation as sim, streaming as stm, traces as tr

ROWS = "1.5e-5\t2.5\n1.4e-5\t2.6\n1.3e-5\t2.7\n"
I3, Z3 = [1.5e-5, 1.4e-5, 1.3e-5], [2.5, 2.6, 2.7]


def table(folder, name, content):
    p = os.path.join(str(folder), name)
    with open(p, "wb") as fh:
        fh.write(content if isinstance(content, bytes) else content.encode("utf-8"))
    return bj_io.read_table(p)


def check(t, **cols):
    assert t.names == list(cols)
    for k, v in cols.items():
        np.testing.assert_allclose(t.columns[k], v, rtol=1e-12)


@pytest.fixture(scope="module")
def rec():
    return sim.simulate(sim.SimulationSettings(n_cycles=12, seed=3))


# Text files

@pytest.mark.parametrize("enc", ["utf-8", "utf-8-sig", "utf-16", "cp1252"])
def test_encodings(tmp_path, enc):
    check(table(tmp_path, "a.txt", ("I (\u00b5A)\tz\n" + ROWS).encode(enc)), **{"I (\u00b5A)": I3, "z": Z3})


def test_byte_order_mark_keeps_first_row(tmp_path):
    check(table(tmp_path, "a.txt", ROWS.encode("utf-8-sig")), **{"0": I3, "1": Z3})


@pytest.mark.parametrize("sep", ["\t", ";", " "])
def test_decimal_comma(tmp_path, sep):
    txt = ("I\tz\n" + ROWS).replace(".", ",").replace("\t", sep)
    check(table(tmp_path, "a.txt", txt), I=I3, z=Z3)


def test_comma_separated(tmp_path):
    check(table(tmp_path, "a.csv", "I,z\n" + ROWS.replace("\t", ",")), I=I3, z=Z3)
    check(table(tmp_path, "b.csv", '"I","z"\n"1.0","2.0"\n"3.0","4.0"\n'), I=[1, 3], z=[2, 4])


@pytest.mark.parametrize("end", ["1.2E-", "1.2e-5\t2.", "1.2e-5\t-"])
def test_file_cut_off_in_the_last_line(tmp_path, end):
    t = table(tmp_path, "a.txt", ROWS + end)
    np.testing.assert_allclose(t.get("0")[:3], I3)
    np.testing.assert_allclose(t.get("1")[:3], Z3)


def test_text_between_numbers_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="OVLD"):
        table(tmp_path, "a.txt", "1\t2\n1\tOVLD\n1\t2\n1\t2\n")


def test_text_column(tmp_path):
    check(table(tmp_path, "a.txt", "1\t2\tRetract\n3\t4\tHold\n"), **{"0": [1, 3], "1": [2, 4]})


def test_empty_columns_keep_the_numbering(tmp_path):
    t = table(tmp_path, "a.txt", "1\tnan\t3\n1\tnan\t4\n")
    np.testing.assert_array_equal(t.get("2"), [3, 4])
    t = table(tmp_path, "a.txt", "Ia\tIb\tz\nnan\t2\t3\nnan\t3\t4\n")
    np.testing.assert_array_equal(t.get("Ib"), [2, 3])
    np.testing.assert_array_equal(t.get("1"), [2, 3])
    check(table(tmp_path, "a.txt", "1\t2\t\n3\t4\t\n"), **{"0": [1, 3], "1": [2, 4]})


@pytest.mark.parametrize("txt", ["", "I\tz\n", "only text\nin this file\n"])
def test_no_numbers(tmp_path, txt):
    with pytest.raises(ValueError, match="No numeric data"):
        table(tmp_path, "a.txt", txt)


def test_long_header_and_gzip(tmp_path):
    check(table(tmp_path, "a.txt", "# remark\n" * 80 + "I\tz\n" + ROWS), I=I3, z=Z3)
    check(table(tmp_path, "A.TXT.GZ", gzip.compress(("I\tz\n" + ROWS).encode())), I=I3, z=Z3)


LVM = "LabVIEW Measurement\t\n***End_of_Header***\t\n\n"
SEG = "Delta_X\t1.0E-4\n***End_of_Header***\t\nX_Value\tI\tz\tComment\n"


def test_lvm_decimal_comma(tmp_path):
    t = table(tmp_path, "a.lvm", LVM + SEG.replace("1.0", "1,0") + "0,0\t1,5\t2,5\n0,0001\t1,6\t2,6\n")
    check(t, I=[1.5, 1.6], z=[2.5, 2.6], time=[0, 1e-4])
    assert t.fs == pytest.approx(1e4)


def test_lvm_without_x_values(tmp_path):
    check(table(tmp_path, "a.lvm", LVM + SEG + "\t1.5\t2.5\n\t1.6\t2.6\n"), I=[1.5, 1.6], z=[2.5, 2.6])


def test_lvm_comment(tmp_path):
    t = table(tmp_path, "a.lvm", LVM + SEG + "0\t1.5\t2.5\tstart\n1e-4\t1.6\t2.6\n")
    check(t, I=[1.5, 1.6], z=[2.5, 2.6], time=[0, 1e-4])


@pytest.mark.parametrize("n", [10, 700])
def test_lvm_segments(tmp_path, n):
    seg = [SEG + "".join(f"{k * 1e-4:g}\t{s}\t{k}\n" for k in range(n)) for s in (1, 2)]
    t = table(tmp_path, "a.lvm", LVM + "\n".join(seg))
    np.testing.assert_array_equal(t.get("I"), np.repeat([1, 2], n))
    np.testing.assert_array_equal(t.get("z"), np.tile(np.arange(n), 2))


# Other tables

def test_excel_with_remarks(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    wb = openpyxl.Workbook()
    for row in (["I", "z", "note"], [1.0, 2.0, "a"], [3.0, 4.0, None], [5.0, 6.0, "b"]):
        wb.active.append(row)
    p = str(tmp_path / "a.xlsx")
    wb.save(p)
    check(bj_io.read_table(p), I=[1, 3, 5], z=[2, 4, 6])


def test_matlab_text_is_no_column(tmp_path):
    h5py = pytest.importorskip("h5py")
    p = str(tmp_path / "a.h5")
    with h5py.File(p, "w") as f:
        f["I"] = np.arange(5.0)
        d = f.create_dataset("a", data=np.frombuffer("sample".encode("utf-16-le"), np.uint16))
        d.attrs["MATLAB_class"] = np.bytes_("char")
    check(bj_io.read_table(p), I=np.arange(5.0))


def test_excel_lock_files_are_not_listed(tmp_path):
    for n in ("a.xlsx", "~$a.xlsx"):
        (tmp_path / n).write_bytes(b"")
    assert [os.path.basename(p) for p in bj_io.list_data_files(str(tmp_path))] == ["a.xlsx"]


# Columns -> Recording

def columns(rec, **extra):
    return bj_io.ColumnTable("t", {"I": rec.current.copy(), "z": rec.piezo.copy(), **extra})


COLS = dict(current_a_column="I", piezo_column="z")


@pytest.mark.parametrize("where", [[-1], [40000], [0, 1, 2]])
def test_missing_piezo_values(rec, where):
    full = tr.extract_traces(cv.table_to_recordings(columns(rec), cv.ColumnSettings(**COLS))[0], tr.SegmentSettings())
    t = columns(rec)
    t.columns["z"][where] = np.nan
    r = cv.table_to_recordings(t, cv.ColumnSettings(**COLS))[0]
    got = tr.extract_traces(r, tr.SegmentSettings())
    assert len(full[0]) == 12
    assert [len(x) for x in got] == [len(x) for x in full]


def test_time_column_with_few_digits(rec):
    t = np.arange(rec.n) / rec.fs
    for col in (np.round(t, 3), np.r_[t[:-1], np.nan]):
        r = cv.table_to_recordings(columns(rec, t=col), cv.ColumnSettings(**COLS, time_column="t", fs=5000))[0]
        assert r.fs == pytest.approx(rec.fs, rel=1e-3)


def test_column_without_numbers(rec):
    t = columns(rec, bad=np.full(rec.n, np.nan))
    with pytest.raises(ValueError, match="no numbers"):
        cv.table_to_recordings(t, cv.ColumnSettings(current_a_column="bad", piezo_column="z"))


# Conductance and filters

def test_negative_bias():
    I = 10.0 ** np.linspace(-10, -7, 7)
    pos = cv.currents_to_conductance(I, None, 0.1, 1e5, amplifier="single stage")[0]
    neg = cv.currents_to_conductance(-I, None, -0.1, 1e5, amplifier="single stage")[0]
    np.testing.assert_allclose(pos, I / (0.1 - I * 1e5) / G0)
    np.testing.assert_array_equal(pos, neg)
    # the resistor carries the whole bias: saturated for both signs
    for s in (1, -1):
        assert cv.currents_to_conductance(np.array([s * 2e-6]), None, s * 0.1, 1e5, amplifier="single stage")[0] == 100


def test_moving_average_with_missing_samples():
    x = np.sin(np.arange(300) / 20)
    fs = cv.FilterSettings("moving average", 3)
    ref = cv.apply_filter(x, fs)
    y = x.copy()
    y[100] = np.nan
    y[200:220] = np.nan
    out = cv.apply_filter(y, fs)
    ok = np.r_[0:97, 104:197, 223:300]
    np.testing.assert_allclose(out[ok], ref[ok], atol=1e-12)
    assert np.isnan(out).sum() == 14                # windows without any sample
    assert out[100] == pytest.approx(np.mean(np.delete(x[97:104], 3)))


@pytest.mark.parametrize("side", [1, 11, 12, 40])
def test_median_filter_unchanged(rec, side):
    from scipy.ndimage import median_filter
    x = rec.G[:20000]
    np.testing.assert_array_equal(cv.apply_filter(x, cv.FilterSettings("median", side)),
                                  median_filter(x, 2 * side + 1, mode="nearest"))


# Traces

def _merge_short_runs(state, min_len):
    """The merging written as a loop over the short runs."""
    for _ in range(10):
        starts, stops, vals = tr._runs(state)
        short = np.flatnonzero((stops - starts) < min_len)
        if len(short) == 0 or len(vals) == 1:
            break
        for k in short:
            left = stops[k - 1] - starts[k - 1] if k > 0 else -1
            right = stops[k + 1] - starts[k + 1] if k + 1 < len(vals) else -1
            state[starts[k]:stops[k]] = vals[k - 1] if left >= right else vals[k + 1]
    return [(int(a), int(b), int(c)) for a, b, c in zip(*tr._runs(state))]


def test_piezo_segments_same_as_loop():
    from scipy.ndimage import uniform_filter1d
    rng = np.random.default_rng(0)
    checked = 0
    for _ in range(60):
        n = int(rng.integers(3, 3000))
        z = np.cumsum(np.repeat(rng.choice([-1, 0, 1], n // 20 + 1), 20)[:n]) + rng.normal(0, rng.choice([0, 0.5, 5]), n)
        ss = tr.SegmentSettings(min_segment_ms=float(rng.choice([1, 5, 30])), smooth_ms=1.0)
        xs = uniform_filter1d(uniform_filter1d(z, 11, mode="nearest"), 11, mode="nearest")
        v = np.gradient(xs) * 1e4
        lim = ss.hold_fraction * np.percentile(np.abs(v), 90)
        if lim <= 0:
            continue
        state = np.where(np.abs(v) > lim, np.sign(v), 0).astype(int)
        assert tr.piezo_segments(z, 1e4, ss) == _merge_short_runs(state, int(ss.min_segment_ms * 1e-3 * 1e4))
        checked += 1
    assert checked > 40


@pytest.mark.parametrize("n", [0, 1, 2, 9])
def test_tiny_recordings(n):
    r = cv.Recording("x", 1e4, np.ones(n), np.arange(n, dtype=float))
    for method in ("piezo", "threshold"):
        assert tr.extract_traces(r, tr.SegmentSettings(method=method))[0] == []


# TDMS

def write_tdms(path, rec, extra=(), block=50_000, **channels):
    from nptdms import ChannelObject, TdmsWriter
    data = {"M_E1": np.full(rec.n, 0.1), "M_i1a": rec.current / 1e-5, "U_Piezo": rec.piezo, **channels}
    with TdmsWriter(path) as w:
        for a in range(0, rec.n, block):
            w.write_segment([ChannelObject("BJRawData", k, v[a:a + block], properties={
                "wf_increment": 1 / rec.fs, "scale_factor": 1e-5 if k == "M_i1a" else 1.0}) for k, v in data.items()])
        if extra:
            w.write_segment([ChannelObject(*e) for e in extra])
    return path


CS = cv.ConversionSettings(amplifier="single stage")


def test_tdms_odd_small_groups(tmp_path, rec):
    p = write_tdms(str(tmp_path / "a.tdms"), rec, extra=[
        ("Events", "EventTime", np.array([], float)), ("Setup", "0", ["Piezo", "Off"]), ("Setup", "1", ["x"])])
    r = cv.load_recordings(p, None, CS)[0]
    np.testing.assert_allclose(r.G, rec.G, rtol=1e-9)
    assert r.events == [] and r.meta["setup"] == {"Piezo": "Off"}


def test_tdms_empty_channel_is_ignored(tmp_path, rec):
    p = write_tdms(str(tmp_path / "a.tdms"), rec, M_i1b=np.array([], float))
    assert cv.load_recordings(p, None, cv.ConversionSettings())[0].n == rec.n


def test_tdms_without_samples(tmp_path, rec):
    none = np.array([], float)
    p = write_tdms(str(tmp_path / "a.tdms"), rec, M_E1=none, M_i1a=none, U_Piezo=none)
    with pytest.raises(ValueError, match="no samples"):
        cv.load_recordings(p, None, CS)


def test_tdms_files_are_closed(tmp_path, rec, monkeypatch):
    p = write_tdms(str(tmp_path / "a.tdms"), rec)
    td = bj_io.tdms_info(p)
    os.rename(p, p + "x")                           # fails on Windows while the file is open
    os.rename(p + "x", p)
    np.testing.assert_array_equal(td.channels["U_Piezo"], rec.piezo)    # still readable

    def broken(groups):
        raise RuntimeError("bad group")
    monkeypatch.setattr(bj_io, "_small_groups", broken)
    with pytest.raises(RuntimeError) as err:        # err keeps the traceback, and with it the reader, alive
        bj_io.TdmsReader(p)
    os.rename(p, p + "x")
    assert err


def test_tdms_lazy_load_same_as_complete(tmp_path, rec):
    p = write_tdms(str(tmp_path / "a.tdms"), rec)
    a, b = cv.load_recordings(p, None, CS)[0], cv.tdms_to_recording(bj_io.read_tdms(p), CS)
    for k in ("G", "piezo", "bias", "current"):
        np.testing.assert_array_equal(getattr(a, k), getattr(b, k))
    assert a.fs == b.fs == rec.fs


def test_tdms_conductance_with_nan(tmp_path, rec):
    g = rec.G * G0
    g[30000:30050] = np.nan                         # 0/0 at zero bias
    p = write_tdms(str(tmp_path / "a.tdms"), rec, G=g)
    cs = cv.ConversionSettings(conductance_channel="G", conductance_filter=cv.FilterSettings("moving average", 2))
    r = cv.load_recordings(p, None, cs)[0]
    assert np.isfinite(r.logG()).all()


@pytest.mark.parametrize("chunk,margin", [(7, 8), (20, 6), (100, 60)])
def test_streaming_same_as_whole_file(tmp_path, rec, chunk, margin):
    p = write_tdms(str(tmp_path / "a.tdms"), rec)
    ss = tr.SegmentSettings(use="both")
    whole = tr.extract_traces(cv.load_recordings(p, None, CS)[0], ss)
    light = stm.load_streamed(p, CS, stm.StreamSettings(chunk_s=chunk, margin_s=margin, overview_points=5000))
    pieces = stm.stream_traces(light, ss)
    for a, b in zip(whole, pieces):
        assert [(x.index, x.kind, x.start, x.stop) for x in a] == [(x.index, x.kind, x.start, x.stop) for x in b]
        for x, y in zip(a, b):
            np.testing.assert_allclose(x.logG, y.logG, atol=1e-9)
            np.testing.assert_allclose(x.z, y.z, atol=1e-9)


# Export

def _trace(name="a"):
    return tr.Trace(3, "break", name, 0, 4, np.array([0, 0.1, 1 / 3, 2]), np.array([0, -1e-7, -2.123456789, -6]), 1e4)


def test_save_traces_text(tmp_path):
    t = _trace("\u6837\u54c1 1")
    with open(ex.save_traces(str(tmp_path), [t]), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    assert lines[1:] == [f"3\t{t.rec_name}\t{z:.6g}\t{y:.6g}" for z, y in zip(t.z, t.logG)]


def test_config_is_valid_json(tmp_path):
    p = ex.save_config(str(tmp_path), "a", {"b": np.bool_(True), "x": np.float64("nan"), "y": np.array([1, np.inf])})

    def bad(c):
        raise AssertionError(c)
    with open(p) as fh:
        d = json.load(fh, parse_constant=bad)
    assert d["b"] is True and d["x"] is None and d["y"] == [1, None]


def test_failed_save_keeps_the_old_file(tmp_path):
    folder = str(tmp_path)
    p = ex.save_traces(folder, [_trace()])
    with open(p, "rb") as fh:
        before = fh.read()
    broken = _trace()
    broken.logG = None
    with pytest.raises(AttributeError):
        ex.save_traces(folder, [_trace(), broken])
    with open(p, "rb") as fh:
        assert fh.read() == before
    assert os.listdir(folder) == [os.path.basename(p)]


def test_cvr_round_trip(tmp_path, rec):
    p = str(tmp_path / "a.cvr")
    bj_io.write_cvr(p, cv.back_calculated_current(rec), rec.piezo)
    r = cv.load_recordings(p)[0]
    np.testing.assert_allclose(r.G, rec.G, rtol=1e-4)
    assert os.listdir(str(tmp_path)) == ["a.cvr"]


@pytest.mark.parametrize("missing", [[], [0], [3], [40], [99], [20, 21, 60], [96]])
@pytest.mark.parametrize("deriv", [0, 1])
def test_savgol_with_missing_samples(missing, deriv):
    from scipy.signal import savgol_filter
    y = np.cumsum(np.random.default_rng(0).normal(size=100))
    clean = savgol_filter(y, 11, 2, deriv=deriv)
    y[missing] = np.nan
    out = cv.savgol(y, 11, 2, deriv)
    near = np.array([any(abs(i - m) <= 5 for m in missing) for i in range(100)], bool)
    near[:5] |= any(m < 11 for m in missing)
    near[-5:] |= any(m > 88 for m in missing)
    assert np.array_equal(np.isnan(out), near)
    assert np.allclose(out[~near], clean[~near], rtol=0, atol=1e-12)
