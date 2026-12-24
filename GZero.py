"""Start script for the GUI.

Run it directly, or use the exe made by build_exe.py.
"GZero.exe --selftest report.txt" runs everything on simulated data
without opening a window and writes a short report. I use it to check a
fresh build. "--parts io,noise" runs only these parts (names: PARTS below),
"--jobs 1" runs the parts one after the other instead of side by side.
"""

import os
import sys
from functools import lru_cache


# Self-test. Every part returns (report lines, plots); the plots are exported as files too.

@lru_cache(maxsize=1)
def _traces():
    from gzero import simulation as sim, traces as tr
    rec = sim.simulate(sim.SimulationSettings(n_cycles=120, second_molecule_logG=-2.2, p_second=0.4))
    T, H = tr.extract_traces(rec, tr.SegmentSettings())
    return rec, T, H, tr.selected(T)


@lru_cache(maxsize=1)
def _peaks():
    from gzero import analysis as an
    x, y = an.hist1d(_traces()[3], an.HistSettings())
    peaks, *_ = an.fit_peaks(x, y, -4.5, -1.5, 2)
    return x, y, peaks


def part_histograms():
    from gzero import analysis as an, figures
    rec, T, H, good = _traces()
    lines = [f"traces {len(T)} selected {len(good)} holds {len(H)}"]
    x, y, peaks = _peaks()
    lines.append("peaks " + ", ".join(f"{p.center:.2f}" for p in peaks))
    zc, gc, H2 = an.hist2d(good, an.HistSettings())
    return lines, [figures.histogram_1d(x, y, "per trace", "All accepted", len(good)),
                   figures.histogram_2d(zc, gc, H2, "per trace")]


def part_clustering():
    import numpy as np
    from gzero import clustering as cl
    res = cl.run(_traces()[3], cl.ClusterSettings(n_clusters=3), scan_k=True)
    return [f"clusters {np.bincount(res.labels).tolist()} silhouette {res.silhouette:.3f}"], []


def part_noise():
    from gzero import figures, noise as nz
    H = _traces()[2]
    ns = nz.morris2025_settings(nz.NoiseSettings(g_min=-5.0, g_max=-1.0))
    r = nz.analyse(H, ns)
    G, NP = r.arrays()
    sc = nz.scaling_exponent(G, NP, ns)
    return ([f"noise accepted {len(G)} n_TSE {sc['n_tse']:.3f} n_OLS {sc['n_ols']:.3f} (truth 1.5)"],
            figures.noise(r, sc, ns, H[0], 0))


def part_junctions():
    from gzero import figures, junctions as jn
    jr = jn.analyse(_traces()[3], jn.JunctionSettings())
    return ([f"junction yield {100 * jr.yield_()[0]:.1f} % "
             "(70 % molecular; the -2.2 class sits at the window edge)"], figures.junctions(jr))


def part_iv():
    import numpy as np
    from gzero import figures, iv, ivmodels as ivm
    from gzero.conversion import Recording
    lines = []
    t = np.arange(20000) / 1e4
    V = 1.5 * (2 / np.pi) * np.arcsin(np.sin(2 * np.pi * 2 * t))
    I = ivm.slm_current(V, 0.8, 0.02)
    curves = iv.curves_from_recording(Recording("iv", 1e4, np.full(len(t), 1e-3), None, V, I), iv.IVSettings())
    lines.append(f"iv curves {len(curves)}")
    mr = ivm.analyse(curves, ivm.IVModelSettings(), iv.mean_curve)
    f = mr.mean["forward"][2]
    lines.append(f"SLM eps0 {f.eps0:.3f} eV Gamma {1e3 * f.Gamma:.1f} meV (truth 0.800, 20.0); "
                 f"eps0 from V_t {np.nanmedian(mr.eps_tvs):.3f} eV")
    s3 = ivm.rashid2025_settings()
    Vg = np.linspace(-1, 1, 81)
    f3 = ivm.fit_slm(Vg, ivm.slm_current(Vg, 1.10, 0.0113, 0, 1, 300), s3, grid=True)
    lines.append(f"SLM 300 K energy grid + LM: eps0 {f3.eps0:.3f} eV Gamma {1e3 * f3.Gamma:.2f} meV (truth 1.100, 11.30)")
    return lines, figures.iv_models(mr, ivm.slm_current, ivm.fowler_nordheim)


def part_dwell():
    from gzero import analysis as an
    dw = an.dwell_time_ms(_peaks()[2][0], 1 / an.HistSettings().bins_per_decade, _traces()[0].fs)
    return [f"dwell time of the first peak {dw:.1f} ms per trace"], []


def part_events():
    from gzero import events as evm, figures
    H = _traces()[2]
    er = evm.analyse(H, evm.EventSettings(source="holds"))
    return ([f"events in holds: {int(er.n_flicker.sum())} flickers, {int(er.n_mechanical.sum())} mechanical"],
            figures.events(er, None, evm.time_histogram(H, evm.EventSettings())))


def part_egain():
    from gzero import egain as eg, figures, ivmodels as ivm
    sets = [eg.analyse(eg.Dataset(f"C{L}", eg.simulate(length=L, seed=L), L), eg.EGaInSettings()) for L in (10, 14, 18)]
    b = eg.fit_beta(sets, -0.5)
    return ([f"EGaIn beta {b['beta']:.3f} +/- {b['beta_err']:.3f} (truth 0.9), "
             f"yield {sets[0].n_working}/{sets[0].n_junctions}"], figures.egain(sets[0], b, ivm.slm_current))


def part_thermo():
    from gzero import figures, thermo as th
    tr_ = th.analyse(th.ThermoDataset("sim", th.simulate(S=10.0, seed=0)), th.ThermoSettings(bootstrap=20))
    return [f"thermopower S {tr_.S:.2f} +/- {tr_.S_err:.2f} uV/K (truth 10)"], figures.thermo(tr_)


def part_io():
    """Reading files: EGaIn column pairs, TDMS in pieces, dual-stage columns, every table format."""
    import tempfile as _tf
    import numpy as np
    from gzero import G0, egain as eg, simulation as sim, traces as tr
    lines = []
    with _tf.TemporaryDirectory() as tmp:
        js = eg.simulate(n_junctions=3, length=12, seed=1, p_short=0)
        cols = [c for j in js for c in (j.V, j.J * eg.EGaInSettings().area())]
        np.savetxt(os.path.join(tmp, "pairs.txt"), np.column_stack(cols), delimiter="\t")
        jp = eg.load_junctions(os.path.join(tmp, "pairs.txt"), eg.EGaInSettings(layout=eg.LAYOUTS[1]))
    lines.append(f"EGaIn column pairs: {len(jp)} junctions from one file")
    # a big file read in pieces must give the same traces as the whole file
    from nptdms import TdmsWriter, ChannelObject
    from gzero import streaming as stm, conversion as cv0
    srec = sim.simulate(sim.SimulationSettings(n_cycles=30, seed=7))
    with _tf.TemporaryDirectory() as tmp:
        tp = os.path.join(tmp, "s.tdms")
        with TdmsWriter(tp) as wr:
            props = {"wf_increment": 1.0 / srec.fs}
            for a0 in range(0, srec.n, 200_000):
                sl = slice(a0, a0 + 200_000)
                wr.write_segment([ChannelObject("BJRawData", "M_E1", np.full(len(srec.G[sl]), 0.1), properties=props),
                                  ChannelObject("BJRawData", "M_i1a", srec.G[sl] * G0 * 0.1 / 1e-5,
                                                properties={**props, "scale_factor": 1e-5}),
                                  ChannelObject("BJRawData", "U_Piezo", srec.piezo[sl], properties=props)])
        ccs = cv0.ConversionSettings(amplifier="single stage")
        full = cv0.load_recordings(tp, None, ccs)[0]
        tf_, hf_ = tr.extract_traces(full, tr.SegmentSettings())
        light = stm.load_streamed(tp, ccs, stm.StreamSettings(chunk_s=15, margin_s=8, overview_points=5000))
        ts_, hs_ = stm.stream_traces(light, tr.SegmentSettings())
        same = [(x.start, x.stop) for x in tf_] == [(x.start, x.stop) for x in ts_] and len(hf_) == len(hs_)
    lines.append(f"TDMS read in pieces: {len(ts_)} traces, {len(hs_)} holds, same as the whole file: {same}")
    if not same:
        raise AssertionError("reading in pieces changed the traces")
    from gzero import bj_io, conversion as cv
    logG = np.linspace(0.5, -6, 5000)
    Vb = 0.1 + 0.01 * np.sin(np.arange(5000) / 50)
    I = 10 ** logG * G0 * Vb
    table = bj_io.ColumnTable("dual", {"Ia": np.clip(I / 1e-5, -10.5, 10.5), "Ib": np.clip(I / 1e-9, -10, 10),
                                       "V": Vb})
    rec = cv.table_to_recordings(table, cv.ColumnSettings(
        amplifier="dual stage", current_a_column="Ia", current_b_column="Ib", current_scale_a=1e-5,
        current_scale_b=1e-9, b_saturation=9.99, voltage_column="V", piezo_column=""))[0]
    err = np.max(np.abs(np.log10(rec.G) - logG))
    import igor2.packed  # noqa: F401 - must be bundled for .pxp files
    lines.append(f"dual-stage columns max error {err:.1e} decades, igor2 ok")
    # every table format gives the same columns
    import gzip
    import h5py
    import scipy.io as sio
    import pandas as pd
    I1, z1 = 10 ** np.linspace(-1, -6, 400) * G0 * 0.1, np.linspace(0, 1, 400)
    fmts = []
    with _tf.TemporaryDirectory() as tmp:
        P = lambda n: os.path.join(tmp, n)  # noqa: E731
        with gzip.open(P("a.txt.gz"), "wt") as fh:
            np.savetxt(fh, np.c_[I1, z1], delimiter="\t", header="I\tz", comments="")
        pd.DataFrame({"I": I1, "z": z1}).to_excel(P("a.xlsx"), index=False)
        sio.savemat(P("a.mat"), {"I": I1, "z": z1, "fs": 1e4})
        np.savez(P("a.npz"), I=I1, z=z1, fs=1e4)
        with h5py.File(P("a.h5"), "w") as f5:
            f5["I"], f5["z"] = I1, z1
            f5.attrs["fs"] = 1e4
        with open(P("a.lvm"), "w") as fh:
            fh.write("LabVIEW Measurement\t\n***End_of_Header***\t\n\nDelta_X\t1e-4\t1e-4\n***End_of_Header***\t\n"
                     "X_Value\tI\tz\tComment\n")
            fh.writelines(f"{k * 1e-4:g}\t{a_:.8e}\t{b_:.6f}\n" for k, (a_, b_) in enumerate(zip(I1, z1)))
        cs1 = cv.ColumnSettings(current_a_column="I", piezo_column="z")
        for n_ in ("a.txt.gz", "a.xlsx", "a.mat", "a.npz", "a.h5", "a.lvm"):
            r1 = cv.load_recordings(P(n_), cs1)[0]
            if np.max(np.abs(np.log10(r1.G) - np.linspace(-1, -6, 400))) > 1e-5:
                raise AssertionError(f"{n_} read wrongly")
            fmts.append(n_.split(".", 1)[1])
    lines.append("file formats read correctly: " + ", ".join(fmts))
    return lines, []


def part_blinking():
    from gzero import blinking as bk, figures
    yb, fsb, truth = bk.simulate(seed=1)
    br = bk.analyse([(yb, fsb)], bk.BlinkSettings())
    return ([f"blinking: {len(br.blinks)} of {len(truth)} blinks, log G {br.peak[0]:.3f} (truth -3.5), "
             f"tau_on {1e3 * br.tau_on[0]:.1f} ms (truth 20), tau_off {1e3 * br.tau_off[0]:.0f} ms (truth 100)"],
            figures.blinking(br))


def part_changepoints():
    import numpy as np
    from gzero import changepoints as cpt, figures
    cr = cpt.analyse(_traces()[3], cpt.ChangePointSettings())
    gp = np.median([x.logG_plateau for x in cr.significant()])
    return ([f"change points: {len(cr.significant())} of {len(cr.ruptures)} traces rupture from a plateau, "
             f"median plateau log G {gp:.2f}"], figures.changepoints(cr, None, cpt.level_histogram(cr)))


# in the order of the report
PARTS = {"histograms": part_histograms, "clustering": part_clustering, "noise": part_noise,
         "junctions": part_junctions, "iv": part_iv, "dwell": part_dwell, "events": part_events,
         "egain": part_egain, "thermo": part_thermo, "io": part_io, "blinking": part_blinking,
         "changepoints": part_changepoints}


def run_part(name) -> dict:
    """One part: its report lines, the sizes of its figure files and the error, if there was one."""
    import tempfile
    import traceback
    out = {"lines": [], "sizes": [], "error": None}
    try:
        out["lines"], panels = PARTS[name]()
        if panels:
            from gzero import style
            with tempfile.TemporaryDirectory() as tmp:
                files = style.export_panels(panels, tmp, "selftest", style.FigureSettings())
                out["sizes"] = [os.path.getsize(f) for f in files]
    except Exception:  # noqa: BLE001 - the built program has no console: report in the file
        out["error"] = traceback.format_exc()
    return out


def run_part_process(name) -> dict:
    """run_part in a new process: this program (script or exe) started with --selftest-part."""
    import json
    import subprocess
    import tempfile
    me = [sys.executable] if getattr(sys, "frozen", False) else [sys.executable, os.path.abspath(__file__)]
    try:
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "part.json")
            p = subprocess.run([*me, "--selftest-part", name, path], stdin=subprocess.DEVNULL,
                               stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
            if p.returncode == 0:
                with open(path, encoding="utf-8") as fh:
                    return json.load(fh)
        error = f"The process stopped with exit code {p.returncode}.\n{p.stderr.decode(errors='replace')}"
    except (OSError, ValueError) as exc:
        error = f"The process could not be run: {exc}\n"
    return {"lines": [], "sizes": [], "error": error}


def selftest(report_path, parts=None, jobs=None):
    """Run the parts (default: all) and write the report. Returns the exit code."""
    names = [n for n in PARTS if parts is None or n in parts]
    unknown = [n for n in parts or [] if n not in PARTS]
    if unknown or not names:
        results, names = [], []
        failed = [f"unknown part: {', '.join(unknown)} (parts: {', '.join(PARTS)})\n"]
    else:
        if jobs is None:
            jobs = min(6, (os.cpu_count() or 1) // 2)
        if jobs > 1 and len(names) > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(jobs) as pool:
                # slow ones first
                order = sorted(names, key=lambda n: n not in ("noise", "iv", "thermo", "egain", "changepoints"))
                done = dict(zip(order, pool.map(run_part_process, order)))
            results = [done[n] for n in names]
        else:
            results = [run_part(n) for n in names]
        failed = [f"part {n}:\n{r['error']}" for n, r in zip(names, results) if r["error"]]
    lines = [x for r in results for x in r["lines"]]
    sizes = [x for r in results for x in r["sizes"]]
    if sizes:
        ok = all(s > 1000 for s in sizes)
        lines.append(f"figures {len(sizes)} files, all non-empty: {ok}")
        if not ok:
            failed.append("empty figure files\n")
    if failed:
        lines = ["SELFTEST FAILED", *failed, *lines]
    else:
        lines.append("SELFTEST OK")
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return 1 if failed else 0


def selftest_main(argv):
    import argparse
    import json
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", metavar="REPORT", nargs="?", const="selftest.txt")
    p.add_argument("--parts", type=lambda s: [n.strip() for n in s.split(",") if n.strip()])
    p.add_argument("--jobs", type=int)
    p.add_argument("--selftest-part", nargs=2, metavar=("PART", "RESULT"), help=argparse.SUPPRESS)
    a = p.parse_args(argv)
    if a.selftest_part:
        name, path = a.selftest_part
        res = run_part(name)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(res, fh)
        return 0
    return selftest(a.selftest, a.parts, a.jobs)


if __name__ == "__main__":
    # make the package importable no matter where this file is started from
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    if len(sys.argv) > 1 and sys.argv[1].startswith("--selftest"):
        sys.exit(selftest_main(sys.argv[1:]))
    from gzero.gui.app import main

    sys.exit(main())
