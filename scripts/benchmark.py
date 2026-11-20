#!/usr/bin/env python3
"""Multi-core steady-state throughput benchmark on 10 O2 segments around GW170817.

Measures filtering throughput across N worker processes (default: all physical cores)
over GPS 1187007488-1187009872 (4,160 s of valid H1+L1 strain) using the full
171,828-template aligned-spin BNS bank.
"""
import argparse
import gc
import json
import multiprocessing as mp
import os
import tempfile
import time

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

import numpy as np

GPS_START = 1187007488
GPS_END = 1187009872
VALID_DET_TIME_S = 4160.0  # 10 segments x 208 s valid x 2 detectors
SWEEP_THRESHOLDS = [7.0, 6.75, 6.5, 6.25, 6.0, 5.75, 5.5, 5.25, 5.0]


def _clear_caches():
    try:
        import matchedfilter.gatechain as gc_mod
        for name in (
            "_SIGNAL_CACHE", "_NOISE_CACHE", "_SIGNAL_RECORDS", "_NOISE_RECORDS",
            "_SIMILAR", "_FEATURES", "_KEPT", "_CAND_CACHE", "_CHOICE_CACHE",
            "_OFFSET_CACHE", "_PLAN_CACHE", "_BOUND_PRICE_CACHE", "_PRICE_CACHE",
        ):
            obj = getattr(gc_mod, name, None)
            if hasattr(obj, "clear"):
                obj.clear()
    except Exception:
        pass
    gc.collect()


def _partition_roots(bank_path, n_workers):
    from pycbc.waveform.bank import RatioFilterBank

    bank = RatioFilterBank(
        bank_path,
        filter_length=524289,
        delta_f=1.0 / 512.0,
        dtype=np.complex64,
        low_frequency_cutoff=20.0,
    )
    tops = [int(x) for x in bank.top_indices]
    counts = []
    for t in tops:
        _, grps = bank.build_children(t)
        counts.append(sum(len(fi) for fi, _, _ in grps.values()))
    loads = [0] * n_workers
    assign = [[] for _ in range(n_workers)]
    for idx in np.argsort(counts)[::-1]:
        w = int(np.argmin(loads))
        assign[w].append(tops[idx])
        loads[w] += counts[idx]
    return assign, sum(counts)


def _load_segments(data_dir):
    import pycbc
    import pycbc.fft
    import pycbc.psd
    import pycbc.scheme
    import pycbc.strain
    import pycbc.types.optparse
    from pycbc.filter.matched_filter_ratio import MatchedFilterRatioControl
    from pycbc.vetoes.chain import SignalConsistencyChain

    parser = argparse.ArgumentParser()
    pycbc.add_common_pycbc_options(parser)
    pycbc.strain.insert_strain_option_group_multi_ifo(parser)
    pycbc.strain.StrainSegments.insert_segment_option_group_multi_ifo(parser)
    pycbc.psd.insert_psd_option_group_multi_ifo(parser)
    pycbc.scheme.insert_processing_option_group(parser)
    pycbc.fft.insert_fft_option_group(parser)
    SignalConsistencyChain.insert_option_group(parser)
    MatchedFilterRatioControl.insert_option_group(parser)
    parser.add_argument("--keep-loudest-interval", type=float, default=None)
    parser.add_argument("--keep-loudest-num", type=int, default=None)
    parser.add_argument("--keep-loudest-log-chirp-window", type=float, default=None)
    parser.add_argument("--keep-loudest-stat", type=str, default="newsnr")

    argv = [
        "--channel-name", "H1:STRAIN", "L1:STRAIN",
        "--frame-cache", f"H1:{os.path.join(data_dir, 'h1.cache')}",
        f"L1:{os.path.join(data_dir, 'l1.cache')}",
        "--gps-start-time", str(GPS_START),
        "--gps-end-time", str(GPS_END),
        "--pad-data", "8",
        "--strain-high-pass", "15",
        "--sample-rate", "2048",
        "--segment-length", "512",
        "--segment-start-pad", "288",
        "--segment-end-pad", "16",
        "--allow-zero-padding",
        "--taper-data", "1",
        "--psd-estimation", "median",
        "--psd-segment-length", "16",
        "--psd-segment-stride", "8",
        "--psd-inverse-length", "16",
        "--invpsd-trunc-method", "hann",
        "--psd-num-segments", "63",
        "--psdvar-segment", "8",
        "--psdvar-short-segment", "0.25",
        "--psdvar-long-segment", "512",
        "--psdvar-psd-duration", "8",
        "--psdvar-psd-stride", "4",
        "--psdvar-low-freq", "20",
        "--psdvar-high-freq", "480",
        "--autogating-threshold", "50",
        "--autogating-cluster", "0.5",
        "--autogating-width", "0.25",
        "--autogating-taper", "0.25",
        "--autogating-pad", "16",
        "--processing-scheme", "mkl",
    ]
    args = parser.parse_args(argv)
    instruments = ["H1", "L1"]
    pycbc.strain.verify_strain_options_multi_ifo(args, parser, instruments)
    pycbc.strain.StrainSegments.verify_segment_options_multi_ifo(args, parser, instruments)
    pycbc.psd.verify_psd_options_multi_ifo(args, parser, instruments)
    pycbc.scheme.verify_processing_options(args, parser)
    pycbc.fft.verify_fft_options(args, parser)

    ctx = pycbc.scheme.from_cli(args)
    ctx.__enter__()
    pycbc.fft.from_cli(args)

    gwstrain = pycbc.strain.from_cli_multi_ifos(
        args, instruments, None, dyn_range_fac=pycbc.DYN_RANGE_FAC
    )
    strain_segments = pycbc.strain.StrainSegments.from_cli_multi_ifos(
        args, gwstrain, instruments
    )
    sample_rate = gwstrain["H1"].sample_rate
    flen = strain_segments["H1"].freq_len
    delta_f = strain_segments["H1"].delta_f
    segments = {ifo: strain_segments[ifo].fourier_segments() for ifo in instruments}
    del strain_segments
    pycbc.psd.associate_psds_to_multi_ifo_segments(
        args, segments, gwstrain, flen, delta_f, 20.0, instruments,
        dyn_range_factor=pycbc.DYN_RANGE_FAC, precision="single",
    )

    ifo_opts, psd_vars, gating_infos = {}, {}, {}
    for ifo in instruments:
        opt = pycbc.types.optparse.copy_opts_for_single_ifo(args, ifo)
        opt.ifo = ifo
        ifo_opts[ifo] = opt
        psd_vars[ifo] = pycbc.psd.calc_filt_psd_variation(
            gwstrain[ifo], 8.0, 0.25, 512.0, 8.0, 4.0, "median", 20.0, 480.0
        )
        gating_infos[ifo] = getattr(gwstrain[ifo], "gating_info", None)
    del gwstrain
    gc.collect()
    return {
        "ctx": ctx,
        "segments": segments,
        "sample_rate": sample_rate,
        "flen": flen,
        "delta_f": delta_f,
        "ifo_opts": ifo_opts,
        "psd_vars": psd_vars,
        "gating_infos": gating_infos,
    }


def _flush_triggers(trigs, wfup, ctrl, bank, wstate, tmp_hdf, out_types, names):
    import pycbc.events
    import pycbc.psd

    t0 = time.perf_counter()
    cwin = int(1.0 * wstate["sample_rate"])
    if os.path.exists(tmp_hdf):
        os.remove(tmp_hdf)

    for i, ifo in enumerate(("H1", "L1")):
        opt = wstate["ifo_opts"][ifo]
        mgr = pycbc.events.EventManager(
            opt,
            names,
            [out_types[n] for n in names],
            psd=None,
            gating_info=wstate["gating_infos"][ifo],
        )
        mgr.ifo = ifo
        mgr.non_threshold_time = ctrl.followup_window if wfup[ifo] else 0.0
        data = trigs[ifo]
        if data and len(data.get("template_id", ())) > 0:
            data = dict(data)
            data["psd_var_val"] = pycbc.psd.find_trigger_value(
                wstate["psd_vars"][ifo],
                data["time_index"],
                opt.gps_start_time,
                wstate["sample_rate"],
            )
            order = np.argsort(data["template_id"], kind="stable")
            data = {col: arr[order] for col, arr in data.items()}
            unique_gids, starts = np.unique(data["template_id"], return_index=True)
            ends = np.append(starts[1:], len(data["template_id"]))
            is_followup = data["is_followup"]
            for t_idx, (gid, s, e) in enumerate(zip(unique_gids, starts, ends)):
                mgr.new_template(tmplt=bank.table[int(gid)])
                prim = s + np.flatnonzero(~is_followup[s:e])
                if len(prim):
                    mgr.add_template_events(names, [data[n][prim] for n in names])
                    mgr.cluster_template_events("time_index", "snr", cwin)
                fup = s + np.flatnonzero(is_followup[s:e])
                if len(fup):
                    mgr.add_template_events(names, [data[n][fup] for n in names])
                mgr.finalize_template_events()
                if (t_idx + 1) % 500 == 0:
                    mgr.consolidate_events(opt)
        mgr.consolidate_events(opt)
        mgr.finalize_events()
        mgr.write_events(tmp_hdf, mode="w" if i == 0 else "a")
        del mgr
    if os.path.exists(tmp_hdf):
        os.remove(tmp_hdf)
    return time.perf_counter() - t0


def _run_task(wstate, bank_cache, task, barrier, tmp_hdf):
    from pycbc.filter.matched_filter_ratio import MatchedFilterRatioControl
    from pycbc.types import complex64, float32
    from pycbc.vetoes.chain import SignalConsistencyChain
    from pycbc.vetoes.chisq import SingleDetPowerChisq
    from pycbc.waveform.bank import RatioFilterBank

    bank_path = task["bank_path"]
    if bank_path not in bank_cache:
        bank_cache[bank_path] = RatioFilterBank(
            bank_path,
            filter_length=wstate["flen"],
            delta_f=wstate["delta_f"],
            dtype=np.complex64,
            low_frequency_cutoff=20.0,
        )
    bank = bank_cache[bank_path]
    top_indices = task["top_indices"]
    snr_th = task["snr_threshold"]
    fdis = task["false_dismissal"]
    engine = task["engine"]
    fup_bins = task["followup_num_bins"]
    fup_keep = task["followup_keep_loudest"]

    # Warm up matchedfilter kernel selection before synchronized timing
    barrier.wait()
    if engine == "hier" and top_indices:
        import matchedfilter._trial as tr_mod
        import matchedfilter.search as mf_search

        warm = MatchedFilterRatioControl(
            bank, wstate["segments"], snr_threshold=snr_th,
            high_frequency_cutoff=800.0, cluster_window=1.0,
            group_keep_loudest=1, followup_bin_width=0.025,
            followup_num_bins=fup_bins, followup_keep_loudest=fup_keep,
            false_dismissal=fdis, cores=1,
        )
        for wt in top_indices[: min(2, len(top_indices))]:
            tr, _ = warm.run_top(wt, veto_callback=None)
            del tr
            inputs = {
                ifo: mf_search.BlockInput(
                    warm.overwhitened[ifo],
                    [(st.analyze.start, st.analyze.stop) for st in segs],
                    lambda _r, chunk, segs=segs: (
                        2.0 * segs[chunk].delta_f * segs[chunk].delta_t
                        / (np.sqrt(warm.top_template.sigmasq(segs[chunk].psd)) * warm.decimation)
                    ),
                    tags=list(segs),
                )
                for ifo in warm.seg_ifos
                for segs in (warm.segments[ifo],)
            }
            for _ in range(6):
                if tr_mod._TRIALS and all(t.winner is not None for t in tr_mod._TRIALS.values()):
                    break
                warm.search.run(inputs, on_peaks=None)
            del inputs
        del warm
        _clear_caches()

    chisq_skip = min(5.25, float(snr_th))
    newsnr_cut = min(5.5, float(snr_th) - 0.5)
    veto_chain = SignalConsistencyChain(
        SingleDetPowerChisq(num_bins="64"),
        steps=[f"snr:{chisq_skip:.2f}:lower:skip", "power", f"newsnr:{newsnr_cut:.2f}:lower:remove"],
        window=int(1.0 * wstate["sample_rate"]),
        max_iterations=10000,
    )
    ctrl = MatchedFilterRatioControl(
        bank, wstate["segments"], snr_threshold=snr_th,
        high_frequency_cutoff=800.0, cluster_window=1.0,
        group_keep_loudest=1, followup_bin_width=0.025,
        followup_num_bins=fup_bins, followup_keep_loudest=fup_keep,
        false_dismissal=fdis, cores=1,
    )
    if engine != "hier":
        ctrl.leaf_options["engine"] = engine

    out_types = {
        "time_index": int, "snr": complex64, "sigmasq": float32,
        "psd_var_val": float32, **SignalConsistencyChain.columns,
    }
    names = sorted(out_types.keys())

    barrier.wait()
    agg = {"root": 0.0, "inner": 0.0, "leaf": 0.0, "hooks": 0.0, "setup": 0.0}
    n_templates = 0
    t_emgr = 0.0

    for tidx in top_indices:
        trigs, wfup = ctrl.run_top(tidx, veto_callback=veto_chain.values)
        for k in agg:
            agg[k] += float(ctrl.search.timings[k])
        n_templates += int(ctrl._last_template_count)
        t_emgr += _flush_triggers(trigs, wfup, ctrl, bank, wstate, tmp_hdf, out_types, names)
        del trigs
        try:
            import matchedfilter.gatechain as gc_mod
            gc_mod._KEPT.clear()
            gc_mod._CAND_CACHE.clear()
        except Exception:
            pass
        gc.collect()

    barrier.wait()
    steady_s = agg["root"] + agg["inner"] + agg["leaf"] + agg["hooks"] + t_emgr
    return {
        "templates": n_templates,
        "steady_s": steady_s,
        "setup_s": agg["setup"],
        "stage1_s": agg["root"],
        "stage2_s": agg["inner"],
        "stage3_s": agg["leaf"],
        "hooks_s": agg["hooks"],
        "chisq_s": float(veto_chain.stage_times.get("power", 0.0)),
        "output_s": t_emgr,
    }


def _worker_main(wid, data_dir, task_q, res_q, barrier):
    if hasattr(os, "sched_setaffinity"):
        try:
            avail = sorted(os.sched_getaffinity(0))
            if wid < len(avail):
                os.sched_setaffinity(0, {avail[wid]})
        except OSError:
            pass
    os.chdir(data_dir)

    wstate = _load_segments(data_dir)
    bank_cache = {}
    tmp_hdf = os.path.join(tempfile.gettempdir(), f"fmf_bench_{os.getpid()}_{wid}.hdf")
    res_q.put(("ready", wid))

    try:
        while True:
            task = task_q.get()
            if task is None:
                break
            res = _run_task(wstate, bank_cache, task, barrier, tmp_hdf)
            res_q.put(("done", wid, res))
            _clear_caches()
    except Exception as exc:
        import traceback
        res_q.put(("error", wid, traceback.format_exc()))
        barrier.abort()
    finally:
        if os.path.exists(tmp_hdf):
            os.remove(tmp_hdf)
        wstate["ctx"].__exit__(None, None, None)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", default=os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
    ap.add_argument("--cores", type=int, default=os.cpu_count() or 1)
    ap.add_argument(
        "--preset",
        choices=("conservative", "fast", "unscreened", "all"),
        default="all",
        help="Preset(s) to benchmark (default: all).",
    )
    ap.add_argument("--sweep", action="store_true", help="Sweep rho_th across [5.0, 7.0] in 0.25 steps.")
    ap.add_argument("--output", default=None, help="Optional path to save JSON results.")
    args = ap.parse_args()

    data_dir = os.path.abspath(args.data_dir)
    std_bank = os.path.join(data_dir, "bank_standard", "bank.hdf")
    fast_bank = os.path.join(data_dir, "bank_fast", "bank.hdf")

    configs = []
    if args.sweep:
        for thr in SWEEP_THRESHOLDS:
            configs.append((f"conservative_{thr:.2f}", std_bank, thr, 1e-3, "hier", 1000, 200))
        if os.path.exists(fast_bank):
            for thr in SWEEP_THRESHOLDS:
                configs.append((f"fast_{thr:.2f}", fast_bank, thr, 1e-2, "hier", 100, 20))
    else:
        if args.preset in ("conservative", "all"):
            configs.append(("conservative", std_bank, 6.0, 1e-3, "hier", 1000, 200))
        if args.preset in ("fast", "all") and os.path.exists(fast_bank):
            configs.append(("fast", fast_bank, 6.5, 1e-2, "hier", 100, 20))
        if args.preset in ("unscreened", "all"):
            configs.append(("unscreened", std_bank, 6.0, 1e-3, "peak", 1000, 200))

    partitions = {}
    for _, bpath, *_ in configs:
        if bpath not in partitions:
            partitions[bpath] = _partition_roots(bpath, args.cores)

    ctx = mp.get_context("spawn")
    barrier = ctx.Barrier(args.cores)
    task_qs = [ctx.Queue() for _ in range(args.cores)]
    res_q = ctx.Queue()

    procs = [
        ctx.Process(target=_worker_main, args=(w, data_dir, task_qs[w], res_q, barrier))
        for w in range(args.cores)
    ]
    for p in procs:
        p.start()
    for _ in range(args.cores):
        tag, _ = res_q.get()
        assert tag == "ready"

    results = {}
    print(f"{'Configuration':<20s} {'Throughput [M tmpl-s/s/core]':>28s} {'Steady [core-s]':>16s}")
    try:
        for name, bpath, thr, fdis, engine, fbins, fkeep in configs:
            assign, n_tmpl = partitions[bpath]
            for w in range(args.cores):
                task_qs[w].put({
                    "bank_path": bpath,
                    "top_indices": assign[w],
                    "snr_threshold": thr,
                    "false_dismissal": fdis,
                    "engine": engine,
                    "followup_num_bins": fbins,
                    "followup_keep_loudest": fkeep,
                })
            parts = []
            for _ in range(args.cores):
                msg = res_q.get()
                if msg[0] == "error":
                    raise RuntimeError(f"Worker {msg[1]} failed:\n{msg[2]}")
                parts.append(msg[2])
            steady_s = sum(p["steady_s"] for p in parts)
            tot_ts = n_tmpl * VALID_DET_TIME_S
            per_core_ts = tot_ts / steady_s
            results[name] = {
                "templates": n_tmpl,
                "valid_detector_time_s": VALID_DET_TIME_S,
                "cores": args.cores,
                "steady_core_s": round(steady_s, 3),
                "per_core_steady_ts": round(per_core_ts, 2),
                "stage1_s": round(sum(p["stage1_s"] for p in parts), 3),
                "stage2_s": round(sum(p["stage2_s"] for p in parts), 3),
                "stage3_s": round(sum(p["stage3_s"] for p in parts), 3),
                "chisq_s": round(sum(p["chisq_s"] for p in parts), 3),
                "output_s": round(sum(p["output_s"] for p in parts), 3),
            }
            print(f"{name:<20s} {per_core_ts / 1e6:28.3f} {steady_s:16.2f}")
    finally:
        for q in task_qs:
            q.put(None)
        for p in procs:
            p.join()

    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            json.dump(results, fh, indent=2)
            fh.write("\n")


if __name__ == "__main__":
    main()
