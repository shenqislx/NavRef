#!/usr/bin/env python3
"""Exploratory short-slice diagnostics. No sensor-to-GPST calibration.

Use an existing sensor-audit directory. Only explicitly selected axis/domain
and byte interval are analyzed. NumPy/SciPy are needed for sensor analysis,
not for the receiver-clock comparison. The CLI does not change source data.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import statistics


def records(path):
    with path.open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def sensor_series(args):
    import numpy as np
    data = {args.raw_domain: [], args.meas_domain: []}
    for r in records(args.audit / "sensor_samples.csv"):
        offset = int(r["byte_offset"])
        if offset < args.start_offset or offset >= args.end_offset:
            continue
        domain = r["clock_domain"]
        if domain not in data or int(r["data_type"]) != args.axis:
            continue
        if not r["native_tick"] or not r["value"]:
            continue
        # The decoder exposes value only for supported sensor words.
        tick, value = int(r["native_tick"]), float(r["value"])
        if not math.isfinite(value):
            continue
        seq = data[domain]
        if seq and tick < seq[-1][0]:
            raise ValueError(f"backward tag in selected axis at {offset}; select a continuous slice")
        bits = int(r["raw_word"]) & 0xffffff
        if seq and tick == seq[-1][0]:
            if bits != seq[-1][2]:
                raise ValueError(f"conflicting duplicate tag at {offset}")
            continue
        if len(seq) >= args.max_samples:
            raise ValueError("sample cap exceeded; select a shorter slice")
        seq.append((tick, value, bits))
    result = []
    for domain, rate in [(args.raw_domain, args.raw_rate), (args.meas_domain, args.meas_rate)]:
        seq = data[domain]
        if len(seq) < 32:
            raise ValueError(f"too few samples in {domain}")
        # Subtract integer reference before converting to floating point.
        t = np.array([p[0] - seq[0][0] for p in seq], dtype=float) / rate
        y = np.array([p[1] for p in seq])
        bits = np.array([p[2] for p in seq], dtype=np.uint32)
        dt = float(np.median(np.diff(t)))
        result.append((t, y, bits, seq[0][0], dt))
    return result


def interp(t, y, grid, gap):
    import numpy as np
    z = np.interp(grid, t, y, left=np.nan, right=np.nan)
    i = np.searchsorted(t, grid, side="left")
    exact = (i < len(t)) & (t[np.minimum(i, len(t)-1)] == grid)
    left, right = np.maximum(i-1, 0), np.minimum(i, len(t)-1)
    valid = exact | ((i > 0) & (i < len(t)) & (t[right]-t[left] <= gap))
    z[~valid] = np.nan
    return z


def best_lag(a, b, fs, max_lag):
    import numpy as np
    scores = []
    n = len(a)
    for lag in range(-max_lag, max_lag+1):
        if abs(lag) >= n:
            continue
        # Positive lag means compare RAW(t + lag) to MEAS(t).
        x, y = (a[lag:], b[:n-lag]) if lag >= 0 else (a[:n+lag], b[-lag:])
        valid = np.isfinite(x) & np.isfinite(y)
        if valid.sum() < max(32, int(0.8*len(x))):
            continue
        x, y = x[valid], y[valid]
        x, y = x-x.mean(), y-y.mean()
        den = float(np.linalg.norm(x)*np.linalg.norm(y))
        if den > 0:
            scores.append((lag, float(np.dot(x,y)/den), int(valid.sum())))
    if not scores:
        return None
    lag, rho, count = max(scores, key=lambda p: p[1])
    return {"lag_s": lag/fs, "correlation": rho, "pairs": count,
            "peak_at_search_boundary": abs(lag)==max_lag,
            "runner_up_outside_one_bin": max((s[1] for s in scores if abs(s[0]-lag)>1), default=None)}


def sensor(args):
    import numpy as np
    from scipy.signal import welch, coherence
    (rt, rv, rb, r0, rdt), (mt, mv, mb, m0, mdt) = sensor_series(args)
    fs = args.grid_hz
    # Relative to each stream's first selected tag; not absolute alignment.
    n = int(min(rt[-1], mt[-1])*fs)+1
    if n > args.max_samples*4 or n < 64:
        raise ValueError("invalid or excessive common grid")
    grid = np.arange(n)/fs
    a = interp(rt, rv, grid, 3*rdt)
    b = interp(mt, mv, grid, 3*mdt)
    span = max(64, int(args.window_s*fs))
    lag_bins = int(args.max_lag_s*fs)
    if lag_bins >= span//2:
        raise ValueError("lag search must be shorter than half a window")
    results = []
    for start in range(0, n-span+1, span):
        z = best_lag(a[start:start+span], b[start:start+span], fs, lag_bins)
        if z is not None:
            z["window_start_relative_s"] = start/fs
            results.append(z)
    summary = {"raw_reference_tick": r0, "meas_reference_tick": m0,
               "raw_rate_assumed": args.raw_rate, "meas_rate_assumed": args.meas_rate,
               "raw_samples": len(rt), "meas_samples": len(mt), "windows": results,
               "lag_definition": "RAW relative time minus MEAS relative time; separate first-tag origins",
               "sync_status": "Unresolved"}
    if results:
        lag = statistics.median([r["lag_s"] for r in results])
        # Nearest raw sample for each MEAS sample at the candidate lag. No one-to-one assumption.
        target = mt+lag
        right = np.clip(np.searchsorted(rt,target),0,len(rt)-1)
        left = np.maximum(right-1,0)
        idx = np.where(np.abs(rt[left]-target)<=np.abs(rt[right]-target),left,right)
        valid = (target>=rt[0]) & (target<=rt[-1]) & (np.abs(rt[idx]-target)<=rdt/2)
        count = int(valid.sum())
        summary["candidate_nearest_axis_match"] = {
            "lag_s": lag, "pairs": count,
            "exact_24bit_matches": int(np.sum(rb[idx[valid]]==mb[valid])),
            "unique_raw_indices": int(len(np.unique(idx[valid])))}
        shifted = interp(rt,rv,grid+lag,3*rdt)
        good = np.isfinite(shifted)&np.isfinite(b)
        # Avoid concatenating across gaps; use longest contiguous common interval.
        edges = np.flatnonzero(np.diff(np.r_[False,good,False]))
        runs = list(zip(edges[::2],edges[1::2]))
        if runs:
            start,end=max(runs,key=lambda p:p[1]-p[0])
            if end-start>=256:
                x,y=shifted[start:end],b[start:end]
                seg=min(1024,len(x)//4)
                f,px=welch(x,fs=fs,nperseg=seg)
                _,py=welch(y,fs=fs,nperseg=seg)
                _,coh=coherence(x,y,fs=fs,nperseg=seg)
                summary["spectral_common_span_s"]=(end-start)/fs
                # PSD/coherence of interpolated data, conditional on candidate lag.
                with (args.output/"axis_spectrum.csv").open("w",newline="") as out:
                    w=csv.writer(out);w.writerow(["frequency_hz","raw_psd","meas_psd","coherence"])
                    w.writerows(zip(f,px,py,coh))
                if np.var(x)>0:
                    slope=float(np.dot(x-x.mean(),y-y.mean())/np.dot(x-x.mean(),x-x.mean()))
                    summary["candidate_value_fit"]={"scale":slope,"bias":float(y.mean()-slope*x.mean())}
    return summary


def clock(args):
    # NAV-CLOCK audit already associates only unique exact-iTOW NAV-STATUS rows.
    # Read status diagnostics by byte offset within a bounded short slice.
    statuses={}
    for r in records(args.audit/"diagnostics.csv"):
        if r["event"]!="NAV_STATUS" or not r["byte_offset"]:
            continue
        offset=int(r["byte_offset"])
        if not args.start_offset<=offset<args.end_offset:
            continue
        fields=dict(p.split("=",1) for p in r["detail"].split(";") if "=" in p)
        if "startup_ms" in fields and "iTOW" in fields:
            statuses[offset]=(int(fields["iTOW"]),int(fields["startup_ms"]))
            if len(statuses)>args.max_samples:
                raise ValueError("status sample cap exceeded")
    previous=None
    segments=[]
    acc=None
    for r in records(args.audit/"receiver_clock.csv"):
        offset=int(r["byte_offset"])
        if not args.start_offset<=offset<args.end_offset:
            continue
        if r["gnss_time_evidence"]!="week_tow_set" or not r["nav_status_offset"]:
            previous=None;acc=None
            continue
        pair=statuses.get(int(r["nav_status_offset"]))
        t=int(r["itow_ms"])
        if pair is None or pair[0]!=t or not r["segment_id"]:
            previous=None;acc=None
            continue
        u=pair[1]
        drift=int(r["clock_drift_nsps"])
        bias=int(r["clock_bias_ns"])
        key=r["segment_id"]
        current=(key,t,u,drift,bias)
        if previous is None or previous[0]!=key or not 0<t-previous[1]<=args.max_clock_gap_s*1000 or u<=previous[2]:
            acc={"segment_id":key,"first_offset":offset,"last_offset":offset,"pairs":1,
                 "span_s":0.0,"offset_change_ns":0,"integrated_drift_ns":0.0,"bias_change_ns":0}
            segments.append(acc)
        else:
            dt=(t-previous[1])/1000
            acc["pairs"]+=1;acc["last_offset"]=offset;acc["span_s"]+=dt
            acc["offset_change_ns"]+=((t-u)-(previous[1]-previous[2]))*1000000
            acc["integrated_drift_ns"]+=(drift+previous[3])*0.5*dt
            acc["bias_change_ns"]+=bias-previous[4]
        previous=current
    for s in segments:
        s["difference_minus_drift_ns"]=s["offset_change_ns"]-s["integrated_drift_ns"]
        s["difference_plus_drift_ns"]=s["offset_change_ns"]+s["integrated_drift_ns"]
    return {"segments":segments,"sync_status":"Unresolved",
            "note":"Both signs reported; neither is a correction model. Invalid/duplicate/missing associations and gaps split integration."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["sensor","clock"])
    p.add_argument("--audit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--start-offset",type=int,default=0)
    p.add_argument("--end-offset",type=int,required=True)
    p.add_argument("--max-samples",type=int,default=500000)
    p.add_argument("--raw-domain")
    p.add_argument("--meas-domain")
    p.add_argument("--axis",type=int,choices=[5,13,14,16,17,18],default=5)
    p.add_argument("--raw-rate",type=float)
    p.add_argument("--meas-rate",type=float)
    p.add_argument("--grid-hz",type=float,default=100)
    p.add_argument("--window-s",type=float,default=30)
    p.add_argument("--max-lag-s",type=float,default=0.5)
    p.add_argument("--max-clock-gap-s",type=float,default=2)
    args=p.parse_args()
    if args.start_offset<0 or args.end_offset<=args.start_offset or not 32<=args.max_samples<=1000000:
        p.error("invalid byte range or sample cap")
    if not math.isfinite(args.max_clock_gap_s) or args.max_clock_gap_s<=0:
        p.error("invalid clock gap")
    if args.mode=="sensor":
        if not args.raw_domain or not args.meas_domain or args.raw_domain==args.meas_domain:
            p.error("specify distinct RAW and MEAS domains")
        values=[args.raw_rate,args.meas_rate,args.grid_hz,args.window_s,args.max_lag_s]
        if any(v is None or not math.isfinite(v) or v<=0 for v in values):
            p.error("explicit positive tick rates and valid grid/window/lag required")
        if args.grid_hz>1000 or args.max_lag_s>10 or args.window_s>120:
            p.error("grid/window/lag exceed short-slice analysis limits")
    args.output.mkdir(parents=True,exist_ok=False)
    result=sensor(args) if args.mode=="sensor" else clock(args)
    with (args.output/"summary.json").open("w") as out:
        json.dump(result,out,indent=2,allow_nan=False)


if __name__=="__main__":
    main()
