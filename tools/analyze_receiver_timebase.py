#!/usr/bin/env python3
"""Receiver timebase identification from clock-assess --export-timebase.
All associations are hypotheses. No calibrated GPST is written.
Uses bounded blocks and the Python standard library only.
"""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median

WEEK_NS = 604800000000000
MOD = 1 << 32


def signed_delta(a, b):
    """Candidate shortest modular difference; not evidence of common clock zero."""
    return (a - b + MOD // 2) % MOD - MOD // 2


def stats(values):
    if not values:
        return {"n": 0}
    center = median(values)
    return {"n": len(values), "min": min(values), "max": max(values),
            "median": center, "mad": median(abs(x-center) for x in values),
            "rms": math.sqrt(sum(x*x for x in values)/len(values))}


def unique_by(rows, key):
    """Exclude all duplicates rather than pick one arbitrarily."""
    count = Counter(key(r) for r in rows)
    return {key(r): r for r in rows if count[key(r)] == 1}


def blocks(rows, span_s, cap):
    """Bound memory by row cap; cut on receiver evidence boundary or GPS week change."""
    block, key, start, week = [], None, None, None
    last_key = (-1, -1)
    for r in rows:
        offset = int(r["byte_offset"])
        record_key = (offset, int(r.get("record_index") or 0))
        if record_key <= last_key:
            raise ValueError("timebase observations must have strictly increasing (offset, record_index)")
        last_key = record_key
        k = (int(r["generation"]), int(r["evidence_generation"]))
        t = int(r["gpst_ns"]) if r["kind"] == "RAWX" and r["time_valid"] == "1" else None
        w = t // WEEK_NS if t is not None else None
        cut = bool(block) and (k != key or len(block) >= cap or
                              (w is not None and week is not None and w != week) or
                              (t is not None and start is not None and t-start >= span_s*1e9))
        # Keep all same-frame RAW subrecords together unless the hard row cap is reached.
        if cut:
            yield key, week, block
            block, start, week = [], None, None
        key = k
        if t is not None:
            if start is None:
                start, week = t, w
        block.append(r)
    if block:
        yield key, week, block


def nearest_unique_rawx(raw, statuses, tolerance_ms):
    """Mutual unique nearest candidate in native TOW; exclude ambiguous/deduplicated epochs."""
    # Do not compare absolute GPST as float; integer difference within week.
    rt = [int(r["gpst_ns"]) % WEEK_NS for r in raw]
    if any(b <= a for a, b in zip(rt, rt[1:])):
        return {}
    st = sorted((int(r["itow_ms"])*1000000, r) for r in statuses.values())
    times = [x[0] for x in st]
    tol = tolerance_ms*1000000

    def nearest(ts, t):
        i = bisect_left(ts, t)
        candidates = [j for j in (i-1, i) if 0 <= j < len(ts)]
        if not candidates:
            return None
        ranked = sorted((abs(ts[j]-t), j) for j in candidates)
        if ranked[0][0] > tol or (len(ranked)>1 and ranked[0][0] == ranked[1][0]):
            return None
        return ranked[0][1]

    match = {}
    for i, t in enumerate(rt):
        j = nearest(times, t)
        if j is not None and nearest(rt, times[j]) == i:
            match[i] = st[j][1]
    return match


def speed_candidates(speed, raw, match, shift, increment_tol):
    """Wire-neighbor hypotheses, with one-to-one monotonic pairing and increment check."""
    offsets = [int(r["byte_offset"]) for r in raw]
    # A missing record must not silently shift subsequent epochs.
    proposed = []
    for r in speed:
        idx = bisect_right(offsets, int(r["byte_offset"]))-1+shift
        if idx in match:
            proposed.append((idx, r, match[idx]))
    counts = Counter(i for i, _, _ in proposed)
    pairs, previous, rejected = [], None, 0
    for i, s, u in proposed:
        if counts[i] != 1:
            rejected += 1
            previous = None
            continue
        tag, startup = int(s["calib_ms"]), int(u["startup_ms"])
        itow = int(u["itow_ms"])
        current = (i, tag, startup, itow)
        if previous is not None:
            p, a, b, g = previous
            ds, du, dg = signed_delta(tag, a), signed_delta(startup, b), itow-g
            if i <= p or min(ds, du, dg) <= 0 or abs(ds-du)>increment_tol or abs(du-dg)>increment_tol:
                rejected += 1
                previous = current
                continue
        previous = current
        pairs.append((signed_delta(tag, startup), signed_delta(itow, tag),
                      (int(raw[i]["gpst_ns"]) % WEEK_NS-itow*1000000)/1e6, startup, tag, int(s["native_tag"])))
    return pairs, rejected


def closure(rows, statuses, gap_s, increment_tol):
    """Compare reported clock bias, drift integral and status offset steps."""
    clocks = unique_by([r for r in rows if r["kind"]=="CLOCK"], lambda r: int(r["itow_ms"]))
    prev = None
    count = steps = breaks = 0
    span = bias_total = drift_total = offset_total = 0
    residuals = {k: [] for k in ("no_step", "minus_step", "plus_step")}
    step_residuals = {k: [] for k in residuals}
    # Traverse all clock messages in wire order, not a sorted subset that bridges invalid rows.
    for r in rows:
        if r["kind"] != "CLOCK":
            continue
        t = int(r["itow_ms"])
        u = statuses.get(t)
        if r["time_valid"]!="1" or t not in clocks or u is None:
            prev = None
            breaks += 1
            continue
        cur = (t, int(u["startup_ms"]), int(r["clock_bias_ns"]), int(r["clock_drift_nsps"]))
        if prev is not None:
            dt, du = cur[0]-prev[0], signed_delta(cur[1],prev[1])
            if 0 < dt <= gap_s*1000 and du > 0 and abs(dt-du)<=increment_tol:
                db = cur[2]-prev[2]
                integ = (cur[3]+prev[3])*0.5*dt/1000
                db0 = (dt-du)*1000000
                for k,v in (("no_step",db-integ),("minus_step",db-integ-db0),("plus_step",db-integ+db0)):
                    residuals[k].append(v)
                    if db0:
                        step_residuals[k].append(v)
                count += 1
                steps += int(db0 != 0)
                span += dt/1000
                bias_total += db
                drift_total += integ
                offset_total += db0
            else:
                breaks += 1
        prev = cur
    return {"intervals": count, "breaks": breaks, "span_s": span,
            "integer_offset_steps": steps, "bias_change_sum_ns": bias_total,
            "integrated_drift_sum_ns": drift_total, "offset_change_sum_ns": offset_total,
            "closure_sum_ns": bias_total-drift_total-offset_total,
            "closure_residual_ns": stats(residuals["minus_step"]),
            "candidate_residual_ns": {k:stats(v) for k,v in residuals.items()},
            "candidate_step_only_residual_ns": {k:stats(v) for k,v in step_residuals.items()},
            "candidate_sum_ns": {"no_step":bias_total-drift_total,"minus_step":bias_total-drift_total-offset_total,"plus_step":bias_total-drift_total+offset_total},
            "selection":"UnresolvedReportedClockConvention"}


def offset_affine(pairs):
    """Candidate C(t) in ms versus unwrapped startup seconds; no physical drift claim."""
    if len(pairs)<3:
        return None
    origin_u, origin_c = pairs[0][3], pairs[0][0]
    x = [signed_delta(v[3],origin_u)/1000 for v in pairs]
    y = [signed_delta(v[0],origin_c) for v in pairs]
    if any(b<=a for a,b in zip(x,x[1:])):
        return None
    mx,my=sum(x)/len(x),sum(y)/len(y)
    xx=sum((v-mx)**2 for v in x)
    if xx<=0:
        return None
    slope=sum((a-mx)*(b-my) for a,b in zip(x,y))/xx
    intercept=my-slope*mx
    residual=[b-intercept-slope*a for a,b in zip(x,y)]
    return {"origin_startup_ms":origin_u,"origin_C_ms":origin_c,
            "intercept_relative_ms":intercept,"relative_drift_ppm":slope*1000,
            "training_residual_ms":stats(residual)}


def affine_residual(pairs, model):
    """Evaluate frozen model only within its candidate counter cycle."""
    if not model:
        return {"n":0}
    if any(signed_delta(v[3],model["origin_startup_ms"])<0 for v in pairs):
        return {"n":0,"status":"CounterCycleUnresolved"}
    return stats([signed_delta(v[0],model["origin_C_ms"])-model["intercept_relative_ms"]-
                  model["relative_drift_ppm"]*signed_delta(v[3],model["origin_startup_ms"])/1e6 for v in pairs])


def group_relations(rows, speed):
    """Same-provider relative tags to preceding/following speed message; file order only."""
    offsets = [int(r["byte_offset"]) for r in speed]
    groups = defaultdict(lambda: {"previous": [], "next": []})
    for r in rows:
        if r["kind"]!="MEAS" or r["time_valid"]!="1":
            continue
        i = bisect_right(offsets, int(r["byte_offset"]))
        tag = int(r["calib_ms"])
        group = groups[int(r["mask"])]
        if i:
            group["previous"].append(signed_delta(tag, int(speed[i-1]["calib_ms"])))
        if i < len(speed):
            group["next"].append(signed_delta(tag, int(speed[i]["calib_ms"])))
    return {str(mask): {side: stats(v) for side, v in data.items()} for mask,data in groups.items()}


def assess_block(rows, week, key, models, args):
    raw = [r for r in rows if r["kind"]=="RAWX" and r["time_valid"]=="1"]
    status_all = [r for r in rows if r["kind"]=="STATUS"]
    status_unique = unique_by(status_all, lambda r: int(r["itow_ms"]))
    statuses = {t:r for t,r in status_unique.items() if r["time_valid"]=="1"}
    match = nearest_unique_rawx(raw,statuses,args.rawx_status_tolerance_ms) if week is not None else {}
    valid_status_sequence = len(status_all)==len(statuses) and all(
        0 < int(b["itow_ms"])-int(a["itow_ms"]) and
        abs((int(b["itow_ms"])-int(a["itow_ms"]))-signed_delta(int(b["startup_ms"]),int(a["startup_ms"])))<=args.increment_tolerance_ms
        for a,b in zip(status_all,status_all[1:]))
    span = (int(raw[-1]["gpst_ns"])-int(raw[0]["gpst_ns"]))/1e9 if len(raw)>1 else 0
    providers = sorted({r["provider"] for r in rows if r["kind"]=="SPEED"})
    result = {"generation": key[0], "evidence_generation": key[1], "gps_week_candidate": week,
              "first_offset": int(rows[0]["byte_offset"]), "last_offset": int(rows[-1]["byte_offset"]),
              "rawx_span_s": span,"rawx_reference":"ReceiverLocalApproximateGPST", "rawx_valid":len(raw),"status_valid_unique":len(statuses),
              "status_duplicate_rows":len(status_all)-len(status_unique),
              "status_sequence_consistent":valid_status_sequence,
              "rawx_status_candidate_pairs":len(match),
              "rawx_status_difference_ms":stats([(int(raw[i]["gpst_ns"])%WEEK_NS-int(r["itow_ms"])*1000000)/1e6 for i,r in match.items()]),
              "closure":closure(rows,statuses,args.clock_gap_s,args.increment_tolerance_ms),
              "providers":[]}
    # Scope model references to one evidence segment and inferred GPS week, no reuse across reset.
    # Keep only current segment models in memory.
    scope = (key,week)
    if models.get("scope") != scope:
        models.clear()
        models["scope"] = scope
    for p in providers:
        selected = [r for r in rows if r["provider"]==p and r["kind"]=="SPEED"]
        speed = [r for r in selected if r["time_valid"]=="1"]
        # Native equal tags can belong to distinct messages; exclude ambiguous duplicate SPEED tags.
        uniq = unique_by(speed,lambda r:int(r["calib_ms"]))
        speed = [r for r in speed if int(r["calib_ms"]) in uniq]
        info = {"provider":int(p),"speed_rows":len(selected),"speed_unique_calibrated":len(speed),
                "speed_native_equals_calibrated":sum(r["native_tag"]==r["calib_ms"] for r in speed),
                "speed_step_ticks":stats([signed_delta(int(b["native_tag"]),int(a["native_tag"])) for a,b in zip(speed,speed[1:])]),
                "groups_relative_to_speed":group_relations([r for r in rows if r["provider"]==p],speed),
                "hypotheses":[]}
        for shift in range(-args.epoch_search,args.epoch_search+1):
            pairs,rejected = speed_candidates(speed,raw,match,shift,args.increment_tolerance_ms)
            c = [v[0] for v in pairs]
            b = [v[1] for v in pairs]
            d = [v[2] for v in pairs]
            k = (p,shift)
            eligible = valid_status_sequence and len(c)>=args.min_pairs and span>=args.block_seconds*.9 and len(c)>=.9*len(speed) and len(c)>=.9*len(raw)
            # Fixed offsets from first eligible block; do not use the same block for validation.
            mode = "InsufficientCoverage"
            holdout = {"n":0}
            affine_holdout = {"n":0}
            affine = offset_affine(pairs)
            if k in models and eligible:
                mode = "HeldOutCandidate"
                holdout = stats([signed_delta(v,models[k]) for v in c])
                affine_holdout = affine_residual(pairs,models.get((p,shift,"affine")))
            elif eligible:
                models[k] = int(round(median(c)))
                models[(p,shift,"affine")] = affine
                mode = "TrainingCandidate"
            info["hypotheses"].append({"rawx_wire_index_shift":shift,"pairs":len(c),
                "increment_or_duplicate_rejections":rejected,"coverage_fraction":len(c)/max(1,len(speed)),
                "mode":mode,"C_calib_minus_startup_ms":stats(c),"itow_minus_calib_mod32_ms":stats(b),
                "rawx_minus_status_ms":stats(d),"frozen_C_ms":models.get(k),
                "holdout_C_residual_ms":holdout,"block_affine":affine,
                "frozen_affine":models.get((p,shift,"affine")),"holdout_affine_residual_ms":affine_holdout})
        # A candidate with small scatter can still be shifted by an entire epoch.
        info["adequate_candidate_count"] = sum(h["mode"]!="InsufficientCoverage" for h in info["hypotheses"])
        info["selection"] = "UnresolvedEpochAlias"
        result["providers"].append(info)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True,help="timebase_observations.csv")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--block-seconds",type=int,default=600)
    p.add_argument("--max-rows",type=int,default=200000)
    p.add_argument("--epoch-search",type=int,default=3)
    p.add_argument("--rawx-status-tolerance-ms",type=float,default=20)
    p.add_argument("--increment-tolerance-ms",type=float,default=10)
    p.add_argument("--clock-gap-s",type=float,default=2)
    p.add_argument("--min-pairs",type=int,default=30)
    a=p.parse_args()
    if not (10<=a.block_seconds<=3600 and 100<=a.max_rows<=1000000 and
            1<=a.epoch_search<=20 and 0<a.rawx_status_tolerance_ms<50 and
            0<a.increment_tolerance_ms<=20 and 0<a.clock_gap_s<=10 and a.min_pairs>=3):
        p.error("invalid block/association policy")
    a.output.mkdir(parents=True,exist_ok=False)
    models={}
    count=0
    with a.input.open(newline="",encoding="utf-8") as src, (a.output/"timebase_blocks.jsonl").open("w") as dst:
        for key,week,rows in blocks(csv.DictReader(src),a.block_seconds,a.max_rows):
            row=assess_block(rows,week,key,models,a)
            dst.write(json.dumps(row,allow_nan=False)+"\n")
            count+=1
    with (a.output/"summary.json").open("w") as dst:
        json.dump({"blocks":count,"policy":{k:v for k,v in vars(a).items() if k not in ("input","output")},
                   "sync_status":"Unresolved","selection":"No physical epoch or latency inferred",
                   "note":"Conditional empirical offset residuals only; integer epoch aliases and common-zero/latency ambiguity remain. Block edges truncate association/integration."},dst,indent=2)


if __name__=="__main__":
    main()
