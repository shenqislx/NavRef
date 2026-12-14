#!/usr/bin/env python3
"""Conditional free-running phase prediction and native IMU availability.

Uses fresh STATUS anchors, not independent physical timing. Prediction starts
at one observed native tag, then never re-anchors or updates its coefficients.
Temperature prediction holds the latest available temperature fixed by default.
"""
import argparse
import csv
import json
from collections import defaultdict, deque, Counter
from pathlib import Path
from statistics import median

import numpy as np

from analyze_receiver_timebase import blocks, signed_delta, stats
from analyze_receiver_timebase import unique_by

HORIZONS=(10,60,300,600,1800,3600)


def causal_series(rows,max_gap):
    """Fresh STATUS anchors; temperatures only from preceding wire interval.

    This deliberately does not reuse thermal series interpolation, which may
    consult the next temperature observation within the block.
    """
    statuses=[r for r in rows if r["kind"]=="STATUS"]
    if len(unique_by(statuses,lambda r:int(r["itow_ms"])))!=len(statuses) or any(r["time_valid"]!="1" for r in statuses):
        return {}
    if len({r["native_segment"] for r in statuses})!=1:return {}
    result=defaultdict(list);latest={};temp={};previous=None
    for r in rows:
        kind=r["kind"]
        if kind in ("RAW","MEAS","SPEED") and r["native_acceptance"]=="Accepted":
            tag=int(r["native_tag"]);mask=int(r["mask"]);ns=r["native_segment"]
            source="RAW" if kind=="RAW" else "MEAS:"+r["provider"]
            if r.get("temperature_c"):
                value=float(r["temperature_c"])
                if np.isfinite(value):temp[source]=(value,ns)
            if kind=="RAW":
                for axis in range(6):
                    if mask&(1<<axis):latest["RAW:"+str(axis)]=(tag,ns,source)
            else:
                name=kind+":"+r["provider"]+":"+str(mask)
                latest[name+":native"]=(tag,ns,source)
                if r["time_valid"]=="1" and r["calibrated_acceptance"]=="Accepted" and r["calib_ms"]:
                    latest[name+":calib"]=(int(r["calib_ms"]),r["calibrated_segment"]+"|"+ns,source)
        if kind!="STATUS":continue
        u,g=int(r["startup_ms"]),int(r["itow_ms"])
        if previous is not None:
            du=signed_delta(u,previous[0]);dg=g-previous[1]
            if not 0<du<=max_gap*1000 or dg<=0 or abs(du-dg)>10:return {}
        previous=(u,g);offset=int(r["byte_offset"])
        for name,(tag,segment,source) in latest.items():
            # RAW same-segment temperature only; MEAS temperature may be a
            # provider-domain proxy (still no independent physical timing).
            obs=temp.get(source)
            value=obs[0] if obs and (source!="RAW" or obs[1]==segment) else None
            result[name].append((u,tag,value,segment,source,offset))
        result["STATUS:itow"].append((u,g,None,r["native_segment"],"",offset))
        latest.clear();temp.clear()
    return result


def line_rate(points):
    x=np.asarray([v[0] for v in points],dtype=float)
    y=np.asarray([v[1] for v in points],dtype=float)
    x-=x[0];y-=y[0]
    x-=x.mean();y-=y.mean()
    xx=float(x@x)
    return float(x@y/xx) if len(x)>=3 and xx>0 else None


def thermal_rate(points):
    """Fit integrated linear temperature on past observations only."""
    if len(points)<30 or any(v[2] is None for v in points):
        return None
    x=np.asarray([v[0] for v in points],dtype=float)
    y=np.asarray([v[1] for v in points],dtype=float)
    t=np.asarray([v[2] for v in points],dtype=float)
    if np.ptp(t)<1:
        return None
    ref=float(t[-1])
    z=t-ref
    h=np.column_stack((x-x[0],np.r_[0.,np.cumsum((z[1:]+z[:-1])*.5*np.diff(x))]))
    h-=h.mean(axis=0);y-=y.mean()
    norm=np.linalg.norm(h,axis=0)
    if np.any(norm<=1e-12):
        return None
    coef,_,rank,sv=np.linalg.lstsq(h/norm,y,rcond=1e-10)
    if rank!=2 or sv[-1]<=0 or sv[0]/sv[-1]>1e6:
        return None
    a,b=(coef/norm).tolist()
    if a<=0:
        return None
    return a,b,ref


class Prediction:
    """Frozen rates and one observed origin; evaluate without re-anchoring."""
    def __init__(self, x,y,rates,horizons,offset):
        self.x=x;self.y=y;self.rates=rates;self.horizons=horizons
        self.offset=offset
        self.n=0
        self.ss={m:0. for m in rates}
        self.maximum={m:0. for m in rates}
        self.next_horizon=0

    def step(self,x,y):
        elapsed=x-self.x
        if elapsed<=0:
            return []
        out=[]
        self.n+=1
        reached=[]
        while self.next_horizon<len(self.horizons) and self.horizons[self.next_horizon]<=elapsed:
            reached.append(self.horizons[self.next_horizon]);self.next_horizon+=1
        for m,rate in self.rates.items():
            e=1000*((y-self.y)-rate*elapsed)/rate
            self.ss[m]+=e*e
            self.maximum[m]=max(self.maximum[m],abs(e))
            # Report actual duration, never pretend an irregular anchor is exact.
            for h in reached:
                out.append({"model":m,"horizon_s":h,"actual_span_s":elapsed,
                            "origin_offset":self.offset,"samples":self.n,"frozen_rate_ticks_per_startup_s":rate,
                            "endpoint_error_ms":e,"rms_ms":(self.ss[m]/self.n)**.5,
                            "max_abs_ms":self.maximum[m]})
        return out

    def complete(self):
        return self.next_horizon==len(self.horizons)


class PhaseTrack:
    """Bounded chronological training and overlapping held-out forecasts."""
    def __init__(self,args):
        self.a=args
        self.identity=None
        self.last=None
        self.x=0.;self.y=0
        self.history=deque()
        self.global_rate=None
        self.active=[]
        self.last_origin=None
        self.cancelled=0
        self.cancelled_horizons=Counter()
        self.origins=0

    def reset(self,identity):
        self.cancelled+=sum(not p.complete() for p in self.active)
        for pred in self.active:
            for h in pred.horizons[pred.next_horizon:]:
                for m in pred.rates:self.cancelled_horizons[m+':'+str(h)]+=1
        self.identity=identity
        self.last=None;self.x=0.;self.y=0
        self.history.clear();self.global_rate=None;self.active.clear();self.last_origin=None

    def push(self,p,identity,offset):
        if identity!=self.identity:
            self.reset(identity)
        if self.last is not None:
            du=signed_delta(p[0],self.last[0])/1000
            ds=signed_delta(p[1],self.last[1])
            if not 0<du<=self.a.max_anchor_gap_s or ds<=0:
                self.reset(identity)
            else:
                self.x+=du;self.y+=ds
        self.last=p
        out=[]
        for pred in self.active:
            out.extend(pred.step(self.x,self.y))
        self.active=[v for v in self.active if not v.complete()]
        # Training points never include future samples. First point is retained
        # just long enough for an interval of at least training_seconds.
        self.history.append((self.x,self.y,p[2]))
        while len(self.history)>2 and self.history[1][0]<=self.x-self.a.training_seconds:
            self.history.popleft()
        if len(self.history)>self.a.max_history:
            self.reset(identity)
            return out
        if self.history[-1][0]-self.history[0][0]<self.a.training_seconds:
            return out
        if self.last_origin is not None and self.x-self.last_origin<self.a.origin_spacing_s:
            return out
        history=list(self.history)
        if len(history)<getattr(self.a,"min_pairs",30):return out
        local=line_rate(history)
        if local is None or local<=0:
            return out
        if self.global_rate is None:
            self.global_rate=local
        # Rolling rate: robust median of slopes in consecutive recent subwindows;
        # unlike local LSQ, each complete subwindow has equal influence.
        bins=defaultdict(list)
        start=history[0][0]
        for v in history:
            bins[int((v[0]-start)//self.a.rolling_seconds)].append(v)
        slopes=[line_rate(v) for v in bins.values()
                if v[-1][0]-v[0][0]>=.8*self.a.rolling_seconds]
        slopes=[v for v in slopes if v is not None and v>0]
        rates={"global_constant":self.global_rate,"local_affine":local}
        if slopes:
            rates["rolling_rate"]=median(slopes)
        # Only historical temperature data; no measured future T leakage.
        thermal=thermal_rate(history)
        if thermal is not None:
            rates["temperature_hold_last"]=thermal[0]
        self.active.append(Prediction(self.x,self.y,rates,self.a.horizons,offset))
        self.origins+=1
        self.last_origin=self.x
        return out


class Availability:
    """Native clock continuity and observation availability are separate.

    Learn nominal cadence from the first eight positive steps (median).
    Gap endpoints are preserved, not imputed. Unknown discontinuities split.
    """
    def __init__(self,name):
        self.name=name
        self.identity=None
        self.last=None
        self.start=None
        self.n=0
        self.initial=[]
        self.nominal=None

    def close(self,reason):
        if self.start is None:
            return None
        row={"kind":"AvailabilitySegment","stream":self.name,"native_identity":self.identity,
             "first_offset":self.start[1],"last_offset":self.last[1],
             "first_native_tick":self.start[0],"last_native_tick":self.last[0],
             "observations":self.n,"closing_reason":reason,"nominal_interval_ticks":self.nominal}
        self.start=None;self.last=None;self.n=0
        return row

    def push(self,tick,offset,identity,tolerance):
        out=[]
        if identity!=self.identity:
            row=self.close("NativeBoundary")
            if row:out.append(row)
            self.identity=identity;self.initial=[];self.nominal=None
        if self.last is not None:
            delta=signed_delta(tick,self.last[0])
            reason=None
            missing=None
            if delta<=0:
                reason="NonpositiveInterval"
            elif self.nominal is not None and delta>1.5*self.nominal:
                slots=round(delta/self.nominal)
                missing=slots-1 if slots>=2 and abs(delta-slots*self.nominal)<=tolerance else None
                reason="CandidateMissingSlots" if missing is not None else "UnresolvedLongInterval"
            if reason:
                old=self.last
                row=self.close(reason)
                if row:out.append(row)
                out.append({"kind":"MeasurementGap","stream":self.name,"native_identity":identity,
                            "previous_offset":old[1],"byte_offset":offset,"native_interval_ticks":delta,
                            "nominal_interval_ticks":self.nominal,"candidate_missing":missing,"reason":reason})
            elif self.nominal is None and delta>0:
                self.initial.append(delta)
                if len(self.initial)==8:
                    self.nominal=median(self.initial)
        if self.start is None:self.start=(tick,offset)
        self.last=(tick,offset);self.n+=1
        return out


def availability_rows(rows, tracks):
    """Full RAW mask is one epoch, MEAS gyro/accel are asynchronous groups."""
    for r in rows:
        if r["kind"] not in ("RAW","MEAS"):
            continue
        mask=int(r["mask"])
        if not mask or r["native_acceptance"]!="Accepted":
            continue
        if r["kind"]=="RAW":
            # Full six-axis availability is not inferred from partial masks.
            name="RAW:full6" if mask==63 else "RAW:mask:"+str(mask)
            tol=0
        else:
            name="MEAS:"+r["provider"]+":"+str(mask)
            tol=2
        identity=(r["generation"],r["native_segment"])
        t=tracks.setdefault(name,Availability(name))
        yield from t.push(int(r["native_tag"]),int(r["byte_offset"]),identity,tol)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--block-seconds",type=int,default=600)
    p.add_argument("--max-rows",type=int,default=200000)
    p.add_argument("--training-seconds",type=int,default=600)
    p.add_argument("--rolling-seconds",type=int,default=60)
    p.add_argument("--origin-spacing-s",type=int,default=600)
    p.add_argument("--max-anchor-gap-s",type=float,default=2)
    p.add_argument("--max-history",type=int,default=20000)
    p.add_argument("--min-coverage",type=float,default=.9)
    p.add_argument("--min-pairs",type=int,default=30)
    p.add_argument("--horizons",type=int,nargs="+",default=list(HORIZONS))
    a=p.parse_args()
    if not (10<=a.block_seconds<=3600 and 100<=a.max_rows<=1000000 and
            60<=a.training_seconds<=3600 and 5<=a.rolling_seconds<=a.training_seconds and
            60<=a.origin_spacing_s<=3600 and 0<a.max_anchor_gap_s<=10 and
            100<=a.max_history<=100000 and 0<a.min_coverage<=1 and a.min_pairs>=3 and
            a.horizons and all(1<=v<=3600 for v in a.horizons)):
        p.error("invalid policy")
    a.horizons=sorted(set(a.horizons))
    a.output.mkdir(parents=True,exist_ok=False)
    tracks={};availability={};counts=Counter();gap_counts=Counter();coverage_rejections=Counter()
    with a.input.open(newline="") as src,(a.output/"phase_predictions.jsonl").open("w") as pred,(a.output/"imu_availability.jsonl").open("w") as avail:
        reader=csv.DictReader(src)
        if not {"native_acceptance","calibrated_acceptance","native_segment","calibrated_segment","record_index"}<=set(reader.fieldnames or []):
            raise ValueError("timebase schema 3 required")
        for key,week,rows in blocks(reader,a.block_seconds,a.max_rows):
            for r in availability_rows(rows,availability):
                avail.write(json.dumps(r,allow_nan=False)+"\n")
                if r["kind"]=="MeasurementGap":gap_counts[r["stream"]]+=1
            streams=causal_series(rows,a.max_anchor_gap_s)
            for name,t in tracks.items():
                if name not in streams:t.reset(None)
            status_id=tuple(sorted({r["native_segment"] for r in rows if r["kind"]=="STATUS"}))
            status_count=sum(r["kind"]=="STATUS" for r in rows)
            for name,points in streams.items():
                t=tracks.setdefault(name,PhaseTrack(a))
                if len(points)<a.min_pairs or len(points)/max(1,status_count)<a.min_coverage:
                    coverage_rejections[name]+=1;t.reset(None);continue
                # Invalid/mixed native segment is not a single forecast interval.
                if len({v[3] for v in points})!=1:
                    t.reset(None);continue
                for v in points:
                    identity=(key,week,status_id,v[3],v[4])
                    for r in t.push(v,identity,v[5]):
                        r.update(stream=name,scope=identity,end_status_offset=v[5])
                        counts[name+":"+r["model"]+":"+str(r["horizon_s"])]+=1
                        pred.write(json.dumps(r,allow_nan=False)+"\n")
        for t in availability.values():
            r=t.close("EOF")
            if r:avail.write(json.dumps(r,allow_nan=False)+"\n")
    # Count unfinished horizons at EOF using the same cancellation accounting.
    for t in tracks.values():t.reset(None)
    summary={"sync_status":"Unresolved","completed_prediction_counts":dict(counts),
             "forecast_origins":{k:t.origins for k,t in tracks.items()},
             "coverage_rejected_blocks":dict(coverage_rejections),
             "cancelled_or_incomplete_forecasts":{k:t.cancelled for k,t in tracks.items()},
             "cancelled_model_horizons":{k:dict(t.cancelled_horizons) for k,t in tracks.items()},
             "measurement_gap_counts":dict(gap_counts),"policy":{k:v for k,v in vars(a).items() if k not in ("input","output")},
             "note":"Conditional phase changes vs STATUS, no physical GPST. Forecasts frozen at origin; temperature uses only preceding wire intervals and is held at last observed value. Forecast validity is separate from IMU availability; first eight intervals learn cadence."}
    (a.output/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
