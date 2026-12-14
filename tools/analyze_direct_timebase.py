#!/usr/bin/env python3
"""Direct label-grid associations and continuous receiver clock events.
No physical epoch selection, oscillator calibration or GPST mapping.
"""
import argparse
import csv
import json
from bisect import bisect_right, bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from analyze_receiver_timebase import blocks, signed_delta, stats, unique_by, offset_affine, WEEK_NS


class Grid:
    """Persistent integer slots for one candidate periodic label stream."""
    def __init__(self, period, tolerance, modular=True):
        self.period=period
        self.tolerance=tolerance
        self.modular=modular
        self.last=None
        self.slot=0
        self.valid=True

    def push(self, value):
        if not self.valid:
            return None
        if self.last is not None:
            d=signed_delta(value,self.last) if self.modular else value-self.last
            n=round(d/self.period)
            if n<1 or abs(d-n*self.period)>self.tolerance:
                self.valid=False
                return None
            self.slot+=n
        self.last=value
        return self.slot


def valid_status(r):
    return r["kind"]=="STATUS" and r["time_valid"]=="1"


def accepted_speed(r):
    return (r["kind"]=="SPEED" and r["time_valid"]=="1" and
            r["native_acceptance"]=="Accepted" and r["calibrated_acceptance"]=="Accepted")


class DirectAssociation:
    """Keep grid origins and alias hypotheses across analysis blocks.

    STATUS grid uses iTOW, with startup increments checked independently.
    RAWX grid is parallel evidence, not an intermediate link. Missing grid
    slots are never compressed. A discontinuity invalidates the hypothesis
    until an explicit scope/segment change, not a silent re-seed.
    """
    def __init__(self, period, tolerance, search):
        self.period=period
        self.tolerance=tolerance
        self.search=search
        self.scope=None
        self.grids={}
        self.seeds={}
        self.previous_status=None
        self.status_valid=True
        self.references={}

    def process(self, rows, scope):
        if scope!=self.scope:
            self.__init__(self.period,self.tolerance,self.search)
            self.scope=scope
        status=[]
        if len(scope[2])!=1:
            self.status_valid=False
        streams=defaultdict(list)
        original=Counter()
        for r in rows:
            kind=r["kind"]
            if kind=="STATUS":
                original["STATUS"]+=1
                if not valid_status(r):
                    self.status_valid=False
                    continue
                g,u=int(r["itow_ms"]),int(r["startup_ms"])
                if self.previous_status is not None:
                    pg,pu=self.previous_status
                    dg,du=g-pg,signed_delta(u,pu)
                    if du<=0 or dg<=0 or abs(dg-du)>self.tolerance:
                        self.status_valid=False
                self.previous_status=(g,u)
                slot=self.grids.setdefault("STATUS",Grid(self.period,self.tolerance,False)).push(g)
                if slot is None:
                    self.status_valid=False
                if self.status_valid:
                    status.append((slot,r))
            elif kind=="SPEED":
                name="SPEED:"+r["provider"]
                original[name]+=1
                if not accepted_speed(r):
                    continue
                identity=(r["native_segment"],r["calibrated_segment"])
                streams[name].append((r,int(r["calib_ms"]),identity))
            elif kind=="RAWX":
                original["RAWX"]+=1
                if r["time_valid"]=="1":
                    streams["RAWX"].append((r,int(r["gpst_ns"]),("RAWX",)))
        index={n:r for n,r in status}
        offsets=[int(r["byte_offset"]) for _,r in status]
        output={}
        for name,values in streams.items():
            identity_set={v[2] for v in values}
            if len(identity_set)!=1:
                self.grids.pop(name,None)
                self.seeds.pop(name,None)
                for k in list(self.references):
                    if k[0]==name: del self.references[k]
                output[name]={"status":"NativeSegmentBoundary","original":original[name]}
                continue
            identity=next(iter(identity_set))
            entry=self.grids.get(name)
            if entry is None or entry[0]!=identity:
                # RAWX uses integer ns, never floating absolute epoch.
                factor=1000000 if name=="RAWX" else 1
                entry=(identity,Grid(self.period*factor,self.tolerance*factor,name!="RAWX"))
                self.grids[name]=entry
                self.seeds.pop(name,None)
                for k in list(self.references):
                    if k[0]==name: del self.references[k]
            grid=entry[1]
            slotted=[]
            for r,v,_ in values:
                n=grid.push(v)
                if n is not None:
                    slotted.append((n,r))
            if not self.status_valid or not grid.valid:
                output[name]={"status":"GridDiscontinuity","original":original[name]}
                continue
            if name not in self.seeds and status:
                # Seed once from a preceding STATUS wire neighbor; all shifts
                # remain conditional. No nearest-TOW absolute tolerance.
                for n,r in slotted:
                    j=bisect_right(offsets,int(r["byte_offset"]))-1
                    if j>=0:
                        self.seeds[name]=status[j][0]-n
                        break
            if name not in self.seeds:
                output[name]={"status":"NoSeed","original":original[name]}
                continue
            hypotheses=[]
            for shift in range(-self.search,self.search+1):
                pairs=[]
                delta=[]
                base=self.seeds[name]+shift
                for n,r in slotted:
                    s=index.get(n+base)
                    if s is None:
                        continue
                    g,u=int(s["itow_ms"]),int(s["startup_ms"])
                    if name=="RAWX":
                        delta.append((int(r["gpst_ns"])%WEEK_NS-g*1000000)/1e6)
                    else:
                        tag=int(r["calib_ms"])
                        pairs.append((signed_delta(tag,u),signed_delta(g,tag),0,u,tag,int(r["native_tag"])))
                count=len(delta) if name=="RAWX" else len(pairs)
                coverage=count/max(1,original[name])
                status_coverage=count/max(1,original["STATUS"])
                h={"shift":shift,"pairs":count,"source_coverage":coverage,
                   "status_coverage":status_coverage,"unpaired_source":original[name]-count,
                   "unpaired_status":original["STATUS"]-count}
                if name=="RAWX":
                    h["rawx_local_minus_status_ms"]=stats(delta)
                    if count>=30 and status_coverage>=.9:
                        origin=self.references.setdefault((name,shift),median(delta))
                        h["change_from_first_adequate_median_ms"]=median(delta)-origin
                else:
                    h["C_calib_minus_startup_ms"]=stats([v[0] for v in pairs])
                    h["D_itow_minus_calib_ms"]=stats([v[1] for v in pairs])
                    h["B_itow_minus_startup_ms"]=stats([signed_delta(v[0]+v[1],0) for v in pairs])
                    # STATUS is often sparse; denominator is eligible STATUS,
                    # not the intentionally unpaired higher-rate SPEED stream.
                    h["conditional_affine"]=offset_affine(pairs) if count>=30 and status_coverage>=.9 else None
                    if count>=30 and status_coverage>=.9:
                        mid=pairs[len(pairs)//2][3]
                        anchor=self.references.setdefault((name,shift),(mid,int(round(median(v[0] for v in pairs)))))
                        elapsed=signed_delta(mid,anchor[0])/1000
                        h["first_adequate_reference_startup_ms"]=anchor[0]
                        h["first_adequate_reference_C_ms"]=anchor[1]
                        h["C_change_from_reference_ms"]=signed_delta(int(round(median(v[0] for v in pairs))),anchor[1])
                        h["elapsed_between_block_reference_midpoints_s"]=elapsed
                        if elapsed>0:
                            h["conditional_long_term_relative_rate_ppm"]=h["C_change_from_reference_ms"]*1000/elapsed
                hypotheses.append(h)
            output[name]={"status":"UnresolvedEpochAlias","original":original[name],
                          "valid":len(values),"seed_slot_difference":self.seeds[name],
                          "hypotheses":hypotheses}
        return {"status_original":original["STATUS"],"status_grid_valid":self.status_valid,
                "streams":output}


def event_intervals(rows, current_first, current_last, gap_s, increment_tol, step_ns, tow_step_ms):
    """Evaluate CLOCK pairs in an overlapping window; own interval by right CLOCK.

    Includes preceding/following block evidence for same-iTOW association.
    Never integrate through invalid STATUS/CLOCK or a receiver/STATUS boundary.
    """
    all_status=[r for r in rows if r["kind"]=="STATUS"]
    statuses=unique_by(all_status,lambda r:int(r["itow_ms"]))
    statuses={k:r for k,r in statuses.items() if valid_status(r)}
    clocks=unique_by([r for r in rows if r["kind"]=="CLOCK"],lambda r:int(r["itow_ms"]))
    bad=[]
    prev_s=None
    for r in rows:
        off=int(r["byte_offset"])
        if r["kind"]=="CLOCK_BOUNDARY":
            bad.append(off)
        if r["kind"]!="STATUS":
            continue
        if int(r["itow_ms"]) not in statuses:
            bad.append(off);prev_s=None;continue
        if prev_s is not None:
            dg=int(r["itow_ms"])-int(prev_s["itow_ms"])
            du=signed_delta(int(r["startup_ms"]),int(prev_s["startup_ms"]))
            if dg<=0 or du<=0 or abs(dg-du)>increment_tol or r["native_segment"]!=prev_s["native_segment"]:
                bad.append(off)
        prev_s=r
    bad.sort()
    previous=None
    for r in rows:
        if r["kind"]!="CLOCK":
            continue
        off=int(r["byte_offset"])
        owned=current_first<=off<=current_last
        t=int(r["itow_ms"])
        u=statuses.get(t)
        if r["time_valid"]!="1" or t not in clocks or u is None:
            previous=None
            if owned:
                yield {"byte_offset":off,"kind":"UnknownDiscontinuity","reason":"InvalidOrUnmatchedClock"}
            continue
        cur=(r,u)
        if previous is not None and owned:
            a,b=previous
            dt=t-int(a["itow_ms"])
            du=signed_delta(int(u["startup_ms"]),int(b["startup_ms"]))
            lo=min(int(a["byte_offset"]),int(b["byte_offset"]))
            hi=max(off,int(u["byte_offset"]))
            if (not 0<dt<=gap_s*1000 or du<=0 or abs(dt-du)>increment_tol or
                int(u["byte_offset"])<=int(b["byte_offset"]) or u["native_segment"]!=b["native_segment"] or
                bisect_right(bad,hi)>bisect_left(bad,lo)):
                yield {"byte_offset":off,"kind":"UnknownDiscontinuity","reason":"BoundaryOrGap"}
            else:
                db=int(r["clock_bias_ns"])-int(a["clock_bias_ns"])
                dsum=int(r["clock_drift_nsps"])+int(a["clock_drift_nsps"])
                integ=dsum*.5*dt/1000
                iu=dsum*.5*du/1000
                db0=(dt-du)*1000000
                jump=db-integ
                clock_step=abs(jump)>=step_ns
                tow_step=abs(dt-du)>=tow_step_ms
                kind=("CompoundEvent" if clock_step and tow_step else "ClockBiasStep" if clock_step
                      else "UptimeTowStep" if tow_step else "ContinuousDrift")
                yield {"byte_offset":off,"previous_clock_offset":int(a["byte_offset"]),
                       "kind":kind,"itow_ms":t,"dt_ms":dt,"du_ms":du,
                       "delta_clkB_ns":db,"integral_clkD_ns":integ,"startup_integral_clkD_ns":iu,
                       "delta_Bobs_ns":db0,"candidate_JB_ns":jump,
                       "tacc_ns":r.get("tacc_ns"),"facc_psps":r.get("facc_psps"),
                       "residuals_ns":{f"D{d:+d}_B{b:+d}":db-d*integ-b*db0
                                       for d in (-1,1) for b in (-1,0,1)}}
        previous=cur


class OnlineStats:
    def __init__(self):
        self.n=0;self.s=0.;self.ss=0.;self.maximum=0.
    def add(self,v):
        self.n+=1;self.s+=v;self.ss+=v*v;self.maximum=max(self.maximum,abs(v))
    def result(self):
        return {"n":self.n,"sum":self.s,"rms":(self.ss/self.n)**.5 if self.n else None,
                "max_abs":self.maximum if self.n else None}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--block-seconds",type=int,default=600)
    p.add_argument("--max-rows",type=int,default=200000)
    p.add_argument("--period-ms",type=float,default=100)
    p.add_argument("--increment-tolerance-ms",type=float,default=10)
    p.add_argument("--epoch-search",type=int,default=3)
    p.add_argument("--clock-gap-s",type=float,default=2)
    p.add_argument("--bias-step-ns",type=float,default=10000)
    p.add_argument("--tow-step-ms",type=float,default=1)
    a=p.parse_args()
    if not (10<=a.block_seconds<=3600 and 100<=a.max_rows<=1000000 and
            0<a.increment_tolerance_ms<a.period_ms/2 and 1<=a.epoch_search<=20 and
            0<a.clock_gap_s<=10 and a.bias_step_ns>0 and a.tow_step_ms>0):
        p.error("invalid policy")
    a.output.mkdir(parents=True,exist_ok=False)
    direct=DirectAssociation(a.period_ms,a.increment_tolerance_ms,a.epoch_search)
    aggregate=defaultdict(OnlineStats)
    counts=Counter()
    nblocks=0
    prior_status=None
    prior_scope=None
    def reduced(source):
        for key,week,rs in blocks(source,a.block_seconds,a.max_rows):
            rows=[r for r in rs if r["kind"] in ("STATUS","CLOCK","CLOCK_BOUNDARY","RAWX","SPEED")]
            if rows:
                yield (key,week,rows)
    with a.input.open(newline="") as src, (a.output/"direct_blocks.jsonl").open("w") as dst, (a.output/"clock_events.jsonl").open("w") as events:
        reader=csv.DictReader(src)
        required={"native_segment","native_acceptance","calibrated_acceptance","calibrated_segment","record_index"}
        if not required<=set(reader.fieldnames or []):
            raise ValueError("timebase schema 3 required")
        it=iter(reduced(reader))
        previous=None
        current=next(it,None)
        while current:
            following=next(it,None)
            key,week,rows=current
            segments=tuple(sorted({r["native_segment"] for r in rows if r["kind"]=="STATUS"}))
            scope=(key,week,segments)
            d=direct.process(rows,scope)
            first,last=int(rows[0]["byte_offset"]),int(rows[-1]["byte_offset"])
            d.update(generation=key[0],evidence_generation=key[1],gps_week_candidate=week,
                     first_offset=first,last_offset=last)
            dst.write(json.dumps(d,allow_nan=False)+"\n")
            # Scope, not analysis block boundary, determines allowed overlap.
            def same(v):
                return v is not None and v[:2]==current[:2]
            overlap=(previous[2] if same(previous) else [])+rows+(following[2] if same(following) else [])
            for e in event_intervals(overlap,first,last,a.clock_gap_s,a.increment_tolerance_ms,a.bias_step_ns,a.tow_step_ms):
                counts[e["kind"]]+=1
                for model,v in e.get("residuals_ns",{}).items():
                    aggregate[(e["kind"],model)].add(v)
                if "residuals_ns" in e:
                    aggregate[(e["kind"],"startup_D+1_B+0")].add(e["delta_clkB_ns"]-e["startup_integral_clkD_ns"])
                # Keep all intervals, including quiet intervals, for reproducible statistics.
                events.write(json.dumps(e,allow_nan=False)+"\n")
            if scope!=prior_scope:
                prior_status=None
                prior_scope=scope
            for r in rows:
                if r["kind"]=="STATUS":
                    if not valid_status(r):
                        prior_status=None
                    else:
                        if prior_status is not None:
                            dg=int(r["itow_ms"])-int(prior_status["itow_ms"])
                            du=signed_delta(int(r["startup_ms"]),int(prior_status["startup_ms"]))
                            if dg>0 and du>0 and a.tow_step_ms<=abs(dg-du)<=a.increment_tolerance_ms:
                                counts["StatusLabelStep"]+=1
                                events.write(json.dumps({"kind":"StatusLabelStep","byte_offset":int(r["byte_offset"]),
                                    "previous_status_offset":int(prior_status["byte_offset"]),"itow_ms":int(r["itow_ms"]),
                                    "delta_Bobs_ns":(dg-du)*1000000,"dt_ms":dg,"du_ms":du})+"\n")
                        prior_status=r
                if r["kind"]=="RAWX" and r.get("rawx_clock_reset")=="1":
                    counts["RawxClockReset"]+=1
                    events.write(json.dumps({"kind":"RawxClockReset","byte_offset":int(r["byte_offset"]),
                                             "gpst_ns_local":r["gpst_ns"]})+"\n")
            nblocks+=1
            previous,current=current,following
    summary={"blocks":nblocks,"sync_status":"Unresolved","event_counts":dict(counts),
             "closure_by_event":{k[0]+":"+k[1]:v.result() for k,v in aggregate.items()},
             "policy":{k:v for k,v in vars(a).items() if k not in ("input","output")},
             "note":"All aliases conditional; grid period is explicit policy, not physical synchronization. Direct block edges may truncate pairs. Closure overlaps blocks within evidence scope, owns interval by right CLOCK. Thresholds classify candidate events only."}
    (a.output/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
