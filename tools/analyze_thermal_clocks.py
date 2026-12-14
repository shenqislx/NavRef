#!/usr/bin/env python3
"""Conditional multi-clock rates and thermal identification.

Reference is the NAV-STATUS startup counter, not true GPST. Latest fresh
wire-order tags are not simultaneous sampling events. Temperature is an
observed sensor temperature or explicitly selected proxy, not oscillator die
temperature. No calibrated timestamps or latency estimates are generated.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from bisect import bisect_left
from pathlib import Path

import numpy as np

from analyze_receiver_timebase import blocks, signed_delta, stats, unique_by


def interpolate_temperature(observations, targets, rate, max_age):
    """Candidate same-label-domain temperature interpolation, no crossing boundaries.

    Tags are modular, relative to the first target, with a bounded age in seconds.
    Never assume a proxy from a different time domain has the same native counter.
    """
    if not observations or not targets or rate<=0:
        return [None]*len(targets)
    origin=targets[0]
    ts=[signed_delta(tag,origin)/rate for tag,_ in observations]
    if any(b<=a for a,b in zip(ts,ts[1:])):
        return [None]*len(targets)
    result=[]
    for tag in targets:
        x=signed_delta(tag,origin)/rate
        k=bisect_left(ts,x)
        if k<len(ts) and ts[k]==x:
            result.append(observations[k][1])
        elif 0<k<len(ts) and x-ts[k-1]<=max_age and ts[k]-x<=max_age:
            a,b=observations[k-1][1],observations[k][1]
            result.append(a+(b-a)*(x-ts[k-1])/(ts[k]-ts[k-1]))
        elif k>0 and x-ts[k-1]<=max_age:
            result.append(observations[k-1][1])
        else:
            result.append(None)
    return result


def series(rows, proxy_provider, max_gap, receiver_proxy_provider=None, temperature_age=2.0):
    """Fresh anchors plus bounded native-tag interpolation; proxies on STATUS time only."""
    latest, temps, result = {}, {}, defaultdict(list)
    native_temperatures=defaultdict(list)
    proxy_temperatures=defaultdict(list)
    proxy_segments=defaultdict(set)
    previous = None
    status_rows = [r for r in rows if r["kind"] == "STATUS"]
    status_unique = unique_by(status_rows, lambda r: int(r["itow_ms"]))
    if len({r.get("native_segment","") for r in status_rows})!=1 or len(status_unique) != len(status_rows) or any(r["time_valid"] != "1" for r in status_rows):
        return {}, "AmbiguousOrInvalidStatus"
    for r in rows:
        k = r["kind"]
        if k=="CLOCK_BOUNDARY":
            # Does not invalidate sensor rate data by itself.
            continue
        if k in ("RAW", "MEAS", "SPEED"):
            provider = r["provider"]
            tag = int(r["native_tag"])
            mask = int(r["mask"])
            accepted=r.get("native_acceptance","Accepted")=="Accepted"
            ca=r.get("calibrated_acceptance","Accepted")=="Accepted"
            ns=r.get("native_segment") or "0"
            cs=r.get("calibrated_segment") or "0"
            tc=r.get("temperature_c")
            if tc and accepted and math.isfinite(float(tc)):
                v=float(tc)
                source="RAW" if k=="RAW" else "MEAS:"+provider
                temps[source]=v
                proxy_segments[source].add(ns)
                # RAW tags use the RAW native segment. For MEAS, temperature
                # shares a candidate provider label domain, not proven hardware.
                native_temperatures[(source+":native",ns if k=="RAW" else "provider")].append((tag,v,ns))
                if k!="RAW" and ca and r["time_valid"]=="1" and r["calib_ms"]:
                    native_temperatures[(source+":calib","provider")].append((int(r["calib_ms"]),v,cs))
            if k=="RAW":
                if accepted:
                    for axis in range(6):
                        if mask & (1<<axis):
                            latest["RAW:"+str(axis)]=(tag,ns,"RAW")
            else:
                group=k+":"+provider+":"+str(mask)
                if accepted:
                    latest[group+":native"]=(tag,ns,"MEAS:"+provider)
                if ca and accepted and r["time_valid"]=="1" and r["calib_ms"]:
                    latest[group+":calib"]=(int(r["calib_ms"]),cs+"|"+ns,"MEAS:"+provider)
        if k!="STATUS":
            continue
        u,g=int(r["startup_ms"]),int(r["itow_ms"])
        if previous is not None:
            du,dg=signed_delta(u,previous[0]),g-previous[1]
            if not (0<du<=max_gap*1000 and dg>0 and abs(du-dg)<=10):
                return {}, "StatusDiscontinuity"
        previous=(u,g)
        for source,value in temps.items():
            proxy_temperatures[source].append((u,value))
        for name,(tag,segment,source) in latest.items():
            result[name].append((u,tag,None,segment,source))
        result["STATUS:itow"].append((u,g,None,r.get("native_segment",""),""))
        latest.clear()
        temps.clear()
    for source,segments in proxy_segments.items():
        if len(segments)!=1: proxy_temperatures[source]=[]
    for name,points in result.items():
        source=points[0][4]
        segments={p[3] for p in points}
        values=[None]*len(points)
        provenance=source
        if name=="STATUS:itow":
            if receiver_proxy_provider is not None:
                provenance="MEAS:"+str(receiver_proxy_provider)+":STATUS_proxy"
                values=interpolate_temperature(proxy_temperatures["MEAS:"+str(receiver_proxy_provider)],
                    [p[0] for p in points],1000.,temperature_age)
        elif len(segments)==1:
            domain="calib" if name.endswith(":calib") else "native"
            obs=native_temperatures.get((source+":"+domain,points[0][3] if source=="RAW" else "provider"),[])
            # Refuse a temperature stream with multiple candidate segments.
            if len({v[2] for v in obs})==1 and len(points)>1:
                dt=signed_delta(points[-1][0],points[0][0])/1000
                ds=signed_delta(points[-1][1],points[0][1])
                if dt>0 and ds>0:
                    provenance=source+":"+domain+":candidate_tag:"+obs[0][2]
                    values=interpolate_temperature([(a,b) for a,b,_ in obs],[p[1] for p in points],ds/dt,temperature_age)
            if source=="RAW" and not any(v is not None for v in values) and proxy_provider is not None:
                provenance="MEAS:"+str(proxy_provider)+":STATUS_proxy"
                values=interpolate_temperature(proxy_temperatures["MEAS:"+str(proxy_provider)],
                    [p[0] for p in points],1000.,temperature_age)
        result[name]=[(a,b,v,d,provenance) for (a,b,_,d,_),v in zip(points,values)]
    return result,"Candidate"


def prepare(points, min_pairs, min_span, max_gap):
    """Return centered unwrapped native tick series; reject unresolved cuts."""
    if len(points)<min_pairs or len({p[3] for p in points})!=1:
        return None
    x = np.zeros(len(points))
    y = np.zeros(len(points))
    for i in range(1,len(points)):
        du = signed_delta(points[i][0],points[i-1][0])
        ds = signed_delta(points[i][1],points[i-1][1])
        if du<=0 or du>1000*max_gap or ds<=0:
            return None
        x[i]=x[i-1]+du/1000
        y[i]=y[i-1]+ds
    if x[-1]<min_span:
        return None
    return x,y


def temperature_design(points, x, tref, degree, trend=False, elapsed=0.):
    """Integrated temperature features, trapezoidal over receiver-clock seconds."""
    columns=[x]
    if trend:
        columns.append(elapsed*x+0.5*x*x)
    if degree:
        if any(p[2] is None or p[4]!=points[0][4] for p in points):
            return None
        temp=np.asarray([p[2] for p in points])-tref
        for power in range(1,degree+1):
            q=temp**power
            columns.append(np.r_[0.,np.cumsum((q[1:]+q[:-1])*.5*np.diff(x))])
    return np.column_stack(columns)


def fit_blocks(block_data, degree, tref, max_condition, trend=False, jackknife=True):
    """Independent nuisance intercept per training block; solve with scaled SVD.

    Centering each block removes its arbitrary phase origin. This identifies
    tick-rate coefficients, not the clock zero point. Rank and condition refer
    to the column-normalized, block-centered design; also export feature norms.
    """
    matrices, values = [], []
    for block in block_data:
        points,x,y=block[:3]
        elapsed=block[3] if len(block)>3 else 0.
        a=temperature_design(points,x,tref,degree,trend,elapsed)
        if a is None:
            return {"status":"MissingTemperature"}
        matrices.append(a-a.mean(axis=0))
        values.append(y-y.mean())
    a,b=np.vstack(matrices),np.concatenate(values)
    norms=np.linalg.norm(a,axis=0)
    if np.any(norms<=1e-12):
        return {"status":"RankDeficient","rank":int(np.sum(norms>1e-12))}
    z=a/norms
    coef,_,rank,singular=np.linalg.lstsq(z,b,rcond=1e-10)
    cond=float(singular[0]/singular[-1]) if singular[-1]>0 else None
    k=degree+1+int(trend)
    if rank!=k or cond is None or cond>max_condition:
        return {"status":"RankDeficientOrIllConditioned","rank":int(rank),"condition":cond}
    coef=coef/norms
    if coef[0]<=0:
        return {"status":"NonpositiveReferenceRate"}
    err=a@coef-b
    dof=len(b)-len(block_data)-k
    result={"status":"Fitted","reference_temperature_c":tref,"degree":degree,"time_trend":trend,
            "coefficients_ticks_per_s":coef.tolist(),"rank":int(rank),"condition":cond,
            "feature_norms":norms.tolist(),"normalized_singular_values":singular.tolist(),"training_points":len(b),
            "training_centered_rms_ticks":float(np.sqrt(np.mean(err**2)))}
    if dof>0:
        _,sv,vh=np.linalg.svd(z,full_matrices=False)
        q=(vh.T/sv)/norms[:,None]
        cov=(float(err@err)/dof)*(q@q.T)
        se=np.sqrt(np.maximum(np.diag(cov),0))
        denom=np.outer(se,se)
        corr=np.divide(cov,denom,out=np.zeros_like(cov),where=denom>0)
        result.update(iid_standard_error=se.tolist(),iid_parameter_correlation=corr.tolist(),
                      uncertainty_assumption="IID_only_not_correlated_wire_phase")
    if degree:
        start=1+int(trend)
        result["temperature_sensitivity_at_reference_ppm_per_c"]=float(coef[start]/coef[0]*1e6)
    if jackknife and len(block_data)>=3:
        fits=[fit_blocks(block_data[:i]+block_data[i+1:],degree,tref,max_condition,trend,False)
              for i in range(len(block_data))]
        valid=[f["coefficients_ticks_per_s"] for f in fits if f["status"]=="Fitted"]
        result["leave_one_block_out_valid"]=len(valid)
        if len(valid)==len(fits):
            v=np.asarray(valid)
            result["leave_one_block_out_min"]=v.min(axis=0).tolist()
            result["leave_one_block_out_max"]=v.max(axis=0).tolist()
    return result


def validate_block(model, points, x, y, elapsed=0.):
    """Frozen rate coefficients; anchor only to first held-out native tag.

    This validates conditional phase *changes* inside a held-out block, not
    absolute epoch or a free-running clock across block boundaries.
    """
    if model["status"]!="Fitted":
        return {"status":model["status"]}
    a=temperature_design(points,x,model["reference_temperature_c"],model["degree"],model.get("time_trend",False),elapsed)
    if a is None:
        return {"status":"MissingTemperature"}
    coef=np.asarray(model["coefficients_ticks_per_s"])
    prediction=a@coef
    if np.any(np.diff(prediction)<=0):
        return {"status":"NonpositivePredictedIncrement"}
    residual=y-prediction
    return {"status":"HeldOutCandidate","phase_change_ticks":stats(residual.tolist()),
            "centered_residual_ticks":stats((residual-residual.mean()).tolist()),
            "end_of_block_error_ticks":float(residual[-1]),
            "phase_change_equivalent_ms":stats((1000*residual/coef[0]).tolist()),
            "end_of_block_error_ms":float(1000*residual[-1]/coef[0])}


def block_rate(x,y):
    xc,yc=x-x.mean(),y-y.mean()
    slope=float(np.dot(xc,yc)/np.dot(xc,xc))
    return {"ticks_per_startup_s":slope,"centered_rms_ticks":float(np.sqrt(np.mean((yc-slope*xc)**2)))}


def nominal_for(name,args):
    if name.startswith("RAW:"):
        return args.raw_nominal_hz
    if name.endswith(":calib") or name=="STATUS:itow":
        return 1000.
    return args.meas_nominal_hz


def reported_drift_proxy(rows, status_points, state, args):
    """Model reported clkD against explicitly chosen IMU temperature proxy.

    This is a conditional regression of the *reported* drift, not a physical
    receiver oscillator characterization. Join unique exact-iTOW STATUS/CLOCK
    and temperature observed in the preceding wire interval.
    """
    temps={p[1]:p[2] for p in status_points if p[2] is not None}
    clocks=unique_by([r for r in rows if r["kind"]=="CLOCK"],lambda r:int(r["itow_ms"]))
    pairs=[(temps[k],int(r["clock_drift_nsps"])/1000) for k,r in clocks.items()
           if k in temps and r["time_valid"]=="1"]
    result={"pairs":len(pairs),"source":"MEAS:"+str(args.receiver_temperature_provider),
            "reference":"ReportedClkD_not_independent_receiver_temperature"}
    if len(pairs)<args.min_pairs:
        result["status"]="InsufficientCoverage"
        return result
    s=state.setdefault("reported_clkD_proxy",{"train":[],"models":None})
    def design(temperature, tref, degree):
        z=np.asarray(temperature)-tref
        return np.column_stack([z**k for k in range(degree+1)])
    if s["models"] is None:
        s["train"].append(pairs)
        result["status"]="TrainingCandidate"
        if len(s["train"])>=args.train_blocks:
            data=np.asarray([v for block in s["train"] for v in block])
            tref=float(np.median(data[:,0]))
            spread=float(np.ptp(data[:,0]))
            s["models"]={}
            for degree in range(3):
                if degree and spread<args.min_temperature_span_c:
                    model={"status":"InsufficientTemperatureExcitation"}
                else:
                    a=design(data[:,0],tref,degree)
                    norms=np.linalg.norm(a,axis=0)
                    if np.any(norms<=1e-12):
                        model={"status":"RankDeficient"}
                    else:
                        coef,_,rank,sv=np.linalg.lstsq(a/norms,data[:,1],rcond=1e-10)
                        cond=float(sv[0]/sv[-1]) if sv[-1]>0 else None
                        model={"status":"RankDeficientOrIllConditioned","rank":int(rank),"condition":cond}
                        if rank==degree+1 and cond is not None and cond<=args.max_condition:
                            model.update(status="Fitted",degree=degree,reference_temperature_c=tref,
                                coefficients_ppm=(coef/norms).tolist(),training_temperature_range_c=[float(data[:,0].min()),float(data[:,0].max())],
                                training_rms_ppm=float(np.sqrt(np.mean((a@(coef/norms)-data[:,1])**2))))
                s["models"][str(degree)]=model
            s["train"].clear()
            result["frozen_models"]=s["models"]
    else:
        result["status"]="HeldOutCandidate"
        data=np.asarray(pairs)
        result["models"]={}
        for degree,model in s["models"].items():
            v={"status":model["status"]}
            if model["status"]=="Fitted":
                a=design(data[:,0],model["reference_temperature_c"],model["degree"])
                v={"status":"HeldOutCandidate","residual_ppm":stats((data[:,1]-a@np.asarray(model["coefficients_ppm"])).tolist()),
                    "temperature_outside_training_range":bool(data[:,0].min()<model["training_temperature_range_c"][0] or data[:,0].max()>model["training_temperature_range_c"][1])}
            result["models"][degree]={"frozen":model,"validation":v}
    return result


def analyze(rows, args, state, scope):
    scope=(scope,tuple(sorted({r.get("native_segment","") for r in rows if r["kind"]=="STATUS"})))
    if state.get("scope")!=scope:
        state.clear()
        state["scope"]=scope
    streams, status=series(rows,args.raw_temperature_provider,args.max_anchor_gap_s,args.receiver_temperature_provider,args.temperature_max_age_s)
    reported=[int(r["clock_drift_nsps"])/1000 for r in rows
              if r["kind"]=="CLOCK" and r["time_valid"]=="1"]
    out={"status":status,"reported_clkD_ppm":stats(reported),
         "reported_clkD_reference":"UnresolvedReportedClockConvention",
         "streams":{}}
    if args.receiver_temperature_provider is not None and status=="Candidate":
        out["reported_clkD_proxy_model"]=reported_drift_proxy(rows,streams.get("STATUS:itow",[]),state,args)
    for old in list(state):
        if old not in ("scope","reported_clkD_proxy") and old not in streams: state.pop(old)
    if status!="Candidate": state.pop("reported_clkD_proxy",None)
    for name,points in streams.items():
        data=prepare(points,args.min_pairs,args.block_seconds*.9,args.max_anchor_gap_s)
        original_status=sum(r["kind"]=="STATUS" for r in rows)
        info={"pairs":len(points),"original_status_rows":original_status,"pair_coverage":len(points)/max(1,original_status),"status":"InsufficientCoverage"}
        out["streams"][name]=info
        if data is None or info["pair_coverage"]<args.min_coverage:
            # Do not silently preserve state across an unresolved native segment.
            state.pop(name,None)
            continue
        x,y=data
        local=block_rate(x,y)
        nominal=nominal_for(name,args)
        if nominal is not None:
            local["relative_rate_ppm"]=(local["ticks_per_startup_s"]/nominal-1)*1e6
        info.update(status="CandidateRate",span_s=float(x[-1]),local_rate=local,
                    max_anchor_gap_s=float(np.max(np.diff(x))),native_segment=points[0][3])
        thermal=[p[2] for p in points if p[2] is not None]
        info["temperature_coverage"]=len(thermal)/len(points)
        info["temperature_c"]=stats(thermal)
        info["temperature_source"]=points[0][4]
        # Separate all-available constant-rate baseline from thermal comparison.
        # Thermal M0/M1/M2 are trained on exactly the same complete blocks.
        identity=(points[0][3],)
        if name in state and state[name]["identity"]!=identity:
            state.pop(name)
        s=state.setdefault(name,{"identity":identity,"origin":points[0][0],"baseline_train":[],"baseline":None,"train":[],"models":None,"provenance":None})
        if "last_anchor" in s:
            gap=signed_delta(points[0][0],s["last_anchor"])/1000
            if gap<=0 or gap>args.max_anchor_gap_s:
                state.pop(name);info["status"]="CrossBlockAnchorGap";continue
        s["last_anchor"]=points[-1][0]
        elapsed=signed_delta(points[0][0],s["origin"])/1000
        if elapsed<0:
            state.pop(name);info["status"]="CounterCycleUnresolved";continue
        if s["baseline"] is None:
            s["baseline_train"].append((points,x,y,elapsed))
            if len(s["baseline_train"])>=args.train_blocks:
                s["baseline"]=fit_blocks(s["baseline_train"],0,0.,args.max_condition)
                s["time_baseline"]=fit_blocks(s["baseline_train"],0,0.,args.max_condition,True)
                s["baseline_train"].clear()
                info["frozen_all_available_constant"]=s["baseline"]
                info["frozen_all_available_time"]=s["time_baseline"]
        else:
            info["all_available_constant_validation"]=validate_block(s["baseline"],points,x,y)
            info["all_available_time_validation"]=validate_block(s["time_baseline"],points,x,y,elapsed)
        if len(thermal)!=len(points) or len({p[4] for p in points})!=1:
            info["thermal_status"]="MissingOrMixedTemperature"
            continue
        if s["provenance"] is None:
            s["provenance"]=points[0][4]
        if s["provenance"]!=points[0][4]:
            info["thermal_status"]="TemperatureSourceChanged"
            s["provenance"]=points[0][4];s["train"]=[];s["models"]=None
            continue
        if s["models"] is None:
            s["train"].append((points,x,y,elapsed))
            info["thermal_status"]="TrainingCandidate"
            if len(s["train"])>=args.train_blocks:
                all_t=[p[2] for ps,_,_,_ in s["train"] for p in ps]
                tref=float(np.median(all_t))
                spread=max(all_t)-min(all_t)
                s["models"]={}
                for label,degree,trend in (("0",0,False),("1",1,False),("2",2,False),("time",0,True),("joint",1,True)):
                    if degree and spread<args.min_temperature_span_c:
                        model={"status":"InsufficientTemperatureExcitation"}
                    else:
                        model=fit_blocks(s["train"],degree,tref,args.max_condition,trend)
                    model["training_temperature_span_c"]=spread
                    model["training_temperature_range_c"]=[min(all_t),max(all_t)]
                    s["models"][label]=model
                s["train"].clear()
                info["frozen_models"]=s["models"]
        else:
            info["thermal_status"]="HeldOutCandidate"
            info["models"]={}
            for degree,model in s["models"].items():
                v=validate_block(model,points,x,y,elapsed)
                ran=model.get("training_temperature_range_c")
                v["temperature_outside_training_range"]=bool(ran and
                    (min(thermal)<ran[0] or max(thermal)>ran[1]))
                info["models"][degree]={"frozen":model,"validation":v}
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--block-seconds",type=int,default=600)
    p.add_argument("--max-rows",type=int,default=200000)
    p.add_argument("--train-blocks",type=int,default=3)
    p.add_argument("--min-pairs",type=int,default=30)
    p.add_argument("--max-anchor-gap-s",type=float,default=2)
    p.add_argument("--min-temperature-span-c",type=float,default=1)
    p.add_argument("--max-condition",type=float,default=1e6)
    p.add_argument("--temperature-max-age-s",type=float,default=2.)
    p.add_argument("--min-coverage",type=float,default=.9)
    p.add_argument("--raw-nominal-hz",type=float)
    p.add_argument("--meas-nominal-hz",type=float)
    p.add_argument("--raw-temperature-provider",type=int)
    p.add_argument("--receiver-temperature-provider",type=int,help="Explicit IMU temperature proxy, not receiver die temperature")
    args=p.parse_args()
    if not (10<=args.block_seconds<=3600 and 100<=args.max_rows<=1000000 and
            1<=args.train_blocks<=5 and args.min_pairs>=3 and
            0<args.max_anchor_gap_s<=10 and 0<args.min_temperature_span_c<100 and
            1<args.max_condition<=1e10 and 0<args.temperature_max_age_s<=60 and 0<args.min_coverage<=1):
        p.error("invalid thermal analysis policy")
    for v in (args.raw_nominal_hz,args.meas_nominal_hz):
        if v is not None and (not math.isfinite(v) or v<=0):
            p.error("nominal tick rates must be finite and positive")
    for provider in (args.raw_temperature_provider,args.receiver_temperature_provider):
        if provider is not None and not 0<=provider<=65535:
            p.error("invalid temperature proxy provider")
    args.output.mkdir(parents=True,exist_ok=False)
    state={}
    count=0
    with args.input.open(newline="",encoding="utf-8") as src, (args.output/"thermal_blocks.jsonl").open("w") as dst:
        reader=csv.DictReader(src)
        if not {"temperature_c","record_index","native_segment","rawx_clock_reset","tacc_ns","facc_psps","native_acceptance","calibrated_acceptance","calibrated_segment"}<=set(reader.fieldnames or []):
            raise ValueError("requires timebase schema 3 (clock-assess schema 5)")
        for key,week,rows in blocks(reader,args.block_seconds,args.max_rows):
            record=analyze(rows,args,state,(key,week))
            record.update(generation=key[0],evidence_generation=key[1],gps_week_candidate=week,
                          first_offset=int(rows[0]["byte_offset"]),last_offset=int(rows[-1]["byte_offset"]))
            dst.write(json.dumps(record,allow_nan=False)+"\n")
            count+=1
    with (args.output/"summary.json").open("w") as dst:
        json.dump({"blocks":count,"sync_status":"Unresolved","reference":"NAV-STATUS startup counter",
                   "policy":{k:v for k,v in vars(args).items() if k not in ("input","output")},
                   "note":"All rates are conditional file-order evidence; no receiver die temperature, oscillator topology, absolute GPST or physical delay inferred. Thermal fits use per-block nuisance intercepts and frozen coefficients; held-out phase changes use first held-out tag as origin."},dst,indent=2)


if __name__=="__main__":
    main()
