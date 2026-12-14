"""Independent analytic physical clock fixture; no shared design matrix truth."""
import unittest
import math
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools"))
from test_receiver_timebase import row
from analyze_thermal_clocks import analyze, fit_blocks


def physical_block(index, segment=0, receiver_ppm=-0.6, sensor_ppm=20., temp_ppm_per_c=2.):
    rows=[]
    for k in range(60):
        t=index*60+k
        temperature=25+5*math.sin(t/80)
        # Analytic integral of an independent physical oscillator model.
        # Receiver and sensor share ideal time only, not frequency.
        sensor_seconds=(1+sensor_ppm*1e-6)*t+temp_ppm_per_c*1e-6*400*(1-math.cos(t/80))
        startup=round(100000+(1+receiver_ppm*1e-6)*t*1000)
        tick=(4294900000+round(42726*sensor_seconds))%(1<<32)
        off=(index*60+k)*4
        rows.extend([row(off,"RAW",mask=1,native_tag=tick,temperature_c=temperature,
                         native_segment=segment,native_acceptance="Accepted"),
                     row(off+1,"STATUS",itow_ms=200000+t*1000,startup_ms=startup,native_segment=0)])
    return rows


def policy():
    return SimpleNamespace(raw_temperature_provider=None,receiver_temperature_provider=None,
                           max_anchor_gap_s=2,temperature_max_age_s=2,block_seconds=60,
                           min_pairs=30,min_coverage=.9,raw_nominal_hz=42726,meas_nominal_hz=None,
                           train_blocks=3,min_temperature_span_c=1,max_condition=1e6)


class IndependentClockTest(unittest.TestCase):
    def test_independent_oscillators_and_native_wrap(self):
        a=policy()
        state={}
        for k in range(3):
            result=analyze(physical_block(k),a,state,(0,0))
        fit=result["streams"]["RAW:0"]["frozen_models"]["1"]
        self.assertEqual(fit["status"],"Fitted")
        self.assertAlmostEqual((fit["coefficients_ticks_per_s"][0]/42726-1)*1e6,
                               20.6+2*(fit["reference_temperature_c"]-25),delta=8)
        self.assertAlmostEqual(fit["temperature_sensitivity_at_reference_ppm_per_c"],2,delta=3)
        out=analyze(physical_block(3),a,state,(0,0))["streams"]["RAW:0"]
        self.assertEqual(out["models"]["1"]["validation"]["status"],"HeldOutCandidate")
        self.assertLess(out["models"]["1"]["validation"]["phase_change_equivalent_ms"]["rms"],2)

    def test_native_reset_between_blocks_restarts_training(self):
        a=policy()
        state={}
        for k in range(3):
            analyze(physical_block(k),a,state,(0,0))
        out=analyze(physical_block(3,segment=1,sensor_ppm=80),a,state,(0,0))["streams"]["RAW:0"]
        self.assertEqual(out["thermal_status"],"TrainingCandidate")
        self.assertNotIn("models",out)
        self.assertEqual(len(state["RAW:0"]["train"]),1)

    def test_time_temperature_collinearity(self):
        # Linear warmup exactly confounds temperature with elapsed-time drift.
        blocks=[]
        for k in range(3):
            x=np.arange(60,dtype=float)
            e=60*k
            ps=[(int(t*1000),0,20+.02*(e+t),"0","RAW") for t in x]
            # Independent analytic integral of a time trend, no temperature cause.
            y=42726*x+.001*(e*x+x*x/2)
            blocks.append((ps,x,y,e))
        self.assertEqual(fit_blocks(blocks,0,20,1e6,True)["status"],"Fitted")
        self.assertEqual(fit_blocks(blocks,1,20,1e6,True)["status"],"RankDeficientOrIllConditioned")

    def test_rejected_tag_not_used(self):
        rows=physical_block(0)
        r=row(2,"RAW",mask=1,native_tag=123,temperature_c=999,native_segment=0,native_acceptance="Rejected")
        # Place just before second STATUS, after second accepted RAW.
        r["byte_offset"]="4"
        rows.insert(3,r)
        # Direct analyze intentionally tests parser/anchor selection, not duplicate wire offsets.
        out=analyze(rows,policy(),{},(0,0))["streams"]["RAW:0"]
        self.assertEqual(out["status"],"CandidateRate")
        self.assertLess(out["temperature_c"]["max"],31)


if __name__=="__main__":
    unittest.main()
