import unittest
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools"))
from analyze_thermal_clocks import fit_blocks, validate_block, prepare, series, temperature_design, reported_drift_proxy
from test_receiver_timebase import row
from analyze_receiver_timebase import offset_affine, affine_residual, closure, unique_by


def thermal_block(phase):
    x=np.arange(601,dtype=float)
    temp=25+4*np.sin(x/70+phase)+x/600
    ps=[(int(t*1000),0,float(v),"0","RAW") for t,v in zip(x,temp)]
    a=temperature_design(ps,x,25,2)
    y=a@np.array([42726., .6, .03])
    return ps,x,y


class ThermalClockTest(unittest.TestCase):
    def test_integrated_temperature_frozen_validation(self):
        train=[thermal_block(0),thermal_block(1)]
        hold=thermal_block(2)
        m0=fit_blocks(train,0,25,1e6)
        m2=fit_blocks(train,2,25,1e6)
        self.assertEqual(m2["status"],"Fitted")
        np.testing.assert_allclose(m2["coefficients_ticks_per_s"],[42726,.6,.03],rtol=1e-7)
        self.assertLess(validate_block(m2,*hold)["phase_change_ticks"]["rms"],1e-6)
        self.assertGreater(validate_block(m0,*hold)["phase_change_ticks"]["rms"],10)

    def test_constant_temperature_not_identifiable(self):
        x=np.arange(100,dtype=float)
        ps=[(int(t*1000),0,25.,"0","RAW") for t in x]
        self.assertEqual(fit_blocks([(ps,x,1000*x)],2,25,1e6)["status"],"RankDeficient")

    def test_independent_drift_and_delay_are_confounded(self):
        # A 20 ppm label drift or a linearly varying marking delay gives the
        # same conditional observations. The fit cannot distinguish them.
        pairs=[(int(round(50+0.02*k)),0,0,k*1000,0,0) for k in range(1000)]
        model=offset_affine(pairs)
        self.assertAlmostEqual(model["calibrated_tag_relative_rate_ppm"],20,delta=.2)
        self.assertLess(affine_residual(pairs,model)["rms"],.4)

    def test_wrap_and_segment_boundary(self):
        ps=[(1000,0xfffffff0,25.,"0","RAW"),(2000,84,25.,"0","RAW"),
            (3000,184,25.,"0","RAW")]
        x,y=prepare(ps,3,2,2)
        np.testing.assert_array_equal(y,[0,100,200])
        ps[-1]=(3000,184,25.,"1","RAW")
        self.assertIsNone(prepare(ps,3,2,2))

    def test_no_stale_temperature_or_sample(self):
        rs=[row(0,"RAW",mask=1,native_tag=1000,temperature_c=25,native_segment=0),
            row(1,"STATUS",itow_ms=1000,startup_ms=100),
            row(2,"RAW",mask=1,native_tag=2000,native_segment=0),
            row(3,"STATUS",itow_ms=1100,startup_ms=200),
            row(4,"STATUS",itow_ms=1200,startup_ms=300)]
        streams,status=series(rs,None,2,temperature_age=.01)
        self.assertEqual(status,"Candidate")
        self.assertEqual(len(streams["RAW:0"]),2)
        self.assertEqual(streams["RAW:0"][0][2],25)
        self.assertIsNone(streams["RAW:0"][1][2])

    def test_three_closure_hypotheses(self):
        rs=[row(0,"STATUS",itow_ms=1000,startup_ms=100),
            row(1,"CLOCK",itow_ms=1000,clock_bias_ns=0,clock_drift_nsps=-600),
            row(2,"STATUS",itow_ms=2001,startup_ms=1100),
            row(3,"CLOCK",itow_ms=2001,clock_bias_ns=999399,clock_drift_nsps=-600)]
        out=closure(rs,unique_by([rs[0],rs[2]],lambda r:int(r["itow_ms"])),2,10)
        v=out["candidate_step_only_residual_ns"]
        self.assertLess(v["D+1_B+1"]["rms"],1)
        self.assertGreater(v["D+1_B+0"]["rms"],999999)
        self.assertGreater(v["D+1_B-1"]["rms"],1999999)

    def test_reported_drift_proxy_not_physical_receiver_temperature(self):
        a=SimpleNamespace(min_pairs=3,train_blocks=1,min_temperature_span_c=1,max_condition=1e6,receiver_temperature_provider=0)
        points=[(i*1000,i*1000,20.+i,"","MEAS:0") for i in range(6)]
        rs=[row(i,"CLOCK",itow_ms=i*1000,clock_drift_nsps=-1000+100*i) for i in range(6)]
        state={}
        first=reported_drift_proxy(rs,points,state,a)
        self.assertEqual(first["frozen_models"]["1"]["status"],"Fitted")
        second=reported_drift_proxy(rs,points,state,a)
        self.assertLess(second["models"]["1"]["validation"]["residual_ppm"]["rms"],1e-10)
        self.assertEqual(second["reference"],"ReportedClkD_not_independent_receiver_temperature")


if __name__=="__main__":
    unittest.main()
