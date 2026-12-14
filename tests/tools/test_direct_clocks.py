"""Regression tests for direct grids, continuous events and frozen forecasts."""
import sys
from pathlib import Path
from types import SimpleNamespace
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools"))
from analyze_direct_timebase import DirectAssociation, event_intervals
from analyze_phase_prediction import Availability, PhaseTrack, Prediction, causal_series
from test_receiver_timebase import row


def record(offset,kind,**kw):
    r=row(offset,kind,**kw)
    r.update(native_segment=str(kw.get("native_segment","0")),
             calibrated_segment="0",native_acceptance="Accepted",
             calibrated_acceptance="Accepted")
    return r


def grid_block(begin,end,missing_status=(),drift=0):
    out=[]
    for i in range(begin,end):
        t=100*i
        if i not in missing_status:
            out.append(record(10*i,"STATUS",itow_ms=10000+t,startup_ms=t))
        out.append(record(10*i+1,"SPEED",provider=0,mask=0,native_tag=t+50,calib_ms=t+50))
        out.append(record(10*i+2,"RAWX",gpst_ns=(10000+t)*1000000+drift*1000000))
    return out


class DirectClockTest(unittest.TestCase):
    def test_direct_sparse_status_and_rawx_departure(self):
        a=DirectAssociation(100,10,1)
        first=a.process(grid_block(0,100,(20,30,40),-10),((0,0),0,("0",)))
        second=a.process(grid_block(100,200,(120,130),-25),((0,0),0,("0",)))
        speed=second["streams"]["SPEED:0"]["hypotheses"][1]
        raw=second["streams"]["RAWX"]["hypotheses"][1]
        self.assertEqual(speed["C_calib_minus_startup_ms"]["median"],50)
        self.assertEqual(speed["pairs"],98)
        self.assertEqual(speed["status_coverage"],1)
        self.assertEqual(raw["rawx_local_minus_status_ms"]["median"],-25)
        self.assertEqual(raw["change_from_first_adequate_median_ms"],-15)

    def test_grid_break_no_silent_reseed(self):
        a=DirectAssociation(100,10,1)
        scope=((0,0),0,("0",))
        a.process(grid_block(0,10),scope)
        rs=grid_block(10,20)
        rs[1]["calib_ms"]="1067"
        self.assertEqual(a.process(rs,scope)["streams"]["SPEED:0"]["status"],"GridDiscontinuity")
        self.assertEqual(a.process(grid_block(20,30),scope)["streams"]["SPEED:0"]["status"],"GridDiscontinuity")

    def test_closure_owns_right_endpoint_across_blocks(self):
        rs=[record(0,"STATUS",itow_ms=1000,startup_ms=100),
            record(1,"CLOCK",itow_ms=1000,clock_bias_ns=0,clock_drift_nsps=-600),
            record(2,"STATUS",itow_ms=1101,startup_ms=200),
            record(3,"CLOCK",itow_ms=1101,clock_bias_ns=-61,clock_drift_nsps=-600),
            record(4,"STATUS",itow_ms=1201,startup_ms=300),
            record(5,"CLOCK",itow_ms=1201,clock_bias_ns=999879,clock_drift_nsps=-600)]
        a=list(event_intervals(rs,0,3,2,10,10000,1))
        b=list(event_intervals(rs,4,5,2,10,10000,1))
        self.assertEqual([v["kind"] for v in a+b],["UptimeTowStep","ClockBiasStep"])
        self.assertAlmostEqual(a[0]["candidate_JB_ns"],-.4)
        self.assertEqual(b[0]["candidate_JB_ns"],1000000)

    def test_invalid_status_blocks_integration(self):
        rs=[record(0,"STATUS",itow_ms=1000,startup_ms=100),
            record(1,"CLOCK",itow_ms=1000,clock_bias_ns=0,clock_drift_nsps=-600),
            record(2,"STATUS",itow_ms=1050,startup_ms=150,time_valid=0),
            record(3,"STATUS",itow_ms=1100,startup_ms=200),
            record(4,"CLOCK",itow_ms=1100,clock_bias_ns=-60,clock_drift_nsps=-600)]
        out=list(event_intervals(rs,0,4,2,10,10000,1))
        self.assertEqual(out[0]["kind"],"UnknownDiscontinuity")

    def test_free_running_no_reanchor(self):
        p=Prediction(0,100,{"fixed":1000},[10,60],0)
        results=[]
        for i in range(1,61):
            results.extend(p.step(i,100+1001*i))
        self.assertEqual([v["endpoint_error_ms"] for v in results],[10,60])
        self.assertTrue(p.complete())

    def test_phase_cancel_on_segment(self):
        a=SimpleNamespace(max_anchor_gap_s=2,training_seconds=60,max_history=1000,
                          origin_spacing_s=60,rolling_seconds=10,horizons=[10,60])
        t=PhaseTrack(a)
        out=[]
        for i in range(71):
            out.extend(t.push((1000*i,1000*i,None,"0",""),("0",),i))
        self.assertTrue(any(v["horizon_s"]==10 for v in out))
        t.push((71000,0,None,"1",""),("1",),71)
        self.assertEqual(t.cancelled,1)

    def test_causal_temperature(self):
        rs=[record(0,"RAW",mask=1,native_tag=1000,temperature_c=25),
            record(1,"STATUS",itow_ms=1000,startup_ms=100),
            record(2,"RAW",mask=1,native_tag=2000),
            record(3,"STATUS",itow_ms=1100,startup_ms=200),
            record(4,"RAW",mask=1,native_tag=3000,temperature_c=35),
            record(5,"STATUS",itow_ms=1200,startup_ms=300)]
        s=causal_series(rs,2)["RAW:0"]
        self.assertEqual([v[2] for v in s],[25,None,35])

    def test_native_gap_does_not_split_clock_identity(self):
        t=Availability("RAW:full6")
        out=[]
        for i in range(12):
            out.extend(t.push(1000+i*384,i,("0","0"),0))
        out.extend(t.push(1000+14*384,12,("0","0"),0))
        gaps=[v for v in out if v["kind"]=="MeasurementGap"]
        self.assertEqual(len(gaps),1)
        self.assertEqual(gaps[0]["candidate_missing"],2)
        self.assertEqual(gaps[0]["native_identity"],("0","0"))
        self.assertEqual(t.close("EOF")["observations"],1)


if __name__=="__main__":
    unittest.main()
