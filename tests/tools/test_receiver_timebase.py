import unittest
from pathlib import Path
import sys
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tools"))
from analyze_receiver_timebase import assess_block, blocks, closure, signed_delta, unique_by, speed_candidates, nearest_unique_rawx


def row(offset,kind,**kw):
    r=dict(byte_offset=str(offset),generation="0",evidence_generation="0",kind=kind,
           provider="",mask="",native_tag="",calib_ms="",itow_ms="",startup_ms="",gpst_ns="",
           time_valid="1",clock_bias_ns="",clock_drift_nsps="",speed_raw_word="")
    r.update({k:str(v) for k,v in kw.items()})
    return r


def fixture(base=0, offset=0):
    rows=[]
    for i in range(111):
        u=base+i*100
        g=200000+u
        j=offset+4*i
        rows.extend([row(j,"RAWX",gpst_ns=2448*604800000000000+g*1000000),
                     row(j+1,"STATUS",itow_ms=g,startup_ms=u),
                     row(j+2,"SPEED",provider=0,mask=0,native_tag=u+50,calib_ms=u+50)])
    return rows


class ReceiverTimebaseTest(unittest.TestCase):
    def test_aliases_and_heldout(self):
        a=SimpleNamespace(rawx_status_tolerance_ms=20,increment_tolerance_ms=10,
                          clock_gap_s=2,epoch_search=1,min_pairs=30,block_seconds=10)
        models={}
        one=assess_block(fixture(),2448,(0,0),models,a)
        hs=one["providers"][0]["hypotheses"]
        self.assertEqual([h["frozen_C_ms"] for h in hs],[150,50,-50])
        self.assertEqual(one["providers"][0]["adequate_candidate_count"],3)
        self.assertEqual(one["providers"][0]["selection"],"UnresolvedEpochAlias")
        two=assess_block(fixture(12000,1000),2448,(0,0),models,a)
        self.assertTrue(all(h["mode"]=="HeldOutCandidate" and h["holdout_C_residual_ms"]["rms"]==0
                            for h in two["providers"][0]["hypotheses"]))

    def test_closure_integer_step(self):
        rs=[row(0,"STATUS",itow_ms=1000,startup_ms=100),
            row(1,"CLOCK",itow_ms=1000,clock_bias_ns=0,clock_drift_nsps=-600),
            row(2,"STATUS",itow_ms=2001,startup_ms=1100),
            row(3,"CLOCK",itow_ms=2001,clock_bias_ns=999399,clock_drift_nsps=-600)]
        out=closure(rs,unique_by([rs[0],rs[2]],lambda r:int(r["itow_ms"])),2,10)
        self.assertEqual(out["integer_offset_steps"],1)
        self.assertAlmostEqual(out["closure_sum_ns"],-.4,places=5)

    def test_duplicate_and_boundary(self):
        self.assertEqual(unique_by([{"x":1},{"x":1}],lambda r:r["x"]),{})
        self.assertEqual(signed_delta(4,0xfffffff0),20)
        rs=fixture()
        rs[-1]["evidence_generation"]="1"
        out=list(blocks(rs,600,1000))
        self.assertEqual(len(out),2)
        self.assertEqual(out[1][0],(0,1))

    def test_missing_rawx_keeps_native_slot(self):
        rows=fixture()
        raw=[r for r in rows if r["kind"]=="RAWX"]
        raw.pop(50)
        statuses={int(r["itow_ms"]):r for r in rows if r["kind"]=="STATUS"}
        speed=[r for r in rows if r["kind"]=="SPEED"]
        match=nearest_unique_rawx(raw,statuses,20)
        pairs,_,status,_=speed_candidates(speed,raw,match,0,10)
        self.assertEqual(status,"CandidateGrid")
        self.assertEqual(set(v[0] for v in pairs),{50})

    def test_integer_slip_rejected(self):
        rows=fixture()
        # A persistent 100 ms jump appears in startup and iTOW associations;
        # the grid cannot silently concatenate it.
        raw=[r for r in rows if r["kind"]=="RAWX"]
        statuses={int(r["itow_ms"]):r for r in rows if r["kind"]=="STATUS"}
        for r in list(statuses.values())[55:]:
            r["startup_ms"]=str(int(r["startup_ms"])+100)
        speed=[r for r in rows if r["kind"]=="SPEED"]
        _,_,status,_=speed_candidates(speed,raw,nearest_unique_rawx(raw,statuses,20),0,10)
        self.assertEqual(status,"AssociationDiscontinuity")

    def test_invalid_status_between_clocks(self):
        rs=[row(0,"STATUS",itow_ms=1000,startup_ms=100),
            row(1,"CLOCK",itow_ms=1000,clock_bias_ns=0,clock_drift_nsps=-600),
            row(2,"STATUS",itow_ms=1500,startup_ms=600,time_valid=0),
            row(3,"STATUS",itow_ms=2000,startup_ms=1100),
            row(4,"CLOCK",itow_ms=2000,clock_bias_ns=-600,clock_drift_nsps=-600)]
        out=closure(rs,{1000:rs[0],2000:rs[3]},2,10)
        self.assertEqual(out["intervals"],0)


if __name__=="__main__":
    unittest.main()
