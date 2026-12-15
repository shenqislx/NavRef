"""Small independent regression for the offline RAW experiment."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"tools"))
from analyze_raw_clock import anchors, forecasts


class RawClockTest(unittest.TestCase):
    def test_only_fresh_raw_anchor(self):
        base = dict(generation="0", evidence_generation="0", native_segment="0",
                    mask="63", native_acceptance="Accepted", native_unwrapped_tick="100",
                    time_valid="1", rawx_clock_reset="0")
        rows = [dict(base, kind="RAW", byte_offset="0"),
                dict(base, kind="RAWX", byte_offset="1", gpst_ns="1000000000"),
                dict(base, kind="RAWX", byte_offset="2", gpst_ns="2000000000"),
                dict(base, kind="RAW", byte_offset="3"),
                dict(base, kind="RAWX", byte_offset="4", gpst_ns="3000000000", evidence_generation="1")]
        self.assertEqual(list(anchors(rows)), [(("0","0","0"),1000000000,100,1,0)])

    def test_frozen_prediction_after_rate_change(self):
        # Independent time labels; 1000 ticks/s until 600 s, 1001 afterward.
        segment = [(("0","0","0"), i*1000000000,
                    1000*i+max(0,i-600), i*2+1,i*2) for i in range(661)]
        rows = list(forecasts(segment, horizons=(10,60)))
        self.assertEqual(len(rows),4)
        for row in rows:
            self.assertAlmostEqual(row["endpoint_ms"],row["horizon_s"],places=7)


if __name__ == "__main__":
    unittest.main()
