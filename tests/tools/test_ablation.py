#!/usr/bin/env python3
"""Unit tests for the generic UBX ablation runner."""
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("run_ablation", ROOT / "tools" / "run_ablation.py")
ABLATION = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ABLATION)


class AblationRunnerTest(unittest.TestCase):
    """Check case flags, config writing and clock-hash rejection."""

    def test_ablation_ladder_adds_one_feature_at_a_time(self):
        ids = [case["id"] for case in ABLATION.ABLATION]
        self.assertEqual(
            ids,
            ["gnss_only", "eskf", "eskf_tdcp", "eskf_tdcp_zupt", "eskf_full", "rts_full"],
        )
        self.assertFalse(ABLATION.ABLATION[1]["enable_tdcp"])
        self.assertTrue(ABLATION.ABLATION[2]["enable_tdcp"])
        self.assertFalse(ABLATION.ABLATION[2]["enable_zupt"])
        self.assertTrue(ABLATION.ABLATION[3]["enable_zupt"])
        self.assertFalse(ABLATION.ABLATION[3]["enable_nhc"])
        self.assertTrue(ABLATION.ABLATION[4]["enable_nhc"])
        self.assertEqual(ABLATION.ABLATION[5]["fusion_mode"], "loosely_coupled_rts")

    def test_write_solve_config_loads_shared_clock_for_ins_cases(self):
        args = type("Args", (), {})()
        args.rover = Path("/data/rover.ubx")
        args.navigation = Path("/data/nav.rnx")
        args.ionex = Path("/data/gim.inx")
        args.elevation_mask_deg = 10.0
        args.ionosphere = "gim"
        args.gps_minus_utc_s = 18
        args.pressure_hpa = 1013.25
        args.temperature_k = 288.15
        args.relative_humidity = 0.50
        args.receiver_id = "f9k"
        case = ABLATION.ABLATION[4]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "eskf_full.yaml"
            ABLATION.write_solve_config(
                path, args, case, Path(directory) / "run", Path("/data/clock.json")
            )
            text = path.read_text()
        self.assertIn("mode: load", text)
        self.assertIn("enable_nhc: true", text)
        self.assertIn("enable_tdcp: true", text)
        self.assertNotIn("gnss_outage_windows", text)

    def test_write_solve_config_resolves_relative_input_paths(self):
        args = type("Args", (), {})()
        args.rover = Path("data/rover.ubx")
        args.navigation = Path("products/nav.rnx")
        args.ionex = Path("products/gim.inx")
        args.elevation_mask_deg = 10.0
        args.ionosphere = "gim"
        args.gps_minus_utc_s = 18
        args.pressure_hpa = 1013.25
        args.temperature_k = 288.15
        args.relative_humidity = 0.50
        args.receiver_id = "f9k"
        case = ABLATION.ABLATION[4]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "eskf_full.yaml"
            ABLATION.write_solve_config(
                path, args, case, Path("output/run"), Path("output/clock.json")
            )
            text = path.read_text()
        self.assertIn(f"  rover: {Path('data/rover.ubx').resolve()}", text)
        self.assertIn(f"  navigation: {Path('products/nav.rnx').resolve()}", text)
        self.assertIn(f"  ionex: {Path('products/gim.inx').resolve()}", text)
        self.assertIn(f"  clock_calibration: {Path('output/clock.json').resolve()}", text)
        self.assertIn(f"  directory: {Path('output/run').resolve()}", text)
        self.assertNotIn("  rover: data/rover.ubx", text)

    def test_clock_calibration_hash_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "time_calibration_summary.json"
            path.write_text(
                json.dumps(
                    {
                        "sync_status": "PhysicalOffsetCalibrated",
                        "inputs": {
                            "ubx": {"sha256": "aaa"},
                            "rinex_nav": {"sha256": "bbb"},
                        },
                    }
                )
            )
            with self.assertRaises(SystemExit):
                ABLATION.verify_clock_calibration(path, "zzz", "bbb")
            ABLATION.verify_clock_calibration(path, "aaa", "bbb")


if __name__ == "__main__":
    unittest.main()
