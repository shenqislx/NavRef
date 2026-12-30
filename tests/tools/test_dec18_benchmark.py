#!/usr/bin/env python3
"""Unit tests for Dec 18 benchmark metric helpers."""
import importlib.util
import json
import math
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "run_dec18_benchmark", ROOT / "tools" / "run_dec18_benchmark.py"
)
BENCH = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)


class Dec18BenchmarkTest(unittest.TestCase):
    """Check quantile, slice selection and outage summaries."""

    def test_quantile_matches_linear_interpolation(self):
        values = [1.0, 2.0, 3.0, 4.0]
        self.assertAlmostEqual(BENCH.quantile(values, 0.5), 2.5)
        self.assertAlmostEqual(BENCH.quantile(values, 0.0), 1.0)
        self.assertAlmostEqual(BENCH.quantile(values, 1.0), 4.0)
        self.assertTrue(math.isnan(BENCH.quantile([], 0.5)))

    def test_select_rows_excludes_glitch_and_non_rtk(self):
        rows = [
            {"t_rel_s": 20.0, "carr_soln": 2, "fix_type": 4, "horizontal_m": 1.0,
             "vertical_m": 0.1, "speed_err_mps": 0.1, "heading_err_deg": 1.0},
            {"t_rel_s": 317.0, "carr_soln": 2, "fix_type": 4, "horizontal_m": 12.0,
             "vertical_m": 0.1, "speed_err_mps": 0.1, "heading_err_deg": 1.0},
            {"t_rel_s": 40.0, "carr_soln": 1, "fix_type": 3, "horizontal_m": 4.0,
             "vertical_m": 0.1, "speed_err_mps": 0.1, "heading_err_deg": 1.0},
        ]
        selected = BENCH.select_rows(rows, 10.0, 400.0, carr_soln=2, glitch=[316.0, 318.0])
        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["t_rel_s"], 20.0)

    def test_outage_metrics_report_peak_end_and_recovery(self):
        rows = [
            {"t_rel_s": 714.0, "horizontal_m": 1.0, "heading_err_deg": 0.2},
            {"t_rel_s": 715.0, "horizontal_m": 2.0, "heading_err_deg": 0.4},
            {"t_rel_s": 740.0, "horizontal_m": 8.0, "heading_err_deg": 1.5},
            {"t_rel_s": 774.0, "horizontal_m": 3.0, "heading_err_deg": 0.8},
            {"t_rel_s": 776.0, "horizontal_m": 1.2, "heading_err_deg": 0.3},
        ]
        metrics = BENCH.outage_metrics(rows, {"start_rel_s": 715.0, "duration_s": 60.0})
        self.assertEqual(metrics["n"], 3)
        self.assertAlmostEqual(metrics["peak_horizontal_m"], 8.0)
        self.assertAlmostEqual(metrics["end_horizontal_m"], 3.0)
        self.assertAlmostEqual(metrics["recovery_median_m"], 1.2)

    def test_compare_reference_detects_rms_change(self):
        current = {
            "cases": {
                "rts_full": {
                    "rtk_fixed": {"n": 1005, "horizontal_rms_m": 2.50},
                    "segments": {"garage": {"n": 83, "horizontal_rms_m": 18.0}},
                }
            },
            "outages": {
                "rts_full_outage_60": {
                    "n": 60,
                    "peak_horizontal_m": 5.0,
                    "heading_median_deg": 0.8,
                }
            },
        }
        reference = {
            "cases": {
                "rts_full": {
                    "rtk_fixed": {"n": 1005, "horizontal_rms_m": 2.45},
                    "segments": {"garage": {"n": 83, "horizontal_rms_m": 18.0}},
                }
            },
            "outages": {
                "rts_full_outage_60": {
                    "n": 60,
                    "peak_horizontal_m": 5.0,
                    "heading_median_deg": 0.8,
                }
            },
        }
        matched = BENCH.compare_reference(current, reference, horiz_tol=0.05)
        self.assertTrue(matched["matched"])
        changed = BENCH.compare_reference(current, reference, horiz_tol=0.01)
        self.assertFalse(changed["matched"])
        current["cases"]["rts_full"]["rtk_fixed"]["n"] = 1000
        reduced = BENCH.compare_reference(current, reference, horiz_tol=0.05)
        self.assertFalse(reduced["matched"])

    def test_write_solve_config_includes_ablation_and_outage(self):
        suite = {
            "solve": {
                "elevation_mask_deg": 10,
                "ionosphere": "gim",
                "gps_minus_utc_s": 18,
                "weather": {
                    "pressure_hpa": 1022.0,
                    "temperature_k": 281.15,
                    "relative_humidity": 0.65,
                },
                "enable_huber": True,
                "enable_raim": True,
                "max_pdop": 6,
                "max_residual_rms_m": 8,
                "min_degrees_of_freedom": 3,
                "reception_time": "physical_gpst",
                "receiver_id": "f9k",
                "estimate_lever_arm": True,
                "two_stage_alignment": True,
            }
        }
        case = {
            "fusion_mode": "loosely_coupled_rts",
            "enable_tdcp": True,
            "enable_zupt": True,
            "enable_zaru": True,
            "enable_nhc": True,
            "outage": {"start_rel_s": 715.0, "duration_s": 60.0},
        }
        args = type("Args", (), {})()
        args.rover = Path("/data/rover.log")
        args.navigation = Path("/data/nav.rnx")
        args.ionex = Path("/data/gim.inx")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "case.yaml"
            BENCH.write_solve_config(
                path, args, suite, case, Path(directory) / "run", Path("/data/clock.json")
            )
            text = path.read_text()
        self.assertIn("enable_tdcp: true", text)
        self.assertIn("enable_nhc: true", text)
        self.assertIn("start_rel_s: 715.0", text)
        self.assertIn("duration_s: 60.0", text)

    def test_write_solve_config_resolves_relative_input_paths(self):
        suite = {
            "solve": {
                "elevation_mask_deg": 10,
                "ionosphere": "gim",
                "gps_minus_utc_s": 18,
                "weather": {
                    "pressure_hpa": 1022.0,
                    "temperature_k": 281.15,
                    "relative_humidity": 0.65,
                },
                "enable_huber": True,
                "enable_raim": True,
                "max_pdop": 6,
                "max_residual_rms_m": 8,
                "min_degrees_of_freedom": 3,
                "reception_time": "physical_gpst",
                "receiver_id": "f9k",
                "estimate_lever_arm": True,
                "two_stage_alignment": True,
            }
        }
        case = {
            "fusion_mode": "loosely_coupled_eskf",
            "enable_tdcp": True,
            "enable_zupt": True,
            "enable_zaru": True,
            "enable_nhc": True,
        }
        args = type("Args", (), {})()
        args.rover = Path("data/rover.log")
        args.navigation = Path("products/nav.rnx")
        args.ionex = Path("products/gim.inx")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "case.yaml"
            BENCH.write_solve_config(
                path,
                args,
                suite,
                case,
                Path("output/case"),
                Path("output/clock.json"),
            )
            text = path.read_text()
        self.assertIn(f"  rover: {Path('data/rover.log').resolve()}", text)
        self.assertIn(f"  navigation: {Path('products/nav.rnx').resolve()}", text)
        self.assertIn(f"  ionex: {Path('products/gim.inx').resolve()}", text)
        self.assertIn(f"  clock_calibration: {Path('output/clock.json').resolve()}", text)
        self.assertIn(f"  directory: {Path('output/case').resolve()}", text)
        self.assertNotIn("  rover: data/rover.log", text)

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
                BENCH.verify_clock_calibration(path, "aaa", "ccc")
            BENCH.verify_clock_calibration(path, "aaa", "bbb")


if __name__ == "__main__":
    unittest.main()
