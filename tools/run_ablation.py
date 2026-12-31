#!/usr/bin/env python3
"""Run the GNSS/INS ablation ladder on one UBX log.

This runner is not bound to the Dec 18 hashes. It calibrates the IMU-to-GNSS
clock once with `navref calibrate-time`, then solves GNSS-only, ESKF, +TDCP,
+ZUPT/ZARU, +NHC and RTS. NAV-PVT is an engineering baseline, not independent
ground truth.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from fetch_dataset_products import ensure_dataset_products


ROOT = Path(__file__).resolve().parents[1]
ABLATION = [
    {
        "id": "gnss_only",
        "fusion_mode": "gnss_only",
        "enable_tdcp": False,
        "enable_zupt": False,
        "enable_zaru": False,
        "enable_nhc": False,
    },
    {
        "id": "eskf",
        "fusion_mode": "loosely_coupled_eskf",
        "enable_tdcp": False,
        "enable_zupt": False,
        "enable_zaru": False,
        "enable_nhc": False,
    },
    {
        "id": "eskf_tdcp",
        "fusion_mode": "loosely_coupled_eskf",
        "enable_tdcp": True,
        "enable_zupt": False,
        "enable_zaru": False,
        "enable_nhc": False,
    },
    {
        "id": "eskf_tdcp_zupt",
        "fusion_mode": "loosely_coupled_eskf",
        "enable_tdcp": True,
        "enable_zupt": True,
        "enable_zaru": True,
        "enable_nhc": False,
    },
    {
        "id": "eskf_full",
        "fusion_mode": "loosely_coupled_eskf",
        "enable_tdcp": True,
        "enable_zupt": True,
        "enable_zaru": True,
        "enable_nhc": True,
    },
    {
        "id": "rts_full",
        "fusion_mode": "loosely_coupled_rts",
        "enable_tdcp": True,
        "enable_zupt": True,
        "enable_zaru": True,
        "enable_nhc": True,
    },
]


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def quantile(values, q):
    """Match the C++ linear-interpolated empirical quantile."""
    if not values:
        return float("nan")
    ordered = sorted(values)
    idx = max(0.0, min(1.0, q)) * (len(ordered) - 1)
    lo = int(math.floor(idx))
    hi = min(len(ordered) - 1, lo + 1)
    frac = idx - lo
    return ordered[lo] * (1.0 - frac) + ordered[hi] * frac


def rms(values):
    """Return the root-mean-square of a sample, or NaN when empty."""
    if not values:
        return float("nan")
    return math.sqrt(sum(value * value for value in values) / len(values))


def finite(value):
    """Return a JSON-safe float, or None when the value is not finite."""
    if value is None or not math.isfinite(value):
        return None
    return float(value)


def yaml_bool(value):
    """Return a YAML boolean literal."""
    return "true" if value else "false"


def resolve_cli_path(path):
    """Return an absolute path so Schema v2 configs do not depend on the YAML directory."""
    return Path(path).resolve()


def run_command(command):
    """Run a command and raise if it fails."""
    print("+", " ".join(str(part) for part in command), flush=True)
    completed = subprocess.run(command, check=False)
    if completed.returncode != 0:
        raise RuntimeError(f"command failed with exit {completed.returncode}: {command}")


def verify_clock_calibration(path: Path, rover_sha256: str, navigation_sha256: str):
    """Reject a calibration JSON whose recorded input hashes do not match."""
    summary = json.loads(path.read_text())
    inputs = summary.get("inputs") or {}
    ubx = (inputs.get("ubx") or {}).get("sha256")
    nav = (inputs.get("rinex_nav") or {}).get("sha256")
    if ubx != rover_sha256:
        raise SystemExit(f"clock calibration UBX hash mismatch: {ubx} != {rover_sha256}")
    if nav != navigation_sha256:
        raise SystemExit(f"clock calibration RINEX hash mismatch: {nav} != {navigation_sha256}")
    if summary.get("sync_status") != "PhysicalOffsetCalibrated":
        raise SystemExit("clock calibration is not PhysicalOffsetCalibrated")


def ensure_clock_calibration(args, output_dir: Path, rover_sha256: str, navigation_sha256: str) -> Path:
    """Load or compute one shared physical clock calibration for the ablation."""
    if args.clock_calibration:
        path = Path(args.clock_calibration).resolve()
        verify_clock_calibration(path, rover_sha256, navigation_sha256)
        return path
    cal_dir = output_dir / "calibrate-time"
    summary = cal_dir / "time_calibration_summary.json"
    if summary.is_file():
        verify_clock_calibration(summary, rover_sha256, navigation_sha256)
        return summary
    run_command(
        [
            str(args.navref),
            "calibrate-time",
            "--ubx",
            str(args.rover),
            "--nav",
            str(args.navigation),
            "--output-dir",
            str(cal_dir),
        ]
    )
    if not summary.is_file():
        raise RuntimeError("calibrate-time did not write time_calibration_summary.json")
    verify_clock_calibration(summary, rover_sha256, navigation_sha256)
    return summary


def write_solve_config(path: Path, args, case, output_dir: Path, clock_json: Path | None):
    """Write one Schema v2 solve configuration for an ablation case."""
    rover = resolve_cli_path(args.rover)
    navigation = resolve_cli_path(args.navigation)
    output_dir = resolve_cli_path(output_dir)
    lines = [
        "schema_version: 2",
        "input:",
        f"  rover: {rover}",
        f"  navigation: {navigation}",
    ]
    if args.ionex:
        lines.append(f"  ionex: {resolve_cli_path(args.ionex)}")
    if clock_json is not None:
        lines.append(f"  clock_calibration: {resolve_cli_path(clock_json)}")
    lines.extend(
        [
            "gnss:",
            "  product_mode: broadcast",
            f"  elevation_mask_deg: {args.elevation_mask_deg}",
            f"  ionosphere: {args.ionosphere}",
            f"  gps_minus_utc_s: {args.gps_minus_utc_s}",
            "  weather:",
            f"    pressure_hpa: {args.pressure_hpa}",
            f"    temperature_k: {args.temperature_k}",
            f"    relative_humidity: {args.relative_humidity}",
            "  enable_huber: true",
            "  enable_raim: true",
            "  max_pdop: 6",
            "  max_residual_rms_m: 8",
            "  min_degrees_of_freedom: 3",
            "  reception_time: physical_gpst",
            f"  receiver_id: {args.receiver_id}",
            "clock_calibration:",
            f"  mode: {'load' if clock_json is not None else 'run'}",
            "ins:",
            "  estimate_lever_arm: true",
            "  two_stage_alignment: true",
            f"  enable_nhc: {yaml_bool(case['enable_nhc'])}",
            "fusion:",
            f"  mode: {case['fusion_mode']}",
            f"  enable_tdcp: {yaml_bool(case['enable_tdcp'])}",
            f"  enable_zupt: {yaml_bool(case['enable_zupt'])}",
            f"  enable_zaru: {yaml_bool(case['enable_zaru'])}",
            "output:",
            f"  directory: {output_dir}",
            "  reference_point: antenna",
            "  log_level: info",
            "evaluation:",
            "  reference: nav_pvt",
        ]
    )
    path.write_text("\n".join(lines) + "\n")


def load_comparison(path: Path):
    """Load comparison.csv rows with typed numeric fields."""
    rows = []
    with path.open(newline="") as stream:
        for raw in csv.DictReader(stream):
            rows.append(
                {
                    "t_rel_s": float(raw["t_rel_s"]),
                    "carr_soln": int(raw["carr_soln"]),
                    "horizontal_m": float(raw["horizontal_m"]),
                    "vertical_m": float(raw["vertical_m"]),
                    "speed_err_mps": float(raw["speed_err_mps"]),
                }
            )
    return rows


def summarize(rows):
    """Summarize horizontal, vertical and speed errors."""
    horiz = [row["horizontal_m"] for row in rows]
    vert = [row["vertical_m"] for row in rows]
    speed = [row["speed_err_mps"] for row in rows]
    return {
        "n": len(rows),
        "horizontal_median_m": finite(quantile(horiz, 0.5)),
        "horizontal_rms_m": finite(rms(horiz)),
        "horizontal_p95_m": finite(quantile(horiz, 0.95)),
        "vertical_rms_m": finite(rms(vert)),
        "speed_rms_mps": finite(rms(speed)),
    }


def evaluate_run(run_dir: Path):
    """Compute ablation metrics for one solve directory."""
    comparison = load_comparison(run_dir / "evaluation" / "comparison.csv")
    rtk = [row for row in comparison if row["carr_soln"] == 2 and row["t_rel_s"] >= 10.0]
    metrics = {
        "paired_epochs": len(comparison),
        "all_pvt": summarize(comparison),
        "rtk_fixed": summarize(rtk),
    }
    summary_path = run_dir / "solve_summary.json"
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text())
        metrics["solve"] = {
            "fusion_mode": summary.get("fusion_mode"),
            "enable_tdcp": summary.get("enable_tdcp"),
            "enable_zupt": summary.get("enable_zupt"),
            "enable_zaru": summary.get("enable_zaru"),
            "enable_nhc": summary.get("enable_nhc"),
            "clock_offset_s": summary.get("clock_offset_s"),
            "clock_rate_ticks_per_s": summary.get("clock_rate_ticks_per_s"),
            "trajectory_sha256": summary.get("trajectory_sha256"),
        }
    return metrics


def format_metric(value, digits=3):
    """Format a metric for the Markdown report."""
    if value is None:
        return "n/a"
    return f"{value:.{digits}f}"


def write_report(path: Path, metrics):
    """Write the ablation Markdown report."""
    lines = [
        "# GNSS/INS ablation",
        "",
        "NAV-PVT is an engineering comparison baseline, not independent ground truth.",
        "This report is not compared with the frozen Dec 18 reference.",
        "",
        "## Inputs",
        "",
        f"- Rover SHA-256: `{metrics['inputs']['rover_sha256']}`",
        f"- Navigation SHA-256: `{metrics['inputs']['navigation_sha256']}`",
    ]
    if metrics["inputs"].get("ionex_sha256"):
        lines.append(f"- IONEX SHA-256: `{metrics['inputs']['ionex_sha256']}`")
    if metrics["inputs"].get("ionosphere"):
        lines.append(f"- Ionosphere: {metrics['inputs']['ionosphere']}")
    if metrics.get("clock_offset_s") is not None:
        lines.append(f"- Shared clock offset: {metrics['clock_offset_s']:.6f} s")
    lines.extend(
        [
            "",
            "## Ablation ladder",
            "",
            "| Case | RTK n | RTK median / RMS / P95 (m) | All-PVT RMS (m) | Speed RMS (m/s) |",
            "| --- | ---: | --- | ---: | ---: |",
        ]
    )
    for case in ABLATION:
        item = metrics["cases"][case["id"]]
        rtk = item["rtk_fixed"]
        lines.append(
            "| {id} | {n} | {med} / {rms} / {p95} | {all_rms} | {speed} |".format(
                id=case["id"],
                n=rtk["n"],
                med=format_metric(rtk["horizontal_median_m"]),
                rms=format_metric(rtk["horizontal_rms_m"]),
                p95=format_metric(rtk["horizontal_p95_m"]),
                all_rms=format_metric(item["all_pvt"]["horizontal_rms_m"]),
                speed=format_metric(
                    rtk["speed_rms_mps"] if rtk["n"] else item["all_pvt"]["speed_rms_mps"]
                ),
            )
        )
    path.write_text("\n".join(lines) + "\n")


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--navref", type=Path, default=ROOT / "build" / "release" / "navref")
    parser.add_argument("--rover", type=Path, required=True)
    parser.add_argument("--navigation", type=Path)
    parser.add_argument("--ionex", type=Path)
    parser.add_argument("--clock-calibration", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--ionosphere", choices=("none", "klobuchar", "gim"), default=None)
    parser.add_argument("--refresh-products", action="store_true")
    parser.add_argument("--gps-minus-utc-s", type=int, default=18)
    parser.add_argument("--elevation-mask-deg", type=float, default=10.0)
    parser.add_argument("--pressure-hpa", type=float, default=1013.25)
    parser.add_argument("--temperature-k", type=float, default=288.15)
    parser.add_argument("--relative-humidity", type=float, default=0.50)
    parser.add_argument("--receiver-id", default="f9k")
    parser.add_argument("--skip-solve", action="store_true")
    return parser.parse_args()


def main():
    """Calibrate once, run the ablation ladder, and write a report."""
    args = parse_args()
    args.rover = resolve_cli_path(args.rover)
    args.navref = resolve_cli_path(args.navref)
    if args.navigation is None or (args.ionex is None and args.ionosphere != "none"):
        products = ensure_dataset_products(args.rover, refresh=args.refresh_products)
        if args.navigation is None:
            args.navigation = products.navigation
        if args.ionex is None and products.ionex is not None and args.ionosphere in (None, "gim"):
            args.ionex = products.ionex
        if args.ionosphere is None:
            args.ionosphere = products.ionosphere if args.ionex is None else "gim"
    args.navigation = resolve_cli_path(args.navigation)
    if args.ionex:
        args.ionex = resolve_cli_path(args.ionex)
    if args.clock_calibration:
        args.clock_calibration = resolve_cli_path(args.clock_calibration)
    if args.ionosphere is None:
        args.ionosphere = "gim" if args.ionex else "none"
    if args.ionosphere == "gim" and not args.ionex:
        raise SystemExit("ionosphere=gim requires --ionex")
    for path in (args.rover, args.navigation, args.navref):
        if not Path(path).is_file():
            raise SystemExit(f"missing required file: {path}")
    if args.ionex and not args.ionex.is_file():
        raise SystemExit(f"missing required file: {args.ionex}")

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    inputs = {
        "rover_sha256": sha256_file(args.rover),
        "navigation_sha256": sha256_file(args.navigation),
        "ionosphere": args.ionosphere,
    }
    if args.ionex:
        inputs["ionex_sha256"] = sha256_file(args.ionex)

    clock_json = None
    clock_offset = None
    if not args.skip_solve:
        clock_json = ensure_clock_calibration(
            args, output_dir, inputs["rover_sha256"], inputs["navigation_sha256"]
        )
        clock_offset = json.loads(clock_json.read_text())["calibration"]["optimal_offset_s"]

    metrics = {"inputs": inputs, "clock_offset_s": clock_offset, "cases": {}}
    for case in ABLATION:
        run_dir = output_dir / case["id"]
        config_path = output_dir / f"{case['id']}.yaml"
        if not args.skip_solve:
            if run_dir.exists():
                raise SystemExit(f"run directory already exists: {run_dir}")
            case_clock = None if case["fusion_mode"] == "gnss_only" else clock_json
            write_solve_config(config_path, args, case, run_dir, case_clock)
            run_command([str(args.navref), "solve", "--config", str(config_path)])
        metrics["cases"][case["id"]] = evaluate_run(run_dir)

    (output_dir / "ablation_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    write_report(output_dir / "ablation_report.md", metrics)
    print(f"wrote {output_dir / 'ablation_report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
