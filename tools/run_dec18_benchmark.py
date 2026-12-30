#!/usr/bin/env python3
"""Run the Dec 18 road-test benchmark suite and write a comparison report.

NAV-PVT is an engineering baseline, not independent ground truth. The suite
decomposes GNSS-only, ESKF, TDCP, ZUPT/ZARU, NHC and RTS, then repeats the
full stack through simulated GNSS outages.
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


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SUITE = ROOT / "benchmarks" / "dec18" / "suite.json"
DEFAULT_REFERENCE = ROOT / "benchmarks" / "dec18" / "reference_metrics.json"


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


def load_csv(path: Path):
    """Read a CSV file into a list of dictionaries."""
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def parse_float(row, key):
    """Parse a CSV float, returning None for empty cells."""
    text = row.get(key, "")
    if text is None or text == "":
        return None
    return float(text)


def in_glitch(t_rel, window):
    """Return true when relative time falls in the NAV-PVT glitch window."""
    return window[0] <= t_rel <= window[1]


def summarize_errors(rows):
    """Summarize horizontal, vertical, speed and heading errors."""
    horiz = [row["horizontal_m"] for row in rows]
    vert = [row["vertical_m"] for row in rows]
    speed = [row["speed_err_mps"] for row in rows]
    heading = [row["heading_err_deg"] for row in rows if row["heading_err_deg"] is not None]
    return {
        "n": len(rows),
        "horizontal_median_m": finite(quantile(horiz, 0.5)),
        "horizontal_rms_m": finite(rms(horiz)),
        "horizontal_p95_m": finite(quantile(horiz, 0.95)),
        "horizontal_max_m": finite(max(horiz) if horiz else float("nan")),
        "vertical_median_m": finite(quantile(vert, 0.5)),
        "vertical_rms_m": finite(rms(vert)),
        "speed_rms_mps": finite(rms(speed)),
        "heading_median_deg": finite(quantile(heading, 0.5)),
        "h_lt_2": sum(1 for value in horiz if value < 2.0),
        "h_lt_3": sum(1 for value in horiz if value < 3.0),
        "h_lt_5": sum(1 for value in horiz if value < 5.0),
    }


def load_comparison(path: Path):
    """Load comparison.csv rows with typed numeric fields."""
    rows = []
    for raw in load_csv(path):
        rows.append(
            {
                "gpst_ns": int(raw["gpst_ns"]),
                "t_rel_s": float(raw["t_rel_s"]),
                "stream": raw["stream"],
                "carr_soln": int(raw["carr_soln"]),
                "fix_type": int(raw["fix_type"]),
                "horizontal_m": float(raw["horizontal_m"]),
                "vertical_m": float(raw["vertical_m"]),
                "speed_err_mps": float(raw["speed_err_mps"]),
                "heading_err_deg": parse_float(raw, "heading_err_deg"),
            }
        )
    return rows


def select_rows(rows, start, end, carr_soln=None, fix_type=None, glitch=None, rtk_min=None):
    """Select comparison rows for one evaluation slice."""
    selected = []
    for row in rows:
        t_rel = row["t_rel_s"]
        if t_rel < start or t_rel >= end:
            continue
        if rtk_min is not None and t_rel < rtk_min:
            continue
        if glitch is not None and in_glitch(t_rel, glitch):
            continue
        if carr_soln is not None and row["carr_soln"] != carr_soln:
            continue
        if fix_type is not None and row["fix_type"] != fix_type:
            continue
        selected.append(row)
    return selected


def evaluate_run(run_dir: Path, suite, comparison_name="comparison.csv"):
    """Compute suite metrics for one solve directory."""
    evaluation = suite["evaluation"]
    comparison = load_comparison(run_dir / "evaluation" / comparison_name)
    glitch = evaluation["pvt_glitch_t_rel_s"]
    rtk_min = evaluation["rtk_min_t_rel_s"]
    rtk = select_rows(
        comparison, rtk_min, 1.0e9, carr_soln=2, glitch=glitch, rtk_min=rtk_min
    )
    metrics = {
        "paired_epochs": len(comparison),
        "rtk_fixed": summarize_errors(rtk),
        "segments": {},
    }
    for name, segment in evaluation["segments"].items():
        selected = select_rows(
            comparison,
            segment["start_rel_s"],
            segment["end_rel_s"],
            carr_soln=segment.get("carr_soln"),
            fix_type=segment.get("fix_type"),
            glitch=glitch if segment.get("carr_soln") == 2 else None,
        )
        metrics["segments"][name] = summarize_errors(selected)
    summary_path = run_dir / "solve_summary.json"
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text())
        metrics["solve"] = {
            "fusion_mode": summary.get("fusion_mode"),
            "enable_tdcp": summary.get("enable_tdcp"),
            "enable_zupt": summary.get("enable_zupt"),
            "enable_zaru": summary.get("enable_zaru"),
            "enable_nhc": summary.get("enable_nhc"),
            "spp_solved_epochs": summary.get("spp_solved_epochs"),
            "trajectory_epochs": summary.get("trajectory_epochs"),
            "trajectory_sha256": summary.get("trajectory_sha256"),
            "rts_status": summary.get("rts_status"),
            "wall_time_s": summary.get("wall_time_s"),
        }
        rawx = summary.get("rawx_epochs") or 0
        traj = summary.get("trajectory_epochs") or 0
        metrics["availability"] = finite(traj / rawx) if rawx else None
    return metrics


def outage_metrics(rows, window):
    """Measure peak, end and recovery errors across one outage window."""
    start = window["start_rel_s"]
    end = start + window["duration_s"]
    during = [row for row in rows if start <= row["t_rel_s"] < end]
    after = [row for row in rows if end <= row["t_rel_s"] < end + 10.0]
    heading = [row["heading_err_deg"] for row in during if row["heading_err_deg"] is not None]
    peak = max((row["horizontal_m"] for row in during), default=float("nan"))
    end_err = during[-1]["horizontal_m"] if during else float("nan")
    recovery = quantile([row["horizontal_m"] for row in after], 0.5)
    return {
        "n": len(during),
        "peak_horizontal_m": finite(peak),
        "end_horizontal_m": finite(end_err),
        "recovery_median_m": finite(recovery),
        "heading_median_deg": finite(quantile(heading, 0.5)),
        "horizontal_rms_m": finite(rms([row["horizontal_m"] for row in during])),
    }


def yaml_bool(value):
    """Return a YAML boolean literal."""
    return "true" if value else "false"


def resolve_cli_path(path):
    """Return an absolute path so Schema v2 configs do not depend on the YAML directory."""
    return Path(path).resolve()


def write_solve_config(path: Path, args, suite, case, output_dir: Path, clock_json: Path):
    """Write one Schema v2 solve configuration for a suite case."""
    solve = suite["solve"]
    weather = solve["weather"]
    rover = resolve_cli_path(args.rover)
    navigation = resolve_cli_path(args.navigation)
    ionex = resolve_cli_path(args.ionex)
    clock_json = resolve_cli_path(clock_json)
    output_dir = resolve_cli_path(output_dir)
    lines = [
        "schema_version: 2",
        "input:",
        f"  rover: {rover}",
        f"  navigation: {navigation}",
        f"  ionex: {ionex}",
        f"  clock_calibration: {clock_json}",
        "gnss:",
        "  product_mode: broadcast",
        f"  elevation_mask_deg: {solve['elevation_mask_deg']}",
        f"  ionosphere: {solve['ionosphere']}",
        f"  gps_minus_utc_s: {solve['gps_minus_utc_s']}",
        "  weather:",
        f"    pressure_hpa: {weather['pressure_hpa']}",
        f"    temperature_k: {weather['temperature_k']}",
        f"    relative_humidity: {weather['relative_humidity']}",
        f"  enable_huber: {yaml_bool(solve['enable_huber'])}",
        f"  enable_raim: {yaml_bool(solve['enable_raim'])}",
        f"  max_pdop: {solve['max_pdop']}",
        f"  max_residual_rms_m: {solve['max_residual_rms_m']}",
        f"  min_degrees_of_freedom: {solve['min_degrees_of_freedom']}",
        f"  reception_time: {solve['reception_time']}",
        f"  receiver_id: {solve['receiver_id']}",
        "clock_calibration:",
        "  mode: load",
        "ins:",
        f"  estimate_lever_arm: {yaml_bool(solve['estimate_lever_arm'])}",
        f"  two_stage_alignment: {yaml_bool(solve['two_stage_alignment'])}",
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
    window = case.get("outage")
    if window:
        lines.extend(
            [
                "  gnss_outage_windows:",
                f"    - start_rel_s: {window['start_rel_s']}",
                f"      duration_s: {window['duration_s']}",
            ]
        )
    path.write_text("\n".join(lines) + "\n")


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
    """Load or compute the physical IMU-to-GNSS clock calibration."""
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


def format_metric(value, digits=3):
    """Format a metric for the Markdown report."""
    if value is None:
        return "n/a"
    return f"{value:.{digits}f}"


def write_report(path: Path, suite, metrics, comparison):
    """Write the suite Markdown report."""
    lines = [
        "# Dec 18 road-test benchmark suite",
        "",
        "NAV-PVT is an engineering comparison baseline, not independent ground truth.",
        "RTK Fixed metrics exclude t_rel in [316, 318] s, the known NAV-PVT glitch.",
        "",
        "## Dataset",
        "",
        f"- Suite: `{suite['suite_id']}`",
        f"- Rover SHA-256: `{metrics['inputs']['rover_sha256']}`",
        f"- Navigation SHA-256: `{metrics['inputs']['navigation_sha256']}`",
        f"- IONEX SHA-256: `{metrics['inputs']['ionex_sha256']}`",
        "",
        "## Ablation ladder",
        "",
        "| Case | RTK n | Horiz median / RMS / P95 (m) | Drive RMS (m) | Garage RMS (m) | Speed RMS (m/s) |",
        "| --- | ---: | --- | ---: | ---: | ---: |",
    ]
    previous = None
    for case in suite["ablation"]:
        case_metrics = metrics["cases"][case["id"]]
        rtk = case_metrics["rtk_fixed"]
        drive = case_metrics["segments"]["drive"]
        garage = case_metrics["segments"]["garage"]
        lines.append(
            "| {id} | {n} | {med} / {rms} / {p95} | {drive} | {garage} | {speed} |".format(
                id=case["id"],
                n=rtk["n"],
                med=format_metric(rtk["horizontal_median_m"]),
                rms=format_metric(rtk["horizontal_rms_m"]),
                p95=format_metric(rtk["horizontal_p95_m"]),
                drive=format_metric(drive["horizontal_rms_m"]),
                garage=format_metric(garage["horizontal_rms_m"]),
                speed=format_metric(rtk["speed_rms_mps"]),
            )
        )
        previous = case["id"]
    del previous
    lines.extend(
        [
            "",
            "Each later row adds one feature to the previous loosely coupled configuration.",
            "`rts_full` reports the smoothed stream. Garage metrics compare against F9K DR.",
            "",
            "## Simulated GNSS outages",
            "",
            "| Window | Stream | Peak horiz (m) | End horiz (m) | Recovery median (m) | Heading median (deg) |",
            "| --- | --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for window in suite["evaluation"]["outage_windows"]:
        for stream in ("eskf_full", "rts_full"):
            key = f"{stream}_{window['id']}"
            item = metrics["outages"][key]
            lines.append(
                "| {window} | {stream} | {peak} | {end} | {rec} | {hdg} |".format(
                    window=window["id"],
                    stream=stream,
                    peak=format_metric(item["peak_horizontal_m"]),
                    end=format_metric(item["end_horizontal_m"]),
                    rec=format_metric(item["recovery_median_m"]),
                    hdg=format_metric(item["heading_median_deg"]),
                )
            )
    lines.extend(
        [
            "",
            "## Natural garage outage",
            "",
            "| Case | Garage n | Horiz median / RMS / P95 (m) | End horiz (m) |",
            "| --- | ---: | --- | ---: |",
        ]
    )
    for case_id in ("eskf_full", "rts_full"):
        garage = metrics["cases"][case_id]["segments"]["garage"]
        lines.append(
            "| {id} | {n} | {med} / {rms} / {p95} | {end} |".format(
                id=case_id,
                n=garage["n"],
                med=format_metric(garage["horizontal_median_m"]),
                rms=format_metric(garage["horizontal_rms_m"]),
                p95=format_metric(garage["horizontal_p95_m"]),
                end=format_metric(metrics["garage_end"][case_id]),
            )
        )
    if comparison:
        lines.extend(["", "## Reference comparison", ""])
        if comparison["matched"]:
            lines.append("Current metrics match the frozen reference within the stated tolerances.")
        else:
            lines.append("Current metrics differ from the frozen reference:")
            for item in comparison["differences"]:
                lines.append(f"- {item}")
    path.write_text("\n".join(lines) + "\n")


def compare_reference(current, reference, horiz_tol=0.05, heading_tol=0.2):
    """Compare current suite metrics with a frozen reference."""
    differences = []

    def check(label, left, right, tol):
        if left is None or right is None:
            if left != right:
                differences.append(f"{label}: {left} vs reference {right}")
            return
        if abs(left - right) > tol:
            differences.append(f"{label}: {left:.4f} vs reference {right:.4f}")

    def check_count(label, left, right):
        if left != right:
            differences.append(f"{label}: {left} vs reference {right}")

    for case_id, ref_case in reference["cases"].items():
        if case_id not in current["cases"]:
            differences.append(f"missing current case {case_id}")
    for case_id, case in current["cases"].items():
        ref_case = reference["cases"].get(case_id)
        if ref_case is None:
            differences.append(f"missing reference case {case_id}")
            continue
        check_count(
            f"{case_id} RTK n",
            case["rtk_fixed"]["n"],
            ref_case["rtk_fixed"]["n"],
        )
        check(
            f"{case_id} RTK RMS",
            case["rtk_fixed"]["horizontal_rms_m"],
            ref_case["rtk_fixed"]["horizontal_rms_m"],
            horiz_tol,
        )
        check_count(
            f"{case_id} garage n",
            case["segments"]["garage"]["n"],
            ref_case["segments"]["garage"]["n"],
        )
        check(
            f"{case_id} garage RMS",
            case["segments"]["garage"]["horizontal_rms_m"],
            ref_case["segments"]["garage"]["horizontal_rms_m"],
            horiz_tol,
        )
    for key, ref_item in reference["outages"].items():
        if key not in current["outages"]:
            differences.append(f"missing current outage {key}")
    for key, item in current["outages"].items():
        ref_item = reference["outages"].get(key)
        if ref_item is None:
            differences.append(f"missing reference outage {key}")
            continue
        check_count(f"{key} n", item["n"], ref_item["n"])
        check(
            f"{key} peak",
            item["peak_horizontal_m"],
            ref_item["peak_horizontal_m"],
            horiz_tol,
        )
        check(
            f"{key} heading",
            item["heading_median_deg"],
            ref_item["heading_median_deg"],
            heading_tol,
        )
    return {"matched": not differences, "differences": differences}


def garage_end_error(rows, suite):
    """Return the last garage-segment horizontal error."""
    garage = suite["evaluation"]["segments"]["garage"]
    selected = select_rows(rows, garage["start_rel_s"], garage["end_rel_s"], fix_type=1)
    if not selected:
        return None
    return selected[-1]["horizontal_m"]


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--navref", type=Path, default=ROOT / "build" / "release" / "navref")
    parser.add_argument(
        "--rover",
        type=Path,
        default=ROOT / "data" / "261218_dynamic" / "P4NAV-20261218073144-A.log",
    )
    parser.add_argument("--navigation", type=Path, required=True)
    parser.add_argument("--ionex", type=Path, required=True)
    parser.add_argument("--clock-calibration", type=Path)
    parser.add_argument("--suite", type=Path, default=DEFAULT_SUITE)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "output" / "261218_benchmark")
    parser.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE)
    parser.add_argument("--skip-solve", action="store_true")
    parser.add_argument("--write-reference", action="store_true")
    return parser.parse_args()


def main():
    """Run the Dec 18 suite and write metrics, a report and an optional comparison."""
    args = parse_args()
    args.rover = resolve_cli_path(args.rover)
    args.navigation = resolve_cli_path(args.navigation)
    args.ionex = resolve_cli_path(args.ionex)
    args.navref = resolve_cli_path(args.navref)
    args.suite = resolve_cli_path(args.suite)
    args.reference = resolve_cli_path(args.reference)
    if args.clock_calibration:
        args.clock_calibration = resolve_cli_path(args.clock_calibration)
    suite = json.loads(args.suite.read_text())
    for path in (args.rover, args.navigation, args.ionex, args.navref):
        if not Path(path).is_file():
            raise SystemExit(f"missing required file: {path}")
    output_dir = resolve_cli_path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    inputs = {
        "rover_sha256": sha256_file(args.rover),
        "navigation_sha256": sha256_file(args.navigation),
        "ionex_sha256": sha256_file(args.ionex),
    }
    expected = suite["dataset"]
    for key in ("rover_sha256", "navigation_sha256", "ionex_sha256"):
        if inputs[key] != expected[key]:
            raise SystemExit(f"{key} mismatch: {inputs[key]} != {expected[key]}")

    clock_json = None
    if not args.skip_solve:
        clock_json = ensure_clock_calibration(
            args, output_dir, inputs["rover_sha256"], inputs["navigation_sha256"]
        )

    cases = []
    for case in suite["ablation"]:
        cases.append(dict(case))
    full_eskf = next(case for case in suite["ablation"] if case["id"] == "eskf_full")
    full_rts = next(case for case in suite["ablation"] if case["id"] == "rts_full")
    for window in suite["evaluation"]["outage_windows"]:
        for base in (full_eskf, full_rts):
            case = dict(base)
            case["id"] = f"{base['id']}_{window['id']}"
            case["outage"] = window
            cases.append(case)

    metrics = {"suite_id": suite["suite_id"], "inputs": inputs, "cases": {}, "outages": {},
               "garage_end": {}}
    for case in cases:
        run_dir = output_dir / case["id"]
        config_path = output_dir / f"{case['id']}.yaml"
        if not args.skip_solve:
            if run_dir.exists():
                raise SystemExit(f"run directory already exists: {run_dir}")
            write_solve_config(config_path, args, suite, case, run_dir, clock_json)
            run_command([str(args.navref), "solve", "--config", str(config_path)])
        metrics["cases"][case["id"]] = evaluate_run(run_dir, suite)
        if case.get("outage"):
            rows = load_comparison(run_dir / "evaluation" / "comparison.csv")
            metrics["outages"][case["id"]] = outage_metrics(rows, case["outage"])
            if case["fusion_mode"] == "loosely_coupled_rts":
                forward_rows = load_comparison(
                    run_dir / "evaluation" / "forward_comparison.csv"
                )
                metrics["outages"][case["id"]]["forward"] = outage_metrics(
                    forward_rows, case["outage"]
                )

    for case_id in ("eskf_full", "rts_full"):
        rows = load_comparison(output_dir / case_id / "evaluation" / "comparison.csv")
        metrics["garage_end"][case_id] = finite(garage_end_error(rows, suite) or float("nan"))

    comparison = None
    if args.reference.is_file() and not args.write_reference:
        comparison = compare_reference(metrics, json.loads(args.reference.read_text()))
        metrics["reference_comparison"] = comparison

    (output_dir / "suite_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    write_report(output_dir / "suite_report.md", suite, metrics, comparison)
    if args.write_reference:
        args.reference.write_text(json.dumps(metrics, indent=2) + "\n")
    print(f"wrote {output_dir / 'suite_report.md'}")
    if comparison and not comparison["matched"]:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
