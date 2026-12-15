#!/usr/bin/env python3
"""One offline RAW clock experiment on the existing timebase CSV (schema 3).

Compare frozen initial and recent affine rates against fresh wire-order
RAWX anchors. These are conditional label-phase errors, not physical GPST
alignment. No temperature fit, event recovery, MEAS mapping or runtime use.
"""
import argparse
import csv
from pathlib import Path

import numpy as np


def anchors(rows):
    """Yield one fresh complete RAW candidate per timed RAWX, grouped by evidence."""
    pending = None
    scope = None
    for r in rows:
        key = (r["generation"], r["evidence_generation"])
        if key != scope:
            pending = None
            scope = key
        if r["kind"] == "RAW":
            if (r["mask"] == "63" and r["native_acceptance"] == "Accepted"
                    and r["native_unwrapped_tick"]):
                pending = r
            else:
                # A temperature-only row does not replace a complete sample.
                if int(r["mask"]):
                    pending = None
        elif r["kind"] == "RAWX":
            if pending is not None and r["time_valid"] == "1" and r["rawx_clock_reset"] != "1":
                yield (key + (pending["native_segment"],),
                       int(r["gpst_ns"]), int(pending["native_unwrapped_tick"]),
                       int(r["byte_offset"]), int(pending["byte_offset"]))
            pending = None


def continuous_segments(rows, max_gap_s=2.):
    """Separate evidence cuts and non-monotonic/long anchor gaps."""
    segment = []
    for a in anchors(rows):
        if segment:
            b = segment[-1]
            if (a[0] != b[0] or not 0 < a[1]-b[1] <= max_gap_s*1e9
                    or a[2] <= b[2]):
                yield segment
                segment = []
        segment.append(a)
    if segment:
        yield segment


def rate(x, y):
    """Centered LS slope in native ticks per RAWX-local second."""
    if len(x) < 30:
        return None
    xc, yc = x-x.mean(), y-y.mean()
    denominator = xc@xc
    value = float(xc@yc/denominator) if denominator > 0 else 0.
    return value if value > 0 else None


def forecasts(segment, training_s=600., spacing_s=600., horizons=(10,60,300,600,1800,3600)):
    """Both rates use history only; one common observed origin, no re-anchoring."""
    if len(segment) < 30:
        return
    x = np.asarray([(a[1]-segment[0][1])/1e9 for a in segment])
    y = np.asarray([a[2]-segment[0][2] for a in segment], dtype=float)
    first = int(np.searchsorted(x, training_s))
    if first >= len(x):
        return
    initial = rate(x[:first+1], y[:first+1])
    if initial is None:
        return
    i = first
    while i < len(x):
        start = max(0, int(np.searchsorted(x, x[i]-training_s, side="right"))-1)
        recent = rate(x[start:i+1], y[start:i+1])
        if recent is not None:
            for h in horizons:
                j = int(np.searchsorted(x, x[i]+h))
                if j >= len(x):
                    continue
                elapsed = x[i+1:j+1]-x[i]
                measured = y[i+1:j+1]-y[i]
                for name, f in (("initial", initial), ("recent", recent)):
                    # Common reference rate, not a per-model normalization.
                    e = 1000*(measured-f*elapsed)/initial
                    yield dict(generation=segment[i][0][0], evidence=segment[i][0][1],
                               native_segment=segment[i][0][2],
                               origin_rawx_offset=segment[i][3], origin_raw_offset=segment[i][4],
                               end_rawx_offset=segment[j][3], model=name, horizon_s=h,
                               actual_span_s=float(elapsed[-1]), anchors=len(e),
                               reference_ticks_per_s=initial, fitted_ticks_per_s=f,
                               endpoint_ms=float(e[-1]), rms_ms=float(np.sqrt(np.mean(e*e))),
                               max_abs_ms=float(np.max(np.abs(e))))
        i = int(np.searchsorted(x, x[i]+spacing_s))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    # Research script: one continuous segment in memory, intended for the
    # existing 24h recording. Output only completed common-horizon forecasts.
    fields = ("generation","evidence","native_segment","origin_rawx_offset","origin_raw_offset",
              "end_rawx_offset","model","horizon_s","actual_span_s","anchors",
              "reference_ticks_per_s","fitted_ticks_per_s","endpoint_ms","rms_ms","max_abs_ms")
    with a.input.open(newline="") as src, a.output.open("x",newline="") as dst:
        writer = csv.DictWriter(dst, fieldnames=fields)
        writer.writeheader()
        for s in continuous_segments(csv.DictReader(src)):
            writer.writerows(forecasts(s))


if __name__ == "__main__":
    main()
