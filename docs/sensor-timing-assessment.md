# F9K sensor timing assessment

Phase 1.8b1 precedes PVT comparison. After building the navref CLI, run:

    navref sensor-audit --input recording.ubx --output-dir audit --receiver-id f9k

Use a new/empty output directory and one receiver per file. Capture RXM-RAWX, ESF-RAW, ESF-MEAS, ESF-STATUS, NAV-STATUS and NAV-TIMEGPS; optionally NAV2-TIMEGPS, NAV-PVT, NAV-ATT and ESF-INS for later comparisons. Record firmware, port, baud rate, output rates, priority mode, power cycles and sensor time-tag configuration. For static capture, record 15–30 minutes outdoors after valid time acquisition and a separate cold-start log. For dynamic capture, use a rigidly mounted receiver and repeat straight acceleration/braking and turns under open sky. Avoid interface saturation. Preserve host monotonic arrival timestamps or external hardware timing evidence if available; a raw UBX file only preserves byte order.

## Outputs

- sensor_samples.csv: one row per RAW/MEAS word, native domain/tick, original type/raw bits, compatibility/unit and scaled value, optional MEAS receiver-local tag.
- gnss_time.csv: RAWX native week/TOW and approximate GPST; NAV/NAV2-TIMEGPS week/iTOW/fTOW, flags, reported GPST and tAcc. Time quality uses SyncQuality enum. flags is RAWX receiver status or TIMEGPS valid bits. No IMU time anchor is inferred.
- sensor_frames.csv: present and repeated inertial axes; native tag span only for complete unique six-axis frames. This is not physical sampling skew; an unresolved rollover may produce a large span.
- timing_summary.csv: independent per-domain/type interval statistics in native ticks (GNSS ns), duplicates, backward steps, explicit breaks and gaps exceeding 1.5 times median positive interval. No inferred missing-sample count. No counter unwrapping; backward jumps restart the local interval chain.
- diagnostics.csv: malformed messages, reset notices, ESF fusion/sensor status, NAV status and unresolved absolute sync state. CLI prints checksum/truncation counters.

RAW and MEAS may report the same physical IMU; do not merge as independent streams. RAW sTtag unit is not specified in LAP 1.50; the documented internal MEAS default is 1 ms/tick. Do not transfer it to RAW. Numeric sensor compatibility/unit values follow enum declaration order. Native timestamps and file offsets are not proof of physical simultaneity. No interpolation, inferred synchronization or PVT comparison occurs.

## Next step

Calibrate per identified segment using independent pairs (unwrapped sensor tick, GPST of corresponding physical sample event), with justified latency and uncertainty. Fit t = t0 + scale*(tick-tick0), assess drift and held-out residuals; ChronosClockMapper applies the resulting calibrated mapping. A NAV-TIMEGPS timestamp does not by itself anchor an IMU event. Static data can assess cadence and tag continuity. Dynamic data with independent GNSS motion/attitude evidence can constrain relative lag, subject to lever arm, mounting, filtering and excitation. An independently timed event (e.g. PPS-linked acquisition) may be necessary for absolute latency. Do not report absolute sync accuracy without evidence.

References: F9 LAP 1.50 Interface Description sections 3.11.3–4, 3.15.23, 3.16.17; ZED-F9K Integration Manual sections 3.2.5.2 and 3.2.7.6.
