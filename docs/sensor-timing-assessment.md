# F9K sensor timing assessment

Phase 1.8b1 precedes PVT comparison. After building the CLI:

    navref sensor-audit --input recording.ubx --output-dir audit --receiver-id f9k

Optionally pass `--capture-config capture.json` (JSON object containing user-attested firmware_version, gnss_measurement_rate_hz, sensor_time_tag_configuration, priority_navigation_mode, baud_rate, port, capture_mode, raw_tick_scale and meas_tick_scale; omitted fields remain null). Example:

    {"firmware_version":"record exact MON-VER output","capture_mode":"static","baud_rate":460800}

Use a new/empty output directory, one immutable receiver log per file. Capture RXM-RAWX, ESF-RAW, ESF-MEAS, ESF-STATUS, NAV-STATUS and NAV-CLOCK; optionally NAV-PVT/NAV2-PVT, NAV-ATT, ESF-INS and ESF-ALG for dynamics and alignment. Record firmware, interface, output rates, priority mode, power cycles and sensor time-tag configuration (including CFG-SFCORE-SEN_TTAG_FACT and CFG-SFCORE-SEN_TTAG_MAX when available). Record 15–30 minutes static outdoors after time acquisition plus a separate cold-start recording. For dynamic capture, rigidly mount the module, repeat straight acceleration/braking and turns under open sky. Avoid interface saturation. Host monotonic arrival timestamps or external hardware timing evidence are useful but are not present in raw UBX byte order.

## Outputs (schema 4)

| File | Meaning |
| --- | --- |
| sensor_samples.csv | Per RAW/MEAS word, original type/bits, units/compatibility, raw tick, optional local calibrated tag, candidate domain and axis segment IDs. |
| gnss_time.csv | RAWX approximate GPST and optional legacy TIMEGPS fields, candidate stream segment ID. |
| sensor_frames.csv | Per-frame distinct/repeated axes, complete tag span, gyro and accel three-axis span and median difference when available. |
| sensor_epochs.csv | Exact native-tag groups across UBX frames within one domain candidate segment, six axis counts and first/last offsets. Not a fused IMU sample. |
| raw_meas_association.csv | Complete six-axis signature candidates per MEAS provider, both segment IDs/ticks/offsets, categorical evidence or rejection reason. |
| clock_segments.csv | Per-stream candidate segment first/last native tag, offsets, reason, interval statistics and counts. |
| timing_summary.csv | Aggregate interval statistics for inspection only; consult segment rows rather than treating pooled intervals as one clock. |
| interval_histogram.csv | Exact positive interval counts per stream and segment. |
| timing_windows.csv | 10 and 60 s file-order windows labeled by most recent approximate RAWX GPST, per stream and segment; native span, counts and interval statistics. |
| navigation_pvt.csv | Primary/secondary PVT iTOW/group, LLH, NED velocities, fix and accuracy indicators. |
| navigation_attitude.csv | NAV-ATT iTOW/group, angles, independent validity and reported accuracy. |
| ins_dynamics.csv | ESF-INS iTOW/group, compensated vehicle rates and gravity-free accelerations, validity. Not raw specific force. |
| sensor_alignment.csv | ESF-ALG iTOW/group, installation angles, status and error flags. |
| receiver_clock.csv | NAV-CLOCK native iTOW, candidate segment, signed clock bias (ns), signed drift (ns/s), time accuracy (ns), frequency accuracy (ps/s). |
| receiver_clock_consistency.csv | Within confirmed continuous clock segments: delta time, bias increment, trapezoidal drift integral and residual. |
| nmea_fix.csv | RMC/GGA native UTC, raw two-digit date, position/quality/status, speed in m/s, course, heights and original sentence. |
| receiver_configuration.csv | MON-VER poll/strings/extensions, ACK-ACK/NAK referenced IDs, CFG-VALGET query/response layer, position, keys, widths and raw value bits. |
| diagnostics.csv | Decode and wire-gap events, reset/startup evidence, ESF fusion/sensor status, NAV status, explicit unresolved sync state. |
| audit_summary.json | Input SHA256/size/path, configure-time build provenance, capture metadata and hash, coverage and reader/decode counts, audit/sync status. |

The exit code is 0 for Success (basic coverage and clean reader/decode integrity), 3 for PartialData, 2 for NoUsableData, 1 for execution/input/output failure. All coverage outcomes retain diagnostic files; no code asserts synchronization. Success requires a positive interval within one RAWX segment and one NAV-CLOCK segment with consecutive unique same-iTOW NAV-STATUS week/tow evidence and at least two complete unique native-tag groups in one sensor domain segment, with no reader/decode defects. RAWX time coverage is not proof of valid satellite measurements. Neither coverage nor a clean file proves usable IMU time mapping.

## Candidate boundaries and association

A per-type backward step cuts its sensor domain candidate segment (near 32-bit endpoints it is labeled possible_counter_wrap, not confirmed). Invalid GNSS time and RAWX clock reset cut corresponding GNSS intervals. NAV-STATUS startup-counter rollback, malformed decoded frame and discarded wire region conservatively cut all currently known streams, including sensor streams, as continuity uncertainty rather than evidence of sensor reset. No automatic counter unwrap, no interpolation. Equal ticks can be duplicates; cross-frame grouping uses exact tags only. Frame-level tag spans can include counter rollover and are not physical sampling skew.

RAW/MEAS associations compare the six original 24-bit measurement fields in XYZ gyro/accel order. Only unique complete signatures in the entire RAW log and within one MEAS provider with consistent order are candidates. Repeated signatures, missing/repeated axes and contradictory ordering are rejected. Distinct providers remain distinct; matching bit patterns do not prove common physical sample identity. Review candidate pairs separately by both segment IDs; never fit across a boundary. This intentionally conservative algorithm may yield no matches when streams use different sampling/quantization or insufficient excitation. No probability or fitted absolute offset is claimed.

Window labels use RAWX messages as file-order boundaries, not synchronized sensor events. Do not interpret native span ratios as calibrated drift or latency. Samples before a valid RAWX label or after an invalidation and before the next valid label remain in the native exports but are omitted from window statistics. Interval summaries use nearest-rank quantiles, population standard deviation, median absolute deviation about the interval median, and short/long counts relative to half/1.5 times that median. Tick quantization is not physical sampling jitter. The implementation retains native intervals and exact-tag/signature indices in memory (memory scales with recording length); start with the recommended short logs.

RAW sTtag unit is not specified in LAP 1.50; do not transfer the documented default 1 ms/tick for internal MEAS to RAW. Numeric time quality, navigation group, sensor compatibility and unit fields follow the enum order in the public headers. NAV-CLOCK does not carry GPS week; no absolute time is assigned to it. Optional legacy TIMEGPS retains its decoded time; no PVT matching across groups. ESF-INS and primary fused PVT are receiver baselines, not independent synchronization truth.

## Next step

Use justified independent event pairs (unwrapped sensor tick, GPST of corresponding physical event) to estimate scale, offset and residual uncertainty per validated clock segment. A clean native audit and RAW/MEAS candidates can inform this process; NAV-CLOCK alone is not an IMU time anchor. Static logs constrain cadence/continuity; dynamic logs can constrain relative lag with independent GNSS motion evidence and explicit mounting, lever arm and filter delay. ChronosClockMapper applies an already calibrated affine mapping. No absolute sync pass/fail before evidence exists.

References: F9 LAP 1.50 Interface Description sections 3.11.3–4, 3.15.23, 3.16.17; ZED-F9K Integration Manual sections 3.2.5.2 and 3.2.7.6.

## Mixed log handling

The audit consumes UBX and checksum-valid NMEA in wire order. Valid unhandled NMEA sentences do not constitute missing bytes or clock resets. Invalid NMEA candidates are counted and resynchronization retains following UBX frames; malformed RMC/GGA semantic fields are reported. RMC/GGA fields retain absent values, native UTC and reported fix validity without inferring GPS week, date century, datum or association with UBX navigation solutions. GGA ellipsoidal height is MSL height plus geoid separation when both are present. NAV-CLOCK replaces TIMEGPS as required timing evidence; its clock estimates are receiver diagnostics, not sensor-to-GPST calibration. A valid iTOW is only an in-range native tag, not proof of valid absolute time. Legacy NAV/NAV2-TIMEGPS remains decodable, but is optional and not required for coverage. MON-VER, ACK and CFG-VALGET evidence remains in file order; no acknowledgement is paired with a command automatically. VALGET width is derived from the key storage size; unknown keys retain raw bits without guessing signedness, float representation or scale. A limited named catalog covers selected rate/UART settings; other configuration keys are retained by ID. Capture JSON remains user-attested and is not silently overwritten by the received configuration evidence. RTCM framing is not supported by this mixed reader.

## Review fixes

TAG Block framing is deferred by request; collect untagged primary NMEA. Tagged input can still produce a wire gap; no claim of secondary NMEA identity. RTCM remains unsupported. Empty supported NAV polls are diagnostics, not missing sensor data. Malformed configuration and NMEA semantic records are counted but do not cut sensor streams; reader corruption and malformed timing/sensor records may cut continuity conservatively. NAV-CLOCK coverage requires exact same-iTOW unique NAV-STATUS weekSet and towSet in the same candidate integrity generation and native cycle, independently of wire order. Missing, repeated or invalid evidence stays unresolved; no GPS week inference. Clock consistency is delta bias minus average endpoint drift times elapsed iTOW seconds, only between adjacent confirmed observations in the same candidate segment. It is not IMU synchronization error. Status association is candidate evidence, not a guarantee of absolute GNSS time. NMEA GGA quality alone does not prove validity; RMC A/V and mode are separate evidence. Negative speed/HDOP/age and out-of-range course are retained and flagged. Leap second is a candidate only. Known CFG keys have documented type, unit, scale and optional decoded value; unknown keys retain raw bits. Structurally parseable out-of-constraint queries are retained and labeled. Configuration does not change estimator settings. Schema 4 adds validity/constraint fields and clock consistency CSV.


## Phase 1.8b2a: long-duration clock assessment (Issue #22)

Use the separate bounded-state command on an immutable full log:

    navref clock-assess --input recording.ubx --output-dir clock-full --receiver-id f9k

Unlike sensor-audit, it does not retain all per-word samples, exact-tag epochs or association signatures, and does not require NAV-CLOCK. It streams four CSV outputs plus clock_summary.json (input SHA256, reader integrity, configure-time build provenance, policy, counts and unresolved synchronization). Hashing before/after adds two full file reads; assessment itself is one sequential pass. Memory is bounded by the reader, at most 32 MEAS providers with six axes each, six RAW axes, three active windows per stream, online moments and one uptime fit. Output size grows with windows and boundaries, not raw sample count.

- clock_segments.csv: per-axis/per-provider native counters, candidate wrap and duplicate counts, cadence mean/min/max/population standard deviation, first/last unwrapped ticks and file offsets, training file-order tick rate and held-out window-rate deviation in ppm.
- clock_rate_windows.csv: 10/60/600 s windows referenced to each stream segment's first usable RAWX endpoint. Only the latest sensor tag freshly observed since the previous distinct valid RAWX is paired; no reuse across empty intervals. Rate is endpoint tick span divided by approximate RAWX GPST span. Compare RAW and MEAS rates only on overlapping continuous segments with adequate spans; neither the ratios nor residuals identify sample phase or transport latency.
- uptime_fit.csv: direct same-message NAV-STATUS iTOW versus startup_ms pairs when weekSet/towSet are both asserted. Native modulo counters may be extended across small near-boundary wraps; never infer a GPS week. Fit y=(iTOW-itow0)-(uptime-u0), expressed in ns, against elapsed uptime seconds, using centered online least squares. Train on the first 600 s, freeze coefficients, evaluate subsequent residuals (mean/stddev/min/max) independently. Short segments produce training-only fits. Offset is in ms relative to the native unwrapped reference, slope ns/s, training RMS ns.
- clock_events.csv: source offsets, candidate wraps, discontinuities, reader gaps and relevant decode errors.

Training sensor rate uses the first/last file-order endpoints within the initial 600 s (not a physical anchor or regression). Held-out error uses later 600 s windows with at least 540 s endpoint span; partial windows still appear in the window CSV. Compare rates across window lengths to expose file-order phase noise. No absolute time is assigned to sensor observations. A wrap is a candidate only: endpoints must be within the explicit modular step limit (RAW 1,000,000 native ticks; MEAS/uptime/iTOW 10,000 ticks); backward steps otherwise break the candidate segment. Limits are diagnostic policy, not verified firmware constants. RAWX reset/invalid/backward time, unexpected receiver startup rollback and wire corruption conservatively terminate cross-stream evidence. RAW/MEAS rates and cadence can be inspected even when NAV-CLOCK is absent. NAV-CLOCK count is recorded; use sensor-audit on shorter slices for fine receiver-clock consistency.

Exit 0 means basic evidence coverage (two timed RAWX, at least one positive file-order rate window and a same-message uptime fit) and clean relevant reader/decode integrity; 2 means no usable native data; 3 partial/dirty evidence; 1 execution error. It is not an assertion of six-axis completeness, timing accuracy or synchronization. No hardware timestamp association or Chronos mapping is produced.

Issue #22's 20.1-minute observations motivate this mode, but do not hard-code 42.7255 kHz, 384 ticks or the observed uptime offset. The full 24-hour recording is not in the repository and must be run locally. Compare held-out results by segment; next establish RAW/MEAS sample identity or independent dynamic anchors before calibrating sensor offset.
