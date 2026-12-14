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

    navref clock-assess --input recording.ubx --output-dir clock-full --receiver-id f9k

Schema 2 is separate from sensor-audit. It keeps bounded domain/axis state, at most 32 MEAS providers, one uptime pair fit, one calibrated-tag fit per provider and three active windows per axis. No sample/signature retention. Seven CSVs and clock_summary.json are streamed; output size grows with diagnostic windows and events. The input is hashed before and after assessment. NAV-CLOCK remains optional and is counted only.

| Output | Content |
| --- | --- |
| clock_segments.csv | Shared candidate RAW/MEAS-provider domain segment, per-axis cadence and duplicate statistics, unwrapped ticks and offsets. Wrap count is domain-level, repeated in axis rows. |
| clock_rate_windows.csv | Endpoint and centered regression rates, RMS ticks, IID slope SE, max gap and pair coverage. Windows 10/60/600 s. |
| clock_models.csv | Frozen first-600-s affine fit per axis/evidence segment, training coverage and independent phase/rate summaries. |
| clock_model_validation.csv | Held-out phase residual in seconds, min/max/mean/stddev/RMS/max abs, local regression rate error. |
| uptime_fit.csv | Direct same-message valid NAV-STATUS uptime/iTOW fit, offset, slope ns/s, RMS and conditional IID SE, holdout residuals. |
| calibrated_tag_fit.csv | Per-provider same-message timeTag/calibTtag candidate affine fit, slope in ms/native tick, numeric unwrapped difference (not a time difference unless units are confirmed), raw reference tags and offsets. |
| clock_events.csv | Integrity, candidate domain wrap, reorder, gap and receiver/evidence boundaries. |
| clock_summary.json | SHA256, reader integrity, build provenance, independent capability counts and policy. |

Native segments share a candidate high-water counter per RAW domain or MEAS provider. Rejected small backward arrivals (RAW <=128 ticks, MEAS <=2 ticks) are counted, not inserted; other unexplained backsteps or forward increments over the diagnostic maximum cut the domain. The maximum accepted step is 1,000,000 RAW ticks or 10,000 MEAS ticks. Candidate near-boundary modular wraps are not hardware confirmation. Axis intervals above five times the preceding online mean (after eight positive intervals) are flagged, not automatically called resets. A new axis inherits the current candidate domain cycle, not a verified absolute timestamp; independent sensor clocks, delayed/missing messages or multiple unobserved wraps are not identifiable. Integrity gaps and candidate receiver reboot cut native domains. RAWX reset/backward/invalid time or >10 s gap cuts only cross-clock evidence; reset/backward also cuts uptime fit. Native cadence survives GNSS outage. A sensor-domain boundary ends its own cross-clock models.

File-order RAWX pairs use the latest fresh axis tag; the independent variable is approximate GPST, not simultaneous IMU sampling time. The first 600 s train a centered affine regression, with at least 540 s span, 30 pairs, <=10 s maximum anchor gap, and >=90% distinct RAWX pair fraction between accepted endpoints. Later 600 s windows must meet the same constraints to count as held-out rate coverage; shorter/partial windows remain diagnostic. TrainingOnly/InsufficientCoverage/ValidatedCoverage describe sample coverage, not an accuracy pass. Phase residual = (observed tick - predicted tick)/fitted rate, using the frozen training line. Window mean and RMS help distinguish long trends from output-phase scatter, but file-order phase is not physical latency. IID slope SE assumes independent homoscedastic residuals; correlated/quantized phase noise can invalidate it. No absolute synchronization or Chronos mapping.

NAV-STATUS fits accept weekSet/towSet and in-range iTOW; identical pairs are skipped, inconsistent increments (>10 ms difference or one counter stationary) reject and cut the fit. Candidate large counter steps cut it too. Training freezes after 600 s; held-out residuals remain separate. Both the training and holdout spans must meet 540 s, 30 pairs and a 10 s maximum gap for ValidatedCoverage. Held-out residual trend, RMS and conditional slope SE are exported to assess possible long-term drift. A reported fit can have insufficient coverage. Calibrated tag relations are same-message, per provider, with candidate wrap and discontinuity segmentation; native numeric difference may be ambiguous across independent wraps or unequal scales. Segment rows and 600 s calibTtag-window rows share an explicit parent segment ID and reference/last tags and offsets, exposing local slope and offset changes without retaining history.

Exit 0 means at least one independent native cadence or same-message fit capability and clean relevant integrity; 2 no native data; 3 partial/dirty; 1 execution failure. It does not establish coverage overlap, six-axis completeness or readiness for tight coupling. Use the capability counts and compare matching domain/evidence segments and offset ranges in CSVs. No hard-coded 42.7255 kHz or Issue #22 offset.

### Benchmark on the original full recording

Linux/WSL (GNU time):

    /usr/bin/time -v ./build/release/navref clock-assess --input recording.ubx --output-dir clock-full
    du -sh clock-full

Record elapsed time, maximum RSS, input size and output size; throughput = input bytes / elapsed seconds (including hashing). On macOS use /usr/bin/time -l. Compare equivalent short and long slices and a full log on the same machine; no RSS or throughput measurement is claimed by the generated-stream unit test. The real 3.1 GB recording remains local to the user. Do not optimize the reader or parallelize without measurements.

## Phase 1.8b2a refinement: sequence reconstruction (schema 3)

The full-log run on `655fbc2` read 3,252,092,326 bytes in 151.50 s, peak RSS 5.4 MB. The user reported 10,427,429 equal MEAS/calibTtag pairs, millions of discontinuity rows, 5.5 GB output and one checksum-valid ESF-MEAS length error at byte 145358540. These are the previous run's measurements, not results of schema 3.

Run the same file to a new directory first, with no reordering:

    navref clock-assess --input recording.ubx --output-dir clock-full-v3 --receiver-id f9k

MEAS continuity is now per provider/type, independently unwrapped (not a common absolute cycle). RAW retains its candidate shared counter. The new `meas_sequence.csv` reports wire-order counters, backward-step and high-water-lag log2 histograms, candidate wraps, duplicates, and recovery distance in selected-stream record counts. Scope ALL mixes providers, provider scope mixes axes, type and six-axis mask scopes separate channels; flag-bit scopes are marginal counts. Recovery and wraps are candidate diagnostics, particularly when clocks are mixed. Use same-axis high-water lag and recovery to choose a reorder horizon; do not choose from aggregate mixed-axis depth alone. The former 2-tick rejection policy is retained in default mode. All same-axis boundary and rejected-tag counts remain visible.

Optional `--meas-reorder-ticks N` (1–10000 native ticks) enables a bounded per-axis watermark queue, at most 1024 pending records/axis. It replays sorted tags for native cadence only and disables MEAS/RAWX regression evidence because delayed processing does not establish a simultaneous epoch. Late arrivals beyond the horizon are counted/rejected, overflow emits the oldest pending sample and marks reconstruction incomplete; receiver restart/integrity cuts drain and reset queues. Exit 3 if rejected samples or buffer overflow occur. A backward jump beyond the horizon is not silently interpreted as a physical reset. With no opt-in, strict per-axis segmentation remains the baseline. Never compare independently unwrapped axes as a verified common timebase.

`calibrated_tag_fit.csv` now contains raw numeric comparison aggregates, not discontinuity fits. Per-provider totals per integrity generation and fixed windows of 65,536 paired messages report counts/equal/different, min/max raw tags and numeric difference statistics; subtracting raw numeric tags does not assume common units or resolve wraps. No slope is claimed by this aggregate. A nonzero difference warrants targeted short-slice analysis. The legacy file name is kept, schema changed. `clock_event_summary.csv` counts every event/detail key and reports first/last reported offsets. High-frequency detail events retain at most 16 examples per key; integrity/evidence boundaries and decode failures remain individually logged. MEAS detail rows with fewer than 30 samples/pairs keep at most 16 examples per stream/category (singletons omitted); omissions counted in summary, so output reduction does not imply better continuity. ESF decode failures retain up to 16 bounded payload excerpts (first 64 bytes) plus actual offset and payload length; no relaxation of the strict decoder. The summary separates reader integrity from incomplete reconstruction.

### Exploratory short-slice association

Use sensor-audit on a short, continuous byte slice (offsets below are relative to the audited input). Inspect sensor_samples.csv for the actual clock domain names and choose a single provider and axis. With NumPy/SciPy installed, for example:

    python tools/analyze_clock_slice.py sensor --audit audit-slice --output axis-z --start-offset 0 --end-offset 20000000 --raw-domain f9k:esf_raw_sensor --meas-domain f9k:esf_meas_provider:7 --axis 5 --raw-rate 42726 --meas-rate 1000

Example rates/provider must be replaced with observed values. The script rejects same-axis backward tags/conflicting duplicates and excessive sample counts; each series uses its own first tag as origin. It computes windowed normalized correlation over candidate lags on a common grid, with no interpolation across >3 nominal intervals, and a candidate nearest-axis exact-bit comparison, scale/bias and PSD/coherence on the longest contiguous overlap. A grid-resampled PSD is exploratory (interpolation and aliasing may affect it); correlation and the selected lag cannot establish physical sample identity, common clock zero, or absolute time offset. The best peak is selected on the same data, not independent validation. Use separate slices and dynamic excitation to validate a candidate.

On a slice with NAV-CLOCK, use the audit's exact-iTOW NAV-STATUS associations:

    python tools/analyze_clock_slice.py clock --audit audit-slice --output clock-relation --start-offset 0 --end-offset 20000000

The script compares the change in iTOW-startup_ms, integrated NAV-CLOCK drift and reported bias change within contiguous confirmed segments. It exports both possible drift sign comparisons without choosing a correction sign. Gaps, week rollover, restart and missing/ambiguous status associations split the comparison. No RAWX or sensor GPST mapping is produced. Short-slice tools are separate from the bounded-memory C++ command; sample cap is explicit.


## Phase 1.8b2b: receiver timebase identification (clock schema 4)

Refs #22; Schema 3 full-log evidence showed MEAS axis sequences are individually monotonic, gyro and accel groups differ by about 5 native ticks, speed tick messages follow a 100-tick grid, and all 10,427,429 calibrated tags equal the raw timeTag. These are observations for that log, not firmware constants.

- A checksum-valid empty ESF-MEAS (class 0x10 ID 0x02, length 0) is an unsupported control-shaped frame, not a confirmed poll. Count it separately, do not create a measurement or reset native counters. Both audits report partial semantic coverage (exit 3 for useful data) when such a frame is present. Nonempty malformed ESF payloads keep strict validation and conservative boundaries.
- Native gap diagnostics learn a nominal interval from eight positive intervals. On the shared RAW candidate counter, integer multiples of the learned interval identify candidate missing native epochs once (not six times). MEAS per-axis gaps use a two-tick rounding tolerance; counts are candidate missing samples, not verified losses. Early irregular cadence, large discontinuities and changing cadence can make integer inference unreliable. Existing long-interval and boundary diagnostics remain. Numeric details are recorded in bounded event examples; summary counts all detected gaps. Counter wraps in order statistics use a shortest modular projection relative to the candidate high water, not a physical reset determination.
- No reordering is recommended for this recording. No physical mapping or synchronization status upgrade.

Run with optional diagnostic export (can be much larger than compact default output):

    navref clock-assess --input recording.ubx --output-dir clock-full-v4 --export-timebase --meas-reorder-ticks 0

The new timebase_observations.csv contains wire-order RAWX approximate GPST, NAV-STATUS iTOW/startup validity, NAV-CLOCK native time/bias/drift, and MEAS provider/mask/raw/calibrated tag, with independent SPEED rows (raw speed word retained). No timestamp assigned to a sensor observation. Empty frames remain in clock_events.csv. Export is opt-in and streamed; file size scales with messages. Use without --export-timebase for compact cadence assessment.

    python tools/analyze_receiver_timebase.py --input clock-full-v4/timebase_observations.csv --output timebase-v4

This standard-library tool uses bounded 600 s blocks (row cap), splits receiver evidence generation and inferred GPS week, compares mutual unique nearest RAWX/status TOW candidates within an explicit 20 ms tolerance, and enumerates speed-to-RAWX wire index shifts -3..+3. All are hypotheses, not simultaneous measurements. Duplicate epochs and inconsistent increments are rejected; block edges truncate pair coverage. Freeze C = calib_ms - startup_ms (shortest modular difference) on the first adequate block per provider/shift/evidence segment/week; subsequent adequate blocks report independent conditional residuals, MAD/RMS and counts. All aliases remain visible; no automatic best hypothesis or physical uncertainty claim. A stable C may differ by integer epochs even in perfectly clean data. Compare the MEAS groups to neighboring SPEED tags as file-order relative evidence only. GPST week comes from RAWX, not iTOW alone. No extrapolation across reset or unsupported clock boundary.

Receiver clock closure is computed on unique same-iTOW confirmed STATUS/CLOCK pairs without bridging invalid or missing pairs:
e = delta clkB - delta(iTOW-startup_ms)*1e6 - integral clkD.
Per-block totals and individual residual statistics are diagnostic; gaps, duplicate/invalid pairs and inconsistent increments split integration. Not a hardware model or a correction. Validate with independent motion or externally timestamped observations before assigning absolute GPST or hardware latency.

Python tests (no additional dependencies):
    python -m unittest discover -s tests/tools -p test_receiver_timebase.py

Previous PR #24 review improvements for optional reorder recovery/accounting and physical association quality remain separate follow-up work. No new real-log result is claimed until the test agent runs schema 4.

The summary distinguishes reader/decode cleanliness from unsupported semantic coverage (`semantic_coverage_clean`). `meas_no_reported_reorder_loss` is only a narrow diagnostic, not proof of reconstruction completeness. The Python tool requires a consistent valid STATUS sequence for adequate candidate training/holdout; ambiguous/missing associations and edge truncation remain visible. Gap counting is conditional on cadence learned inside a native segment; gaps exceeding the counter step limit are represented by segment boundaries, not estimated missing counts.


## Multi-clock model revision (schema 5)

The schema 4 timebase proposal above is superseded by [multi-clock system identification](multi-clock-identification.md). Independent relative drift, thermal features, RAW temperature/tags and multiple closure hypotheses are now explicit. Use the schema 5 commands and do not assume common oscillator drift.

Review follow-up uses timebase CSV schema 3 with native acceptance, independent calibrated/SPEED counter segments and six closure hypotheses. See the model document for grid alias rejection, temperature interpolation and time-trend comparison.


Phase 1.8b2b2 adds opt-in offline [direct timebase and phase prediction diagnostics](direct-timebase-assessment.md) over the existing schema-3 CSV. No schema or production clock mapper change.
