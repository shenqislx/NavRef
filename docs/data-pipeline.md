# Offline Data Pipeline and Time Synchronization

Status: accepted design v0.1 — device-specific timing and implementation details remain open

## Overview

Use an offline, indexed dataset with one canonical measurement timeline. Vendor decoders preserve source timestamps and measurement provenance. Clock mapping, measurement alignment and quality checks precede estimator execution. Estimators consume immutable observations, not protocol packets.

## Dataset and modules

- DatasetLoader: parse source files and normalize measurement types and units, retain source identifiers, byte offsets and raw timestamp metadata.
- TimeSynchronizer: unwrap source counters, establish clock domains, identify discontinuities, and map sensor measurement time to GPST.
- Dataset: immutable sorted streams of GNSS epochs, IMU samples, navigation data, optional base observations and reference solutions. Use in-memory typed vectors initially; add indexed disk-backed storage only if profiling requires it.
- Timeline/EventScheduler: traverse valid measurement times, group observations with identical timestamps, and request inertial propagation to each processing epoch.
- ImuIntervalProvider: return integration segments for arbitrary time boundaries with documented sampling semantics and gap policy.
- EphemerisStore: select valid ephemerides by satellite, time and issue-of-data; base observation alignment is a distinct operation.
- FilterHistory: estimator-produced history, separate from the source dataset.

## Time representation

Use a strong GnssTime type backed by signed int64 nanoseconds since the GPS epoch. Compute durations by subtracting integer timestamps before conversion to seconds. Never store absolute GPST as a double in numerical integration. Represent invalid times explicitly.

Retain source clock domain, native counter/timestamp, mapped GPST, synchronization quality, optional uncertainty, source sequence and clock segment. Distinguish physical measurement time from packet reception/output time. Sorting is by mapped measurement time, not file order.

### Clock mapping

Use a piecewise affine mapping from source ticks to GPST as defined in [Mathematical Reference, Section 1](mathematical-reference.md#1-notation-and-time). The scale has units of time per tick. Use relative arithmetic to avoid precision loss; round once to nanoseconds. Determine offset and scale from valid clock anchors, using robust regression if sufficient independent anchors exist. Split on resets, counter wraps that cannot be unambiguously resolved, or residual discontinuities. A correctly identified counter wrap may be unwrapped within a segment.

Do not infer exact synchronization from message adjacency or host arrival time. Without adequate anchors, mark the mapping unresolved or use explicitly configured approximate alignment with a quality warning. Do not silently accept unsynchronized IMU data. Keep synchronization diagnostics and distinguish calibrated latency from timestamp quantization.

For F9K, inspect the firmware/protocol-specific definitions of RXM-RAWX, ESF-RAW, ESF-MEAS and applicable timing information. Compare available sensor clock mapping fields and validity flags before choosing a canonical IMU source. Do not assume ESF timestamps are directly GPST or that two ESF streams are independent measurements. Record firmware and receiver configuration. See the [ZED-F9K integration manual](https://content.u-blox.com/sites/default/files/ZED-F9K_Integrationmanual_UBX-20046189.pdf).

## Scheduling

Use deterministic chronological groups, not a separate event for every scalar observation. GNSS measurements at one epoch form a batch; IMU readings form a continuous input stream to the propagation model. At a GNSS epoch t:

1. Propagate the nominal state and covariance from the previous state epoch to t, using the appropriate IMU segments.
2. Assemble valid GNSS observations and associated ephemeris/base data.
3. Compute predictions, residuals, Jacobians and covariance.
4. Apply a measurement update (and optional ambiguity resolution), recording the posterior state and quality.
5. Emit the configured outputs and filter history.

For equal-time events, define a stable ordering. Propagation to t occurs before measurement updates at t. Correlated observations are processed jointly or with an explicitly equivalent update. A state may also be propagated to IMU or requested output epochs; output cadence is separate from GNSS update cadence. Interpolation of outputs must not masquerade as an independently updated solution.

## IMU interval semantics

Initial ImuSample represents instantaneous angular rate (rad/s) and specific force (m/s^2), both in a documented sensor/body frame. Track whether data are instantaneous, averaged, or integrated increments. Preserve sensor channel timestamps; assemble a complete vector only with a defined synchronization policy. Do not conflate a sample with a delta-angle or delta-velocity.

Use an interval provider over [t_start, t_end], with adjacent propagation intervals sharing endpoints but no duplicated duration. The initial policy for sufficiently dense rate samples is piecewise-linear interpolation of rates at boundaries and midpoint/trapezoidal rate integration. The mechanization owns attitude integration, gravity, Earth rotation and any coning/sculling corrections. The error model must use consistent discretization. For data representing interval averages or integrated increments, use the appropriate interval semantics rather than interpolating as if instantaneous.

If a GNSS epoch lies between IMU samples, split the integration interval at that epoch; consume the remaining portion on the next prediction. Do not snap GNSS time to the nearest IMU sample. Retain the original IMU samples as immutable data.

A split is not an assertion that two subinterval noise contributions are statistically independent; account for the adopted continuous-time noise model and shared discrete samples as appropriate.

Do not extrapolate past valid IMU coverage by default. Detect gaps, duplicates, clipping, nonmonotonic timestamps and missing axes. Gap thresholds are configurable relative to expected sample rate. Mark affected intervals invalid, terminate/reinitialize the segment, or use a separately declared degraded mode.

## Estimator access patterns

- Forward EKF: chronological event groups and IMU intervals, plus optional output epochs.
- RTS: chronological forward filter history read in reverse, including prior/posterior states, transition/cross-covariance and state identity maps. No second GNSS update in RTS.
- Bidirectional filter: reverse traversal with explicitly derived backward dynamics and noise; no naive negative-dt reuse or assumption of independent forward/backward estimates.
- Factor graph: direct indexed access to measurements and IMU intervals between graph nodes, with optional preintegration; no dependency on the forward scheduler.

## Proposed minimal interfaces

    DatasetLoader::load(InputConfig) -> ParsedDataset
    TimeSynchronizer::align(ParsedDataset, SyncConfig) -> Dataset + SyncReport
    Timeline::groups(TimeRange) -> chronological measurement groups
    ImuIntervalProvider::segments(t0, t1) -> segments + quality
    Estimator::run(Dataset, RunConfig) -> RunResult

The signatures are conceptual, not finalized C++ APIs. Use concrete value types and simple functions before introducing virtual interfaces.

## Validation and acceptance

- Unit test GPS week boundaries, integer time arithmetic, wraparound, resets, duplicate timestamps and deterministic ordering.
- Synthetic clock mapping with known offset/drift, noise and discontinuities.
- Test exact and fractional IMU boundaries, missing samples and conservation of integrated duration; compare constant-rate and linear-rate analytical integrals.
- Test no GNSS update during outage, simultaneous observations, and absence of future measurement leakage into forward estimates (future time anchors used for offline calibration are disclosed separately).
- Static F9K recording: verify observed sample periods, timestamp monotonicity, channel grouping, mapping residuals and clock resets. Static data alone cannot establish physical GNSS/IMU latency.
- Dynamic validation: compare independent time-aligned signals or maneuver-correlated GNSS/IMU signals; estimate timing offset only when motion makes it observable, and report uncertainty.
- Persist synchronization parameters, segment boundaries, gap statistics, rejected samples and mapping quality alongside run metadata.

## Open decisions

The exact F9K firmware and available timing fields must be verified using a representative log. Confirm rate versus averaged measurement semantics, initial interpolation policy, gap thresholds, body-frame definition, and covariance treatment before implementation. Initial design assumes offline processing, not a bounded-latency streaming receiver.

## Phase 0.3 implementation notes

- `GnssTime` is an exact signed integer GPST instant; unresolved time uses an optional. Full week/TOW uses canonical nonnegative TOW, even for pre-epoch instants. Operations reject overflow.
- `ChronosClockMapper` implements one calibrated affine clock segment; fitting anchors, counter unwrapping and segment validity remain outside this primitive.
- `MeasurementTime` stores time provenance and quality. `ImuSample` retains per-axis time and measurement validity. `ImuIncrement` is a separate type. Completeness alone is not synchronization; no integration is implemented.
- Implementation and test references: `src/core/gnss_time.cpp`, `src/core/chronos_clock_mapper.cpp`, `include/navref/core/observations.hpp`, `tests/core/gnss_time_test.cpp`, `tests/core/observations_test.cpp`.

## Phase 1.1 UBX framing

The protocol-neutral observation structures remain independent of the vendor protocol. The initial vendor I/O module is `navref::io::UbxReader`, an offline pull reader over a binary std::istream, and `UbxPayloadView`, a bounds-checked little-endian field reader.

UBX frames consist of B5 62 synchronization bytes, class, ID, unsigned 16-bit little-endian payload length, payload, CK_A and CK_B. The checksum accumulates class through the last payload byte: initialize A=B=0, then A=(A+byte) mod 256 and B=(B+A) mod 256. Sync and checksum bytes are excluded. Reference: [u-blox F9 HPG L1L5 1.40 Interface Description, UBX protocol](https://content.u-blox.com/sites/default/files/documents/u-blox-F9-HPG-L1L5-1.40_InterfaceDescription_UBX-23006991.pdf). This is a framing reference, not an assertion that F9K uses identical message layouts.

The reader returns checksum-valid frames with source-relative byte offsets, class/ID and raw payload. Unknown class/ID values are preserved; semantic dispatch by class/ID belongs to the next decoding layer. A successful candidate consumes the entire frame; a rejected candidate discards only its first byte and scans the retained lookahead, including after EOF. A configurable payload cap defaults to the wire maximum (65535). Buffer memory is bounded by one maximum frame, although pathological streams with many overlapping false preambles may require repeated checksum work. Mixed NMEA/RTCM/noise bytes are skipped, not decoded. Accidental checksum-valid candidates cannot be ruled out with a two-byte checksum. A lone trailing B5 is counted as a truncated candidate. Diagnostic counters describe candidates, not necessarily distinct corrupted physical messages. Non-EOF I/O failures throw.

UbxReader is non-copyable and non-movable: its lookahead, offsets, EOF state and diagnostics are tied to the borrowed stream's read position. The stream must outlive the reader and must not be independently advanced or shared with another active reader. Downstream message decoders consume UbxFrame (or a payload view), not the stateful reader by value. Compile-time type-trait assertions enforce this interface contract.

The payload view reads U1/U2/U4/U8, I1/I2/I4/I8, R4/R8 by offset without struct casts or alignment assumptions. Floating-point values require IEEE-754 and preserve nonfinite values for decoder-level validation. Bounds violations throw. The view borrows a stable payload vector. Neither frame validity nor scalar decoding establishes semantic measurement validity. Tests cover known bytes, frame boundaries, checksum recovery, corrupted length, EOF, maximum length, stream failure, signed fields, IEEE-754 and bounds checks.

NAV-PVT, ESF messages, generalized message dispatch, input indexing and actual F9K log validation remain deferred.

## Phase 1.2 RAWX decoding

Use is_rawx(frame) and decode_rawx(frame, receiver_id, source_id) after framing. Only message 02/15 version 1 is accepted; require an exact payload size of 16 + 32*numMeas, including zero-measurement epochs. Wrong IDs, versions, sizes and empty provenance identifiers throw invalid_argument. A result contains GnssEpoch plus original RAWX header status and leap-second metadata and a parallel per-record vendor metadata vector; the latter preserves raw GNSS/SV/signal/frequency identifiers, lock counter, uncertainty codes and tracking flags in the original order. Source byte offset refers to the enclosing frame. No checksum is repeated by the decoder. The original input file remains authoritative for reserved bytes.

The native week and rcvTow describe receiver-local GPS-aligned time, not a verified common GPST clock. A finite canonical TOW with nonzero representable week maps to approximate GPST nanoseconds by rounding the relative TOW, carrying into the next week if necessary. Week zero, noncanonical/nonfinite TOW or representation overflow leaves time unresolved with native fields preserved. RAWX has no dedicated clock-valid bit: receiver_clock_valid remains absent. Leap validity and clock reset are separate flags. Do not equate approximate time or resolved() with acceptance for fusion; actual time calibration, uncertainty, reset segmentation, ambiguity arcs and chronological ordering remain future preprocessing work. The caller must provide nonempty receiver/source IDs. Decoder output does not imply firmware or signal hardware capability; verify actual logs and MON-VER before supporting other protocol versions.

RAWX pseudorange and phase must remain in their receiver-reported form. Do not repeat the internal GLONASS code-delay calibration, receiver-applied clock-reset adjustments or the half-cycle subtraction indicated by subHalfCyc. Retain flags for later continuity handling; see Mathematical Reference, Section 7, RAWX receiver-applied corrections. This does not rule out a separately modeled residual bias.

The CLI inspect command still identifies input files only; decoded inspection and integration with DatasetLoader are not implemented in this change.

## Phase 1.3 RINEX navigation ingestion

read_rinex_nav(stream, source_id) reads a complete navigation text stream into RinexNavData. The accepted versions are exactly 3.04, 3.05, 4.00, 4.01 and 4.02; RINEX 2 and compressed input must be converted/decompressed externally. The first line must identify a navigation file and known constellation or mixed system. Require END OF HEADER, retain header text, and retain GPS records in file order with one-based source line of the epoch row. Blank separator lines and CRLF are accepted. The parser uses fixed-width 19-character numeric fields, supports E/e/D/d exponents and adjacent signed fields, and rejects missing required fields, nonfinite values, malformed calendar times, invalid numeric ranges and truncated supported records. It throws runtime_error including source and line context; it does not return a silently partial result.

RINEX 3 known non-GPS records are skipped using their record lengths (GLONASS four lines in 3.04 and five in 3.05; SBAS four; Galileo/BDS/QZSS/NavIC eight). Unknown RINEX 3 constellations fail rather than guessing their length. RINEX 4 unsupported records are skipped to the next explicit marker; non-EPH source identifiers may be constellation-only. Skipped bodies are not semantically validated; their contents remain in the raw file. A count of skipped records is returned. GPS LNAV requires eight data rows and matching marker/epoch satellite. This is a parser for the supported subset, not a full RINEX compliance validator. It loads the decoded records and header into memory. Stream ownership remains with the caller; no persistent reader object is needed.

TOC is interpreted as a Gregorian GPS calendar epoch, never as UTC. TOE uses the explicit full GPS week in orbit row 5 and seconds of week in row 3. Both are kept independently; a difference exceeding one week is rejected as inconsistent rather than silently unwrapping a truncated week number. The record transmission field is a week-relative value which may be negative or exceed 604800; use the explicit TOE-week rule in the GPS LNAV table footnote. The 4.02 general section 6.11 describes alignment to the clock epoch week; for legacy records where these weeks differ the table-specific rule is used. Unknown transmission time (blank or standard 999999999.999 sentinel) remains absent. This time is approximate message availability metadata, not the signal transmission time used in observation geometry. No selection policy or guarantee of causality follows from parsing it. See mathematical reference Section 7.

CLI integration, real-file validation, orbit/clock evaluation, time-dependent ephemeris selection and ION/STO/EOP decoding remain deferred.

## Phase 1.3.2 Modern GPS navigation ingestion

RinexNavData now has gps_cnav alongside gps_lnav. Both retain source line and input identity; file order is preserved within each collection (merge by source line if global order is needed). RINEX 4 CNAV uses nine data rows and CNV2 uses ten, excluding the marker. Known malformed modern records fail with source context rather than being treated as unsupported. Blank ISC rows are consumed as rows, not skipped; premature record markers fail. Other constellation/message types remain skipped under the Phase 1.3 policy.

Modern GPS TOE equals the GPS-calendar TOC. BROADCAST ORBIT 3 field 1 is TOP, not TOE; its full week is WN_op in the last row. Message transmission time is relative to the TOC week, not WN_op, and can be adjusted across a week boundary. Preserve all three independently; no inference of a valid selection window or a causal data availability time. WN_op and TOP are required and checked for representability; missing or legacy sentinel transmission time is absent. Bias fields are optional individually; no zero filling or cross-record merging. See GNSS conventions and Mathematical Reference Section 7. No CNAV bitstream or SFRBX decoding, no orbit/clock propagation, and no bias corrections are applied at ingestion.

## Phase 1.4 Oracle and signal bias metadata

Transfer or copy RinexNavData.gps_lnav and gps_cnav to the owning Oracle index; no persistent borrowed stream or dataset lifetime dependency. Oracle::select(satellite, time, available_at, policy) returns one common orbit/clock record copy or nullopt. Rank by LNAV before CNAV, absolute TOE age, absolute TOC age, later TOE, then source_id/source_line. Exact remaining ties retain insertion order. CNAV fallback is explicitly opt-in. Numerically invalid candidates are not returned. propagate_gps evaluates that record independently; retain the selected record across signals and local transmit-time iterations. Reject evaluation offsets at or beyond half a week rather than masking stale data.

Construct SignalBiasStore from the parsed modern records independently of Oracle. It owns only the extracted L5 bias/health metadata, not orbit coefficients. The initial consumer should call l5_health once per satellite/evaluation epoch, then select_l5 for each L5 code. Use gps_code_bias with the same selected orbit record, and add the returned predicted-range term only for pseudorange in the observation model. Keep its provenance and modern-minus-orbit TGD diagnostic. Missing code correction is explicit and distinct from orbit selection failure and signal-health failure. See GNSS conventions for freshness, availability and tie-breaking. Full CNAV/CNV2 parsing/propagation remain available; they are not part of the default orbit path. No CLI or DatasetLoader integration, real-data comparison, or reference trajectory exists yet.

## Phase 1.5.1 Geometry and observation prediction

The caller selects one Oracle record for a satellite/epoch and separately selects L5 health and ISC. The vacuum link solver owns a copy of the exact selected record in its result; the predictor obtains TGD from that record to prevent mismatched orbit and bias. Antenna kinematics and reception GPST are explicit. Propagation failure returns GeometryStatus and the Oracle status when available; unsupported/invalid/missing observations return individual ObservationStatus values, not fabricated zero residuals. Geometry does not depend on a pseudorange measurement. Retain the link for the same antenna state/epoch when predicting multiple signals. Recompute for a new linearization point. The predictor is stateless and does not mutate measurements or run a filter. It consumes explicit atmosphere inputs; coefficient decoding, atmosphere models and receiver-local time conversion are deferred. No CLI or DatasetLoader integration yet.

## Planned offline auxiliary products (Phase 1.5.2 and later)

Allow multiple IONEX files spanning the observation interval and interpolation brackets. Parse maps independently of navigation files, normalize time with explicit time-scale conversion, retain native grid/shell metadata, missing cells, TEC and optional RMS. Require deterministic product selection and reject undocumented fallback. Include source product names, analysis center, final/rapid class, coverage, file SHA-256, effective interpolation/mapping policy and time conversions in run provenance. Product creation/publication time is distinct from modeled epoch. Offline final products may have been published after recording; do not assert real-time availability. Report gaps and extrapolation/rejection counts.

A dual-frequency estimator is separate from the raw observation parser and stateless physical prediction. Preserve receiver, satellite, signal pair, tracking arc, clock segment and source identities; handle missing observations, slips and hardware bias changes explicitly. Forward-only and offline smoothed estimates must be labeled separately. Pass delay/rate through PathCorrections without concealing uncertainty or dependency on the original observations. If used as a prior/factor in joint estimation, avoid reusing correlated data as independent evidence. Future precise SP3/CLK/Bias-SINEX products follow the same provenance and compatibility rules. IONEX parsing and GIM evaluation are implemented in Phase 1.5.2a (see the next section); the dual-frequency estimator, precise-product ingestion and new configuration/manifest schema remain planned.

## Phase 1.5.2a GIM ingestion and evaluation

Read one or more decompressed daily IONEX 1.0 files with verified constant GPS-UTC offsets and explicit source IDs. Pass an ordered, homogeneous product set to GimProvider; earlier entries win overlapping map epochs. Keep file hashes and product class/center in external experiment provenance until configuration/manifest integration. The provider returns source IDs and bracket epochs for each estimate. It accepts reception GPST, geodetic receiver position and look angles from the solved geometry LOS. Copy the L1 slant delay into PathCorrections. Neutral delay uses separate explicit surface meteorology. Both rates remain independent inputs, not inferred or zeroed. No automatic selection of downloaded products or fallback, no IONEX DCB application, no actual dataset/CLI/schema integration yet. Reject leap-second-spanning files at the caller boundary until a leap-second-aware UTC converter is available; the fixed-offset parser cannot detect an unmarked offset transition.

## Planned Phase 1.5.3 precise products and session locking

Ingest SP3, CLK and compatible Bias-SINEX OSB/DCB independently, then validate a compatible bundle. Normalize units/time/frame, preserve interpolation brackets and uncertainty, handle discontinuities and reconcile antenna and clock/bias conventions. Choose Broadcast or Precise Orbit & Clock before estimator initialization and lock the mode/datum for the entire processing session. Do not substitute products across modes. If required coverage is missing, report the epoch unavailable and resume only with the same mode when coverage returns. Hold local context through iterations and log sources, gaps and same-mode continuity events. Retain independent GIM/dual-frequency atmosphere selection. See GNSS conventions and experiment protocol.

## Phase 1.5.2b geometry-free estimation

Construct GeometryFreeEpoch for each selected GPS L1/L5 signal pair at every receiver epoch, including missing pairs; pass independent L5 health and opt in explicitly both at pairing and in IonospherePolicy if approximate time tags are used. Create one IonosphereFilter per receiver/satellite/exact L5 code. Inputs must be strictly increasing GPST and match the filter identity. The filter owns its history; no borrowed stream or reference to the original epoch. Supply an independent SlantIonospherePrior from the GIM provider with a justified variance (GimEstimate RMS is only an indicator), or complete calibrated satellite/receiver GF code biases; bind prior to receiver/satellite/exact GPST and calibration to receiver/satellite/exact code, half-open validity interval and raw P5-P1 convention; preserve source IDs. Call process_epoch; it manages time_update and measurement_update without exposing partially updated arc state. The filter uses the prior only when initializing an arc, then uses phase and calibrated code. A new arc requires a new anchor. Short missing-phase intervals can yield a labeled PredictionOnly estimate with no measurement updates; preserve the last usable phase metadata and propagate from the actual last state-update epoch. Beyond the configured prediction horizon suppress output while retaining the pending arc up to its independent total phase-gap limit. Record continuity and arc-break reason separately from measurement availability. A recovered phase is checked against the last usable pair, not the last empty epoch. Do not fabricate empty epochs for entirely lost packets; if supplied, their time/clock metadata must be accurate. Store raw source identity, output arc, anchor identity, time quality, conditional covariance, innovation/NIS and acceptance status, and calibration provenance. Code outliers are skipped; phase innovation rejection closes the arc and returns no estimate. Do not discard received samples containing partial tracking or clock-reset evidence when building the arc sequence; distinguish absent packets from received invalid tracking. For a diagnostic correction path the returned delay/rate can populate PathCorrections, but the later navigation estimator must account for the reuse of raw observations; joint estimation or explicit covariance propagation is required for consistent fusion. No automatic GIM lookup, real dataset adapter, configuration schema, receiver DCB estimation or backward smoothing yet.

## Phase 1.5.3a native precise orbit and clock products

Read decompressed GPS SP3-c/d position-mode and RINEX CLK 2.00/3.00–3.04. Require GPST in SP3 and explicit GPS in CLK 3.04; legacy missing CLK time system requires opt-in and is recorded. Verify SP3 epoch count, satellite roster/order at every epoch, week/TOW versus calendar, EOF and event flags. Preserve native frame, agency, orbit type, satellite roster, source IDs, optional position sigma components from P-record exponents and clock sigma. Retain CLK analysis center, observation-type/DCBS/PCVS header records in typed categories and structured dated reference-clock groups. Header records are evidence, not a complete clock/bias datum description.

PreciseProducts indexes one explicitly homogeneous product set per instance. Multi-file input requires a nonempty CompatibleProductSet ID, an external attestation of product class, reference frame, antenna convention, clock datum and product alignment. Require matching SP3 frame/agency/orbit type/cadence and matching CLK analysis center, time assumption, observation/DCBS/PCVS metadata. Do not infer compatibility from same center alone. Sort samples per satellite; check duplicate epoch tolerances, use first valid compatible sample, allow valid orbit samples to replace missing/predicted overlap, preserve maneuver/event flags. Reject conflicting overlap; no automatic selection between different product families. Cross-file orbit stencils require nearby overlapping agreement (at least two valid shared epochs within four sample intervals of seam) or a two-sided leave-one-out position residual check with five valid nodes either side. CLK seam interpolation requires explicit allow_cross_file_clock and two eligible within-file adjacent drift estimates agreeing with the seam within configured residual tolerance. Reference interval changes within one file block interpolation. No automatic datum alignment, no extrapolation. Preserve all selected stencil/segment source IDs. Unknown or failed compatibility must be explicit; no Broadcast substitution is permitted.

Native outputs provide optional bias and independent optional drift at exact CLK nodes; off-grid clock interpolation requires an eligible segment. Orbit node sigma maxima are indicators only, not interpolated covariance. No OSB/DCB, ANTEX, relativity conversion, actual whole-bundle mode selection or CLI integration yet. See validation document for regression fixture details.

## Phase 1.5.3b Bias-SINEX and clock binding

Read decompressed BIA 1.00 with explicit GPST; retain supported GPS satellite records and reference system ISBs, optional open interval bounds and header provenance. Construct PreciseProducts with a caller-attested ClockDatum in CompatibleProductSet and one PreciseBiasStore per selected BIA source with matching ClockBiasBinding (datum ID, product family, CLK source IDs, IF reference pair, validation policy and tolerances). Build immutable per-satellite interval caches using start/end events; precompute exact OSB or weighted QR DSB solution and slope for each supported signal in stable intervals. Query uses binary search and a linear time evaluation, then checks actual CLK identity and returns bias identity, evidence flag, provenance and bounds. Bounds describe active set stability, not guaranteed physical validity or permission to extrapolate beyond a matching CLK. A new record or expiry invalidates the cache interval even if the previous record still applies. Preserve hashes and compatibility evidence in future adapter. No implicit receiver correction, phase correction or fallback; missing/contradictory bias returns explicit failure. See bias-product-validation.md for real-record fixtures and remaining CAS validation.

## Phase 1.5.3c1 shared physical link and precise adapter

Use physical GPST reception time and antenna position/velocity already in the declared terrestrial frame. The common light-time solver accepts a fixed satellite-state evaluator and verifies satellite identity and integer query epoch. The broadcast wrapper retains its selected ephemeris and propagates it with the existing Oracle math. The precise wrapper uses one immutable PreciseProducts and one bound PreciseBiasStore; PreciseModelBinding explicitly identifies model, frame, allowed SP3 and CLK source IDs, ClockDatum, orbit reference, periodic relativity convention and antenna calibration model. Check actual contributing native source IDs, frame, clock datum and epoch before numerical use. CoM requires a signal-specific external SatelliteAntennaEvaluator supplying the offset and coordinate-time derivative in the same frame with exact satellite/signal/epoch/model identity. Native APC is accepted only for the exact signal and a clock already including periodic relativity; do not assume an IF APC represents an individual frequency or silently use zero CoM-to-APC offset. No frame transform, ANTEX parser, yaw/attitude calculation, PCV or wind-up model is implemented by the adapter. Path terms remain caller supplied.

Evaluate only native SP3 and antenna geometry at trial transmit epochs. Select an OrbitInterpolationContext (product-set identity, satellite, rotation convention, exact ordered epoch/source node pairs) at the first trial, or accept a caller-supplied lock for local relinearization. Use the same nodes throughout the solve; reject incompatible locks or extrapolation. After convergence evaluate CLK once and then BIA. Ordinary CLK sampling boundaries are not product transitions. At the final transmit epoch resolve the exact code bias and carry its native validity and source metadata. Code availability is separate from geometry and float phase/Doppler; a missing or incompatible bias makes code unavailable, not a broadcast substitution. The precise wrapper verifies bias identity again before prediction. A clock without a derivative is held fixed for code/phase subnanosecond adjustment and conditional position Jacobian, flagged as such; Doppler is unavailable, not a zero-drift observation. A lone exact CLK sample can support code/phase without drift when the continuous transmit time equals the sample within the light-time closure tolerance (1e-13 s). Do not extend the final valid clock segment or orbit window beyond its endpoint. A first trial outside valid orbit coverage may still fail; no search for alternative geometry seeds is implemented.

Phase 1.5.3c2 implements the following epoch selection layer. No schema/CLI or actual estimator state reset implementation yet.

The common solver snaps a trial within its 1e-13 s closure tolerance of an integer nanosecond to that exact sample; it must still satisfy the geometric closure check. This is a numerical-equality rule (at most about 30 micrometers of light travel), not permission to interpolate across a missing clock segment.

## Phase 1.5.3c2 epoch product selection

EpochProductSelector owns an immutable broadcast Oracle, SignalBiasStore, an optional compatible precise SP3/CLK/BIA and antenna-model bundle, and a fixed policy. Create one selector per receiver processing session; mode and compatible product datum cannot change during that session. begin_epoch accepts strictly increasing physical GPST, explicit broadcast information cutoff and mode-specific receiver antenna coordinates; no implicit WGS84/IGS frame transform. Caller supplies independently established signal health (including L5 CNAV health or other verified source), raw observations and the required code/phase/Doppler row mask. Exclude unsupported signals, unrequested rows, unhealthy/unknown health and invalid raw measurements (including unresolved/confirmed-slipped phase). Partial row exclusions are recorded. Excluded links are not required for product coverage. Duplicate satellite/signal requests are invalid. Clock initialization, ambiguity availability, atmospheric correction and other estimator-level omissions are not product selection inputs.

Attempt every eligible required link using only the fixed session mode. Broadcast chooses LNAV-first at the initial transmit guess, propagates one fixed record, then verifies the same ranked record at the converged integer transmit epoch, with an explicit availability cutoff; select exact L5 ISC only when code is required. Precise solves using its bound products and requires compatible BIA only for requested code, CLK drift only for requested Doppler. Missing required products or incompatible context yields ProductsUnavailable; general geometry/numerical failure remains distinct. Return no plan if any required link fails, with one attempt report and per-link diagnostics. This is intentionally conservative complete-set coverage, not maximum-subset optimization. Later epochs may resume only the same mode. The future estimator can propagate without a GNSS update during coverage gaps; prediction-only output must be labeled and bounded by its uncertainty and gap policy.

The returned plan binds actual mode, receiver epoch, information cutoff, raw/eligible request list, exact broadcast record/ISC or precise orbit stencil/CLK bracket/BIA active interval and native provenance. Plans are immutable through the public interface; selector ownership and epoch are checked before relinearize. A relinearization uses updated mode-specific receiver coordinates, retains the frozen product context and emits all links or no plan. If any local product interval, selected broadcast record, required bias or derivative availability changes, reject the local attempt; no intra-epoch mode switch or hidden reselection. Caller may reject the estimator iteration; a subsequent epoch can select new local contexts in the same fixed mode. This conservative implementation does not yet provide a same-mode local context restart API. Ordinary sampling boundaries between different reception epochs are allowed. Prediction consumes the actual selected geometry and only eligible rows; callers must compute path/ambiguity corrections for that mode and geometry, not reuse corrections from incompatible local geometry.

Transition reports distinguish initial selection, unchanged, same-mode datum/record discontinuity and resumption after outage. They track previous successful product selection, not an accepted estimator solution. Mark reset/reinitialization required conservatively for non-unchanged transitions; an outage alone does not prove a changed clock datum or physical cycle slip. Actual state/covariance handling, phase arc and ionosphere datum management and acceptance remain estimator responsibilities. Source IDs/model IDs must uniquely identify immutable content; manifest integration and aggregate experiment performance reports remain future work. No automatic ANTEX, precise frame transform or real-product validation is added.

Across consecutive selected epochs, report new links and common-link product continuity changes separately. A changed broadcast ephemeris/ISC record or required precise BIA interval is a conservative reinitialization notification (not proof of a physical discontinuity). PreciseProducts::clock_continuity screens every crossed native CLK segment with the existing gap/event/jump/reference/seam rules, so ordinary valid sample boundaries alone do not trigger a reset. New links require ordinary state augmentation, not a global datum reset. Track an independent after_outage flag even when mode also changes. This is not a complete phase continuity detector; unobserved antenna/phase bias changes and tracking events need separate management.
