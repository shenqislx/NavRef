# NavRef Software Architecture

Status: accepted architecture (v0.11). Phase 0, Phase 1, Phase 2.0–2.4, including the Dec 18 NAV-PVT benchmark suite, are implemented as described below. Phase 4.1 mixed NMEA/RTCM3 MSM7 base-station decoding, Phase 4.2 epoch matching plus single/double differences, and Phase 4.3 GNSS-only float RTK are implemented. Independent accuracy validation remains Phase 7. Phases 3–7 remain.

## Purpose

NavRef is an offline GNSS/INS reference navigation engine, initially targeting raw u-blox ZED-F9K measurements. Its goal is to support reproducible comparison of sequential and batch navigation algorithms and produce independently validated reference trajectories.

The [Mathematical Reference](mathematical-reference.md) is the living source of truth for equations, derivations and mathematical assumptions. Update it alongside algorithm code; keep engineering design documents focused on interfaces and decisions.

## Design principles

- Keep vendor protocols out of physical models and estimators.
- Separate physical prediction, noise models, quality control, and robust estimation.
- Share mathematical models without forcing sequential and batch estimators into identical internal state representations.
- Prefer small, testable C++17 modules and composition over complex runtime plugin frameworks.
- Use configuration-driven experiments, pinned dependencies, explicit units, and deterministic processing.
- Report uncertainty and quality. A fixed or smoothed solution is not independently verified ground truth.

## Naming principles

Prefer expressive, memorable English module and variable names. Literary references and metaphors are welcome when their roles are meaningful, consistent with a coherent naming theme, and understandable to new contributors. There is no prescribed name-length limit.

Favor precise technical identifiers for mathematical quantities, units, coordinate frames, public data schemas and protocol fields; expressive names may supplement them rather than obscure their semantics. Document non-obvious names in a glossary and use one name per concept. Maintain consistent casing and naming conventions across modules.

Adopt a name when its module exists and record it in the coding-conventions glossary. `ChronosClockMapper`, `ChronosClockTracker`, `navref::atlas`, and `navref::gnss::Oracle` are adopted. Other glossary entries remain proposals.

## Logical layers

| Layer | Responsibilities |
| --- | --- |
| Application | CLI, configuration, experiment orchestration |
| Data | UBX/RINEX/RTCM decoding and hardware-independent observations |
| Preprocessing | Clock alignment, calibration, observation quality control |
| Physical model | GNSS prediction, INS mechanization, error propagation, motion constraints |
| Estimation | WLS, EKF, integer ambiguity estimation, smoothing and factor graph optimization |
| Solution and evaluation | PVA, uncertainty, quality, trajectory export and independent validation |

These are responsibility boundaries rather than a mandatory serial execution pipeline. The application composes the modules; physical models must not depend on vendor parsers or concrete estimators.

## Repository layout

```text
NavRef/
  apps/navref.cpp
  include/navref/
    core/ experiment/ io/ gnss/ estimation/ fusion/ math/
  src/
    core/ experiment/ io/ gnss/ estimation/ fusion/ math/
  configs/
  tests/
  docs/
  .github/workflows/
  CMakeLists.txt
  CMakePresets.json
```

`navref_estimation` is the generic whitened weighted-least-squares kernel. `navref_ins` holds native ECEF mechanization and the 15-state error model. `navref_fusion` holds the multi-constellation (`G+E+C`) single-epoch SPP, Huber-IRLS Doppler, sequential position/velocity, nonlinear TDCP displacement, 21-state Delayed-State TDCP-ESKF dynamic time-offset calibrator, loosely coupled GNSS/INS ESKF with two-stage yaw and mounting calibration, and offline manifold RTS smoother. `navref_io` also frames mixed NMEA/RTCM3 streams and decodes MT1005/1006 station coordinates plus MSM7 GPS/GLONASS/Galileo/BeiDou observations. `navref_experiment` holds configuration, manifests, `sensor-audit`, bounded-memory `clock-assess`, time calibration, the Schema v2 `solve` runner, and NAV-PVT interchange export of a solved trajectory. Quality classification against an independent reference remains later work ([Phase 2 INS design](phase2-ins-design.md)).

## Common data types

GnssTime, SatelliteId, SignalId, GnssObservation, GnssEpoch, ImuSample, BroadcastEphemeris, SatelliteState, NavState and NavSolution.

Observation types retain raw measurement units, validity, lock time, half-cycle status and available uncertainty information. Invalid observations are not encoded as zero. Vendor-specific identifiers are normalized in the I/O layer while source provenance remains available.

## Time, coordinates and units

- GPST: signed int64 nanoseconds since GPS epoch (1980-01-06); UTC only at external interfaces when needed.
- Global position and velocity: ECEF, m and m/s. ECEF is the preferred initial mechanization frame; local ENU/NED outputs are explicit conversions.
- Attitude: Hamilton SO(3), scalar-first serialization, right-multiplicative body perturbation. The 15D manifold primitives, native ECEF INS mechanization, loosely coupled ESKF, and manifold RTS smoother are implemented. See navigation conventions and mathematical reference Sections 1–2.
- Angular rate: rad/s; specific force: m/s^2.
- Clock bias and drift: m and m/s.
- Carrier phase: cycles; Doppler: Hz with explicitly documented sign. Model layer performs conversion.
- Ambiguity: cycles unless a combination explicitly specifies another unit.
- Sensor and antenna reference points, lever arms and frame transforms must be explicit.

## Model boundaries

GNSS observation prediction and Jacobians are deterministic functions of state, observation and model context. Noise models provide measurement covariance; quality control and robust weighting are separate. The estimator adapter assembles residuals, H and R with a documented sign convention and state layout.

INS modules:
- InsMechanization: nominal state propagation.
- InsErrorModel: linearized state transitions and process covariance consistent with the mechanization.
- ImuPreintegration: optional batch-estimator representation.

Share gravity, Earth rotation, frame transformations and calibration across these modules. Do not require identical interfaces for mechanization and preintegration.

## State organization

A 15-dimensional INS error state (position, velocity, attitude, gyro bias and accelerometer bias) is the initial baseline. Optional extension blocks may include lever arm, clock offset and scale factors. GNSS states include clocks, drift, inter-system biases and dynamic ambiguities as required by the chosen measurement model.

Use fixed-size Eigen matrices for constant-size blocks, dynamic matrices for full covariance and satellite-dependent observations. Preserve cross-covariances. A lightweight StateLayout/StateRegistry manages state identities, indices, augmentation, marginalization and reset events. An ambiguity identity must distinguish separate continuous tracking arcs.

## Estimation routes

1. Forward EKF/RTK followed by RTS smoothing (initial baseline).
2. Bidirectional filtering with mathematically consistent combination of shared information.
3. Batch/factor graph optimization with relinearization and optional IMU preintegration.

Routes share data and physical models, but need not share internal state layout. For RTS retain nominal filtered and predicted states, covariances, transition or cross-covariance, error-state reset mappings and state identity changes. Dynamic state dimensions and SO(3) require consistent tangent spaces and explicit state mapping. Ambiguity fixing decisions must be tracked; do not silently treat fixed integers as infallible.

## Reproducibility and outputs

Use YAML configuration and a simple CLI such as navref solve --config configs/experiment.yaml. Each run records effective configuration, Git revision and dirty status, software version, input hashes, logs, trajectory and quality indicators. Optional outputs include residuals, covariance and filter history.

Provide position, velocity, attitude, uncertainty, satellite count, residual statistics, ambiguity status, GNSS outage duration and relevant smoothing diagnostics. State the reference point, coordinate frame and output time basis. Independent validation is necessary before claiming ground-truth-grade accuracy.

## Development phases

0. Infrastructure: CMake, dependency pinning, common types, conventions, configuration, test framework.
1. Standalone GNSS: parsers, satellite states, SPP, Doppler velocity.
2. INS and loose coupling: time alignment, mechanization, initialization, ESKF.
3. Tight coupling: pseudorange and Doppler.
4. RTK: base data, carrier-phase modeling, ambiguity management and fixing.
5. Offline smoothing: RTS, bidirectional filtering and reference trajectory.
6. Factor graph: preintegration, GNSS factors, batch estimation and comparison.
7. Independent reference validation and quality classification.

Phase 1 includes the following ordered workstreams after the broadcast observation model:

- 1.5.2a: IONEX GIM and baseline atmosphere.
- 1.5.2b: Bias-aware dual-frequency ionosphere preprocessing and estimation.
- 1.5.3a: Native SP3/CLK readers and interpolation.
- 1.5.3b: Bias-SINEX OSB/DCB ingestion and clock/bias datum compatibility.
- 1.5.3c1: Shared light-time and observation equations, native precise state/reference adaptation.
- 1.5.3c2: Session-locked product mode and frozen local epoch contexts.
- 1.6a: WLS SPP.
- 1.6b: GPS code stochastic model and full covariance whitening.
- 1.7a–c: Doppler velocity, Doppler noise, and sequential single-epoch position and velocity.
- 1.8a: NAV-PVT, NAV2-PVT, ESF, NAV-ATT, and NAV-STATUS decoding.
- 1.8b1–1.8b2b2: Native GNSS/IMU timing audit (`sensor-audit`), bounded-memory long-duration clock assessment (`clock-assess`), multi-clock system identification, and RAW thermal clock characterization.
- 1.8c: Explicit `ReceptionTimeConvention::{PhysicalGpst, ReceiverLocalTag}` outer fixed-point refinement ($t_{\mathrm{phys}} = t_{\mathrm{rcv}} - b_{\mathrm{rcv}}/c$) for SPP and position-velocity.
- 1.8d–1.8e: Galileo (I/NAV, F/NAV, BGD) and BeiDou (D1/D2 MEO/IGSO/GEO, TGD1) broadcast ephemerides and 4/5/6-state multi-constellation (`G+E+C`) SPP/Doppler.
- 1.9a: Optional continuous Huber-IRLS Doppler weighting and multi-constellation (`G+E+C`) nonlinear TDCP displacement (`solve_tdcp_displacement`).
- 1.9b: `ChronosClockTracker` two-state bias-drift KF with optional linear thermal feedforward, `BiasOnly` reset, multi-anchor averaging, and explicit `ClockSyncStatus`.
- 1.9c: 21-state Delayed-State (Stochastic-Cloning) TDCP-ESKF dynamic time-offset calibrator (`calibrate_tdcp_time_offset`) with everywhere-$C^\infty$ Student-t / Smooth Pseudo-Huber profile likelihood and 5 s block-bootstrap.

Phase 0, Phase 1, Phase 2.0–2.3, and the Schema v2 solve runner are in the tree. Independent cross-day validation exists for the time-offset calibrator on two real ZED-F9K dynamic road tests (Dec 15 and Dec 18, 2026; [Issue #30](https://github.com/shenqislx/NavRef/issues/30)). Remaining Phase 1 hygiene items (ANTEX) and Phase 3–7 work are tracked in [Phase 2 INS design](phase2-ins-design.md). The Dec 18 ablation and outage suite is in [Dec 18 benchmark suite](dec18-benchmark.md).

Phase 1.5.3a implements native orbit/clock input and interpolation; 1.5.3b adds GPS Bias-SINEX and code bias resolution against an explicitly bound IF clock datum. Phase 1.5.3c1 shares the physical geometry/observation equations between the existing broadcast API and a native precise adapter; it requires explicit compatible frame, orbit reference, clock datum and periodic relativity convention. CoM-to-signal-APC offset and offset rate are supplied by an external calibrated antenna/attitude evaluator; no ANTEX reader or satellite attitude model is implemented yet. Phase 1.5.3c2 adds an owning per-receiver epoch product selector, frozen local model plans, partial observation coverage checks and same-mode outage/continuity diagnostics. This is a model-layer selector, not an estimator or experiment/CLI adapter. Provide exactly two user-facing product modes: Broadcast (LNAV-first with CNAV TGD/ISC metadata) and Precise Orbit & Clock (SP3 + CLK + compatible OSB/DCB). Choose one mode and compatible datum before estimator initialization and keep it for the entire processing session. Missing coverage excludes affected rows; no epoch plan is produced only if no usable rows remain. A later epoch may resume only the same mode. A different mode requires a separate estimator session. Do not substitute or mix incompatible products. See GNSS conventions and experiment protocol.

Validation and regression tests are required throughout the phases, not only at the end.

## Next design decisions

The [offline data pipeline](data-pipeline.md), [coordinate and attitude conventions](navigation-conventions.md), [GNSS observation and signal conventions](gnss-conventions.md), [estimator interfaces and state management](estimator-state-management.md), and [configuration and experiment protocol](experiment-protocol.md) are accepted. The [naming and coding conventions](coding-conventions.md) are also accepted. Phase 0 infrastructure includes common data types, mathematical primitives, and experiment preparation. Library single-epoch GPS code and Doppler solvers exist. Experiment integration, trajectory files, and navigation-filter execution remain ahead.

Phase 1.6 introduces navref_estimation (generic whitened SVD WLS) and navref_fusion (GPS four-state code-only SPP adapter). The SPP adapter consumes the locked epoch product selector, checks code coverage and rank, freezes initial weights/row set and recomputes path terms during local iterations, with optional total code-path gradient. Caller supplies initial antenna/clock state and explicit corrections/noise; solution covariance is conditional on the supplied noise and local model. Automatic initialization, experiment integration, and trajectory output remain ahead. Doppler velocity is Phase 1.7.

Phase 1.6 review: independent deterministic path and initial noise callbacks; optional total ECEF code-path gradient, otherwise flagged frozen-path approximation. Default selects first eligible code per satellite (caller orders calibrated preferred signals); independent multicode requires explicit opt-in. The accepted rows and weights remain fixed. Strict local context is refreshed only for same-source precise products with screened CLK continuity, unchanged bias interval and overlapping orbit polynomials agreeing at both query epochs (0.01 m, 0.0001 m/s). Broadcast record, BIA interval and source changes remain rejected. Covariance factor and singular spectrum diagnostics are retained; dense covariance must be numerically positive definite. Check convergence after the last permitted update. Product selection history is not estimator acceptance history.

The independent synthetic Precise SPP reference uses static native APC positions, constant CLK bias, nonzero OSB and position-dependent path corrections. A separate light-time fixed-point computation generates measurements; finite-difference Jacobians verify covariance. This synthetic geometry is not a realistic orbital or multipath simulation. Line search permits roundoff-level objective ties only if the candidate's full WLS increment independently meets both convergence thresholds.

Phase 1.6b adds GPS code stochastic modeling with diagnostic correction provenance and filtered GF-code covariance propagation, calibrated receiver code biases, separate atmospheric mappings, covariance spectral gates, exact block whitening and bounded outer reweighting. See mathematical reference v0.33.

Phase 1.6b review: the four-state clock reference is an exact code; non-reference code requires a valid receiver calibration. Default one code per satellite per band. Filtered same-epoch code-derived ionosphere is supported with bound KF sensitivity metadata; unknown provenance is permitted under a reported independent approximation. Unbound direct estimates and jointly estimated ionosphere remain unsupported. R includes receiver calibration residual correlation across satellites of the same signal, uses normalized spectral gates and exact structural blocks, and is frozen per inner solve. Outer re-screening may change the row set and weights, without reselection of session products or history mutation. See the mathematical reference and data pipeline for the precise contract.

Phase 1.7a adds fixed-position GPS Doppler WLS for ECEF antenna velocity and common receiver clock drift. It uses the existing range-rate model, one usable signal per satellite, explicit path rates and independent absolute range-rate sigmas. The plan API consumes an immutable Doppler-enabled selection without mutating the selector. The standalone epoch entry point consumes one epoch on its own stream. Sequential position-then-velocity orchestration is Phase 1.7c. No automatic path-rate calibration or real-data validation.

Phase 1.7b adds bounded independent Doppler weighting with one common receiver clock drift and one signal per satellite. EpochProductContext names selected, locked epoch products. Position and velocity APIs use overloads rather than correlated/modeled suffixes. SPP retains its correlated GF code covariance. Sequential single-epoch position and velocity is Phase 1.7c. See mathematical reference v0.35 for this noise model and v0.36 for the sequential epoch.

Phase 1.7c introduces solve_position_velocity_epoch: one selector advancement, projected code/Doppler contexts, SPP then Doppler at converged position. Return separate four-state covariances without position-to-velocity uncertainty propagation. Partial results remain available. See mathematical reference v0.36.

Phase 1.8a adds shared NAV-PVT/NAV2-PVT decoding to navref_io, reusing UbxReader, UbxPayloadView and Atlas. Primary and secondary stream identity, native-time range and UTC calendar checks, correction-age codes and receiver fix/accuracy metadata are retained. Explicit WGS84 ECEF conversion is available for usable 3D baseline results; no estimator coupling, week inference or dataset alignment yet.

Phase 1.8a ESF and auxiliary NAV decoders also reside in navref_io. ESF uses typed variant payloads and source provenance; native sensor data, mounting alignment, compensated vehicle dynamics and fusion diagnostics remain distinct. No inference of synchronized body-frame IMU input from raw messages.

NavigationGroup records priority-message association independently of ClockDomain; equal unresolved iTOW does not establish association. ESF native clock labels scope provider/raw/receiver-local ticks without assigning scale or calibration. Sensor type compatibility and mounting-angle range/status checks remain decoder diagnostics, not estimator acceptance.

UBX message definitions and payload decoders are consolidated in ubx_protocol.hpp/.cpp; UbxReader and UbxPayloadView remain independent transport and byte-access layers. No change to decoder behavior.

Phase 1.8b1 adds `navref sensor-audit`. It writes native GNSS and IMU timing diagnostics for one UBX log (schema 2/3/4) and does not infer an absolute clock mapping. See [sensor timing assessment](sensor-timing-assessment.md).

Phase 1.8b2a–1.8b2b2 adds `navref clock-assess` for bounded-memory long-duration clock diagnostics, per-axis MEAS sequence continuity, multi-clock system identification ([multi-clock identification](multi-clock-identification.md)), and thermal RAW oscillator rate characterization ([direct timebase assessment](direct-timebase-assessment.md)).

Phase 1.8c adds explicit `ReceptionTimeConvention::{PhysicalGpst, ReceiverLocalTag}` to SPP and position-velocity so receiver-local measurement tags (`rcvTow`) are iteratively refined to physical reception GPST ($t_{\mathrm{phys}} = t_{\mathrm{rcv}} - b_{\mathrm{rcv}}/c$) without mutating immutable epoch history.

Phase 1.8d–1.8e extends `read_rinex_nav`, `Oracle`, and `solve_pseudorange_position_epoch` / `solve_doppler_velocity_epoch` to Galileo (I/NAV, F/NAV, BGD) and BeiDou (D1/D2 MEO/IGSO/GEO, CGCS2000 constants, BDT-to-GPST conversion, TGD1), generalizing SPP across all non-empty subsets of `{GPS, Galileo, BeiDou}` (4/5/6 states with explicit ISBs and constellation-subset clock datums).

Phase 1.9a adds opt-in continuous Huber-IRLS weighting (`RobustWeightingPolicy`) to Doppler velocity and implements multi-constellation (`G+E+C`) nonlinear TDCP displacement (`solve_tdcp_displacement`) with lock-time/arc/ephemeris/slip QC, clock-reset absorption, and Huber-IRLS outlier suppression.

Phase 1.9b adds `ChronosClockTracker` to `navref_core`: a two-state bias-drift Kalman tracker with integrated-Wiener process noise, optional linear thermal feedforward, `BiasOnly` reset, multi-anchor averaging, Joseph-form updates, and explicit `ClockSyncStatus::{Unresolved, RelativeRateTracked, PhysicalOffsetCalibrated}`.

Phase 1.9c adds `calibrate_tdcp_time_offset` to `navref_fusion`: a 21-state Delayed-State (Stochastic-Cloning) TDCP-ESKF dynamic time-offset calibrator in local NED using everywhere-$C^\infty$ Student-t and Smooth Pseudo-Huber profile log-likelihood, 5 s stationary block-bootstrap, dynamic excitation/curvature identifiability gates, and conservative `PhysicalOffsetCalibration` handoff to `ChronosClockTracker`. Cross-day validation on Dec 15 and Dec 18 road tests satisfies the entry gate for Phase 2 ([Phase 2 INS design](phase2-ins-design.md)).

Phase 4.1 adds `RtcmReader` and MSM7 decoding in `navref_io`. Mixed NMEA/RTCM3 base files are framed with CRC-24Q, MT1005/1006 supply the station ARP, and 1077/1087/1097/1127 observations are normalized to `GnssEpoch`. Phase 4.2 adds same-time epoch merging, nearest-epoch matching and rover-minus-base / target-minus-reference differencing in `navref_gnss`. Phase 4.3 adds a GNSS-only float RTK epoch solver in `navref_fusion`. Integer ambiguity resolution remains later Phase 4 work.
