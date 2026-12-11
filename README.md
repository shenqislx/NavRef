# NavRef

**An offline GNSS/INS fusion and smoothing engine for high-precision reference navigation.**

NavRef aims to generate ground-truth-grade reference trajectories from native GNSS and inertial measurements recorded by the u-blox ZED-F9K module, using off-receiver tightly coupled sensor fusion, carrier-phase positioning, and offline smoothing.

The project is entering Phase 1 (standalone GNSS). Navigation algorithms are not implemented yet. Reference trajectory accuracy must be validated against an independent reference system before the results can be treated as ground truth.

## Programming language and tooling

- Core algorithms: C++17 and Eigen.
- Analysis tools and scripts: Python.
- Build: CMake and CMakePresets. Pin dependency versions through FetchContent to ensure consistent dependencies on WSL and macOS. Common dependencies include Eigen, fmt, CLI11, yaml-cpp, and GoogleTest.
- Math:
  - Eigen 3.4: use fixed-size matrices for the 15–21 dimensional INS error-state blocks and dynamic matrices for blocks whose size varies with satellite count or ambiguity states.
  - Attitude representation and error: in-house SO(3) primitives using Eigen Hamilton quaternions.
  - Integer ambiguity resolution: refer to the mLAMBDA implementation in RTKLIB.
  - Ceres Solver or GTSAM: candidates for batch smoothing and factor graph optimization.
- Python: NumPy, SciPy, and Matplotlib for validation, visualization, and comparison against reference solutions.
- CI: GitHub Actions. Target Ubuntu 24.04 and macOS 15 (Apple Silicon; macOS 14 hosted runners retired) for compilation and testing.

## Build and smoke tests

Requirements: CMake 3.24+, Ninja, Git, a C++17 compiler, and network access to fetch dependencies on the first configure. Use GCC/Clang on WSL or Apple Clang on macOS. The presets are shared across both platforms.

```bash
cmake --preset debug
cmake --build --preset debug
ctest --preset debug
./build/debug/navref --version
```

Use the `release` preset for optimized builds. The CLI exposes help, version, validate, inspect and prepare. No navigation solver is implemented yet. Dependencies are selected by fixed release tags or commit SHAs; verify license obligations before distribution.

## Implemented foundations

- Exact GPST integer-nanosecond time and full GPS week/TOW conversion.
- Chronos affine clock mapping primitive (calibrated segment only).
- Satellite/signal identities, a partial nominal-frequency catalog, and GNSS/IMU observation types.
- Atlas WGS84 geodetic/ECEF and fixed local ENU/NED coordinate transformations.
- SO(3) exponential/logarithm, right Jacobian and 15D INS state manifold operations.
- Numerical Jacobian and covariance inspection utilities, with no automatic covariance repair.
- Unit tests for the foundational data types, coordinate transformations, manifold operations and numerical diagnostics.

- Strict initial YAML configuration, SHA-256 input identities, structured logs and preparation manifests.

- UBX binary framing, checksum validation, source offsets and safe little-endian payload field access.

- RXM-RAWX v1 decoding to GNSS epochs, including multi-GNSS signal identities, receiver-local time and tracking metadata.

- RINEX 3.04/3.05 and 4.00–4.02 GPS LNAV navigation parser with source-line provenance and mixed-record skipping.
- GPS CNAV/CNV2 navigation records in RINEX 4.00–4.02, including optional TGD/ISC, modern orbit rates, health/URA and prediction-time metadata.

- Oracle GPS LNAV/CNAV/CNV2 broadcast position, analytic ECEF velocity, common clock and drift, plus a satellite-level LNAV-first selection, optional CNAV orbit fallback and independent L5 signal bias/health metadata.

- GPS L1 C/A and L5 I/Q geometric light-time solver and undifferenced code/phase/Doppler prediction, explicit atmospheric inputs, per-observable statuses and local Jacobians.

- IONEX 1.0 global single-layer TEC/RMS parser, multi-file GIM interpolation and L1 slant delay, local look angles and a baseline meteorology-driven neutral-atmosphere delay.

- GPS L1/L5 geometry-free pairing, metadata-based tracking arcs, and a causal slant ionosphere delay/rate/phase-offset filter with external GIM or fully calibrated code anchoring, lock-time growth checks, gap-aware prediction and arc recovery, innovation gating and explicit calibration identity.

- GPS SP3-c/d position-mode and RINEX CLK ingestion, compatible multi-file orbit/clock series, rotated eleven-node orbit interpolation with analytic ECEF derivatives, independent clock bias/drift availability and discontinuity checks.

- GPS satellite Bias-SINEX 1.00 code/phase record ingestion, datum-bound satellite OSB and DSB-to-IF-clock code bias resolution with validity and consistency checks.

No joint multi-satellite receiver DCB estimator, receiver-time calibration, INS propagation or navigation solver is implemented yet. Planned offline ionosphere support includes final IONEX GIM, bias-aware dual-frequency code/phase estimation and GIM-constrained estimation/smoothing; broadcast Klobuchar is a comparison or explicit fallback. Native precise orbit/clock and GPS Bias-SINEX code bias support are implemented; complete observation-model integration, antenna/relativity adaptation and session-level product locking remain planned. RAWX support is protocol-based and has not yet been validated with actual F9K logs.

## Prepare an experiment

Copy `configs/spp.example.yaml`, set paths to existing rover UBX and navigation RINEX files, then run:

```bash
./build/debug/navref validate --config configs/spp.example.yaml
./build/debug/navref inspect --config configs/spp.example.yaml
./build/debug/navref prepare --config configs/spp.example.yaml
```

The example paths are placeholders. Prepare creates a new output directory with `config.yaml`, `manifest.json` and `run.log`; existing directories are rejected. Status `prepared` means metadata only, not a completed navigation experiment. Input formats are not decoded. See [experiment protocol](docs/experiment-protocol.md) for implemented limitations.

## Data flow

```text
UBX (GNSS + IMU) + RINEX navigation (ephemerides)
    |
Parsing, time synchronization, and observation quality control
    |
INS mechanization (EKF prediction)
GNSS observations (EKF measurement update)
    |
Forward estimation and ambiguity fixing (when applicable)
    |
Offline post-processing and backward smoothing
    |
Reference trajectory, quality metrics, and analysis
```

For differential positioning and RTK, base-station observations or suitable correction data are additional inputs. Factor graph optimization is an alternative offline estimation route, rather than a mandatory stage following backward smoothing.

## Rules

- Use a unified internal time representation: GPST as signed 64-bit integer nanoseconds since the GPS epoch (1980-01-06). Convert to UTC only at external interfaces where required.
- Implement observation models as pure functions: take the states, observations, and required model context as inputs, and return residuals, Jacobians (H), and observation noise covariance (R). This facilitates unit testing and algorithm replacement.
- Standardize estimator inputs and outputs across EKF, smoothers, and factor graphs to enable A/B testing, while allowing their internal state representations to differ.
- Drive experiments through configuration files. Attach the effective configuration and Git revision to each run's output to ensure reproducibility.
- Exclude large datasets and generated results from Git. Only small, explicitly approved data snippets (a few MB) may be committed.
- Disable `-march=native` by default to maintain portability.
- Report solution quality and uncertainty alongside reference trajectories.

## TODO

- [ ] Phase 1.5.3: SP3 + CLK + compatible OSB/DCB precision products or LNAV/CNAV broadcast products, locked per processing session (see [GNSS conventions](docs/gnss-conventions.md)).

- [ ] UBX and RINEX navigation parsers; single-point positioning (SPP), compared against UBX-NAV-PVT as an initial sanity check.
- [ ] Doppler-based velocity estimation.
- [ ] GNSS/IMU time synchronization and INS mechanization; loosely coupled integration to validate the inertial processing chain.
- [ ] Tightly coupled GNSS/INS integration.
- [ ] Differential GNSS and RTK, including carrier-phase ambiguity resolution.
- [ ] Forward-backward smoothing and reference trajectory generation.
- [ ] Batch estimation / factor graph optimization.
- [ ] Independent accuracy and uncertainty validation.

## Design documentation

- [Software architecture](docs/architecture.md)
- [Data pipeline and time synchronization](docs/data-pipeline.md)
- [Navigation conventions](docs/navigation-conventions.md)
- [GNSS observation conventions](docs/gnss-conventions.md)
- [Estimator interfaces and state management](docs/estimator-state-management.md)
- [Configuration and experiment protocol](docs/experiment-protocol.md)
- [Naming convention and coding style](docs/coding-conventions.md)
- [Mathematical reference and derivations](docs/mathematical-reference.md)

Design documents distinguish accepted conventions from proposals. The mathematical reference is maintained alongside algorithm implementations.

## License

NavRef is licensed under the [BSD 3-Clause License](LICENSE).

Third-party libraries and incorporated source code remain subject to their respective licenses. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for details.

Phase 1.5.3c1 adds shared GPS light-time and observation equations with a precise SP3/CLK/BIA adapter, explicit clock/relativity convention and caller-supplied signal-specific antenna offset/rate. The original broadcast API remains available. Automatic ANTEX/attitude calibration, session-level product locking, WLS SPP and trajectory output are not implemented by this workstream.

The c1 review revision separates orbit-only light-time iteration from final CLK/BIA evaluation, supports exact local SP3 node locks, and binds common observation contexts. Precise aggregate path corrections require explicit availability; broadcast reference APC is distinguished from signal-specific APC. Receiver clock bias/drift are independently gated. Session-level product locking remains c2.

Phase 1.5.3c2 adds library-level session-locked Broadcast or Precise product mode, per-link and per-observation availability checks and locked local relinearization. Missing coverage excludes only affected rows; no plan is returned when none remain. Later epochs resume only the same mode. It reports exclusions, product coverage and continuity/reset notifications; no cross-mode substitution, SPP solver, automatic ANTEX/attitude model or new CLI/YAML product configuration yet.

Phase 1.6 adds a library-level GPS code WLS SPP solver with an explicit approximate antenna/clock seed, session-locked products, independently supplied path terms and diagonal code uncertainty, SVD rank/condition checks, frozen local contexts and conditional covariance. No CLI, automatic cold start, robust outlier rejection, Doppler velocity or real-data trajectory validation yet.

Phase 1.6 review: independent deterministic path and initial noise callbacks; optional total ECEF code-path gradient, otherwise flagged frozen-path approximation. Default selects first eligible code per satellite (caller orders calibrated preferred signals); independent multicode requires explicit opt-in. The accepted rows and weights remain fixed. Strict local context is refreshed only for same-source precise products with screened CLK continuity, unchanged bias interval and overlapping orbit polynomials agreeing at both query epochs (0.01 m, 0.0001 m/s). Broadcast record, BIA interval and source changes remain rejected. Covariance factor and singular spectrum diagnostics are retained; dense covariance must be numerically positive definite. Check convergence after the last permitted update. Product selection history is not estimator acceptance history.

The independent synthetic Precise SPP reference uses static native APC positions, constant CLK bias, nonzero OSB and position-dependent path corrections. A separate light-time fixed-point computation generates measurements; finite-difference Jacobians verify covariance. This synthetic geometry is not a realistic orbital or multipath simulation. Line search permits roundoff-level objective ties only if the candidate's full WLS increment independently meets both convergence thresholds.

Phase 1.6b adds GPS code stochastic modeling with diagnostic correction provenance and filtered GF-code covariance propagation, calibrated receiver code biases, separate atmospheric mappings, covariance spectral gates, exact block whitening and bounded outer reweighting. See mathematical reference v0.33.

Phase 1.6b review: the four-state clock reference is an exact code; non-reference code requires a valid receiver calibration. Default one code per satellite per band. Filtered same-epoch code-derived ionosphere is supported with bound KF sensitivity metadata; unknown provenance is permitted under a reported independent approximation. Unbound direct estimates and jointly estimated ionosphere remain unsupported. R includes receiver calibration residual correlation across satellites of the same signal, uses normalized spectral gates and exact structural blocks, and is frozen per inner solve. Outer re-screening may change the row set and weights, without reselection of session products or history mutation. See the mathematical reference and data pipeline for the precise contract.

Phase 1.7a adds library-level fixed-position GPS Doppler velocity and receiver clock-drift WLS for Broadcast and Precise products, with conditional covariance, product/row exclusions and explicit path rates. One signal per satellite; caller-supplied independent sigma or raw Doppler sigma conversion. Joint SPP/Doppler epoch orchestration and NAV-PVT validation remain pending.

Phase 1.7b adds bounded independent GPS Doppler rate-domain noise and a CP/GF rate adapter. Pseudorange and Doppler entry points use overloads, with EpochProductContext naming selected epoch products. SPP retains its existing GF covariance model. No F9K calibration or joint P/V orchestration yet.

Phase 1.7c adds sequential single-epoch GPS position and velocity with one product selection. Existing four-state solvers return separate covariances; Doppler uses the converged SPP position and its covariance remains conditional on fixed position. No P/V covariance propagation or inter-epoch state estimation. Real-data evaluation remains pending.

Phase 1.8a adds primary UBX-NAV-PVT and secondary UBX-NAV2-PVT decoding (F9 LAP 1.50 layout), distinct navigation-source identities, native time/quality retention with range and calendar checks, correction-age codes and explicit WGS84 LLH/NED-to-ECEF conversion for usable 3D receiver baseline samples. No inferred GPS week, reference-point alignment or ground-truth claim; actual F9K data validation and epoch association remain pending.

Phase 1.8a additionally decodes all six F9 LAP 1.50 ESF IDs and primary NAV-ATT/NAV-STATUS. Raw sensor words and native timestamps are preserved; known sensor types are scaled, compensated INS dynamics remain distinct from raw IMU input, and captured RESETALG does not execute a reset. RAWX v1 remains supported. No time synchronization or mechanization yet.

Phase 1.8a review: enforce unique nonzero MEAS types, expose named sensor types and RAW/MEAS compatibility, separate navigation priority group from the common unresolved iTOW domain, preserve native sensor/provider and receiver-local tick identities, and gate alignment angles by range/status/errors. Mixed wire-log and independent axis tests cover all decoded message families.

UBX message payload decoding uses one public header (`navref/io/ubx_protocol.hpp`) and one implementation (`src/io/ubx_protocol.cpp`), shared by RAWX, NAV and ESF. Reader and payload byte access remain independent.

Phase 1.8b1: `navref sensor-audit --input recording.ubx --output-dir audit` inspects native GNSS/IMU timing before PVT comparison. See [sensor timing assessment](docs/sensor-timing-assessment.md). No inferred absolute synchronization.

Sensor audit review: schema 2 includes candidate clock segments, native tag groups, RAW/MEAS association evidence, file-order 10/60 s windows, interval histograms, navigation reference CSVs and audit_summary.json. Optional --capture-config JSON records user-attested capture settings. Exit status reflects diagnostic coverage, never synchronization.
