# NavRef

**An offline GNSS/INS fusion and smoothing engine for high-precision reference navigation.**

NavRef aims to generate ground-truth-grade reference trajectories from native GNSS and inertial measurements recorded by the u-blox ZED-F9K module, using off-receiver sensor fusion, carrier-phase positioning, and offline smoothing.

Phase 0, Phase 1, and Phase 2 through the Schema v2 `navref solve` runner and the Dec 18 NAV-PVT benchmark suite are implemented. Independent accuracy validation remains Phase 7. The suite is defined in [Dec 18 benchmark suite](docs/dec18-benchmark.md). The libraries decode mixed UBX/NMEA, mixed NMEA/RTCM3 MSM7 base observations, and multi-constellation RINEX/IONEX/SP3/CLK/Bias-SINEX inputs, solve multi-constellation (`GPS + Galileo + BeiDou`) code SPP, Huber-IRLS Doppler velocity, and nonlinear Time-Differenced Carrier Phase (TDCP) displacement, track IMU-to-GNSS relative clock rate via `ChronosClockTracker`, and calibrate physical IMU-to-GNSS time offset via a 21-state Delayed-State TDCP-ESKF (`calibrate_tdcp_time_offset`). Native ECEF strapdown mechanization, a loosely coupled GNSS/INS ESKF with two-stage yaw alignment and body-to-vehicle mounting calibration, and a fixed-interval manifold RTS smoother are available as library entry points and through `navref solve`. Experiment CLI commands prepare runs, run native timing audits (`sensor-audit`), execute bounded-memory long-duration clock diagnostics (`clock-assess`), calibrate time (`calibrate-time`), and execute a configured solve. Tight coupling and ambiguity resolution remain later work. Reference trajectory accuracy must be validated against an independent reference system before a result can be treated as ground truth.

## Programming language and tooling

- Core algorithms: C++17 and Eigen.
- Analysis tools and scripts: Python.
- Build: CMake and CMakePresets. Pin dependency versions through FetchContent to ensure consistent dependencies on WSL and macOS. Common dependencies include Eigen, fmt, CLI11, yaml-cpp, nlohmann/json, and GoogleTest.
- Math:
  - Eigen 3.4: use fixed-size matrices for the 15–21 dimensional INS error-state blocks and dynamic matrices for blocks whose size varies with satellite count or ambiguity states.
  - Attitude representation and error: in-house SO(3) primitives using Eigen Hamilton quaternions. Native ECEF INS mechanization, the loosely coupled ESKF, the manifold RTS smoother, the Schema v2 `navref solve` runner, and the Dec 18 benchmark suite are implemented.
  - Integer ambiguity resolution: refer to the mLAMBDA implementation in RTKLIB. It is not implemented in this tree.
  - Ceres Solver or GTSAM: candidates for batch smoothing and factor graph optimization.
- Python: NumPy, SciPy, and Matplotlib for validation, visualization, and comparison against reference solutions.
- CI: GitHub Actions on Ubuntu 24.04 and macOS 15 (Apple Silicon) for compilation and testing. The project version is 0.1.0.

## Build and smoke tests

Requirements: CMake 3.24+, Ninja, Git, a C++17 compiler, and network access to fetch dependencies on the first configure. Use GCC/Clang on WSL or Apple Clang on macOS. The presets are shared across both platforms.

```bash
cmake --preset debug
cmake --build --preset debug
ctest --preset debug
./build/debug/navref --version
```

Use the `release` preset for optimized builds. Dependencies are selected by fixed release tags or commit SHAs; verify license obligations before distribution.

Static libraries:

| Target | Role |
| --- | --- |
| `navref_core` | Time, identities, `ChronosClockMapper`, `ChronosClockTracker`, Atlas, SO(3), 15D manifold, numerical checks |
| `navref_io` | UBX/NMEA framing and payload decoders, mixed NMEA/RTCM3 MSM7 base-station decoding, RINEX 3.04/3.05/4.00–4.02 (`G+E+C`) navigation, IONEX, SP3/CLK, Bias-SINEX |
| `navref_gnss` | Multi-constellation (`G+E+C`) broadcast oracle, geometry, atmosphere, precise products, epoch selection, code and Doppler noise |
| `navref_estimation` | Generic whitened SVD weighted least squares |
| `navref_ins` | WGS-84 J2 ECEF gravity/gradient, IMU increment assembly, two-sample coning/sculling ECEF strapdown mechanization, and 15-state Van Loan / fast error-state propagation |
| `navref_fusion` | Multi-constellation (`G+E+C`) code SPP, Huber-IRLS Doppler velocity, sequential position/velocity, nonlinear TDCP displacement, 21-state Delayed-State TDCP-ESKF time-offset calibrator, loosely coupled GNSS/INS ESKF, and offline manifold RTS smoother |
| `navref_experiment` | YAML configuration, manifests, logs, `sensor-audit`, and bounded-memory `clock-assess` |

## Command line

`navref` exposes help, version, `validate`, `inspect`, `prepare`, `sensor-audit`, `clock-assess`, `calibrate-time`, `solve`, and `export-nav-pvt`.

- `validate` checks the schema and that configured inputs exist and are readable. `inspect` reports role, size, and SHA-256. `prepare` creates a new output directory with `config.yaml`, `manifest.json`, and `run.log`. Status `prepared` means metadata only. These three commands leave the file bytes undecoded and do not call the solvers.
- `sensor-audit` decodes one mixed UBX/NMEA recording into native GNSS and IMU timing diagnostics (including `NAV-CLOCK`, `NMEA` RMC/GGA, and receiver configuration exports). See [sensor timing assessment](docs/sensor-timing-assessment.md).
- `clock-assess` runs bounded-memory long-duration clock diagnostics (e.g., 24 h multi-GB logs), exporting native counter segments, per-axis MEAS sequence stats, file-order rate windows, frozen-training/held-out uptime fits, and optional timebase CSVs without asserting absolute sensor synchronization.
- `calibrate-time` executes the end-to-end Phase 1.8 (`G+E+C` `ReceiverLocalTag` SPP + Huber-IRLS TDCP) + Phase 1.9b (`ChronosClockTracker`) + Phase 1.9c (21-state Delayed-State TDCP-ESKF) dynamic physical time-offset calibration from a UBX log and RINEX navigation file, supporting both wire-order (`--anchor-mode wire`) and `ESF-MEAS.calibTtag`/`NAV-STATUS.msss` latency-de-embedded (`--anchor-mode calib-tag`) anchor modes and exporting `time_calibration_summary.json` plus profile/residual/anchor CSVs.
- `solve` executes a Schema v2 configured pipeline: broadcast SPP/Doppler/TDCP, optional loosely coupled ESKF, optional RTS smoothing, trajectory/quality export, and an optional NAV-PVT engineering comparison. Precise product mode is rejected until a later schema wires SP3/CLK/Bias-SINEX into the experiment runner.
- `export-nav-pvt` converts a Schema v2 `trajectory.csv` into checksum-valid UBX-NAV-PVT frames. Optional `--quality` fills `numSV`. The file is an interchange encoding of the NavRef trajectory so existing NAV-PVT readers can consume it as a reference. It is not a receiver solution and not independently certified ground truth.

Library entry points `solve_pseudorange_position_epoch`, `solve_doppler_velocity_epoch`, `solve_position_velocity_epoch`, `solve_tdcp_displacement`, `ChronosClockTracker`, and `calibrate_tdcp_time_offset` are covered by unit tests and validated offline on real F9K road tests (see [Issue #30](https://github.com/shenqislx/NavRef/issues/30)).

## Implemented through Phase 1.9c

- **Core & math**: Exact GPST integer-nanosecond time, full GPS week/TOW conversion, `ChronosClockMapper` affine segment, `ChronosClockTracker` two-state bias-drift KF with optional linear thermal feedforward, `BiasOnly` clock reset, multi-anchor averaging, and explicit `ClockSyncStatus` (`Unresolved`, `RelativeRateTracked`, `PhysicalOffsetCalibrated`). Atlas WGS84 geodetic/ECEF and local ENU/NED transforms, SO(3) `Exp`/`Log`/`J_r`, 15D `NavState` manifold operations, and numerical Jacobian/covariance diagnostics.
- **I/O decoders**: Mixed UBX/NMEA framing, checksum validation, source offsets, safe little-endian payload views, `RXM-RAWX` v1, `NAV-PVT` / `NAV2-PVT`, `NAV-ATT`, `NAV-STATUS`, `NAV-CLOCK`, `NAV/NAV2-TIMEGPS`, `MON-VER`, `ACK-ACK/NAK`, `CFG-VALGET`, all six F9 LAP 1.50 ESF messages, and NMEA RMC/GGA semantic decoders. RINEX 3.04/3.05 and 4.00–4.02 broadcast navigation for GPS (LNAV/CNAV/CNV2), Galileo (I/NAV & F/NAV), and BeiDou (D1/D2 MEO/IGSO/GEO). IONEX 1.0, SP3-c/d, RINEX CLK, and Bias-SINEX 1.00 readers.
- **GNSS models & products**: Multi-constellation (`G+E+C`) broadcast `Oracle` with analytic ECEF velocity, clock/drift, constellation-specific constants and biases (`TGD`/`ISC`/`BGD`/`TGD1`). Undifferenced code, phase, and Doppler prediction with explicit atmospheric inputs and local Jacobians. IONEX GIM interpolation, GPS Klobuchar, Saastamoinen troposphere path assembly, causal GPS L1/L5 geometry-free ionosphere filter, GPS precise orbit/clock/OSB/DCB adapter (without automatic ANTEX/attitude/PCV/wind-up), and session-locked `EpochProductSelector`.
- **GNSS estimators & time calibration**:
  - Multi-constellation (`G+E+C`) 4/5/6-state code WLS SPP with correlated stochastic weighting, per-constellation ISBs, optional Huber-IRLS / RAIM-FDE / PDOP quality gates, and explicit `ReceptionTimeConvention::{PhysicalGpst, ReceiverLocalTag}` fixed-point physical GPST refinement ($t_{\mathrm{phys}} = t_{\mathrm{rcv}} - b_{\mathrm{rcv}}/c$).
  - Multi-constellation Doppler velocity WLS with optional continuous Huber-IRLS weighting and sequential single-epoch position-then-velocity orchestration.
  - Multi-constellation nonlinear TDCP displacement solver (`solve_tdcp_displacement`) with lock-time/arc/ephemeris/slip QC, clock-reset immunity, and Huber-IRLS slip suppression.
  - 21-state Delayed-State (Stochastic-Cloning) TDCP-ESKF dynamic time-offset calibrator (`calibrate_tdcp_time_offset`) with everywhere-$C^\infty$ Student-t and Smooth Pseudo-Huber profile likelihood, 5 s stationary block-bootstrap, excitation/curvature identifiability gates, and conservative `PhysicalOffsetCalibration` handoff to `ChronosClockTracker`. Validated across two independent real ZED-F9K dynamic road tests (Dec 15 and Dec 18, 2026; see [Issue #30](https://github.com/shenqislx/NavRef/issues/30)).

## Prepare an experiment and run timing diagnostics

Copy `configs/spp.example.yaml`, set paths to existing rover UBX and navigation RINEX files, then run:

```bash
./build/debug/navref validate --config configs/spp.example.yaml
./build/debug/navref inspect --config configs/spp.example.yaml
./build/debug/navref prepare --config configs/spp.example.yaml
```

The example paths are placeholders. Prepare creates a new output directory and rejects an existing one. See [experiment protocol](docs/experiment-protocol.md) for the schema v1 limits.

Run native timing audit or bounded-memory long-duration clock assessment on a recording:

```bash
./build/release/navref sensor-audit --input recording.ubx --output-dir audit
./build/release/navref clock-assess --input recording.ubx --output-dir clock-full
```

## Run the Dec 18 benchmark suite

The Dec 18 road-test suite is the frozen real-data reference for later algorithm work. It runs the same log through GNSS-only, ESKF, TDCP, ZUPT/ZARU, NHC and RTS, then repeats the full stack through simulated 30/60/120 s GNSS outages. NAV-PVT is an engineering comparison baseline, not independent ground truth.

Required local inputs, which stay outside Git:

- rover: `data/261218_dynamic/P4NAV-20261218073144-A.log`
- broadcast navigation and CODE GIM for 2026-12-18, with SHA-256 values listed in `benchmarks/dec18/suite.json`

Build the release solver, then run the suite into a new output directory:

```bash
cmake --preset release
cmake --build --preset release
python3 tools/run_dec18_benchmark.py \
  --navref build/release/navref \
  --rover data/261218_dynamic/P4NAV-20261218073144-A.log \
  --navigation /path/to/BRD4.rnx \
  --ionex /path/to/COD0OPSFIN_20263520000_01D_01H_GIM.INX \
  --output-dir output/261218_benchmark
```

`--navigation` and `--ionex` are required. The runner does not search `/tmp` for those products.

If `--clock-calibration` is omitted, the runner executes `navref calibrate-time` into `output/261218_benchmark/calibrate-time`. The runner refuses an existing case directory, so delete or rename a previous `output/261218_benchmark` before a full re-run. `--skip-solve` recomputes metrics from an existing suite directory.

Outputs:

- `output/261218_benchmark/<case>/` : one Schema v2 solve per ablation or outage case
- `output/261218_benchmark/suite_metrics.json`
- `output/261218_benchmark/suite_report.md`

A later algorithm is compared with `benchmarks/dec18/reference_metrics.json`. A change in RTK, garage or outage sample count, a horizontal change larger than 0.05 m, or an outage heading change larger than 0.2 deg, makes the runner exit with status 2. `--write-reference` replaces that frozen file after an intentional baseline change. See [Dec 18 benchmark suite](docs/dec18-benchmark.md) for the ablation ladder, outage windows and current reference numbers.

## Run an ablation on a new UBX log

`tools/run_dec18_benchmark.py` accepts only the frozen Dec 18 hashes. For a newly collected log, use the generic runner. It calls `navref calibrate-time` once, then `navref solve` for GNSS-only, ESKF, +TDCP, +ZUPT/ZARU, +NHC and RTS.

```bash
python3 tools/run_ablation.py \
  --navref build/release/navref \
  --rover data/new_dataset/rover.ubx \
  --output-dir output/new_run_ablation
```

If `--navigation` or `--ionex` is omitted, the runner downloads broadcast navigation and a covering GIM on first use and caches them in `<dataset>/products/<rover-file>/`. A later run reuses that cache only when the rover hash and session UTC span still match. If no GIM covers the session, the cached navigation file is prepared for Klobuchar, and a later run retries GIM. `--navigation` and `--ionex` still override the cache. `--refresh-products` downloads again. The same cache can be filled without solving:

```bash
python3 tools/fetch_dataset_products.py --rover data/new_dataset/rover.ubx
```

The output directory must not already contain the case folders. Results are `ablation_metrics.json` and `ablation_report.md`. Do not compare a new log with `benchmarks/dec18/reference_metrics.json`.

## Target data flow

```text
UBX (GNSS + IMU) + RINEX navigation (ephemerides)
    |
Parsing, clock tracking (ChronosClockTracker), dynamic time-offset calibration (TDCP-ESKF), and QC
    |
INS mechanization (ESKF prediction)
GNSS observations (SPP / Doppler / TDCP / tight coupling updates)
    |
Forward estimation and ambiguity fixing (when applicable)
    |
Offline post-processing and backward RTS smoothing
    |
Reference trajectory, quality metrics, and analysis
```

This is the intended offline pipeline. The current tree implements decoding, product models, multi-constellation single-epoch SPP/Doppler/TDCP, clock tracking, dynamic time-offset calibration, native ECEF INS mechanization, loosely coupled ESKF, offline RTS smoothing, the Schema v2 `navref solve` runner, and the Dec 18 benchmark suite ([Dec 18 benchmark suite](docs/dec18-benchmark.md)).

## Rules

- Use a unified internal time representation: GPST as signed 64-bit integer nanoseconds since the GPS epoch (1980-01-06). Convert to UTC only at external interfaces where required.
- Implement observation models as pure functions: take the states, observations, and required model context as inputs, and return residuals, Jacobians (H), and observation noise covariance (R). This facilitates unit testing and algorithm replacement.
- Standardize estimator inputs and outputs across EKF, smoothers, and factor graphs to enable A/B testing, while allowing their internal state representations to differ.
- Drive experiments through configuration files. Attach the effective configuration and Git revision to each run's output to ensure reproducibility.
- Exclude large datasets and generated results from Git. Only small, explicitly approved data snippets (a few MB) may be committed.
- Disable `-march=native` by default to maintain portability.
- Report solution quality and uncertainty alongside reference trajectories.

## Remaining work

Phase 1 remaining hygiene / optional extensions:

- [x] Harden RINEX 3.05 reader for non-binary unhealthy BeiDou health codes (`SatH1 > 1`) and real-time Galileo unknown `t_tm` sentinels (`9.999e8`), plus CLI `calibrate-time` subcommand and `ESF-MEAS.calibTtag`/`NAV-STATUS.msss` stream-latency de-embedding.
- [x] Schema v2 and CLI for session-locked Broadcast runs (`solve` and trajectory/quality export). Precise product mode remains.
- [x] Dec 18 road-test benchmark suite with feature ablation and GNSS-outage cases.
- [ ] Decoded `inspect` and dataset timeline. File identification today is hash and size.
- [ ] ANTEX, satellite attitude, antenna phase-center variation, wind-up, and receiver antenna calibration.
- [x] GPS Klobuchar ionosphere model and RINEX GPSA/GPSB coefficient parsing.
- [ ] RINEX STO/EOP decoding and Klobuchar-versus-GIM comparison reports.
- [ ] Leap-second-aware time scales for products that cross a UTC offset change.
- [ ] Joint receiver DCB estimation and backward ionosphere smoothing.

Phase 2 and later (see [Phase 2 INS design](docs/phase2-ins-design.md)):

- [x] Phase 2.1: Native ECEF strapdown INS mechanization (coning/sculling + WGS-84 gravity) and 15-state error-state propagation model.
- [x] Phase 2.2: Loosely coupled GNSS/INS ESKF (SPP + Doppler + Delayed-State TDCP + ZUPT/NHC) and real-data benchmark against F9K RTK/DR.
- [x] Phase 2.3: Offline backward RTS smoother (`Mnemosyne` history + `Penelope` smoother).
- [x] Phase 2.4: Schema v2 `navref solve` CLI and Dec 18 NAV-PVT benchmark suite. Independent accuracy validation remains Phase 7.
- [ ] Phase 3: Tightly coupled GNSS/INS integration (pseudorange, Doppler, and carrier-phase differences).
- [ ] Phase 4: Differential GNSS and RTK, including carrier-phase ambiguity resolution. Phase 4.1 MSM7 decoding, Phase 4.2 epoch matching plus single/double differences, and Phase 4.3 GNSS-only float RTK are in the tree; integer fixing remains.
- [ ] Phase 6: Batch estimation / factor graph optimization.
- [ ] Phase 7: Independent accuracy and uncertainty validation.

## Design documentation

- [Software architecture](docs/architecture.md) (v0.11)
- [Phase 2 INS & loosely coupled ESKF/RTS design](docs/phase2-ins-design.md)
- [Dec 18 road-test benchmark suite](docs/dec18-benchmark.md)
- [RAW-based native time-domain INS direction](docs/native-ins-design.md)
- [Data pipeline and time synchronization](docs/data-pipeline.md)
- [Navigation conventions](docs/navigation-conventions.md)
- [GNSS observation conventions](docs/gnss-conventions.md)
- [Estimator interfaces and state management](docs/estimator-state-management.md)
- [Configuration and experiment protocol](docs/experiment-protocol.md)
- [Naming convention and coding style](docs/coding-conventions.md)
- [Mathematical reference and derivations](docs/mathematical-reference.md) (v0.36+)
- [F9K sensor timing assessment](docs/sensor-timing-assessment.md)
- [Multi-clock system identification](docs/multi-clock-identification.md)
- [RAW clock research closeout](docs/direct-timebase-assessment.md)
- [Precise product regression notes](docs/precise-product-validation.md)
- [Bias product validation notes](docs/bias-product-validation.md)

Design documents distinguish accepted conventions from later phases. The mathematical reference is the source for equations and is maintained alongside algorithm implementations. Engineering documents describe interfaces and the behavior of the code that exists.

## License

NavRef is licensed under the [BSD 3-Clause License](LICENSE).

Third-party libraries and incorporated source code remain subject to their respective licenses. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for details.
