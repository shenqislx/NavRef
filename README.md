# NavRef

**An offline GNSS/INS fusion and smoothing engine for high-precision reference navigation.**

NavRef aims to generate ground-truth-grade reference trajectories from native GNSS and inertial measurements recorded by the u-blox ZED-F9K module, using off-receiver tightly coupled sensor fusion, carrier-phase positioning, and offline smoothing.

Phase 0 and the Phase 1 standalone-GNSS library are implemented through the native sensor-timing audit (Phase 1.8b1, `1f98755`). The libraries decode the supported inputs, build GPS broadcast and precise products, and solve a single GPS epoch for code position and Doppler velocity. Experiment commands prepare a run and can audit UBX timing. INS mechanization, clock calibration, ambiguity resolution, smoothing, trajectory export, and a navigation `solve` command are later phases. Reference trajectory accuracy has to be validated against an independent reference system before a result can be treated as ground truth.

## Programming language and tooling

- Core algorithms: C++17 and Eigen.
- Analysis tools and scripts: Python.
- Build: CMake and CMakePresets. Pin dependency versions through FetchContent to ensure consistent dependencies on WSL and macOS. Common dependencies include Eigen, fmt, CLI11, yaml-cpp, and GoogleTest.
- Math:
  - Eigen 3.4: use fixed-size matrices for the 15–21 dimensional INS error-state blocks and dynamic matrices for blocks whose size varies with satellite count or ambiguity states.
  - Attitude representation and error: in-house SO(3) primitives using Eigen Hamilton quaternions. The 15-dimensional manifold primitives exist; INS mechanization does not.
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
| `navref_core` | Time, identities, Chronos, Atlas, SO(3), 15D manifold, numerical checks |
| `navref_io` | UBX framing and payload decoders, RINEX GPS navigation, IONEX, SP3/CLK, Bias-SINEX |
| `navref_gnss` | Broadcast oracle, geometry, atmosphere, precise products, epoch selection, code and Doppler noise |
| `navref_estimation` | Generic whitened SVD weighted least squares |
| `navref_fusion` | GPS code SPP, fixed-position Doppler velocity, sequential single-epoch position and velocity |
| `navref_experiment` | YAML configuration, manifests, logs, sensor-timing audit |

## Command line

`navref` exposes help, version, `validate`, `inspect`, `prepare`, and `sensor-audit`.

`validate` checks the schema and that configured inputs exist and are readable. `inspect` reports role, size, and SHA-256. `prepare` creates a new output directory with `config.yaml`, `manifest.json`, and `run.log`. Status `prepared` means metadata only. These three commands leave the file bytes undecoded and do not call the solvers.

`sensor-audit` decodes one mixed UBX/NMEA recording into native GNSS and IMU timing diagnostics. See [sensor timing assessment](docs/sensor-timing-assessment.md). Exit status reports whether native timestamps cover the audit checks. Clock calibration and a position solution are later steps.

Library entry points `solve_pseudorange_position_epoch`, `solve_doppler_velocity_epoch`, and `solve_position_velocity_epoch` are covered by unit tests. The experiment schema does not invoke them.

## Implemented through Phase 1.8b1

- Exact GPST integer-nanosecond time, full GPS week/TOW conversion, and one calibrated Chronos affine segment.
- Satellite and signal identities, a partial nominal-frequency catalog, and GNSS/IMU observation types.
- Atlas WGS84 geodetic/ECEF and fixed local ENU/NED transformations.
- SO(3) exponential/logarithm, right Jacobian, and 15D INS state manifold operations.
- Numerical Jacobian and covariance inspection, with no automatic covariance repair.
- Strict initial YAML configuration, SHA-256 input identities, structured logs, and preparation manifests.

- UBX binary framing, checksum validation, source offsets, and safe little-endian payload access.
- RXM-RAWX v1 epochs, including multi-GNSS signal identities, receiver-local time, and tracking metadata.
- Primary NAV-PVT, secondary NAV2-PVT, NAV-ATT, NAV-STATUS, NAV-CLOCK, optional legacy NAV/NAV2-TIMEGPS, MON-VER, ACK-ACK/NAK, CFG-VALGET, and all six F9 LAP 1.50 ESF message IDs. Payload types live in `include/navref/io/ubx_protocol.hpp`.
- RINEX 3.04/3.05 and 4.00–4.02 GPS LNAV, plus RINEX 4 GPS CNAV/CNV2 with optional TGD/ISC. Mixed non-GPS records are skipped. RINEX ION/STO/EOP records are not decoded.

- Oracle GPS LNAV/CNAV/CNV2 broadcast position, analytic ECEF velocity, common clock and drift, LNAV-first selection, optional CNAV orbit fallback, and independent L5 signal bias and health.
- GPS L1 C/A and L5 I/Q geometric light-time solution and undifferenced code, phase, and Doppler prediction, with explicit atmospheric inputs, per-observable status, and local Jacobians.
- IONEX 1.0 global single-layer TEC/RMS maps, multi-file GIM interpolation, L1 slant delay, local look angles, and a baseline meteorology-driven neutral delay.
- Causal GPS L1/L5 geometry-free ionosphere delay, rate, and phase-offset filter. Backward ionosphere smoothing and a joint receiver DCB estimator are not in this filter.
- GPS SP3-c/d and RINEX CLK ingestion, session-compatible series, rotated orbit interpolation, and clock bias/drift checks.
- GPS Bias-SINEX 1.00 satellite code-bias resolution against an explicitly bound ionosphere-free clock datum.
- One shared physical link for broadcast and precise products. Precise mode takes a caller-supplied signal antenna offset and an explicit periodic-relativity convention. Automatic ANTEX, attitude, PCV, and wind-up are not implemented.
- Session-locked Broadcast or Precise product selection, per-row availability, and frozen local relinearization. The mode is a library policy. Schema v1 has no product-mode keys.
- GPS code WLS SPP with stochastic weighting, and fixed-position Doppler velocity, including a sequential single-epoch position-then-velocity call. The two covariances stay separate. There is no inter-epoch navigation filter.

RAWX, NAV, and ESF support follow the cited F9 protocol documents. They have not been validated as a trajectory against an actual F9K log. Synthetic precise SPP tests check the algebra. They are not an orbit or multipath simulation.

## Prepare an experiment

Copy `configs/spp.example.yaml`, set paths to existing rover UBX and navigation RINEX files, then run:

```bash
./build/debug/navref validate --config configs/spp.example.yaml
./build/debug/navref inspect --config configs/spp.example.yaml
./build/debug/navref prepare --config configs/spp.example.yaml
```

The example paths are placeholders. Prepare creates a new output directory and rejects an existing one. See [experiment protocol](docs/experiment-protocol.md) for the schema v1 limits.

Audit a recording before any PVT comparison:

```bash
./build/debug/navref sensor-audit --input recording.ubx --output-dir audit
```

## Target data flow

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

This is the intended offline pipeline. The current code stops at decoded measurements, product models, single-epoch GPS WLS, and a timing audit. For differential positioning and RTK, base-station observations or suitable correction data are additional inputs. Factor graph optimization is an alternative offline estimation route, rather than a mandatory stage following backward smoothing.

## Rules

- Use a unified internal time representation: GPST as signed 64-bit integer nanoseconds since the GPS epoch (1980-01-06). Convert to UTC only at external interfaces where required.
- Implement observation models as pure functions: take the states, observations, and required model context as inputs, and return residuals, Jacobians (H), and observation noise covariance (R). This facilitates unit testing and algorithm replacement.
- Standardize estimator inputs and outputs across EKF, smoothers, and factor graphs to enable A/B testing, while allowing their internal state representations to differ.
- Drive experiments through configuration files. Attach the effective configuration and Git revision to each run's output to ensure reproducibility.
- Exclude large datasets and generated results from Git. Only small, explicitly approved data snippets (a few MB) may be committed.
- Disable `-march=native` by default to maintain portability.
- Report solution quality and uncertainty alongside reference trajectories.

## Remaining work

Phase 1 still open:

- [ ] Schema and CLI for a session-locked Broadcast or Precise run, including `solve` and trajectory/quality output.
- [ ] Decoded `inspect` and a dataset timeline. File identification today is hash and size.
- [ ] ANTEX, satellite attitude, antenna phase-center variation, wind-up, and receiver antenna calibration.
- [ ] Klobuchar comparison and RINEX ION/STO/EOP decoding.
- [ ] Leap-second-aware time scales for products that cross a UTC offset change.
- [ ] Joint receiver DCB estimation and backward ionosphere smoothing.
- [ ] Absolute GNSS/IMU clock calibration from audit evidence, then NAV-PVT comparison on real F9K logs.

Later phases:

- [ ] GNSS/IMU time synchronization and INS mechanization, then loosely coupled integration.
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
- [Mathematical reference and derivations](docs/mathematical-reference.md) (v0.36)
- [F9K sensor timing assessment](docs/sensor-timing-assessment.md)
- [Precise product regression notes](docs/precise-product-validation.md)
- [Bias product validation notes](docs/bias-product-validation.md)

Design documents distinguish accepted conventions from later phases. The mathematical reference is the source for equations and is maintained alongside algorithm implementations. Engineering documents describe interfaces and the behavior of the code that exists.

## License

NavRef is licensed under the [BSD 3-Clause License](LICENSE).

Third-party libraries and incorporated source code remain subject to their respective licenses. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for details.

RMC/GGA NMEA records are supported by the mixed audit reader and separate NMEA semantic decoder. NAV-CLOCK is required in place of TIMEGPS for audit coverage. Schema 3 adds receiver_clock.csv, nmea_fix.csv and receiver_configuration.csv.

For Issue #22 long logs, use `navref clock-assess --input recording.ubx --output-dir clock-full`. This bounded-state diagnostic does not require NAV-CLOCK, exports native counter segments, file-order window rates and frozen-training/held-out uptime fits, and never asserts absolute sensor synchronization. See [capture and clock assessment](docs/sensor-timing-assessment.md).

Long-duration clock-assess schema 2 separates native domain cadence from cross-clock evidence, exports centered rate regressions, frozen affine phase validation and per-provider calibrated tag fits. Coverage is diagnostic only; see the updated capture guide for benchmark instructions.

Clock assessment schema 3 adds `meas_sequence.csv`, `clock_event_summary.csv`, per-axis MEAS continuity, optional bounded native reordering and order-independent tag comparisons. See the capture guide for short-slice RAW/MEAS correlation and receiver clock comparison. No absolute sensor timing calibration.
