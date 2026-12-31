# Configuration and Experiment Protocol

Status: accepted design v0.3. Coding conventions are accepted. Schema v1 remains the prepare/inspect interface. Schema v2 and `navref solve` are the operational navigation-run interface. Other keys in this document remain design until a later schema accepts them.

## Purpose

Treat every navigation run as an inspectable experiment. Separate configuration, immutable inputs, algorithm execution, outputs and evaluation. Make numerical comparisons reproducible without assuming bitwise equality across platforms.

## 1. Configuration

Use YAML as the human-facing configuration format and typed C++ configuration objects internally. A schema version is mandatory. The loader resolves defaults and explicit overrides, validates types, units, ranges and cross-field constraints, and produces an immutable effective configuration. Unknown keys, incompatible modes, missing required inputs, invalid units and unsupported schema versions fail early with actionable diagnostics. Never silently ignore a typo or silently enable an experimental feature.

Initial configuration sections:
- input: rover, optional base, ephemerides/corrections, receiver and sensor metadata, time window;
- synchronization: clock mapping policy, timing anchors, gap policy;
- gnss: constellations/signals, observation selection, correction and noise models;
- ins: mounting, lever arm, initialization, noise and mechanization;
- estimator: algorithm, backend, initial covariance and process model;
- ambiguity: resolution and validation policy;
- smoothing: algorithm and history requirements;
- output: directory, reference point, cadence and requested diagnostic streams;
- evaluation: optional independent reference, alignment and metric policy.

Use explicit unit suffixes or structured quantities where ambiguity exists. No implicit degree/radian or milliseconds/seconds conversions. Put deterministic algorithm defaults in one authoritative typed configuration definition; effective configuration includes all defaults and overrides. Config file paths resolve relative to that file by default; record resolved input identity. CLI overrides are optional and explicit; precedence is defaults < configuration < CLI overrides. Reject duplicate YAML keys. Do not store credentials in configuration or manifests; redact secrets if future correction services require them.

Example, not a final schema:
```yaml
schema_version: 1
input:
  rover: ../data/rover.ubx
  navigation: ../data/brdc.rnx
gnss:
  systems: [GPS]
  signals: [GPS_L1_CA]
  observations: [pseudorange, doppler]
  elevation_mask_deg: 10
estimator:
  mode: spp
  backend: wls
output:
  directory: ../results/spp_baseline
  reference_point: antenna
  diagnostics: [quality, residuals]
```

## 2. CLI and experiment workflow

Implemented commands:
- navref validate --config FILE: validate config and input availability. File format is not decoded.
- navref inspect --config FILE: report role, size, and SHA-256. Measurement contents are not decoded.
- navref prepare --config FILE: write experiment metadata. No solver runs.
- navref sensor-audit --input FILE --output-dir DIR: export native GNSS/IMU timing diagnostics. See [sensor timing assessment](sensor-timing-assessment.md).
- navref solve --config FILE: execute one Schema v2 estimation pipeline and write trajectory, quality and provenance outputs.

Design commands:
- navref evaluate --run RUN_DIR --reference REF: evaluate an existing run without altering its estimator outputs. Decoded inspection of coverage, time alignment, and signal counts belongs with this later integration, not with the current inspect command.

Python analysis scripts consume versioned output files. Start with a single CLI and individual commands rather than building a workflow engine. Separate input inspection from solution evaluation. A solve may include smoothing when explicitly configured. Default output directories are unique or explicitly specified; refuse accidental overwrite. Use an in-progress directory or run status and mark complete only after required output files are finalized. Failed runs retain diagnostic logs and a failed manifest, not a misleading successful trajectory.

## 3. Input data

Preserve raw UBX, RINEX, base/correction records and independent reference files unchanged. Use an input manifest containing role, format, content hash (SHA-256), size, source/provenance where known, firmware/configuration metadata and coverage. A path is a locator, not a stable dataset identity. For large data initially compute hashes at run preparation; cache only with validation and do not claim identity from path or modification time alone.

Keep large or proprietary datasets outside Git. Only explicitly approved small redistributable fixtures belong in data/samples; synthetic data is preferred for unit tests. Do not commit private coordinates, proprietary receiver logs or third-party data without authorization. Keep dataset descriptors separate from storage paths, and avoid exposing personal absolute paths in shared reports.

## 4. Run directory

```text
results/<run_id>/
  config.yaml
  manifest.json
  trajectory.csv
  quality.csv
  run.log
  residuals.csv          # optional
  covariance.csv         # optional, selected blocks
  filter_history.bin     # optional internal artifact
  sync_report.json       # when applicable
  evaluation/            # separate derived outputs
```

The manifest records schema/software version, Git revision, dirty status, compiler/build options, dependency versions, platform, effective configuration fingerprint, input hashes, algorithm/backend identity, start/end timestamps, random seed if used, thread settings where relevant, output schema versions and completion status. Dirty status alone cannot reproduce uncommitted code: record a source fingerprint or optional clean source snapshot/patch where authorized, or explicitly mark the run as not exactly source-reproducible. Never embed secrets or proprietary source in shared metadata by default. Run ID identifies an execution; a separate experiment fingerprint identifies the canonical configuration, input content and relevant code/build identity. Exclude volatile output path and wall-clock metadata from comparison fingerprints, with the exclusions documented.

## 5. Output schemas

Use CSV for initial human-readable tabular interchange and JSON for structured metadata. UTF-8, locale-independent decimal format, round-trip precision for double values, signed integer timestamps written as exact decimal strings/numbers (CSV parsers must read time columns as int64, not float). Use explicit missing values, validity and status flags. Distinguish invalid from zero. Every output includes schema version in the manifest. Never silently change field semantics.

Trajectory: GPST nanoseconds; reference point; ECEF position/velocity; optional body-to-ECEF Hamilton quaternion (w,x,y,z); uncertainty summary; solution type; validity. Report uncertainty at the actual output reference point using the appropriate covariance transformation. Export local coordinates/UTC/heading only with explicit frame, origin and conventions. SPP has no measured attitude: leave attitude invalid instead of inventing a value. Do not silently label interpolated outputs as independent solutions. Separate float/fixed/smoothed variants by explicit solution stream or identifier.

Quality: timestamp and solution stream; number of used satellites/observations, availability, update status, innovation diagnostics, ambiguity validation/fix status, outage duration and reason flags, as applicable. DOP and conditional covariance are not integrity guarantees.

Residuals: epoch, receiver/satellite/signal/arc or combination identity, observation type, processing stage (prefit/postfit), measured/predicted values, residual units, variance/normalization convention, acceptance and rejection reason. Distinguish component-wise standardization from correlated whitening; whitened rows can mix original observations. Preserve composition/reference provenance. No fabricated diagnostics for unsupported modes.

Covariance: selected state covariance blocks, units, layout and tangent point. Full covariance and filter history use a separately versioned representation, initially an internal artifact. Record endianness, numeric type, layout identity and timestamp; do not serialize raw C++ struct memory as a durable format. Do not require dense history at every IMU sample; choose history cadence consistent with the smoother and record all necessary transitions. Filter history is not a substitute for raw data.

## 6. Evaluation and A/B comparisons

Compare estimates at the same physical reference point, time, coordinate datum and output semantics. Independent truth/reference provenance, uncertainty, time and frame must be documented. Receiver NAV-PVT is a sanity baseline, not independent ground truth.

Choose a common evaluation interval and timestamp alignment policy, including maximum interpolation gap; do not extrapolate or interpolate across invalid intervals. For A/B report paired metrics on common valid epochs and per-run coverage on the full requested interval so that exclusions cannot hide poor availability. Compare error percentiles (horizontal and vertical separately), RMS, bias, availability, fix rate and outage statistics. Define denominator for each metric and use exact sample/time-weighting and quantile convention. For independent reference use position, velocity, and attitude errors where both are valid. Report reference uncertainty separately or account for it in consistency tests. If no independent reference exists, report repeatability, cross-solution differences and model diagnostics, not absolute accuracy.

Use fixed seeds for randomized components. Record ordering/threading/build details. Aim for deterministic replay with the same environment; use numeric tolerances across WSL and macOS, not bitwise equality. A/B comparisons share input hashes and time window; identify intentionally changed config keys, software version and any preprocessing differences. Keep derived evaluations in separate folders with their own configuration and provenance.

## 7. Logging and failures

Use configurable levels (error, warning, info, debug, trace), structured context (run, module, epoch, state/observation identity when relevant), and aggregated rejection/quality counts. Distinguish wall-clock log time from GPST measurement time. Do not log every observation by default. Treat invalid configuration, unreadable data, unresolved mandatory timing, non-finite state and irrecoverable numerical failure as explicit failures; documented degraded modes must be opt-in or clearly signaled. Preserve failure reason and partial outputs as incomplete. Numerical regularization, resets and rejected fixes are observable diagnostics.

## 8. Tests

- Schema validation, missing/unknown/duplicate keys, unit checks, relative paths and CLI precedence.
- Canonical configuration and input hash repeatability; changed input/config affects fingerprint; output path does not.
- Run directory collision and incomplete/failure handling; no success marker on failure.
- Exact integer timestamp and floating-point round-trip; schema version and missing value checks.
- Same-input replay and cross-platform tolerance tests.
- Evaluation on synthetic known trajectories, reference-point/time alignment, missing intervals, paired coverage and quantiles.
- Privacy and provenance checks for any committed fixture.

## Deferred implementation decisions

Schema v1 keys, the implemented CLI commands, PicoSHA2 input hashing, manifest canonicalization, and the JSON-line logger are fixed in Phase 0.5 below. Trajectory and quality field dictionaries, binary filter history, and metric thresholds remain open with the solve and evaluate commands.

## Phase 0.5 implementation

- Schema v1 accepts only the initial GPS L1 C/A pseudorange + Doppler, SPP/WLS setup. validate, inspect, and prepare do not call the library SPP or Doppler solvers. Required fields: schema_version, input.rover, input.navigation and output.directory. Optional fields: gnss selections/elevation mask, estimator selections, output.reference_point and output.log_level. Unknown or duplicate keys and unsupported selections fail. Other sections of the planned schema remain unsupported. Elevation mask defaults to 10 degrees, in [0,90). YAML scalar conversion is used; scalar spelling 1 is required for schema_version. The example in configs/spp.example.yaml is the implemented schema; the conceptual example above includes future diagnostic fields not yet accepted.
- validate checks configuration and nonempty readable regular files, not data format. inspect hashes inputs, not measurement contents. prepare creates the specified new directory and records metadata only. The CLI accepts --output-dir and --log-level for prepare; YAML paths are relative to the config file, CLI paths relative to the current working directory.
- Input hashing uses PicoSHA2 with bounded 32 KiB chunks. The byte count and file size must agree; same-size concurrent modification is not reliably detected. Inputs must be immutable. The input format is the configured expectation, not a decoded fact.
- The effective configuration is serialized as JSON syntax (valid YAML 1.2) into config.yaml. The ordered input identity records and canonical JSON configuration, excluding path locators and log verbosity, form the fingerprint together with recorded build metadata. The fingerprint schema is versioned. It is not an exact executable or source fingerprint. Git revision/dirty status are captured at configure time and may become stale after source edits; compiler, platform, build type and declared dependency versions are recorded, but full flags, exact source snapshot, resolved dependency commits and executable hash are not yet captured. Source reproducibility is explicitly not_verified.
- The output directory name is the initial run ID (unique within its parent, not globally unique). Existing directories are rejected. Manifest status transitions preparing -> prepared or failed; algorithm_executed remains false. Files are replaced by rename on POSIX, not fsync-durable; failure marking is best effort. No trajectory or quality CSV is generated. Logs are synchronous JSON lines with Unix milliseconds, severity, module and message. Logging verbosity can suppress informational records. Paths in the local configuration and manifest may be private: redact before sharing.
- Future solve/evaluate, decoded inspection, full schema, globally unique run IDs and full source provenance remain deferred. Tests use synthetic small files, not receiver logs.

Phase 1.1 adds reusable UBX framing independently of experiment inspection. The inspect CLI continues to identify files by hash until decoded inspection is integrated. No format or navigation validity is implied by preparation.

## Phase 2.4 Schema v2 and solve

- Schema v2 requires `schema_version: 2`, `input.rover`, `input.navigation` and `output.directory`. Optional inputs are `input.ionex` and `input.clock_calibration`. Unknown or duplicate keys fail.
- `gnss.product_mode` accepts `broadcast`. `precise` is rejected until the experiment runner wires session-locked SP3/CLK/Bias-SINEX products.
- `clock_calibration.mode` is `run` or `load`. Load requires a successful `time_calibration_summary.json` with `PhysicalOffsetCalibrated`.
- `fusion.mode` is `gnss_only`, `loosely_coupled_eskf` or `loosely_coupled_rts`.
- Optional `fusion.enable_tdcp`, `fusion.enable_zupt` and `fusion.enable_zaru` default to true and support feature ablation. `ins.enable_nhc` remains the NHC switch.
- `navref solve` refuses an existing output directory, writes `trajectory.csv`, `quality.csv`, `solve_summary.json`, `config.yaml`, `manifest.json` and `run.log`, and marks the manifest `failed` without a success trajectory when the solve cannot complete.
- Optional `evaluation.reference: nav_pvt` writes `evaluation/comparison.csv` and `evaluation/benchmark_report.md`. RTS runs also write `evaluation/forward_comparison.csv`. Comparison rows keep the original columns and append `t_rel_s` and `heading_err_deg`. NAV-PVT remains an engineering baseline, not independent ground truth.
- `navref export-nav-pvt --trajectory trajectory.csv --output reference.ubx` writes one UBX-NAV-PVT frame per valid trajectory epoch. `--quality quality.csv` fills `numSV`. UTC uses the configured GPST-minus-UTC offset. Carrier solution is left unset, mean-sea-level height repeats the ellipsoidal height, and speed accuracy is written as 99.999 m/s because the trajectory file has no velocity covariance. The file is an interchange encoding rather than a receiver solution or certified ground truth. A failed export removes the temporary output.
- Optional `evaluation.gnss_outage_windows` masks GNSS updates for configured relative-time intervals.
- The Dec 18 ablation and outage suite is documented in [Dec 18 benchmark suite](dec18-benchmark.md).
- `tools/run_ablation.py` runs the same feature ladder on a new UBX log. It is not bound to the Dec 18 hashes. INS cases load one shared `calibrate-time` result.
- On first use, `tools/fetch_dataset_products.py` caches broadcast navigation and a covering GIM under `products/<rover-file>/`. The cache is reused only when the rover hash and session UTC span still match. If no covering GIM is available, the cached navigation file is prepared for Klobuchar, and a later run retries GIM.

## Offline product provenance and comparisons

The GIM, dual-frequency ionosphere, SP3/CLK, and Bias-SINEX libraries exist. Extend the strict schema and manifest together before an experiment run can select them. Record input file hashes, product family/analysis center, product epoch coverage, final/rapid classification, time/frame/bias reference, effective interpolation and mapping settings, selected provider, gap/fallback policy, and whether future products/observations were used. Offline products are allowed even if published after recording; causal replay is a distinct experiment mode. Compare broadcast-only, final GIM, dual-frequency forward, and hybrid offline-smoothed paths on common epochs with correction availability/uncertainty, residuals and independent trajectory metrics. Report coverage differences and failure/degradation counts. No new config keys are accepted by schema v1.

## Session product mode and coverage policy (Phase 1.5.3)

EpochProductSelector implements two library modes, Broadcast and Precise Orbit & Clock. Extend schema v1 before a configured run can select one. Choose the mode and compatible datum before estimator initialization and keep them immutable for the run. No cross-mode substitution; use a separate run to compare modes. Exact YAML keys and defaults are not in schema v1. Validate inputs and compatible clock/bias references; record product identities/hashes, coverage gaps, rejected epochs, numerical failures and same-mode continuity events. Missing coverage excludes affected rows; the estimator decides whether the surviving rows support an update. Label prediction-only output separately. Test missing SP3/CLK/bias data, incompatible datums, interpolation gaps, Broadcast and Precise independently, and same-mode resumption. Compare separate runs over common epochs against independent reference data. These configuration fields are not accepted by the current schema.

## Epoch product selection status

Phase 1.5.3c2 exposes a library-level requested/actual product mode, attempt diagnostics per satellite/signal, eligible and accepted masks, rejected row reasons and distinct satellite/row coverage counts, selected record/source provenance, and transition/reset notification. A future experiment runner must persist these alongside configuration and source hashes, distinguish unavailable product coverage from measurement/QC exclusions and numerical failures, and report coverage and performance by fixed session mode, separating GNSS-updated from prediction-only epochs. The current YAML schema and CLI do not yet select or execute this library module; no new configuration fields are advertised as operational. Real paired SP3/CLK/BIA/antenna data and navigation solution validation remain required.
