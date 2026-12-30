# Phase 2 Design — Native ECEF INS Mechanization, Loosely Coupled GNSS/INS ESKF, and Offline RTS Smoother

Status: Phase 2.0–2.3 library modules, the Schema v2 `navref solve` runner, and the Dec 18 NAV-PVT benchmark suite are implemented. Independent accuracy validation remains Phase 7. The suite is defined in [Dec 18 benchmark suite](dec18-benchmark.md). Dec 15 is not a Phase 2.4 gate. Original text is the proposed design (v0.1), prepared after Phase 1.9c (`1e76652`) and cross-day ZED-F9K dynamic time-offset validation ([Issue #30](https://github.com/shenqislx/NavRef/issues/30)).

Mathematical derivations, sign conventions, and perturbation definitions live in [Mathematical Reference](mathematical-reference.md) §§2–8. This document specifies module boundaries, public C++17 interfaces, state/update architecture, sub-phase sequencing, and verification gates.

---

## 1. Entry Gate, Scope, and Principles

### 1.1 Entry gate status
[RAW-based native time-domain INS direction](native-ins-design.md) deferred INS mechanization until the F9K sensor-to-GNSS synchronization process was calibrated and validated. That gate is now satisfied:
- **Phase 1.9a** (PR #31, `427b792`): Multi-constellation (`G+E+C`) nonlinear TDCP displacement (`solve_tdcp_displacement`) and Huber-IRLS Doppler weighting.
- **Phase 1.9b** (PR #32, `19acfba`): `ChronosClockTracker` two-state bias-drift KF with thermal feedforward, `BiasOnly` reset, and explicit `ClockSyncStatus`.
- **Phase 1.9c** (PR #33, `1e76652`): 21-state Delayed-State TDCP-ESKF dynamic time-offset calibrator (`calibrate_tdcp_time_offset`) with everywhere-$C^\infty$ Student-t / Smooth Pseudo-Huber profile likelihood and 5 s block-bootstrap.
- **Cross-day validation**: Verified independently on `2026-12-15` (`+200.12 ± 6.39 ms`) and `2026-12-18` (`+213.98 ± 3.82 ms`, 1 s horizontal median innovation `0.97 cm`, split-half agreement `1.09 ms`), with the `+13.9 ms` cross-day shift fully explained by `RXM-RAWX` payload doubling (`912 B → 1,840 B`) matching `ESF-MEAS.calibTtag - NAV-STATUS.msss` (`+202.0 ms → +214.0 ms`).

### 1.2 Architectural principles
- **Primary inertial source**: `ESF-RAW` (111.3 Hz native 6-axis + temperature), never implicitly falling back to `ESF-MEAS`.
- **Strict synchronization guard**: The INS/ESKF pipeline requires IMU timestamps carrying `ClockSyncStatus::PhysicalOffsetCalibrated` (or an explicitly attested synthetic test timebase). It never accepts `Unresolved` or uncalibrated `RelativeRateTracked` timestamps silently.
- **ECEF mechanization frame**: All nominal INS propagation and error-state linearization operate in ECEF (`NavState` in `include/navref/core/nav_state.hpp`), with right-multiplicative `SO(3)` attitude perturbation $R_b^{e,\mathrm{true}} = R_b^e \operatorname{Exp}(\delta\boldsymbol{\theta}^b)$ and tangent ordering $\delta\mathbf{x} = [\delta\mathbf{r}^e, \delta\mathbf{v}^e, \delta\boldsymbol{\theta}^b, \delta\mathbf{b}_g^b, \delta\mathbf{b}_a^b]^T$.
- **Clean separation of responsibilities**: Pure physical mechanization (`InsMechanization`, `GravityModel`) and linearized error dynamics (`InsErrorModel`) stay independent of vendor UBX parsers and concrete filter/smoother containers.
- **Explicit honesty on reference comparisons**: F9K internal RTK Fixed (`carrSoln = 2`) and DR (`fixType = 1`) solutions are valuable external engineering comparison baselines, not certified independent ground truth.

---

## 2. Sub-Phase Roadmap and Module Design

### Phase 2.0 (Phase 1.9d Prerequisite Hygiene — Optional Fast Pre-PR)
Two empirical gaps uncovered on the Dec 18 road test should be closed cleanly either immediately before or alongside Phase 2.1:
1. **RINEX 3.05 real-world robustness (`src/io/rinex_nav.cpp`)**:
   - Real BKG `BRDC00WRD_R` daily files can contain unhealthy BeiDou records with non-binary `SatH1` codes (e.g., `C02` with `SatH1 = 4`), and real-time `BRDC00WRD_S` files use `9.999e8` unknown sentinels for Galileo `t_tm`.
   - Preserve strict eligibility (`sat_h1 == 0`) in `Oracle`, while allowing `read_rinex_nav` to decode wider integer health codes (or count unparseable/sentinel unhealthy records cleanly in `skipped_records`) rather than aborting the entire file load.
2. **Reproducible time-alignment CLI (`navref calibrate-time`) & stream-latency de-embedding**:
   - Package the Phase 1.8 + 1.9b + 1.9c pipeline into a reusable `navref_experiment` workflow and CLI subcommand exporting JSON calibration records (`PhysicalOffsetCalibration` + diagnostics).
   - Investigate and optionally support `ESF-MEAS.calibTtag` / `NAV-STATUS.msss` anchor de-embedding so wire-order `RAWX` serialization latency is removed prior to `ChronosClockTracker`, shrinking residual physical latency to `~0–2 ms` independent of satellite count.

---

### Phase 2.1 — Native ECEF Strapdown INS Mechanization & 15-State Error Model

**Target library**: `navref_ins` (new static library depending only on `navref_core`) or under `include/navref/ins/` and `src/ins/`.

#### 2.1.1 WGS-84 Effective Gravity & Gradient (`include/navref/ins/gravity.hpp`)
- **Model**: Closed-form WGS-84 J2 ellipsoidal gravitational attraction $\boldsymbol{\gamma}^e(\mathbf{r}^e)$ combined with Earth centrifugal acceleration $-\boldsymbol{\Omega}^2\mathbf{r}^e$ to form effective ECEF gravity $\mathbf{g}^e(\mathbf{r}^e)$ (`mathematical-reference.md §3`), never double-counting centrifugal acceleration.
- **Exact analytic gradient**: $\boldsymbol{\Gamma}(\mathbf{r}^e) = \partial\mathbf{g}^e / \partial\mathbf{r}^e$ (`3×3` symmetric matrix) consistent with the exact J2 potential used in $\mathbf{g}^e(\mathbf{r}^e)$.
- **Interface**:
  ```cpp
  struct GravityEvaluation {
      Eigen::Vector3d gravity_ecef_mps2;
      Eigen::Matrix3d gradient_ecef_s2;
  };
  [[nodiscard]] std::optional<GravityEvaluation> wgs84_gravity_ecef(
      const Eigen::Vector3d& position_ecef_m) noexcept;
  ```
- **Validation**: Reject non-finite or deep-interior radii ($r < a/2$); agree with Somigliana surface normal gravity (`normal_gravity_mps2`) at equator/mid-latitude/poles to `< 1e-4 m/s²`, and match central finite differences of $\mathbf{g}^e(\mathbf{r}^e)$ to `< 1e-11 s⁻²`.

#### 2.1.2 IMU Sample Semantics & Increment Assembly (`include/navref/ins/imu_increment.hpp`)
Following `native-ins-design.md`:
- Explicitly distinguish **instantaneous rate samples** (`ImuRateSample`: physical GPST, raw body-frame $\boldsymbol{\omega}_m^b$, $\mathbf{f}_m^b$, validity flags, optional native tick & clock segment ID) from **integrated strapdown increments** (`ImuIncrement`: interval $[t_0, t_1]$, $\Delta t$, corrected $\Delta\boldsymbol{\theta}^b$, $\Delta\mathbf{v}^b$, optional coning/sculling terms).
- **Sub-sample boundary splitting**: Pure helper `interpolate_imu_rate(s0, s1, t_mid)` for exact epoch alignment with GNSS timestamps $t_{\mathrm{phys}}$, preserving piecewise-linear integral conservation (`mathematical-reference.md §1`).
- **Gap & integrity policy**: Explicit `max_dt_s` gate (default `0.05 s` for 111 Hz `ESF-RAW`); missing axes, non-monotonic timestamps, or clock-segment changes return an explicit `InsPropagationStatus` failure/gap flag rather than fabricating zero increments.

#### 2.1.3 Strapdown ECEF Mechanization (`include/navref/ins/mechanization.hpp`)
- **State**: Consumes and produces `navref::NavState` (`r^e, v^e, R_b^e, b_g^b, b_a^b`).
- **Two-sample / trapezoidal ECEF propagation over $[t_0, t_1]$**:
  1. Bias-corrected rates at endpoints: $\boldsymbol{\omega}_k = \boldsymbol{\omega}_{m,k}^b - \mathbf{b}_g^b$, $\mathbf{f}_k = \mathbf{f}_{m,k}^b - \mathbf{b}_a^b$.
  2. Coning-corrected body rotation increment: $\Delta\boldsymbol{\theta}^b = \frac{1}{2}(\boldsymbol{\omega}_0 + \boldsymbol{\omega}_1)\Delta t + \frac{1}{12}(\boldsymbol{\omega}_0 \times \boldsymbol{\omega}_1)\Delta t^2$.
  3. Attitude update (`mathematical-reference.md §3`):
     $$R_{b,1}^e = \operatorname{Exp}(-\boldsymbol{\omega}_{ie}^e \Delta t)\, R_{b,0}^e\, \operatorname{Exp}(\Delta\boldsymbol{\theta}^b).$$
  4. Specific-force velocity increment with rotation & sculling compensation:
     $$\Delta\mathbf{v}_f^b = \frac{1}{2}(\mathbf{f}_0 + \mathbf{f}_1)\Delta t + \frac{1}{2}(\Delta\boldsymbol{\theta}^b \times \Delta\mathbf{v}_{\mathrm{raw}}^b) + \frac{1}{12}(\boldsymbol{\omega}_0 \times \mathbf{f}_1 + \mathbf{f}_0 \times \boldsymbol{\omega}_1)\Delta t^2,$$
     rotated into ECEF at midpoint attitude $R_{b,\mathrm{mid}}^e = \operatorname{Exp}(-\frac{1}{2}\boldsymbol{\omega}_{ie}^e\Delta t)\, R_{b,0}^e\, \operatorname{Exp}(\frac{1}{2}\Delta\boldsymbol{\theta}^b)$ (or trapezoidal endpoint average).
  5. Velocity & position update (two-step midpoint gravity & Coriolis):
     $$\mathbf{v}_1^e = \mathbf{v}_0^e + \Delta\mathbf{v}_f^e + \big(\mathbf{g}^e(\mathbf{r}_{\mathrm{mid}}^e) - 2\boldsymbol{\Omega}\mathbf{v}_{\mathrm{mid}}^e\big)\Delta t, \qquad \mathbf{r}_1^e = \mathbf{r}_0^e + \frac{1}{2}(\mathbf{v}_0^e + \mathbf{v}_1^e)\Delta t.$$
- **Validation**:
  - Stationary Earth-fixed IMU invariant ($\boldsymbol{\omega} = R^T\boldsymbol{\omega}_{ie}^e$, $\mathbf{f} = -R^T\mathbf{g}^e$): zero position/velocity/attitude drift over 3,600 s (`< 1e-6 m`).
  - Constant-acceleration + constant-yaw-rate synthetic trajectory on rotating WGS-84 Earth compared against high-order RK4 reference (`1000 Hz`).
  - Coning motion test ($\boldsymbol{\omega}(t) = [\Omega\sin(\omega_c t), \Omega\cos(\omega_c t), 0]^T$): verify coning correction eliminates secular attitude drift relative to first-order Euler.

#### 2.1.4 15-State Continuous & Discrete Error Model (`include/navref/ins/error_model.hpp`)
- Exact continuous matrices $\mathbf{F} \in \mathbb{R}^{15\times 15}$ and $\mathbf{L} \in \mathbb{R}^{15\times 12}$ matching `mathematical-reference.md §4` (with `NavState` tangent ordering `δr^e, δv^e, δθ^b, δb_g^b, δb_a^b`).
- Optional first-order Gauss-Markov bias decay ($-1/\tau_g$, $-1/\tau_a$) configurable via `InsNoisePolicy` (default `0` = pure random walk).
- **Discretization**:
  - Reference exact **Van Loan matrix exponential** (`30×30` Padé / scaling-and-squaring) for $\mathbf{\Phi}_k$ and $\mathbf{Q}_{d,k}$ — used directly in tests and as an optional exact mode.
  - Fast production discretization (2nd/3rd-order $\mathbf{\Phi}_k$ with exact `Exp(-ωΔt)` attitude block + midpoint trapezoidal $\mathbf{Q}_{d,k} = \frac{1}{2}(\mathbf{\Phi}\mathbf{S}\mathbf{\Phi}^T + \mathbf{S})\Delta t$) — validated against Van Loan and finite-difference perturbation of `propagate_ins_state` via `boxplus`/`boxminus` (`numerical.hpp`).

---

### Phase 2.2 — Alignment & Loosely Coupled GNSS/INS ESKF

**Target**: `include/navref/fusion/loosely_coupled_eskf.hpp` and `src/fusion/loosely_coupled_eskf.cpp`.

#### 2.2.1 State Layout
- **Core 15D state** (`NavState`): `r^e (0..2)`, `v^e (3..5)`, `θ^b (6..8)`, `b_g^b (9..11)`, `b_a^b (12..14)`.
- **Optional 3D lever arm augmentation** (`l^b`, indices `15..17`, enabled via policy when lever arm is refined online rather than fixed).
- **Optional 3D stochastic-cloning attitude block** (`θ_0^b`, augmented transiently across TDCP intervals `[t_0, t_1]` or using an explicit delayed-state slot `r_0^e, θ_0^b`) so 1 Hz `G+E+C` TDCP updates enter with exact cross-covariance and lever-arm observability.

#### 2.2.2 Initialization & Alignment
Never initialize attitude from stale F9K NVRAM `ESF-ALG` angles (which were `~24.5°` yaw / `~9.0°` roll off on Dec 18):
1. **Position & velocity seed**: From converged `G+E+C` SPP + Doppler (or multi-epoch median when stationary).
2. **Coarse tilt (roll/pitch) leveling**: From stationary IMU specific-force mean ($\bar{\mathbf{f}}^b \approx -R_e^b \mathbf{g}^e$) and gyro bias seed ($\bar{\boldsymbol{\omega}}^b - R_e^b\boldsymbol{\omega}_{ie}^e$) when stationary interval is detected.
3. **Yaw alignment**: Stage-1 static leveling uses a yaw-zero seed. Stage-2 `TwoStageInsAligner` buffers IMU/GNSS velocity increments and applies Kabsch heading once speed, pair count, span and coherence gates pass. Accelerometer bias and lever arm stay frozen until heading 1-sigma falls below 5 deg. Body-to-vehicle mounting $R_b^v$ is then estimated on straight GNSS course before NHC is enabled.

#### 2.2.3 Measurement Updates
All measurement models are pure functions returning `(innovation, H, R_m)` and sharing the same Joseph-form update + continuous Student-t / Huber robust weighting + right-Jacobian `SO(3)` reset (`error_reset_jacobian`):
1. **GNSS Position Update (`G+E+C` SPP / external position)**:
   $$\mathbf{h}_p(\mathbf{x}) = \mathbf{r}^e + R_b^e \mathbf{l}^b, \qquad \mathbf{H}_p = \begin{bmatrix} I_3 & 0 & -R_b^e[\mathbf{l}^b]_\times & 0 & 0 & (R_b^e) \end{bmatrix}.$$
2. **GNSS Velocity Update (`G+E+C` Huber-IRLS Doppler)**:
   $$\mathbf{h}_v(\mathbf{x}) = \mathbf{v}^e + R_b^e\big([\boldsymbol{\omega}^b]_\times \mathbf{l}^b\big) - \boldsymbol{\Omega} R_b^e \mathbf{l}^b,$$
   with exact Jacobians wrt $\delta\mathbf{v}^e$, $\delta\boldsymbol{\theta}^b$, $\delta\mathbf{b}_g^b$, and optional $\delta\mathbf{l}^b$.
3. **Delayed-State TDCP Displacement Update (1 Hz `G+E+C` `solve_tdcp_displacement`)**:
   $$\mathbf{h}_{\Delta r}(\mathbf{x}_0, \mathbf{x}_1) = (\mathbf{r}_1^e - \mathbf{r}_0^e) + (R_{b,1}^e - R_{b,0}^e)\mathbf{l}^b,$$
   using exact stochastic cloning of `(r_0^e, θ_0^b)` at $t_0$ and marginalization after the update at $t_1$. Provides centimetre-level 1 s relative constraints that strongly observe roll, pitch, yaw, and accelerometer/gyro biases even under broadcast SPP metre-level code biases.
4. **Zero-Velocity Update (ZUPT)** & **Optional Non-Holonomic Constraints (NHC)**:
   - Conservative static detector combining IMU gyro/accel variance over a short window (e.g., `0.5 s`) with GNSS speed confirmation when available; updates $\mathbf{h}_{\mathrm{zupt}} = \mathbf{v}^e = \mathbf{0}$ (plus zero-angular-rate ZAR optional bias constraint when stationary).
   - NHC ($v_y^v = 0, v_z^v = 0$) is strictly opt-in and requires an explicit body-to-vehicle rotation $R_b^v$ (never silently assuming body == vehicle). `BodyToVehicleMountingCalibrator` supplies that rotation from straight-drive GNSS course and INS attitude.

---

### Phase 2.3 — Offline Backward RTS Smoother (`Mnemosyne` + `Penelope`)

Since NavRef's core objective is an **offline reference trajectory engine**, forward-only ESKF exhibits two unavoidable causal limitations: (a) initial yaw and bias convergence lag during the first minutes of driving, and (b) unbounded error growth across GNSS outages (such as Dec 18's 90 s underground garage) until the vehicle exits.

**Design (`include/navref/fusion/rts_smoother.hpp`)**:
- **History buffer (`FilterHistory` / `Mnemosyne`)**: Records per-step predicted and filtered `NavState` ($\hat{\mathbf{x}}_{k|k-1}, \hat{\mathbf{x}}_{k|k}$), covariances ($\mathbf{P}_{k|k-1}, \mathbf{P}_{k|k}$), state transition $\mathbf{\Phi}_{k,k-1}$, and the post-update reset Jacobian $\mathbf{G}_{\mathrm{reset},k}$ in tangent-consistent coordinates.
- **Backward manifold RTS recursion (`Penelope`)** (`mathematical-reference.md §8`):
  $$\mathbf{C}_k = \mathbf{P}_{k|k} \mathbf{\Phi}_{k+1,k}^T \mathbf{P}_{k+1|k}^{-1},$$
  $$\delta\mathbf{x}_{k|N} = \mathbf{C}_k \big(\hat{\mathbf{x}}_{k+1|N} \boxminus \hat{\mathbf{x}}_{k+1|k}\big), \qquad \hat{\mathbf{x}}_{k|N} = \hat{\mathbf{x}}_{k|k} \boxplus \delta\mathbf{x}_{k|N},$$
  $$\mathbf{P}_{k|N} = \mathbf{P}_{k|k} + \mathbf{C}_k\big(\mathbf{P}_{k+1|N} - \mathbf{P}_{k+1|k}\big)\mathbf{C}_k^T,$$
  evaluated with stable Cholesky/LDLT linear solves (no explicit matrix inversion), plus Joseph-equivalent / symmetry-verified covariance checks (`covariance_diagnostics`) and `SO(3)` tangent-space transport across large attitude corrections.
- **Validation**: Verify smoothed covariance $\mathbf{P}_{k|N} \preceq \mathbf{P}_{k|k}$ (Loewner order) at every epoch, exact agreement with batch WLS on linear-Gaussian synthetic problems, and marked drift reduction across simulated GNSS outages.
- **Implemented library**: `MnemosyneFilterHistory` and `PenelopeRtsSmoother` in `include/navref/fusion/rts_smoother.hpp`. The first implementation smooths a consistent 15D or 18D persistent state. Predicted snapshots may be taken while a TDCP clone is active; filtered snapshots require the clone to be marginalized. Synthetic tests cover batch-MAP agreement, covariance contraction, and a 60 s outage. The Dec 18 real-data RTS comparison is part of the [Dec 18 benchmark suite](dec18-benchmark.md).

---

### Phase 2.4 — Experiment CLI (`navref solve`) & Real-Data Benchmark Suite

- **Config Schema v2**: `navref_experiment` YAML config with explicit `product_mode` (`broadcast`; `precise` is rejected until a later runner wires SP3/CLK/Bias-SINEX), `clock_calibration` (load calibrated JSON or run `calibrate_tdcp_time_offset`), `ins` noise parameters, `fusion` mode (`gnss_only` / `loosely_coupled_eskf` / `loosely_coupled_rts`), and `output` trajectory export (ECEF PVA, 1-sigma uncertainty, satellite counts, NIS, outage duration, sync status, input SHA-256).
- **Implemented runner**: `navref solve --config FILE` writes `trajectory.csv`, `quality.csv`, `solve_summary.json`, and an optional `evaluation/` NAV-PVT comparison. Simulated outages are configured with `evaluation.gnss_outage_windows`. Feature ablation uses `fusion.enable_tdcp`, `fusion.enable_zupt`, `fusion.enable_zaru` and `ins.enable_nhc`.
- **Real-data benchmarks on the `261218` road test**:
  1. **Urban driving comparison vs F9K RTK Fixed (`carrSoln = 2`, 90% of Dec 18)**: Evaluate horizontal/vertical RMS, velocity accuracy, and attitude consistency (noting RTK Fixed is a cm-level engineering baseline, not certified ground truth).
  2. **Simulated GNSS outage stress tests (30 s / 60 s / 120 s masked during RTK-Fixed urban driving)**: Quantify Forward ESKF vs Backward RTS position/heading drift.
  3. **Natural 90 s underground garage outage (`t = 1331.5–1421.3 s` in Dec 18)**: Compare NavRef ESKF + ZUPT vs F9K internal DR (`fixType = 1`).
  4. **Feature ablation**: GNSS-only, ESKF, +TDCP, +ZUPT/ZARU, +NHC, +RTS on the same log.
  The operational suite, windows and frozen reference metrics are in [Dec 18 benchmark suite](dec18-benchmark.md). Dec 15 is not used for these Phase 2.4 gates.

---

## 3. Verification & Acceptance Criteria

| Sub-Phase | Required Synthetic / Unit Verification | Required Real-Data / Integration Gate |
|---|---|---|
| **2.0 (1.9d)** | Regression tests for BDS `SatH1 > 1` and Galileo `t_tm = 9.999e8`; CLI `calibrate-time` end-to-end test. | Unmodified BKG daily `BRDC00WRD_R_20263520000_01D_MN.rnx` loads cleanly; `calibrate-time` reproduces Dec 18 `+214.0 ms`. |
| **2.1** | Gravity vs Somigliana & FD gradient (`< 1e-11 s⁻²`); 1 h stationary ECEF drift `< 1e-6 m`; coning test; 15D `F/Φ/Q_d` vs Van Loan & central FD (`boxplus`/`boxminus`). | Pure open-loop INS propagation over 10 s segments of Dec 18 matches TDCP displacement to `< 5 cm` once seeded. |
| **2.2** | Synthetic closed-loop 3D driving trajectory with SPP + Doppler + TDCP + ZUPT + lever arm + injected outliers; NEES/NIS consistency (`χ²` bounds); PSD covariance check at every step. | Stable convergence on Dec 15 & Dec 18 drives (no filter divergence, smooth outlier suppression at `t = 693, 809, 1315 s`, coherent trajectory through Dec 18 garage). |
| **2.3** | Exact equivalence to batch WLS on linear-Gaussian fixture; $\mathbf{P}_{k|N} \preceq \mathbf{P}_{k|k}$ at all epochs; synthetic 60 s outage bridge test showing >5× peak error reduction vs forward ESKF. | Significant reduction of initial yaw transient and simulated 60 s urban outage drift on Dec 18 RTK-Fixed reference segments. |
| **2.4** | Schema v2 config validation, manifest provenance, deterministic re-run hash check. | `tools/run_dec18_benchmark.py` produces the Dec 18 ablation, outage and garage reference report. |

---

## 4. Open Decisions and Risks

1. **Time-anchor strategy (`calibTtag` vs wire-order)**: Confirm whether `ESF-MEAS.calibTtag` / `NAV-STATUS.msss` de-embedding stays consistent across receiver clock resets and 10 Hz vs 1 Hz RAWX configurations before adopting it as default; until verified, `calibrate_tdcp_time_offset` remains the authoritative physical offset gate.
2. **Body-to-vehicle mounting frame for NHC**: `ESF-ALG` on Dec 18 showed `24.5°` stale NVRAM yaw error at startup and repeated `yawError`/`tiltError` flags. NHC never trusts `ESF-ALG`; `BodyToVehicleMountingCalibrator` estimates $R_b^v$ from straight GNSS course after heading alignment.
3. **Thermal IMU bias walk during cold starts**: Both Dec 15 and Dec 18 exhibited `+7–10 °C` cold-start warming with observable accelerometer/gyro bias drift (`Δf ≈ 0.08–0.13 m/s²`). Bias random-walk spectral densities (`w_a`, `w_g`) must be tuned conservatively (or optionally warmed up during initial minutes) so the ESKF tracks thermal bias without over-fitting GNSS multipath.
4. **Broadcast SPP metre-level code biases vs TDCP centimetre-level increments**: Because broadcast SPP has 1–3 m slowly correlated ionospheric/multipath biases, SPP position updates must carry realistic correlated/inflated noise budgets (or soft weighting) so they anchor absolute drift without fighting the centimetre-precision TDCP velocity/attitude constraints.
