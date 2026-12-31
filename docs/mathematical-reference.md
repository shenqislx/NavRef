# NavRef Mathematical Reference

Living theoretical reference — v0.47. INS, manifold, GNSS and state lifecycle conventions are accepted. This document is the source of truth for equations, assumptions, signs, derivations, and mathematical explanations. Update it alongside algorithm code, including changes to approximations and validation. Engineering documents describe responsibilities and interfaces and link here rather than duplicating equations.

## 1. Notation and time

All vectors are columns. Frames: inertial $i$, ECEF $e$, NED $n$, ENU $u$, native sensor $s$, calibrated body $b$, vehicle $v$, antenna reference point $a$. See [engineering conventions](navigation-conventions.md).

$$
x^a=R_b^a x^b,\qquad R_c^a=R_b^aR_c^b,\qquad R_a^b=(R_b^a)^T.
$$

The skew operator satisfies $[x]_\times y=x\times y$. All angular quantities are in radians internally. Use SI units except native carrier phase (cycles) and Doppler (Hz).

GPST is stored as signed integer nanoseconds since the GPS epoch. Compute integer timestamp differences before converting to seconds. For a sensor clock counter $u$ in a valid clock segment:

$$
t=t_0+\alpha(u-u_0).
$$

$\alpha$ is seconds per tick (or nanoseconds per tick if $t$ is expressed in nanoseconds); use consistent units and round only on the final conversion. Clock offset and scale are identified from valid timing anchors, not packet arrival order. Clock resets and ambiguous counter wraps require segment boundaries.

### Implemented GPST arithmetic and clock mapping (Phase 0.3)

Let $W=604800\cdot10^9$ ns. For integer GPST $t$, use Euclidean division $w=\lfloor t/W\rfloor$, $u=t-wW$, with $0\le u<W$. This also defines canonical week/TOW before the GPS epoch. Absolute times and duration subtraction are checked signed int64 operations. Convert differences to seconds only after integer subtraction. Full week numbers are required; rollover disambiguation and UTC/leap-second conversion are not implemented.

Chronos evaluates the affine model using a local tick difference and a double-precision scale, rounds to nearest nanosecond (ties away from zero), then adds the integer result to the integer reference epoch. Both the relative tick count and rounded duration are restricted to the exact integer range of double (magnitude at most $2^{53}$); re-anchor longer segments. This avoids absolute-epoch rounding but does not guarantee physical timing accuracy or eliminate floating multiplication error. Scale estimation, uncertainty, segment validation and unwrapping remain future work.

Code: gnss_time.cpp and chronos_clock_mapper.cpp. Tests: gnss_time_test.cpp (GPS week boundary, signed range, overflow, affine mapping and rounding).

For instantaneous IMU rate samples at $t_0,t_1$, interpolate at an intervening measurement time $t_m$:

$$
\eta=\frac{t_m-t_0}{t_1-t_0},\qquad
z_m=(1-\eta)z_0+\eta z_1.
$$

The two subinterval durations sum to the original duration. For a piecewise linear rate, trapezoidal integration conserves its integral under this split. This does not imply that finite rotations commute or that discrete sample errors in the two segments are independent. Interval-average or integrated measurements require different semantics. See [data pipeline](data-pipeline.md).

### Atlas coordinate transformations (Phase 0.4)

Atlas uses the WGS84 reference ellipsoid: semi-major axis $a=6378137$ m, inverse flattening $1/f=298.257223563$, $b=a(1-f)$, $e^2=f(2-f)$. The nominal WGS84 Earth rotation and gravitational parameter constants are $7.292115\times10^{-5}$ rad/s and $3.986004418\times10^{14}$ m cubed/s squared; constellation-specific orbit models may require their own constants. Reference: NGA WGS 84 defining parameters. No geoid model or realization/epoch transformation is implied.

For geodetic latitude $\phi$, longitude $\lambda$ and ellipsoidal height $h$,

$
N(\phi)=\frac{a}{\sqrt{1-e^2\sin^2\phi}},\qquad
r^e=\begin{bmatrix}
(N+h)\cos\phi\cos\lambda\\
(N+h)\cos\phi\sin\lambda\\
(N(1-e^2)+h)\sin\phi
\end{bmatrix}.
$

The inverse uses $p=\operatorname{hypot}(x,y)$, $\lambda=\operatorname{atan2}(y,x)$ and solves

$
\phi=\operatorname{atan2}(z+e^2N(\phi)\sin\phi,p).
$

This follows by eliminating $h$ from the forward equations. Initialize with $\operatorname{atan2}(z,p(1-e^2))$, iterate at most 30 times, and require a latitude change at most $10^{-14}$ radians. Recover height by projecting onto the ellipsoid normal, avoiding division by cosine near the poles:

$
h=p\cos\phi+z\sin\phi-a\sqrt{1-e^2\sin^2\phi}.
$

On the exact polar axis use latitude plus/minus pi/2, longitude zero (arbitrary), and height $|z|-b$. Reject inverse inputs with radius below $a/2$ or non-finite radius; deep interior geodesy is not supported. Forward conversion accepts finite canonical angles and finite heights but is not claimed globally invertible for deeply negative heights. These routines target navigation-scale inputs, not arbitrary extreme floating-point magnitudes.

At an explicit geodetic origin $r_0^e$,

$
R_e^u=
\begin{bmatrix}
-\sin\lambda&\cos\lambda&0\\
-\sin\phi\cos\lambda&-\sin\phi\sin\lambda&\cos\phi\\
\cos\phi\cos\lambda&\cos\phi\sin\lambda&\sin\phi
\end{bmatrix},\qquad
R_e^n=\begin{bmatrix}0&1&0\\1&0&0\\0&0&-1\end{bmatrix}R_e^u.
$

Local position is $r^u=R_e^u(r^e-r_0^e)$; its inverse is $r^e=r_0^e+(R_e^u)^Tr^u$. For a free vector such as velocity, apply only the rotation, without translation. A fixed local frame is not a moving navigation frame; no transport-rate term is implemented here. At a pole the explicitly supplied origin longitude defines the local axes.

Code: atlas.hpp, atlas.cpp, physical_constants.hpp. Tests: atlas_test.cpp (equator/poles, round trips, local-frame orientation and rejection of invalid inputs).

## 2. SO(3) and state manifold

Define $\operatorname{Exp}(\phi)=\exp([\phi]_\times)$ and $\operatorname{Log}$ as the principal rotation vector (not globally unique at angle $\pi$). Use Hamilton unit quaternions, scalar-first serialization, with the body-to-ECEF rotation direction. Eigen's coeffs() storage is scalar-last.

The nominal INS state belongs to a product of Euclidean spaces and SO(3):

$$
x=(r^e,v^e,R_b^e,b_g^b,b_a^b).
$$

The 15-dimensional tangent vector is

$$
\delta x=(\delta r^e,\delta v^e,\delta\theta^b,\delta b_g^b,\delta b_a^b).
$$

Use right perturbations, true = nominal boxplus error. Euclidean blocks add or subtract; the rotation block is

$$
R\boxplus d=R\operatorname{Exp}(d),\qquad
R_1\boxminus R_2=\operatorname{Log}(R_2^TR_1).
$$

The operations express local mathematical semantics, not a requirement for a universal estimator class. The state difference is locally defined and must respect state identity and tangent frame. Discrete integer ambiguity decisions are not continuous manifold coordinates.

Numerical measurement Jacobian in local coordinates:

$$
H_{:,j}\approx\frac{h(x\boxplus\epsilon e_j)-h(x\boxplus(-\epsilon e_j))}{2\epsilon}.
$$

For SO(3), with $A=[\phi]_\times$ and $\theta=\|\phi\|$,

$$
J_r(\phi)=I-\frac{1-\cos\theta}{\theta^2}A+
\frac{\theta-\sin\theta}{\theta^3}A^2.
$$

Use a series near zero. This follows from the first-order identity $\operatorname{Exp}(\phi+\epsilon)\approx\operatorname{Exp}(\phi)\operatorname{Exp}(J_r(\phi)\epsilon)$.

### SO(3) implementation (Phase 0.4)

For $\theta=\|\phi\|$, the Hamilton quaternion exponential is

$
q(\phi)=\left(\cos(\theta/2),\frac{\sin(\theta/2)}{\theta}\phi\right).
$

For $\theta<10^{-4}$ rad evaluate the scalar part and vector coefficient with fourth-order Taylor expansions: $1-\theta^2/8+\theta^4/384$ and $1/2-\theta^2/48+\theta^4/3840$. Normalize the result. For logarithm, choose the equivalent quaternion sign with nonnegative scalar part; at exact zero scalar choose a lexicographically positive vector part. With $s=\|q_v\|$,

$
\operatorname{Log}(q)=2\operatorname{atan2}(s,q_w)q_v/s.
$

Use $2q_v$ for $s<10^{-12}$. The principal logarithm is discontinuous across the pi branch cut; tests do not assume global differentiability there. Reject nonfinite quaternions or norm deviations greater than $10^{-10}$; normalize only accepted small drift. This is a numerical input policy, not a sensor accuracy threshold.

For the right Jacobian use the series coefficients $1/2-\theta^2/24+\theta^4/720$ and $1/6-\theta^2/120+\theta^4/5040$ multiplying $-A$ and $A^2$ below $10^{-4}$ radians. Otherwise use the unit-axis skew matrix $B=A/\theta$ and

$
J_r=I-\frac{2\sin^2(\theta/2)}{\theta}B+
\left(1-\frac{\sin\theta}{\theta}\right)B^2.
$

This avoids forming a large squared rotation-vector matrix and reduces cancellation in the first coefficient. NavState boxplus/boxminus implement the product manifold with the accepted 15D ordering; default construction is a numerical placeholder, not a valid navigation fix. The reset Jacobian is identity except for the attitude right-Jacobian block, and can be used to transform all cross-covariance blocks.

The central-difference helper accepts a separate positive step in each tangent coordinate, with units and scale chosen by the caller. Very small steps can be lost to finite precision in large ECEF coordinates; check convergence over multiple step sizes. It does not silently assume differentiability at branch cuts or validity boundaries.

Code: so3.cpp, nav_state.cpp, numerical.cpp. Tests: so3_test.cpp, nav_state_test.cpp (including right Jacobian central differences and the lever-arm attitude Jacobian). No full INS propagation or ESKF is implemented.

### Covariance diagnostics

The diagnostic checks $\max_{ij}|P_{ij}-P_{ji}|$ against an absolute plus relative tolerance scaled by the largest coefficient magnitude. The minimum eigenvalue is computed from $(P+P^T)/2$ for diagnostics only, with a separate tolerance scaled by the largest absolute eigenvalue. The PSD flag requires both accepted symmetry and minimum eigenvalue at least minus the tolerance. Singular PSD is allowed; asymmetry or indefiniteness is reported, never repaired. Covariances mixing physical units should be rescaled by a physically meaningful coordinate scaling before interpreting global numerical tolerances. Tests include singular, indefinite and asymmetric examples.

## 3. ECEF inertial mechanization

Let $R=R_b^e$, $\Omega=[\omega_{ie}^e]_\times$, $\omega_{ie}^e=(0,0,\omega_E)^T$. Use constant nominal Earth rotation initially. Gyro measures body relative to inertial; accelerometer measures specific force.

$$
\omega=\omega_m^b-b_g^b,\qquad f=f_m^b-b_a^b.
$$

$$
\dot r=v,\qquad \dot v=Rf+g^e(r)-2\Omega v,\qquad
\dot R=R[\omega]_\times-\Omega R.
$$

Derivation: transforming the inertial acceleration into a rotating Earth-fixed frame contributes Coriolis and centrifugal terms. Effective gravity is

$$
g^e(r)=\gamma^e(r)-\Omega^2 r,
$$

where $\gamma^e$ is gravitational attraction. Do not count centrifugal acceleration twice. The selected gravity model and its gradient must agree.

For constant corrected body angular rate and Earth rotation in an interval, the solution of the attitude ODE is

$$
R_{k+1}=\operatorname{Exp}(-\omega_{ie}^e\Delta t)R_k\operatorname{Exp}(\omega\Delta t).
$$

This follows by removing the left Earth rotation with an integrating factor; it is not a complete translational integration algorithm. Midpoint integration is the proposed initial translational baseline. Validate against analytic and higher-order numerical results. A noiseless stationary Earth-fixed sensor satisfies $\omega=R^T\omega_{ie}^e$ and $f=-R^Tg^e$.

## 4. INS error propagation

Measurement models: $\omega_m=\omega_{\rm true}+b_{g,\rm true}+n_g$, $f_m=f_{\rm true}+b_{a,\rm true}+n_a$. Biases follow random walks initially.

From $R_{\rm true}=R\operatorname{Exp}(\delta\theta)\approx R(I+[\delta\theta]_\times)$,

$$
\delta(Rf)=-R[f]_\times\delta\theta-R\delta b_a-Rn_a.
$$

Linearize gravity using $\Gamma=\partial g^e/\partial r^e$. Differentiating $R^TR_{\rm true}$ cancels the common left Earth rotation, giving the local attitude dynamics. Thus

$$
\begin{aligned}
\delta\dot r&=\delta v,\\
\delta\dot v&=\Gamma\delta r-2\Omega\delta v-R[f]_\times\delta\theta-R\delta b_a-Rn_a,\\
\delta\dot\theta&=-[\omega]_\times\delta\theta-\delta b_g-n_g,\\
\delta\dot b_g&=w_g,\quad\delta\dot b_a=w_a.
\end{aligned}
$$

In the accepted tangent ordering,

$$
F=\begin{bmatrix}
0&I&0&0&0\\
\Gamma&-2\Omega&-R[f]_\times&0&-R\\
0&0&-[\omega]_\times&-I&0\\
0&0&0&0&0\\
0&0&0&0&0
\end{bmatrix},\qquad
L=\begin{bmatrix}
0&0&0&0\\
-R&0&0&0\\
0&-I&0&0\\
0&0&I&0\\
0&0&0&I
\end{bmatrix}.
$$

Noise ordering is $(n_a,n_g,w_g,w_a)$. The baseline excludes scale/misalignment states and gravity uncertainty. With continuous spectral density $Q_c$, define $S=LQ_cL^T$. For frozen linearization,

$$
\Phi=e^{F\Delta t},\qquad Q_d=\int_0^{\Delta t}e^{F\tau}Se^{F^T\tau}\,d\tau.
$$

Van Loan reference calculation:

$$
\exp\left(\begin{bmatrix}F&S\\0&-F^T\end{bmatrix}\Delta t\right)
=\begin{bmatrix}\Phi&B\\0&\Phi^{-T}\end{bmatrix},\qquad Q_d=B\Phi^T.
$$

The covariance propagation is $P^-=\Phi P^+\Phi^T+Q_d$; preserve INS/GNSS cross-covariance using the full transition. Continuous noise density is not sampled measurement variance. Approximate discretization must be documented and compared with the reference.

### Implemented ECEF gravity, strapdown mechanization and 15-state error model (Phase 2.1)

- **WGS-84 $J_2$ effective gravity and symmetric analytic gradient** (`include/navref/ins/gravity.hpp`, `src/ins/gravity.cpp`): Uses $J_2 = 1.08262982131292\times 10^{-3}$, $\mu = 3.986004418\times 10^{14}\ \mathrm{m^3/s^2}$, $a = 6378137\ \mathrm{m}$, and $\omega_E = 7.292115\times 10^{-5}\ \mathrm{rad/s}$ from potential $V(r,z) = \frac{\mu}{r}[1 - \frac{1}{2}J_2(a/r)^2(3z^2/r^2 - 1)]$, writing $\boldsymbol{\gamma}^e = A(r,z)\mathbf{r}^e + B(r)z\mathbf{e}_z$ with $A = -\mu r^{-3} - \frac{3}{2}\mu J_2 a^2 r^{-5} + \frac{15}{2}\mu J_2 a^2 z^2 r^{-7}$, $B = -3\mu J_2 a^2 r^{-5}$, and adding centrifugal acceleration $-\Omega^2\mathbf{r}^e = [\omega_E^2 x,\; \omega_E^2 y,\; 0]^T$ once. The exact symmetric gradient is $\Gamma = A I_3 + \frac{1}{r}\frac{\partial A}{\partial r}\mathbf{r}^e(\mathbf{r}^e)^T + \frac{\partial A}{\partial z}(\mathbf{r}^e\mathbf{e}_z^T + \mathbf{e}_z(\mathbf{r}^e)^T) + B\mathbf{e}_z\mathbf{e}_z^T + \mathrm{diag}(\omega_E^2,\omega_E^2,0)$.
- **Two-sample coning/sculling increments and ECEF strapdown mechanization** (`imu_increment.hpp`, `mechanization.hpp`): Explicitly distinguishes instantaneous rate samples (`ImuRateSample`, gated by `ClockSyncStatus::PhysicalOffsetCalibrated`, segment continuity, and `max_dt_s`) from integrated increments (`ImuIncrement`). Over $[t_0, t_1]$ with bias-corrected rates $\boldsymbol{\omega}_0,\boldsymbol{\omega}_1$ and $\mathbf{f}_0,\mathbf{f}_1$, the coning-corrected rotation increment is $\Delta\boldsymbol{\theta}^b = \frac{1}{2}(\boldsymbol{\omega}_0+\boldsymbol{\omega}_1)\Delta t + \frac{1}{12}(\boldsymbol{\omega}_0\times\boldsymbol{\omega}_1)\Delta t^2$, and the exact piecewise-linear midpoint-frame ($b_{\mathrm{mid}}$) specific-force velocity increment is $\Delta\mathbf{v}_f^{b_{\mathrm{mid}}} = \Delta\mathbf{v}_{\mathrm{raw}} + \frac{1}{12}(\boldsymbol{\omega}_0\times\mathbf{f}_1 + \mathbf{f}_0\times\boldsymbol{\omega}_1)\Delta t^2$ (absorbing the full finite-rotation term identically into $\operatorname{Exp}(\frac{1}{2}\Delta\boldsymbol{\theta}^b)$ without second-order truncation). Rotating into ECEF via exact midpoint attitude $R_{b,\mathrm{mid}}^e = \operatorname{Exp}(-\frac{1}{2}\boldsymbol{\omega}_{ie}^e\Delta t)\,R_{b,0}^e\,\operatorname{Exp}(\frac{1}{2}\Delta\boldsymbol{\theta}^b)$ preserves the stationary Earth-fixed invariant to $< 10^{-3}\ \mathrm{m}$ ($< 10^{-6}\ \mathrm{m/s}$, double-precision quaternion rounding floor) over 1 h, followed by two-step midpoint gravity/Coriolis velocity and trapezoidal position updates.
- **15-state error model and Van Loan discretization** (`error_model.hpp`, `error_model.cpp`): Builds $(F, L, Q_c, S)$ with optional first-order Gauss-Markov bias correlation times ($\tau_g, \tau_a \ge 0$) in exact `NavState` tangent order. Discretizes via either `VanLoanExact` (30×30 scaling-and-squaring Padé(13,13) matrix exponential) or `FastSecondOrder` (third-order Taylor $\Phi$ with exact `so3::exp(-w*dt)` attitude block and symmetric trapezoidal $Q_d = \frac{1}{2}(\Phi S \Phi^T + S)\Delta t$), verified against central finite differences of `propagate_ins_step` via `boxplus`/`boxminus`.

Code: `src/ins/gravity.cpp`, `src/ins/imu_increment.cpp`, `src/ins/mechanization.cpp`, `src/ins/error_model.cpp`. Tests: `tests/ins/gravity_test.cpp`, `tests/ins/mechanization_test.cpp`, `tests/ins/error_model_test.cpp`.

## 5. Innovation, injection and reset

Let $y=h(x_{\rm true})+n$. Define

$$
r=y-h(x),\quad H=\left.\frac{\partial h(x\boxplus\delta)}{\partial\delta}\right|_0,
\quad r\approx H\delta+n.
$$

For an optimizer residual $y-h(x)$ the derivative is $-H$. Keep signs explicit. With independent prior error and measurement noise and zero prior error mean,

$$
K=PH^T(HPH^T+R_m)^{-1},\quad d=Kr.
$$

Here $R_m$ denotes measurement covariance, distinct from a rotation matrix. Use linear solves, not explicit inverses. Joseph covariance update:

$$
P_{\rm post}=(I-KH)P(I-KH)^T+KR_mK^T.
$$

Inject $x^+=x\boxplus d$. For a residual attitude error $\epsilon$ around the estimated correction,

$$
\operatorname{Log}(\operatorname{Exp}(-d_\theta)\operatorname{Exp}(d_\theta+\epsilon))
\approx J_r(d_\theta)\epsilon.
$$

Therefore the reset Jacobian has attitude block $J_r(d_\theta)\approx I-\tfrac12[d_\theta]_\times$ and identity on additive blocks. Reset the error mean and transform the entire posterior covariance:

$$
P^+=G_{\rm reset}P_{\rm post}G_{\rm reset}^T.
$$

The derivation assumes additive coordinates for the pre-reset correction. Other state reparameterizations need their own mappings.

## 6. Rigid antenna lever arm

The nominal state reference point is the IMU origin. Let $l^b$ point from the IMU to the GNSS antenna reference point.

$$
r_a=r+Rl^b,\quad \omega_{eb}^b=\omega-R^T\omega_{ie}^e,\quad
v_a=v+R(\omega_{eb}^b\times l^b).
$$

Position follows rigid translation; velocity is its Earth-fixed time derivative. Equivalently $v_a=v+R(\omega\times l^b)-\Omega Rl^b$. Position Jacobians are $I,-R[l^b]_\times,R$ with respect to position, right attitude error and lever arm. Velocity Jacobians (holding measured gyro fixed):

$$
\begin{aligned}
\frac{\partial v_a}{\partial v}&=I,\\
\frac{\partial v_a}{\partial\delta\theta}&=-R[\omega\times l^b]_\times+\Omega R[l^b]_\times,\\
\frac{\partial v_a}{\partial\delta b_g}&=R[l^b]_\times,\\
\frac{\partial v_a}{\partial\delta l}&=R[\omega]_\times-\Omega R.
\end{aligned}
$$

Gyro noise may be shared with state propagation; do not assume its induced velocity measurement noise is independent without justification. Antenna phase-center corrections may depend on frequency. Mounting rotations are distinct from dynamic attitude.

### Implemented alignment and loosely coupled GNSS/INS ESKF (Phase 2.2)

- **State layout & stochastic cloning** (`include/navref/fusion/loosely_coupled_eskf.hpp`, `src/fusion/loosely_coupled_eskf.cpp`): Core 15D ECEF `NavState` tangent $[\delta\mathbf{r}^e,\;\delta\mathbf{v}^e,\;\delta\boldsymbol{\theta}^b,\;\delta\mathbf{b}_g^b,\;\delta\mathbf{b}_a^b]^T$, optional 3D online body-frame antenna lever arm $\delta\mathbf{l}^b$ (indices 15–17, optional random walk), and transient 6D stochastic-cloned TDCP anchor pose $[\delta\mathbf{r}_0^e,\;\delta\boldsymbol{\theta}_0^b]^T$ augmented via $P_{\mathrm{aug}} = \begin{bmatrix} P & P J_{\mathrm{clone}}^T \\ J_{\mathrm{clone}} P & J_{\mathrm{clone}} P J_{\mathrm{clone}}^T \end{bmatrix}$ at $t_0$ and marginally removed after updating at $t_1$. Local-NED initial tilt/yaw prior covariance $P_\theta^n = \operatorname{diag}(\sigma_{\mathrm{tilt}}^2,\sigma_{\mathrm{tilt}}^2,\sigma_{\mathrm{yaw}}^2)$ maps into right-local body tangent space via $P_\theta^b = (R_b^n)^T P_\theta^n R_b^n$.
- **Alignment & static detection**: `align_coarse_leveling` aligns stationary mean specific force $-\bar{\mathbf{f}}^b/\|\bar{\mathbf{f}}^b\|$ exactly to local WGS-84 plumb-line down $\mathbf{g}^e/\|\mathbf{g}^e\|$ (using `atan2` shortest-arc plumb correction) and seeds $\mathbf{b}_g^b = \bar{\boldsymbol{\omega}}^b - (R_b^e)^T \boldsymbol{\omega}_{ie}^e$. `align_kinematic_yaw_from_acceleration` solves mounting-agnostic 2D Kabsch heading alignment from matched leveled IMU and NED GNSS velocity increments without relying on receiver NVRAM `ESF-ALG`. `TwoStageInsAligner` runs stage-1 yaw-zero leveling, then open-loop propagates that leveled state and accepts Kabsch yaw only after the configured pair count, motion span and coherence gates. If the static IMU window ends before the GNSS epoch, the first motion cover interpolates an IMU sample onto that epoch before propagation. The completed result reports the completing-epoch GNSS position and velocity with the yaw-corrected attitude. `detect_static_window` combines IMU gyro/accel dispersion, mean angular rate, WGS-84 gravity magnitude residual, and optional GNSS speed confirmation.
- **Staged calibration and mounting**: Until heading converges, `LooselyCoupledEskf` may freeze accelerometer-bias and lever-arm Kalman injection by zeroing those gain rows. `apply_heading_alignment` replaces yaw while keeping the current roll/pitch and resets local-NED yaw covariance; a failed covariance check leaves the previous state and covariance unchanged. `BodyToVehicleMountingCalibrator` estimates $R_b^v$ on straight GNSS course: vehicle $x$ follows horizontal velocity, $z$ follows local down, $y=z\times x$, and $R_b^v=(R_v^n)^T R_b^n$. NHC remains opt-in and is applied only after an explicit mounting rotation is available.
- **Pure measurement models & unified robust update**: `build_gnss_position_model`, `build_gnss_velocity_model`, `build_tdcp_displacement_model`, `build_zupt_model`, `build_zaru_model` (Earth-rate-aware $\mathbf{h}_{\mathrm{zaru}} = (R_b^e)^T\boldsymbol{\omega}_{ie}^e + \mathbf{b}_g^b$ with $\partial\mathbf{h}/\partial\delta\boldsymbol{\theta}^b = [(R_b^e)^T\boldsymbol{\omega}_{ie}^e]_\times$), and opt-in `build_nhc_model` (requiring explicit body-to-vehicle rotation $R_b^v$ and optional vehicle lever arm $\mathbf{l}_v^b$, projecting lateral/vertical velocity $S_{\mathrm{nhc}} R_b^v [(R_b^e)^T\mathbf{v}^e + (\boldsymbol{\omega}^b - (R_b^e)^T\boldsymbol{\omega}_{ie}^e)\times\mathbf{l}_v^b]$) all return `(innovation, H, R_m)` and share the unified Joseph-form update (`apply_measurement_model`) with continuous robust weighting (`None`, `Huber`, `SmoothHuber`, `StudentT`), optional chi-squared gate, and full-state `SO(3)` right-Jacobian covariance reset across both active and cloned attitude blocks. Multi-step `propagate_to` splits IMU boundary intervals via `ins::interpolate_imu_rate`, rolls back atomically on any gap/uncalibrated-time violation, and accumulates composite $(\Phi_{15}, Q_{d,15})$ for Phase 2.3 RTS smoothing.

Code: `src/fusion/loosely_coupled_eskf.cpp`. Tests: `tests/fusion/loosely_coupled_eskf_test.cpp` (finite-difference Jacobian verification across all 6 models, closed-loop 3D driving NEES/NIS/PSD consistency, outlier suppression, NHC, and Van Loan agreement).

## 7. GNSS observations — accepted baseline

### 7.1 Geometry and clocks

Use reception time $t_r$ and transmission time $t_s$. Compute satellite state at transmission and express it in reception-time ECEF:

$$
\tilde r_s=\operatorname{Exp}(-\omega_{ie}^e(t_r-t_s))r_s(t_s),\quad
\rho=\|\tilde r_s-r_a(t_r)\|,\quad
u=\frac{\tilde r_s-r_a}{\rho}.
$$

Iterate transmit time and account for receiver/satellite clock conventions. Do not apply an extra first-order Sagnac correction if this rotation is already used. Satellite clock models include the required relativistic correction and signal-dependent bias handling appropriate to the ephemeris product; avoid double counting. Coordinate/time scale transformations are explicit.

For constellation $q$, define a receiver clock state in meters:

$$
b_r^q=b_r^{GPS}+\beta_q,\qquad \beta_{GPS}=0.
$$

If GPS is absent, explicitly choose an active reference or estimate observable per-system clocks; avoid an unobservable common clock plus unconstrained ISBs. ISBs may include inter-system receiver hardware effects after time-scale normalization. Treat clock drift and ISB drift according to data observability, not automatically identical.

### Signal catalog implementation (Phase 0.3)

Nominal carrier frequency is catalogued by constellation, band and tracking code. For GLONASS FDMA, $f=f_0+k\Delta f$, with the initial supported channel range $-7\le k\le6$. G1 uses $f_0=1602$ MHz and $\Delta f=0.5625$ MHz; G2 uses $1246$ MHz and $0.4375$ MHz. A missing or unsupported channel yields no wavelength; CDMA signals reject an extraneous FDMA channel. Use $\lambda=c/f$ with exact SI $c=299792458$ m/s. Code: signal_id.cpp. Tests: observations_test.cpp. Reference: [IGS RINEX 4.02 observation code tables](https://files.igs.org/pub/data/format/rinex_4.02.pdf). The catalog is intentionally partial, and decoder mappings must be verified separately.

Galileo E5a I/Q, BeiDou B2a Data/Pilot, and ordinary QZSS L5 I/Q share the nominal carrier at 1176.45 MHz; BeiDou B3I uses 1268.52 MHz. Equal carrier frequency does not make tracking codes or constellation-specific biases interchangeable. BeiDou B2a data and pilot map to RINEX suffixes 5D and 5P, respectively, and use the corresponding Data/Pilot C++ identifiers. Legacy BeiDou B2I (7I) is intentionally unsupported in NavRef; this does not affect Galileo E5b at the same nominal carrier frequency. See the [GNSS conventions](gnss-conventions.md#extended-signal-catalog) for the explicit new mappings. Tests: ExtendedSignalsRoundTripWithNominalFrequencies and B2aDataAndPilotUseDistinctRinexCodes, and RemovedLegacyBeidouB2iIsNotRecognized in observations_test.cpp.

### 7.2 Undifferenced, uncombined observation equations

For satellite $s$, signal $j$ in constellation $q$, use native code $P$ (m), phase $\varphi$ (cycles), wavelength $\lambda_j=c/f_j$, phase range $L_j=\lambda_j\varphi_j$ (m).

$$
\begin{aligned}
P_j^s&=\rho+b_r^q-b_s+T^s+I_j^s+B_{P,j}^s+\epsilon_P,\\
L_j^s&=\rho+b_r^q-b_s+T^s-I_j^s+\lambda_jN_j^s+B_{L,j}^s+\epsilon_L.
\end{aligned}
$$

$B_P,B_L$ are net signal-dependent bias/correction terms under the selected convention (including applicable antenna and phase-windup corrections). First-order ionosphere has opposite sign for group delay and phase advance, $I_j\propto f_j^{-2}$. A raw undifferenced phase ambiguity cannot in general be fixed as an integer without a consistent phase-bias model; track continuous phase arcs.

Doppler convention after decoding: range rate observation $D_m=-\lambda_jD_{Hz}$. For the initial approximate prediction,

$$
h_D\approx u^T(v_s-v_a)+\dot b_r^q-\dot b_s+\dot T-\dot I_j+\dot B_L.
$$

Here satellite velocity must be consistent with the geometry convention. The exact derivative of corrected geometry includes transmit-time and Earth-rotation dependencies; do not present the approximation as an exact derivative. Validate against numerical differentiation and real receiver data. Receiver-specific Doppler sign is verified at ingestion.

With fixed satellite state and corrections, geometric position sensitivity is $-u^T$, and attitude sensitivity via lever arm is $u^TR[l^b]_\times$. Clock sensitivity is +1. Include state-dependent corrections and transmit-time derivatives when required and document approximations.

### 7.3 Differencing

Construct single differences rover minus base, then double differences target satellite minus reference satellite within a compatible constellation/signal group. With stacked raw observations $y$, predictions $h$, Jacobian $H$ and full measurement covariance $R_m$, define a differencing matrix $A$:

$$
y_d=Ay,\qquad h_d=Ah,\qquad H_d=AH,\qquad R_d=AR_mA^T.
$$

Differencing is an observation-composition operation; the shared physical prediction is unchanged. Satellite clocks cancel only to the modeled degree (e.g. account for different transmit times), and same-system receiver clocks cancel in synchronized double differences. Differential atmospheric and hardware terms need modeling. Base position and time alignment are explicit.

For independent equal-variance undifferenced measurements with variance $\sigma^2$ at both receivers, same-reference double differences have diagonal $4\sigma^2$ and off-diagonal $2\sigma^2$. In general use the full covariance. For correlated observations or rank-deficient transformations use a rank-aware factorization; do not invert a singular covariance.

A phase double-difference ambiguity is integer only under compatible signals, continuous arcs and appropriate hardware bias handling. GLONASS FDMA wavelength/inter-frequency biases require dedicated treatment; exclude unsupported cases from the initial fixing baseline. Changing the reference satellite requires a consistent ambiguity basis transformation and covariance/cross-covariance mapping, or explicit reinitialization.

The Phase 4.3 float RTK epoch solver predicts each undifferenced range as geometric range minus the satellite-clock correction, then forms the same double differences on predictions and observations. Code residuals are observed minus predicted double-difference range. Phase residuals are observed double-difference phase in metres minus predicted range minus a float ambiguity state in metres. The state is rover ECEF position and one float ambiguity per retained double-difference phase. The known base position is held fixed. Atmosphere and hardware biases are neglected in this first slice. A signal group prefers a reference satellite that has every enabled observable, and falls back to a code-only or phase-only reference when no complete reference exists, so unresolved half-cycles do not discard usable code rows. If the selected reference changes between iterations, float ambiguities are remapped by $n_i^{(q)}=n_i^{(r)}-n_q^{(r)}$ when the new reference was present in the previous basis; otherwise that group is reinitialized. The solve succeeds only when the position increment meets the configured tolerance; exhausted iterations return non-convergence.

### RAWX decoding scales (Phase 1.2)

Receiver-reported RAWX code, carrier phase and Doppler remain in meters, cycles and Hz, respectively. Positive Doppler denotes approach; the existing range-rate convention is $-\lambda D$. Let $n_p,n_\phi,n_D$ be the low four bits of the respective receiver uncertainty fields. Decode

$$
\sigma_p=0.01\,2^{n_p}\;\mathrm{m},\qquad
\sigma_\phi=0.004\,n_\phi\;\mathrm{cycles},\qquad
\sigma_D=0.002\,2^{n_D}\;\mathrm{Hz}.
$$

Phase uncertainty code 15 is unavailable. Code zero represents a reported zero phase uncertainty, not an admissible positive weighting variance. These are receiver indicators, not calibrated measurement covariances. No phase correction or new cycle-slip inference is performed. For the local receiver time label, round seconds of week to integer nanoseconds before adding the GPS week boundary; time quality remains Approximate, not calibrated. See GNSS conventions and data pipeline for the exact source-policy details.

### RAWX receiver-applied corrections

The F9 LAP 1.50 RAWX specification (Section 3.17.6.1, pp. 168–169) describes pseudorange output with the receiver's internal GLONASS inter-frequency-channel calibration already applied. Reported code and phase also include the receiver's clock resets, and subHalfCyc identifies a half-cycle subtraction already made to phase. Preserve the reported values. Do not apply those same channel-delay, clock-reset or half-cycle corrections a second time in observation models or preprocessing. Residual hardware biases, including receiver-dependent GLONASS biases in differential processing, may still require separately justified models or calibration. Retain reset and half-cycle flags for clock-state/arc continuity decisions; a reset flag alone does not quantify a clock jump or prove a phase slip. These conventions apply to this RAWX source, not automatically to other receivers or observation formats. See the linked interface description in GNSS conventions.

### GPS LNAV input time and units (Phase 1.3)

The GPS clock epoch $t_{oc}$ is a Gregorian calendar label in GPST. Let $d$ be the integer number of days since 1980-01-06, and $h,m,s$ the GPS hour, minute and second (no UTC leap seconds):

$$
t_{oc,\mathrm{ns}}=(86400d+3600h+60m+s)10^9.
$$

The ephemeris epoch $t_{oe}$ uses the continuous GPS week $w$ and the file's seconds-of-week value $T_{oe}$:

$$
t_{oe,\mathrm{ns}}=w\,(604800\cdot10^9)+\operatorname{round}(T_{oe}10^9).
$$

Do not substitute TOC for TOE or infer a modulo-1024 week. The GPS LNAV table's message transmission time is an adjusted seconds value relative to the same week (possibly outside the canonical week); this is separate from the satellite signal transmit time $t_s$ in Section 7.1. The decoder preserves its relative value and absolute time when known. Blank and standard sentinel transmission fields are absent; a known zero is valid. Fit interval is retained in hours; blank/legacy zero is absent, not a chosen default. RINEX angles are already radians; retain $\sqrt A$ in $\sqrt{\mathrm m}$, clock coefficients in seconds-based units and TGD in seconds. Do not apply TGD during parsing. Orbit and clock equations, the relativistic term, signal-specific clock corrections, and selection windows are the Oracle section below.

References: [RINEX 3.05 Table A6](https://files.igs.org/pub/data/format/rinex305.pdf), [RINEX 4.02 Table A9 and Section 6.11](https://files.igs.org/pub/data/format/rinex_4.02.pdf).

### GPS modern navigation and signal code biases (Phase 1.3.2)

For RINEX GPS CNAV/CNV2, the orbit reference time equals the clock reference time, $t_{oe}=t_{oc}$. The data prediction time is independent:

$$
t_{op,\mathrm{ns}}=WN_{op}\,(604800\cdot 10^9)+\operatorname{round}(T_{op}10^9).
$$

The message transmission time is instead relative to the week containing $t_{oc}$; $WN_{op}$ must not be substituted for that week. Preserve both time labels. The modern orbit includes $\dot A$ in m/s and $\Delta\dot n_0$ in rad/s², with $\sqrt{A_0}$ in $\sqrt{\mathrm m}$. Do not interpret the first orbit-row field as IODE or treat the data prediction epoch as the orbit epoch. URAI fields are indices, not meter-valued LNAV SV accuracy. Modern orbit evaluation is deferred to Oracle.

With the broadcast GPS clock $\Delta t_s$ (including relativistic correction, excluding signal code bias), the single-frequency code clock for the civil signals with a corresponding ISC is

$$
\Delta t_{s,j}=\Delta t_s-T_{GD}+ISC_j.
$$

Equivalently, retain a common clock in the physical model and add the following satellite code term to predicted pseudorange:

$$
B_{P,j}^{s}=c(T_{GD}-ISC_j).
$$

Use exactly one convention, never both. This is a code group-delay correction, not a carrier-phase bias model. For L1 C/A and L5 I or Q, use the respective signal ISC, not a frequency-squared scaling of TGD. For a dual-frequency L1/L5 ionosphere-free combination, with $\gamma=f_1^2/f_5^2$, the corresponding code bias is

$$
B_{P,IF}^{s}=c\left(T_{GD}-\frac{\gamma ISC_1-ISC_5}{\gamma-1}\right).
$$

Do not assume that a missing ISC is zero or that combining two frequencies removes all hardware bias. LNAV TGD-only L1 C/A is a separately documented baseline approximation; future bias selection must preserve source, time, signal and clock-reference compatibility. Do not combine broadcast and precise OSB/DCB corrections without reconciling their reference conventions. The parser does not apply these equations or establish eligibility of the data. RAWX satellite group-delay corrections are provisionally modeled as unapplied pending receiver-specific validation. See [IS-GPS-705J Section 20.3.3.3.1.2](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf), IS-GPS-200 and RINEX Tables A10/A11.

### Oracle: GPS broadcast orbit, velocity and clock (Phase 1.4)

The input is one complete broadcast record and physical GPST evaluation time $t$. Use the GPS-specific ICD constants $\mu=3.986005\times10^{14}\,\mathrm{m^3/s^2}$, $\omega_e=7.2921151467\times10^{-5}\,\mathrm{rad/s}$ and $F=-4.442807633\times10^{-10}\,\mathrm{s/\sqrt m}$, not the distinct WGS84 constants used for INS. RINEX already supplies full $\dot\Omega$ and $\sqrt{A_0}$: do not add the CNAV wire-format reference rates or axes again. Compute full-week differences $k=t-t_{oe}$ and $\tau=t-t_{oc}$ with integer time subtraction before conversion to seconds. Reject $|k|\ge302400$ or $|\tau|\ge302400$; never turn a stale full-week record into a current one by wrapping. Selection applies narrower age limits.

#### Keplerian motion and analytic rates

For LNAV set $\dot A=0$, $\Delta\dot n_0=0$, $A_0=A$ and $\Delta n_0=\Delta n$. For modern GPS:

$$
A_0=(\sqrt{A_0})^2,\quad A_k=A_0+\dot A k,\quad
n_0=\sqrt{\mu/A_0^3},\quad
M_k=M_0+(n_0+\Delta n_0)k+\tfrac12\Delta\dot n_0 k^2.
$$

The instantaneous derivative (not interval-average mean motion) is

$$
\dot M_k=n_0+\Delta n_0+\Delta\dot n_0 k.
$$

Solve $E-e\sin E=M_k$ on the principal branch. Since the derivative is positive for $0\le e<1$, bracket the solution in $[M-e,M+e]$ after reducing $M$ modulo $2\pi$. Use safeguarded Newton steps and bisection, with finite iteration cap and explicit nonconvergence status. For GPS eccentricities the near-circular solution converges rapidly. Differentiate implicitly:

$$
D=1-e\cos E,\quad \dot E=\dot M_k/D,\quad
\nu=\operatorname{atan2}(\sqrt{1-e^2}\sin E,\cos E-e),\quad
\dot\nu=\sqrt{1-e^2}\dot E/D.
$$

#### Harmonic corrections and ECEF mapping

Set $\phi=\nu+\omega$, $S=\sin(2\phi)$, $C=\cos(2\phi)$, where $\omega$ is argument of perigee:

$$
\begin{aligned}
u&=\phi+C_{us}S+C_{uc}C,\\
r&=A_kD+C_{rs}S+C_{rc}C,\\
i&=i_0+\dot i_0 k+C_{is}S+C_{ic}C,\\
\Omega&=\Omega_0+(\dot\Omega-\omega_e)k-\omega_e T_{oe}.
\end{aligned}
$$

Here $T_{oe}$ is canonical seconds of week, not TOP or absolute epoch seconds. The exact time derivative of this position parameterization is

$$
\begin{aligned}
\dot u&=\dot\nu[1+2(C_{us}C-C_{uc}S)],\\
\dot r&=\dot A D+A_k e\sin E\,\dot E+2\dot\nu(C_{rs}C-C_{rc}S),\\
\dot i&=\dot i_0+2\dot\nu(C_{is}C-C_{ic}S),\\
\dot\Omega_k&=\dot\Omega-\omega_e.
\end{aligned}
$$

Let $x'=r\cos u$, $y'=r\sin u$, $\dot x'=\dot r\cos u-y'\dot u$, $\dot y'=\dot r\sin u+x'\dot u$. Then

$$
\begin{aligned}
x&=x'\cos\Omega-y'\cos i\sin\Omega,\\
y&=x'\sin\Omega+y'\cos i\cos\Omega,\\
z&=y'\sin i.
\end{aligned}
$$

$$
\begin{aligned}
\dot x={}&\dot x'\cos\Omega-x'\sin\Omega\dot\Omega_k
-\dot y'\cos i\sin\Omega+y'\sin i\dot i\sin\Omega
-y'\cos i\cos\Omega\dot\Omega_k,\\
\dot y={}&\dot x'\sin\Omega+x'\cos\Omega\dot\Omega_k
+\dot y'\cos i\cos\Omega-y'\sin i\dot i\cos\Omega
-y'\cos i\sin\Omega\dot\Omega_k,\\
\dot z={}&\dot y'\sin i+y'\cos i\dot i.
\end{aligned}
$$

This derivative uses $A_k$, not $A_0$, in the radial-rate eccentricity term. The position equations are from IS-GPS-200N Tables 20-IV/30-II and IS-GPS-800J Table 3.5-2. The analytic rates are differentiated from the position formula, avoiding the ambiguity of the mean-motion symbol in the published modern velocity tables. The official [RFC-00544 public-review notice](https://www.gps.gov/news/gps-proposed-change-rfc-00544-eccentric-anomaly-rate-fix-and-no-cost-items-public-review) addresses these rate issues; this implementation does not assume that a proposed revision is already normative.

#### Common satellite clock

Use the eccentricity relativistic expression with instantaneous $A_k$ for the modern orbit and constant $A$ for LNAV. Differentiate that same expression, including the $A$-rate contribution:

$$
\begin{aligned}
\Delta t_{\mathrm{rel}}&=F e\sqrt{A_k}\sin E,\\
\Delta\dot t_{\mathrm{rel}}&=Fe\left(
  \frac{\dot A}{2\sqrt{A_k}}\sin E+\sqrt{A_k}\cos E\,\dot E
  \right),\\
\Delta t_s&=a_{f0}+a_{f1}\tau+a_{f2}\tau^2+\Delta t_{\mathrm{rel}},\\
\Delta\dot t_s&=a_{f1}+2a_{f2}\tau+\Delta\dot t_{\mathrm{rel}}.
\end{aligned}
$$

The chosen modern relativity extension follows the eccentricity formula with the propagated semi-major axis; independently compare with another implementation before claiming validated modern clock accuracy. The alternate $-2\mathbf r^T\mathbf v/c^2$ expression is not additionally applied (and is not exactly identical for arbitrary harmonic and secular corrections). The sign is SV minus GPST. Output seconds and seconds/second; observation models multiply by $c$ and subtract the clock from predicted range. Signal code bias is separate (previous subsection). No Sagnac rotation to receiver epoch is applied here: the result is ECEF at the evaluation instant, not ECEF at reception. Do not conflate Earth's rotation in the broadcast node longitude with the additional propagation-time frame rotation in Section 7.1.

#### Common orbit and independent signal code bias

Use a single selected orbit and clock record for all signals of a satellite at the evaluation epoch. Different signals may still require different physical signal transmit times, evaluated using that same record. This avoids introducing differences in the broadcast orbit/clock fits into frequency-dependent observation models. For the initial LNAV-preferred GPS L1/L5 path,

$$
B_{P,1}^s=cT_{GD}^{\mathrm{orbit}},\qquad
B_{P,5j}^s=c(T_{GD}^{\mathrm{orbit}}-ISC_{5j}^{\mathrm{modern}}),\quad j\in\{I,Q\}.
$$

The selected orbit record's TGD is used (LNAV by default, CNAV only if fallback is explicitly enabled). L1 C/A intentionally omits its ISC; it is a baseline approximation, not an assertion of zero L1 hardware bias. The modern source can be CNAV/CNV2; only CNAV supplies L5 health. Require matching satellite and signal, available TGD and L5 ISC, independent bias freshness and information cutoff; no zero filling. The code-only API returns the predicted-range bias with provenance; it does not change the observed values or the common clock. It is not a phase or Doppler correction.

For LNAV orbit/clock with modern ISC, the nominal broadcast clock reference is shared, but the fitted clocks need not coincide. This mixed-message convention is an engineering approximation, not a guaranteed ICD pairing. Record the optional diagnostic

$$
\Delta T_{GD}=T_{GD}^{\mathrm{modern}}-T_{GD}^{\mathrm{orbit}}.
$$

Do not apply this diagnostic as a second correction or impose an unvalidated rejection threshold. Using this L1 TGD-only approximation in an L1/L5 ionosphere-free combination leaves the omitted L1 ISC residual, amplified by the L1 combination coefficient. Compare against real contemporaneous LNAV/CNAV and independent bias products before declaring high-precision validity. Separate provisional ISC age (24 h) and health age (2 h) policies do not establish formal ICD validity. An unavailable ISC alone disqualifies L5 code in strict mode, not phase or Doppler; all L5 observables still require acceptable independent health.

#### Validation and selection limits

Use independent circular-orbit closed forms, high-precision numerical evaluation of the equations (60-decimal-digit Python mpmath root solution and numerical differentiation, synthetic parameters in oracle_test.cpp), and central differences of position/clock over local time as regression tests. They test implementation and analytic derivative consistency, not orbit accuracy against external products. Ephemeris selection is satellite-level, with absolute LNAV priority, health/IOD, configurable absolute age and reported-transmission checks; see GNSS conventions. Symmetric age caps approximate nominal fit intervals; TOP-based URA prediction, CEI cutover windows, current health history, bias-aware ranking and comparison against real RINEX/precise orbits remain deferred.

References: [IS-GPS-200N](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf), Tables 20-IV and 30-II, Sections 20.3.3.3.3.1 and 30.3.4; [IS-GPS-800J](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-800J.pdf), Table 3.5-2; [RINEX 4.02](https://files.igs.org/pub/data/format/rinex_4.02.pdf), Tables A9–A11.

### Vacuum retarded geometry and uncombined predictions (Phase 1.5.1)

The input reception epoch $t_r$ is physical GPST, not the uncorrected receiver-clock label. Antenna ECEF position and coordinate velocity are evaluated at $t_r$. Clock bias $b_r$ (m) and drift $\dot b_r$ (m/s) are separate observation variables. For this kernel $t_r$ is held fixed in state derivatives. Receiver time-tag conversion (and its Jacobian if state-dependent) belongs to the future estimator adapter. The vacuum approximation neglects atmospheric and other propagation delays in determining the physical transmit epoch; those delays enter the observation predictions separately. It is not an exact atmospheric ray-tracing solution.

#### Implicit light time

For $\tau=t_r-t_s$, let $R=R_z(-\omega_e\tau)$ using the GPS broadcast Earth rotation constant, and $\Omega x=\boldsymbol{\omega}_e\times x$. Define

$$
q=Rr_s(t_r-\tau),\quad w=Rv_s(t_r-\tau),\quad
\rho=\|q-r_a\|,\quad u=(q-r_a)/\rho,\quad c\tau=\rho.
$$

Iterate $\tau\leftarrow\rho/c$ from 0.075 s (max 20 iterations, require $0<\tau<1$ s and residual $\le10^{-13}$ s). Hold the selected broadcast record fixed. Oracle is evaluated at the nearest integer-ns transmit time; linearly interpolate position/clock using the analytic derivatives over the remaining fraction of a nanosecond. The returned native satellite state retains its integer timestamp. No dependence on raw pseudorange is necessary. No extra Sagnac correction is added to $\rho$.

At fixed reception time, $\partial q/\partial\tau=-w-\Omega q$. Define

$$
D=1+\frac{u^T(w+\Omega q)}c.
$$

Implicit differentiation of $c\tau=\rho$ at fixed $t_r$ gives

$$
\frac{\partial\rho}{\partial r_a}=-\frac{u^T}{D},\qquad
\frac{\partial t_s}{\partial r_a}=\frac{u^T}{cD}.
$$

For changing reception time and antenna position, $\dot q=w-(w+\Omega q)\dot\tau$. Hence

$$
\dot\rho=\frac{u^T(w-v_a)}{D},\qquad
\dot t_s=1-\dot\rho/c.
$$

This is the analytic derivative of the implicit vacuum geometry, rather than treating a rotated satellite coordinate velocity as the derivative of $q$ itself. The usual $u^T(w-v_a)$ is recovered when the denominator is approximated as one. The model does not require an explicit satellite acceleration to predict range rate. Reference: [ESA satellite coordinates](https://gssc.esa.int/navipedia/index.php/Satellite_Coordinates) and [Hu and Farrell, Sagnac derivation (2024)](https://doi.org/10.1007/s00190-024-01914-6).

#### Observation equations and local partial derivatives

Use $g_j=(f_{L1}/f_j)^2$, explicit slant L1 ionosphere $I_1$, troposphere $T$, and their derivatives with respect to reception GPST. Let $B_{P,j}$ be the satellite code bias from the previous subsection and $C_P,C_L,\dot C_L$ other optional signal-specific range terms. In this baseline these other terms may be omitted (zero); atmosphere values/rates must be supplied or deliberately set to zero. The predicted quantities in range units are

$$
\begin{aligned}
h_P&=\rho+b_r-c\delta t_s(t_s)+T+g_jI_1+B_{P,j}+C_P,\\
h_L&=\rho+b_r-c\delta t_s(t_s)+T-g_jI_1+\lambda_jN_j+C_L,\\
h_{\dot L}&=\dot\rho+\dot b_r-c\delta\dot t_s(t_s)\dot t_s+
\dot T-g_j\dot I_1+\dot C_L.
\end{aligned}
$$

In the last equation $\delta\dot t_s$ is the satellite clock drift, and $\dot t_s=dt_s/dt_r$ is the transmit-time rate, a distinct quantity. Observed phase is $\lambda_j\varphi_j$ and observed rate is $-\lambda_jD_{\rm Hz}$. Residual is observed minus predicted. Jacobians are of $h$, as required for innovation-form estimators. With physical reception time, path inputs and selected record fixed, the common code/phase position derivative and range-rate velocity derivative are

$$
\begin{aligned}
\frac{\partial h_P}{\partial r_a}
=\frac{\partial h_L}{\partial r_a}
&=-(1+\delta\dot t_s)\frac{u^T}{D},\\
\frac{\partial h_{\dot L}}{\partial v_a}
&=-(1+\delta\dot t_s)\frac{u^T}{D}.
\end{aligned}
$$

The first factor follows from differentiating the transmit-time-dependent satellite clock; the second uses the chain factor $dt_s/dt_r$. Code/phase clock-bias derivative is +1, rate clock-drift derivative +1, phase ambiguity-in-cycles derivative $\lambda_j$. Code/phase instantaneous velocity derivatives are zero; rate instantaneous clock bias/ambiguity derivatives are zero at fixed physical reception time and fixed external corrections. Store row partial derivatives as column vectors in the API; adapters transpose them when assembling H. The range-rate position derivative (including satellite acceleration/clock acceleration and LOS change) is not provided; use explicit future derivation or a documented local numerical derivative, not an implicit zero. These are conditional partials, not the complete tightly coupled Jacobian. Atmosphere, clock-time mapping, antenna lever arm and state-dependent corrections need their own derivatives if used.

L5 health must be Healthy independently of ISC. An absent ISC blocks only L5 code, and cannot be confused with a zero correction. No code bias enters phase or Doppler. Phase requires a resolved half-cycle, caller-managed finite ambiguity and no confirmed cycle slip; this is not an ambiguity-arc detector. The observation kernel does not estimate a state, infer measurement covariance, or perform elevation screening. Synthetic tests exercise implicit geometry, exact analytic range-rate consistency, clock/position/velocity partials and independent per-row rejection. Real-data validation remains deferred.

### Offline ionosphere correction and estimation (Phase 1.5.2)

The accepted first-order ionosphere representation remains slant L1 group delay $I_1$ in meters. For an IONEX vertical TEC value $V$ in TECU and a compatible thin-shell mapping factor $M(E)$,

$$
I_1=\frac{40.3\,10^{16}}{f_1^2}M(E)V,\qquad
I_j=(f_1/f_j)^2I_1.
$$

For the standard spherical single-layer mapping, $M(E)=[1-(R_E\cos E/(R_E+h))^2]^{-1/2}$, where $R_E$ and $h$ follow the supported product convention. Evaluate VTEC at the ionospheric pierce point, not receiver latitude/longitude; use declared spatial/temporal interpolation and longitude periodicity. Do not assume that every IONEX product has the same shell height, mapping function, resolution or time labels. Reject unsupported conventions explicitly. A map RMS is uncertainty metadata, not guaranteed independent calibrated observation noise. Propagate mapping and interpolation uncertainty with declared assumptions and account for shared spatial/temporal errors.

For simultaneous L1/L5 observations with a common nondispersive geometry/clock model, define $\gamma=f_1^2/f_5^2$, $L_j=\lambda_j\varphi_j$ and $\kappa=\gamma-1$. Then

$$
\begin{aligned}
P_5-P_1 &=\kappa I_1 + (B_{P,5}^s-B_{P,1}^s)+d_{r,51}+\epsilon_P,\\
L_1-L_5 &=\kappa I_1 + a_{15}+\epsilon_L,
\end{aligned}
$$

where $d_{r,51}$ is receiver differential code bias in meters and $a_{15}$ is the arc-dependent phase offset, including ambiguities and differential phase biases. Any remaining differential nondispersive, antenna or propagation effects must be modeled or included in the error budget. With the current L1 TGD-only approximation the omitted L1 ISC is a residual bias; for precise absolute estimation use a consistent full satellite differential code bias (including L1 and L5 ISC or compatible OSB/DCB), without stacking it on an already applied correction. A standalone GF code measurement cannot distinguish absolute ionosphere from unknown receiver DCB; GF phase alone cannot determine its absolute level. A constant shift of $I_1$ can be absorbed in those offsets. Use calibrated bias, external GIM constraints, justified multi-satellite constraints or independently fixed ambiguities under compatible phase bias conventions.

On a continuous arc, GF phase epoch differences constrain $\Delta I_1=\Delta(L_1-L_5)/\kappa$ up to changes of phase biases and noise. An initial estimator may use state $[I_1,\dot I_1,a_{15}]^T$, with receiver DCB modeled separately (shared across compatible signal pairs, not independently assigned per satellite). For a constant-rate model,

$$
\begin{bmatrix}I_{1,k+1}\\\dot I_{1,k+1}\end{bmatrix}
=
\begin{bmatrix}1&\Delta t\\0&1\end{bmatrix}
\begin{bmatrix}I_{1,k}\\\dot I_{1,k}\end{bmatrix}+w_k.
$$

With white acceleration spectral density $q_I$, the associated discrete covariance for those two states is $q_I[[\Delta t^3/3,\Delta t^2/2],[\Delta t^2/2,\Delta t]]$ (matrix notation); tune $q_I$ against actual slant ionosphere dynamics. Use arc-constant phase offset until a slip, signal change or invalid continuity; reinitialize arc-specific offset without automatically zeroing physical ionosphere. Forward/backward estimation can use a complete arc in offline mode; propagate covariance and label the use of future measurements.

For a hybrid estimator use a GIM prior $I_1=I_{1,\mathrm{GIM}}+\delta I_1$ with uncertainty or an explicit external pseudo-observation. Estimate the residual or total delay, not both as independent full corrections. For uncombined joint estimation the code/phase derivatives w.r.t. $I_1$ are $+g_j$ and $-g_j$; rate derivative w.r.t. $\dot I_1$ is $-g_j$. If a GF-derived estimate reuses raw observations, its errors correlate with them; either use a joint model, a nonredundant transformed observation vector with covariance $ARA^T$, or propagate cross-covariances. Do not use the same information twice. Delay rate includes VTEC evolution, moving pierce point and mapping-factor variation. The causal forward filter in Phase 1.5.2b implements the constant-rate state, geometry-free updates, and GIM or calibrated-code anchoring. Backward smoothing, joint receiver-DCB estimation, and navigation-filter ionosphere states remain later work. This section is the observability contract for those estimators.

References: [IGS ionosphere products](https://igs.org/products), [GF STEC and DCB estimation, Remote Sensing 2020](https://doi.org/10.3390/rs12020304), [GF and geometry-based ionosphere estimation, Atmosphere 2021](https://doi.org/10.3390/atmos12060703).

### Implemented GIM interpolation and baseline neutral delay (Phase 1.5.2a)

Use azimuth $A=\operatorname{atan2}(u_E,u_N)$ normalized to $[0,2\pi)$ and elevation $E=\operatorname{atan2}(u_U,\sqrt{u_E^2+u_N^2})$, with ENU components of the reception-epoch LOS. For IONEX base radius $R$ and shell height $h$, use the standard spherical thin-shell approximation (geodetic latitude treated as spherical, receiver height neglected):

$$
z'=\arcsin\!\left(\frac{R}{R+h}\cos E\right),\quad
\psi=\frac{\pi}{2}-E-z',\quad M=\sec z'.
$$

For receiver latitude $\phi$ and longitude $\ell$,

$$
\begin{aligned}
\phi_p&=\arcsin(\sin\phi\cos\psi+\cos\phi\sin\psi\cos A),\\
\ell_p&=\ell+\operatorname{atan2}(\sin\psi\sin A\cos\phi,
\cos\psi-\sin\phi\sin\phi_p).
\end{aligned}
$$

At each bracketing map epoch $t_i$ evaluate bilinear VTEC $V_i$ at $(\phi_p,\ell_p)$ for earth-fixed interpolation, or at longitude $\ell_p+2\pi(t-t_i)/86400$ for sun-fixed interpolation (default). For $t_0<t<t_1$, $a=(t-t_0)/(t_1-t_0)$,

$$
V(t)=(1-a)V_0+aV_1,\qquad I_1=\frac{40.3\,10^{16}}{f_1^2}M V(t).
$$

All contributing grid cells must be present; exact nodes do not require zero-weight neighbors. The longitude grid is periodic; if a repeated endpoint is present, use the first column at the seam. No temporal extrapolation; default maximum bracket gap 7200 s. Map RMS is interpolated linearly with the same positive weights and scaled by $40.3\,10^{16}M/f_1^2$. This is an RMS indicator (consistent with a fully positively correlated upper-bound heuristic if RMSs were valid standard deviations), not an independent covariance model. Missing RMS does not invalidate valid TEC. IONEX UTC is converted using the caller-verified fixed GPST-UTC seconds offset; leap-second transitions are outside the initial supported domain. See [IONEX 1.0 specification](https://files.igs.org/pub/data/format/ionex1.pdf), Section 3 and Appendix A.

For a baseline neutral atmosphere, with supplied pressure $p$ in hPa, temperature $T_K$ in K, relative humidity fraction $H_r$ and approximate orthometric height $H$ (ellipsoidal height in this implementation), set $T_C=T_K-273.15$ and vapor pressure $e=H_r\,6.112\exp(17.62T_C/(243.12+T_C))$ in hPa. Use Saastamoinen zenith hydrostatic and wet components,

$$
Z_h=\frac{0.0022768p}{1-0.00266\cos(2\phi)-2.8\,10^{-7}H},
\qquad Z_w=0.002277(1255/T_K+0.05)e.
$$

The initial slant approximation is $T=(Z_h+Z_w)/\sin E$, for $E\ge5^\circ$. This is a baseline rather than a precision mapping function; use explicit meteorology, not a hidden standard atmosphere. See [INSTINCT Saastamoinen formulas](https://unistuttgart-ins.github.io/INSTINCT/Saastamoinen_8hpp.html). Delay rate includes LOS and atmospheric evolution; neither GIM nor the neutral delay function returns an inferred rate in this implementation. Supply separate derivatives or explicitly configure a zero-rate approximation.

Broadcast Klobuchar follows IS-GPS-200. With geodetic latitude/longitude, azimuth and elevation expressed in semicircles, the earth-centred angle is $\psi=0.0137/(E+0.11)-0.022$. The ionospheric pierce-point latitude is clamped to $\pm0.416$ semicircles, geomagnetic latitude uses $\phi_m=\phi_i+0.064\cos((\lambda_i-1.617)\pi)$, and local time is $t=4.32\times10^4\lambda_i+t_{\mathrm{GPST}}$ reduced modulo $86400$ s. The obliquity factor is $F=1+16(0.53-E)^3$. Amplitude and period are the broadcast cubic polynomials in $\phi_m$, with amplitude floored at zero and period floored at $72000$ s. The vertical delay is $5\times10^{-9}$ s at night and otherwise the cosine expansion about $50400$ s. The L1 slant delay in metres is $c\,F\,I_v$. Klobuchar is an explicit baseline or GIM fallback; a GIM coverage failure does not silently switch models unless the caller enables that fallback.

`evaluate_broadcast_atmosphere` applies Saastamoinen plus the selected ionosphere model (`None`, Klobuchar or GIM) to a selected epoch link and writes the resulting delays into `PathCorrections`. Residual slant sigmas replace the default mapped budgets. Path rates remain absent. After a successful GIM evaluation, the L1 slant residual sigma is the mapped caller budget `gim_residual_zenith_sigma_m / sin E`. The mapped GIM RMS is a grid dispersion indicator, not a calibrated code covariance: if that RMS exceeds the mapped budget, the sigma is raised to the RMS; a smaller RMS does not reduce the sigma.

### Implemented causal geometry-free ionosphere filter (Phase 1.5.2b)

The initial GPS L1 C/A and L5 I/Q filter uses one receiver/satellite/exact signal pair at a time. Set $\kappa=(f_1/f_5)^2-1$. The raw observations in meters are $z_P=P_5-P_1$, $z_L=\lambda_1\varphi_1-\lambda_5\varphi_5$. For code, the complete external correction is $d_{51}=d^s_{51}+d^r_{51}$ in meters (same sign as the predicted raw GF code bias), and the corrected code is $z'_P=z_P-d_{51}$. With uncalibrated DCBs, the absolute code equation is not used. L1 TGD-only plus L5 ISC is not generally the complete satellite differential bias; a residual L1 ISC would bias the estimate.

The state is $x=[I_1,\dot I_1,a_{15}]^T$ and conditional scalar measurement models are

$$
z'_P=[\kappa,0,0]x+\epsilon_P,\quad
z_L=[\kappa,0,1]x+\epsilon_L.
$$

Assume independent white GF measurement noise with explicitly supplied variances $R_P,R_L$, deterministic known code calibration and arc-constant phase offset. These are prototype assumptions, not raw-observation independence guarantees. The process transition and covariance for elapsed time $\Delta t$ are

$$
F=\begin{bmatrix}1&\Delta t&0\\0&1&0\\0&0&1\end{bmatrix},\quad
Q=q_I\begin{bmatrix}\Delta t^3/3&\Delta t^2/2&0\\\Delta t^2/2&\Delta t&0\\0&0&0\end{bmatrix}.
$$

On initialization, let $I_0$ and $V_I$ come from an independent external prior, or $I_0=z'_P/\kappa$, $V_I=R_P/\kappa^2$ if complete calibrated code is available. If both are available use the prior only on this step; no duplicate update. With independently specified zero-mean initial rate and variance $V_{\dot I}$, initialize from the first usable phase at that anchor epoch:

$$
\hat x_0=[I_0,0,z_L-\kappa I_0]^T,\qquad
P_0=\begin{bmatrix}
V_I&0&-\kappa V_I\\
0&V_{\dot I}&0\\
-\kappa V_I&0&R_L+\kappa^2 V_I
\end{bmatrix}.
$$

The nonzero cross covariance is essential: the same absolute delay estimate determines the phase-offset initialization. Do not re-update with the initializing observations. Without an anchor the absolute delay and arc offset are unidentifiable; output absence. Subsequent steps use $x^-=F x$, $P^-=FPF^T+Q$, then scalar innovation $v=z-h^Tx^-$, $S=h^TP^-h+R$, $K=P^-h/S$ and Joseph covariance update

$$
x^+=x^-+Kv,\quad P^+=(\mathbf1-Kh^T)P^-(\mathbf1-Kh^T)^T+KRK^T.
$$

The two Kalman operations are named time_update and measurement_update; process_epoch is the arc-aware orchestration boundary. For each scalar update compute normalized innovation squared

$$
\operatorname{NIS}=v^2/S.
$$

Independent configurable code/phase limits default to 25 (a provisional five-standard-deviation scalar gate, not a guarantee of detection). Code rejection skips the update; phase rejection discards the current arc estimate and requires a later anchor. Initialization does not have an independent innovation; no artificial NIS is reported. Accepted code diagnostics are retained even if subsequent phase rejection retires that epoch's estimate. No NIS gate can guarantee detection of slips, particularly with a large predicted rate uncertainty.

Validate covariance symmetry and PSD after initialization and each update using the existing covariance inspector on dimensionless marginal-standard-deviation coordinates $P_{ij}/(\sqrt{P_{ii}}\sqrt{P_{jj}})$, with zero-variance rows/columns required to be zero. Numerical tolerances are $10^{-12}$ absolute and relative in that scaling; no eigenvalue clipping or silent repair. This is a floating-point diagnostic, not a guarantee of calibrated covariance. The exact Joseph update preserves PSD for valid inputs. No repeated GIM constraints are applied within an initialized arc. If an anchor is unavailable initially, a later valid phase/anchor may start estimates without retroactively filling earlier epochs. Reinitialize at explicit or policy-driven arc boundaries, conservatively dropping the preceding physical-delay prior. A missing phase measurement alone does not establish a new arc. Let $t_u$ be the last state update time and $t_L$ the last usable phase epoch. At a gap epoch $t$, use $\Delta t=t-t_u$ for the Kalman time update and $t-t_L$ for both prediction-output eligibility and the separate arc continuity horizon. Do not reset $t_L$ after an empty epoch or advance $t_u$ without a state update. A prediction-only output has no measurement innovation and is provisional; code-only updates are intentionally deferred. If the output horizon expires before the arc horizon, withhold the estimate and retain the pending state for a later phase recovery. At recovery test the whole phase interval, then perform ordinary gated measurement updates. For the time-invariant constant-rate white-acceleration model, two prediction intervals $a,b$ obey

$$
F(a+b)=F(b)F(a),\qquad Q(a+b)=F(b)Q(a)F(b)^T+Q(b).
$$

Thus inserting empty epochs or processing one larger time interval gives the same recovered prediction in exact arithmetic, provided no intervening discontinuity evidence or arc expiry is present. Saturated counters and a passing innovation gate do not prove uninterrupted tracking. Prediction horizon, arc horizon and NIS limits are engineering policies, not statistical guarantees. This forward-only filter consumes only current/past receiver observations, although final GIM may itself be noncausal relative to recording. Comprehensive unflagged-slip detection, robust loss models beyond scalar gating, shared receiver DCB states, cross-arc/product uncertainty and backward smoothing are deferred. The conditional covariance cannot be inserted as independent noise alongside its own source PR/CP in a navigation filter.

### Native precise orbit and clock interpolation (Phase 1.5.3a)

For query epoch $t$, scale node times $x_i=(t_i-t)/s$ by nominal SP3 interval $s$. For default rotated interpolation define $\tilde r_i=R_z(\omega_E(t_i-t))r_i$; use direct ECEF nodes only in the explicit comparison mode. Build Newton divided differences $d_i$ and evaluate the vector polynomial $p(x)$ with nested multiplication. For suffix $(p,p',p'')$ and factor $a=x-x_i$, prepending $d_i$ gives

$$
p_{\rm new}=d_i+ap,\quad p'_{\rm new}=p+ap',\quad p''_{\rm new}=2p'+ap''.
$$

At $x=0$, let $u=p'(0)/s$, $w=p''(0)/s^2$, and $\Omega r=\omega_E e_z\times r$. Since fixed-query-axis coordinates satisfy $\tilde r(\tau)=R_z(\omega_E(\tau-t))r(\tau)$, the native ECEF derivatives are

$$
r=p(0),\quad v=u-\Omega r,\quad
a=w-2\Omega u+\Omega^2r.
$$

The default stencil is 11 nodes, configurable odd count 3–11, with no extrapolation. The rotation is unrelated to signal-transit Sagnac. This is a constant-rate rotation for interpolation, not a full inertial/EOP transformation. For direct ECEF mode use $v=u,a=w$. Prefer centered stencils across compatible daily files. At a nonoverlapping seam reject if a two-sided polynomial excluding the first right-side node (five valid samples before and five after) differs from that node by more than the configured threshold. This check is not a proof of datum alignment; explicit homogeneous product attestation and metadata validation are prerequisites. A valid overlap can instead support the seam check.

For clock bracket $t_a\le t\le t_b$,

$$
b(t)=(1-\alpha)b_a+\alpha b_b,\quad
\dot b(t)=(b_b-b_a)/(t_b-t_a),\quad
\alpha=(t-t_a)/(t_b-t_a).
$$

Exact bias availability is independent of derivative availability. Test local residuals against adjacent eligible same-source slopes $d_j$:

$$
v_j=(b_b-b_a)-d_j(t_b-t_a).
$$

A same-source segment with at least one trend is rejected when no trend satisfies the residual limit; at a permitted cross-file seam both trends must satisfy it. Retain an absolute difference guard, reject clock events and within-source reference interval crossings. This is a provisional consistency screen, not an oscillator noise model or complete clock-jump detector. No implicit SP3 clock substitution. Sigma interpolation and orbit node sigma maxima are indicators, not independent calibrated covariance.

These are native product values; clock relativity and bias datum compatibility remain separate. If the precise clock excludes the periodic relativistic term and the orbit reference supports it, the usual correction is $-2r^Tv/c^2$, with derivative $-2(v^Tv+r^Ta)/c^2$. No such term is applied automatically. See [SP3-d](https://files.igs.org/pub/data/format/sp3d.pdf) and [RINEX Clock 3.04](https://files.igs.org/pub/data/format/rinex_clock304.txt).

### Bias-SINEX and the precise GPS clock datum (Phase 1.5.3b)

Native bias sign is observation minus unbiased observation. For code, multiply ns by $c\,10^{-9}$ to obtain meters. DSB is $D_{ij}=B_i-B_j$; ISB is $B_{\mathrm{IF}}=\alpha B_i+\beta B_j$ where $\alpha=f_i^2/(f_i^2-f_j^2),\ \beta=1-\alpha$. For a finite interval the reported offset is referenced to its midpoint; for an open end use the start, for an open start use the end. A slope requires at least one defined bound. Bias is linear within its own interval.

The explicit clock datum imposes $\alpha B_{r_1}+\beta B_{r_2}=0$. For absolute OSB use the target directly, checking both reference OSBs in strict mode, or allowing missing reference evidence with explicit attestation. Never suppress a known contradiction.

For a relative DSB graph restrict to the component connected to reference1; require reference2 and target therein. Set $q_{r_1}=0$ and form the reduced incidence matrix $A$ with rows for $q_i-q_j$. With $w_i=1/\max(\sigma_i,\sigma_{\min})$ solve

$$
\hat q=\arg\min_q \|\operatorname{diag}(w)(Aq-d)\|_2^2,\qquad
B_j=q_j-\alpha q_{r_1}-\beta q_{r_2}.
$$

Use column-pivoted QR with full reduced rank, not normal-matrix inversion. Canonically order edges, and solve value and slope right-hand sides with the same weights. Reference1 gauge fixing followed by recentering is equivalent to the exact IF constraint since incidence equations are invariant under a common additive shift. Redundant edges contribute to the fit, then residuals are checked over the stable interval. Connected ISBs are consistency checks, not added independent measurements; explicit reference ISB (satellite or system) must match zero datum, else reject rather than add a common clock offset. For linear residuals finite interval endpoint checks bound the interior; unbounded intervals reject nonzero residual slope (numerical tolerance $10^{-15}$ ns/s). No cross-edge or offset/slope covariance is modeled. Default floor 0.001 ns and residual limit 0.2 ns require product calibration. A zero native sigma is not infinite statistical weight.

Partition each satellite's supported code bias timeline at all active-set transitions. Precompute affine result on each interval, then evaluate $B(t)=B(t_0)+\dot B(t-t_0)$ via binary search. No interpolation across records, no automatic datum alignment or TGD/ISC stacking. The returned rate is a code-bias derivative, not a carrier Doppler correction. Reference evidence is not independent verification of the external CLK. See [Bias-SINEX 1.00](https://files.igs.org/pub/data/format/sinex_bias_100.pdf).

### Common physical link and precise orbit/clock adaptation (Phase 1.5.3c1)

Use the same vacuum light-time equations for both broadcast and precise data. The vacuum equation depends only on orbit/APC and receiver kinematics, not the satellite clock. Lock the exact orbit polynomial nodes during local geometry iteration; evaluate native CLK and compatible BIA only at the converged transmit epoch. A normal CLK sample boundary is not a product datum discontinuity. At an isolated clock sample or last valid segment endpoint permit numerical equality within the geometric closure tolerance but no forward extrapolation. A caller can reuse the orbit lock for local relinearization; reselecting the stencil requires recomputing the local model and Jacobian. Except for numerical equality within the closure tolerance at an integer nanosecond, the integer transmit query is the floor of the physical transmit GPST, with fractional offset $\epsilon$ in $[0,1\ {\rm ns})$. Evaluate position and clock at that integer epoch; adjust to continuous time using the respective derivatives when available. Retain the native product query identity and use the same reception rotation and implicit geometric derivatives as the broadcast model.

For a precise CoM position $r$, velocity $v$ and acceleration $a$, use a calibrated signal-specific satellite antenna offset $d$ and its ECEF derivative $\dot d$ supplied externally in the same frame:

$$
r_{\rm APC}=r+d,\qquad v_{\rm APC}=v+\dot d.
$$

If the product clock excludes periodic relativity, the clock correction and its derivative are computed from the native CoM state (not the APC state),

$$
\delta t_{\rm rel}=-2r^Tv/c^2,\qquad
\delta\dot t_{\rm rel}=-2(v^Tv+r^Ta)/c^2.
$$

Add these to native CLK bias and available drift respectively. For a product already including periodic relativity, apply neither term. A native APC orbit without its corresponding CoM state is accepted only for the exact requested signal and a clock already including periodic relativity. Explicit model/clock/antenna/frame binding is necessary; no silent zero antenna offset, automatic frame conversion or inferred clock convention. In ECEF, the omitted rotational term in the inertial velocity is orthogonal to $r$, so the dot product is unchanged under the constant Earth-rotation approximation used here.

Let $B(t_s)$ be the compatible additive satellite code bias in meters and $\dot B$ its time derivative in m/s at the physical transmit time. The shared prediction uses

$$
h_P=\rho+b_r-c\delta t_s(t_s)+T+\gamma I_1+B(t_s)+C_P.
$$

With physical reception time and path corrections fixed, $dt_s/d r_a=-\nabla_{r_a}\rho/c$. Thus

$$
\nabla_{r_a}h_P=
(1+\delta\dot t_s-\dot B/c)\nabla_{r_a}\rho.
$$

The phase Jacobian lacks the code-bias term; Doppler is the derivative of carrier phase, not of code. If precise clock drift is unavailable, hold satellite clock bias fixed for the subnanosecond evaluation and the conditional code/phase position Jacobian; this explicitly flagged approximation does not establish zero clock drift and no Doppler row is generated. No additional broadcast TGD/ISC term is used for a precise BIA bias. Unmodeled phase bias can only be part of a float ambiguity with appropriate datum management, not an integer ambiguity. The current adapter is not a complete PPP model.

### Epoch product selection and local model validity (Phase 1.5.3c2)

Let $\mathcal E_k$ denote eligible requested observation rows after independent health and raw/tracking QC. For a fixed mode $M$ and epoch $k$, let $a_i(M)$ indicate availability of the physical products required for row $i$. A code row requires orbit, clock bias, compatible antenna convention and code bias; a phase row requires orbit, clock bias and compatible antenna convention; Doppler requires the same geometric state and clock derivative. The current precise adapter also requires a valid clock bias for all links. Receiver state initialization and propagation corrections are outside this availability test.

$$
\mathcal A_k(M)=\{i\in\mathcal E_k\mid a_i(M)=1\}.
$$

For a fixed session mode $M$, retain the nonempty accepted set $\mathcal A_k(M)$ with per-row exclusions; an empty set yields explicit product or geometry failure. Coverage is not observability: the estimator independently checks rank/conditioning, prior covariance and innovation consistency. No fixed majority or satellite count is imposed by the product layer. Only accepted rows enter the prediction and measurement Jacobian. Product mode and datum remain fixed. A local linearization retains the exact accepted set; changing it requires an explicit new selection, not silent row deletion during iteration.

For local state perturbations, retain the selected mode and the same native polynomial/clock/bias interval identities. A model boundary invalidates that local linearization rather than evaluating residuals and Jacobians under different models. Across epochs, a same-mode product discontinuity or outage must not be interpreted as motion or a physical cycle slip. The estimator may propagate its state/covariance through missing GNSS updates, subject to its prediction validity policy; an outage alone does not establish a changed datum. Separate modes must use separate estimator sessions. For a known state-coordinate transformation $x^+=g(x^-)$, the covariance transformation is $P^+=J_g P^-J_g^T$ with any additional transformation uncertainty modeled separately. Without a verified mapping, reinitialize affected clock, ambiguity and ionosphere/receiver-bias states with consistent cross-covariance handling. The selector emits conservative transition/reset notifications only; it performs no state estimation, reset or covariance transformation. Product identity is not proof of phase continuity.


### Phase 1.6: GPS code-only WLS SPP

Use the four-state ECEF antenna position and equivalent GPS receiver clock in metres, $x=[r^T,b]^T$. The observation predictor provides residual $v_i=P_i-h_i(x)$ and prediction Jacobian $H_i=\partial h_i/\partial x$, including the implicit light-time, satellite clock and code-bias slope terms of the common model. The caller evaluates path terms at each trial geometry, but the initial SPP Jacobian is conditional on those terms (optional total additive path gradient, otherwise flagged frozen-path approximation). Fix the initially usable code row set and absolute standard deviations $\sigma_i>0$ for the local solve. Diagonal noise is an explicit approximation; multiple signals on a satellite have correlated residual errors in reality. Prefer one calibrated code per satellite unless that approximation is justified. No implicit pseudorange smoothing or ionosphere-free combination.

Whiten by $D=\mathrm{diag}(\sigma_i)$; solve $A\delta\simeq y$ with $A=D^{-1}H$ and $y=D^{-1}v$. For thin SVD $A=U S V^T$, require at least four distinct satellites and every active state direction above the relative rank threshold. Check $\kappa_2(A)=s_1/s_n$ against the configured maximum (defaults $10^{-12}$ relative rank threshold, $10^8$ maximum condition), where $n$ is the active state dimension. All state columns use metre units. The WLS update and local conditional covariance are

$
\delta=V S^{-1}U^T y,\qquad P_x=V S^{-2}V^T.
$

No normal-matrix inversion, diagonal regularization, posterior residual variance scaling, or prior is used. The covariance assumes the supplied absolute independent noise and locally correct model; it is not a calibrated integrity bound. Degrees of freedom are accepted code rows minus the active state dimension (zero is allowed). Track weighted residual sum of squares. Update $x+\alpha\delta$ with backtracking $\alpha=1,1/2,\ldots$ requiring a decrease of the same weighted cost and valid frozen product contexts. Terminate when unscaled position and clock increments satisfy their separate tolerances (default $10^{-4}$ m), at the current linearization; otherwise fail explicitly after exhausted trials/iterations. Default L2 WLS still performs no outlier removal. Optional Huber-IRLS reweights each accepted row by the continuous Huber map of $|r_i|/\sqrt{R_{ii}}$ and inflates the frozen covariance by $R'_{ij}=R_{ij}/\sqrt{w_i w_j}$. Optional quality gates reject a converged fix when distinct-satellite PDOP, unweighted post-fit residual RMS, residual degrees of freedom, or a whitened chi-square RAIM statistic exceeds the configured limit. Residual RMS is a consistency check, not a bound on position error. If Huber-IRLS fails with `NoDescent` or `NonConvergence`, the solver keeps the converged L2 fix and applies the same gates. RAIM/FDE may exclude the code row with the largest normalized residual and re-solve the same selected epoch, up to `max_fde_exclusions`, provided redundancy remains. Another frequency of the same satellite may stay in the fix. Optional subset consensus, intended for offline use, ranks candidate satellites by absolute residual and leave-one-out position shift, searches leave-k-out and constellation-pair seeds, and for epochs with at most 14 satellites also tries four-satellite seeds. Each seed is expanded to the satellites whose residuals at that seed solution satisfy `|r_i| <= subset_inlier_sigma * sigma_i`, then re-solved. A candidate is eligible only when the configured quality gates pass and, if more than one constellation is present, the inlier set uses at least two constellations. The eligible candidate with the most inliers is accepted only when every other eligible candidate of comparable size, every comparable competitor that still passes PDOP, redundancy and RAIM after the residual-RMS gate is lifted, and the complementary unused-satellite solution when that complement is large enough, lie within `subset_separation_m` horizontally in the local ENU frame. A seed that already passed the acceptance gates is retained when later inlier refinement fails those gates. If Huber fails with `NoDescent` during a consensus subset solve, that subset is retried with L2. Failed gates or an unresolved separation return `PoorGeometry` or `IntegrityFailure` and do not emit a solution. No unverified product-context restart, cold-start, clock reset or undocumented fallback. Unit tests exercise the linear weighted mean, rank/condition rejection, Huber outlier suppression, RAIM/FDE exclusion and a synthetic broadcast position/clock solve with partial product availability; these do not establish real-data positioning performance.

#### GNSS reception-time convention (`ReceptionTimeConvention`)

Two explicit reception-time conventions are supported on `SppPolicy`:

- **`PhysicalGpst` (default)**: The caller-supplied reception epoch is already physical reception GPST $t_{\mathrm{phys}}$; `clock_bias_m` is solved strictly as the additive range bias without shifting the product geometry epoch.
- **`ReceiverLocalTag`**: The caller-supplied epoch is a receiver-local measurement time tag $t_{\mathrm{rcv}}$ (such as `RXM-RAWX` `rcvTow`) whose offset relative to physical GPST equals the GPS reference-signal receiver clock bias $b_{\mathrm{rcv}} = b_m / c$:
  $$
  t_{\mathrm{phys}} = t_{\mathrm{rcv}} - \frac{b_m}{c}, \qquad P_i = \rho_i(\mathbf{r}_a, t_{\mathrm{phys}}) + b_m - c\,\delta t^s_i(t_{\mathrm{tx},i}) + T_i + \gamma_i I_{1,i} + \mathrm{biases}_i + \varepsilon_i.
  $$
  After each converged position/clock solve (and outer covariance reweight), if $|\mathrm{round}_{\mathrm{ns}}(b_m/c) - (t_{\mathrm{rcv}} - t_{\mathrm{curr}})| > \tau_{\mathrm{time}}$ (default $10^{-8}\ \mathrm{s}$), SPP refreshes the initial candidate links at the refined physical reception time $t_{\mathrm{phys}} = t_{\mathrm{rcv}} - \mathrm{round}_{\mathrm{ns}}(b_m/c)$ via `EpochProductSelector::refresh_available_links_at_reception` (keeping the original selector `epoch_time` immutable for ordering/staleness checks and preserving per-link provenance) and re-solves, bounded by `max_reception_time_updates` (default 3) and `|b_m / c| <= max_reception_time_correction_s` (default 1 s). Under a receiver clock reset ($\Delta t_{\mathrm{rcv}} = +J$, $\Delta P_i = +cJ$ at unchanged physical sampling cadence), $t_{\mathrm{phys}} = t_{\mathrm{rcv}} - b_m/c$ remains continuous across the reset. `EpochProductContext`, `SppSolution`, and `DopplerSolution` keep immutable `epoch_time` separate from geometry `reception_time` and always carry an explicit `ReceptionTimeStatus` (`UnrefinedEpochTag`, `CallerAttestedPhysicalGpst`, or `ClockCorrectedPhysicalGpst`) indicating the exact meaning of `reception_time`. In `solve_position_velocity_epoch`, Doppler links are refreshed at both the converged antenna position and converged `reception_time` with matching `reception_time_status`. Do not substitute `NAV-CLOCK` `clkB` for `RXM-RAWX` $b_{\mathrm{rcv}}$, as those report distinct clock domains.

#### Phase 1.8d: Galileo broadcast ephemeris, BGD, and GPS+Galileo SPP/Doppler

Galileo broadcast orbits (`GalileoEphemeris`, E01–E36, RINEX 3.04/3.05 Table A8 and RINEX 4.00–4.02 Table A18) use Galileo OS SIS ICD v2.1 physical constants $\mu_{\mathrm{GAL}} = 3.986004418 \times 10^{14}\ \mathrm{m^3/s^2}$, $\Omega_{e,\mathrm{GAL}} = 7.2921151467 \times 10^{-5}\ \mathrm{rad/s}$, and $F_{\mathrm{GAL}} = -4.442807309 \times 10^{-10}\ \mathrm{s/\sqrt{m}}$, with RINEX GAL week aligned to GPS week (storing GST epochs on the continuous GPST-aligned week/TOW grid; GGTO is absorbed into the Galileo-minus-GPS ISB). Per-signal broadcast eligibility requires non-NAPA SISA (`sisa_m` present and nonnegative, with all negative RINEX SISA values mapped to NAPA `std::nullopt` and rejected as Marginal per Galileo OS SIS ICD v2.1 §2.3.1 Table 10), zero 3-bit DVS/HS health for the requested band (`sv_health` E1B bits 0–2, E5a bits 3–5, E5b bits 6–8), and mutually exclusive `data_sources` clock bits: E1B/E1C and E5bI/E5bQ require I/NAV (bit 9 = 512 set, bit 8 = 256 clear, because F/NAV does not broadcast E1B health); E5aI/E5aQ require F/NAV (bit 8 = 256 set, bit 9 = 512 clear). Default Galileo orbit and clock age limits (`galileo_max_age_s`, `galileo_max_clock_age_s`) are both $14400\ \mathrm{s}$. BGD code biases follow Galileo OS SIS ICD §5.1.5 and are validated against the 10-bit signed broadcast range $[-512 \cdot 2^{-32}, +511 \cdot 2^{-32}]\ \mathrm{s}$ separately from Doppler/phase orbit eligibility: I/NAV supplies E1B/E1C ($+c\,\mathrm{BGD}_{\mathrm{E5b,E1}}$) and E5bI/E5bQ ($+c\,(f_{\mathrm{E1}}/f_{\mathrm{E5b}})^2\mathrm{BGD}_{\mathrm{E5b,E1}}$); F/NAV supplies E5aI/E5aQ ($+c\,(f_{\mathrm{E1}}/f_{\mathrm{E5a}})^2\mathrm{BGD}_{\mathrm{E5a,E1}}$) and E1B/E1C ($+c\,\mathrm{BGD}_{\mathrm{E5a,E1}}$) when explicitly evaluated.

In SPP, single-constellation epochs remain four-state ($x=[r^T,b]^T$, minimum 4 distinct satellites). When both GPS and Galileo code rows are accepted, SPP augments the state to five dimensions $x=[r^T, b_{\mathrm{GPS}}, \beta_{\mathrm{GAL}}]^T$ (minimum 5 distinct satellites), where $\beta_{\mathrm{GAL}}$ is the Galileo-minus-GPS inter-system clock bias in metres absorbing GGTO and the receiver hardware offset of `galileo_clock_reference_signal` (default `GalileoE1C`) relative to `clock_reference_signal` (default `GpsL1Ca`). `SppSolution` retains the marginal $4\times 4$ `covariance` block for backward compatibility alongside `galileo_isb_m`, `galileo_isb_sigma_m`, `galileo_clock_reference_signal`, and `full_covariance`. Broadcast `clock_datum` distinguishes `"gps-broadcast-if-reference"`, `"galileo-broadcast-if-reference"`, and `"gps-galileo-broadcast-if-reference"` (triggering `DatumChanged` across constellation-datum transitions); broadcast `frame` reports `"GTRF"` for Galileo-only epochs and `"WGS84"` for GPS-only or mixed GPS+Galileo epochs (treating WGS84 and GTRF coincident at broadcast metre-level accuracy). Under Galileo-only `ReceiverLocalTag`, $t_{\mathrm{rcv}} - b_{\mathrm{GAL}}/c$ refines to physical GST (within GGTO, tens of nanoseconds, of physical GPST, corresponding to $< 0.2\ \mathrm{mm}$ satellite-position difference). Doppler velocity retains a single shared receiver clock-drift state across GPS and Galileo (four states $[v^T, \dot b]^T$).

#### Phase 1.8e: BeiDou D1/D2 broadcast ephemeris, GEO/MEO orbits, TGD1, and GPS+Galileo+BeiDou SPP/Doppler

BeiDou D1/D2 broadcast orbits (`BeidouEphemeris`, C01–C63, RINEX 3.04/3.05 Table A14 and RINEX 4.00–4.02 Table A26) use CGCS2000 physical constants (BDS-SIS-ICD-B1I-3.0 Table 5-10): $\mu_{\mathrm{BDS}} = 3.986004418 \times 10^{14}\ \mathrm{m^3/s^2}$, $\Omega_{e,\mathrm{BDS}} = 7.2921150 \times 10^{-5}\ \mathrm{rad/s}$, and $F_{\mathrm{BDS}} = -4.442807309 \times 10^{-10}\ \mathrm{s/\sqrt{m}}$. BDT epochs are converted to exact GPST via $t_{\mathrm{GPST}} = t_{\mathrm{BDT}} + 14\ \mathrm{s}$ (with `GPS_week = BDT_week + 1356`), while `toe_bdt_s` is preserved explicitly so $\Omega_k$ uses native BDT seconds of week. MEO/IGSO satellites (PRNs C06–C58) use the standard ECEF rotation; GEO satellites (PRNs C01–C05 and C59–C63) use the BDS-SIS-ICD-B1I-3.0 Table 5-11 rotation $\mathbf{r}_{\mathrm{ECEF}} = R_z(\Omega_{e,\mathrm{BDS}} t_k)\, R_x(-5^\circ)\, \mathbf{r}_{GK}$ with $\Omega_k = \Omega_0 + \dot{\Omega} t_k - \Omega_{e,\mathrm{BDS}} t_{oe,\mathrm{BDT}}$ and its exact analytic time derivative for velocity. Eligibility requires `sat_h1 == 0` with default orbit/clock age limits `beidou_max_age_s = beidou_max_clock_age_s = 7200 s`. Because D1/D2 satellite clocks are referenced directly to B3I (BDS-SIS-ICD-B1I-3.0 §5.2.4.10), additive broadcast satellite code biases are $+c\,\mathrm{TGD}_1$ for `BeidouB1I` (validated against $[-51.2\ \mathrm{ns}, +51.1\ \mathrm{ns}]$) and $0\ \mathrm{m}$ for `BeidouB3I`.

In SPP, the state generalizes across all non-empty subsets of `{GPS, Galileo, BeiDou}`: 4 states (single constellation), 5 states (dual constellation: G+E, G+C, or E+C), or 6 states (triple constellation: G+E+C, $x = [r^T, b_{\mathrm{GPS}}, \beta_{\mathrm{GAL}}, \beta_{\mathrm{BDS}}]^T$, minimum 6 distinct satellites), with base clock priority GPS > Galileo > BeiDou and per-constellation reference signals (`clock_reference_signal`, `galileo_clock_reference_signal`, `beidou_clock_reference_signal` defaulting to `BeidouB1I`). `SppSolution` retains the marginal $4 \times 4$ `covariance` block alongside `beidou_isb_m`, `beidou_isb_sigma_m`, `beidou_clock_reference_signal`, and the full $4\times 4 / 5\times 5 / 6\times 6$ `full_covariance`. Broadcast `clock_datum` assigns a distinct identifier to each constellation subset (triggering `DatumChanged` on constellation-datum transitions); broadcast `frame` reports `"CGCS2000"` for BeiDou-only epochs (treating WGS84/GTRF/CGCS2000 coincident at broadcast metre-level accuracy in mixed solves). Under BeiDou-only `ReceiverLocalTag`, because `BeidouEphemeris` epochs are already converted to GPST and receiver pseudoranges remove the integer 14 s BDT–GPST offset, $b_{\mathrm{BDS}}$ contains only the sub-microsecond BGTO plus receiver B1I hardware delay (not a 14 s shift), so $t_{\mathrm{rcv}} - b_{\mathrm{BDS}}/c$ converges to physical GPST within tens of nanoseconds ($< 0.1\ \mathrm{mm}$ orbit difference). Doppler velocity continues to share a single 4-state receiver clock drift across GPS, Galileo and BeiDou.

#### Broadcast QZSS, BeiDou B2a, GLONASS FDMA and multi-signal SPP

QZSS LNAV and CNAV reuse the GPS Keplerian broadcast model and GPS physical constants. RINEX `J01`–`J10` map to QZSS satellite numbers 1–10. QZSS LNAV health follows IS-QZSS-PNT-006: L1C/A requires the L1 and L1C/A health bits clear, and the L1C/B bit may be set when L1C/A is transmitted. QZSS LNAV TGD corrects L1 C/A; L5 requires CNAV ISC and does not substitute zero. GPS L5 likewise requires CNAV ISC. The CNAV L5 health bit is reported separately; a numeric ISC may still be selected when that bit is set, and an alert flag still rejects the record. By default `bypass_gps_l5_health` is true, so a set GPS L5 health bit still reports Healthy. Set the policy false, or compile with `NAVREF_BYPASS_GPS_L5_HEALTH=0`, to restore the strict health gate. The alert flag still reports Unhealthy. The caller decides whether a tracked L5 observation is admitted. BeiDou B2a uses RINEX 4 CNAV-2. The CNAV-2 clock remains B3I-referenced: B2a pilot code bias is `+c*TGD_B2ap`, and B2a data adds `ISC_B2ad`. Only healthy IGSO/MEO CNAV-2 records are eligible. GLONASS FDMA uses the broadcast PZ-90 state, velocity and lunar-solar acceleration, integrated with the GLONASS ICD rotating-frame model. The observation carrier uses the broadcast frequency channel. The RINEX clock bias is already `-TauN`. The RINEX epoch is UTC and is converted to GPST with the navigation-header leap seconds. PZ-90.11 is treated as coincident with WGS84 at broadcast code-SPP level. Broadcast SPP clock priority is GPS, then Galileo, BeiDou, QZSS and GLONASS; each later constellation adds an ISB when a higher-priority constellation is present.

#### Phase 1.9a: Optional Huber-IRLS Doppler weighting and multi-constellation TDCP displacement

- **Continuous Huber-IRLS (`RobustWeightingPolicy`, `include/navref/fusion/robust_weighting.hpp`)**: Explicit opt-in (`RobustWeighting::None` by default for backward compatibility; `RobustWeighting::Huber` enables bounded IRLS). Given prior row standard deviation $\sigma_i$ and post-fit residual $r_i$, the normalized residual $u_i = |r_i| / \sigma_i$ maps continuously to $w_i = 1$ for $u_i \le k$ and $w_i = \max(w_{\min}, k / u_i)$ for $u_i > k$, entering WLS as effective standard deviation $\tilde{\sigma}_i = \sigma_i / \sqrt{w_i}$.
- **Multi-constellation Time-Differenced Carrier Phase (`solve_tdcp_displacement`, `include/navref/fusion/tdcp.hpp`)**: Between two selected epochs $(t_0, \mathbf{r}_0)$ and $(t_1, \mathbf{r}_1)$ ($\Delta t = t_1 - t_0 \in [\Delta t_{\min}, \Delta t_{\max}]$) sharing continuous, half-cycle-resolved, slip-free carrier phase observations on common `(SatelliteId, SignalId)` links across GPS, Galileo and BeiDou (and enforcing unchanged broadcast ephemeris record, matching `arc_id` when present, and nondecreasing `lock_time_s` when enabled), the nonlinear displacement model is
  $$
  \Delta \Phi_{i,\mathrm{obs}} = \lambda_i\big(\phi_i(t_1) - \phi_i(t_0)\big)
  = \big(\|\mathbf{q}_{1,i} - (\mathbf{r}_0 + \Delta\mathbf{r})\| - \|\mathbf{q}_{0,i} - \mathbf{r}_0\|\big)
    + \Delta b
    - c\big(\Delta t_{s,i}(t_{\mathrm{tx},1}) - \Delta t_{s,i}(t_{\mathrm{tx},0})\big)
    + \Delta T_i - \gamma_i \Delta I_{\mathrm{L1},i} + \Delta \text{other}_{\mathrm{phase},i},
  $$
  where $\mathbf{q}_{k,i}$ is the Sagnac-rotated ECEF satellite position at reception $t_k$, $\Delta\mathbf{r} = \mathbf{r}_1 - \mathbf{r}_0$ is the 3D antenna displacement in ECEF metres, and $\Delta b = b_1 - b_0$ is the single shared receiver clock-bias increment in metres (constant inter-system biases cancel identically in time differences; integer receiver clock resets such as a $+21\ \mathrm{ms}$ RAWX reset are absorbed cleanly into $\Delta b$ without biasing $\Delta\mathbf{r}$). Gauss-Newton holds $\mathbf{q}_{1,i}$ fixed at the current link's solved transmit epoch ($< 0.1\ \mathrm{mm}$ error for $< 10\ \mathrm{m}$ initial seed error) with exact analytic Jacobian $[-\mathbf{u}_{1,i}^T,\; 1]$, and optional outer Huber-IRLS for unflagged cycle slips (exposing explicit `irls_converged` diagnostics). In Precise mode, per-link `clock_datum_id` / `clock_sources` mismatches and `PreciseClockDiscontinuity` transitions are explicitly excluded via `ClockDiscontinuity`. Returns $\Delta\mathbf{r}$, mean velocity $\bar{\mathbf{v}} = \Delta\mathbf{r} / \Delta t$, $\Delta b$, conditional $4 \times 4$ covariance, explicit exclusions, and propagated `ReceptionTimeStatus` metadata.

#### Phase 1.9b: Chronos two-state bias-drift clock tracker (`ChronosClockTracker`)

`ChronosClockTracker` (`include/navref/core/chronos_clock_tracker.hpp`) maps monotonic unwrapped native sensor ticks $s$ to GPST using a two-state bias-drift Kalman filter $\mathbf{x} = [b,\; d]^T$ over nominal elapsed time $\tau(s) = (s - s_0) / r_{\mathrm{nom}}$ (with caller-supplied $r_{\mathrm{nom}} > 0$):
$$
\hat{t}_{\mathrm{anchor}}(s) = t_0 + \tau(s) + b(s), \qquad
b_{k|k-1} = b_{k-1} + \big(d_{\mathrm{ff}}(\bar{T}) + d_{k-1}\big)\Delta\tau, \qquad
d_{k|k-1} = d_{k-1},
$$
with integrated-Wiener process covariance $Q(\Delta\tau) = q_d \begin{bmatrix} \Delta\tau^3/3 & \Delta\tau^2/2 \\ \Delta\tau^2/2 & \Delta\tau \end{bmatrix} + \mathrm{diag}(q_b\Delta\tau, 0)$ (supporting optional cold-start `warmup_q_multiplier`) and Joseph-form scalar updates ($H = [1, 0]$) from single or multi-anchor-averaged observations (`update_averaged`). Optional linear thermal feedforward (`ThermalFeedforwardModel`, disabled by default) computes $d_{\mathrm{ff}}(T) = r_{\mathrm{nom}} / \big(r_{\mathrm{ref}} + k_T (T - T_{\mathrm{ref}})\big) - 1$. On an explicit `receiver_clock_reset`, `ClockResetMode::BiasOnly` preserves residual drift $d$ while inflating $P_{bb} = \sigma_{b,\mathrm{reset}}^2$, zeroing $P_{bd}$, and incrementing `segment_id`. Physical time-offset calibration (`PhysicalOffsetCalibration`: $t_{\mathrm{phys}} = \hat{t}_{\mathrm{anchor}} + \delta t_{\mathrm{off}}$ with quadrature uncertainty $\sqrt{\sigma_{\mathrm{kf}}^2 + \sigma_{\mathrm{off}}^2}$) is stored separately from the tracked anchor timeline and governed by explicit `ClockSyncStatus::{Unresolved, RelativeRateTracked, PhysicalOffsetCalibrated}`.

#### Phase 1.9c: 21-state Delayed-State TDCP-ESKF dynamic time-offset calibrator (`calibrate_tdcp_time_offset`)

`calibrate_tdcp_time_offset` (`include/navref/fusion/tdcp_time_offset_calibrator.hpp`) estimates the additive physical IMU-to-GNSS time offset $t_{\mathrm{IMU,phys}} = t_{\mathrm{IMU,anchor}} + \delta t_{\mathrm{off}}$ via smooth profile likelihood on a 21-state Delayed-State (Stochastic-Cloning) Error-State Kalman Filter in local NED:
$$
\delta\mathbf{x} = \big[\delta\Delta\mathbf{p}^n(3),\; \delta\mathbf{v}^n(3),\; \delta\boldsymbol{\theta}(3),\; \delta\mathbf{b}_a(3),\; \delta\mathbf{b}_g(3),\; \delta\mathbf{l}^b(3),\; \delta\boldsymbol{\theta}_0(3)\big]^T.
$$
At each TDCP interval $[t_0, t_1]$, nominal IMU kinematics are integrated over $[t_0 - \delta t_{\mathrm{off}},\; t_1 - \delta t_{\mathrm{off}}]$ with exact linear sub-sample boundary interpolation and sparse exact $21\times 21$ covariance propagation ($R_{nb}^{\mathrm{true}} = R_{nb}\exp([\delta\boldsymbol{\theta}]_\times)$, $F_{v,\theta} = -R_{nb}[\mathbf{f}]_\times \Delta t$, $F_{\theta,\theta} = \exp(-\boldsymbol{\omega}\Delta t)$), stochastically cloning $\boldsymbol{\theta}_0 \leftarrow \boldsymbol{\theta}$ and resetting $\Delta\mathbf{p}^n \leftarrow \mathbf{0}$ at $t_0$. The TDCP antenna displacement prediction $\hat{\mathbf{z}} = \Delta\mathbf{p}^n + (R_{nb,1} - R_{nb,0})\mathbf{l}^b$ has exact Jacobian $H_{\Delta p} = I_3$, $H_\theta = -R_{nb,1}[\mathbf{l}^b]_\times$, $H_l = R_{nb,1} - R_{nb,0}$, $H_{\theta_0} = +R_{nb,0}[\mathbf{l}^b]_\times$. To eliminate discrete gating steps across $\delta t_{\mathrm{off}}$, updates use everywhere-$C^\infty$ Student-t ($\ell_t = \frac{1}{2}\log\det S + \frac{\nu+3}{2}\log(1 + m^2/\nu)$, $w_t = \nu/(\nu+m^2)$) or Smooth Pseudo-Huber ($\ell_h = \frac{1}{2}\log\det S + \delta^2(\sqrt{1+m^2/\delta^2}-1)$, $w_h = (1+m^2/\delta^2)^{-1/2}$) weights with Joseph-form covariance update and $\mathrm{SO}(3)$ right-Jacobian reset. Coarse-to-fine profile minimization on a fixed covered interval set yields $\hat{\delta t}_{\mathrm{off}}$, curvature uncertainty $\sigma_{\mathrm{prof}} = (\partial^2\mathrm{NLL}/\partial(\delta t)^2)^{-1/2}$, and deterministic stationary block-bootstrap CI/$\sigma_{\mathrm{boot}}$, exporting `PhysicalOffsetCalibration` only when dynamic excitation and interior-optimum gates pass.



### Phase 1.6b: GPS code stochastic model and correlated WLS

Tracking supports reported sigma, CN0 or Hybrid. Code-noise floor and CN0 tracking sigma are scaled by chip rate relative to GPS L1 C/A at $1.023\,\mathrm{MHz}$: L5, E5a, E5b, B2a and B3I use $10.23\,\mathrm{MHz}$, B1I uses $2.046\,\mathrm{MHz}$, and GLONASS C/A uses $0.511\,\mathrm{MHz}$. A receiver-reported sigma is left unscaled. For CN0 $C$ in dB-Hz, $\sigma_C=s_{\rm chip}\sigma_{\rm ref}10^{(C_{\rm ref}-C)/20}$. Hybrid selects $\max(s_{\rm chip}\sigma_{\rm floor},s_{\rm raw}\sigma_{\rm raw},\sigma_C)$ over permitted available estimates, rather than adding two potentially redundant estimates of tracking noise. The selected dominant source and candidate sigmas are reported; exact ties prefer floor, then reported sigma, then CN0. Signal-specific tracking overrides and missing-input policies are explicit. Elevation below the configured positive mask is rejected. Multipath uses the same chip-rate scale, a stronger CN0 law $10^{(C_{\rm ref}-C)/10}$, and a weak elevation blend $1+0.25(m(E)-1)$ of the configured mapping, so a CN0 drop outweighs an elevation drop. Troposphere defaults to cosecant mapping, ionosphere defaults to a spherical thin shell $m_I(E)=[1-(R_e/(R_e+h_I)\cos E)^2]^{-1/2}$ with 6371 km radius and 450 km shell height. Each mapping is separately configurable as cosecant, thin shell or constant. Slant overrides replace the corresponding mapped default, not add to it. Product mode selects only the orbit/clock and residual satellite code-bias defaults; atmospheric residual defaults are independent of that mode. These are empirical initial parameters, not calibrated F9K or product performance. The convenience geometry adapter assumes an attested compatible ECEF reference ellipsoid.

The four-state receiver clock absorbs the hardware delay of a declared exact reference signal (default GPS L1 C/A). Any other code uses a caller-attested receiver calibration when one is supplied; otherwise the default solver estimates one receiver bias for that signal. The caller must not apply the same correction in other_code_m. Residual calibration sigma is a shared zero-mean error across satellites of the same exact signal, not an independent code noise; correlations between different calibration signals are not modeled. Default accept at most one code per satellite per frequency band, in caller preference order after path/bias/noise checks. Every accepted frequency of a satellite enters the solve before RAIM. Uncalibrated non-reference codes are estimated by default: each such signal with at least two accepted rows adds one receiver inter-frequency bias state. Set `estimate_uncalibrated_signal_bias` to false to exclude those signals. An expired or otherwise invalid listed calibration is still excluded and is not replaced by estimation. FDE removes the worst code row, so another frequency of the same satellite may remain. PDOP is computed from one row per satellite and from the position, clock and inter-system bias columns only. Receiver inter-frequency bias columns are omitted, so an estimated bias state does not make PDOP undefined when the satellite count equals the geometry dimension. The estimated bias is relative to that constellation's clock-reference signal and is reported with its marginal sigma.

Ionosphere provenance is diagnostic rather than a blanket independence gate. Unknown source is allowed with a reported independent approximation. For a bound dual-frequency filter estimate, use its epoch, receiver, satellite, exact GF pair, arc, $P_{II}$ and current-code sensitivity $g=\partial\hat I/\partial(P_5-P_1)$; no additional default or override ionosphere variance is added. For accepted sequential code/phase KF updates, $g=e_1^T(I-K_\phi H_\phi)K_P$ with the update decisions and gains held fixed. GF-code initialization gives $g=1/(\gamma-1)$; external initialization, prediction-only or no accepted code update gives $g=0$. The filter also reports the GF code variance $V_{\rm GF}$ used in the update. This sensitivity is not a derivative through NIS gating or arc resets.

Write the filtered delay error as $e_I=g\,d^T\varepsilon+e_h$ with $d$ selecting the exact L5-minus-L1 code pair, and $P_h=P_{II}-g^2 V_{\rm GF}\ge 0$ under the filter's modeled independent current code/phase/history noise. Reject materially negative $P_h$ (roundoff-scale negative values are clamped to zero only after validation). Let $R_0$ be the raw code error budget excluding filtered ionosphere, $\Gamma$ map each satellite's L1 ionosphere error into the code rows, and $G$ contain the per-satellite row $g\,d^T$. With both exact GF inputs present, propagate
$$
T=I-\Gamma G,\qquad R'=T R_0 T^T+\Gamma P_h\Gamma^T.
$$
This includes the two cross terms in $R'=R_0+\Gamma P_I\Gamma^T-C_{\varepsilon I}\Gamma^T-\Gamma C_{\varepsilon I}^T$, and propagates receiver calibration common errors through the raw code transform. The instantaneous GF variance is recomputed from $d^TR_0d$ rather than blindly using a possibly different filter variance; the remaining history/phase uncertainty is taken from the KF. This is a conditional model, not a proof that historical calibration errors are independent. Record both GF variances and the selected propagation method.

If one exact GF input is absent, retain usable corrected code. Bound the unresolved current-code contribution with its modeled marginal standard deviations $u_i=\gamma_i|g|\sqrt{V_{\rm GF}}$; $U=n_a\operatorname{diag}(u_i^2)$ bounds arbitrary covariance among the $n_a$ active unresolved rows under those marginal variances. For known covariance $R_k$, use the Young/Cauchy upper bound $(1+\eta)R_k+(1+1/\eta)U$ with $\eta=\sqrt{\max_i U_{ii}/(R_k)_{ii}}$. This is conservative only conditional on the modeled missing-pair variances and the other independence assumptions; it is not an exact covariance. Zero gain uses the posterior variance directly. During direct GF-code anchoring, the paired corrected codes can be redundant in the common-geometry approximation. Retain the first preferred row with the already propagated marginal covariance, rather than jittering the singular pair or discarding the satellite. Unbound same-epoch direct estimates and jointly estimated states remain inadmissible; deliberately neglected ionosphere requires a zero correction and explicit positive slant residual uncertainty.

For row $i$ from satellite $s_i$ and exact signal $f_i$, define $d_i=\sigma_{\rm track,i}^2+\sigma_{\rm mp,i}^2+\sigma_{\rm bias,i}^2+\sigma_{\rm ext,i}^2>0$ and $b_i=[\sigma_{\rm oc,i},\sigma_{\rm tropo,slant,i},\gamma_i\sigma_{\rm iono,slant,L1,i}]^T$ with $\gamma_i=(f_{L1}/f_i)^2$. Let $u_i$ be the residual receiver calibration sigma. The model is
$$
R_{ij}=d_i\delta_{ij}+\mathbf 1_{s_i=s_j}b_i^Tb_j+\mathbf 1_{f_i=f_j}u_i u_j.
$$
For unfiltered ionosphere (or the raw budget before the filtered propagation above), this is $D+BB^T$ with one independent latent variable per satellite/source and receiver/signal. The SPP adapter owns the receiver calibration term; callback budgets must not duplicate it. Other cross-satellite, inter-signal calibration and temporal correlations are not modeled. The legacy absolute sigma is external independent uncertainty, not tracking noise.

For full SPD $R$, use $S=\operatorname{diag}(\sqrt{R_{ii}})$ and $C=S^{-1}RS^{-1}$. Check finite entries, positive diagonal and normalized symmetry, average only within the configured tolerance and set the normalized diagonal exactly to one. Partition exact structural zero connectivity into blocks (not approximate thresholding), check the global normalized eigenvalue range $\lambda_{\min}>\epsilon_{\rm rel}\lambda_{\max}$ and $\lambda_{\max}/\lambda_{\min}\le\kappa_{\max}$ (defaults $10^{-12}$ and $10^{12}$). These gates reject spurious positive pivots from normalization of singular matrices, separately from design matrix conditioning. Factor each block by Cholesky; singleton blocks divide by sigma directly. Whiten each block by triangular solves and scatter to original row order, followed by thin SVD. No inverse of $R$, jitter, clipping or pseudoinverse. The condition diagnostic refers to normalized correlation, not the unscaled R.

Outer reweighting: initialize product selection once. Within each nonlinear solve freeze accepted rows, deterministic source identities and covariance factor; compare every trial using the same $J_k(x)=v(x)^TR_k^{-1}v(x)$. After inner convergence, independently refresh the initially product-available links at the converged geometry under the same session/product restrictions, re-screen corrections and noise, and compare row/provenance identities and the maximum entrywise covariance change divided by the larger marginal scales of both matrices. If consistent within tolerance (default $10^{-3}$), return the inner solution and its actual R; otherwise perform up to two additional outer solves by default. Zero additional solves explicitly requests frozen weights with final inconsistency diagnostics. An exhausted/inadmissible refresh returns ReweightingNonConvergence when enabled. No newly product-unavailable-at-seed links are acquired, no second begin_epoch, and a seed must already support an observable inner solve. Reweighting is feasible GLS, not full state-dependent Gaussian maximum likelihood (which also includes $\log\det R(x)$). At least four distinct satellites and full state rank remain required. Numerical convergence is not integrity or calibrated accuracy.

## 8. Smoothing baseline

For a linear Gaussian model (or a consistent local linearization), store the filtered and predicted means/covariances and transition cross-covariance:

$$
C_k=P_{k|k}\Phi_k^T,\qquad A_k=C_k(P_{k+1|k})^{-1}.
$$

$$
\begin{aligned}
x_{k|N}&=x_{k|k}+A_k(x_{k+1|N}-x_{k+1|k}),\\
P_{k|N}&=P_{k|k}+A_k(P_{k+1|N}-P_{k+1|k})A_k^T.
\end{aligned}
$$

These Euclidean equations are a reference, not a complete manifold/dynamic-state RTS implementation. For rotations, compute differences and injections through boxminus/boxplus and transport covariances to consistent tangent spaces. For changing state sets retain cross-covariance and identity maps, including reset transforms. Derive and validate these mappings before coding the smoother. Do not treat two filters that share observations as independent; derive a consistent information combination.

### Implemented manifold RTS smoother (Phase 2.3)

The first smoother records a consistent persistent state: 15D INS, or 18D when the antenna lever arm is estimated. A predicted snapshot may be taken while a 6D TDCP clone is still active; the recorded predicted covariance is then the persistent marginal block. The clone is marginalized before the filtered snapshot, so adjacent filtered epochs keep the same dimension. History is recorded at filter epochs, not at every IMU sample. The stored transition is the composite map from the previous filtered tangent to the current predicted tangent: $\Phi=\mathrm{diag}(\Phi_{15},I_3)$ when the lever arm is present. Process covariance is retained for diagnostics; the RTS gain uses the recorded predicted covariance, which already contains that process noise.

Right perturbations remain $R_{\mathrm{true}}=R\operatorname{Exp}(\delta\theta^b)$. After a forward injection $d$, the ESKF reset is $P^+=G(d)P_{\mathrm{post}}G(d)^T$ with $G(d)$ equal to $J_r(d_\theta)$ on each attitude block and identity elsewhere. The same map is inverted when a covariance must move from a corrected tangent back to its reference tangent:

$$
P_{\mathrm{ref}}=G(d)^{-1}P_{\mathrm{corr}}G(d)^{-T}.
$$

At the last epoch the smoothed estimate is the filtered estimate. For $k=N-1,\ldots,0$:

1. Form $\Delta_{k+1}=x_{k+1|N}\boxminus x_{k+1|k}$ in the predicted tangent of epoch $k+1$.
2. Transport $P_{k+1|N}$ from the smoothed tangent of epoch $k+1$ into the filtered tangent of that epoch, then into the predicted tangent, using the two recorded injections $x_{k+1|N}\boxminus x_{k+1|k+1}$ and $x_{k+1|k+1}\boxminus x_{k+1|k}$.
3. Solve $A_k P_{k+1|k}=P_{k|k}\Phi_{k+1,k}^T$ by LDLT, without an explicit inverse.
4. Inject $\delta_k=A_k\Delta_{k+1}$ into the filtered nominal state at epoch $k$.
5. Update the covariance in the filtered tangent of epoch $k$, then reset it into the smoothed tangent with $G(\delta_k)$.

The last-epoch covariance stays in the filtered tangent, which coincides with the smoothed tangent there. Loewner checks transport $P_{k|N}$ back to the filtered tangent before comparing it with $P_{k|k}$. A rank-deficient predicted covariance is a numerical failure; the smoother does not invent constraints on null directions. Changing state sets, integer ambiguity decisions and fusion of a float solution with its derived fixed solution remain out of scope.

Code: `src/fusion/rts_smoother.cpp`. Tests: `tests/fusion/rts_smoother_test.cpp` (linear-Gaussian batch MAP agreement, clone-aware history guards, 18D lever-arm recording, covariance contraction, and a synthetic 60 s GNSS outage).

## 9. State lifecycle and estimator interfaces — accepted baseline

### 9.1 Gaussian state augmentation

Let the existing local error have covariance $P$. For a new state initialized by a function of the existing state and independent noise, $\delta z=J\delta x+\eta$, with $\operatorname{Cov}(\eta)=Q_z$:

$
P_{\rm aug}=\begin{bmatrix}P&PJ^T\\JP&JPJ^T+Q_z\end{bmatrix}.
$

Independent initialization is the special case $J=0$. If $\eta$ is correlated with the existing error, define $C=\operatorname{Cov}(\delta x,\eta)$; the upper-right block becomes $PJ^T+C$, and the lower-right becomes $JPJ^T+JC+C^TJ^T+Q_z$. When initialization is derived from an observation, subsequent reuse of that observation requires a consistent treatment of the shared noise/information. An independent prior must not be fabricated for a measurement-derived state.

### 9.2 Marginalization, conditioning and reset

Partition the joint Gaussian into retained states $x$ and retiring states $z$, with covariance blocks $P_{xx},P_{xz},P_{zx},P_{zz}$. Marginal removal retains mean $\mu_x$ and covariance $P_{xx}$. It does not impose a constraint on $z$.

If $z=z^\star$ is known exactly and $P_{zz}$ is nonsingular, conditional estimation instead gives

$
\mu_{x|z}=\mu_x+P_{xz}P_{zz}^{-1}(z^\star-\mu_z),\qquad
P_{x|z}=P_{xx}-P_{xz}P_{zz}^{-1}P_{zx}.
$

For noisy independent observation of $z$, add its covariance to the innovation covariance. For manifold states apply the conditional correction in the declared local tangent space and reset covariance appropriately. In information form, marginalizing nuisance variables corresponds to the Schur complement (when the eliminated block is invertible); simply deleting their information rows/columns is not marginalization. In factor graphs marginalization may produce a dense prior at a particular linearization point.

A physical reset is a model change: retire the old state identity and initialize a new state with a specified conditional or independent distribution. This differs from an ESKF tangent reset, which changes coordinates around an updated nominal state without replacing the physical variable.

### 9.3 Reparameterization

For a coordinate change $\delta x'=T\delta x$, transform the full covariance $P'=TPT^T$. If only one block changes, transform its cross-covariance with every other block as well. For a nonlinear transform use the local Jacobian between declared tangent points; the resulting covariance is a first-order approximation. Noninvertible maps require explicit treatment of information loss or new uncertain directions.

For receiver clock reference switching from GPS to constellation $q$, with $\beta_{\rm GPS}=0$,

$
b'=b+\beta_q,\qquad \beta'_j=\beta_j-\beta_q
$

for all retained $j\ne q$ (including GPS). The transformation preserves every modeled per-system clock $b+\beta_j$. Drift transformation depends on whether ISB drifts exist. Temporary lack of GPS observations is not itself a reason to discard a prior-supported GPS clock; evaluate the observability of the chosen parameterization.

### 9.4 Ambiguity reference changes

For compatible double-difference carrier ambiguities $n_i^{(r)}=a_i-a_r$, where $a_i$ is a single-difference integer ambiguity on a continuous arc, switching reference from $r$ to $q$ gives

$
n_i^{(q)}=n_i^{(r)}-n_q^{(r)},\qquad
n_r^{(q)}=-n_q^{(r)}.
$

On the same complete satellite/arc set, the transformation matrix $U$ is integer unimodular (its inverse is also integer, determinant magnitude one). It preserves the integer lattice, and $P'_{nn}=UP_{nn}U^T$, $P'_{xn}=P_{xn}U^T$. With unavailable arcs use a justified partial mapping or reinitialize; do not extrapolate an integer across a slip.

### 9.5 Integer ambiguity resolution

Partition the float solution into other continuous state coordinates $x$ and integer-candidate coordinates $a$. With positive definite float ambiguity covariance $P_{aa}$, integer least squares solves

$
\check a=\arg\min_{z\in\mathbb Z^m}(z-\hat a)^TP_{aa}^{-1}(z-\hat a).
$

LAMBDA/mLAMBDA searches the lattice efficiently; validation is a distinct decision. For a validated subset $a$ with exact integer constraint, the Gaussian conditional solution is

$
\hat x_{\rm fix}=\hat x+P_{xa}P_{aa}^{-1}(\check a-\hat a),\qquad
P_{x,\rm fix}=P_{xx}-P_{xa}P_{aa}^{-1}P_{ax}.
$

For partial fixing, $x$ includes unfixed ambiguities. With nonlinear nominal states inject local corrections through boxplus and reset the conditional covariance. The result is conditional on the chosen integers being correct; it does not include the risk of an incorrect fix. Keep a float estimation branch independent of the conditional output in the initial implementation. Do not reuse the fixed solution as an independent observation of the float solution.

### 9.6 Cross-covariance with dynamic dimensions

For a local linear Gaussian transition $\delta x_{k+1}=F_k\delta x_k+w_k$ with $w_k$ independent of $\delta x_k$, $F_k$ may be rectangular, and

$
P_{k+1|k}=F_kP_{k|k}F_k^T+Q_k,\qquad
C_k=P_{k|k}F_k^T.
$

More generally, $C_k$ is the actual joint cross-covariance, not necessarily this simple product if transition noise is correlated with the prior. Given a consistent Gaussian joint distribution, the RTS gain is $A_k=C_kP_{k+1|k}^{-1}$ on identifiable directions, even when adjacent dimensions differ. Use a rank-aware solve when appropriate and do not invent constraints on null directions. Store the mapping, predicted layout and tangent points. State retirement may still allow inference about earlier states through their cross-covariance with retained states. A newly augmented independent state contributes no direct backward information about earlier states; correlated initialization changes that conclusion.

Before manifold RTS, express the next smoothed uncertainty in the tangent space of its predicted state, then express the updated uncertainty at the new smoothed nominal state. Derive the exact local Jacobian mappings for the adopted approximation, including ESKF injection/reset. Discrete fixes and non-Gaussian candidate uncertainty are not ordinary Gaussian transitions.

### 9.7 Numerical representation

Covariance-form KF is the reference backend. Alternate representations may use $P=UDU^T$ with unit upper triangular $U$ and diagonal $D$, or $P=SS^T$ with a square-root factor $S$ (orientation documented). The backend exposes operations, selected covariance queries and explicit snapshots rather than requiring mutable dense covariance. Rank, conditioning and positive semidefiniteness checks must follow the actual representation; declare failure and any regularization instead of silently altering uncertainty. The common independent-noise KF formulas in Section 5 do not cover correlated prior/measurement noise without modification.


## 10. Validation and references

Every implemented model should record assumptions, units, sign conventions, derivation, numerical approximations, implementation location and corresponding tests here. Add test references alongside code; this document is not evidence of a validated implementation.

Initial references:
- Joan Sola, Quaternion kinematics for the error-state Kalman filter: https://arxiv.org/abs/1711.02508
- Existing project engineering documents: [architecture](architecture.md), [data pipeline](data-pipeline.md), [navigation conventions](navigation-conventions.md), [GNSS conventions](gnss-conventions.md), [estimator and state management](estimator-state-management.md).

Model-specific references and test evidence are added with each implemented section. A section that only states a baseline, with no implementation note, is design rather than a claim that the code exists.

Phase 1.6 review: independent deterministic path and initial noise callbacks; optional total ECEF code-path gradient, otherwise flagged frozen-path approximation. Default selects first eligible code per satellite (caller orders calibrated preferred signals); independent multicode requires explicit opt-in. The accepted rows and weights remain fixed. Strict local context is refreshed only for same-source precise products with screened CLK continuity, unchanged bias interval and overlapping orbit polynomials agreeing at both query epochs (0.01 m, 0.0001 m/s). Broadcast record, BIA interval and source changes remain rejected. Covariance factor and singular spectrum diagnostics are retained; dense covariance must be numerically positive definite. Check convergence after the last permitted update. Product selection history is not estimator acceptance history.

The independent synthetic Precise SPP reference uses static native APC positions, constant CLK bias, nonzero OSB and position-dependent path corrections. A separate light-time fixed-point computation generates measurements; finite-difference Jacobians verify covariance. This synthetic geometry is not a realistic orbital or multipath simulation. Line search permits roundoff-level objective ties only if the candidate's full WLS increment independently meets both convergence thresholds.


### Phase 1.7a — fixed-position Doppler velocity WLS

At fixed receiver antenna position and frozen product/atmosphere-rate context, the vacuum range rate is affine in receiver velocity:
$$
\dot\rho=\frac{u^T(w-v_r)}{d},\qquad
d=1+\frac{u^T(w+\omega_e\times q)}{c},\qquad
\dot t_s=1-\frac{\dot\rho}{c}.
$$
Here $q,w$ are the rotated satellite position and velocity defined by the shared light-time model. The observable is $z=-\lambda D$ in m/s, and the prediction is
$$
h=\dot\rho+\dot b_r-c\dot{\delta t}_s\dot t_s+
\dot T-\gamma\dot I_1+\dot A.
$$
The fixed-position four-state design row is
$$
H_i=\left[-(1+\dot{\delta t}_s)u_i^T/d_i,\quad 1\right].
$$
With a finite seed velocity and zero drift, solve the affine increment by existing whitened thin-SVD WLS. Add the velocity increment to the seed; the clock drift equals the fourth increment. Absolute independent range-rate sigma may be caller-supplied or converted from raw Doppler Hz (receiver tracking component only, not a calibrated total error budget) via $\sigma_{\dot\rho}=\lambda\sigma_D$. Postfit residual is $r-H\Delta x$ and covariance is the conditional WLS covariance, not scaled by residual variance. Position uncertainty, cross-satellite Doppler correlation, time-variable receiver inter-signal phase biases, and velocity-dependent path-rate derivatives are not modeled; calibrated external rate terms may be supplied. Default one accepted Doppler signal per satellite in caller preference order; failed rows do not block subsequent candidates. This fixed-position solver does not form an SPP/velocity cross-covariance and does not claim an empirical calibration. Sequential epoch orchestration is Phase 1.7c and still returns separate covariances.

### Phase 1.7b — independent Doppler stochastic model

All sigmas are in m/s. Receiver-reported Hz sigma becomes $\lambda\sigma_D$; CN0 uses a rate-domain reference $\sigma_C=\sigma_{\rm ref}10^{(C_{\rm ref}-C)/20}$. Hybrid uses the maximum of available estimates and floor. Signal-specific tracking policies, elevation mask, projected orbit-rate and range-equivalent satellite clock-rate budgets, empirical multipath/troposphere/ionosphere rate mapping and other independent residual budgets are configurable. Defaults are illustrative, not calibrated F9K statistics. Slant overrides replace the corresponding budgets. Ionosphere sigma uses L1 reference and frequency factor $\gamma_i$; empirical elevation mapping is not the time derivative of delay mapping.

Doppler consumes the ionosphere module's GF-filter rate $\widehat{\dot I}_1$ and marginal variance (covariance(1,1)), not a rate derived from current Doppler. Initial rate zero is not a measured estimate. The existing anchored GF KF also accepts code updates; a standalone CP-only rate estimator without a delay anchor is future work. CP and Doppler tracking errors are treated approximately independent. Explicit external rate and residual budget may also be supplied. There is one common receiver clock drift state for L1/L5; no receiver shared-rate covariance or inter-signal drift state.

Independent total sigma is the Euclidean norm of component sigmas. Positive finite sigma below the configured minimum is floored; above the maximum it is rejected rather than artificially upweighted. Defaults 0.02 and 1 m/s also apply to external absolute sigma. The four-state solve directly divides rows by effective sigmas and uses thin SVD, without forming measurement R. State covariance remains conditional on fixed receiver position and the independent residual model; no residual scaling, position uncertainty propagation or P/V covariance yet. Generic correlated WLS and SPP GF covariance remain available.


### Phase 1.7c — sequential position and velocity

Select code and Doppler product coverage once at the reception epoch. Project the locked context into code-only and Doppler-only row masks without modifying selector history. Run existing SPP on the code subset; update Doppler geometry at the converged ECEF antenna position using the initial Doppler subset and verified local context refresh. No new links are added. A code-only product failure need not exclude a valid Doppler row. Position failure stops the sequential solve; velocity failure retains the position result.

Write $a=[p^T,b]^T$ and $q=[v^T,\dot b]^T$. The position WLS returns its four-state covariance $P_a$; the velocity WLS returns its four-state conditional covariance $P_{q|p}$ at the fixed SPP position. Both retain their existing observation models and noise weighting. One velocity WLS is performed on a successful epoch. No position sensitivity, additional perturbation solves, combined covariance or inter-epoch covariance time update is computed. A downstream estimator may initialize from the two separate covariance blocks under an explicit block-diagonal approximation; this does not assert that the position and velocity errors are statistically independent. Complete same-epoch uncertainty propagation, dynamic state coupling and temporal covariance management are outside this single-epoch solver. No real-data validation yet.
