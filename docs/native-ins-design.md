# Native time-domain INS — parallel design (not implementation)

## Scope and contracts

Develop mathematical INS primitives and synthetic validation separately from
absolute sensor clock mapping. Inputs must preserve source domain, segment,
native tick, declared candidate seconds-per-tick and uncertainty provenance.
Do not label approximate native duration as calibrated GPST. No hard-coded
42726 Hz or assumptions that RAW and MEAS share physical sample times.
Use existing manifold conventions; keep the time update independent from
GNSS measurement update. Frame conventions (ECEF or navigation frame,
body axes, gravity/earth rotation, quaternion perturbation side) must be
explicit in the implementation design and consistent with the core Manifold.

- RAW: shared six-axis tag is a candidate sample epoch; retain mask and
  reject incomplete observations as complete increments.
- MEAS: gyro and accelerometer are asynchronous groups; retain individual
  native tags, combine only using explicit interpolation/integration policy
  with known bracket and no extrapolation through gaps.
- Input gaps: separate Clock Segment and Measurement Availability Segment.
  Missing observations are not zero motion. Do not bridge long gaps with
  last-value integration or fabricate measurement covariance. Mark invalid
  propagation or start a new supported trajectory segment; define a bounded
  optional short-gap policy only after experiments.

## Proposed implementation increments

1. SO(3)/Quaternion conventions and unit-tested Exp/Log, composition,
   perturbation and Jacobian checks; reuse existing manifold if present.
2. IMU native interval and increment representation: timestamp domain,
   seconds-per-tick candidate, gyro/accel units, sample vs increment
   semantics, availability and uncertainty. Validate wrap and gaps.
3. Strapdown time update on synthetic stationary/constant-rate/constant-
   acceleration cases; verify gravity, Earth rotation and integration
   convention independently. Coning/sculling methods compared only after
   sample semantics are clear.
4. Asynchronous gyro/accel resampling/integration and gap tests; compare
   RAW vs MEAS on same synthetic trajectory and separate native domains.
5. Error state Jacobians and noise/bias model; evaluate IMU noise separately.
6. After independent timing and motion calibration, integrate GNSS
   measurement update, smoothing and validated reference trajectory.

This is a design proposal, not a completed INS implementation. Phase 1
time mapping remains Unresolved; no reference trajectory quality claim.
