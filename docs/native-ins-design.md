# RAW-based native time-domain INS — implementation direction

ESF-RAW is the primary inertial input. ESF-MEAS is retained only for offline
cross-checks; no implicit fallback or shared physical clock assumption.

- Use ECEF as the initial design candidate, with an explicit Body-to-ECEF
  rotation, perturbation side and gravity/Earth rotation convention consistent
  with existing Manifold interfaces.
- Distinguish angular rate/specific force from delta angle/delta velocity.
  Retain native tick, clock domain, segment and declared candidate
  seconds-per-tick (including uncertainty); do not claim calibrated GPST.
- Assemble RAW axis observations by native epoch in the IMU input layer.
  Preserve incomplete/duplicate/conflicting records as diagnostics; never
  fabricate a complete increment. Separate clock continuity from measurement
  availability; do not propagate normally through missing observations.
- Develop and validate SO(3), increment representation and strapdown time
  update with known synthetic time scale; add coning/sculling and error-state
  Jacobians after sample semantics are defined.
- Chronos tracks an independently validated clock model; no thermal
  regression, receiver event research or model discovery in the core.
  GNSS measurement update and smoothing require validated time association.

This document records a future design direction, not an active implementation
plan. Defer INS implementation until the Sensor-to-GNSS synchronization
process is calibrated and validated; see direct-timebase-assessment.md.
Keep production Chronos and existing C++ unchanged in PR26.
