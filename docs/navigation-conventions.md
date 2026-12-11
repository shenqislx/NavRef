# Coordinate, Attitude and Error-State Conventions

Status: accepted design v0.2. Identifiers remain working labels.

All mathematical definitions, equations, derivations and explanations are maintained in the [Mathematical Reference](mathematical-reference.md), Sections 1–6 and 8. This document records engineering decisions and implementation requirements.

## Frames and units

- Use right-handed frames and column vectors; rotation naming specifies source and destination.
- ECEF is the initial mechanization frame and primary position/velocity frame. Use WGS 84 initially; retain realization and epoch metadata when known.
- Define local NED/ENU at an explicit geodetic origin. Use geodetic latitude/longitude and ellipsoidal height unless labeled otherwise.
- Distinguish native sensor, calibrated IMU body, and vehicle (forward/right/down) axes. Do not assume alignment. Vehicle constraints act in vehicle coordinates.
- The nominal state reference point is the IMU measurement origin. Model antenna reference point and frequency-dependent phase centers separately.
- Use SI units and radians internally, except native GNSS phase cycles and Doppler Hz.

## Nominal and error states

Store ECEF position/velocity, body-to-ECEF attitude, and body-frame gyro/accelerometer biases. Use Hamilton unit quaternions with scalar-first serialization; Eigen's internal coefficient order must not leak into files. Attitude error is right multiplicative, in body coordinates. The baseline 15D tangent ordering is position, velocity, attitude, gyro bias, accelerometer bias.

Provide common boxplus, boxminus and relevant tangent Jacobians as mathematical primitives, not a mandatory estimator superclass. Use them in ESKF, RTS, factor adapters and numerical derivative tests. Preserve distinct state identities and tangent spaces when extending or resetting states.

## Mechanization and covariance

Use ECEF mechanization including Earth rotation, Coriolis and effective gravity, avoiding duplicated centrifugal terms. Start with midpoint integration and random-walk biases; verify against analytical and higher-order references. Use consistent nominal and error dynamics, noise units and discretization. Van Loan serves as a reference for validating approximations.

Use explicit innovation signs, separate measurement update, injection and covariance reset. Preserve all cross-covariances. GNSS observation adapters incorporate lever-arm position and velocity corrections. Store mounting rotations separately from dynamic attitude.

## History and estimator adapters

Store filtered/predicted nominal states, covariances, transition/cross-covariance, reset maps and state identities. RTS uses consistent tangent spaces and state mappings. Factor graph libraries may use different perturbations, ordering and residual signs; adapt and finite-difference-test them.

## Acceptance tests

- Rotation composition, inverse, Exp/Log, quaternion ordering and sign equivalence.
- ECEF/geodetic/local frame round trips.
- Stationary Earth-fixed synthetic IMU: gravity and Earth-rate cancellation.
- Constant angular rate and synthetic translation against analytical/high-accuracy integration.
- Finite-difference F/H and lever-arm Jacobians using boxplus.
- Covariance reset, symmetry/PSD, cross-covariance and noise discretization.
- Rigid lever-arm velocity against numerical position derivative.
- Equivalent physical predictions in sequential and factor graph adapters.
- F9K native axes, units, measurement semantics and time mapping using actual logs.

## Deferred implementation decisions

Atlas, SO(3), and the 15D error-state primitives are implemented (Phase 0.4). GNSS signal models are specified in the GNSS conventions. Exact gravity model, integration fidelity, initialization, IMU noise, and actual F9K axes and mounting remain to be specified before mechanization. These INS conventions are the design for that later module.

## Phase 0.4 implementation notes

Atlas (`navref::atlas`) implements WGS84 geodetic/ECEF and fixed local ENU/NED transforms. SO(3) uses Eigen Hamilton quaternions, principal log and right-local perturbations. `NavState` and `InsErrorState` implement the fixed 15D manifold; `error_reset_jacobian` is a local reset map, not a full filter. The covariance inspector reports symmetry/PSD without modifying inputs; numerical Jacobians use per-coordinate central steps. See Mathematical Reference Sections 1–2 for numerical policies and tests. Gravity, lever-arm production models, initialization, propagation and the complete ESKF remain deferred.
