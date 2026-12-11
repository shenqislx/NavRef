# Estimator Interfaces and State Management

Status: accepted design v0.1. Names are descriptive working labels, not final identifiers. Mathematical definitions and derivations are maintained in the [Mathematical Reference](mathematical-reference.md), Section 9.

## 1. Abstraction boundaries

Separate navigation pipeline orchestration, navigation-specific estimation logic, and numerical estimation. Generic numerical kernels do not know satellite IDs, ambiguity arcs, IMU semantics or receiver protocols. Navigation logic decides which states and observations exist, requests physical predictions and noise, and manages state changes. The backend performs the mathematical operations with an appropriate uncertainty representation.

Do not force WLS, sequential filters, smoothers and factor graphs into a common predict/update superclass. Share immutable input datasets, run configuration, solution schema, quality metadata, physical models and manifold primitives. Use a thin run-level adapter per algorithm. Sequential filters, batch solvers and smoothers have separate internal contracts.

## 2. Sequential estimation interface

The initial reference backend is a conventional covariance-form KF using stable linear solves, Joseph covariance updates and explicit manifold injection/reset. Keep a generic linearized estimation kernel separate from nominal-state propagation and navigation-specific logic.

Conceptual sequential backend capabilities:
- predict using transition, process noise and optional control/error-mean propagation;
- update from residual, Jacobian and measurement covariance under declared noise-correlation assumptions;
- augment, marginalize, reparameterize and condition a continuous Gaussian state;
- apply error-coordinate reset and provide uncertainty blocks, cross-covariance or requested snapshots.

The navigation adapter owns nominal-state values, state semantics and manifold injection. A state transaction updates the nominal state, registry and uncertainty together or fails without partial mutation. A prediction/update must identify its layout and tangent point. Distinguish innovation Jacobian from residual derivative.

A U-D or square-root backend may keep factors rather than a dense covariance. Avoid requiring mutable dense P or materializing it at each step. Permit selected covariance queries and explicit full snapshots for diagnostics/reference smoothing. Test alternate backends against the covariance-form baseline within declared tolerances. Document unsupported capabilities rather than silently changing algorithms. Batch graphs manage keyed variables and factors; marginalization there must preserve the induced information factor and linearization assumptions when required.

## 3. Semantic state identity and layout

Use stable semantic StateKey values independent of dense index, with separate StateBlock descriptors (dimension, units, frame, manifold, lifetime) and a StateLayout snapshot (ordering, tangent slices and version). Continuous ambiguity keys include receiver or receiver pair, constellation, satellite, signal and unique tracking arc; double-difference coordinates also declare their reference/basis. Clock keys declare reference and constellation. Fixed-size nominal INS blocks coexist with dynamic GNSS and optional blocks.

The initial 15D INS error block is permanent within a navigation segment; clock/drift, ISBs, ambiguities and calibration blocks are included as needed. Semantic identities must not be reused across physical discontinuities. Reordering is a coordinate change, not a physical change. All model Jacobian blocks refer to keys or validated layout handles. Reject stale layout versions.

## 4. Lifecycle operations

Distinguish independent augmentation, correlated augmentation, marginal removal, conditioning, invertible reparameterization, stochastic reset and manifold reset. These are not interchangeable; see mathematical reference. Correlated initialization is required when a new state is derived from existing uncertain variables. If initialization uses measurements later reused in an update, account for the shared information rather than count it twice.

Removing a state from a covariance-form Gaussian marginalizes it; it does not condition it to zero. A reset replaces a physical state with a newly initialized variable and explicitly defines whether correlations survive. Coordinate transforms preserve means, covariance and cross-covariance, not only the affected subblock. If a datum change is noninvertible, explicitly model information loss or augmentation and observability.

## 5. Clock reference changes

Keep GPST conversion separate from receiver clock parameterization. Use a reference clock plus ISB as accepted in GNSS conventions. Temporary lack of a reference constellation is not by itself sufficient reason to switch if a prior/dynamic model still anchors the states; evaluate observability and uncertainty. In SPP, ensure the active parameters are identifiable. An actual change of clock reference maps all retained clock/ISB states and full covariance consistently. Clock drift and ISB drift transformations depend on their chosen state model.

## 6. Ambiguity lifecycle and integer resolution

Track observation validity independently from continuous arc identity. Missing observations may be tolerated when lock continuity can be established; otherwise close the arc. A slip or relevant half-cycle change closes the old arc and creates a new identity; never silently reuse its old estimate. Define retirement and reinitialization policies, and record reasons.

For RTK double differences, use an explicit reference satellite and basis per compatible signal group. A reference change preserves information when all required arcs exist through a unimodular integer basis transformation; otherwise use an explicit partial mapping or reinitialization. Preserve full covariance and all cross-block correlations.

Separate float estimation, integer candidate search, validation, and conditional fixed solution. LAMBDA/mLAMBDA is an integer search method, not a proof of correctness. Initially keep a persistent float filter and emit a separately computed conditional fixed solution when validation passes; do not feed that fix back into the float filter by default. Keep the fixed ambiguity set, integer vector, basis, test statistics and quality flags. Partial fixing is supported conceptually. Future fix-and-hold or fixed-branch smoothing requires explicit recovery and consistency rules. Do not give fixed solutions unqualified ground-truth status.

## 7. History and smoothing

An immutable state snapshot records nominal state, layout version, epoch, tangent convention, and uncertainty representation or snapshot. A history edge records the joint transition/cross-covariance from the filtered state at k to the predicted state at k+1, including any intervening state changes and reset maps. Cross-covariance may be rectangular when dimensions differ. Keep prediction and posterior at the next epoch distinct.

For a first implementation, support RTS over segments with a consistent state set, or a validated rectangular cross-covariance mapping; do not silently match dynamic states by index. State augmentation, deletion, discrete ambiguity decisions, and manifold tangent transport need their documented probabilistic treatment. Store history at defined state epochs, and handle output cadence separately. Initially smooth the float history; fixed-interval conditioning/ambiguity fixing is a subsequent design with explicit validation. Avoid fusing a float solution with its derived fixed solution as independent measurements.

## 8. Acceptance tests

- Compare numerical kernels with analytic linear Gaussian examples and equivalent representations.
- Verify state-key uniqueness, deterministic ordering, stale-handle rejection, and atomic layout/state/uncertainty transactions.
- Test correlated and independent augmentation, marginalization versus conditioning, reset and invertible transformations against full joint Gaussian calculations.
- Verify clock reference and ambiguity reference changes preserve equivalent observation predictions and covariance; verify integer lattice preservation for compatible DD bases.
- Verify arc separation, partial fixing, incorrect-fix rejection and float branch independence.
- Test covariance symmetry/PSD, ill-conditioned innovations, and declared failure policies; no silent diagonal jitter or covariance clipping.
- Validate rectangular transition/cross-covariance against a joint Gaussian batch reference and verify manifold tangent mappings before full RTS support.

## 9. Deferred

KF and RTS backends, ambiguity acceptance tests, initialization strategies, storage format, and full dynamic/manifold smoothing remain later design and implementation work. The generic whitened WLS kernel and the GPS SPP, Doppler, and sequential position/velocity adapters are implemented and tested. See Phase 1.6 below. This sequential-filter design is not an EKF or a smoother.

## Phase 1.6 initial WLS adapter

The generic SVD solver consumes a linear residual/Jacobian and independent absolute standard deviations, checks rank and conditioning, and returns a conditional covariance only for a full-rank solution. GPS SPP owns the four-state nonlinear iteration and fixed row set. It is stateless across epochs and does not implement any sequential-state interface. See the mathematical reference for assumptions and equations.

Phase 1.6 review: independent deterministic path and initial noise callbacks; optional total ECEF code-path gradient, otherwise flagged frozen-path approximation. Default selects first eligible code per satellite (caller orders calibrated preferred signals); independent multicode requires explicit opt-in. The accepted rows and weights remain fixed. Strict local context is refreshed only for same-source precise products with screened CLK continuity, unchanged bias interval and overlapping orbit polynomials agreeing at both query epochs (0.01 m, 0.0001 m/s). Broadcast record, BIA interval and source changes remain rejected. Covariance factor and singular spectrum diagnostics are retained; dense covariance must be numerically positive definite. Check convergence after the last permitted update. Product selection history is not estimator acceptance history.

Phase 1.6b review: the four-state clock reference is an exact code; non-reference code requires a valid receiver calibration. Default one code per satellite per band. Filtered same-epoch code-derived ionosphere is supported with bound KF sensitivity metadata; unknown provenance is permitted under a reported independent approximation. Unbound direct estimates and jointly estimated ionosphere remain unsupported. R includes receiver calibration residual correlation across satellites of the same signal, uses normalized spectral gates and exact structural blocks, and is frozen per inner solve. Outer re-screening may change the row set and weights, without reselection of session products or history mutation. See the mathematical reference and data pipeline for the precise contract.
