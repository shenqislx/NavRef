#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/fusion/robust_weighting.hpp"
#include "navref/gnss/epoch_products.hpp"
#include "navref/math/physical_constants.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace navref::fusion {

using TdcpPathEvaluator = std::function<std::optional<gnss::PathCorrections>(const gnss::EpochProductLink&)>;
/* Optional caller-supplied total phase-difference sigma in metres for a matched link pair. */
using TdcpSigmaEvaluator = std::function<std::optional<double>(
    const gnss::EpochProductLink& previous, const gnss::EpochProductLink& current)>;

struct TdcpPolicy {
    estimation::WlsPolicy wls;
    RobustWeightingPolicy robust;
    double min_dt_s{0.05};
    double max_dt_s{10.0};
    double min_elevation_rad{10.0 * kPi / 180.0};
    double zenith_phase_diff_sigma_m{0.01};
    double min_sigma_m{0.002};
    double max_sigma_m{0.25};
    std::size_t max_iterations{8};
    double displacement_tolerance_m{1e-6};
    double clock_tolerance_m{1e-6};
    bool require_same_broadcast_ephemeris{true};
    bool require_nondecreasing_lock_time{true};
};

enum class TdcpStatus {
    Success, InvalidInput, ModeMismatch, InvalidTimeStep, InsufficientPhase,
    RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance, NonConvergence
};

enum class TdcpExclusionReason {
    NotPhaseEligible, MissingPartner, CycleSlip, UnresolvedHalfCycle, ArcDiscontinuity,
    LockTimeReset, EphemerisChanged, ClockDiscontinuity, BelowElevationMask, MissingPath,
    InvalidWeight, DuplicateSatellite, PredictionFailure
};

struct TdcpExclusion {
    SatelliteId satellite;
    SignalId signal;
    TdcpExclusionReason reason;
};

struct TdcpRow {
    SatelliteId satellite;
    SignalId signal;
    double residual_m;
    double sigma_m;
    double weight{1.0};
};

struct TdcpSolution {
    Eigen::Vector3d origin_ecef_m;
    Eigen::Vector3d displacement_ecef_m;
    Eigen::Vector3d mean_velocity_ecef_mps;
    double clock_bias_change_m;
    /* Conditional covariance in m^2, ordered ECEF [dx, dy, dz, delta_clock_bias]. */
    Eigen::Matrix4d covariance;
    gnss::ProductMode mode;
    std::string frame;
    std::string clock_datum;
    GnssTime previous_epoch_time;
    GnssTime current_epoch_time;
    GnssTime previous_reception_time;
    GnssTime current_reception_time;
    gnss::ReceptionTimeStatus previous_reception_time_status{gnss::ReceptionTimeStatus::UnrefinedEpochTag};
    gnss::ReceptionTimeStatus current_reception_time_status{gnss::ReceptionTimeStatus::UnrefinedEpochTag};
    double dt_s;
    std::vector<TdcpRow> rows;
    double weighted_residual_sum_squares;
    Eigen::Index degrees_of_freedom;
    std::size_t iterations{0};
    std::size_t irls_iterations{0};
    std::size_t downweighted_count{0};
    bool irls_converged{true};
};

struct TdcpResult {
    TdcpStatus status{TdcpStatus::InvalidInput};
    std::vector<TdcpExclusion> exclusions;
    std::optional<estimation::WlsResult> linear_diagnostics;
    std::optional<TdcpSolution> solution;
};

/**
 * @brief Validate a TDCP displacement solver policy.
 * @param policy TDCP configuration.
 * @return True if all bounds, WLS limits and robust weighting options are valid.
 */
[[nodiscard]] bool valid_tdcp_policy(const TdcpPolicy& policy) noexcept;

/**
 * @brief Solve nonlinear multi-constellation (GPS/Galileo/BeiDou) TDCP displacement with built-in elevation sigma.
 * @param previous Selected epoch context at t0 (anchor antenna position and carrier-phase links).
 * @param current Selected epoch context at t1 (approximate antenna position and carrier-phase links).
 * @param path Explicit deterministic path-correction evaluator invoked at both epochs.
 * @param policy Solver, QC, elevation sigma and optional Huber IRLS policy.
 * @return Displacement solution in ECEF metres, mean velocity and explicit exclusions/diagnostics.
 */
[[nodiscard]] TdcpResult solve_tdcp_displacement(
    const gnss::EpochProductContext& previous,
    const gnss::EpochProductContext& current,
    const TdcpPathEvaluator& path,
    const TdcpPolicy& policy = {});

/**
 * @brief Solve nonlinear multi-constellation TDCP displacement with caller-supplied phase-difference sigma.
 * @param previous Selected epoch context at t0.
 * @param current Selected epoch context at t1.
 * @param path Explicit deterministic path-correction evaluator invoked at both epochs.
 * @param sigma Caller-supplied phase-difference standard deviation in metres per matched link pair.
 * @param policy Solver, QC and optional Huber IRLS policy.
 * @return Displacement solution in ECEF metres, mean velocity and explicit exclusions/diagnostics.
 */
[[nodiscard]] TdcpResult solve_tdcp_displacement(
    const gnss::EpochProductContext& previous,
    const gnss::EpochProductContext& current,
    const TdcpPathEvaluator& path,
    const TdcpSigmaEvaluator& sigma,
    const TdcpPolicy& policy = {});

}
