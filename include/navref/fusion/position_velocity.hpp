#pragma once

#include "navref/fusion/spp.hpp"
#include "navref/fusion/doppler.hpp"

namespace navref::fusion {

using PositionVelocityCovariance=Eigen::Matrix<double,8,8>;
using VelocityPositionSensitivity=Eigen::Matrix<double,4,3>;

enum class PositionVelocityStatus { Success, InvalidInput, ProductSelectionFailed,
    PositionUnavailable, VelocityUnavailable, CovarianceUnavailable };

struct PositionVelocityPolicy {
    SppPolicy position;
    DopplerPolicy velocity;
    // Central difference at frozen accepted Doppler rows, paths and weights (1–100 m).
    double position_difference_step_m{10.0};
};

struct PositionVelocitySolution {
    /** @brief State covariance in order [p ECEF, clock bias, v ECEF, clock drift].
     * @note Mixed m and m/s units; first-order conditional approximation with
     * independent residual code and Doppler noise, frozen final Doppler paths/weights. */
    PositionVelocityCovariance covariance;
    VelocityPositionSensitivity velocity_position_sensitivity;
};

struct PositionVelocityResult {
    PositionVelocityStatus status{PositionVelocityStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    SppResult position;
    DopplerResult velocity;
    std::vector<gnss::EpochLinkDiagnostic> velocity_product_diagnostics;
    std::vector<gnss::EpochLinkDiagnostic> covariance_product_diagnostics;
    std::optional<PositionVelocitySolution> solution;
};

/** @brief Select products once, solve position then velocity and propagate uncertainty.
 * @param selector Receiver stream. @param reception GPST. @param available_at Cutoff.
 * @param seed Frame-specific antenna state. @param clock_seed_m Receiver clock seed.
 * @param requests Raw links with code/Doppler masks. @param code_path Code corrections.
 * @param rate_path Doppler corrections. @param policy Built-in position/velocity policies.
 * @return Individual results even when later stages fail; joint covariance only on success.
 * @note No new estimator state, joint iteration, raw code/rate noise cross-correlation,
 * or position-dependent path/weight derivative. No second begin_epoch. */
[[nodiscard]] PositionVelocityResult solve_position_velocity_epoch(
    gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<gnss::EpochLinkRequest>& requests,const SppPathEvaluator& code_path,
    const DopplerPathEvaluator& rate_path,const PositionVelocityPolicy& policy = {});

}
