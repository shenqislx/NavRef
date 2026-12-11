#pragma once

#include "navref/fusion/spp.hpp"
#include "navref/fusion/doppler.hpp"

namespace navref::fusion {

enum class PositionVelocityStatus { Success, InvalidInput, ProductSelectionFailed,
    PositionUnavailable, VelocityUnavailable };

struct PositionVelocityPolicy {
    SppPolicy position;
    DopplerPolicy velocity;
};

struct PositionVelocityResult {
    PositionVelocityStatus status{PositionVelocityStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    SppResult position;
    DopplerResult velocity;
    std::vector<gnss::EpochLinkDiagnostic> velocity_product_diagnostics;
};

/** @brief Select products once and solve position then velocity.
 * @param selector Receiver stream. @param reception GPST. @param available_at Cutoff.
 * @param seed Frame-specific antenna state. @param clock_seed_m Receiver clock seed.
 * @param requests Raw links with code/Doppler masks. @param code_path Code corrections.
 * @param rate_path Doppler corrections. @param policy Built-in position/velocity policies.
 * @return Individual four-state results, retaining position if velocity fails.
 * @note Doppler covariance is conditional on the SPP position; no P/V covariance
 * propagation, joint iteration, inter-epoch estimation or second begin_epoch. */
[[nodiscard]] PositionVelocityResult solve_position_velocity_epoch(
    gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<gnss::EpochLinkRequest>& requests,const SppPathEvaluator& code_path,
    const DopplerPathEvaluator& rate_path,const PositionVelocityPolicy& policy = {});

}
