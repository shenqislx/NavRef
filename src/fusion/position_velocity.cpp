#include "navref/fusion/position_velocity.hpp"

#include <cmath>
#include <utility>

namespace navref::fusion {
namespace {
using namespace gnss;

/** @brief Select a mutable antenna state in the locked product frame.
 * @param a Frame-specific states. @param mode Product mode. @return Selected state. */
AntennaKinematics& antenna(EpochAntennaKinematics& a,ProductMode mode) {
    return mode==ProductMode::Broadcast?*a.broadcast:*a.precise;
}

}

/** @brief Sequential single-epoch position and velocity solution.
 * @param selector Receiver stream. @param reception GPST. @param available_at Cutoff.
 * @param seed Antenna seed. @param clock_seed_m Clock seed. @param requests Raw links.
 * @param code_path Code path. @param rate_path Rate path. @param policy Solver policies.
 * @return Full or partial results with explicit status. */
PositionVelocityResult solve_position_velocity_epoch(EpochProductSelector& selector,GnssTime reception,
    GnssTime available_at,const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& code_path,
    const DopplerPathEvaluator& rate_path,const PositionVelocityPolicy& policy) {
    PositionVelocityResult out;
    if(!code_path || !rate_path || !std::isfinite(clock_seed_m) ||
        !valid_spp_policy(policy.position) || !estimation::valid_wls_policy(policy.velocity.wls) ||
        !valid_doppler_noise_policy(policy.velocity.noise))
        return out;
    auto combined=requests;
    for(auto& r:combined) r.required.phase=false;
    out.selection=selector.begin_epoch(reception,available_at,seed,combined);
    if(!out.selection->context) {out.status=PositionVelocityStatus::ProductSelectionFailed;return out;}
    const auto& initial=*out.selection->context;
    out.position=solve_pseudorange_position(selector,initial,clock_seed_m,code_path,policy.position);
    if(!out.position.solution) {out.status=PositionVelocityStatus::PositionUnavailable;return out;}
    const auto& p=*out.position.solution;
    auto state=seed;
    antenna(state,p.mode).position_ecef_m=p.position_ecef_m;
    const auto rate_context=selector.restrict_observables(initial,{false,false,true});
    if(!rate_context) {
        out.velocity.status=DopplerStatus::InsufficientDoppler;
        out.status=PositionVelocityStatus::VelocityUnavailable;return out;
    }
    auto refreshed=(p.reception_time!=initial.reception_time())?
        selector.refresh_available_links_at_reception(*rate_context,state,p.reception_time):
        selector.refresh_available_links(*rate_context,state);
    out.velocity_product_diagnostics=std::move(refreshed.diagnostics);
    if(!refreshed.context) {
        out.velocity.status=DopplerStatus::ProductSelectionFailed;
        out.status=PositionVelocityStatus::VelocityUnavailable;return out;
    }
    out.velocity=solve_doppler_velocity(*refreshed.context,rate_path,policy.velocity);
    if(!out.velocity.solution) {out.status=PositionVelocityStatus::VelocityUnavailable;return out;}
    out.status=PositionVelocityStatus::Success;
    return out;
}

}
