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

/** @brief Solve a small frozen-row perturbation with nominal velocity as seed.
 * @param context Perturbed products. @param nominal Accepted nominal Doppler solution.
 * @param paths Frozen path terms. @param policy Numerical policy. @return Four-state increment. */
std::optional<Eigen::Vector4d> perturbation(const EpochProductContext& context,
    const DopplerSolution& nominal,const std::vector<DopplerPathTerms>& paths,
    const estimation::WlsPolicy& policy) {
    const auto n=static_cast<Eigen::Index>(nominal.rows.size());
    if(context.links().size()!=nominal.rows.size() || paths.size()!=nominal.rows.size()) return std::nullopt;
    Eigen::MatrixXd H(n,4);
    Eigen::VectorXd r(n),sigma(n);
    ReceiverClock clock;clock.drift_mps=nominal.clock_drift_mps;
    for(Eigen::Index i=0;i<n;++i) {
        const auto k=static_cast<std::size_t>(i);
        const auto& link=context.links()[k];
        const auto& row=nominal.rows[k];
        if(!(link.request.observation.satellite==row.satellite) ||
            link.request.observation.signal!=row.signal) return std::nullopt;
        const auto p=predict_epoch_link(link,clock,paths[k].corrections,std::nullopt).range_rate;
        if(p.status!=ObservationStatus::Success || !p.value) return std::nullopt;
        H.row(i).head<3>()=p.value->jacobian.velocity.transpose();
        H(i,3)=p.value->jacobian.clock_drift;
        r(i)=p.value->residual;sigma(i)=row.sigma_mps;
    }
    const auto fit=estimation::solve_wls(H,r,sigma,policy);
    if(fit.status!=estimation::WlsStatus::Success || !fit.increment) return std::nullopt;
    return Eigen::Vector4d(*fit.increment);
}

}

/** @brief Sequential position/velocity solution with first-order covariance propagation.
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
        !valid_doppler_noise_policy(policy.velocity.noise) ||
        !std::isfinite(policy.position_difference_step_m) || policy.position_difference_step_m<1.0 ||
        policy.position_difference_step_m>100.0)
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
    auto refreshed=selector.refresh_available_links(*rate_context,state);
    out.velocity_product_diagnostics=std::move(refreshed.diagnostics);
    if(!refreshed.context) {
        out.velocity.status=DopplerStatus::ProductSelectionFailed;
        out.status=PositionVelocityStatus::VelocityUnavailable;return out;
    }
    out.velocity=solve_doppler_velocity(*refreshed.context,rate_path,policy.velocity);
    if(!out.velocity.solution) {out.status=PositionVelocityStatus::VelocityUnavailable;return out;}
    const auto& v=*out.velocity.solution;
    out.status=PositionVelocityStatus::CovarianceUnavailable;
    // Only the accepted Doppler rows may contribute to the derivative.
    const auto subset=selector.restrict_links(*refreshed.context,out.velocity.accepted_link_indices);
    if(!subset) return out;
    antenna(state,p.mode).velocity_ecef_mps=v.velocity_ecef_mps;
    VelocityPositionSensitivity J;
    const double step=policy.position_difference_step_m;
    for(int axis=0;axis<3;++axis) {
        auto plus=state,minus=state;
        antenna(plus,p.mode).position_ecef_m(axis)+=step;
        antenna(minus,p.mode).position_ecef_m(axis)-=step;
        // Strict native context on both sides; no derivative across a product boundary.
        auto a=selector.relinearize(*subset,plus),b=selector.relinearize(*subset,minus);
        if(!a.context || !b.context) {
            out.covariance_product_diagnostics=std::move(a.diagnostics);
            out.covariance_product_diagnostics.insert(out.covariance_product_diagnostics.end(),
                b.diagnostics.begin(),b.diagnostics.end());
            return out;
        }
        const auto da=perturbation(*a.context,v,out.velocity.accepted_path,policy.velocity.wls);
        const auto db=perturbation(*b.context,v,out.velocity.accepted_path,policy.velocity.wls);
        if(!da || !db) return out;
        J.col(axis)=(*da-*db)/(2.0*step);
    }
    if(!J.allFinite()) return out;
    Eigen::Matrix4d G=Eigen::Matrix4d::Zero();G.leftCols<3>()=J;
    PositionVelocityCovariance P=PositionVelocityCovariance::Zero();
    P.topLeftCorner<4,4>()=p.covariance;
    P.bottomLeftCorner<4,4>()=G*p.covariance;
    P.topRightCorner<4,4>()=P.bottomLeftCorner<4,4>().transpose();
    P.bottomRightCorner<4,4>()=v.covariance+G*p.covariance*G.transpose();
    if(!P.allFinite() || (P.diagonal().array()<=0).any()) return out;
    out.solution=PositionVelocitySolution{P,J};
    out.status=PositionVelocityStatus::Success;
    return out;
}

}
