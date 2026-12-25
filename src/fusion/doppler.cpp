#include "navref/fusion/doppler.hpp"

#include <cmath>
#include <set>
#include <utility>
#include <type_traits>

namespace navref::fusion {
namespace {
using BudgetEvaluator=std::function<gnss::DopplerNoiseResult(const gnss::EpochProductLink&,const DopplerPathTerms&)>;

/** @brief Return the common receiver kinematics at a selected link.
 * @param link Immutable product link. @return Receiver antenna state. */
const gnss::AntennaKinematics& kinematics(const gnss::EpochProductLink& link) {
    if(const auto* g=std::get_if<gnss::PreciseLinkGeometry>(&link.geometry)) return g->link.antenna;
    return std::get<gnss::GpsSignalGeometry>(link.geometry).antenna;
}

/** @brief Map generic WLS failure to navigation status.
 * @param status WLS status. @return Doppler status. */
DopplerStatus translate(estimation::WlsStatus status) {
    using S=estimation::WlsStatus;
    switch(status) {
        case S::Success: return DopplerStatus::Success;
        case S::InvalidInput: return DopplerStatus::InvalidInput;
        case S::RankDeficient: return DopplerStatus::RankDeficient;
        case S::IllConditioned: return DopplerStatus::IllConditioned;
        case S::InvalidCovariance: return DopplerStatus::InvalidCovariance;
        case S::NumericalFailure: return DopplerStatus::NumericalFailure;
    }
    return DopplerStatus::NumericalFailure;
}

}

/**
 * @brief Validate a Doppler velocity policy including WLS, noise and robust weighting fields.
 * @param policy Doppler policy.
 * @return True if all policy parameters are valid.
 */
bool valid_doppler_policy(const DopplerPolicy& policy) noexcept {
    return estimation::valid_wls_policy(policy.wls) &&
           gnss::valid_doppler_noise_policy(policy.noise) &&
           valid_robust_weighting_policy(policy.robust);
}

/** @brief Convert the receiver-reported tracking sigma, not a full error budget.
 * @param link Selected observation. @return Positive range-rate sigma or absence. */
std::optional<double> raw_doppler_sigma(const gnss::EpochProductLink& link) {
    const auto& o=link.request.observation;
    const auto lambda=wavelength_m(o.signal,o.frequency_channel);
    if(!lambda || !o.doppler_hz.usable() || !o.doppler_hz.has_valid_stddev()) return std::nullopt;
    const double sigma=*lambda * *o.doppler_hz.standard_deviation;
    if(!std::isfinite(sigma) || sigma<=0.0) return std::nullopt;
    return sigma;
}

/** @brief Solve the fixed-position affine velocity model without selector mutation.
 * @param plan Immutable selected links. @param path Frozen path-rate terms.
 * @param noise Component budget evaluator. @param policy WLS policy.
 * @return Conditional velocity, drift, and diagnostics. */
static DopplerResult solve_doppler_impl(const gnss::EpochProductContext& plan,
    const DopplerPathEvaluator& path,const BudgetEvaluator& noise,
    const DopplerPolicy& policy) {
    DopplerResult result;
    if(!path || !noise || !valid_doppler_policy(policy) || plan.links().empty()) return result;
    const auto& seed=kinematics(plan.links().front());
    const auto capacity=static_cast<Eigen::Index>(plan.links().size());
    Eigen::MatrixXd H(capacity,4);
    Eigen::VectorXd residual(capacity),sigma(capacity);
    std::set<SatelliteId> accepted;
    std::vector<DopplerRow> rows;
    for(const auto& link:plan.links()) {
        if(!link.request.required.doppler) continue;
        const auto& o=link.request.observation;
        const auto exclude=[&](DopplerExclusionReason why,
            std::optional<gnss::ObservationStatus> status=std::nullopt) {
            result.exclusions.push_back({o.satellite,o.signal,why,status});
        };
        if(accepted.count(o.satellite)) {
            exclude(DopplerExclusionReason::DuplicateSatellite);
            continue;
        }
        const auto corrections=path(link);
        if(!corrections || corrections->corrections.phase_rate_availability==gnss::CorrectionAvailability::Unspecified ||
            corrections->corrections.phase_rate_availability==gnss::CorrectionAvailability::Unavailable) {
            exclude(DopplerExclusionReason::MissingPath);
            continue;
        }
        gnss::ReceiverClock clock;
        clock.drift_mps=0.0;
        const auto prediction=gnss::predict_epoch_link(link,clock,corrections->corrections,std::nullopt).range_rate;
        if(!prediction.value || prediction.status!=gnss::ObservationStatus::Success) {
            exclude(DopplerExclusionReason::PredictionFailure,prediction.status);
            continue;
        }
        auto report=noise(link,*corrections);
        result.noise_diagnostics.push_back({o.satellite,o.signal,report});
        if(report.status!=gnss::DopplerNoiseStatus::Success || !report.terms || !report.sigma_mps) {
            exclude(report.status==gnss::DopplerNoiseStatus::BelowElevationMask?
                DopplerExclusionReason::BelowElevationMask:
                report.status==gnss::DopplerNoiseStatus::AboveSigmaLimit?
                DopplerExclusionReason::AboveSigmaLimit:DopplerExclusionReason::InvalidWeight);
            continue;
        }
        const double s=*report.sigma_mps;
        result.accepted_noise.push_back(*report.terms);
        const auto n=static_cast<Eigen::Index>(rows.size());
        const auto& p=*prediction.value;
        H.row(n).head<3>()=p.jacobian.velocity.transpose();
        H(n,3)=p.jacobian.clock_drift;
        residual(n)=p.residual;
        sigma(n)=s;
        rows.push_back({o.satellite,o.signal,p.residual,s});
        accepted.insert(o.satellite);
    }
    const auto n=static_cast<Eigen::Index>(rows.size());
    if(n<4) {
        result.status=DopplerStatus::InsufficientDoppler;
        return result;
    }
    H.conservativeResize(n,4);
    residual.conservativeResize(n);
    sigma.conservativeResize(n);
    Eigen::VectorXd weights=Eigen::VectorXd::Ones(n);
    Eigen::VectorXd effective_sigma=sigma;
    Eigen::Vector4d delta=Eigen::Vector4d::Zero();
    std::size_t irls_iterations=0;
    const bool use_huber=policy.robust.method==RobustWeighting::Huber;
    bool irls_converged=!use_huber;
    const std::size_t max_passes=use_huber?(policy.robust.max_iterations+1):1;
    for(std::size_t pass=0;pass<max_passes;++pass) {
        result.linear_diagnostics=estimation::solve_wls(H,residual,effective_sigma,policy.wls);
        const auto& fit=*result.linear_diagnostics;
        result.status=translate(fit.status);
        if(fit.status!=estimation::WlsStatus::Success) return result;
        if(!fit.increment || !fit.covariance) {
            result.status=DopplerStatus::NumericalFailure;
            return result;
        }
        const Eigen::Vector4d next_delta=*fit.increment;
        const bool converged=pass>0 &&
            (next_delta-delta).head<3>().norm()<=policy.robust.step_tolerance &&
            std::abs(next_delta(3)-delta(3))<=policy.robust.step_tolerance;
        delta=next_delta;
        if(!use_huber) break;
        if(converged) {
            irls_converged=true;
            break;
        }
        if(pass+1==max_passes) {
            irls_converged=false;
            break;
        }
        const Eigen::VectorXd trial_post=residual-H*delta;
        if(!trial_post.allFinite()) {
            result.status=DopplerStatus::NumericalFailure;
            return result;
        }
        bool any_changed=false;
        for(Eigen::Index i=0;i<n;++i) {
            const double w=huber_weight(trial_post(i)/sigma(i),
                policy.robust.huber_threshold,policy.robust.min_weight);
            if(std::abs(w-weights(i))>1e-12) any_changed=true;
            weights(i)=w;
            effective_sigma(i)=sigma(i)/std::sqrt(w);
        }
        if(!any_changed) {
            irls_converged=true;
            break;
        }
        ++irls_iterations;
    }
    const auto& fit=*result.linear_diagnostics;
    const Eigen::Vector3d velocity=seed.velocity_ecef_mps+delta.head<3>();
    const Eigen::VectorXd post=residual-H*delta;
    const double cost=post.cwiseQuotient(effective_sigma).squaredNorm();
    if(!velocity.allFinite() || velocity.stableNorm()>=kSpeedOfLightMps*0.01 ||
        !post.allFinite() || !std::isfinite(cost)) {
        result.status=DopplerStatus::NumericalFailure;
        return result;
    }
    std::size_t downweighted_count=0;
    for(Eigen::Index i=0;i<n;++i) {
        auto& row=rows[static_cast<std::size_t>(i)];
        row.residual_mps=post(i);
        row.weight=weights(i);
        if(weights(i)<1.0) ++downweighted_count;
    }
    const auto* precise=std::get_if<gnss::PreciseLinkGeometry>(&plan.links().front().geometry);
    if(precise && !precise->link.context) {
        result.status=DopplerStatus::InvalidInput;
        return result;
    }
    bool has_gps=false,has_galileo=false,has_beidou=false,has_qzss=false,has_glonass=false;
    for(const auto& row:rows) {
        has_gps=has_gps || row.satellite.constellation==Constellation::Gps;
        has_galileo=has_galileo || row.satellite.constellation==Constellation::Galileo;
        has_beidou=has_beidou || row.satellite.constellation==Constellation::Beidou;
        has_qzss=has_qzss || row.satellite.constellation==Constellation::Qzss;
        has_glonass=has_glonass || row.satellite.constellation==Constellation::Glonass;
    }
    const std::string frame=precise?precise->link.context->frame:
        gnss::broadcast_frame(has_gps,has_galileo,has_qzss,has_glonass);
    const std::string datum=precise?plan.transition().current_datum:
        gnss::broadcast_clock_datum(has_gps,has_galileo,has_beidou,has_qzss,has_glonass);
    result.solution=DopplerSolution{seed.position_ecef_m,velocity,delta(3),*fit.covariance,
        plan.mode(),frame,datum,plan.reception_time(),
        std::move(rows),cost,n-4,plan.epoch_time(),plan.reception_time_status(),
        irls_iterations,downweighted_count,irls_converged};
    return result;
}

/** @brief Validate configuration, consume one epoch, and estimate velocity.
 * @param selector Owning stream. @param reception Reception GPST. @param available_at Cutoff.
 * @param antenna Fixed antenna position and velocity seed. @param requests Raw links.
 * @param path Path-rate evaluator. @param noise Budget evaluator. @param policy WLS policy.
 * @return Product selection and conditional velocity result. */
static DopplerResult solve_epoch_impl(gnss::EpochProductSelector& selector,GnssTime reception,
    GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const BudgetEvaluator& noise,const DopplerPolicy& policy) {
    if(!path || !noise || !valid_doppler_policy(policy)) return {};
    auto doppler_requests=requests;
    for(auto& r:doppler_requests) r.required={false,false,r.required.doppler};
    auto selection=selector.begin_epoch(reception,available_at,antenna,doppler_requests);
    DopplerResult result;
    if(selection.context) result=solve_doppler_impl(*selection.context,path,noise,policy);
    else if(selection.status==gnss::EpochProductStatus::InvalidInput)
        result.status=DopplerStatus::InvalidInput;
    else result.status=selection.status==gnss::EpochProductStatus::NoEligibleObservations?
        DopplerStatus::InsufficientDoppler:DopplerStatus::ProductSelectionFailed;
    result.selection=std::move(selection);
    return result;
}


/** @brief Adapt external sigma. @param noise External evaluator. @param policy Noise policy. @return Evaluator. */
static BudgetEvaluator independent_adapter(const DopplerNoiseEvaluator& noise,const gnss::DopplerNoisePolicy& policy) {
    if(!noise) return {};
    return [&noise,&policy](const gnss::EpochProductLink& link,const DopplerPathTerms&) {
        const auto s=noise(link);
        if(!s || !std::isfinite(*s) || *s<=0.0) return gnss::DopplerNoiseResult{};
        const auto& o=link.request.observation;
        gnss::DopplerNoiseTerms a{o.satellite,o.signal};
        a.external_independent_sigma_mps=*s;
        auto out=gnss::bound_doppler_noise(a,policy);
        out.dominant_source=gnss::TrackingNoiseDominantSource::External;
        return out;
    };
}

/** @brief Bind built-in independent noise. @param policy Noise policy. @return Evaluator. */
static BudgetEvaluator modeled_adapter(const gnss::DopplerNoisePolicy& policy) {
    return [&policy](const gnss::EpochProductLink& link,const DopplerPathTerms& path) {
        return gnss::evaluate_link_doppler_noise(link,path.noise_context,policy);
    };
}

/** @brief Bind a non-initial GF rate. @param path Output path. @param estimate GF state.
 * @param link Selected link. @param receiver_id Expected receiver. @return True on success. */
bool apply_ionosphere_rate(DopplerPathTerms& path,const gnss::IonosphereEstimate& estimate,
    const gnss::EpochProductLink& link,const std::string& receiver_id) {
    const auto reception=std::visit([](const auto& g)->GnssTime {
        using T=std::decay_t<decltype(g)>;
        if constexpr(std::is_same_v<T,gnss::PreciseLinkGeometry>) return g.link.reception_time;
        else return g.reception_time;
    },link.geometry);
    if(receiver_id.empty() || estimate.receiver_id!=receiver_id ||
        !(estimate.satellite==link.request.observation.satellite) || !(estimate.time==reception) ||
        estimate.initialized_this_epoch ||
        (estimate.l5_signal!=SignalId::GpsL5I && estimate.l5_signal!=SignalId::GpsL5Q) ||
        !std::isfinite(estimate.rate_l1_mps) ||
        !std::isfinite(estimate.covariance(1,1)) || estimate.covariance(1,1)<=0) return false;
    path.corrections.ionosphere_l1_rate_mps=estimate.rate_l1_mps;
    path.noise_context.slant_iono_l1_rate_sigma_mps=std::sqrt(estimate.covariance(1,1));
    return true;
}

/** @brief Built-in velocity solve. @param context Selected epoch. @param path Path terms.
 * @param policy Solver/noise policy. @return Result. */
DopplerResult solve_doppler_velocity(const gnss::EpochProductContext& context,const DopplerPathEvaluator& path,
    const DopplerPolicy& policy) {
    return solve_doppler_impl(context,path,modeled_adapter(policy.noise),policy);
}

/** @brief External sigma velocity solve. @param context Selected epoch. @param path Path terms.
 * @param noise Total sigma. @param policy Solver/noise policy. @return Result. */
DopplerResult solve_doppler_velocity(const gnss::EpochProductContext& context,const DopplerPathEvaluator& path,
    const DopplerNoiseEvaluator& noise,const DopplerPolicy& policy) {
    return solve_doppler_impl(context,path,independent_adapter(noise,policy.noise),policy);
}

/** @brief Select and solve with built-in noise. @param selector Stream. @param reception GPST.
 * @param available_at Cutoff. @param antenna Fixed state. @param requests Raw links.
 * @param path Path terms. @param policy Solver/noise policy. @return Result. */
DopplerResult solve_doppler_velocity_epoch(gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& antenna,const std::vector<gnss::EpochLinkRequest>& requests,
    const DopplerPathEvaluator& path,const DopplerPolicy& policy) {
    return solve_epoch_impl(selector,reception,available_at,antenna,requests,path,modeled_adapter(policy.noise),policy);
}

/** @brief Select and solve with external sigma. @param selector Stream. @param reception GPST.
 * @param available_at Cutoff. @param antenna Fixed state. @param requests Raw links.
 * @param path Path terms. @param noise Total sigma. @param policy Solver/noise policy. @return Result. */
DopplerResult solve_doppler_velocity_epoch(gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& antenna,const std::vector<gnss::EpochLinkRequest>& requests,
    const DopplerPathEvaluator& path,const DopplerNoiseEvaluator& noise,const DopplerPolicy& policy) {
    return solve_epoch_impl(selector,reception,available_at,antenna,requests,path,independent_adapter(noise,policy.noise),policy);
}

}
