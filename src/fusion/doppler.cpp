#include "navref/fusion/doppler.hpp"

#include <cmath>
#include <set>
#include <utility>

namespace navref::fusion {
namespace {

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
 * @param correlated Use full covariance whitening. @return Conditional velocity, drift, and diagnostics. */
static DopplerResult solve_doppler_impl(const gnss::EpochProductContext& plan,
    const DopplerPathEvaluator& path,const DopplerStochasticEvaluator& noise,
    const estimation::WlsPolicy& policy,bool correlated) {
    DopplerResult result;
    if(!path || !noise || !estimation::valid_wls_policy(policy) || plan.links().empty() ||
        (correlated && !estimation::valid_covariance_policy(policy.measurement_covariance))) return result;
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
        if(!corrections || corrections->phase_rate_availability==gnss::CorrectionAvailability::Unspecified ||
            corrections->phase_rate_availability==gnss::CorrectionAvailability::Unavailable) {
            exclude(DopplerExclusionReason::MissingPath);
            continue;
        }
        gnss::ReceiverClock clock;
        clock.drift_mps=0.0;
        const auto prediction=gnss::predict_epoch_link(link,clock,*corrections,std::nullopt).range_rate;
        if(!prediction.value || prediction.status!=gnss::ObservationStatus::Success) {
            exclude(DopplerExclusionReason::PredictionFailure,prediction.status);
            continue;
        }
        auto report=noise(link,*corrections);
        std::optional<Eigen::MatrixXd> marginal;
        if(report.status==gnss::DopplerNoiseStatus::Success) {
            if(report.terms && report.terms->satellite==o.satellite && report.terms->signal==o.signal)
                marginal=gnss::assemble_doppler_covariance({*report.terms});
            if(!marginal) {report.status=gnss::DopplerNoiseStatus::InvalidInput;report.terms.reset();}
        }
        result.noise_diagnostics.push_back({o.satellite,o.signal,report});
        if(!marginal) {
            exclude(report.status==gnss::DopplerNoiseStatus::BelowElevationMask?
                DopplerExclusionReason::BelowElevationMask:DopplerExclusionReason::InvalidWeight);
            continue;
        }
        const double s=correlated?std::sqrt((*marginal)(0,0)):report.terms->external_independent_sigma_mps;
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
    const auto R=gnss::assemble_doppler_covariance(result.accepted_noise);
    if(!R) {result.status=DopplerStatus::InvalidCovariance;return result;}
    std::optional<estimation::MeasurementWhitening> whitening;
    if(correlated) {
        whitening=estimation::make_measurement_whitening(*R,policy.measurement_covariance);
        if(!whitening) {result.status=DopplerStatus::InvalidCovariance;return result;}
        const auto A=whitening->apply_matrix(H);
        const auto y=whitening->apply_vector(residual);
        if(!A || !y) {result.status=DopplerStatus::NumericalFailure;return result;}
        result.linear_diagnostics=estimation::solve_wls(*A,*y,Eigen::VectorXd::Ones(n),policy);
    } else result.linear_diagnostics=estimation::solve_wls(H,residual,sigma,policy);
    const auto& fit=*result.linear_diagnostics;
    result.status=translate(fit.status);
    if(fit.status!=estimation::WlsStatus::Success) return result;
    if(!fit.increment || !fit.covariance) {
        result.status=DopplerStatus::NumericalFailure;
        return result;
    }
    const Eigen::Vector4d delta=*fit.increment;
    const Eigen::Vector3d velocity=seed.velocity_ecef_mps+delta.head<3>();
    const Eigen::VectorXd post=residual-H*delta;
    double cost=0;
    if(whitening) {
        const auto whitened=whitening->apply_vector(post);
        if(!whitened) {result.status=DopplerStatus::NumericalFailure;return result;}
        cost=whitened->squaredNorm();
    } else cost=post.cwiseQuotient(sigma).squaredNorm();
    if(!velocity.allFinite() || velocity.stableNorm()>=kSpeedOfLightMps*0.01 ||
        !post.allFinite() || !std::isfinite(cost)) {
        result.status=DopplerStatus::NumericalFailure;
        return result;
    }
    for(Eigen::Index i=0;i<n;++i) rows[static_cast<std::size_t>(i)].residual_mps=post(i);
    const auto* precise=std::get_if<gnss::PreciseLinkGeometry>(&plan.links().front().geometry);
    if(precise && !precise->link.context) {
        result.status=DopplerStatus::InvalidInput;
        return result;
    }
    const std::string frame=precise?precise->link.context->frame:"WGS84";
    result.solution=DopplerSolution{seed.position_ecef_m,velocity,delta(3),*fit.covariance,
        plan.mode(),frame,plan.transition().current_datum,plan.reception_time(),
        std::move(rows),cost,n-4,*R,whitening?whitening->condition_number():1.0};
    return result;
}

/** @brief Validate configuration, consume one epoch, and estimate velocity.
 * @param selector Owning stream. @param reception Reception GPST. @param available_at Cutoff.
 * @param antenna Fixed antenna position and velocity seed. @param requests Raw links.
 * @param path Path-rate evaluator. @param noise Budget evaluator. @param policy WLS policy.
 * @param correlated Use full covariance whitening. @return Product selection and conditional velocity result. */
static DopplerResult solve_epoch_impl(gnss::EpochProductSelector& selector,GnssTime reception,
    GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const DopplerStochasticEvaluator& noise,const estimation::WlsPolicy& policy,bool correlated) {
    if(!path || !noise || !estimation::valid_wls_policy(policy) ||
        (correlated && !estimation::valid_covariance_policy(policy.measurement_covariance))) return {};
    auto doppler_requests=requests;
    for(auto& r:doppler_requests) r.required={false,false,r.required.doppler};
    auto selection=selector.begin_epoch(reception,available_at,antenna,doppler_requests);
    DopplerResult result;
    if(selection.context) result=solve_doppler_impl(*selection.context,path,noise,policy,correlated);
    else if(selection.status==gnss::EpochProductStatus::InvalidInput)
        result.status=DopplerStatus::InvalidInput;
    else result.status=selection.status==gnss::EpochProductStatus::NoEligibleObservations?
        DopplerStatus::InsufficientDoppler:DopplerStatus::ProductSelectionFailed;
    result.selection=std::move(selection);
    return result;
}


/** @brief Adapt the legacy independent absolute sigma callback.
 * @param noise Legacy evaluator. @return Equivalent component evaluator. */
static DopplerStochasticEvaluator independent_adapter(const DopplerNoiseEvaluator& noise) {
    if(!noise) return {};
    return [&noise](const gnss::EpochProductLink& link,const gnss::PathCorrections&) {
        gnss::DopplerNoiseResult out;
        const auto s=noise(link);
        if(!s || !std::isfinite(*s) || *s<=0.0) return out;
        const auto& o=link.request.observation;
        gnss::DopplerNoiseTerms a{o.satellite,o.signal};
        a.external_independent_sigma_mps=*s;
        out.status=gnss::DopplerNoiseStatus::Success;out.terms=a;
        out.dominant_source=gnss::TrackingNoiseDominantSource::External;
        return out;
    };
}

/** @brief Legacy independent plan solve. @param plan Plan. @param path Path rates.
 * @param noise Absolute independent sigma. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_plan(const gnss::EpochProductContext& plan,const DopplerPathEvaluator& path,
    const DopplerNoiseEvaluator& noise,const estimation::WlsPolicy& policy) {
    return solve_doppler_impl(plan,path,independent_adapter(noise),policy,false);
}

/** @brief Legacy independent epoch solve. @param selector Stream. @param reception GPST.
 * @param available_at Cutoff. @param antenna Fixed state. @param requests Raw links.
 * @param path Path rates. @param noise Absolute sigma. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_epoch(gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& antenna,const std::vector<gnss::EpochLinkRequest>& requests,
    const DopplerPathEvaluator& path,const DopplerNoiseEvaluator& noise,const estimation::WlsPolicy& policy) {
    return solve_epoch_impl(selector,reception,available_at,antenna,requests,path,independent_adapter(noise),policy,false);
}

/** @brief Correlated plan solve. @param plan Plan. @param path Path rates.
 * @param noise Budget evaluator. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_plan_correlated(const gnss::EpochProductContext& plan,const DopplerPathEvaluator& path,
    const DopplerStochasticEvaluator& noise,const estimation::WlsPolicy& policy) {
    return solve_doppler_impl(plan,path,noise,policy,true);
}

/** @brief Correlated epoch solve. @param selector Stream. @param reception GPST.
 * @param available_at Cutoff. @param antenna Fixed state. @param requests Raw links.
 * @param path Path rates. @param noise Budget evaluator. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_epoch_correlated(gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& antenna,const std::vector<gnss::EpochLinkRequest>& requests,
    const DopplerPathEvaluator& path,const DopplerStochasticEvaluator& noise,const estimation::WlsPolicy& policy) {
    return solve_epoch_impl(selector,reception,available_at,antenna,requests,path,noise,policy,true);
}

/** @brief Bind validated empirical noise parameters. @param noise Model policy. @return Evaluator. */
static DopplerStochasticEvaluator modeled_adapter(const gnss::DopplerNoisePolicy& noise) {
    return [noise](const gnss::EpochProductLink& link,const gnss::PathCorrections&) {
        return gnss::evaluate_link_doppler_noise(link,{},noise);
    };
}

/** @brief Modeled plan solve. @param plan Plan. @param path Path rates.
 * @param noise Noise policy. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_plan_modeled(const gnss::EpochProductContext& plan,const DopplerPathEvaluator& path,
    const gnss::DopplerNoisePolicy& noise,const estimation::WlsPolicy& policy) {
    if(!gnss::valid_doppler_noise_policy(noise)) return {};
    return solve_doppler_plan_correlated(plan,path,modeled_adapter(noise),policy);
}

/** @brief Modeled epoch solve. @param selector Stream. @param reception GPST.
 * @param available_at Cutoff. @param antenna Fixed state. @param requests Raw links.
 * @param path Path rates. @param noise Noise policy. @param policy WLS policy. @return Solution. */
DopplerResult solve_doppler_epoch_modeled(gnss::EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const gnss::EpochAntennaKinematics& antenna,const std::vector<gnss::EpochLinkRequest>& requests,
    const DopplerPathEvaluator& path,const gnss::DopplerNoisePolicy& noise,const estimation::WlsPolicy& policy) {
    if(!gnss::valid_doppler_noise_policy(noise)) return {};
    return solve_doppler_epoch_correlated(selector,reception,available_at,antenna,requests,path,modeled_adapter(noise),policy);
}

}
