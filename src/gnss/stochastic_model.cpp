#include "navref/gnss/stochastic_model.hpp"
#include "navref/gnss/gim.hpp"
#include "noise_weighting.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <limits>
#include <utility>

namespace navref::gnss {
namespace {

constexpr double kHalfPi=1.57079632679489661923;

using noise_detail::nonnegative;

/** @brief Validate a receiver tracking policy. @param p Policy. @return Validity. */
bool valid_tracking(const CodeTrackingPolicy& p) {
    return (p.mode==TrackingNoiseMode::ReceiverReported || p.mode==TrackingNoiseMode::Cn0Based ||
            p.mode==TrackingNoiseMode::Hybrid) && std::isfinite(p.floor_m) && p.floor_m>0 &&
        std::isfinite(p.receiver_scale) && p.receiver_scale>0 &&
        std::isfinite(p.cn0_reference_dbhz) && p.cn0_reference_dbhz>0 && p.cn0_reference_dbhz<=80 &&
        std::isfinite(p.cn0_reference_sigma_m) && p.cn0_reference_sigma_m>0;
}

/** @brief Validate one error budget. @param b Budget in metres. @return Validity. */
bool valid_budget(const CodeErrorBudget& b) {
    return nonnegative(b.orbit_clock_sigma_m) && nonnegative(b.independent_bias_sigma_m);
}

/**
 * @brief Check supported GPS, Galileo or BeiDou code row identity.
 * @param sat Satellite.
 * @param signal Tracking code.
 * @return True for supported GPS L1/L5, Galileo E1/E5a/E5b, or BeiDou B1I/B3I signals.
 */
bool supported(SatelliteId sat,SignalId signal) {
    if(sat.constellation==Constellation::Gps && sat.number>=1 && sat.number<=32) {
        return signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q;
    }
    if(sat.constellation==Constellation::Galileo && sat.number>=1 && sat.number<=36) {
        return signal==SignalId::GalileoE1B || signal==SignalId::GalileoE1C ||
               signal==SignalId::GalileoE5aI || signal==SignalId::GalileoE5aQ ||
               signal==SignalId::GalileoE5bI || signal==SignalId::GalileoE5bQ;
    }
    if(sat.constellation==Constellation::Beidou && sat.number>=1 && sat.number<=63) {
        return signal==SignalId::BeidouB1I || signal==SignalId::BeidouB3I ||
               signal==SignalId::BeidouB2aData || signal==SignalId::BeidouB2aPilot;
    }
    if(sat.constellation==Constellation::Qzss && sat.number>=1 && sat.number<=10) {
        return signal==SignalId::QzssL1Ca || signal==SignalId::QzssL5I ||
               signal==SignalId::QzssL5Q;
    }
    if(sat.constellation==Constellation::Glonass && sat.number>=1 && sat.number<=31) {
        return signal==SignalId::GlonassG1Ca || signal==SignalId::GlonassG2Ca;
    }
    return false;
}

/** @brief Evaluate a configured geometric mapping.
 * @param kind Mapping law. @param elevation Positive elevation in radians.
 * @param p Shell parameters. @return Finite positive mapping or absence. */
std::optional<double> mapping(ElevationMapping kind,double elevation,const CodeNoisePolicy& p) {
    return noise_detail::elevation_mapping(kind,elevation,p.iono_earth_radius_m,p.iono_shell_height_m);
}

/** @brief Validate an optional residual sigma override. @param x Override. @return Validity. */
bool valid_override(const std::optional<double>& x) {return !x || nonnegative(*x);}

constexpr double kReferenceChipRateHz=1.023e6;

/**
 * @brief Nominal spreading-code chip rate used to scale code noise.
 * @param signal Tracking signal.
 * @return Chip rate in Hz, or absence for an unsupported signal.
 */
std::optional<double> code_chip_rate_hz(SignalId signal) {
    switch(signal) {
    case SignalId::GpsL1Ca:
    case SignalId::QzssL1Ca:
    case SignalId::GalileoE1B:
    case SignalId::GalileoE1C:
        return 1.023e6;
    case SignalId::GpsL5I:
    case SignalId::GpsL5Q:
    case SignalId::QzssL5I:
    case SignalId::QzssL5Q:
    case SignalId::GalileoE5aI:
    case SignalId::GalileoE5aQ:
    case SignalId::GalileoE5bI:
    case SignalId::GalileoE5bQ:
    case SignalId::BeidouB2aData:
    case SignalId::BeidouB2aPilot:
    case SignalId::BeidouB3I:
        return 10.23e6;
    case SignalId::BeidouB1I:
        return 2.046e6;
    case SignalId::GlonassG1Ca:
    case SignalId::GlonassG2Ca:
        return 0.511e6;
    default:
        return std::nullopt;
    }
}

}

/** @brief Check a GF filter coupling and its posterior decomposition.
 * @param c Filter metadata. @return True when finite and internally consistent. */
static bool valid_filtered(const FilteredIonosphereCoupling& c) noexcept {
    if(c.receiver_id.empty() || !supported(c.satellite,c.l5_signal) ||
       (c.l5_signal!=SignalId::GpsL5I && c.l5_signal!=SignalId::GpsL5Q) ||
       c.arc_id==0 || !std::isfinite(c.delay_l1_m) || !nonnegative(c.posterior_variance_m2) ||
       !std::isfinite(c.current_code_sensitivity) ||
       (c.gf_code_variance_m2 && (!std::isfinite(*c.gf_code_variance_m2) || *c.gf_code_variance_m2<=0)) ||
       (c.current_code_sensitivity!=0 && !c.gf_code_variance_m2)) return false;
    const double current=c.current_code_sensitivity*c.current_code_sensitivity*c.gf_code_variance_m2.value_or(0);
    if(!std::isfinite(current)) return false;
    const double tolerance=128*std::numeric_limits<double>::epsilon()*std::max(current,c.posterior_variance_m2);
    return c.posterior_variance_m2-current>=-tolerance;
}

/** @brief Build a correction context from a GF filter estimate.
 * @param e Bound estimate. @param source_id Stable filter/series identity.
 * @param tropo_source_id Troposphere model identity. @return Context for the same epoch. */
CodeCorrectionContext filtered_ionosphere_context(const IonosphereEstimate& e,
    std::string source_id,std::string tropo_source_id) {
    CodeCorrectionContext c;
    c.ionosphere_source=IonosphereCorrectionSource::FilteredDualFrequency;
    c.ionosphere_source_id=std::move(source_id);c.troposphere_source_id=std::move(tropo_source_id);
    c.filtered=FilteredIonosphereCoupling{e.receiver_id,e.satellite,e.l5_signal,e.time,e.arc_id,
        e.delay_l1_m,e.covariance(0,0),e.current_code_sensitivity,e.initialized_this_epoch,
        e.current_gf_code_variance_m2};
    return c;
}

/** @brief Check exact coupling identity and values. @param a First estimate.
 * @param b Second estimate. @return True for the same frozen estimate. */
bool same_filtered_ionosphere(const FilteredIonosphereCoupling& a,const FilteredIonosphereCoupling& b) noexcept {
    return a.receiver_id==b.receiver_id && a.satellite==b.satellite && a.l5_signal==b.l5_signal &&
        a.time==b.time && a.arc_id==b.arc_id && a.delay_l1_m==b.delay_l1_m &&
        a.posterior_variance_m2==b.posterior_variance_m2 && a.current_code_sensitivity==b.current_code_sensitivity &&
        a.initialized_this_epoch==b.initialized_this_epoch && a.gf_code_variance_m2==b.gf_code_variance_m2;
}

/** @brief Validate source-specific correction metadata.
 * @param c Correction context. @return True for supported uncertainty treatment. */
bool valid_code_correction(const CodeCorrectionContext& c) noexcept {
    const bool filtered=c.ionosphere_source==IonosphereCorrectionSource::FilteredDualFrequency ||
        c.ionosphere_source==IonosphereCorrectionSource::SameEpochCodeDerived;
    const bool independent=c.ionosphere_source==IonosphereCorrectionSource::Unknown ||
        c.ionosphere_source==IonosphereCorrectionSource::ExternalIndependent ||
        c.ionosphere_source==IonosphereCorrectionSource::HistoryIndependent ||
        c.ionosphere_source==IonosphereCorrectionSource::ExplicitlyNeglected;
    const bool neglected_budget=c.ionosphere_source!=IonosphereCorrectionSource::ExplicitlyNeglected ||
        (c.slant_iono_l1_sigma_m && *c.slant_iono_l1_sigma_m>0);
    const bool valid_source=filtered?(c.filtered && valid_filtered(*c.filtered) &&
        !c.slant_iono_l1_sigma_m && !c.ionosphere_source_id.empty()): (independent && !c.filtered);
    return valid_source && neglected_budget && valid_override(c.slant_iono_l1_sigma_m) &&
        valid_override(c.slant_tropo_sigma_m) && valid_override(c.orbit_clock_sigma_m) &&
        valid_override(c.satellite_bias_sigma_m);
}

/** @brief Validate built-in code model configuration. @param p Policy. @return Validity. */
bool valid_code_noise_policy(const CodeNoisePolicy& p) noexcept {
    if(!valid_tracking(p.tracking) || !noise_detail::positive(p.min_elevation_rad) ||
        p.min_elevation_rad>kHalfPi || !nonnegative(p.multipath_zenith_sigma_m) ||
        !valid_budget(p.broadcast) || !valid_budget(p.precise) ||
        !nonnegative(p.zenith_tropo_sigma_m) || !nonnegative(p.zenith_iono_l1_sigma_m) ||
        !std::isfinite(p.multipath_cn0_reference_dbhz) || p.multipath_cn0_reference_dbhz<=0.0 ||
        p.multipath_cn0_reference_dbhz>80.0 || !noise_detail::positive(p.multipath_cn0_divisor) ||
        !nonnegative(p.multipath_elevation_gain) ||
        !noise_detail::valid_mapping(p.multipath_mapping) || !noise_detail::valid_mapping(p.tropo_mapping) ||
        !noise_detail::valid_mapping(p.iono_mapping) || !noise_detail::positive(p.iono_earth_radius_m) ||
        !noise_detail::positive(p.iono_shell_height_m)) return false;
    for(const auto& item:p.signal_tracking) {
        const bool ok=supported({Constellation::Gps,1},item.first) ||
            supported({Constellation::Galileo,1},item.first) ||
            supported({Constellation::Beidou,1},item.first) ||
            supported({Constellation::Qzss,1},item.first) ||
            supported({Constellation::Glonass,1},item.first);
        if(!ok || !valid_tracking(item.second)) return false;
    }
    return true;
}

/** @brief Evaluate a GPS code error budget from raw quality and elevation.
 * @param observation Raw code, reported sigma and CN0 in dB-Hz.
 * @param elevation_rad Elevation above local horizon in radians.
 * @param mode Locked orbit/clock mode.
 * @param context Independent correction provenance and replacement residual sigmas.
 * @param policy Explicit tracking, elevation and residual error parameters.
 * @return Component standard deviations/loadings and quality diagnostics.
 * @note Hybrid takes the maximum of available estimates, not their sum.
 * No native product RMS is implicitly interpreted as a calibrated variance.
 */
CodeNoiseResult evaluate_code_noise(const GnssObservation& observation,double elevation_rad,
    ProductMode mode,const CodeCorrectionContext& context,const CodeNoisePolicy& policy) {
    CodeNoiseResult out;
    if(!supported(observation.satellite,observation.signal) || !observation.pseudorange_m.usable() ||
       !std::isfinite(elevation_rad) || elevation_rad < -kHalfPi || elevation_rad>kHalfPi ||
       !std::isfinite(policy.min_elevation_rad) || policy.min_elevation_rad<=0 ||
       policy.min_elevation_rad>kHalfPi || !nonnegative(policy.multipath_zenith_sigma_m) ||
       (mode!=ProductMode::Broadcast && mode!=ProductMode::Precise) ||
       !std::isfinite(policy.multipath_cn0_reference_dbhz) || policy.multipath_cn0_reference_dbhz<=0.0 ||
       policy.multipath_cn0_reference_dbhz>80.0 || !noise_detail::positive(policy.multipath_cn0_divisor) ||
       !nonnegative(policy.multipath_elevation_gain)) return out;
    out.elevation_rad=elevation_rad;
    if(!valid_code_correction(context) || (context.filtered && !(context.filtered->satellite==observation.satellite))) {
        out.status=CodeNoiseStatus::UnsupportedCorrectionProvenance;return out;
    }
    const auto it=policy.signal_tracking.find(observation.signal);
    const auto& p=it==policy.signal_tracking.end()?policy.tracking:it->second;
    const auto& b=mode==ProductMode::Broadcast?policy.broadcast:policy.precise;
    if(!valid_tracking(p) || !valid_budget(b) || !nonnegative(policy.zenith_tropo_sigma_m) ||
       !nonnegative(policy.zenith_iono_l1_sigma_m)) return out;
    if(elevation_rad<policy.min_elevation_rad) {
        out.status=CodeNoiseStatus::BelowElevationMask;return out;
    }
    const bool raw=observation.pseudorange_m.has_valid_stddev();
    const bool cn0=observation.cn0_dbhz.usable() && *observation.cn0_dbhz.value>0 &&
        *observation.cn0_dbhz.value<=80;
    out.used_receiver_sigma=raw && p.mode!=TrackingNoiseMode::Cn0Based;
    out.used_cn0=cn0 && p.mode!=TrackingNoiseMode::ReceiverReported;
    if((p.mode==TrackingNoiseMode::ReceiverReported && !raw) ||
       (p.mode==TrackingNoiseMode::Cn0Based && !cn0) ||
       (p.mode==TrackingNoiseMode::Hybrid && ((!raw && !cn0) ||
        (!p.allow_single_source_hybrid && !(raw && cn0))))) {
        out.status=CodeNoiseStatus::MissingTrackingNoise;return out;
    }
    const auto chip=code_chip_rate_hz(observation.signal);
    if(!chip || *chip<=0.0 || !std::isfinite(*chip)) return out;
    const double chip_scale=kReferenceChipRateHz/ *chip;
    if(!std::isfinite(chip_scale) || chip_scale<=0.0) return out;
    double tracking=p.floor_m*chip_scale;
    out.dominant_source=TrackingNoiseDominantSource::Floor;
    if(out.used_receiver_sigma) {
        out.receiver_candidate_sigma_m=p.receiver_scale* *observation.pseudorange_m.standard_deviation;
        if(*out.receiver_candidate_sigma_m>tracking) {
            tracking=*out.receiver_candidate_sigma_m;
            out.dominant_source=TrackingNoiseDominantSource::ReceiverReported;
        }
    }
    if(out.used_cn0) {
        out.cn0_candidate_sigma_m=noise_detail::cn0_sigma(p.cn0_reference_sigma_m*chip_scale,
            p.cn0_reference_dbhz,*observation.cn0_dbhz.value);
        if(*out.cn0_candidate_sigma_m>tracking) {
            tracking=*out.cn0_candidate_sigma_m;
            out.dominant_source=TrackingNoiseDominantSource::Cn0Based;
        }
    }
    const auto f=carrier_frequency_hz(observation.signal,observation.frequency_channel);
    if(!f || *f<=0 || !std::isfinite(*f)) return out;
    const auto mp=mapping(policy.multipath_mapping,elevation_rad,policy);
    const auto tropo=context.slant_tropo_sigma_m?std::optional<double>(1.0):
        mapping(policy.tropo_mapping,elevation_rad,policy);
    const auto iono=(context.slant_iono_l1_sigma_m || context.filtered)?std::optional<double>(1.0):
        mapping(policy.iono_mapping,elevation_rad,policy);
    if(!mp || !tropo || !iono || !std::isfinite(*mp) || !std::isfinite(*tropo) || !std::isfinite(*iono))
        return out;
    const double mild_elevation=1.0+policy.multipath_elevation_gain*(*mp-1.0);
    double cn0_multipath=1.0;
    if(cn0) {
        cn0_multipath=std::pow(10.0,(policy.multipath_cn0_reference_dbhz-*observation.cn0_dbhz.value)/
            policy.multipath_cn0_divisor);
    }
    if(!std::isfinite(mild_elevation) || mild_elevation<=0.0 || !std::isfinite(cn0_multipath) ||
       cn0_multipath<=0.0) return out;
    const double gamma=std::pow(1575420000.0/ *f,2);
    CodeNoiseTerms terms{observation.satellite,observation.signal,tracking,
        policy.multipath_zenith_sigma_m*chip_scale*cn0_multipath*mild_elevation,
        context.satellite_bias_sigma_m.value_or(b.independent_bias_sigma_m),
        context.orbit_clock_sigma_m.value_or(b.orbit_clock_sigma_m),
        context.slant_tropo_sigma_m.value_or(policy.zenith_tropo_sigma_m* *tropo),
        context.filtered?0.0:context.slant_iono_l1_sigma_m.value_or(policy.zenith_iono_l1_sigma_m* *iono)*gamma};
    terms.filtered_ionosphere=context.filtered;
    if(!std::isfinite(terms.tracking_sigma_m) || !std::isfinite(terms.multipath_sigma_m) ||
       !std::isfinite(terms.tropo_loading_m) || !std::isfinite(terms.iono_loading_m)) {
        out.status=CodeNoiseStatus::NumericalFailure;return out;
    }
    out.status=CodeNoiseStatus::Success;out.terms=terms;return out;
}

/** @brief Evaluate a selected code row using its current link geometry.
 * @param link Product-selected observation with compatible ECEF geometry.
 * @param context Correction provenance and residual overrides.
 * @param policy Noise policy. @return Noise result or invalid geometry.
 */
CodeNoiseResult evaluate_link_code_noise(const EpochProductLink& link,const CodeCorrectionContext& context,const CodeNoisePolicy& policy) {
    if(!link.request.required.code) return {};
    try {
        if(const auto* g=std::get_if<PreciseLinkGeometry>(&link.geometry)) {
            const auto receiver=atlas::ecef_to_geodetic(g->link.antenna.position_ecef_m);
            return evaluate_code_noise(link.request.observation,
                look_angles(receiver,g->link.line_of_sight_ecef).elevation_rad,ProductMode::Precise,context,policy);
        }
        const auto& g=std::get<GpsSignalGeometry>(link.geometry);
        const auto receiver=atlas::ecef_to_geodetic(g.antenna.position_ecef_m);
        return evaluate_code_noise(link.request.observation,
            look_angles(receiver,g.line_of_sight_ecef).elevation_rad,ProductMode::Broadcast,context,policy);
    } catch(const std::invalid_argument&) {return {};}
      catch(const std::runtime_error&) {return {};}
}

/** @brief Assemble diagonal independent noise and satellite common-source covariance.
 * @param rows Ordered code error budgets. @return Full covariance in m squared or absence.
 * @note R = D + B B^T, with one unit-variance latent error per satellite/source and receiver/signal.
 */
std::optional<Eigen::MatrixXd> assemble_code_covariance(const std::vector<CodeNoiseTerms>& rows,
    std::vector<IonosphereCovarianceDiagnostic>* diagnostics) {
    if(diagnostics) diagnostics->clear();
    if(rows.empty()) return std::nullopt;
    const auto n=static_cast<Eigen::Index>(rows.size());
    Eigen::MatrixXd R=Eigen::MatrixXd::Zero(n,n);
    std::set<std::pair<SatelliteId,SignalId>> seen;
    for(Eigen::Index i=0;i<n;++i) {
        const auto& a=rows[static_cast<std::size_t>(i)];
        if(!supported(a.satellite,a.signal) || !seen.emplace(a.satellite,a.signal).second ||
           !nonnegative(a.tracking_sigma_m) || !nonnegative(a.external_independent_sigma_m) ||
           !nonnegative(a.receiver_bias_loading_m) ||
           !nonnegative(a.multipath_sigma_m) || !nonnegative(a.independent_bias_sigma_m) ||
           !nonnegative(a.orbit_clock_loading_m) || !nonnegative(a.tropo_loading_m) ||
           !nonnegative(a.iono_loading_m) || (a.filtered_ionosphere &&
           (!valid_filtered(*a.filtered_ionosphere) || !(a.filtered_ionosphere->satellite==a.satellite) ||
            a.iono_loading_m!=0.0))) return std::nullopt;
        const double independent=a.tracking_sigma_m*a.tracking_sigma_m+
            a.multipath_sigma_m*a.multipath_sigma_m+a.independent_bias_sigma_m*a.independent_bias_sigma_m+
            a.external_independent_sigma_m*a.external_independent_sigma_m;
        if(!std::isfinite(independent) || independent<=0.0) return std::nullopt;
        R(i,i)=independent;
        for(Eigen::Index j=0;j<=i;++j) {
            const auto& b=rows[static_cast<std::size_t>(j)];
            double common=a.signal==b.signal?a.receiver_bias_loading_m*b.receiver_bias_loading_m:0.0;
            if(a.satellite==b.satellite)
                common+=a.orbit_clock_loading_m*b.orbit_clock_loading_m+
                    a.tropo_loading_m*b.tropo_loading_m+a.iono_loading_m*b.iono_loading_m;
            R(i,j)+=common;
            R(j,i)=R(i,j);
        }
    }
    if(!R.allFinite()) return std::nullopt;
    // R is the raw-error model excluding the filtered ionosphere contribution.
    Eigen::MatrixXd T=Eigen::MatrixXd::Identity(n,n);
    Eigen::MatrixXd independent=Eigen::MatrixXd::Zero(n,n);
    Eigen::VectorXd unresolved=Eigen::VectorXd::Zero(n);
    std::map<SatelliteId,std::vector<Eigen::Index>> groups;
    for(Eigen::Index i=0;i<n;++i) groups[rows[static_cast<std::size_t>(i)].satellite].push_back(i);
    bool any_filtered=false;
    for(const auto& group:groups) {
        const auto& ids=group.second;
        const auto& first=rows[static_cast<std::size_t>(ids.front())].filtered_ionosphere;
        for(auto i:ids) {
            const auto& c=rows[static_cast<std::size_t>(i)].filtered_ionosphere;
            if(c.has_value()!=first.has_value() || (c && !same_filtered_ionosphere(*c,*first)))
                return std::nullopt;
        }
        if(!first) {
            if(diagnostics) diagnostics->push_back({group.first,IonosphereCovarianceMethod::IndependentApproximation,
                0,false,std::nullopt,std::nullopt,0});
            continue;
        }
        any_filtered=true;
        const auto& c=*first;
        const double g=c.current_code_sensitivity;
        const double current_variance=g*g*c.gf_code_variance_m2.value_or(0.0);
        const double history=std::max(0.0,c.posterior_variance_m2-current_variance);
        std::optional<Eigen::Index> l1,l5;
        for(auto i:ids) {
            const auto sig=rows[static_cast<std::size_t>(i)].signal;
            if(sig==SignalId::GpsL1Ca) l1=i;
            if(sig==c.l5_signal) l5=i;
        }
        const bool matched=l1 && l5;
        const auto method=g==0?IonosphereCovarianceMethod::FilterPrediction:
            (matched?IonosphereCovarianceMethod::MatchedPairPropagation:IonosphereCovarianceMethod::MissingPairBound);
        std::optional<double> gf_variance;
        if(matched) {
            gf_variance=R(*l1,*l1)+R(*l5,*l5)-2*R(*l1,*l5);
            if(!nonnegative(*gf_variance)) return std::nullopt;
        }
        for(auto i:ids) {
            const double gamma=rows[static_cast<std::size_t>(i)].signal==SignalId::GpsL1Ca?1.0:kGpsL1L5Gamma;
            if(g!=0 && matched) {T(i,*l1)+=gamma*g;T(i,*l5)-=gamma*g;}
            else if(g!=0) unresolved(i)=gamma*std::sqrt(current_variance);
            for(auto j:ids) {
                const double gamma_j=rows[static_cast<std::size_t>(j)].signal==SignalId::GpsL1Ca?1.0:kGpsL1L5Gamma;
                independent(i,j)=gamma*gamma_j*history;
            }
        }
        if(diagnostics) diagnostics->push_back({group.first,method,g,c.initialized_this_epoch,
            c.gf_code_variance_m2,gf_variance,history});
    }
    if(!any_filtered) return R;
    R=(T*R*T.transpose()+independent).eval();
    if(!R.allFinite()) return std::nullopt;
    // Missing GF partner: bound unknown current-code cross covariance instead of
    // pretending independence. n_active*diag(u^2) bounds arbitrary correlation
    // between unresolved error rows with the supplied marginal variances.
    const auto active=(unresolved.array()>0.0).count();
    if(active>0) {
        const Eigen::VectorXd bound=static_cast<double>(active)*unresolved.array().square().matrix();
        double ratio=0;
        for(Eigen::Index i=0;i<n;++i) {
            if(!(R(i,i)>0)) return std::nullopt;
            ratio=std::max(ratio,bound(i)/R(i,i));
        }
        const double eta=std::sqrt(ratio);
        if(!(eta>0) || !std::isfinite(eta)) return std::nullopt;
        R*=1+eta;
        R.diagonal()+=(1+1/eta)*bound;
    }
    R=(0.5*R+0.5*R.transpose()).eval();
    if(!R.allFinite()) return std::nullopt;
    return R;
}

}
