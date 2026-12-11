#include "navref/gnss/doppler_noise.hpp"
#include "navref/gnss/gim.hpp"

#include <cmath>
#include <set>
#include <stdexcept>

namespace navref::gnss {
namespace {
constexpr double kHalfPi=1.57079632679489661923;

/** @brief Check a finite nonnegative sigma. @param x Sigma. @return Validity. */
bool nonnegative(double x) {return std::isfinite(x) && x>=0.0;}

/** @brief Check a finite positive scalar. @param x Value. @return Validity. */
bool positive(double x) {return std::isfinite(x) && x>0.0;}

/** @brief Check supported exact GPS signal. @param signal Signal. @return Validity. */
bool supported_signal(SignalId signal) {
    return signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q;
}

/** @brief Check GPS row identity. @param sat Satellite. @param sig Signal. @return Validity. */
bool supported(SatelliteId sat,SignalId sig) {
    return sat.constellation==Constellation::Gps && sat.number>=1 && sat.number<=32 && supported_signal(sig);
}

/** @brief Check tracking configuration. @param p Tracking policy. @return Validity. */
bool valid_tracking(const DopplerTrackingPolicy& p) {
    return (p.mode==TrackingNoiseMode::ReceiverReported || p.mode==TrackingNoiseMode::Cn0Based ||
        p.mode==TrackingNoiseMode::Hybrid) && positive(p.floor_mps) && positive(p.receiver_scale) &&
        positive(p.cn0_reference_dbhz) && p.cn0_reference_dbhz<=80 && positive(p.cn0_reference_sigma_mps);
}

/** @brief Check product residual parameters. @param p Budget. @return Validity. */
bool valid_budget(const DopplerProductBudget& p) {
    return nonnegative(p.orbit_rate_sigma_mps) && nonnegative(p.clock_rate_sigma_mps);
}

/** @brief Check mapping selection. @param m Mapping. @return Validity. */
bool valid_mapping(ElevationMapping m) {
    return m==ElevationMapping::Constant || m==ElevationMapping::Cosecant || m==ElevationMapping::ThinShell;
}

/** @brief Check an optional replacement sigma. @param x Sigma. @return Validity. */
bool valid_override(const std::optional<double>& x) {return !x || nonnegative(*x);}

/** @brief Compute an empirical slant rate mapping. @param m Mapping law.
 * @param e Positive elevation in radians. @param p Shell geometry. @return Mapping. */
double mapping(ElevationMapping m,double e,const DopplerNoisePolicy& p) {
    if(m==ElevationMapping::Constant) return 1.0;
    if(m==ElevationMapping::Cosecant) return 1.0/std::sin(e);
    const double ratio=1.0/(1.0+p.iono_shell_height_m/p.iono_earth_radius_m);
    const double x=ratio*std::cos(e);
    return 1.0/std::sqrt(1.0-x*x);
}

/** @brief Compute independent variance with finite-component checks.
 * @param a Error terms. @return Positive representable variance, or absence. */
std::optional<double> independent_variance(const DopplerNoiseTerms& a) {
    const double sigmas[]={a.tracking_sigma_mps,a.multipath_sigma_mps,a.orbit_rate_sigma_mps,
        a.clock_rate_sigma_mps,a.tropo_rate_sigma_mps,a.iono_rate_sigma_mps,
        a.other_independent_rate_sigma_mps,a.external_independent_sigma_mps};
    double v=0.0;
    for(double s:sigmas) {
        if(!nonnegative(s)) return std::nullopt;
        v+=s*s;
    }
    if(!positive(v) || !nonnegative(a.receiver_signal_rate_loading_mps)) return std::nullopt;
    return v;
}
}

/** @brief Validate all configured parameters, including unused overrides.
 * @param p Noise policy. @return Validity. */
bool valid_doppler_noise_policy(const DopplerNoisePolicy& p) noexcept {
    if(!valid_tracking(p.tracking) || !positive(p.min_elevation_rad) || p.min_elevation_rad>kHalfPi ||
        !nonnegative(p.multipath_zenith_sigma_mps) || !valid_budget(p.broadcast) || !valid_budget(p.precise) ||
        !nonnegative(p.zenith_tropo_rate_sigma_mps) || !nonnegative(p.zenith_iono_l1_rate_sigma_mps) ||
        !nonnegative(p.other_independent_rate_sigma_mps) || !valid_mapping(p.multipath_mapping) ||
        !valid_mapping(p.tropo_mapping) || !valid_mapping(p.iono_mapping) ||
        !positive(p.iono_earth_radius_m) || !positive(p.iono_shell_height_m)) return false;
    for(const auto& pair:p.signal_tracking)
        if(!supported_signal(pair.first) || !valid_tracking(pair.second)) return false;
    return true;
}

/** @brief Evaluate empirical Doppler error terms. @param o Observation. @param e Elevation.
 * @param mode Product mode. @param c Residual overrides. @param p Policy. @return Noise report. */
DopplerNoiseResult evaluate_doppler_noise(const GnssObservation& o,double e,ProductMode mode,
    const DopplerCorrectionContext& c,const DopplerNoisePolicy& p) {
    DopplerNoiseResult out;
    if(!supported(o.satellite,o.signal) || !o.doppler_hz.usable() || !std::isfinite(e) ||
       e < -kHalfPi || e>kHalfPi || !valid_doppler_noise_policy(p) ||
       (mode!=ProductMode::Broadcast && mode!=ProductMode::Precise) ||
       !valid_override(c.slant_tropo_rate_sigma_mps) || !valid_override(c.slant_iono_l1_rate_sigma_mps) ||
       !valid_override(c.orbit_rate_sigma_mps) || !valid_override(c.clock_rate_sigma_mps) ||
       !valid_override(c.other_independent_rate_sigma_mps) || !nonnegative(c.receiver_signal_rate_loading_mps))
        return out;
    out.elevation_rad=e;
    if(e<p.min_elevation_rad) {out.status=DopplerNoiseStatus::BelowElevationMask;return out;}
    const auto it=p.signal_tracking.find(o.signal);
    const auto& t=it==p.signal_tracking.end()?p.tracking:it->second;
    const auto lambda=wavelength_m(o.signal,o.frequency_channel);
    const auto f=carrier_frequency_hz(o.signal,o.frequency_channel);
    if(!lambda || !positive(*lambda) || !f || !positive(*f)) return out;
    const bool raw=o.doppler_hz.has_valid_stddev();
    const bool cn0=o.cn0_dbhz.usable() && *o.cn0_dbhz.value>0 && *o.cn0_dbhz.value<=80;
    out.used_receiver_sigma=raw && t.mode!=TrackingNoiseMode::Cn0Based;
    out.used_cn0=cn0 && t.mode!=TrackingNoiseMode::ReceiverReported;
    if((t.mode==TrackingNoiseMode::ReceiverReported && !raw) ||
       (t.mode==TrackingNoiseMode::Cn0Based && !cn0) ||
       (t.mode==TrackingNoiseMode::Hybrid && ((!raw && !cn0) || (!t.allow_single_source_hybrid && !(raw && cn0))))) {
        out.status=DopplerNoiseStatus::MissingTrackingNoise;return out;
    }
    double tracking=t.floor_mps;
    out.dominant_source=TrackingNoiseDominantSource::Floor;
    if(out.used_receiver_sigma) {
        out.receiver_candidate_sigma_mps=t.receiver_scale* *lambda* *o.doppler_hz.standard_deviation;
        if(!positive(*out.receiver_candidate_sigma_mps)) {out.status=DopplerNoiseStatus::NumericalFailure;return out;}
        if(*out.receiver_candidate_sigma_mps>tracking) {
            tracking=*out.receiver_candidate_sigma_mps;
            out.dominant_source=TrackingNoiseDominantSource::ReceiverReported;
        }
    }
    if(out.used_cn0) {
        out.cn0_candidate_sigma_mps=t.cn0_reference_sigma_mps*std::pow(10.0,(t.cn0_reference_dbhz-*o.cn0_dbhz.value)/20.0);
        if(!positive(*out.cn0_candidate_sigma_mps)) {out.status=DopplerNoiseStatus::NumericalFailure;return out;}
        if(*out.cn0_candidate_sigma_mps>tracking) {
            tracking=*out.cn0_candidate_sigma_mps;out.dominant_source=TrackingNoiseDominantSource::Cn0Based;
        }
    }
    const auto& b=mode==ProductMode::Broadcast?p.broadcast:p.precise;
    const double gamma=std::pow(1575420000.0/ *f,2);
    DopplerNoiseTerms a{o.satellite,o.signal,tracking};
    a.multipath_sigma_mps=p.multipath_zenith_sigma_mps*mapping(p.multipath_mapping,e,p);
    a.orbit_rate_sigma_mps=c.orbit_rate_sigma_mps.value_or(b.orbit_rate_sigma_mps);
    a.clock_rate_sigma_mps=c.clock_rate_sigma_mps.value_or(b.clock_rate_sigma_mps);
    a.tropo_rate_sigma_mps=c.slant_tropo_rate_sigma_mps?*c.slant_tropo_rate_sigma_mps:
        p.zenith_tropo_rate_sigma_mps*mapping(p.tropo_mapping,e,p);
    a.iono_rate_sigma_mps=gamma*(c.slant_iono_l1_rate_sigma_mps?*c.slant_iono_l1_rate_sigma_mps:
        p.zenith_iono_l1_rate_sigma_mps*mapping(p.iono_mapping,e,p));
    a.other_independent_rate_sigma_mps=c.other_independent_rate_sigma_mps.value_or(p.other_independent_rate_sigma_mps);
    a.receiver_signal_rate_loading_mps=c.receiver_signal_rate_loading_mps;
    const auto v=independent_variance(a);
    if(!v || !positive(*v+a.receiver_signal_rate_loading_mps*a.receiver_signal_rate_loading_mps)) {
        out.status=DopplerNoiseStatus::NumericalFailure;return out;
    }
    out.status=DopplerNoiseStatus::Success;out.terms=a;return out;
}

/** @brief Evaluate at the selected link's current antenna geometry.
 * @param link Product link. @param c Residual context. @param p Policy. @return Noise report. */
DopplerNoiseResult evaluate_link_doppler_noise(const EpochProductLink& link,const DopplerCorrectionContext& c,
    const DopplerNoisePolicy& p) {
    if(!link.request.required.doppler) return {};
    try {
        if(const auto* g=std::get_if<PreciseLinkGeometry>(&link.geometry)) {
            const auto receiver=atlas::ecef_to_geodetic(g->link.antenna.position_ecef_m);
            return evaluate_doppler_noise(link.request.observation,
                look_angles(receiver,g->link.line_of_sight_ecef).elevation_rad,ProductMode::Precise,c,p);
        }
        const auto& g=std::get<GpsSignalGeometry>(link.geometry);
        const auto receiver=atlas::ecef_to_geodetic(g.antenna.position_ecef_m);
        return evaluate_doppler_noise(link.request.observation,
            look_angles(receiver,g.line_of_sight_ecef).elevation_rad,ProductMode::Broadcast,c,p);
    } catch(const std::invalid_argument&) {return {};}
      catch(const std::runtime_error&) {return {};}
}

/** @brief Assemble finite diagonal plus exact-signal shared covariance.
 * @param rows Ordered budgets, one per satellite. @return Covariance or absence. */
std::optional<Eigen::MatrixXd> assemble_doppler_covariance(const std::vector<DopplerNoiseTerms>& rows) {
    if(rows.empty()) return std::nullopt;
    const auto n=static_cast<Eigen::Index>(rows.size());
    Eigen::MatrixXd R=Eigen::MatrixXd::Zero(n,n);
    std::set<SatelliteId> seen;
    for(Eigen::Index i=0;i<n;++i) {
        const auto& a=rows[static_cast<std::size_t>(i)];
        const auto v=independent_variance(a);
        if(!supported(a.satellite,a.signal) || !seen.insert(a.satellite).second || !v) return std::nullopt;
        R(i,i)=*v;
        for(Eigen::Index j=0;j<=i;++j) {
            const auto& b=rows[static_cast<std::size_t>(j)];
            if(a.signal==b.signal) R(i,j)+=a.receiver_signal_rate_loading_mps*b.receiver_signal_rate_loading_mps;
            R(j,i)=R(i,j);
        }
    }
    if(!R.allFinite()) return std::nullopt;
    return R;
}

}
