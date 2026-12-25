#include "navref/gnss/doppler_noise.hpp"
#include "navref/gnss/gim.hpp"
#include "noise_weighting.hpp"
#include <limits>

#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace navref::gnss {
namespace {
constexpr double kHalfPi=1.57079632679489661923;

using noise_detail::nonnegative;
using noise_detail::positive;
using noise_detail::valid_mapping;

/**
 * @brief Check supported GPS, Galileo or BeiDou signal.
 * @param signal Signal.
 * @return Validity.
 */
bool supported_signal(SignalId signal) {
    return signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q ||
           signal==SignalId::GalileoE1B || signal==SignalId::GalileoE1C ||
           signal==SignalId::GalileoE5aI || signal==SignalId::GalileoE5aQ ||
           signal==SignalId::GalileoE5bI || signal==SignalId::GalileoE5bQ ||
           signal==SignalId::BeidouB1I || signal==SignalId::BeidouB3I ||
           signal==SignalId::BeidouB2aData || signal==SignalId::BeidouB2aPilot ||
           signal==SignalId::QzssL1Ca || signal==SignalId::QzssL5I || signal==SignalId::QzssL5Q ||
           signal==SignalId::GlonassG1Ca || signal==SignalId::GlonassG2Ca;
}

/**
 * @brief Check GPS, Galileo or BeiDou row identity.
 * @param sat Satellite.
 * @param sig Signal.
 * @return Validity.
 */
bool supported(SatelliteId sat,SignalId sig) {
    if(sat.constellation==Constellation::Gps && sat.number>=1 && sat.number<=32) {
        return sig==SignalId::GpsL1Ca || sig==SignalId::GpsL5I || sig==SignalId::GpsL5Q;
    }
    if(sat.constellation==Constellation::Galileo && sat.number>=1 && sat.number<=36) {
        return sig==SignalId::GalileoE1B || sig==SignalId::GalileoE1C ||
               sig==SignalId::GalileoE5aI || sig==SignalId::GalileoE5aQ ||
               sig==SignalId::GalileoE5bI || sig==SignalId::GalileoE5bQ;
    }
    if(sat.constellation==Constellation::Beidou && sat.number>=1 && sat.number<=63) {
        return sig==SignalId::BeidouB1I || sig==SignalId::BeidouB3I ||
               sig==SignalId::BeidouB2aData || sig==SignalId::BeidouB2aPilot;
    }
    if(sat.constellation==Constellation::Qzss && sat.number>=1 && sat.number<=10) {
        return sig==SignalId::QzssL1Ca || sig==SignalId::QzssL5I || sig==SignalId::QzssL5Q;
    }
    if(sat.constellation==Constellation::Glonass && sat.number>=1 && sat.number<=31) {
        return sig==SignalId::GlonassG1Ca || sig==SignalId::GlonassG2Ca;
    }
    return false;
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

/** @brief Check an optional replacement sigma. @param x Sigma. @return Validity. */
bool valid_override(const std::optional<double>& x) {return !x || nonnegative(*x);}

/** @brief Compute an empirical slant rate mapping. @param m Mapping law.
 * @param e Positive elevation in radians. @param p Shell geometry. @return Mapping. */
double mapping(ElevationMapping m,double e,const DopplerNoisePolicy& p) {
    return noise_detail::elevation_mapping(m,e,p.iono_earth_radius_m,p.iono_shell_height_m)
        .value_or(std::numeric_limits<double>::quiet_NaN());
}

/** @brief Compute independent sigma with finite-component checks.
 * @param a Error terms. @return Positive representable sigma, or absence. */
std::optional<double> independent_sigma(const DopplerNoiseTerms& a) {
    const double sigmas[]={a.tracking_sigma_mps,a.multipath_sigma_mps,a.orbit_rate_sigma_mps,
        a.clock_rate_sigma_mps,a.tropo_rate_sigma_mps,a.iono_rate_sigma_mps,
        a.other_independent_rate_sigma_mps,a.external_independent_sigma_mps};
    double v=0.0;
    for(double s:sigmas) {
        if(!nonnegative(s)) return std::nullopt;
        v=std::hypot(v,s);
    }
    if(!positive(v)) return std::nullopt;
    return v;
}
}

/** @brief Validate all configured parameters, including unused overrides.
 * @param p Noise policy. @return Validity. */
bool valid_doppler_noise_policy(const DopplerNoisePolicy& p) noexcept {
    if(!positive(p.min_sigma_mps) || !positive(p.max_sigma_mps) ||
        p.min_sigma_mps>p.max_sigma_mps || !valid_tracking(p.tracking) || !positive(p.min_elevation_rad) || p.min_elevation_rad>kHalfPi ||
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
       !valid_override(c.other_independent_rate_sigma_mps))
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
        out.cn0_candidate_sigma_mps=noise_detail::cn0_sigma(t.cn0_reference_sigma_mps,t.cn0_reference_dbhz,*o.cn0_dbhz.value);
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
    const auto bounded=bound_doppler_noise(a,p);
    out.status=bounded.status;out.terms=bounded.terms;
    out.raw_sigma_mps=bounded.raw_sigma_mps;out.sigma_mps=bounded.sigma_mps;
    return out;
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

/** @brief Combine independent terms and screen absolute sigma.
 * @param a Error terms. @param p Noise policy. @return Sigma and diagnostics. */
DopplerNoiseResult bound_doppler_noise(const DopplerNoiseTerms& a,const DopplerNoisePolicy& p) {
    DopplerNoiseResult out;
    if(!valid_doppler_noise_policy(p) || !supported(a.satellite,a.signal)) return out;
    const auto s=independent_sigma(a);
    if(!s) {out.status=DopplerNoiseStatus::NumericalFailure;return out;}
    out.terms=a;out.raw_sigma_mps=*s;
    if(*s>p.max_sigma_mps) {out.status=DopplerNoiseStatus::AboveSigmaLimit;return out;}
    out.sigma_mps=std::max(*s,p.min_sigma_mps);
    out.status=DopplerNoiseStatus::Success;return out;
}

}
