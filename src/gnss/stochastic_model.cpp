#include "navref/gnss/stochastic_model.hpp"
#include "navref/gnss/gim.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace navref::gnss {
namespace {

constexpr double kHalfPi=1.57079632679489661923;

/** @brief Check a finite nonnegative standard deviation. @param x Value in metres.
 * @return True when representable. */
bool nonnegative(double x) {return std::isfinite(x) && x>=0.0;}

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
    return nonnegative(b.orbit_clock_sigma_m) && nonnegative(b.zenith_tropo_sigma_m) &&
        nonnegative(b.zenith_iono_l1_sigma_m) && nonnegative(b.independent_bias_sigma_m);
}

/** @brief Check GPS code row identity. @param sat Satellite. @param signal Tracking code.
 * @return Supported GPS L1 C/A or L5 I/Q. */
bool supported(SatelliteId sat,SignalId signal) {
    return sat.constellation==Constellation::Gps && sat.number>=1 && sat.number<=32 &&
        (signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q);
}

}

/** @brief Evaluate a GPS code error budget from raw quality and elevation.
 * @param observation Raw code, reported sigma and CN0 in dB-Hz.
 * @param elevation_rad Elevation above local horizon in radians.
 * @param mode Locked orbit/clock mode.
 * @param policy Explicit tracking, elevation and residual error parameters.
 * @return Component standard deviations/loadings and quality diagnostics.
 * @note Hybrid takes the maximum of available estimates, not their sum.
 * No native product RMS is implicitly interpreted as a calibrated variance.
 */
CodeNoiseResult evaluate_code_noise(const GnssObservation& observation,double elevation_rad,
    ProductMode mode,const CodeNoisePolicy& policy) {
    CodeNoiseResult out;
    if(!supported(observation.satellite,observation.signal) || !observation.pseudorange_m.usable() ||
       !std::isfinite(elevation_rad) || elevation_rad < -kHalfPi || elevation_rad>kHalfPi ||
       !std::isfinite(policy.min_elevation_rad) || policy.min_elevation_rad<=0 ||
       policy.min_elevation_rad>kHalfPi || !nonnegative(policy.multipath_zenith_sigma_m) ||
       (mode!=ProductMode::Broadcast && mode!=ProductMode::Precise)) return out;
    out.elevation_rad=elevation_rad;
    const auto it=policy.signal_tracking.find(observation.signal);
    const auto& p=it==policy.signal_tracking.end()?policy.tracking:it->second;
    const auto& b=mode==ProductMode::Broadcast?policy.broadcast:policy.precise;
    if(!valid_tracking(p) || !valid_budget(b)) return out;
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
    double tracking=p.floor_m;
    if(out.used_receiver_sigma)
        tracking=std::max(tracking,p.receiver_scale* *observation.pseudorange_m.standard_deviation);
    if(out.used_cn0)
        tracking=std::max(tracking,p.cn0_reference_sigma_m*
            std::pow(10.0,(p.cn0_reference_dbhz-*observation.cn0_dbhz.value)/20.0));
    const auto f=carrier_frequency_hz(observation.signal,observation.frequency_channel);
    if(!f || *f<=0 || !std::isfinite(*f)) return out;
    const double mapping=1.0/std::sin(elevation_rad);
    const double gamma=std::pow(1575420000.0/ *f,2);
    CodeNoiseTerms terms{observation.satellite,observation.signal,tracking,
        policy.multipath_zenith_sigma_m*mapping,b.independent_bias_sigma_m,
        b.orbit_clock_sigma_m,b.zenith_tropo_sigma_m*mapping,
        b.zenith_iono_l1_sigma_m*mapping*gamma};
    if(!std::isfinite(terms.tracking_sigma_m) || !std::isfinite(terms.multipath_sigma_m) ||
       !std::isfinite(terms.tropo_loading_m) || !std::isfinite(terms.iono_loading_m)) {
        out.status=CodeNoiseStatus::NumericalFailure;return out;
    }
    out.status=CodeNoiseStatus::Success;out.terms=terms;return out;
}

/** @brief Evaluate a selected code row using its current link geometry.
 * @param link Product-selected observation with compatible ECEF geometry.
 * @param policy Noise policy. @return Noise result or invalid geometry.
 */
CodeNoiseResult evaluate_link_code_noise(const EpochProductLink& link,const CodeNoisePolicy& policy) {
    if(!link.request.required.code) return {};
    try {
        if(const auto* g=std::get_if<PreciseLinkGeometry>(&link.geometry)) {
            const auto receiver=atlas::ecef_to_geodetic(g->link.antenna.position_ecef_m);
            return evaluate_code_noise(link.request.observation,
                look_angles(receiver,g->link.line_of_sight_ecef).elevation_rad,ProductMode::Precise,policy);
        }
        const auto& g=std::get<GpsSignalGeometry>(link.geometry);
        const auto receiver=atlas::ecef_to_geodetic(g.antenna.position_ecef_m);
        return evaluate_code_noise(link.request.observation,
            look_angles(receiver,g.line_of_sight_ecef).elevation_rad,ProductMode::Broadcast,policy);
    } catch(const std::invalid_argument&) {return {};}
      catch(const std::runtime_error&) {return {};}
}

/** @brief Assemble diagonal independent noise and satellite common-source covariance.
 * @param rows Ordered code error budgets. @return Full covariance in m squared or absence.
 * @note R = D + B B^T, with one unit-variance latent error per satellite and source.
 */
std::optional<Eigen::MatrixXd> assemble_code_covariance(const std::vector<CodeNoiseTerms>& rows) {
    if(rows.empty()) return std::nullopt;
    const auto n=static_cast<Eigen::Index>(rows.size());
    Eigen::MatrixXd R=Eigen::MatrixXd::Zero(n,n);
    std::set<std::pair<SatelliteId,SignalId>> seen;
    for(Eigen::Index i=0;i<n;++i) {
        const auto& a=rows[static_cast<std::size_t>(i)];
        if(!supported(a.satellite,a.signal) || !seen.emplace(a.satellite,a.signal).second ||
           !nonnegative(a.tracking_sigma_m) || !nonnegative(a.external_independent_sigma_m) ||
           !nonnegative(a.multipath_sigma_m) || !nonnegative(a.independent_bias_sigma_m) ||
           !nonnegative(a.orbit_clock_loading_m) || !nonnegative(a.tropo_loading_m) ||
           !nonnegative(a.iono_loading_m)) return std::nullopt;
        const double independent=a.tracking_sigma_m*a.tracking_sigma_m+
            a.multipath_sigma_m*a.multipath_sigma_m+a.independent_bias_sigma_m*a.independent_bias_sigma_m+
            a.external_independent_sigma_m*a.external_independent_sigma_m;
        if(!std::isfinite(independent) || independent<=0.0) return std::nullopt;
        R(i,i)=independent;
        for(Eigen::Index j=0;j<=i;++j) {
            const auto& b=rows[static_cast<std::size_t>(j)];
            if(!(a.satellite==b.satellite)) continue;
            const double common=a.orbit_clock_loading_m*b.orbit_clock_loading_m+
                a.tropo_loading_m*b.tropo_loading_m+a.iono_loading_m*b.iono_loading_m;
            R(i,j)+=common;
            R(j,i)=R(i,j);
        }
    }
    if(!R.allFinite()) return std::nullopt;
    return R;
}

}
