#include "navref/gnss/precise_products.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

using OrbitSeries = std::vector<PreciseOrbitSample>;
using ClockSeries = std::vector<PreciseClockSample>;

/** @brief Compute elapsed seconds without silently wrapping integer GPST.
 * @param a Later or earlier epoch. @param b Reference epoch.
 * @return Signed seconds or signed infinity on integer overflow. */
double elapsed(GnssTime a,GnssTime b) {
    try {
        return a.difference_seconds(b);
    } catch(const std::overflow_error&) {
        return a>b?std::numeric_limits<double>::infinity():
            -std::numeric_limits<double>::infinity();
    }
}

/** @brief Check a positive finite policy parameter. @param x Parameter.
 * @return True for finite positive values. */
bool positive(double x) {
    return std::isfinite(x) && x>0;
}

/** @brief Check GPS satellite identity. @param satellite Satellite.
 * @return True for GPS PRN 1–32. */
bool gps_satellite(SatelliteId satellite) {
    return satellite.constellation==Constellation::Gps &&
        satellite.number>=1 && satellite.number<=32;
}

/** @brief Validate a time-ordered product series and source identity.
 * @param samples Native samples. @param source Expected source ID.
 * @throws std::invalid_argument On invalid order or provenance. */
template<class Sample>
void validate_series(const std::vector<Sample>& samples,const std::string& source) {
    if(samples.empty()) throw std::invalid_argument("Empty precise series");
    for(std::size_t i=0;i<samples.size();++i) {
        if(samples[i].source_id!=source || (i>0 && samples[i].time<=samples[i-1].time)) {
            throw std::invalid_argument("Invalid precise series order or source");
        }
    }
}

/** @brief Determine whether an ordered series covers the requested epoch.
 * @param samples Series. @param time Query epoch. @return True for inclusive coverage. */
template<class Sample>
bool covers(const std::vector<Sample>& samples,GnssTime time) {
    return time>=samples.front().time && time<=samples.back().time;
}

/** @brief Interpolate a local ECEF polynomial and its first two analytic derivatives.
 * @param product Native SP3 data. @param samples One satellite series.
 * @param time Query GPST. @param policy Interpolation limits.
 * @param output Result on success.
 * @return Explicit interpolation status.
 * @note Nodes are scaled relative to the query epoch. No extrapolation, no
 * bridging missing records or maneuver/predicted nodes. Derivatives are ECEF
 * coordinate derivatives, not inertial velocities. */
PreciseStatus interpolate_orbit(const Sp3Data& product,const OrbitSeries& samples,
                               GnssTime time,const PreciseInterpolationPolicy& policy,
                               std::optional<PreciseOrbit>& output) {
    const auto n=policy.orbit_nodes;
    if(samples.size()<n) return PreciseStatus::InsufficientNodes;
    const auto upper=std::lower_bound(samples.begin(),samples.end(),time,
        [](const auto& sample,GnssTime t){return sample.time<t;});
    const auto index=static_cast<std::size_t>(upper-samples.begin());
    const auto left=index>n/2?index-n/2:0;
    const auto start=std::min(left,samples.size()-n);
    std::vector<double> nodes(n);
    std::vector<Eigen::Vector3d> coefficient(n);
    const double scale=product.interval_s;
    for(std::size_t i=0;i<n;++i) {
        const auto& sample=samples[start+i];
        if(sample.maneuver) return PreciseStatus::Maneuver;
        if(sample.predicted) return PreciseStatus::PredictedOrbit;
        if(!sample.position_ecef_m || !sample.position_ecef_m->allFinite() ||
           sample.position_ecef_m->norm()<=0) return PreciseStatus::InvalidOrbit;
        if(i>0) {
            const auto gap=elapsed(sample.time,samples[start+i-1].time);
            if(gap>policy.max_orbit_gap_s || std::abs(gap-scale)>1e-6) {
                return PreciseStatus::Gap;
            }
        }
        nodes[i]=elapsed(sample.time,time)/scale;
        if(!std::isfinite(nodes[i])) return PreciseStatus::NumericalFailure;
        coefficient[i]=*sample.position_ecef_m;
    }
    if(nodes.front()>0 || nodes.back()<0) return PreciseStatus::OutsideCoverage;
    for(std::size_t order=1;order<n;++order) {
        for(std::size_t i=n-1;i>=order;--i) {
            const double d=nodes[i]-nodes[i-order];
            if(!positive(d)) return PreciseStatus::NumericalFailure;
            coefficient[i]=((coefficient[i]-coefficient[i-1])/d).eval();
        }
    }
    Eigen::Vector3d p=coefficient.back();
    Eigen::Vector3d dp=Eigen::Vector3d::Zero(),ddp=Eigen::Vector3d::Zero();
    for(std::size_t i=n-1;i>0;--i) {
        const double x=-nodes[i-1];
        ddp=(x*ddp+2*dp).eval();
        dp=(x*dp+p).eval();
        p=(x*p+coefficient[i-1]).eval();
    }
    dp/=scale;
    ddp/=scale;
    ddp/=scale;
    if(!p.allFinite() || !dp.allFinite() || !ddp.allFinite() || p.norm()<=0) {
        return PreciseStatus::NumericalFailure;
    }
    output=PreciseOrbit{p,dp,ddp,samples[start].time,samples[start+n-1].time,
                        product.source_id,product.frame};
    return PreciseStatus::Success;
}

/** @brief Identify an SP3 clock event interval overlapping a CLK segment.
 * @param samples Selected orbit source's satellite series.
 * @param first CLK segment start. @param last CLK segment end.
 * @return True when a flagged event could lie inside the CLK segment.
 * @note SP3 event timing is only bounded by adjacent SP3 epochs. */
bool overlaps_clock_event(const OrbitSeries& samples,GnssTime first,GnssTime last) {
    const auto it=std::lower_bound(samples.begin(),samples.end(),first,
        [](const auto& sample,GnssTime t){return sample.time<t;});
    for(auto p=it;p!=samples.end();++p) {
        if(p!=samples.begin() && std::prev(p)->time>=last) break;
        if(p->clock_event && p->time>=first) return true;
    }
    return false;
}

/** @brief Linearly interpolate native clock bias and derive segment clock drift.
 * @param samples One satellite CLK series. @param time Query epoch.
 * @param policy Clock gap and jump thresholds.
 * @param orbit_samples Selected orbit samples for coarse event checks, if present.
 * @param output Result on success. @return Explicit interpolation status.
 * @note Exact interior nodes use the right derivative; final node uses left.
 * No clock extrapolation or implicit substitution of SP3 clock values. */
PreciseStatus interpolate_clock(const ClockSeries& samples,GnssTime time,
                               const PreciseInterpolationPolicy& policy,
                               const OrbitSeries* orbit_samples,
                               std::optional<PreciseClock>& output) {
    if(samples.size()<2) return PreciseStatus::InsufficientNodes;
    const auto upper=std::upper_bound(samples.begin(),samples.end(),time,
        [](GnssTime t,const auto& sample){return t<sample.time;});
    const auto b=upper==samples.end()?std::prev(upper):upper;
    const auto a=std::prev(b);
    const double dt=elapsed(b->time,a->time);
    if(!positive(dt) || dt>policy.max_clock_gap_s) return PreciseStatus::Gap;
    if(orbit_samples && overlaps_clock_event(*orbit_samples,a->time,b->time)) {
        return PreciseStatus::ClockEvent;
    }
    const double difference=b->bias_s-a->bias_s;
    if(!std::isfinite(difference)) return PreciseStatus::NumericalFailure;
    if(std::abs(difference)>policy.max_clock_jump_s) return PreciseStatus::ClockJump;
    const double alpha=elapsed(time,a->time)/dt;
    if(!std::isfinite(alpha) || alpha<0 || alpha>1) return PreciseStatus::OutsideCoverage;
    const double bias=(1-alpha)*a->bias_s+alpha*b->bias_s;
    const double drift=difference/dt;
    std::optional<double> sigma;
    if(alpha==0) sigma=a->sigma_s;
    else if(alpha==1) sigma=b->sigma_s;
    else if(a->sigma_s && b->sigma_s) sigma=(1-alpha)* *a->sigma_s+alpha* *b->sigma_s;
    if(!std::isfinite(bias) || !std::isfinite(drift) ||
        (sigma && !std::isfinite(*sigma))) return PreciseStatus::NumericalFailure;
    output=PreciseClock{bias,drift,sigma,a->time,b->time,a->source_id};
    return PreciseStatus::Success;
}

}

/**
 * @brief Own ordered SP3 and CLK source lists and validate structural metadata.
 * @param orbits SP3 products in explicit precedence order.
 * @param clocks CLK products in explicit precedence order.
 * @param policy Local interpolation order and rejection limits.
 * @throws std::invalid_argument For invalid series or policy.
 * @note This native-data layer does not certify clock/bias datum, antenna reference
 * or cross-product compatibility. Source selection does not splice files.
 */
PreciseProducts::PreciseProducts(std::vector<Sp3Data> orbits,std::vector<ClockData> clocks,
                                 PreciseInterpolationPolicy policy)
    :orbits_(std::move(orbits)),clocks_(std::move(clocks)),policy_(policy) {
    if(orbits_.empty() || clocks_.empty() || policy_.orbit_nodes<3 ||
       policy_.orbit_nodes>11 || policy_.orbit_nodes%2==0 ||
       !positive(policy_.max_orbit_gap_s) || !positive(policy_.max_clock_gap_s) ||
       !positive(policy_.max_clock_jump_s)) {
        throw std::invalid_argument("Invalid precise interpolation policy or inputs");
    }
    for(const auto& p:orbits_) {
        if(p.source_id.empty() || p.frame.empty() || p.agency.empty() ||
           !positive(p.interval_s) || p.satellites.empty()) {
            throw std::invalid_argument("Invalid SP3 metadata");
        }
        for(const auto& entry:p.satellites) {
            if(!gps_satellite(entry.first)) throw std::invalid_argument("Unsupported SP3 satellite");
            validate_series(entry.second,p.source_id);
        }
    }
    for(const auto& p:clocks_) {
        if(p.source_id.empty() || p.satellites.empty()) throw std::invalid_argument("Invalid CLK metadata");
        for(const auto& entry:p.satellites) {
            if(!gps_satellite(entry.first)) throw std::invalid_argument("Unsupported CLK satellite");
            validate_series(entry.second,p.source_id);
            for(const auto& s:entry.second) {
                if(!std::isfinite(s.bias_s) ||
                   (s.sigma_s && (!std::isfinite(*s.sigma_s) || *s.sigma_s<0))) {
                    throw std::invalid_argument("Invalid CLK sample");
                }
            }
        }
    }
}

/**
 * @brief Evaluate native precise ECEF orbit and CLK independently.
 * @param satellite GPS satellite identity. @param time Physical GPST query.
 * @return Per-product statuses and native interpolated values with source brackets.
 * @note First covering file wins, including if its interpolation fails. No silent
 * lower-priority retry, cross-file interpolation, relativity correction, antenna
 * shift, broadcast fallback or claim of a complete observation-model clock.
 */
PreciseStateResult PreciseProducts::evaluate(SatelliteId satellite,GnssTime time) const {
    PreciseStateResult result{PreciseStatus::MissingSatellite,PreciseStatus::MissingSatellite,
                             std::nullopt,std::nullopt};
    const OrbitSeries* selected_orbit=nullptr;
    for(const auto& p:orbits_) {
        const auto found=p.satellites.find(satellite);
        if(found==p.satellites.end()) continue;
        result.orbit_status=PreciseStatus::OutsideCoverage;
        if(!covers(found->second,time)) continue;
        selected_orbit=&found->second;
        result.orbit_status=interpolate_orbit(p,*selected_orbit,time,policy_,result.orbit);
        break;
    }
    for(const auto& p:clocks_) {
        const auto found=p.satellites.find(satellite);
        if(found==p.satellites.end()) continue;
        result.clock_status=PreciseStatus::OutsideCoverage;
        if(!covers(found->second,time)) continue;
        result.clock_status=interpolate_clock(found->second,time,policy_,
                                              selected_orbit,result.clock);
        break;
    }
    return result;
}

}
