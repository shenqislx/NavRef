#include "navref/gnss/precise_products.hpp"
#include "navref/math/physical_constants.hpp"

#include <Eigen/Geometry>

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

/** @brief Rotate ECEF node to fixed query axes. @param p Position.
 * @param dt Node time minus query time in seconds. @return Rotated position. */
Eigen::Vector3d rotate_node(const Eigen::Vector3d& p,double dt) {
    return Eigen::AngleAxisd(kWgs84EarthRotationRadps*dt,Eigen::Vector3d::UnitZ())*p;
}

/** @brief Append a distinct source identity. @param ids Source list.
 * @param id Source. */
void append_source(std::vector<std::string>& ids,const std::string& id) {
    if(std::find(ids.begin(),ids.end(),id)==ids.end()) ids.push_back(id);
}

/** @brief Test an orbit source boundary with independent local polynomial fits.
 * @param samples Ordered orbit series. @param index Index of right node.
 * @param policy Seam residual threshold and gap limit.
 * @param products Native sources. @param satellite Satellite identity.
 * @return True if nearby overlap agrees or a two-sided leave-one-out fit agrees.
 * @note Without overlap, require five valid nodes on either side of the target;
 * this numerical screen does not prove physical product compatibility. */
bool orbit_seam_valid(const OrbitSeries& samples,std::size_t index,
                      const PreciseInterpolationPolicy& policy,
                      const std::vector<Sp3Data>& products,SatelliteId satellite) {
    const auto left_id=samples[index-1].source_id,right_id=samples[index].source_id;
    const OrbitSeries* left_series=nullptr;
    const OrbitSeries* right_series=nullptr;
    for(const auto& product:products) {
        const auto it=product.satellites.find(satellite);
        if(it==product.satellites.end()) continue;
        if(product.source_id==left_id) left_series=&it->second;
        if(product.source_id==right_id) right_series=&it->second;
    }
    if(left_series && right_series) {
        std::size_t matches=0;
        for(const auto& a:*left_series) {
            if(std::abs(elapsed(a.time,samples[index].time))>4*products.front().interval_s ||
               !a.position_ecef_m || a.maneuver || a.predicted) continue;
            const auto b=std::lower_bound(right_series->begin(),right_series->end(),a.time,
                [](const auto& sample,GnssTime time){return sample.time<time;});
            if(b!=right_series->end() && b->time==a.time && b->position_ecef_m &&
               !b->maneuver && !b->predicted &&
               (*a.position_ecef_m-*b->position_ecef_m).norm()<=policy.overlap_position_tolerance_m)
                ++matches;
        }
        if(matches>=2) return true;
    }
    constexpr std::size_t half=5;
    if(index<half || index+half>=samples.size()) return false;
    const auto& target=samples[index];
    if(!target.position_ecef_m || target.maneuver || target.predicted) return false;
    std::vector<std::size_t> nodes;
    for(std::size_t i=index-half;i<=index+half;++i) {
        const auto& node=samples[i];
        if(!node.position_ecef_m || node.maneuver || node.predicted ||
           (i<index && node.source_id!=left_id) ||
           (i>=index && node.source_id!=right_id) ||
           (i>index-half &&
            (elapsed(node.time,samples[i-1].time)>policy.max_orbit_gap_s ||
             std::abs(elapsed(node.time,samples[i-1].time)-products.front().interval_s)>1e-6)))
            return false;
        if(i!=index) nodes.push_back(i);
    }
    Eigen::Vector3d estimate=Eigen::Vector3d::Zero();
    for(auto i:nodes) {
        const auto ti=elapsed(samples[i].time,target.time);
        double weight=1;
        for(auto j:nodes) {
            if(i==j) continue;
            const auto tj=elapsed(samples[j].time,target.time);
            weight*= -tj/(ti-tj);
        }
        estimate+=weight*rotate_node(*samples[i].position_ecef_m,ti);
    }
    return estimate.allFinite() &&
        (estimate-*target.position_ecef_m).norm()<=policy.max_orbit_seam_residual_m;
}

/** @brief Interpolate a local ECEF polynomial and its first two analytic derivatives.
 * @param product Native SP3 data. @param samples One satellite series.
 * @param time Query GPST. @param policy Interpolation limits.
 * @param output Result on success.
 * @param products Native sources. @param satellite Satellite identity.
 * @param product_set_id Immutable series identity. @param context Optional fixed stencil.
 * @return Explicit interpolation status.
 * @note Nodes are scaled relative to the query epoch. Optional rotation to fixed
 * query axes improves polynomial conditioning. No extrapolation, missing nodes
 * or flagged maneuver/prediction. Derivatives are ECEF
 * coordinate derivatives, not inertial velocities. */
PreciseStatus interpolate_orbit(const Sp3Data& product,const OrbitSeries& samples,
                               GnssTime time,const PreciseInterpolationPolicy& policy,
                               std::optional<PreciseOrbit>& output,
                               const std::vector<Sp3Data>& products,SatelliteId satellite,
                               const std::string& product_set_id,
                               const std::optional<OrbitInterpolationContext>& context) {
    const auto n=policy.orbit_nodes;
    if(samples.size()<n) return PreciseStatus::InsufficientNodes;
    const auto upper=std::lower_bound(samples.begin(),samples.end(),time,
        [](const auto& sample,GnssTime t){return sample.time<t;});
    const auto index=static_cast<std::size_t>(upper-samples.begin());
    const auto left=index>n/2?index-n/2:0;
    auto start=std::min(left,samples.size()-n);
    if(context) {
        if(!(context->satellite==satellite) || context->product_set_id!=product_set_id ||
           context->rotated!=policy.rotate_orbit_nodes || context->nodes.size()!=n)
            return PreciseStatus::IncompatibleProducts;
        const auto first=std::lower_bound(samples.begin(),samples.end(),context->nodes.front().first,
            [](const auto& sample,GnssTime t){return sample.time<t;});
        start=static_cast<std::size_t>(first-samples.begin());
        if(start>samples.size()-n) return PreciseStatus::IncompatibleProducts;
        for(std::size_t i=0;i<n;++i)
            if(samples[start+i].time!=context->nodes[i].first ||
               samples[start+i].source_id!=context->nodes[i].second)
                return PreciseStatus::IncompatibleProducts;
    }
    OrbitInterpolationContext selected{satellite,product_set_id,policy.rotate_orbit_nodes,{}};
    std::vector<double> nodes(n);
    std::vector<Eigen::Vector3d> coefficient(n);
    const double scale=product.interval_s;
    std::vector<std::string> sources;
    std::array<std::optional<double>,3> sigma{};
    std::array<bool,3> complete{true,true,true};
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
        if(i>0 && sample.source_id!=samples[start+i-1].source_id &&
           !orbit_seam_valid(samples,start+i,policy,products,satellite)) return PreciseStatus::IncompatibleProducts;
        append_source(sources,sample.source_id);
        selected.nodes.emplace_back(sample.time,sample.source_id);
        for(std::size_t j=0;j<3;++j) {
            if(!sample.position_sigma_m[j]) complete[j]=false;
            else sigma[j]=std::max(sigma[j].value_or(0.0),*sample.position_sigma_m[j]);
        }
        coefficient[i]=policy.rotate_orbit_nodes?
            rotate_node(*sample.position_ecef_m,nodes[i]*scale):*sample.position_ecef_m;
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
    if(policy.rotate_orbit_nodes) {
        const Eigen::Vector3d omega(0,0,kWgs84EarthRotationRadps);
        ddp=(ddp-2*omega.cross(dp)+omega.cross(omega.cross(p))).eval();
        dp=(dp-omega.cross(p)).eval();
    }
    for(std::size_t j=0;j<3;++j) if(!complete[j]) sigma[j].reset();
    if(!p.allFinite() || !dp.allFinite() || !ddp.allFinite() || p.norm()<=0) {
        return PreciseStatus::NumericalFailure;
    }
    output=PreciseOrbit{p,dp,ddp,samples[start].time,samples[start+n-1].time,
                        sources.front(),product.frame,sources,sigma,std::move(selected)};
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
        if(p->clock_event && p->time>first) return true;
    }
    return false;
}

/** @brief Identify a reference-group transition within a segment.
 * @param data CLK source metadata. @param a Segment start. @param b Segment end.
 * @return True if a declared reference interval boundary is crossed. */
bool crosses_reference(const ClockData& data,GnssTime a,GnssTime b) {
    for(const auto& group:data.metadata.reference_groups) {
        if((group.first && *group.first>a && *group.first<=b) ||
           (group.last && *group.last>=a && *group.last<b)) return true;
    }
    return false;
}

/** @brief Locate source metadata by unique source ID. @param products Files.
 * @param id Source ID. @return Source metadata. */
const ClockData& clock_source(const std::vector<ClockData>& products,const std::string& id) {
    const auto it=std::find_if(products.begin(),products.end(),
        [&id](const auto& p){return p.source_id==id;});
    if(it==products.end()) throw std::logic_error("Unknown CLK source");
    return *it;
}

/** @brief Validate a CLK segment, distinguishing a drift trend from a jump.
 * @param samples Clock samples. @param index Left endpoint index.
 * @param policy Clock limits. @param compatibility Caller-certified product series.
 * @param products Clock source metadata. @param orbit_samples SP3 event data.
 * @return Segment eligibility. */
PreciseStatus clock_segment(const ClockSeries& samples,std::size_t index,
    const PreciseInterpolationPolicy& policy,const CompatibleProductSet& compatibility,
    const std::vector<ClockData>& products,const OrbitSeries* orbit_samples) {
    const auto& a=samples[index];
    const auto& b=samples[index+1];
    const double dt=elapsed(b.time,a.time);
    if(!positive(dt) || dt>policy.max_clock_gap_s) return PreciseStatus::Gap;
    const bool seam=a.source_id!=b.source_id;
    if(seam && (compatibility.id.empty() || !compatibility.allow_cross_file_clock)) return PreciseStatus::IncompatibleProducts;
    if(!seam && crosses_reference(clock_source(products,a.source_id),a.time,b.time))
        return PreciseStatus::ClockReferenceBoundary;
    if(orbit_samples && overlaps_clock_event(*orbit_samples,a.time,b.time))
        return PreciseStatus::ClockEvent;
    const double difference=b.bias_s-a.bias_s;
    if(!std::isfinite(difference)) return PreciseStatus::NumericalFailure;
    if(std::abs(difference)>policy.max_clock_jump_s) return PreciseStatus::ClockJump;
    std::vector<double> trends;
    const auto trend=[&](std::size_t i) {
        const auto& x=samples[i];
        const auto& y=samples[i+1];
        const double gap=elapsed(y.time,x.time);
        if(x.source_id==y.source_id && positive(gap) && gap<=policy.max_clock_gap_s &&
           !crosses_reference(clock_source(products,x.source_id),x.time,y.time) &&
           (!orbit_samples || !overlaps_clock_event(*orbit_samples,x.time,y.time)) &&
           std::abs(y.bias_s-x.bias_s)<=policy.max_clock_jump_s)
            trends.push_back((y.bias_s-x.bias_s)/gap);
    };
    if(index>0) trend(index-1);
    if(index+2<samples.size()) trend(index+1);
    if(seam && trends.size()!=2) return PreciseStatus::IncompatibleProducts;
    if(!trends.empty()) {
        /* A jump can contaminate one adjacent segment: accept if either eligible
         * trend explains the current interval; at a seam require both. */
        const auto residual=[&](double rate){
            return std::abs(difference-rate*dt)<=policy.max_clock_prediction_residual_s;
        };
        if(seam?!std::all_of(trends.begin(),trends.end(),residual):
                !std::any_of(trends.begin(),trends.end(),residual))
            return PreciseStatus::ClockJump;
    }
    return PreciseStatus::Success;
}

/** @brief Evaluate native CLK bias and independently available segment derivative.
 * @param samples Ordered clock samples. @param time Query epoch.
 * @param policy Clock limits. @param compatibility Product compatibility.
 * @param products Source metadata. @param orbit_samples SP3 event data.
 * @param result In/out native result with separate bias and drift statuses. */
void interpolate_clock(const ClockSeries& samples,GnssTime time,
    const PreciseInterpolationPolicy& policy,const CompatibleProductSet& compatibility,
    const std::vector<ClockData>& products,const OrbitSeries* orbit_samples,
    PreciseStateResult& result) {
    const auto it=std::lower_bound(samples.begin(),samples.end(),time,
        [](const auto& sample,GnssTime t){return sample.time<t;});
    const auto index=static_cast<std::size_t>(it-samples.begin());
    const bool exact=it!=samples.end() && it->time==time;
    if(exact) {
        result.clock=PreciseClock{it->bias_s,std::nullopt,it->sigma_s,time,time,
                                   it->source_id,{it->source_id}};
        result.clock_status=PreciseStatus::Success;
    }
    if(samples.size()<2) {
        result.clock_drift_status=PreciseStatus::InsufficientNodes;
        if(!exact) result.clock_status=result.clock_drift_status;
        return;
    }
    std::size_t left=exact && index+1<samples.size()?index:index-1;
    auto status=clock_segment(samples,left,policy,compatibility,products,orbit_samples);
    if(exact && status!=PreciseStatus::Success && index>0 && left==index) {
        const auto alternate=clock_segment(samples,index-1,policy,compatibility,products,orbit_samples);
        if(alternate==PreciseStatus::Success) {left=index-1;status=alternate;}
    }
    result.clock_drift_status=status;
    if(status!=PreciseStatus::Success) {
        if(!exact) result.clock_status=status;
        return;
    }
    const auto& a=samples[left];
    const auto& b=samples[left+1];
    const double dt=elapsed(b.time,a.time);
    const double alpha=elapsed(time,a.time)/dt;
    const double bias=(1-alpha)*a.bias_s+alpha*b.bias_s;
    const double drift=(b.bias_s-a.bias_s)/dt;
    std::optional<double> sigma;
    if(alpha==0) sigma=a.sigma_s;
    else if(alpha==1) sigma=b.sigma_s;
    else if(a.sigma_s && b.sigma_s) sigma=(1-alpha)* *a.sigma_s+alpha* *b.sigma_s;
    if(!std::isfinite(bias) || !std::isfinite(drift) ||
       (sigma && !std::isfinite(*sigma))) {
        result.clock_drift_status=PreciseStatus::NumericalFailure;
        if(!exact) result.clock_status=result.clock_drift_status;
        return;
    }
    std::vector<std::string> ids{a.source_id};
    append_source(ids,b.source_id);
    result.clock=PreciseClock{exact?it->bias_s:bias,drift,sigma,a.time,b.time,
                               exact?it->source_id:a.source_id,ids};
    result.clock_status=PreciseStatus::Success;
}

/** @brief Sort and merge overlapping source samples after conflict checks.
 * @param samples Combined series. @param merge Equal-epoch merge function.
 * @return Ordered unique samples; first valid compatible source wins. */
template<class Sample,class Merge>
std::vector<Sample> merge_series(std::vector<Sample> samples,Merge merge) {
    std::stable_sort(samples.begin(),samples.end(),
        [](const auto& a,const auto& b){return a.time<b.time;});
    std::vector<Sample> result;
    for(auto& sample:samples) {
        if(!result.empty() && sample.time==result.back().time) merge(result.back(),sample);
        else result.push_back(std::move(sample));
    }
    return result;
}

}

/**
 * @brief Own ordered SP3 and CLK source lists and validate structural metadata.
 * @param orbits SP3 products in explicit precedence order.
 * @param clocks CLK products in explicit precedence order.
 * @param policy Local interpolation order and rejection limits.
 * @param compatibility Explicit homogeneous-product attestation for multi-file input.
 * @throws std::invalid_argument For invalid series or policy.
 * @note This native-data layer does not certify clock/bias datum, antenna reference
 * or full clock/bias compatibility. Compatible inputs are indexed across files.
 */
PreciseProducts::PreciseProducts(std::vector<Sp3Data> orbits,std::vector<ClockData> clocks,
                                 PreciseInterpolationPolicy policy,
                                 CompatibleProductSet compatibility)
    :orbits_(std::move(orbits)),clocks_(std::move(clocks)),policy_(policy),
     compatibility_(std::move(compatibility)) {
    if(orbits_.empty() || clocks_.empty() || policy_.orbit_nodes<3 ||
       policy_.orbit_nodes>11 || policy_.orbit_nodes%2==0 ||
       !positive(policy_.max_orbit_gap_s) || !positive(policy_.max_clock_gap_s) ||
       !positive(policy_.max_clock_jump_s) ||
       !positive(policy_.max_clock_prediction_residual_s) ||
       !positive(policy_.overlap_position_tolerance_m) ||
       !positive(policy_.overlap_clock_tolerance_s) ||
       !positive(policy_.max_orbit_seam_residual_m) ||
       ((orbits_.size()>1 || clocks_.size()>1) && compatibility_.id.empty())) {
        throw std::invalid_argument("Invalid precise interpolation policy or inputs");
    }
    std::vector<std::string> orbit_sources,clock_sources;
    for(const auto& p:orbits_) {
        if(p.source_id.empty() || p.frame.empty() || p.agency.empty() ||
           !positive(p.interval_s) || p.satellites.empty() ||
           p.frame!=orbits_.front().frame || p.agency!=orbits_.front().agency ||
           p.orbit_type!=orbits_.front().orbit_type || p.interval_s!=orbits_.front().interval_s ||
           std::find(orbit_sources.begin(),orbit_sources.end(),p.source_id)!=orbit_sources.end()) {
            throw std::invalid_argument("Invalid SP3 metadata");
        }
        orbit_sources.push_back(p.source_id);
        for(const auto& entry:p.satellites) {
            if(!gps_satellite(entry.first)) throw std::invalid_argument("Unsupported SP3 satellite");
            validate_series(entry.second,p.source_id);
            for(const auto& sample:entry.second) {
                if(sample.position_ecef_m && !sample.position_ecef_m->allFinite())
                    throw std::invalid_argument("Nonfinite SP3 position");
                for(const auto& sigma:sample.position_sigma_m)
                    if(sigma && (!std::isfinite(*sigma) || *sigma<0))
                        throw std::invalid_argument("Invalid SP3 sigma");
            }
            auto& series=orbit_index_[entry.first];
            series.insert(series.end(),entry.second.begin(),entry.second.end());
        }
    }
    for(const auto& p:clocks_) {
        const auto& first=clocks_.front();
        if(p.source_id.empty() || p.satellites.empty() ||
           p.assumed_gps_time!=first.assumed_gps_time ||
           p.metadata.analysis_center!=first.metadata.analysis_center ||
           p.metadata.observation_types!=first.metadata.observation_types ||
           p.metadata.dcbs_applied!=first.metadata.dcbs_applied ||
           p.metadata.pcvs_applied!=first.metadata.pcvs_applied ||
           std::find(clock_sources.begin(),clock_sources.end(),p.source_id)!=clock_sources.end())
            throw std::invalid_argument("Incompatible CLK metadata");
        clock_sources.push_back(p.source_id);
        for(const auto& entry:p.satellites) {
            if(!gps_satellite(entry.first)) throw std::invalid_argument("Unsupported CLK satellite");
            validate_series(entry.second,p.source_id);
            for(const auto& s:entry.second) {
                if(!std::isfinite(s.bias_s) ||
                   (s.sigma_s && (!std::isfinite(*s.sigma_s) || *s.sigma_s<0))) {
                    throw std::invalid_argument("Invalid CLK sample");
                }
            }
            auto& series=clock_index_[entry.first];
            series.insert(series.end(),entry.second.begin(),entry.second.end());
        }
    }
    for(auto& entry:orbit_index_) {
        entry.second=merge_series(std::move(entry.second),[this](auto& a,const auto& b){
            if(a.position_ecef_m && b.position_ecef_m &&
               (*a.position_ecef_m-*b.position_ecef_m).norm()>policy_.overlap_position_tolerance_m)
                throw std::invalid_argument("Conflicting SP3 overlap");
            if(!a.position_ecef_m && b.position_ecef_m) {
                const bool event=a.clock_event, maneuver=a.maneuver;
                a=b;
                a.clock_event=a.clock_event || event;
                a.maneuver=a.maneuver || maneuver;
            } else {
                a.clock_event=a.clock_event || b.clock_event;
                a.maneuver=a.maneuver || b.maneuver;
                if(a.predicted && !b.predicted && b.position_ecef_m) {
                    const bool event=a.clock_event, maneuver=a.maneuver;
                    a=b;
                    a.clock_event=event;
                    a.maneuver=maneuver;
                }
            }
        });
    }
    for(auto& entry:clock_index_) {
        entry.second=merge_series(std::move(entry.second),[this](auto& a,const auto& b){
            if(std::abs(a.bias_s-b.bias_s)>policy_.overlap_clock_tolerance_s)
                throw std::invalid_argument("Conflicting CLK overlap");
        });
    }
}

/** @brief Evaluate native orbit with optional locked interpolation nodes.
 * @param satellite Satellite identity. @param time GPST query.
 * @param context Previously selected local polynomial context, if any.
 * @return Orbit status and provenance; never extrapolate or silently reselect. */
PreciseOrbitResult PreciseProducts::evaluate_orbit(SatelliteId satellite,GnssTime time,
    const std::optional<OrbitInterpolationContext>& context) const {
    PreciseOrbitResult result{PreciseStatus::MissingSatellite,std::nullopt};
    const auto it=orbit_index_.find(satellite);
    if(it==orbit_index_.end()) return result;
    result.status=PreciseStatus::OutsideCoverage;
    if(covers(it->second,time))
        result.status=interpolate_orbit(orbits_.front(),it->second,time,policy_,result.orbit,
            orbits_,satellite,compatibility_.id,context);
    return result;
}

/** @brief Evaluate only native CLK and its independently available derivative.
 * @param satellite Satellite identity. @param time GPST query.
 * @return Clock bias/drift statuses and native provenance. */
PreciseClockResult PreciseProducts::evaluate_clock(SatelliteId satellite,GnssTime time) const {
    PreciseStateResult result{PreciseStatus::MissingSatellite,PreciseStatus::MissingSatellite,
        std::nullopt,std::nullopt,PreciseStatus::MissingSatellite};
    const auto clock=clock_index_.find(satellite);
    const auto orbit=orbit_index_.find(satellite);
    const OrbitSeries* orbit_samples=orbit==orbit_index_.end()?nullptr:&orbit->second;
    if(clock!=clock_index_.end()) {
        result.clock_status=result.clock_drift_status=PreciseStatus::OutsideCoverage;
        if(covers(clock->second,time))
            interpolate_clock(clock->second,time,policy_,compatibility_,clocks_,orbit_samples,result);
    }
    if(result.clock) {
        result.clock->satellite=satellite;
        result.clock->query_time=time;
        result.clock->datum=compatibility_.clock_datum;
    }
    return {result.clock_status,result.clock_drift_status,std::move(result.clock)};
}

/** @brief Screen every native CLK segment crossed between two queries.
 * @param satellite Satellite identity. @param first Earlier integer transmit GPST.
 * @param last Later integer transmit GPST. @return First unavailable/discontinuous
 * segment status, or Success. This is a product QC screen, not phase integrity. */
PreciseStatus PreciseProducts::clock_continuity(SatelliteId satellite,
    GnssTime first,GnssTime last) const {
    if(last<first) return PreciseStatus::OutsideCoverage;
    const auto it=clock_index_.find(satellite);
    if(it==clock_index_.end()) return PreciseStatus::MissingSatellite;
    const auto& samples=it->second;
    if(!covers(samples,first) || !covers(samples,last)) return PreciseStatus::OutsideCoverage;
    if(first==last) return evaluate_clock(satellite,first).status;
    const auto orbit=orbit_index_.find(satellite);
    const OrbitSeries* orbit_samples=orbit==orbit_index_.end()?nullptr:&orbit->second;
    auto node=std::lower_bound(samples.begin(),samples.end(),first,
        [](const auto& sample,GnssTime t){return sample.time<t;});
    if(node!=samples.begin() && node->time!=first) --node;
    for(auto i=static_cast<std::size_t>(node-samples.begin());
        i+1<samples.size() && samples[i].time<last;++i) {
        const auto status=clock_segment(samples,i,policy_,compatibility_,clocks_,orbit_samples);
        if(status!=PreciseStatus::Success) return status;
    }
    return PreciseStatus::Success;
}

/** @brief Evaluate native precise orbit and clock independently.
 * @param satellite Satellite identity. @param time GPST query.
 * @return Independent native products and availability statuses. */
PreciseStateResult PreciseProducts::evaluate(SatelliteId satellite,GnssTime time) const {
    auto orbit=evaluate_orbit(satellite,time);
    auto clock=evaluate_clock(satellite,time);
    return {orbit.status,clock.status,std::move(orbit.orbit),std::move(clock.clock),clock.drift_status};
}

}
