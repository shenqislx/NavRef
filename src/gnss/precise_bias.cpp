#include "navref/gnss/precise_bias.hpp"

#include <Eigen/QR>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <set>
#include <stdexcept>
#include <tuple>

namespace navref::gnss {
namespace {

constexpr double kNsToM=kSpeedOfLightMps*1e-9;
using Bound=std::optional<GnssTime>;
using Records=std::vector<const BiasRecord*>;

struct LinearBias { double value; double rate; };

/** @brief Resolve an exact GPS code frequency. @param code RINEX code.
 * @return Carrier frequency in Hz, or absence. */
std::optional<double> code_frequency(const std::string& code) {
    if(code.size()!=3 || code[0]!='C') return std::nullopt;
    const auto tracking=code[2];
    if(code[1]=='1' && std::string("CSLXPWYMN").find(tracking)!=std::string::npos)
        return 1575420000.0;
    if(code[1]=='2' && std::string("CDSLXPWYMN").find(tracking)!=std::string::npos)
        return 1227600000.0;
    if(code[1]=='5' && std::string("IQX").find(tracking)!=std::string::npos)
        return 1176450000.0;
    return std::nullopt;
}

/** @brief Compute signed IF coefficient. @param a First frequency.
 * @param b Second frequency. @return First coefficient. */
double if_alpha(double a,double b) { return a*a/(a*a-b*b); }

/** @brief Evaluate native linear record at an epoch. @param r Record.
 * @param time Epoch. @return Value in ns and rate in ns/s. */
LinearBias evaluate_record(const BiasRecord& r,GnssTime time) {
    const double rate=r.slope.value_or(0.0);
    if(rate==0.0) return {r.estimate,0.0};
    double dt=0;
    if(r.valid_from && r.valid_until)
        dt=time.difference_seconds(*r.valid_from)-
            0.5*r.valid_until->difference_seconds(*r.valid_from);
    else if(r.valid_from) dt=time.difference_seconds(*r.valid_from);
    else if(r.valid_until) dt=time.difference_seconds(*r.valid_until);
    else throw std::invalid_argument("Undefined bias slope reference");
    return {r.estimate+rate*dt,rate};
}

/** @brief Check a linear discrepancy over a stable interval. @param d Value/rate.
 * @param t Anchor epoch. @param from Optional lower bound. @param until Optional
 * upper bound. @param tolerance Absolute ns tolerance. @return Agreement.
 * @note Unbounded intervals with nonzero discrepancy slope cannot be certified. */
bool agrees(LinearBias d,GnssTime t,Bound from,Bound until,double tolerance) {
    if(!std::isfinite(d.value) || !std::isfinite(d.rate)) return false;
    if((!from || !until) && std::abs(d.rate)>1e-15) return false;
    return (!from || std::abs(d.value+d.rate*from->difference_seconds(t))<=tolerance) &&
        (!until || std::abs(d.value+d.rate*until->difference_seconds(t))<=tolerance) &&
        std::abs(d.value)<=tolerance;
}

/** @brief Compare declared precise clock datum and provenance. @param b Binding.
 * @param c Native clock. @param sat Satellite. @param t Epoch. @return Match. */
bool compatible(const ClockBiasBinding& b,const PreciseClock& c,SatelliteId sat,GnssTime t) {
    const auto allowed=[&](const std::string& id){
        return std::find(b.clock_source_ids.begin(),b.clock_source_ids.end(),id)!=b.clock_source_ids.end();
    };
    return c.satellite==sat && c.query_time && *c.query_time==t &&
        c.first_epoch<=t && t<=c.last_epoch && std::isfinite(c.bias_s) &&
        c.datum && c.datum->datum_id==b.datum_id &&
        c.datum->product_family==b.product_family &&
        c.datum->reference1==b.reference1 && c.datum->reference2==b.reference2 &&
        !c.source_ids.empty() && allowed(c.source_id) &&
        std::find(c.source_ids.begin(),c.source_ids.end(),c.source_id)!=c.source_ids.end() &&
        std::all_of(c.source_ids.begin(),c.source_ids.end(),allowed);
}

/** @brief Check whether a native ISB refers to the bound IF pair.
 * @param r Record. @param b Binding. @return True for either order. */
bool reference_isb(const BiasRecord& r,const ClockBiasBinding& b) {
    return r.kind==BiasKind::Isb &&
        ((r.obs1==b.reference1 && r.obs2==b.reference2) ||
         (r.obs1==b.reference2 && r.obs2==b.reference1));
}

/** @brief Return an unavailable result. @param status Failure category.
 * @return Result without bias. */
PreciseBiasResult unavailable(PreciseBiasStatus status) { return {status,std::nullopt}; }

/** @brief Resolve one target over an immutable active-record interval.
 * @param product Product provenance. @param b Datum binding. @param active Records.
 * @param satellite Target satellite. @param target Exact observation code.
 * @param t Anchor. @param from Lower interval bound. @param until Upper interval bound.
 * @return Cached linear bias or explicit unavailable status. */
PreciseBiasResult resolve(const BiasSinexData& product,const ClockBiasBinding& b,
    const Records& active,SatelliteId satellite,const std::string& target,
    GnssTime t,Bound from,Bound until) {
    const auto f1=*code_frequency(b.reference1),f2=*code_frequency(b.reference2);
    const double alpha=if_alpha(f1,f2),beta=1-alpha;
    const double tol=b.consistency_tolerance_ns;
    Records used;
    std::string svn;
    const auto include=[&](const BiasRecord* r) {
        if(r->scope==BiasScope::Satellite) {
            if(svn.empty()) svn=r->svn;
            if(svn!=r->svn) return false;
        }
        used.push_back(r);
        return true;
    };
    LinearBias v{};
    bool verified=false;
    for(auto r:active) {
        if(reference_isb(*r,b)) {
            if(!include(r) || !agrees(evaluate_record(*r,t),t,from,until,tol))
                return unavailable(PreciseBiasStatus::ConflictingBias);
            verified=true;
        }
    }
    if(product.mode==BiasMode::Absolute) {
        std::map<std::string,LinearBias> values;
        for(auto r:active) {
            if(r->scope!=BiasScope::Satellite || r->kind!=BiasKind::Osb ||
               (r->obs1!=target && r->obs1!=b.reference1 && r->obs1!=b.reference2)) continue;
            if(!include(r) || values.count(r->obs1))
                return unavailable(PreciseBiasStatus::ConflictingBias);
            values.emplace(r->obs1,evaluate_record(*r,t));
        }
        if(!values.count(target)) return unavailable(PreciseBiasStatus::MissingBias);
        if(values.count(b.reference1) && values.count(b.reference2)) {
            const auto a=values.at(b.reference1),c=values.at(b.reference2);
            if(!agrees({alpha*a.value+beta*c.value,alpha*a.rate+beta*c.rate},
                       t,from,until,tol))
                return unavailable(PreciseBiasStatus::ConflictingBias);
            verified=true;
        } else if(b.osb_validation==OsbValidation::StrictReference) {
            return unavailable(PreciseBiasStatus::MissingReference);
        }
        v=values.at(target);
    } else {
        /* Discover the connected DSB component without assigning path potentials. */
        std::set<std::string> nodes{b.reference1};
        bool changed=true;
        while(changed) {
            changed=false;
            for(auto r:active) {
                if(r->kind!=BiasKind::Dsb || r->scope!=BiasScope::Satellite) continue;
                if(nodes.count(r->obs1) || nodes.count(r->obs2)) {
                    changed=nodes.insert(r->obs1).second || changed;
                    changed=nodes.insert(r->obs2).second || changed;
                }
            }
        }
        if(!nodes.count(b.reference2)) return unavailable(PreciseBiasStatus::MissingReference);
        if(!nodes.count(target)) return unavailable(PreciseBiasStatus::MissingBias);
        Records edges;
        for(auto r:active) {
            if(r->kind==BiasKind::Dsb && r->scope==BiasScope::Satellite &&
               nodes.count(r->obs1) && nodes.count(r->obs2)) {
                if(!include(r)) return unavailable(PreciseBiasStatus::ConflictingBias);
                edges.push_back(r);
            }
        }
        /* Canonical order removes floating-point dependence on file order. */
        std::sort(edges.begin(),edges.end(),[](const auto* a,const auto* c){
            return std::tie(a->obs1,a->obs2,a->estimate,a->sigma,a->slope,a->valid_from,a->valid_until) <
                   std::tie(c->obs1,c->obs2,c->estimate,c->sigma,c->slope,c->valid_from,c->valid_until);
        });
        std::map<std::string,Eigen::Index> columns;
        Eigen::Index n=0;
        for(const auto& code:nodes) if(code!=b.reference1) columns.emplace(code,n++);
        Eigen::MatrixXd a=Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(edges.size()),n);
        Eigen::MatrixXd y(static_cast<Eigen::Index>(edges.size()),2);
        for(Eigen::Index i=0;i<a.rows();++i) {
            const auto& r=*edges[static_cast<std::size_t>(i)];
            const double w=1/std::max(r.sigma,b.sigma_floor_ns);
            if(r.obs1!=b.reference1) a(i,columns.at(r.obs1))+=w;
            if(r.obs2!=b.reference1) a(i,columns.at(r.obs2))-=w;
            const auto d=evaluate_record(r,t);
            y(i,0)=w*d.value; y(i,1)=w*d.rate;
        }
        if(!a.allFinite() || !y.allFinite()) return unavailable(PreciseBiasStatus::NumericalFailure);
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(a);
        if(qr.rank()!=n) return unavailable(PreciseBiasStatus::MissingReference);
        const Eigen::MatrixXd x=qr.solve(y);
        if(!x.allFinite()) return unavailable(PreciseBiasStatus::NumericalFailure);
        const auto potential=[&](const std::string& code)->LinearBias {
            if(code==b.reference1) return {0,0};
            const auto i=columns.at(code);
            return {x(i,0),x(i,1)};
        };
        const auto ref=potential(b.reference2);
        const auto resolved=[&](const std::string& code)->LinearBias {
            const auto q=potential(code);
            return {q.value-beta*ref.value,q.rate-beta*ref.rate};
        };
        for(auto r:edges) {
            const auto p=potential(r->obs1),q=potential(r->obs2),d=evaluate_record(*r,t);
            if(!agrees({p.value-q.value-d.value,p.rate-q.rate-d.rate},t,from,until,tol))
                return unavailable(PreciseBiasStatus::ConflictingBias);
        }
        for(auto r:active) {
            if(r->kind!=BiasKind::Isb || reference_isb(*r,b) ||
               !nodes.count(r->obs1) || !nodes.count(r->obs2)) continue;
            const auto fa=code_frequency(r->obs1),fb=code_frequency(r->obs2);
            if(!fa || !fb || *fa==*fb || !include(r))
                return unavailable(PreciseBiasStatus::ConflictingBias);
            const auto p=resolved(r->obs1),q=resolved(r->obs2),d=evaluate_record(*r,t);
            const double c=if_alpha(*fa,*fb);
            if(!agrees({c*p.value+(1-c)*q.value-d.value,
                        c*p.rate+(1-c)*q.rate-d.rate},t,from,until,tol))
                return unavailable(PreciseBiasStatus::ConflictingBias);
        }
        v=resolved(target);
        /* True here only if an explicit reference ISB validated the datum. */
    }
    if(!std::isfinite(v.value*kNsToM) || !std::isfinite(v.rate*kNsToM))
        return unavailable(PreciseBiasStatus::NumericalFailure);
    std::vector<std::uint64_t> lines;
    for(auto r:used) lines.push_back(r->source_line);
    std::sort(lines.begin(),lines.end());
    return {PreciseBiasStatus::Success,PreciseCodeBias{v.value*kNsToM,v.rate*kNsToM,
        from,until,svn,target,product.source_id,b.datum_id,product.mode,lines,
        satellite,t,{b.datum_id,b.reference1,b.reference2,b.product_family},verified,{}}};
}

}

/**
 * @brief Validate the product and precompute linear biases per stable active interval.
 * @param product Native BIA. @param binding Explicit clock datum attestation.
 * @throws std::invalid_argument For malformed input or incompatible declarations.
 */
PreciseBiasStore::PreciseBiasStore(BiasSinexData product,ClockBiasBinding binding)
    :product_(std::move(product)),binding_(std::move(binding)) {
    const auto f1=code_frequency(binding_.reference1),f2=code_frequency(binding_.reference2);
    if(product_.source_id.empty() || product_.agency.empty() ||
       (product_.time_system!="G" && product_.time_system!="GPS") ||
       (product_.mode!=BiasMode::Absolute && product_.mode!=BiasMode::Relative) ||
       binding_.datum_id.empty() || binding_.product_family.empty() ||
       (binding_.osb_validation!=OsbValidation::StrictReference &&
        binding_.osb_validation!=OsbValidation::AttestedDatum) ||
       binding_.clock_source_ids.empty() || !f1 || !f2 || *f1==*f2 ||
       !std::isfinite(binding_.consistency_tolerance_ns) || binding_.consistency_tolerance_ns<=0 ||
       !std::isfinite(binding_.sigma_floor_ns) || binding_.sigma_floor_ns<=0)
        throw std::invalid_argument("Invalid precise bias datum");
    const std::set<std::string> ids(binding_.clock_source_ids.begin(),binding_.clock_source_ids.end());
    if(ids.size()!=binding_.clock_source_ids.size() || ids.count(""))
        throw std::invalid_argument("Invalid clock source binding");
    const auto pair=std::make_pair(binding_.reference1,binding_.reference2);
    const auto reverse=std::make_pair(binding_.reference2,binding_.reference1);
    if((product_.gps_clock_reference && *product_.gps_clock_reference!=pair &&
        *product_.gps_clock_reference!=reverse) ||
       (product_.mode==BiasMode::Absolute && !product_.gps_clock_reference &&
        binding_.osb_validation==OsbValidation::StrictReference))
        throw std::invalid_argument("Bias/clock reference mismatch");

    std::map<SatelliteId,Records> index;
    Records system;
    for(const auto& r:product_.records) {
        if(r.satellite.constellation!=Constellation::Gps ||
           (r.kind!=BiasKind::Osb && r.kind!=BiasKind::Dsb && r.kind!=BiasKind::Isb) ||
           (r.scope!=BiasScope::Satellite && r.scope!=BiasScope::System &&
            r.scope!=BiasScope::Receiver && r.scope!=BiasScope::SatelliteReceiver) ||
           (r.valid_from && r.valid_until && *r.valid_until<=*r.valid_from) ||
           !std::isfinite(r.estimate) || !std::isfinite(r.sigma) || r.sigma<0 ||
           (r.slope && (!std::isfinite(*r.slope) || (!r.valid_from && !r.valid_until))) ||
           (r.slope_sigma && (!r.slope || !std::isfinite(*r.slope_sigma) || *r.slope_sigma<0)) ||
           r.obs1.size()!=3 || (r.kind==BiasKind::Osb?!r.obs2.empty():r.obs2.size()!=3) ||
           ((r.kind==BiasKind::Osb)!=(product_.mode==BiasMode::Absolute)))
            throw std::invalid_argument("Invalid native bias record");
        if(r.scope!=BiasScope::System && r.scope!=BiasScope::Satellite) continue;
        if(r.scope==BiasScope::Satellite && (r.satellite.number<1 || r.satellite.number>32 ||
            r.svn.size()!=4 || r.svn[0]!='G'))
            throw std::invalid_argument("Invalid satellite bias identity");
        if(r.obs1[0]!='C') continue;
        if(r.kind!=BiasKind::Osb && (r.obs1==r.obs2 || r.obs2[0]!='C'))
            throw std::invalid_argument("Invalid code bias observable pair");
        if(r.unit!=BiasUnit::Nanoseconds) throw std::invalid_argument("Invalid code bias unit");
        if(!code_frequency(r.obs1) || (r.kind!=BiasKind::Osb && !code_frequency(r.obs2))) continue;
        if(r.kind==BiasKind::Isb && code_frequency(r.obs1)==code_frequency(r.obs2))
            throw std::invalid_argument("Same-frequency ISB");
        if(r.scope==BiasScope::System) {
            if(reference_isb(r,binding_)) system.push_back(&r);
        } else index[r.satellite].push_back(&r);
    }
    constexpr std::array<SignalId,5> signals{SignalId::GpsL1Ca,SignalId::GpsL2Cm,
        SignalId::GpsL2Cl,SignalId::GpsL5I,SignalId::GpsL5Q};
    for(auto& entry:index) {
        auto& records=entry.second;
        records.insert(records.end(),system.begin(),system.end());
        struct Events { Records begin,end; };
        std::map<GnssTime,Events> events;
        std::set<const BiasRecord*> active;
        for(auto r:records) {
            if(r->valid_from) events[*r->valid_from].begin.push_back(r);
            else active.insert(r);
            if(r->valid_until) events[*r->valid_until].end.push_back(r);
        }
        auto& intervals=cache_[entry.first];
        const auto emit=[&](Bound from,Bound until) {
            if(active.empty()) return;
            const auto t=from?*from:until?until->add_ns(-1):GnssTime::from_gpst_ns(0);
            CachedInterval interval{from,until,t,{}};
            const Records current(active.begin(),active.end());
            for(auto signal:signals) {
                const auto def=signal_definition(signal);
                if(!def) continue;
                try {
                    interval.results.emplace(signal,resolve(product_,binding_,current,entry.first,
                        "C"+std::string(def->rinex_suffix),t,from,until));
                } catch(const std::overflow_error&) {
                    interval.results.emplace(signal,unavailable(PreciseBiasStatus::NumericalFailure));
                }
            }
            intervals.push_back(std::move(interval));
        };
        Bound previous;
        for(const auto& event:events) {
            emit(previous,event.first);
            for(auto r:event.second.end) active.erase(r);
            for(auto r:event.second.begin) active.insert(r);
            previous=event.first;
        }
        emit(previous,std::nullopt);
    }
}

/**
 * @brief Query immutable cached code bias and validate actual CLK identity.
 * @param satellite GPS satellite. @param signal Exact tracking code.
 * @param time Physical GPST. @param clock Native clock at the same query epoch.
 * @return Additive predicted range bias or explicit failure.
 */
PreciseBiasResult PreciseBiasStore::code_bias(SatelliteId satellite,SignalId signal,
    GnssTime time,const PreciseClock& clock) const {
    const auto def=signal_definition(signal);
    if(!def || def->constellation!=Constellation::Gps || satellite.constellation!=Constellation::Gps ||
       satellite.number<1 || satellite.number>32)
        return unavailable(PreciseBiasStatus::UnsupportedSignal);
    if(!compatible(binding_,clock,satellite,time))
        return unavailable(PreciseBiasStatus::IncompatibleClock);
    const auto found=cache_.find(satellite);
    if(found==cache_.end()) return unavailable(PreciseBiasStatus::MissingBias);
    const auto& intervals=found->second;
    const auto it=std::upper_bound(intervals.begin(),intervals.end(),time,
        [](GnssTime t,const CachedInterval& interval){return interval.from && t<*interval.from;});
    if(it==intervals.begin()) return unavailable(PreciseBiasStatus::MissingBias);
    const auto& interval=*std::prev(it);
    if((interval.from && time<*interval.from) || (interval.until && time>=*interval.until))
        return unavailable(PreciseBiasStatus::MissingBias);
    const auto cached=interval.results.find(signal);
    if(cached==interval.results.end()) return unavailable(PreciseBiasStatus::UnsupportedSignal);
    auto result=cached->second;
    if(result.bias) {
        auto& bias=*result.bias;
        try {
            if(bias.rate_mps!=0)
                bias.predicted_range_bias_m+=bias.rate_mps*time.difference_seconds(interval.anchor);
        } catch(const std::overflow_error&) {
            return unavailable(PreciseBiasStatus::NumericalFailure);
        }
        if(!std::isfinite(bias.predicted_range_bias_m))
            return unavailable(PreciseBiasStatus::NumericalFailure);
        bias.query_time=time;
        bias.clock_source_ids=clock.source_ids;
    }
    return result;
}

}
