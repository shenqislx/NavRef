#include "navref/gnss/precise_bias.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

constexpr double kNsToM=kSpeedOfLightMps*1e-9;

/** @brief Resolve a GPS code reference frequency without requiring a receiver tracking enum.
 * @param code Exact RINEX code. @return GPS carrier frequency in Hz or absence. */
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

/** @brief Evaluate bias and slope at the query time.
 * @param record Native record. @param time Query GPST inside validity.
 * @return Bias in ns and slope in ns/s for code records. */
std::pair<double,double> evaluate_record(const BiasRecord& record,GnssTime time) {
    const double rate=record.slope.value_or(0.0);
    const double dt=time.difference_seconds(record.valid_from)-
        0.5*record.valid_until.difference_seconds(record.valid_from);
    return {record.estimate+rate*dt,rate};
}

/** @brief Check explicit clock identity, epoch and all segment sources.
 * @param binding Attested compatible sources. @param clock Actual native clock.
 * @param satellite Requested GPS satellite. @param time Query GPST.
 * @return True if the binding authorizes this clock output. */
bool compatible(const ClockBiasBinding& binding,const PreciseClock& clock,
                SatelliteId satellite,GnssTime time) {
    const auto allowed=[&](const std::string& id) {
        return std::find(binding.clock_source_ids.begin(),binding.clock_source_ids.end(),id)
            !=binding.clock_source_ids.end();
    };
    return clock.satellite==satellite && clock.query_time && *clock.query_time==time &&
        clock.first_epoch<=time && time<=clock.last_epoch && std::isfinite(clock.bias_s) &&
        !clock.source_ids.empty() && allowed(clock.source_id) &&
        std::all_of(clock.source_ids.begin(),clock.source_ids.end(),allowed);
}

/** @brief Test agreement of two linear biases over their common interval.
 * @param delta Difference at query in ns. @param rate Difference rate in ns/s.
 * @param time Query. @param from Interval start. @param until Interval end.
 * @param tolerance Allowed absolute discrepancy in ns. @return Agreement. */
bool agrees(double delta,double rate,GnssTime time,GnssTime from,GnssTime until,
            double tolerance) {
    return std::isfinite(delta) && std::isfinite(rate) &&
        std::abs(delta+rate*from.difference_seconds(time))<=tolerance &&
        std::abs(delta+rate*until.difference_seconds(time))<=tolerance;
}

struct RelativeBias {
    double value;
    double rate;
};

}

/**
 * @brief Own one bias product and explicitly bind it to a compatible GPS IF clock datum.
 * @param product Parsed native BIA source. @param binding Caller-certified clock datum.
 * @throws std::invalid_argument For invalid or contradictory metadata.
 * @note Matching agency names do not prove compatibility. Absolute OSBs must
 * declare the same reference pair; relative DSBs may lack reference metadata.
 */
PreciseBiasStore::PreciseBiasStore(BiasSinexData product,ClockBiasBinding binding)
    :product_(std::move(product)),binding_(std::move(binding)) {
    const auto f1=code_frequency(binding_.reference1),f2=code_frequency(binding_.reference2);
    if(product_.source_id.empty() || product_.agency.empty() ||
       (product_.time_system!="G" && product_.time_system!="GPS") ||
       (product_.mode!=BiasMode::Absolute && product_.mode!=BiasMode::Relative) ||
       binding_.datum_id.empty() || binding_.clock_source_ids.empty() ||
       !f1 || !f2 || *f1==*f2 || !std::isfinite(binding_.consistency_tolerance_ns) ||
       binding_.consistency_tolerance_ns<=0)
        throw std::invalid_argument("Invalid precise bias datum");
    const std::set<std::string> ids(binding_.clock_source_ids.begin(),
                                     binding_.clock_source_ids.end());
    if(ids.size()!=binding_.clock_source_ids.size() || ids.count(""))
        throw std::invalid_argument("Invalid clock source binding");
    const auto reference=std::make_pair(binding_.reference1,binding_.reference2);
    const auto reversed=std::make_pair(binding_.reference2,binding_.reference1);
    if((product_.gps_clock_reference && *product_.gps_clock_reference!=reference &&
        *product_.gps_clock_reference!=reversed) ||
       (product_.mode==BiasMode::Absolute && !product_.gps_clock_reference))
        throw std::invalid_argument("Bias/clock reference mismatch");
    for(std::size_t i=0;i<product_.records.size();++i) {
        const auto& r=product_.records[i];
        if(r.satellite.constellation!=Constellation::Gps || r.satellite.number<1 ||
           r.satellite.number>32 || r.svn.size()!=4 || r.svn[0]!='G' ||
           r.valid_until<=r.valid_from || !std::isfinite(r.estimate) ||
           !std::isfinite(r.sigma) || r.sigma<0 ||
           (r.slope && !std::isfinite(*r.slope)) ||
           (r.slope_sigma && (!r.slope || !std::isfinite(*r.slope_sigma) || *r.slope_sigma<0)) ||
           r.obs1.size()!=3 ||
           (r.kind==BiasKind::Osb?!r.obs2.empty():r.obs2.size()!=3) ||
           ((r.kind==BiasKind::Osb)!=(product_.mode==BiasMode::Absolute)))
            throw std::invalid_argument("Invalid native bias record");
        if(r.obs1[0]!='C' || r.kind==BiasKind::Isb) continue;
        if(r.unit!=BiasUnit::Nanoseconds || (r.kind==BiasKind::Dsb && r.obs2[0]!='C'))
            throw std::invalid_argument("Invalid code bias record");
        index_[r.satellite].push_back(i);
    }
}

/**
 * @brief Resolve a satellite code bias in the actual compatible precise-clock datum.
 * @param satellite GPS satellite. @param signal Exact receiver tracking signal.
 * @param time Physical GPST query, normally signal transmission time.
 * @param clock Native CLK result evaluated for the same satellite and epoch.
 * @return Additive predicted pseudorange bias in meters and slope in m/s, or
 * explicit failure. Source lines and intersected half-open validity are retained.
 * @note Never adds broadcast TGD/ISC. Does not estimate receiver DCB or phase
 * ambiguity corrections. No extrapolation, mixing bias sources or I/Q substitution.
 */
PreciseBiasResult PreciseBiasStore::code_bias(
    SatelliteId satellite,SignalId signal,GnssTime time,const PreciseClock& clock) const {
    const auto def=signal_definition(signal);
    if(!def || def->constellation!=Constellation::Gps ||
       satellite.constellation!=Constellation::Gps || satellite.number<1 ||
       satellite.number>32)
        return {PreciseBiasStatus::UnsupportedSignal,std::nullopt};
    const std::string target="C"+std::string(def->rinex_suffix);
    if(!code_frequency(target)) return {PreciseBiasStatus::UnsupportedSignal,std::nullopt};
    if(!compatible(binding_,clock,satellite,time))
        return {PreciseBiasStatus::IncompatibleClock,std::nullopt};
    const auto found=index_.find(satellite);
    if(found==index_.end()) return {PreciseBiasStatus::MissingBias,std::nullopt};
    const auto& ref1=binding_.reference1;
    const auto& ref2=binding_.reference2;
    const double f1=*code_frequency(ref1),f2=*code_frequency(ref2);
    const double alpha=f1*f1/(f1*f1-f2*f2),beta=1-alpha;
    const double tolerance=binding_.consistency_tolerance_ns;
    std::vector<const BiasRecord*> active,used;
    for(auto i:found->second) {
        const auto& r=product_.records[i];
        if(r.valid_from<=time && time<r.valid_until) active.push_back(&r);
    }
    if(active.empty()) return {PreciseBiasStatus::MissingBias,std::nullopt};
    auto from=active.front()->valid_from,until=active.front()->valid_until;
    std::string svn;
    const auto include=[&](const BiasRecord* r) {
        if(used.empty()) {from=r->valid_from;until=r->valid_until;svn=r->svn;}
        else {from=std::max(from,r->valid_from);until=std::min(until,r->valid_until);}
        used.push_back(r);
        return r->svn==svn;
    };
    double value=0,rate=0;
    try {
        if(product_.mode==BiasMode::Absolute) {
            std::map<std::string,RelativeBias> values;
            for(auto r:active) {
                if(r->obs1!=target && r->obs1!=ref1 && r->obs1!=ref2) continue;
                if(!include(r) || values.count(r->obs1))
                    return {PreciseBiasStatus::ConflictingBias,std::nullopt};
                const auto p=evaluate_record(*r,time);
                values.emplace(r->obs1,RelativeBias{p.first,p.second});
            }
            if(!values.count(target)) return {PreciseBiasStatus::MissingBias,std::nullopt};
            if(!values.count(ref1) || !values.count(ref2))
                return {PreciseBiasStatus::MissingReference,std::nullopt};
            const auto a=values.at(ref1),b=values.at(ref2),v=values.at(target);
            if(!agrees(alpha*a.value+beta*b.value,alpha*a.rate+beta*b.rate,
                       time,from,until,tolerance))
                return {PreciseBiasStatus::ConflictingBias,std::nullopt};
            /* Absolute OSBs are already in the clock datum. Do not recenter
             * an accepted product or apply a second hardware correction. */
            value=v.value;rate=v.rate;
        } else {
            std::map<std::string,RelativeBias> values{{ref1,{0,0}}};
            std::set<const BiasRecord*> incorporated;
            bool changed=true;
            while(changed) {
                changed=false;
                for(auto r:active) {
                    if(incorporated.count(r) || !code_frequency(r->obs1) ||
                       !code_frequency(r->obs2)) continue;
                    const auto a=values.find(r->obs1),b=values.find(r->obs2);
                    if(a==values.end() && b==values.end()) continue;
                    if(!include(r)) return {PreciseBiasStatus::ConflictingBias,std::nullopt};
                    const auto d=evaluate_record(*r,time);
                    if(a==values.end()) {
                        values.emplace(r->obs1,RelativeBias{b->second.value+d.first,
                                                            b->second.rate+d.second});
                        changed=true;
                    } else if(b==values.end()) {
                        values.emplace(r->obs2,RelativeBias{a->second.value-d.first,
                                                            a->second.rate-d.second});
                        changed=true;
                    }
                    incorporated.insert(r);
                }
            }
            if(!values.count(ref2)) return {PreciseBiasStatus::MissingReference,std::nullopt};
            if(!values.count(target)) return {PreciseBiasStatus::MissingBias,std::nullopt};
            for(auto r:used) {
                const auto a=values.at(r->obs1),b=values.at(r->obs2);
                const auto d=evaluate_record(*r,time);
                if(!agrees(a.value-b.value-d.first,a.rate-b.rate-d.second,
                           time,from,until,tolerance))
                    return {PreciseBiasStatus::ConflictingBias,std::nullopt};
            }
            const auto a=values.at(ref1),b=values.at(ref2),v=values.at(target);
            value=v.value-alpha*a.value-beta*b.value;
            rate=v.rate-alpha*a.rate-beta*b.rate;
        }
    } catch(const std::overflow_error&) {
        return {PreciseBiasStatus::NumericalFailure,std::nullopt};
    }
    if(!std::isfinite(value*kNsToM) || !std::isfinite(rate*kNsToM))
        return {PreciseBiasStatus::NumericalFailure,std::nullopt};
    std::vector<std::uint64_t> lines;
    for(auto r:used) lines.push_back(r->source_line);
    return {PreciseBiasStatus::Success,PreciseCodeBias{value*kNsToM,rate*kNsToM,
        from,until,svn,target,product_.source_id,binding_.datum_id,product_.mode,lines}};
}

}
