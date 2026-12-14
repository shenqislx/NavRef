#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/io/nmea_protocol.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <locale>
#include <map>
#include <numeric>
#include <ostream>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace navref::experiment {
namespace {
using namespace io;
using Tick=std::int64_t;
using Signature=std::array<std::uint32_t,6>;

/**
 * @brief Escape CSV text.
 * @param out Stream.
 * @param s Text.
 */
void quote(std::ostream& out,const std::string& s) {
    out<<'"';for(char ch:s) {if(ch=='"') out<<'"';out<<ch;}out<<'"';
}
/**
 * @brief Write optional numeric field.
 * @param out Stream.
 * @param x Value.
 */
template<class T> void cell(std::ostream& out,const std::optional<T>& x) {if(x) out<<*x;}
/**
 * @brief Export event.
 * @param out Stream.
 * @param offset Offset.
 * @param kind Event.
 * @param detail Description.
 */
void event(std::ostream& out,std::uint64_t offset,const std::string& kind,const std::string& detail) {
    out<<offset<<',';quote(out,kind);out<<',';quote(out,detail);out<<'\n';
}
/**
 * @brief Map inertial axis.
 * @param t Type.
 * @return Index or absence.
 */
std::optional<std::size_t> axis(EsfSensorType t) {
    switch(t) {
    case EsfSensorType::GyroscopeX:return 0;case EsfSensorType::GyroscopeY:return 1;
    case EsfSensorType::GyroscopeZ:return 2;case EsfSensorType::AccelerometerX:return 3;
    case EsfSensorType::AccelerometerY:return 4;case EsfSensorType::AccelerometerZ:return 5;
    default:return std::nullopt;
    }
}
/**
 * @brief Extract native GPST representation.
 * @param t Time.
 * @return Integer nanoseconds if present.
 */
std::optional<Tick> gpst(const MeasurementTime& t) {
    return t.gpst?std::optional<Tick>(t.gpst->gpst_ns()):std::nullopt;
}
/**
 * @brief Difference without signed integer overflow.
 * @param a Later tag.
 * @param b Earlier tag.
 * @return Delta.
 */
double delta(Tick a,Tick b) {return static_cast<double>(static_cast<long double>(a)-b);}

struct Segment {
    std::uint64_t id{0},first_offset{0},last_offset{0},samples{0},duplicates{0};
    Tick first{0},last{0};
    std::string reason;
    std::vector<double> positive;
};
struct Series {
    std::string unit{"native_tick"},pending{"first_sample"};
    std::uint64_t invalid{0},backwards{0},breaks{0};
    std::vector<Segment> segments;
    /**
     * @brief Mark a continuity boundary, not a verified reset.
     * @param why Reason.
     */
    void cut(const std::string& why) {pending=why;++breaks;}
    /**
     * @brief Add valid or missing native time.
     * @param tick Time.
     * @param offset Offset.
     * @param why Explicit reason.
     * @return Candidate segment ID for valid tag.
     */
    std::optional<std::uint64_t> add(std::optional<Tick> tick,std::uint64_t offset,const std::string& why={}) {
        if(!why.empty()) cut(why);
        if(!tick) {++invalid;cut("invalid_time");return std::nullopt;}
        if(pending.empty() && !segments.empty() && *tick<segments.back().last) {
            ++backwards;
            const auto p=segments.back().last;
            cut(unit=="native_tick" && p>=0xf0000000LL && *tick<=0x0fffffffLL?
                "possible_counter_wrap":"backward_tag");
        }
        if(!pending.empty() || segments.empty()) {
            Segment s;s.id=segments.size();s.first_offset=offset;s.last_offset=offset;
            s.first=*tick;s.last=*tick;s.samples=1;s.reason=pending.empty()?"first_sample":pending;
            segments.push_back(std::move(s));pending.clear();
        } else {
            auto& s=segments.back();
            if(*tick==s.last) ++s.duplicates;
            else s.positive.push_back(delta(*tick,s.last));
            ++s.samples;s.last=*tick;s.last_offset=offset;
        }
        return segments.back().id;
    }
};
struct WindowKey {
    std::uint64_t seconds,epoch,index,segment;
    std::string stream;
    /**
     * @brief Order window keys.
     * @param b Other key.
     * @return Strict order.
     */
    bool operator<(const WindowKey& b) const {
        return std::tie(seconds,epoch,index,stream,segment)<std::tie(b.seconds,b.epoch,b.index,b.stream,b.segment);
    }
};
struct Window {
    std::uint64_t first_offset{0},last_offset{0},samples{0},duplicates{0},backwards{0};
    Tick first{0},last{0};
    std::vector<double> intervals;
    /**
     * @brief Accumulate within a file-order window.
     * @param t Native tag.
     * @param o Offset.
     */
    void add(Tick t,std::uint64_t o) {
        if(samples==0) {first=t;first_offset=o;}
        else if(t==last) ++duplicates;
        else if(t<last) ++backwards;
        else intervals.push_back(delta(t,last));
        ++samples;last=t;last_offset=o;
    }
};
struct Windows {
    std::optional<Tick> origin,current;
    std::uint64_t epoch{0};
    std::map<WindowKey,Window> rows;
    /**
     * @brief Invalidate the current window anchor.
     */
    void cut() {origin.reset();current.reset();++epoch;}
    /**
     * @brief Advance file-order RAWX anchor.
     * @param t Approximate GPST.
     * @param reset Reset flag.
     */
    void anchor(std::optional<Tick> t,bool reset) {
        if(reset || !t || (current && *t<*current)) cut();
        if(!t) return;
        if(!origin) origin=t;
        current=t;
    }
    /**
     * @brief Accumulate a sample in 10/60-second RAWX-labeled file windows.
     * @param stream Stream.
     * @param seg Segment.
     * @param t Native tag.
     * @param offset Byte offset.
     */
    void add(const std::string& stream,std::uint64_t seg,Tick t,std::uint64_t offset) {
        if(!origin || !current) return;
        for(const std::uint64_t sec:{10,60}) {
            const auto i=static_cast<std::uint64_t>(delta(*current,*origin)/(1e9*sec));
            rows[{sec,epoch,i,seg,stream}].add(t,offset);
        }
    }
};
struct EpochKey {
    std::string domain;
    std::uint64_t segment;
    Tick tick;
    /**
     * @brief Order exact native tag groups.
     * @param b Other key.
     * @return Strict order.
     */
    bool operator<(const EpochKey& b) const {return std::tie(domain,segment,tick)<std::tie(b.domain,b.segment,b.tick);}
};
struct Epoch {
    std::uint64_t first_offset{0},last_offset{0};
    std::array<unsigned,6> counts{};
    Signature signature{};
    /**
     * @brief Add an axis measurement to exact-tag group.
     * @param k Axis.
     * @param bits Raw field.
     * @param offset Offset.
     */
    void add(std::size_t k,std::uint32_t bits,std::uint64_t offset) {
        if(std::all_of(counts.begin(),counts.end(),[](auto x){return x==0;})) first_offset=offset;
        ++counts[k];signature[k]=bits;last_offset=offset;
    }
    /**
     * @brief Check unique six-axis coverage.
     * @return True when each axis appears exactly once.
     */
    bool complete() const {return std::all_of(counts.begin(),counts.end(),[](auto x){return x==1;});}
};
struct Domain {
    std::uint64_t segment{0};
    std::string pending;
    std::map<unsigned,Tick> previous;
    /**
     * @brief Start a new candidate domain segment on next observation.
     * @param why Reason.
     */
    void cut(const std::string& why) {pending=why;previous.clear();}
    /**
     * @brief Check per-type time before inserting a record.
     * @param type Sensor type.
     * @param tick Native tag.
     * @return Boundary reason, or empty.
     */
    std::string observe(unsigned type,Tick tick) {
        auto p=previous.find(type);
        if(p!=previous.end() && tick<p->second)
            cut(p->second>=0xf0000000LL && tick<=0x0fffffffLL?"possible_counter_wrap":"backward_tag");
        auto why=pending;
        if(!why.empty()) {++segment;pending.clear();previous.clear();}
        previous[type]=tick;return why;
    }
};
using Axes=std::array<std::vector<std::uint32_t>,6>;
/**
 * @brief Return range and median for a unique three-axis group.
 * @param a Axis tags.
 * @param start First axis.
 * @return Span and median when each axis appears once.
 */
std::optional<std::pair<Tick,Tick>> triple(const Axes& a,std::size_t start) {
    if(a[start].size()!=1 || a[start+1].size()!=1 || a[start+2].size()!=1) return std::nullopt;
    std::array<Tick,3> t{a[start][0],a[start+1][0],a[start+2][0]};std::sort(t.begin(),t.end());
    return std::pair<Tick,Tick>{t[2]-t[0],t[1]};
}
/**
 * @brief Export per-frame tag spread diagnostics.
 * @param out Stream.
 * @param offset Byte offset.
 * @param domain Domain.
 * @param axes Tags.
 */
void frame_row(std::ostream& out,std::uint64_t offset,const std::string& domain,const Axes& axes) {
    unsigned present=0,repeated=0;
    for(const auto& a:axes) {present+=!a.empty();repeated+=a.size()>1;}
    const auto g=triple(axes,0),a=triple(axes,3);
    out<<offset<<',';quote(out,domain);out<<','<<present<<','<<repeated<<',';
    if(g && a) {
        Tick lo=axes[0][0],hi=lo;
        for(const auto& x:axes){lo=std::min(lo,Tick(x[0]));hi=std::max(hi,Tick(x[0]));}
        out<<hi-lo;
    }
    out<<',';if(g)out<<g->first;out<<',';if(a)out<<a->first;
    out<<',';if(g&&a)out<<g->second-a->second;out<<'\n';
}
/**
 * @brief Return nearest-rank quantile of sorted intervals.
 * @param s Nonempty sorted values.
 * @param q Quantile.
 * @return Value.
 */
double quantile(const std::vector<double>& s,double q) {return s[static_cast<std::size_t>(std::ceil(q*s.size()))-1];}
/**
 * @brief Export interval moments, quantiles and threshold counts.
 * @param out Stream.
 * @param v Intervals.
 */
void statistics(std::ostream& out,std::vector<double> v) {
    if(v.empty()){out<<",,,,,,,,,";return;}
    std::sort(v.begin(),v.end());
    const auto med=quantile(v,.5),mean=std::accumulate(v.begin(),v.end(),0.0)/v.size();
    double sq=0;std::vector<double> absdev;absdev.reserve(v.size());
    for(auto x:v){sq+=(x-mean)*(x-mean);absdev.push_back(std::abs(x-med));}
    std::sort(absdev.begin(),absdev.end());
    out<<v.front()<<','<<quantile(v,.05)<<','<<med<<','<<quantile(v,.95)<<','<<v.back()<<','<<mean<<','
       <<std::sqrt(sq/v.size())<<','<<quantile(absdev,.5)<<','
       <<std::count_if(v.begin(),v.end(),[&](double x){return x<.5*med;})<<','
       <<std::count_if(v.begin(),v.end(),[&](double x){return x>1.5*med;});
}

struct Audit {
    SensorAuditOutputs out;
    SensorAuditResult result;
    std::map<std::string,Series> series;
    std::map<std::string,Domain> domains;
    std::map<EpochKey,Epoch> epochs;
    Windows windows;
    /**
     * @brief Cut all known diagnostic streams on unlocalized integrity evidence.
     * @param why Reason.
     */
    void cut_all(const std::string& why) {
        for(auto& [k,s]:series) s.cut(why);
        for(auto& [k,d]:domains) d.cut(why);
        windows.cut();
    }
    /**
     * @brief Track GNSS time streams.
     * @param name Stream.
     * @param t Time.
     * @param offset Offset.
     * @param why Boundary.
     */
    std::optional<std::uint64_t> gnss_time(const std::string& name,std::optional<Tick> t,std::uint64_t offset,const std::string& why={}) {
        auto& s=series[name];s.unit="ns";const auto id=s.add(t,offset,why);
        if(id&&t) windows.add(name,*id,*t,offset);
        return id;
    }
    /**
     * @brief Export one sensor measurement and collect timing evidence.
     * @param offset Offset.
     * @param i Record.
     * @param s Word.
     * @param t Native time.
     * @param calib Optional local calibrated tag.
     * @param axes Frame tags.
     * @param raw RAW stream flag.
     */
    void sensor(std::uint64_t offset,std::size_t i,const EsfSensorWord& s,const MeasurementTime& t,
                std::optional<std::uint32_t> calib,Axes& axes,bool raw) {
        auto& o=out.sensors;
        o<<offset<<','<<i<<',';quote(o,t.clock_domain);o<<',';cell(o,t.native_tick);
        o<<','<<unsigned(s.data_type)<<','<<s.raw_word<<','<<int(s.compatibility)<<','<<int(s.unit)<<',';
        cell(o,s.value);o<<',';cell(o,calib);o<<',';
        if(s.compatibility!=EsfTypeCompatibility::Supported || !s.value || !t.native_tick){o<<",\n";return;}
        auto& d=domains[t.clock_domain];
        const auto why=d.observe(s.data_type,*t.native_tick);
        if(!why.empty()){
            event(out.diagnostics,offset,"SENSOR_SEGMENT",t.clock_domain+":"+why);
            const auto prefix=t.clock_domain+":type:";
            for(auto& [name,ss]:series) if(name.compare(0,prefix.size(),prefix)==0)ss.cut(why);
            if(why=="backward_tag" || why=="possible_counter_wrap") ++series[t.clock_domain+":type:"+std::to_string(s.data_type)].backwards;
        }
        const auto name=t.clock_domain+":type:"+std::to_string(s.data_type);
        const auto id=series[name].add(t.native_tick,offset);
        o<<d.segment<<',';cell(o,id);o<<'\n';
        if(id)windows.add(name,*id,*t.native_tick,offset);
        if(const auto k=axis(s.sensor_type)){
            (raw?result.raw_axes:result.meas_axes)[*k]++;
            axes[*k].push_back(static_cast<std::uint32_t>(*t.native_tick));
            epochs[{t.clock_domain,d.segment,*t.native_tick}].add(*k,s.data_field,offset);
        }
    }
};
}
 
/**
 * @brief Return stable audit coverage status.
 */
const char* sensor_audit_status_name(SensorAuditStatus status) noexcept {
    switch(status){case SensorAuditStatus::Success:return "Success";
    case SensorAuditStatus::PartialData:return "PartialData";default:return "NoUsableData";}
}

namespace {
using Entry=std::pair<const EpochKey*,const Epoch*>;
using Index=std::map<Signature,std::vector<Entry>>;

/**
 * @brief Export exact-tag groups and conservative candidate RAW/MEAS correspondences.
 * @param a Audit state.
 * @note Unique full-log signatures are required within each source;
 * a consistent order is required per provider and candidate segment pair. No scale or offset fit.
 */
void export_epochs(Audit& a) {
    Index raw;
    std::map<std::string,Index> meas;
    for(const auto& [k,e]:a.epochs) {
        auto& o=a.out.epochs;
        quote(o,k.domain);o<<','<<k.segment<<','<<k.tick<<','<<e.first_offset<<','<<e.last_offset;
        for(auto n:e.counts)o<<','<<n;
        o<<','<<e.complete()<<'\n';
        if(!e.complete()) {
            if(k.domain.find(":esf_raw_sensor")==std::string::npos) {
                quote(a.out.association,k.domain);a.out.association<<','<<k.segment<<','<<k.tick<<','<<e.first_offset<<",,,,incomplete_or_repeated_meas_axes\n";
            }
            continue;
        }
        if(k.domain.find(":esf_raw_sensor")!=std::string::npos) {
            raw[e.signature].push_back({&k,&e});++a.result.raw_complete;
        } else {
            meas[k.domain][e.signature].push_back({&k,&e});++a.result.meas_complete;
        }
    }
    for(const auto& [domain,index]:meas) {
        // Candidate list is ordered by MEAS file offset, then checked against RAW order.
        struct Pair {Entry r,m;};
        std::vector<Pair> pairs;
        auto emit=[&](const Entry& m,const Entry* r,const char* status) {
            auto& o=a.out.association;quote(o,domain);
            o<<','<<m.first->segment<<','<<m.first->tick<<','<<m.second->first_offset<<',';
            if(r)o<<r->first->segment<<','<<r->first->tick<<','<<r->second->first_offset;
            else o<<",,";
            o<<','<<status<<'\n';
        };
        for(const auto& [sig,ms]:index) {
            const auto it=raw.find(sig);
            for(const auto& m:ms) {
                if(ms.size()!=1)emit(m,nullptr,"ambiguous_meas_signature");
                else if(it==raw.end())emit(m,nullptr,"no_raw_signature");
                else if(it->second.size()!=1)emit(m,nullptr,"ambiguous_raw_signature");
                else pairs.push_back({it->second.front(),m});
            }
        }
        std::sort(pairs.begin(),pairs.end(),[](const Pair& x,const Pair& y){
            return std::tie(x.m.second->first_offset,x.m.first->tick)<
                std::tie(y.m.second->first_offset,y.m.first->tick);
        });
        bool ordered=true;
        for(std::size_t i=1;i<pairs.size();++i) {
            const auto& x=pairs[i-1];const auto& y=pairs[i];
            if(std::tie(x.r.second->first_offset,x.r.first->tick)>=
               std::tie(y.r.second->first_offset,y.r.first->tick))ordered=false;
        }
        for(const auto& p:pairs) {
            emit(p.m,&p.r,ordered?"unique_ordered_candidate":"order_conflict");
            if(ordered)++a.result.association_candidates;
        }
    }
}

/**
 * @brief Export segment, aggregate, histogram and file-window statistics.
 * @param a Audit state.
 */
void export_statistics(Audit& a) {
    for(const auto& [name,s]:a.series) {
        std::vector<double> all;
        std::uint64_t n=0,dup=0;
        for(const auto& x:s.segments) {
            auto& o=a.out.segments;quote(o,name);o<<','<<s.unit<<','<<x.id<<',';
            quote(o,x.reason);o<<','<<x.first_offset<<','<<x.last_offset<<','<<x.first<<','<<x.last<<','
                <<delta(x.last,x.first)<<','<<x.samples<<','<<x.duplicates<<','<<x.positive.size()<<',';
            statistics(o,x.positive);o<<'\n';
            n+=x.samples;dup+=x.duplicates;
            all.insert(all.end(),x.positive.begin(),x.positive.end());
            std::map<double,std::uint64_t> hist;
            for(auto d:x.positive)++hist[d];
            for(const auto& [d,count]:hist) {
                quote(a.out.histogram,name);a.out.histogram<<','<<s.unit<<','<<x.id<<','<<d<<','<<count<<'\n';
            }
        }
        auto& o=a.out.summary;quote(o,name);o<<','<<s.unit<<','<<n+s.invalid<<','<<s.invalid<<','<<dup
          <<','<<s.backwards<<','<<s.breaks<<','<<s.segments.size()<<','<<all.size()<<',';
        statistics(o,std::move(all));o<<'\n';
    }
    for(const auto& [key,w]:a.windows.rows) {
        auto& o=a.out.windows;o<<key.seconds<<','<<key.epoch<<','<<key.index<<',';
        quote(o,key.stream);o<<','<<a.series.at(key.stream).unit<<','<<key.segment<<','<<w.first_offset
            <<','<<w.last_offset<<','<<w.first<<','<<w.last<<','<<delta(w.last,w.first)<<','<<w.samples
            <<','<<w.duplicates<<','<<w.backwards<<','<<w.intervals.size()<<',';
        statistics(o,w.intervals);o<<'\n';
    }
}
}

/**
 * @brief Audit native timestamps and candidate associations without absolute synchronization.
 */
SensorAuditResult audit_sensor_timing(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,SensorAuditOutputs out) {
    if(receiver_id.empty() || source_id.empty())throw std::invalid_argument("Empty audit identity");
    const std::array<std::ostream*,18> streams{&out.sensors,&out.gnss,&out.frames,&out.summary,
        &out.diagnostics,&out.segments,&out.windows,&out.histogram,&out.epochs,&out.association,
        &out.pvt,&out.attitude,&out.dynamics,&out.alignment,&out.clock,&out.nmea,&out.configuration,&out.clock_consistency};
    if(std::set<std::ostream*>(streams.begin(),streams.end()).size()!=streams.size())
        throw std::invalid_argument("Audit output streams must be distinct");
    for(auto* o:streams){o->imbue(std::locale::classic());*o<<std::setprecision(17);}
    constexpr auto stats="min,p05,p50,p95,max,mean,population_stddev,mad,short_lt_half_p50,long_gt_1_5_p50";
    out.sensors<<"byte_offset,record,clock_domain,native_tick,data_type,raw_word,compatibility,unit,value,calib_receiver_ms,domain_segment,axis_segment\n";
    out.gnss<<"byte_offset,message,week,tow_s,itow_ms,ftow_ns,gpst_ns,time_quality,flags,receiver_clock_reset,time_accuracy_ns,num_observations,segment_id\n";
    out.frames<<"byte_offset,stream,present_axes,repeated_axes,complete_unique_axis_tag_span_ticks,gyro_span_ticks,accel_span_ticks,gyro_minus_accel_median_ticks\n";
    out.summary<<"stream,interval_unit,samples,invalid,duplicates,backwards,boundary_events,segments,positive_intervals,"<<stats<<'\n';
    out.segments<<"stream,interval_unit,segment_id,boundary_reason,first_offset,last_offset,first_tick,last_tick,span,samples,duplicates,positive_intervals,"<<stats<<'\n';
    out.windows<<"nominal_rawx_window_s,window_epoch,window_index,stream,interval_unit,segment_id,first_offset,last_offset,first_tick,last_tick,span,samples,duplicates,backwards,positive_intervals,"<<stats<<'\n';
    out.histogram<<"stream,interval_unit,segment_id,interval,count\n";
    out.epochs<<"clock_domain,domain_segment,native_tick,first_offset,last_offset,gx_count,gy_count,gz_count,ax_count,ay_count,az_count,complete_unique\n";
    out.association<<"meas_domain,meas_segment,meas_tick,meas_offset,raw_segment,raw_tick,raw_offset,status\n";
    out.diagnostics<<"byte_offset,event,detail\n";
    out.clock<<"byte_offset,itow_ms,itow_in_range,segment_id,clock_bias_ns,clock_drift_nsps,time_accuracy_ns,frequency_accuracy_psps,gnss_time_evidence,nav_status_offset,week_set,tow_set\n";
    out.clock_consistency<<"segment_id,previous_offset,current_offset,delta_time_s,delta_bias_ns,integrated_drift_ns,residual_ns\n";
    out.nmea<<"byte_offset,talker,kind,utc_seconds_of_day,date_ddmmyy,latitude_deg,longitude_deg,position_reported_valid,rmc_status,position_mode,navigation_status,speed_mps,course_deg,magnetic_variation_deg,fix_quality,num_sv,hdop,msl_height_m,geoid_separation_m,ellipsoidal_height_m,differential_age_s,differential_station,raw_sentence,position_validity,utc_leap_second_candidate,invalid_auxiliary_fields\n";
    out.configuration<<"byte_offset,message,record,layer,position,key_decimal,key_name,value_width,raw_bits,detail,protocol_constraints_valid,data_type,unit,physical_value,enum_label,semantic_valid\n";
    out.pvt<<"byte_offset,group,itow_ms,itow_in_range,fix_type,fix_ok,usable_3d,latitude_deg,longitude_deg,height_m,vn_mps,ve_mps,vd_mps,hacc_m,vacc_m,sacc_mps,carrier_solution\n";
    out.attitude<<"byte_offset,group,itow_ms,itow_in_range,roll_rad,pitch_rad,heading_rad,roll_valid,pitch_valid,heading_valid,roll_accuracy_rad,pitch_accuracy_rad,heading_accuracy_rad\n";
    out.dynamics<<"byte_offset,group,itow_ms,itow_in_range,gx_radps,gy_radps,gz_radps,ax_mps2,ay_mps2,az_mps2,gx_valid,gy_valid,gz_valid,ax_valid,ay_valid,az_valid\n";
    out.alignment<<"byte_offset,group,itow_ms,itow_in_range,yaw_rad,pitch_rad,roll_rad,status,error,automatic,angles_in_range,usable_angles\n";
    Audit a{out,{}, {}, {}, {}, {}};
    UbxReader reader(input);std::optional<std::uint32_t> startup;
    // Keep native clock records until same-iTOW status evidence is available in either wire order.
    // A separate evidence generation cuts on receiver integrity boundaries and native iTOW rollback.
    struct ClockRow {
        NavClockResult clock;
        std::optional<std::uint64_t> segment;
        std::uint64_t generation,cycle;
    };
    struct StatusRow {
        std::uint64_t offset;
        bool week,tow;
    };
    using StatusKey=std::tuple<std::uint64_t,std::uint64_t,std::uint32_t>;
    std::vector<ClockRow> clocks;
    std::map<StatusKey,std::vector<StatusRow>> statuses;
    std::uint64_t generation=0;
    std::optional<std::uint32_t> last_clock_tick,last_status_tick;
    // Separate rollovers per stream so different output ordering cannot cut twice.
    std::uint64_t clock_cycle=0,status_cycle=0;
    auto evidence_cut=[&]() {
        ++generation;clock_cycle=0;status_cycle=0;last_clock_tick.reset();last_status_tick.reset();
    };
    // Use a tuple rather than infer GPS week from native iTOW.
    std::uint64_t previous_end=0;
    while(const auto record=reader.next_record()) {
        const auto offset=std::visit([](const auto& x){return x.byte_offset;},*record);
        if(offset!=previous_end) {
            event(out.diagnostics,offset,"WIRE_GAP","Discarded bytes or rejected candidate before this frame");
            a.cut_all("wire_gap");evidence_cut();
        }
        if(const auto* n=std::get_if<NmeaSentence>(&*record)) {
            previous_end=offset+n->text.size();
            if(is_nmea_fix(*n)) {
                try {
                    const auto x=decode_nmea_fix(*n,source_id);++a.result.nmea_fix_frames;
                    auto& o=out.nmea;o<<offset<<',';quote(o,x.talker);o<<',';quote(o,x.kind);o<<',';
                    cell(o,x.utc_seconds_of_day);o<<',';quote(o,x.utc_date_ddmmyy);o<<',';
                    cell(o,x.latitude_deg);o<<',';cell(o,x.longitude_deg);o<<','<<x.position_reported_valid<<',';
                    quote(o,x.rmc_status);o<<',';quote(o,x.position_mode);o<<',';quote(o,x.navigation_status);o<<',';
                    cell(o,x.speed_mps);o<<',';cell(o,x.course_deg);o<<',';cell(o,x.magnetic_variation_deg);o<<',';
                    cell(o,x.fix_quality);o<<',';cell(o,x.num_sv);o<<',';cell(o,x.hdop);o<<',';
                    cell(o,x.msl_height_m);o<<',';cell(o,x.geoid_separation_m);o<<',';cell(o,x.ellipsoidal_height_m);o<<',';
                    cell(o,x.differential_age_s);o<<',';quote(o,x.differential_station);o<<',';
                    // Trim line endings in the CSV field, retaining complete sentence and checksum.
                    quote(o,x.raw_sentence.substr(0,x.raw_sentence.find_last_not_of("\r\n")+1));
                    o<<','<<(x.position_validity==NmeaPositionValidity::ReportedValid?"ReportedValid":
                        x.position_validity==NmeaPositionValidity::Invalid?"Invalid":"Unknown")<<','<<x.utc_leap_second_candidate<<',';
                    std::string invalid;
                    for(const auto& field:x.invalid_auxiliary_fields){if(!invalid.empty())invalid+=';';invalid+=field;}
                    quote(o,invalid);o<<'\n';
                    if(!invalid.empty())++a.result.nmea_auxiliary_invalid;
                } catch(const std::invalid_argument& e) {
                    ++a.result.decode_failures;++a.result.failed_messages["NMEA"];
                    event(out.diagnostics,offset,"NMEA_DECODE_FAILURE",e.what());
                    // Valid framing remains intact; a malformed navigation sentence is not a clock reset.
                }
            }
            continue;
        }
        const auto* f=std::get_if<UbxFrame>(&*record);
        previous_end=f->byte_offset+f->payload.size()+8;
        try {
            if(is_navigation_poll(*f)) {
                ++a.result.navigation_polls;
                event(out.diagnostics,offset,"NAV_POLL",std::to_string(f->id.message_class)+":"+std::to_string(f->id.message_id));
                continue;
            }
            if(is_empty_esf_meas(*f)) {
                ++a.result.empty_esf_meas;
                event(out.diagnostics,offset,"EMPTY_ESF_MEAS","Unsupported empty control-shaped frame; no sensor observation or reset inferred");
                continue;
            }
            if(is_rawx(*f)) {
                const auto x=decode_rawx(*f,receiver_id,source_id);++a.result.rawx_frames;
                const auto& e=x.epoch;const auto t=gpst(e.measurement_time);
                const bool reset=e.receiver_clock_reset.value_or(false);
                if(t)++a.result.rawx_timed;
                a.windows.anchor(t,reset);
                const auto id=a.gnss_time("RAWX:gpst_ns",t,f->byte_offset,reset?"rawx_clock_reset":"");
                out.gnss<<f->byte_offset<<",RAWX,";cell(out.gnss,e.native_gps_week);out.gnss<<',';cell(out.gnss,e.native_tow_s);
                out.gnss<<",,,";cell(out.gnss,t);out.gnss<<','<<int(e.measurement_time.quality)<<','
                    <<unsigned(x.receiver_status)<<','<<reset<<",,"<<e.observations.size()<<',';
                cell(out.gnss,id);out.gnss<<'\n';
                if(reset) {
                    a.series["NAV-CLOCK:itow_ms"].cut("rawx_clock_reset");evidence_cut();
                    a.series["NAV-CLOCK:itow_ms"].unit="ms";
                    event(out.diagnostics,f->byte_offset,"RAWX_CLOCK_RESET","GNSS boundary; sensor reset not inferred");
                }
            } else if(is_nav_clock(*f)) {
                const auto x=decode_nav_clock(*f,receiver_id,source_id);++a.result.clock_frames;
                const auto tick=x.measurement_time.native_tick;
                if(tick)++a.result.clock_timed;
                auto& s=a.series["NAV-CLOCK:itow_ms"];s.unit="ms";
                const auto id=s.add(tick,offset);
                if(id&&tick)a.windows.add("NAV-CLOCK:itow_ms",*id,*tick,offset);
                if(tick) {
                    if(last_clock_tick&&x.itow_ms<*last_clock_tick)++clock_cycle;
                    last_clock_tick=x.itow_ms;
                } else evidence_cut();
                clocks.push_back({x,id,generation,clock_cycle});
            } else if(is_nav_timegps(*f)) {
                // Historical recordings remain decodable but TIMEGPS is not required for audit coverage.
                const auto x=decode_nav_timegps(*f,receiver_id,source_id);++a.result.legacy_timegps_frames;
                const auto name=f->id.message_class==1?"NAV-TIMEGPS":"NAV2-TIMEGPS";
                const auto t=gpst(x.measurement_time);
                const auto id=a.gnss_time(std::string(name)+":gpst_ns",t,offset);
                out.gnss<<offset<<','<<name<<','<<x.week<<",,"<<x.itow_ms<<','<<x.ftow_ns<<',';
                cell(out.gnss,t);out.gnss<<','<<int(x.measurement_time.quality)<<','<<unsigned(x.valid)<<",,"<<x.accuracy_ns<<",,";
                cell(out.gnss,id);out.gnss<<'\n';
            } else if(is_mon_ver(*f)) {
                const auto x=decode_mon_ver(*f,source_id);++a.result.mon_ver_frames;
                auto row=[&](const std::string& type,const std::string& value) {
                    out.configuration<<offset<<",MON-VER,";quote(out.configuration,type);
                    out.configuration<<",,,,,,,";quote(out.configuration,value);out.configuration<<",,,,,,\n";
                };
                if(x.poll)row("poll","");
                else {row("software",x.software);row("hardware",x.hardware);for(const auto& ext:x.extensions)row("extension",ext);}
            } else if(is_ack(*f)) {
                const auto x=decode_ack(*f,source_id);++a.result.ack_frames;
                out.configuration<<offset<<','<<(x.acknowledged?"ACK-ACK":"ACK-NAK")<<",target,,,,,,,";
                quote(out.configuration,std::to_string(x.target.message_class)+":"+std::to_string(x.target.message_id));
                out.configuration<<",,,,,,\n";
            } else if(is_cfg_valget(*f)) {
                const auto x=decode_cfg_valget(*f,source_id);++a.result.valget_frames;
                auto row=[&](const CfgValue* v) {
                    auto& o=out.configuration;o<<offset<<",CFG-VALGET,"<<(x.version?"response":"query")<<','<<unsigned(x.layer)<<','<<x.position<<',';
                    if(v){o<<v->key<<',';quote(o,v->name);o<<','<<v->bytes.size()<<',';cell(o,v->raw_bits);}
                    else o<<",,,";
                    o<<",,"<<x.protocol_constraints_valid<<',';
                    if(v){o<<int(v->type)<<',';quote(o,v->unit);o<<',';cell(o,v->physical_value);o<<',';quote(o,v->enum_label);o<<',';cell(o,v->semantic_valid);}
                    else o<<",,,,";
                    o<<'\n';
                };
                if(x.items.empty())row(nullptr);else for(const auto& v:x.items)row(&v);
                if(!x.protocol_constraints_valid)event(out.diagnostics,offset,"CFG_CONSTRAINTS","Parsed VALGET outside protocol constraints");
            } else if(is_esf(*f)) {
                const auto x=decode_esf(*f,receiver_id,source_id);
                if(const auto* raw=std::get_if<EsfRaw>(&x.payload)) {
                    ++a.result.raw_frames;Axes axes;
                    for(std::size_t i=0;i<raw->measurements.size();++i) {
                        const auto& m=raw->measurements[i];a.sensor(f->byte_offset,i,m.measurement,m.sensor_time,std::nullopt,axes,true);
                    }
                    frame_row(out.frames,f->byte_offset,receiver_id+":esf_raw_sensor",axes);
                } else if(const auto* m=std::get_if<EsfMeas>(&x.payload)) {
                    ++a.result.meas_frames;Axes axes;
                    for(std::size_t i=0;i<m->measurements.size();++i)
                        a.sensor(f->byte_offset,i,m->measurements[i],m->sensor_time,m->calibrated_time_tag_ms,axes,false);
                    frame_row(out.frames,f->byte_offset,m->sensor_time.clock_domain,axes);
                } else if(const auto* s=std::get_if<EsfStatus>(&x.payload)) {
                    event(out.diagnostics,f->byte_offset,"ESF_STATUS","iTOW="+std::to_string(s->itow_ms)+";fusion_mode="+std::to_string(s->fusion_mode));
                    for(const auto& q:s->sensors)event(out.diagnostics,f->byte_offset,"ESF_SENSOR_STATUS",
                        "type="+std::to_string(q.data_type)+";frequency_hz="+std::to_string(q.frequency_hz)+
                        ";status1="+std::to_string(q.status1)+";status2="+std::to_string(q.status2)+";faults="+std::to_string(q.faults));
                } else if(const auto* s=std::get_if<EsfIns>(&x.payload)) {
                    auto& o=out.dynamics;o<<f->byte_offset<<','<<int(s->navigation_group)<<','<<s->itow_ms<<','<<bool(s->measurement_time.native_tick);
                    for(const auto& q:s->angular_rate_radps){o<<',';cell(o,q.value);}
                    for(const auto& q:s->gravity_free_acceleration_mps2){o<<',';cell(o,q.value);}
                    for(const auto& q:s->angular_rate_radps)o<<','<<q.usable();
                    for(const auto& q:s->gravity_free_acceleration_mps2)o<<','<<q.usable();
                    o<<'\n';
                } else if(const auto* s=std::get_if<EsfAlg>(&x.payload)) {
                    out.alignment<<f->byte_offset<<','<<int(s->navigation_group)<<','<<s->itow_ms<<','<<bool(s->measurement_time.native_tick)
                        <<','<<s->yaw_rad<<','<<s->pitch_rad<<','<<s->roll_rad<<','<<unsigned(s->alignment_status)<<','<<unsigned(s->error)
                        <<','<<s->automatic_alignment_running<<','<<s->angles_in_range()<<','<<s->usable_alignment_angles()<<'\n';
                } else if(std::holds_alternative<EsfResetAlg>(x.payload))
                    event(out.diagnostics,f->byte_offset,"ESF_RESETALG","Captured command; reset not confirmed");
            } else if(is_nav_status(*f)) {
                const auto x=decode_nav_status(*f,receiver_id,source_id);
                if(startup && x.milliseconds_since_startup<*startup) {
                    event(out.diagnostics,f->byte_offset,"STARTUP_COUNTER_BACKWARD","Possible reboot or counter wrap; not confirmed");
                    a.cut_all("startup_counter_backward");evidence_cut();
                }
                startup=x.milliseconds_since_startup;
                if(x.measurement_time.native_tick) {
                    if(last_status_tick&&x.itow_ms<*last_status_tick)++status_cycle;
                    last_status_tick=x.itow_ms;
                    statuses[{generation,status_cycle,x.itow_ms}].push_back({offset,x.week_set,x.tow_set});
                }
                event(out.diagnostics,f->byte_offset,"NAV_STATUS","iTOW="+std::to_string(x.itow_ms)+
                    ";flags="+std::to_string(x.flags)+";startup_ms="+std::to_string(x.milliseconds_since_startup));
            } else if(is_nav_pvt(*f)) {
                const auto x=decode_nav_pvt(*f,receiver_id,source_id);
                out.pvt<<f->byte_offset<<','<<int(x.navigation_group)<<','<<x.itow_ms<<','<<bool(x.measurement_time.native_tick)
                    <<','<<unsigned(x.native_fix_type)<<','<<x.fix_ok<<','<<x.usable_3d_position()<<','<<x.latitude_deg<<','<<x.longitude_deg
                    <<','<<x.ellipsoidal_height_m<<','<<x.velocity_ned_mps.x()<<','<<x.velocity_ned_mps.y()<<','<<x.velocity_ned_mps.z()
                    <<','<<x.horizontal_accuracy_m<<','<<x.vertical_accuracy_m<<','<<x.speed_accuracy_mps<<','<<int(x.carrier_solution)<<'\n';
            } else if(is_nav_att(*f)) {
                const auto x=decode_nav_att(*f,receiver_id,source_id);
                auto& o=out.attitude;o<<f->byte_offset<<','<<int(x.navigation_group)<<','<<x.itow_ms<<','<<bool(x.measurement_time.native_tick);
                for(const auto& q:x.attitude_rad){o<<',';cell(o,q.value);}
                for(const auto& q:x.attitude_rad)o<<','<<q.usable();
                for(auto q:x.reported_accuracy_rad)o<<','<<q;
                o<<'\n';
            }
        } catch(const std::invalid_argument& e) {
            ++a.result.decode_failures;
            ++a.result.failed_messages[std::to_string(f->id.message_class)+":"+std::to_string(f->id.message_id)];
            event(out.diagnostics,f->byte_offset,"DECODE_FAILURE",e.what());
            if(is_mon_ver(*f)||is_ack(*f)||is_cfg_valget(*f))++a.result.configuration_failures;
            else if(is_esf(*f)||is_rawx(*f)||is_nav_clock(*f)||is_nav_status(*f)||is_nav_timegps(*f)) {
                a.cut_all("decode_failure");evidence_cut();
            }
        }
    }
    // Match exact iTOW in the same receiver evidence generation and candidate cycle.
    // Repeated status rows are ambiguous even if flags agree; never borrow the most recent status.
    std::map<StatusKey,std::size_t> clock_counts;
    for(const auto& row:clocks)if(row.clock.measurement_time.native_tick)
        ++clock_counts[{row.generation,row.cycle,row.clock.itow_ms}];
    const ClockRow* previous_clock=nullptr;
    bool previous_confirmed=false;
    for(const auto& row:clocks) {
        const auto& x=row.clock;
        const StatusKey key{row.generation,row.cycle,x.itow_ms};
        const auto it=statuses.find(key);
        const bool unique_clock=clock_counts[key]==1;
        const StatusRow* status=nullptr;
        if(x.measurement_time.native_tick&&unique_clock&&it!=statuses.end()&&it->second.size()==1)status=&it->second.front();
        const bool confirmed=status&&status->week&&status->tow;
        if(confirmed)++a.result.clock_gnss_time_confirmed;
        const char* evidence=!x.measurement_time.native_tick?"invalid_itow":
            !unique_clock?"ambiguous_clock":it==statuses.end()?"missing_status":it->second.size()!=1?"ambiguous_status":
            confirmed?"week_tow_set":"week_or_tow_unset";
        auto& o=out.clock;o<<x.source.byte_offset.value_or(0)<<','<<x.itow_ms<<','<<bool(x.measurement_time.native_tick)<<',';
        cell(o,row.segment);o<<','<<x.clock_bias_ns<<','<<x.clock_drift_nsps<<','<<x.time_accuracy_ns<<','<<x.frequency_accuracy_psps<<','<<evidence<<',';
        if(status)o<<status->offset<<','<<status->week<<','<<status->tow;
        else o<<",,";
        o<<'\n';
        if(previous_clock&&previous_confirmed&&confirmed&&row.segment&&row.segment==previous_clock->segment&&
           row.generation==previous_clock->generation&&row.cycle==previous_clock->cycle&&x.itow_ms>previous_clock->clock.itow_ms) {
            const auto& prev=previous_clock->clock;
            const double dt=(x.itow_ms-prev.itow_ms)*0.001;
            const double db=double(x.clock_bias_ns)-prev.clock_bias_ns;
            const double integrated=(double(x.clock_drift_nsps)+prev.clock_drift_nsps)*0.5*dt;
            out.clock_consistency<<*row.segment<<','<<prev.source.byte_offset.value_or(0)<<','<<x.source.byte_offset.value_or(0)
                <<','<<dt<<','<<db<<','<<integrated<<','<<db-integrated<<'\n';
            ++a.result.clock_confirmed_intervals;++a.result.clock_consistency_intervals;
        }
        previous_clock=&row;previous_confirmed=confirmed;
    }
    a.result.reader=reader.stats();
    if(a.result.reader.bytes_read>previous_end)event(out.diagnostics,previous_end,"WIRE_TAIL","Unparsed trailing bytes");
    export_epochs(a);export_statistics(a);
    const auto imu=std::accumulate(a.result.raw_axes.begin(),a.result.raw_axes.end(),std::uint64_t{0})+
        std::accumulate(a.result.meas_axes.begin(),a.result.meas_axes.end(),std::uint64_t{0});
    const bool integrity=a.result.decode_failures==0 && a.result.empty_esf_meas==0 && a.result.reader.discarded_bytes==0 &&
        a.result.reader.checksum_failures==0 && a.result.reader.truncated_candidates==0 && a.result.reader.oversized_candidates==0 && a.result.reader.invalid_nmea_candidates==0;
    auto has_interval=[&](const std::string& name) {
        const auto it=a.series.find(name);
        if(it==a.series.end())return false;
        return std::any_of(it->second.segments.begin(),it->second.segments.end(),
            [](const Segment& s){return !s.positive.empty();});
    };
    std::map<std::pair<std::string,std::uint64_t>,std::uint64_t> complete;
    for(const auto& [key,e]:a.epochs)if(e.complete())++complete[{key.domain,key.segment}];
    const bool imu_interval=std::any_of(complete.begin(),complete.end(),
        [](const auto& item){return item.second>=2;});
    const bool coverage=has_interval("RAWX:gpst_ns") &&
        has_interval("NAV-CLOCK:itow_ms") && a.result.clock_confirmed_intervals>0 && imu_interval;
    a.result.status=coverage&&integrity?SensorAuditStatus::Success:
        (imu||a.result.rawx_timed||a.result.clock_timed?SensorAuditStatus::PartialData:SensorAuditStatus::NoUsableData);
    out.diagnostics<<",\"SYNC_STATUS\",\"UNRESOLVED: no independently paired sensor-to-GPST anchors\"\n";
    for(auto* o:streams)if(!*o)throw std::runtime_error("Sensor audit output failure");
    return a.result;
}
}
