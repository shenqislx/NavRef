#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"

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
#include <vector>

namespace navref::experiment {
namespace {
using namespace io;
using Tick=std::int64_t;
using Signature=std::array<std::uint32_t,6>;

/** @brief Escape CSV text. @param out Stream. @param s Text. */
void quote(std::ostream& out,const std::string& s) {
    out<<'"';for(char ch:s) {if(ch=='"') out<<'"';out<<ch;}out<<'"';
}
/** @brief Write optional numeric field. @param out Stream. @param x Value. */
template<class T> void cell(std::ostream& out,const std::optional<T>& x) {if(x) out<<*x;}
/** @brief Export event. @param out Stream. @param offset Offset. @param kind Event. @param detail Description. */
void event(std::ostream& out,std::uint64_t offset,const std::string& kind,const std::string& detail) {
    out<<offset<<',';quote(out,kind);out<<',';quote(out,detail);out<<'\n';
}
/** @brief Map inertial axis. @param t Type. @return Index or absence. */
std::optional<std::size_t> axis(EsfSensorType t) {
    switch(t) {
    case EsfSensorType::GyroscopeX:return 0;case EsfSensorType::GyroscopeY:return 1;
    case EsfSensorType::GyroscopeZ:return 2;case EsfSensorType::AccelerometerX:return 3;
    case EsfSensorType::AccelerometerY:return 4;case EsfSensorType::AccelerometerZ:return 5;
    default:return std::nullopt;
    }
}
/** @brief Extract native GPST representation. @param t Time. @return Integer nanoseconds if present. */
std::optional<Tick> gpst(const MeasurementTime& t) {
    return t.gpst?std::optional<Tick>(t.gpst->gpst_ns()):std::nullopt;
}
/** @brief Difference without signed integer overflow. @param a Later tag. @param b Earlier tag. @return Delta. */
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
    /** @brief Mark a continuity boundary, not a verified reset. @param why Reason. */
    void cut(const std::string& why) {pending=why;++breaks;}
    /** @brief Add valid or missing native time. @param tick Time. @param offset Offset.
     * @param why Explicit reason. @return Candidate segment ID for valid tag. */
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
    /** @brief Order window keys. @param b Other key. @return Strict order. */
    bool operator<(const WindowKey& b) const {
        return std::tie(seconds,epoch,index,stream,segment)<std::tie(b.seconds,b.epoch,b.index,b.stream,b.segment);
    }
};
struct Window {
    std::uint64_t first_offset{0},last_offset{0},samples{0},duplicates{0},backwards{0};
    Tick first{0},last{0};
    std::vector<double> intervals;
    /** @brief Accumulate within a file-order window. @param t Native tag. @param o Offset. */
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
    /** @brief Invalidate the current window anchor. */
    void cut() {origin.reset();current.reset();++epoch;}
    /** @brief Advance file-order RAWX anchor. @param t Approximate GPST. @param reset Reset flag. */
    void anchor(std::optional<Tick> t,bool reset) {
        if(reset || !t || (current && *t<*current)) cut();
        if(!t) return;
        if(!origin) origin=t;
        current=t;
    }
    /** @brief Accumulate a sample in 10/60-second RAWX-labeled file windows.
     * @param stream Stream. @param seg Segment. @param t Native tag. @param offset Byte offset. */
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
    /** @brief Order exact native tag groups. @param b Other key. @return Strict order. */
    bool operator<(const EpochKey& b) const {return std::tie(domain,segment,tick)<std::tie(b.domain,b.segment,b.tick);}
};
struct Epoch {
    std::uint64_t first_offset{0},last_offset{0};
    std::array<unsigned,6> counts{};
    Signature signature{};
    /** @brief Add an axis measurement to exact-tag group. @param k Axis. @param bits Raw field. @param offset Offset. */
    void add(std::size_t k,std::uint32_t bits,std::uint64_t offset) {
        if(std::all_of(counts.begin(),counts.end(),[](auto x){return x==0;})) first_offset=offset;
        ++counts[k];signature[k]=bits;last_offset=offset;
    }
    /** @brief Check unique six-axis coverage. @return True when each axis appears exactly once. */
    bool complete() const {return std::all_of(counts.begin(),counts.end(),[](auto x){return x==1;});}
};
struct Domain {
    std::uint64_t segment{0};
    std::string pending;
    std::map<unsigned,Tick> previous;
    /** @brief Start a new candidate domain segment on next observation. @param why Reason. */
    void cut(const std::string& why) {pending=why;previous.clear();}
    /** @brief Check per-type time before inserting a record. @param type Sensor type. @param tick Native tag.
     * @return Boundary reason, or empty. */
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
/** @brief Return range and median for a unique three-axis group. @param a Axis tags. @param start First axis.
 * @return Span and median when each axis appears once. */
std::optional<std::pair<Tick,Tick>> triple(const Axes& a,std::size_t start) {
    if(a[start].size()!=1 || a[start+1].size()!=1 || a[start+2].size()!=1) return std::nullopt;
    std::array<Tick,3> t{a[start][0],a[start+1][0],a[start+2][0]};std::sort(t.begin(),t.end());
    return std::pair<Tick,Tick>{t[2]-t[0],t[1]};
}
/** @brief Export per-frame tag spread diagnostics. @param out Stream. @param offset Byte offset.
 * @param domain Domain. @param axes Tags. */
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
/** @brief Return nearest-rank quantile of sorted intervals. @param s Nonempty sorted values. @param q Quantile. @return Value. */
double quantile(const std::vector<double>& s,double q) {return s[static_cast<std::size_t>(std::ceil(q*s.size()))-1];}
/** @brief Export interval moments, quantiles and threshold counts. @param out Stream. @param v Intervals. */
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
    /** @brief Cut all known diagnostic streams on unlocalized integrity evidence. @param why Reason. */
    void cut_all(const std::string& why) {
        for(auto& [k,s]:series) s.cut(why);
        for(auto& [k,d]:domains) d.cut(why);
        windows.cut();
    }
    /** @brief Track GNSS time streams. @param name Stream. @param t Time. @param offset Offset. @param why Boundary. */
    void gnss_time(const std::string& name,std::optional<Tick> t,std::uint64_t offset,const std::string& why={}) {
        auto& s=series[name];s.unit="ns";const auto id=s.add(t,offset,why);
        if(id&&t) windows.add(name,*id,*t,offset);
    }
    /** @brief Export one sensor measurement and collect timing evidence.
     * @param offset Offset. @param i Record. @param s Word. @param t Native time.
     * @param calib Optional local calibrated tag. @param axes Frame tags. @param raw RAW stream flag. */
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
 
/** @brief Return stable audit coverage status. */
const char* sensor_audit_status_name(SensorAuditStatus status) noexcept {
    switch(status){case SensorAuditStatus::Success:return "Success";
    case SensorAuditStatus::PartialData:return "PartialData";default:return "NoUsableData";}
}
