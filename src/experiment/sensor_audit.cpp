#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <locale>
#include <map>
#include <ostream>
#include <stdexcept>

namespace navref::experiment {
namespace {
using namespace io;
struct Series {
    std::uint64_t samples{0},duplicates{0},backwards{0},breaks{0};
    std::optional<std::int64_t> previous;
    std::vector<double> positive;
    /** @brief Collect native intervals. @param tick Tag. @param reset Explicit continuity break. */
    void add(std::optional<std::int64_t> tick,bool reset=false) {
        ++samples;
        if(reset || !tick) {++breaks;previous.reset();}
        if(!tick) return;
        if(previous) {
            if(*tick==*previous) ++duplicates;
            else if(*tick<*previous) ++backwards;
            else positive.push_back(static_cast<double>(static_cast<long double>(*tick)-*previous));
        }
        previous=tick;
    }
};

/** @brief Escape a CSV text field. @param out Stream. @param s Text. */
void quote(std::ostream& out,const std::string& s) {
    out<<'"';for(char ch:s) {if(ch=='"') out<<'"';out<<ch;}out<<'"';
}
/** @brief Write an optional numeric field. @param out Stream. @param x Value. */
template<class T> void cell(std::ostream& out,const std::optional<T>& x) {if(x) out<<*x;}
/** @brief Determine inertial axis index. @param t Type. @return Axis or absence. */
std::optional<std::size_t> axis(EsfSensorType t) {
    switch(t) {
    case EsfSensorType::GyroscopeX:return 0;case EsfSensorType::GyroscopeY:return 1;
    case EsfSensorType::GyroscopeZ:return 2;case EsfSensorType::AccelerometerX:return 3;
    case EsfSensorType::AccelerometerY:return 4;case EsfSensorType::AccelerometerZ:return 5;
    default:return std::nullopt;
    }
}
using Axes=std::array<std::vector<std::uint32_t>,6>;
/** @brief Export native axis completeness/tag spread. @param out Stream. @param offset Byte offset.
 * @param domain Clock label. @param axes Original per-axis ticks. */
void frame_row(std::ostream& out,std::uint64_t offset,const std::string& domain,const Axes& axes) {
    unsigned present=0,repeated=0;
    std::uint32_t lo=0xffffffffu,hi=0;
    for(const auto& a:axes) {
        if(!a.empty()) ++present;
        if(a.size()>1) ++repeated;
        for(auto t:a) {lo=std::min(lo,t);hi=std::max(hi,t);}
    }
    out<<offset<<',';quote(out,domain);out<<','<<present<<','<<repeated<<',';
    if(present==6 && repeated==0) out<<static_cast<std::uint64_t>(hi)-lo;
    out<<'\n';
}
/** @brief Export sensor word with native time. @param out Stream. @param series Statistics.
 * @param offset Frame offset. @param i Record index. @param s Word. @param t Time.
 * @param calib Optional receiver-local tag. @param axes Frame tags. */
void sensor_row(std::ostream& out,std::map<std::string,Series>& series,std::uint64_t offset,
    std::size_t i,const EsfSensorWord& s,const MeasurementTime& t,std::optional<std::uint32_t> calib,Axes& axes) {
    out<<offset<<','<<i<<',';quote(out,t.clock_domain);out<<',';cell(out,t.native_tick);
    out<<','<<unsigned(s.data_type)<<','<<s.raw_word<<','<<int(s.compatibility)<<','<<int(s.unit)<<',';
    cell(out,s.value);out<<',';cell(out,calib);out<<'\n';
    if(s.compatibility!=EsfTypeCompatibility::Supported || !s.value || !t.native_tick) return;
    series[t.clock_domain+":type:"+std::to_string(s.data_type)].add(t.native_tick);
    if(const auto k=axis(s.sensor_type)) axes[*k].push_back(static_cast<std::uint32_t>(*t.native_tick));
}
/** @brief Export a diagnostic. @param out Stream. @param offset Byte offset.
 * @param kind Event. @param detail Description. */
void event(std::ostream& out,std::uint64_t offset,const std::string& kind,const std::string& detail) {
    out<<offset<<',';quote(out,kind);out<<',';quote(out,detail);out<<'\n';
}
/** @brief Extract reported GPST in ns. @param t Timestamp. @return Optional integer. */
std::optional<std::int64_t> gpst(const MeasurementTime& t) {
    return t.gpst?std::optional<std::int64_t>(t.gpst->gpst_ns()):std::nullopt;
}
}

/** @brief Audit native sensor and GNSS timestamps with no assumed synchronization. */
SensorAuditResult audit_sensor_timing(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,std::ostream& sensors,std::ostream& gnss,std::ostream& frames,
    std::ostream& summary,std::ostream& diagnostics) {
    if(receiver_id.empty() || source_id.empty()) throw std::invalid_argument("Empty audit identity");
    for(auto* out:{&sensors,&gnss,&frames,&summary,&diagnostics}) {
        out->imbue(std::locale::classic());*out<<std::setprecision(17);
    }
    sensors<<"byte_offset,record,clock_domain,native_tick,data_type,raw_word,compatibility,unit,value,calib_receiver_ms\n";
    gnss<<"byte_offset,message,week,tow_s,itow_ms,ftow_ns,gpst_ns,time_quality,flags,receiver_clock_reset,time_accuracy_ns,num_observations\n";
    frames<<"byte_offset,stream,present_axes,repeated_axes,complete_unique_axis_tag_span_ticks\n";
    summary<<"stream,interval_unit,samples,duplicates,backwards,explicit_breaks,positive_intervals,p50,p95,max,gaps_gt_1_5_p50\n";
    diagnostics<<"byte_offset,event,detail\n";
    std::map<std::string,Series> series;
    UbxReader reader(input);SensorAuditResult result;
    while(const auto f=reader.next()) {
        try {
            if(is_rawx(*f)) {
                const auto x=decode_rawx(*f,receiver_id,source_id);++result.rawx_frames;
                const auto& e=x.epoch;const auto t=gpst(e.measurement_time);
                const bool reset=e.receiver_clock_reset.value_or(false);
                series["RAWX:gpst_ns"].add(t,reset);
                gnss<<f->byte_offset<<",RAWX,";cell(gnss,e.native_gps_week);gnss<<',';cell(gnss,e.native_tow_s);
                gnss<<",,,";cell(gnss,t);gnss<<','<<int(e.measurement_time.quality)<<','
                    <<unsigned(x.receiver_status)<<','<<reset<<",,"<<e.observations.size()<<'\n';
                if(reset) event(diagnostics,f->byte_offset,"RAWX_CLOCK_RESET","GNSS boundary; sensor reset not inferred");
            } else if(is_nav_timegps(*f)) {
                const auto x=decode_nav_timegps(*f,receiver_id,source_id);++result.timegps_frames;
                const std::string name=f->id.message_class==1?"NAV-TIMEGPS":"NAV2-TIMEGPS";
                const auto t=gpst(x.measurement_time);series[name+":gpst_ns"].add(t);
                gnss<<f->byte_offset<<','<<name<<','<<x.week<<",,"<<x.itow_ms<<','<<x.ftow_ns<<',';
                cell(gnss,t);gnss<<','<<int(x.measurement_time.quality)<<','<<unsigned(x.valid)<<",,"<<x.accuracy_ns<<",\n";
            } else if(is_esf(*f)) {
                const auto x=decode_esf(*f,receiver_id,source_id);
                if(const auto* raw=std::get_if<EsfRaw>(&x.payload)) {
                    ++result.raw_frames;Axes axes;
                    for(std::size_t i=0;i<raw->measurements.size();++i) {
                        const auto& m=raw->measurements[i];
                        sensor_row(sensors,series,f->byte_offset,i,m.measurement,m.sensor_time,std::nullopt,axes);
                    }
                    frame_row(frames,f->byte_offset,receiver_id+":esf_raw_sensor",axes);
                } else if(const auto* m=std::get_if<EsfMeas>(&x.payload)) {
                    ++result.meas_frames;Axes axes;
                    for(std::size_t i=0;i<m->measurements.size();++i)
                        sensor_row(sensors,series,f->byte_offset,i,m->measurements[i],m->sensor_time,m->calibrated_time_tag_ms,axes);
                    frame_row(frames,f->byte_offset,m->sensor_time.clock_domain,axes);
                } else if(const auto* s=std::get_if<EsfStatus>(&x.payload)) {
                    event(diagnostics,f->byte_offset,"ESF_STATUS","iTOW="+std::to_string(s->itow_ms)+";fusion_mode="+std::to_string(s->fusion_mode));
                    for(const auto& a:s->sensors) event(diagnostics,f->byte_offset,"ESF_SENSOR_STATUS",
                        "type="+std::to_string(a.data_type)+";frequency_hz="+std::to_string(a.frequency_hz)+
                        ";status1="+std::to_string(a.status1)+";status2="+std::to_string(a.status2)+";faults="+std::to_string(a.faults));
                } else if(std::holds_alternative<EsfResetAlg>(x.payload))
                    event(diagnostics,f->byte_offset,"ESF_RESETALG","Captured command; reset not confirmed");
            } else if(is_nav_status(*f)) {
                const auto x=decode_nav_status(*f,receiver_id,source_id);
                event(diagnostics,f->byte_offset,"NAV_STATUS","iTOW="+std::to_string(x.itow_ms)+
                    ";flags="+std::to_string(x.flags)+";startup_ms="+std::to_string(x.milliseconds_since_startup));
            }
        } catch(const std::invalid_argument& e) {
            ++result.decode_failures;event(diagnostics,f->byte_offset,"DECODE_FAILURE",e.what());
        }
    }
    for(auto& [name,s]:series) {
        std::sort(s.positive.begin(),s.positive.end());
        quote(summary,name);summary<<','<<(name.find(":gpst_ns")!=std::string::npos?"ns":"native_tick")
            <<','<<s.samples<<','<<s.duplicates<<','<<s.backwards<<','<<s.breaks<<','<<s.positive.size()<<',';
        if(!s.positive.empty()) {
            const auto med=s.positive[(s.positive.size()-1)/2];
            const auto p95=s.positive[static_cast<std::size_t>(std::ceil(.95*s.positive.size()))-1];
            summary<<med<<','<<p95<<','<<s.positive.back()<<','
                <<std::count_if(s.positive.begin(),s.positive.end(),[&](double x){return x>1.5*med;});
        } else summary<<",,,";
        summary<<'\n';
    }
    result.reader=reader.stats();
    diagnostics<<",\"SYNC_STATUS\",\"UNRESOLVED: no independently paired sensor-to-GPST anchors\"\n";
    for(auto* out:{&sensors,&gnss,&frames,&summary,&diagnostics})
        if(!*out) throw std::runtime_error("Sensor audit output failure");
    return result;
}
}
