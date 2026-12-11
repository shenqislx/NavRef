#include "navref/experiment/clock_assessment.hpp"
#include "navref/io/ubx_protocol.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <optional>
#include <ostream>
#include <set>
#include <stdexcept>
#include <tuple>

namespace navref::experiment {
namespace {
using namespace io;
constexpr std::uint64_t kCounterMod=1ULL<<32;
constexpr std::uint64_t kWeekMs=604800000;
constexpr std::int64_t kNsPerSecond=1000000000;
constexpr std::array<unsigned,3> kWindows{10,60,600};
constexpr double kTrainingSeconds=600;

struct Moments {
    std::uint64_t n{0};
    double mean{0},m2{0},min{0},max{0};
    /**
     * @brief Accumulate stable online moments.
     * @param x Finite observation.
     */
    void add(double x) {
        if(!n)min=max=x;else {min=std::min(min,x);max=std::max(max,x);}
        ++n;const double d=x-mean;mean+=d/double(n);m2+=d*(x-mean);
    }
    /**
     * @brief Export counts and population moments.
     * @param o Output stream.
     */
    void write(std::ostream& o) const {
        o<<n<<',';
        if(n)o<<min<<','<<max<<','<<mean<<','<<std::sqrt(std::max(0.0,m2/double(n)));
        else o<<",,,";
    }
};

struct Counter {
    std::optional<std::uint64_t> last;
    std::uint64_t unwrapped{0};
    /**
     * @brief Update a native counter; accept only near-boundary, small modular steps.
     * @param raw Native counter.
     * @param modulus Counter modulus.
     * @param max_wrap_step Explicit conservative wrap acceptance limit.
     * @return 0 normal, 1 candidate wrap, 2 backward boundary.
     */
    unsigned update(std::uint64_t raw,std::uint64_t modulus,std::uint64_t max_wrap_step) {
        if(!last){last=raw;unwrapped=raw;return 0;}
        unsigned state=0;
        if(raw>=*last)unwrapped+=raw-*last;
        else if(*last>=modulus-max_wrap_step && raw<=max_wrap_step &&
                modulus-*last+raw<=max_wrap_step) {
            unwrapped+=modulus-*last+raw;state=1;
        } else {unwrapped=raw;state=2;}
        last=raw;return state;
    }
};

struct Endpoint {
    std::int64_t gpst_ns;
    std::uint64_t tick,offset;
};
struct RateWindow {
    std::optional<Endpoint> first,last;
    std::uint64_t bucket{0},pairs{0};
    /**
     * @brief Begin a window with an output-order endpoint.
     * @param p Endpoint.
     * @param b Window index.
     */
    void start(Endpoint p,std::uint64_t b) {first=last=p;bucket=b;pairs=1;}
};
struct Stream {
    Counter counter;
    std::uint64_t id{0},count{0},duplicates{0},wraps{0},first_tick{0},last_tick{0},first_offset{0},last_offset{0};
    std::string reason{"first_sample"};
    Moments cadence;
    std::array<RateWindow,3> windows;
    std::optional<double> training_rate;
    std::optional<std::int64_t> anchor_origin;
    std::optional<Endpoint> training_first,training_last;
    bool training_frozen{false};
    Moments holdout_rate_error_ppm;
};

struct Fit {
    Counter uptime,itow;
    std::uint64_t id{0},first_offset{0},last_offset{0},u0{0},g0{0};
    std::uint64_t n{0};
    double mx{0},my{0},sxx{0},sxy{0},syy{0};
    bool frozen{false};
    Moments holdout;
    std::string reason{"first_valid_status"};
    /**
     * @brief Add a same-message status pair to training or held-out residuals.
     * @param u Unwrapped uptime milliseconds.
     * @param g Unwrapped native iTOW milliseconds.
     * @param offset Source position.
     */
    void add(std::uint64_t u,std::uint64_t g,std::uint64_t offset) {
        if(!n){u0=u;g0=g;first_offset=offset;}
        last_offset=offset;
        const double x=double(u-u0)*.001;
        const double y=(double(g-g0)-double(u-u0))*1e6;
        if(x>=kTrainingSeconds)frozen=true;
        if(frozen) {
            if(n>=2&&sxx>0)holdout.add(y-(my+sxy/sxx*(x-mx)));
            return;
        }
        ++n;const double dx=x-mx,dy=y-my;
        mx+=dx/double(n);my+=dy/double(n);
        sxx+=dx*(x-mx);sxy+=dx*(y-my);syy+=dy*(y-my);
    }
};

/**
 * @brief Identify an inertial sensor type without relying on contiguous IDs.
 * @param t Named type.
 * @return True for one of the six inertial axes.
 */
bool inertial(EsfSensorType t) {
    return t==EsfSensorType::GyroscopeX||t==EsfSensorType::GyroscopeY||
        t==EsfSensorType::GyroscopeZ||t==EsfSensorType::AccelerometerX||
        t==EsfSensorType::AccelerometerY||t==EsfSensorType::AccelerometerZ;
}

/**
 * @brief Write a quoted CSV field.
 * @param o Output stream.
 * @param s Text.
 */
void quote(std::ostream& o,const std::string& s) {
    o<<'"';for(char ch:s){if(ch=='"')o<<'"';o<<ch;}o<<'"';
}
struct Assessment {
    ClockAssessmentOutputs out;
    ClockAssessmentResult result;
    std::map<std::string,Stream> streams;
    std::set<std::uint16_t> providers;
    std::optional<std::int64_t> gpst;
    std::uint64_t last_rawx_offset{0};
    std::uint64_t generation{0};
    Fit fit;

    /**
     * @brief Emit boundary and diagnostic provenance.
     * @param offset Byte offset.
     * @param kind Event.
     * @param detail Description.
     */
    void event(std::uint64_t offset,const std::string& kind,const std::string& detail) {
        out.events<<offset<<','<<generation<<',';quote(out.events,kind);out.events<<',';quote(out.events,detail);out.events<<'\n';
    }

    /**
     * @brief Flush one file-order rate window.
     * @param name Stream identity.
     * @param s Sensor segment.
     * @param w Window.
     * @param seconds Nominal window duration.
     */
    void flush_window(const std::string& name,Stream& s,RateWindow& w,unsigned seconds) {
        if(!w.first)return;
        auto& o=out.windows;quote(o,name);o<<','<<generation<<','<<s.id<<','<<seconds<<','<<w.bucket<<','<<w.pairs
            <<','<<w.first->gpst_ns<<','<<w.last->gpst_ns<<','<<w.first->tick<<','<<w.last->tick
            <<','<<w.first->offset<<','<<w.last->offset<<',';
        const double dt=double(w.last->gpst_ns-w.first->gpst_ns)*1e-9;
        if(dt>0&&w.last->tick>w.first->tick) {
            const double rate=double(w.last->tick-w.first->tick)/dt;
            o<<dt<<','<<rate;++result.rate_windows;
            if(seconds==600 && w.bucket>0 && dt>=540 && s.training_rate)
                s.holdout_rate_error_ppm.add((rate / *s.training_rate-1)*1e6);
        } else o<<',';
        o<<'\n';w={};
    }

    /**
     * @brief Flush a sensor segment and reset bounded accumulators.
     * @param name Stream.
     * @param s State.
     * @param reason Next boundary reason.
     */
    void close_stream(const std::string& name,Stream& s,const std::string& reason) {
        for(std::size_t i=0;i<kWindows.size();++i)flush_window(name,s,s.windows[i],kWindows[i]);
        if(s.count) {
            auto& o=out.segments;quote(o,name);o<<','<<generation<<','<<s.id<<',';quote(o,s.reason);
            o<<','<<s.first_offset<<','<<s.last_offset<<','<<s.first_tick<<','<<s.last_tick
                <<','<<s.count<<','<<s.duplicates<<','<<s.wraps<<',';
            s.cadence.write(o);o<<',';
            if(s.training_rate)o<<*s.training_rate;
            o<<',';s.holdout_rate_error_ppm.write(o);o<<'\n';
            const auto id=s.id+1;s={};s.id=id;
        } else {const auto id=s.id;s={};s.id=id;}
        s.reason=reason;
    }

    /**
     * @brief Flush same-message uptime-to-iTOW fit and held-out validation.
     * @param reason Next boundary.
     */
    void close_fit(const std::string& reason) {
        if(fit.n) {
            auto& o=out.uptime;o<<generation<<','<<fit.id<<',';quote(o,fit.reason);
            o<<','<<fit.first_offset<<','<<fit.last_offset<<','<<fit.u0<<','<<fit.g0<<','<<fit.n<<',';
            if(fit.n>=2&&fit.sxx>0) {
                const double slope=fit.sxy/fit.sxx;
                const double offset=double(fit.g0)-double(fit.u0)+(fit.my-slope*fit.mx)*1e-6;
                o<<offset<<','<<slope<<','<<std::sqrt(std::max(0.0,(fit.syy-fit.sxy*slope)/double(fit.n)));
                ++result.uptime_fits;
            } else o<<",,";
            o<<',';fit.holdout.write(o);o<<'\n';
            const auto id=fit.id+1;fit={};fit.id=id;
        } else {const auto id=fit.id;fit={};fit.id=id;}
        fit.reason=reason;
    }

    /**
     * @brief Cut all timing evidence at a global integrity or receiver boundary.
     * @param offset Byte offset.
     * @param reason Boundary reason.
     */
    void cut(std::uint64_t offset,const std::string& reason) {
        event(offset,"boundary",reason);
        for(auto& [name,s]:streams)close_stream(name,s,reason);
        close_fit(reason);gpst.reset();++generation;++result.global_boundaries;
    }

    /**
     * @brief Update sensor stream with candidate modular unwrapping.
     * @param name Stream.
     * @param tick Native tag.
     * @param offset Byte offset.
     * @param max_wrap_step Wrap acceptance limit in native ticks.
     */
    void sensor(const std::string& name,std::uint32_t tick,std::uint64_t offset,std::uint64_t max_wrap_step) {
        auto& s=streams[name];
        const auto prev=s.counter.unwrapped;
        const auto state=s.counter.update(tick,kCounterMod,max_wrap_step);
        if(state==2) {
            close_stream(name,s,"backward_tag");s.counter.update(tick,kCounterMod,max_wrap_step);
            ++result.sensor_boundaries;event(offset,"sensor_boundary",name);
        } else if(state==1){++s.wraps;++result.sensor_wraps;event(offset,"candidate_wrap",name);}
        const auto u=s.counter.unwrapped;
        if(!s.count){s.first_tick=u;s.first_offset=offset;}
        else if(u==prev)++s.duplicates;
        else s.cadence.add(double(u-prev));
        ++s.count;s.last_tick=u;s.last_offset=offset;
    }

    /**
     * @brief Pair latest fresh sensor tags with RAWX in file order, not physical time.
     * @param t Approximate RAWX GPST in ns.
     * @param offset RAWX byte offset.
     */
    void anchor(std::int64_t t,std::uint64_t offset) {
        if(gpst&&t==*gpst)return; // duplicate RAWX time is not an independent endpoint
        for(auto& [name,s]:streams) {
            if(!s.count||(gpst&&s.last_offset<=last_rawx_offset))continue;
            const Endpoint p{t,s.last_tick,s.last_offset};
            if(!s.anchor_origin)s.anchor_origin=t;
            const auto elapsed=t-*s.anchor_origin;
            for(std::size_t i=0;i<kWindows.size();++i) {
                auto& w=s.windows[i];
                const auto b=static_cast<std::uint64_t>(elapsed/(kNsPerSecond*kWindows[i]));
                if(!w.first||b!=w.bucket){flush_window(name,s,w,kWindows[i]);w.start(p,b);}
                else {w.last=p;++w.pairs;}
            }
            if(!s.training_first)s.training_first=p;
            if(double(elapsed)*1e-9<kTrainingSeconds)s.training_last=p;
            else {
                if(!s.training_frozen) {
                    s.training_frozen=true;
                    if(s.training_last&&s.training_last->gpst_ns>s.training_first->gpst_ns&&
                       s.training_last->tick>s.training_first->tick)
                        s.training_rate=double(s.training_last->tick-s.training_first->tick)/
                            (double(s.training_last->gpst_ns-s.training_first->gpst_ns)*1e-9);
                }
            }
        }
        gpst=t;last_rawx_offset=offset;
    }

    /**
     * @brief Consume valid NAV-STATUS same-message time pairs.
     * @param x Decoded status.
     * @param offset Byte offset.
     */
    void status(const NavStatusResult& x,std::uint64_t offset) {
        ++result.status_frames;
        if(!x.week_set||!x.tow_set||!x.measurement_time.native_tick) {
            close_fit("invalid_status_time");return;
        }
        ++result.status_valid;
        if(fit.uptime.last&&fit.itow.last&&*fit.uptime.last==x.milliseconds_since_startup&&*fit.itow.last==x.itow_ms)return;
        const auto a=fit.uptime.update(x.milliseconds_since_startup,kCounterMod,10000);
        const auto b=fit.itow.update(x.itow_ms,kWeekMs,10000);
        if(a==2||b==2) {
            close_fit("status_counter_backward");
            fit.uptime.update(x.milliseconds_since_startup,kCounterMod,10000);
            fit.itow.update(x.itow_ms,kWeekMs,10000);
            event(offset,"status_boundary","uptime or iTOW rollback");
        }
        fit.add(fit.uptime.unwrapped,fit.itow.unwrapped,offset);
    }
};
}

/**
 * @brief Stream bounded-memory clock diagnostics and rate evidence.
 */
ClockAssessmentResult assess_clocks(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,ClockAssessmentOutputs out) {
    if(receiver_id.empty()||source_id.empty())throw std::invalid_argument("Empty clock assessment identity");
    std::set<std::ostream*> outputs{&out.segments,&out.windows,&out.uptime,&out.events};
    if(outputs.size()!=4)throw std::invalid_argument("Clock assessment outputs must be distinct");
    for(auto* o:outputs){o->imbue(std::locale::classic());*o<<std::setprecision(17);}
    out.segments<<"stream,generation,segment,boundary_reason,first_offset,last_offset,first_tick,last_tick,samples,duplicates,candidate_wraps,interval_count,min_tick,max_tick,mean_tick,stddev_tick,training_rate_ticks_per_s,holdout_count,holdout_min_ppm,holdout_max_ppm,holdout_mean_ppm,holdout_stddev_ppm\n";
    out.windows<<"stream,generation,segment,nominal_window_s,window_index,pairs,first_rawx_gpst_ns,last_rawx_gpst_ns,first_sensor_tick,last_sensor_tick,first_sensor_offset,last_sensor_offset,span_s,file_order_rate_ticks_per_s\n";
    out.uptime<<"generation,segment,boundary_reason,first_offset,last_offset,reference_uptime_ms,reference_itow_ms,training_count,offset_at_reference_ms,offset_slope_ns_per_s,training_rms_ns,holdout_count,holdout_min_ns,holdout_max_ns,holdout_mean_ns,holdout_stddev_ns\n";
    out.events<<"byte_offset,generation,event,detail\n";
    Assessment a{out,{}, {}, {}, {},0,0,{}};
    UbxReader reader(input);std::uint64_t end=0;
    std::optional<std::uint32_t> startup;
    while(const auto record=reader.next_record()) {
        const auto offset=std::visit([](const auto& x){return x.byte_offset;},*record);
        if(offset!=end){a.cut(offset,"wire_gap");startup.reset();}
        if(const auto* n=std::get_if<NmeaSentence>(&*record)){end=offset+n->text.size();continue;}
        const auto& f=std::get<UbxFrame>(*record);end=offset+f.payload.size()+8;
        try {
            if(is_navigation_poll(f))continue;
            if(is_rawx(f)) {
                const auto x=decode_rawx(f,receiver_id,source_id);++a.result.rawx_frames;
                const auto& t=x.epoch.measurement_time.gpst;
                if(x.epoch.receiver_clock_reset.value_or(false)||!t||
                   (a.gpst&&t->gpst_ns()<*a.gpst))a.cut(offset,"rawx_reset_or_invalid_or_backward");
                if(t){++a.result.rawx_timed;a.anchor(t->gpst_ns(),offset);}
            } else if(is_nav_status(f)) {
                const auto x=decode_nav_status(f,receiver_id,source_id);
                if(startup&&x.milliseconds_since_startup<*startup &&
                   !(*startup>=kCounterMod-10000&&x.milliseconds_since_startup<=10000&&
                     kCounterMod-*startup+x.milliseconds_since_startup<=10000))
                    a.cut(offset,"startup_backward");
                startup=x.milliseconds_since_startup;a.status(x,offset);
            } else if(is_nav_clock(f)) {
                static_cast<void>(decode_nav_clock(f,receiver_id,source_id));++a.result.clock_frames;
            } else if(is_esf(f)) {
                const auto x=decode_esf(f,receiver_id,source_id);
                if(const auto* raw=std::get_if<EsfRaw>(&x.payload)) {
                    ++a.result.raw_frames;
                    for(const auto& r:raw->measurements)if(r.measurement.compatibility==EsfTypeCompatibility::Supported&&inertial(r.measurement.sensor_type))
                        a.sensor("RAW:type:"+std::to_string(r.measurement.data_type),r.sensor_time_tag,offset,1000000);
                } else if(const auto* m=std::get_if<EsfMeas>(&x.payload)) {
                    ++a.result.meas_frames;a.providers.insert(m->provider_id);
                    if(a.providers.size()>32)throw std::runtime_error("Clock assessment supports at most 32 MEAS providers");
                    if(m->calibrated_time_tag_ms) {
                        ++a.result.calibrated_tags;
                        if(*m->calibrated_time_tag_ms==m->time_tag)++a.result.calibrated_equal;else ++a.result.calibrated_different;
                    }
                    for(const auto& r:m->measurements)if(r.compatibility==EsfTypeCompatibility::Supported&&inertial(r.sensor_type))
                        a.sensor("MEAS:"+std::to_string(m->provider_id)+":type:"+std::to_string(r.data_type),m->time_tag,offset,10000);
                }
            }
        } catch(const std::invalid_argument& e) {
            ++a.result.decode_failures;a.event(offset,"decode_failure",e.what());a.cut(offset,"decode_failure");startup.reset();
        }
    }
    a.result.reader=reader.stats();
    if(a.result.reader.bytes_read>end)a.event(end,"wire_tail","Unparsed trailing bytes");
    a.result.sensor_streams=a.streams.size();
    for(auto& [name,s]:a.streams)a.close_stream(name,s,"eof");
    a.close_fit("eof");
    a.result.basic_coverage=a.result.rawx_timed>=2&&a.result.rate_windows>0&&a.result.uptime_fits>0;
    for(auto* o:outputs)if(!*o)throw std::runtime_error("Clock assessment output failure");
    return a.result;
}
}
