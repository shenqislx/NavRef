#include "navref/experiment/clock_assessment.hpp"
#include "navref/io/ubx_protocol.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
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
constexpr std::uint64_t kMod=1ULL<<32;
constexpr std::uint64_t kWeekMs=604800000;
constexpr std::int64_t kNs=1000000000;
constexpr std::array<unsigned,3> kWindows{10,60,600};
constexpr double kTraining=600;
constexpr double kMinSpan=540;
constexpr double kMaxGap=10;
constexpr std::uint64_t kMinPairs=30;
constexpr double kMinCoverage=.9;

struct Moments {
    std::uint64_t n{0};
    double mean{0},m2{0},min{0},max{0};
    /**
     * @brief Accumulate online moments.
     * @param x Observation.
     */
    void add(double x) {
        if(!n)min=max=x;else {min=std::min(min,x);max=std::max(max,x);}
        ++n;const double d=x-mean;mean+=d/double(n);m2+=d*(x-mean);
    }
    /**
     * @brief Write count, minimum, maximum, mean and population deviation.
     * @param o Output.
     */
    void write(std::ostream& o) const {
        o<<n<<',';
        if(n)o<<min<<','<<max<<','<<mean<<','<<std::sqrt(std::max(0.0,m2/double(n)));
        else o<<",,,";
    }
    /**
     * @brief Compute root mean square.
     * @return RMS, or zero for no samples (caller checks count).
     */
    double rms() const {return n?std::sqrt(std::max(0.0,m2/double(n)+mean*mean)):0;}
};
struct Regression {
    std::uint64_t n{0};
    double mx{0},my{0},xx{0},xy{0},yy{0},first{0},last{0},max_gap{0};
    /**
     * @brief Accumulate centered least-squares statistics.
     * @param x Monotonic centered independent variable.
     * @param y Centered dependent variable.
     */
    void add(double x,double y) {
        if(!n)first=x;else max_gap=std::max(max_gap,x-last);
        last=x;++n;
        const double dx=x-mx,dy=y-my;mx+=dx/double(n);my+=dy/double(n);
        xx+=dx*(x-mx);xy+=dx*(y-my);yy+=dy*(y-my);
    }
    /**
     * @brief Check identifiability of a line.
     * @return True if independent variable has nonzero variance.
     */
    bool usable() const {return n>=2&&xx>0;}
    /**
     * @brief Return the fitted slope.
     * @return Slope; requires usable fit.
     */
    double slope() const {return xy/xx;}
    /**
     * @brief Predict dependent variable.
     * @param x Independent variable.
     * @return Prediction; requires usable fit.
     */
    double predict(double x) const {return my+slope()*(x-mx);}
    /**
     * @brief Calculate residual sum of squares.
     * @return Nonnegative RSS.
     */
    double rss() const {return std::max(0.0,yy-xy*slope());}
    /**
     * @brief Write slope, residual RMS and IID-only slope standard error.
     * @param o Output.
     */
    void write(std::ostream& o) const {
        if(!usable()){o<<",,";return;}
        o<<slope()<<','<<std::sqrt(rss()/double(n))<<',';
        if(n>2)o<<std::sqrt(rss()/double(n-2)/xx);
    }
    /**
     * @brief Test minimum long-duration training/validation coverage.
     * @return True for a sufficiently dense and long fit.
     */
    bool dense() const {return usable()&&n>=kMinPairs&&last-first>=kMinSpan&&max_gap<=kMaxGap;}
};
enum class Step { Normal, Wrap, Backward, ForwardGap, Reordered };
struct Counter {
    std::optional<std::uint64_t> last;
    std::uint64_t unwrapped{0};
    /**
     * @brief Update a candidate native clock high-water mark.
     * @param raw Native tag.
     * @param modulus Modulus.
     * @param limit Maximum accepted forward increment (diagnostic policy).
     * @param reorder Maximum rejected small backward increment.
     * @return Classification; nonaccepted steps leave state unchanged.
     */
    Step update(std::uint64_t raw,std::uint64_t modulus,std::uint64_t limit,std::uint64_t reorder=0) {
        if(!last){last=raw;unwrapped=raw;return Step::Normal;}
        if(raw>=*last) {
            const auto d=raw-*last;
            if(d>limit) {
                if(modulus-d<=reorder)return Step::Reordered;
                return Step::ForwardGap;
            }
            unwrapped+=d;last=raw;return Step::Normal;
        }
        const auto d=modulus-*last+raw;
        if(d<=limit){unwrapped+=d;last=raw;return Step::Wrap;}
        if(*last-raw<=reorder)return Step::Reordered;
        return Step::Backward;
    }
};
/**
 * @brief Write escaped CSV text.
 * @param o Output.
 * @param s Text.
 */
void quote(std::ostream& o,const std::string& s) {o<<'"';for(char ch:s){if(ch=='"')o<<'"';o<<ch;}o<<'"';}
/**
 * @brief Identify a rejected counter step.
 * @param step Classification.
 * @return True for a candidate boundary.
 */
bool boundary(Step step) {return step==Step::Backward||step==Step::ForwardGap;}
/**
 * @brief Map inertial types to a fixed axis index.
 * @param t Sensor type.
 * @return Axis index or absence.
 */
std::optional<std::size_t> axis(EsfSensorType t) {
    switch(t) {
    case EsfSensorType::GyroscopeX:return 0;case EsfSensorType::GyroscopeY:return 1;
    case EsfSensorType::GyroscopeZ:return 2;case EsfSensorType::AccelerometerX:return 3;
    case EsfSensorType::AccelerometerY:return 4;case EsfSensorType::AccelerometerZ:return 5;
    default:return std::nullopt;
    }
}
struct Endpoint {std::int64_t gpst;std::uint64_t tick,offset,seq;};
struct Window {
    std::optional<Endpoint> first,last;
    std::uint64_t bucket{0};
    Regression reg;
    Moments phase;
    /**
     * @brief Add one file-order pair using local references.
     * @param p Endpoint.
     * @param b Bucket.
     */
    void add(Endpoint p,std::uint64_t b) {
        if(!first){first=p;bucket=b;}
        last=p;reg.add(double(p.gpst-first->gpst)/kNs,double(p.tick-first->tick));
    }
    /**
     * @brief Calculate available RAWX endpoint coverage between first and last accepted pair.
     * @return Pair fraction.
     */
    double coverage() const {return first?double(reg.n)/double(last->seq-first->seq+1):0;}
};
struct Evidence {
    std::optional<Endpoint> origin;
    Window training;
    std::array<Window,3> windows;
    bool frozen{false};
    Moments phase,holdout_ppm;
};
struct Axis {
    std::uint64_t n{0},duplicates{0},first_tick{0},last_tick{0},first_offset{0},last_offset{0};
    std::uint64_t last_paired_offset{0};
    bool paired{false};
    Moments cadence;
    Evidence evidence;
};
struct Domain {
    Counter counter;
    std::array<Axis,6> axes;
    std::array<unsigned,6> types{};
    std::uint64_t segment{0},wraps{0};
    std::string reason{"first_sample"};
};
struct PairFit {
    Counter x,y;
    std::uint64_t segment{0},first_offset{0},last_offset{0},x0{0},y0{0};
    Regression training,holdout_trend;
    Moments holdout,difference;
    bool frozen{false};
    std::string reason{"first_pair"};
    /**
     * @brief Add same-message pairs without assuming common physical time.
     * @param u First unwrapped tag.
     * @param v Second unwrapped tag.
     * @param offset Wire offset.
     * @param uptime True for known millisecond uptime/iTOW fields.
     */
    void add(std::uint64_t u,std::uint64_t v,std::uint64_t offset,bool uptime) {
        if(!training.n){x0=u;y0=v;first_offset=offset;}
        last_offset=offset;
        const double dx=double(u-x0),dy=double(v-y0);
        if(uptime) {
            const double t=dx*.001,z=(dy-dx)*1e6;
            if(t>=kTraining)frozen=true;
            if(frozen){if(training.usable()){
                const double residual=z-training.predict(t);holdout.add(residual);holdout_trend.add(t,residual);
            }}
            else training.add(t,z);
        } else {
            training.add(dx,dy);
            // Numerical native-tag difference only; timeTag scale is not assumed.
            difference.add(double(v)-double(u));
        }
    }
};
struct CalibrationState {
    PairFit segment,window;
    std::uint64_t bucket{0};
};
struct Assessment {
    ClockAssessmentOutputs out;
    ClockAssessmentResult result;
    std::map<std::string,Domain> domains;
    std::set<std::uint16_t> providers;
    std::map<std::uint16_t,CalibrationState> calibrated;
    std::optional<std::int64_t> gpst;
    std::uint64_t last_rawx_offset{0},seq{0},generation{0},evidence_generation{0};
    PairFit uptime;

    /**
     * @brief Emit event provenance.
     * @param offset Wire offset.
     * @param kind Category.
     * @param detail Detail.
     */
    void event(std::uint64_t offset,const std::string& kind,const std::string& detail) {
        out.events<<offset<<','<<generation<<','<<evidence_generation<<',';quote(out.events,kind);
        out.events<<',';quote(out.events,detail);out.events<<'\n';
    }
    /**
     * @brief Identify a sensor stream.
     * @param domain Domain label.
     * @param type Original type ID.
     * @return Stream label.
     */
    std::string name(const std::string& domain,unsigned type) const {return domain+":type:"+std::to_string(type);}
    /**
     * @brief Flush one window and independent phase residual statistics.
     * @param label Stream.
     * @param d Domain.
     * @param e Evidence.
     * @param w Window.
     * @param seconds Nominal duration.
     */
    void flush_window(const std::string& label,const Domain& d,Evidence& e,Window& w,unsigned seconds) {
        if(!w.first)return;
        const auto& f=*w.first;const auto& l=*w.last;
        const double span=double(l.gpst-f.gpst)/kNs;
        const bool rate=w.reg.usable()&&w.reg.slope()>0;
        const bool adequate=w.reg.dense()&&w.coverage()>=kMinCoverage&&rate;
        auto prefix=[&](std::ostream& o) {
            quote(o,label);o<<','<<generation<<','<<d.segment<<','<<evidence_generation<<','<<seconds<<','<<w.bucket;
        };
        auto& o=out.windows;prefix(o);
        o<<','<<w.reg.n<<','<<f.gpst<<','<<l.gpst<<','<<f.tick<<','<<l.tick<<','<<f.offset<<','<<l.offset<<','<<span<<',';
        if(span>0&&l.tick>f.tick)o<<double(l.tick-f.tick)/span;
        o<<',';w.reg.write(o);o<<','<<w.reg.max_gap<<','<<w.coverage()<<','<<adequate<<'\n';
        if(rate)++result.rate_windows;
        if(w.phase.n) {
            auto& v=out.validation;prefix(v);v<<','<<f.gpst<<','<<l.gpst<<','<<span<<',';w.phase.write(v);
            v<<','<<w.phase.rms()<<','<<std::max(std::abs(w.phase.min),std::abs(w.phase.max))<<',';
            if(rate&&e.training.reg.usable())v<<(w.reg.slope()/e.training.reg.slope()-1)*1e6;
            v<<','<<adequate<<'\n';
            if(seconds==600&&adequate&&w.phase.n==w.reg.n)e.holdout_ppm.add((w.reg.slope()/e.training.reg.slope()-1)*1e6);
        }
        w={};
    }
    /**
     * @brief Close only cross-clock evidence for an axis.
     * @param label Stream.
     * @param d Domain.
     * @param a Axis.
     * @param reason Closing boundary.
     */
    void close_evidence(const std::string& label,const Domain& d,Axis& a,const std::string& reason) {
        auto& e=a.evidence;
        for(std::size_t i=0;i<kWindows.size();++i)flush_window(label,d,e,e.windows[i],kWindows[i]);
        if(e.origin) {
            const auto& t=e.training;
            const bool sufficient=t.reg.dense()&&t.coverage()>=kMinCoverage&&t.reg.slope()>0;
            const bool validated=sufficient&&e.holdout_ppm.n>0;
            auto& o=out.models;quote(o,label);o<<','<<generation<<','<<d.segment<<','<<evidence_generation<<',';
            quote(o,reason);o<<','<<e.origin->gpst<<','<<e.origin->tick<<','<<t.reg.n<<','<<t.reg.last-t.reg.first
                <<','<<t.reg.max_gap<<','<<t.coverage()<<',';
            t.reg.write(o);o<<',';
            if(t.reg.usable())o<<t.reg.predict(0);
            o<<','<<(validated?"ValidatedCoverage":sufficient?"TrainingOnly":"InsufficientCoverage")<<',';
            e.holdout_ppm.write(o);o<<',';e.phase.write(o);o<<',';
            if(e.phase.n)o<<e.phase.rms();
            o<<'\n';
            const bool raw=label.rfind("RAW:",0)==0;
            if(sufficient)++(raw?result.raw_rate_models:result.meas_rate_models);
            if(validated)++(raw?result.raw_validated_models:result.meas_validated_models);
        }
        e={};
    }
    /**
     * @brief Close a native domain and every constituent axis.
     * @param label Domain.
     * @param d Domain state.
     * @param reason Next boundary.
     */
    void close_domain(const std::string& label,Domain& d,const std::string& reason) {
        for(std::size_t i=0;i<6;++i) {
            auto& a=d.axes[i];if(!a.n)continue;
            const auto stream=name(label,d.types[i]);close_evidence(stream,d,a,reason);
            auto& o=out.segments;quote(o,stream);o<<','<<generation<<','<<d.segment<<',';quote(o,d.reason);
            o<<','<<a.first_offset<<','<<a.last_offset<<','<<a.first_tick<<','<<a.last_tick<<','<<a.n<<','<<a.duplicates<<','<<d.wraps<<',';
            a.cadence.write(o);o<<'\n';
            if(a.cadence.n)++(label=="RAW"?result.raw_cadence_segments:result.meas_cadence_segments);
        }
        const auto next=d.segment+(d.counter.last?1:0);d={};d.segment=next;d.reason=reason;
    }
    /**
     * @brief Close same-message pair fit.
     * @param f Pair state.
     * @param reason Next boundary.
     * @param provider Optional MEAS provider, absent for uptime.
     * @param window True for a local calibrated-tag window rather than a segment.
     * @param parent Owning calibrated candidate segment ID for window rows.
     */
    void close_pair(PairFit& f,const std::string& reason,std::optional<std::uint16_t> provider={},bool window=false,std::optional<std::uint64_t> parent={}) {
        if(f.training.n) {
            auto& o=provider?out.calibrated:out.uptime;
            if(provider)o<<*provider<<','<<(window?"window":"segment")<<','<<parent.value_or(f.segment)<<',';
            o<<generation<<','<<f.segment<<',';quote(o,f.reason);
            o<<','<<f.first_offset<<','<<f.last_offset<<','<<f.x0<<','<<f.y0<<','<<f.training.n<<','<<f.training.last-f.training.first<<','<<f.training.max_gap<<',';
            if(provider) {
                f.training.write(o);o<<',';
                if(f.training.usable()){o<<double(f.y0)+f.training.predict(0)-f.training.slope()*double(f.x0);if(!window)++result.calibrated_fits;}
                o<<',';f.difference.write(o);o<<','<<f.x.unwrapped<<','<<f.y.unwrapped;
            } else {
                if(f.training.usable()){o<<double(f.y0)-double(f.x0)+f.training.predict(0)*1e-6;++result.uptime_fits;}
                const bool validated=f.training.dense()&&f.holdout_trend.dense();
                o<<',';f.training.write(o);o<<','<<(validated?"ValidatedCoverage":f.training.dense()?"TrainingOnly":"InsufficientCoverage")<<',';
                f.holdout.write(o);o<<','<<f.holdout_trend.last-f.holdout_trend.first<<','<<f.holdout_trend.max_gap<<',';
                if(f.holdout.n)o<<f.holdout.rms();
                o<<',';f.holdout_trend.write(o);
                if(validated)++result.uptime_validated;
            }
            o<<'\n';
        }
        const auto next=f.segment+(f.training.n?1:0);f={};f.segment=next;f.reason=reason;
    }
    /**
     * @brief Cut cross-clock evidence but retain native sensor counters and cadence.
     * @param offset Wire offset.
     * @param reason Boundary reason.
     * @param cut_uptime Whether receiver time evidence is also discontinuous.
     */
    void cut_evidence(std::uint64_t offset,const std::string& reason,bool cut_uptime) {
        event(offset,"evidence_boundary",reason);
        for(auto& [label,d]:domains)for(std::size_t i=0;i<6;++i)
            if(d.axes[i].n)close_evidence(name(label,d.types[i]),d,d.axes[i],reason);
        if(cut_uptime)close_pair(uptime,reason);
        gpst.reset();last_rawx_offset=offset;++evidence_generation;++result.evidence_boundaries;
    }
    /**
     * @brief Cut native and cross-clock evidence on integrity or candidate receiver restart.
     * @param offset Wire offset.
     * @param reason Boundary.
     */
    void cut(std::uint64_t offset,const std::string& reason) {
        event(offset,"boundary",reason);
        for(auto& [label,d]:domains)close_domain(label,d,reason);
        close_pair(uptime,reason);
        for(auto& [p,s]:calibrated){close_pair(s.window,reason,p,true,s.segment.segment);close_pair(s.segment,reason,p);s.bucket=0;}
        gpst.reset();last_rawx_offset=offset;++generation;++evidence_generation;++result.global_boundaries;
    }
    /**
     * @brief Unwrap shared candidate domain clock and update independent axis cadence.
     * @param label Domain identity.
     * @param word Sensor word.
     * @param tick Native tag.
     * @param offset Wire offset.
     * @param limit Maximum accepted forward increment.
     */
    void sensor(const std::string& label,const EsfSensorWord& word,std::uint32_t tick,std::uint64_t offset,std::uint64_t limit) {
        const auto k=axis(word.sensor_type);if(!k||word.compatibility!=EsfTypeCompatibility::Supported)return;
        auto& d=domains[label];const auto step=d.counter.update(tick,kMod,limit,label=="RAW"?128:2);
        if(step==Step::Reordered){++result.reordered_tags;event(offset,"reordered_tag",label);return;}
        if(boundary(step)) {
            const char* reason=step==Step::ForwardGap?"forward_gap":"backward_tag";
            close_domain(label,d,reason);d.counter.update(tick,kMod,limit);
            ++result.sensor_boundaries;if(step==Step::ForwardGap)++result.forward_gaps;
            event(offset,"sensor_boundary",label+":"+reason);
        } else if(step==Step::Wrap){++d.wraps;++result.sensor_wraps;event(offset,"candidate_wrap",label);}
        auto& a=d.axes[*k];d.types[*k]=word.data_type;const auto u=d.counter.unwrapped;
        if(!a.n){a.first_tick=u;a.first_offset=offset;}
        else if(u==a.last_tick)++a.duplicates;
        else {
            const double dt=double(u-a.last_tick);
            if(a.cadence.n>=8&&dt>5*a.cadence.mean){++result.forward_gaps;event(offset,"axis_long_interval",name(label,word.data_type));}
            a.cadence.add(dt);
        }
        ++a.n;a.last_tick=u;a.last_offset=offset;
    }
    /**
     * @brief Pair fresh native tags with approximate RAWX time in file order only.
     * @param t Approximate GPST ns.
     * @param offset Wire offset.
     */
    void anchor(std::int64_t t,std::uint64_t offset) {
        if(gpst&&t==*gpst)return;
        ++seq;
        for(auto& [label,d]:domains)for(std::size_t k=0;k<6;++k) {
            auto& a=d.axes[k];
            if(!a.n||a.last_offset<last_rawx_offset||(a.paired&&a.last_offset<=a.last_paired_offset))continue;
            a.paired=true;a.last_paired_offset=a.last_offset;
            auto& e=a.evidence;const Endpoint p{t,a.last_tick,a.last_offset,seq};
            if(!e.origin)e.origin=p;
            const auto elapsed=t-e.origin->gpst;
            const double x=double(elapsed)/kNs,y=double(p.tick-e.origin->tick);
            if(x<kTraining)e.training.add(p,0);else e.frozen=true;
            const auto& tr=e.training;
            const bool use_phase=e.frozen&&tr.reg.dense()&&tr.coverage()>=kMinCoverage&&tr.reg.slope()>0;
            for(std::size_t i=0;i<kWindows.size();++i) {
                auto& w=e.windows[i];const auto b=static_cast<std::uint64_t>(elapsed/(kNs*kWindows[i]));
                if(w.first&&b!=w.bucket)flush_window(name(label,d.types[k]),d,e,w,kWindows[i]);
                w.add(p,b);if(use_phase)w.phase.add((y-tr.reg.predict(x))/tr.reg.slope());
            }
            if(use_phase)e.phase.add((y-tr.reg.predict(x))/tr.reg.slope());
        }
        gpst=t;last_rawx_offset=offset;
    }
    /**
     * @brief Add same-message NAV-STATUS evidence, rejecting inconsistent increments.
     * @param x Status.
     * @param offset Wire offset.
     */
    void status(const NavStatusResult& x,std::uint64_t offset) {
        ++result.status_frames;
        if(!x.week_set||!x.tow_set||!x.measurement_time.native_tick){close_pair(uptime,"invalid_status_time");return;}
        ++result.status_valid;
        auto u=uptime.x,g=uptime.y;
        const auto a=u.update(x.milliseconds_since_startup,kMod,10000);
        const auto b=g.update(x.itow_ms,kWeekMs,10000);
        if(boundary(a)||boundary(b)) {
            close_pair(uptime,"status_counter_discontinuity");
            event(offset,"status_boundary","uptime or iTOW discontinuity");
            u={};g={};u.update(x.milliseconds_since_startup,kMod,10000);g.update(x.itow_ms,kWeekMs,10000);
        }
        if(uptime.x.last&&uptime.y.last) {
            const auto du=u.unwrapped-uptime.x.unwrapped,dg=g.unwrapped-uptime.y.unwrapped;
            if(!du&&!dg)return;
            if(!du||!dg||std::abs(double(du)-double(dg))>10) {
                ++result.uptime_rejected;event(offset,"status_pair_rejected","duplicate or inconsistent increments");
                close_pair(uptime,"inconsistent_status_pair");return;
            }
        }
        uptime.x=u;uptime.y=g;uptime.add(u.unwrapped,g.unwrapped,offset,true);
    }
    /**
     * @brief Accumulate direct MEAS native/calibrated tag relation per provider.
     * @param m MEAS message.
     * @param offset Wire offset.
     */
    void calibration(const EsfMeas& m,std::uint64_t offset) {
        if(!m.calibrated_time_tag_ms)return;
        ++result.calibrated_tags;
        if(*m.calibrated_time_tag_ms==m.time_tag)++result.calibrated_equal;else ++result.calibrated_different;
        auto& state=calibrated[m.provider_id];auto& f=state.segment;
        auto u=f.x,v=f.y;const auto a=u.update(m.time_tag,kMod,10000),b=v.update(*m.calibrated_time_tag_ms,kMod,10000);
        if(boundary(a)||boundary(b)) {
            close_pair(state.window,"tag_discontinuity",m.provider_id,true,f.segment);
            close_pair(f,"tag_discontinuity",m.provider_id);state.bucket=0;event(offset,"calibrated_boundary",std::to_string(m.provider_id));
            u={};v={};u.update(m.time_tag,kMod,10000);v.update(*m.calibrated_time_tag_ms,kMod,10000);
        }
        if(f.x.last&&f.y.last&&u.unwrapped==f.x.unwrapped&&v.unwrapped==f.y.unwrapped)return;
        if(a==Step::Wrap||b==Step::Wrap)event(offset,"calibrated_candidate_wrap",std::to_string(m.provider_id));
        f.x=u;f.y=v;f.add(u.unwrapped,v.unwrapped,offset,false);
        // calibTtag has documented millisecond units; windowing does not assume timeTag scale.
        const auto bucket=(v.unwrapped-f.y0)/600000;
        if(state.window.training.n&&bucket!=state.bucket)close_pair(state.window,"window_end",m.provider_id,true,f.segment);
        state.bucket=bucket;state.window.x=u;state.window.y=v;
        state.window.add(u.unwrapped,v.unwrapped,offset,false);
    }
};
}

/**
 * @brief Run bounded-state clock diagnostics.
 */
ClockAssessmentResult assess_clocks(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,ClockAssessmentOutputs out) {
    if(receiver_id.empty()||source_id.empty())throw std::invalid_argument("Empty clock assessment identity");
    std::set<std::ostream*> outputs{&out.segments,&out.windows,&out.uptime,&out.events,&out.models,&out.validation,&out.calibrated};
    if(outputs.size()!=7)throw std::invalid_argument("Clock assessment outputs must be distinct");
    for(auto* o:outputs){o->imbue(std::locale::classic());*o<<std::setprecision(17);}
    out.segments<<"stream,generation,segment,boundary_reason,first_offset,last_offset,first_tick,last_tick,samples,duplicates,candidate_wraps,interval_count,min_tick,max_tick,mean_tick,stddev_tick\n";
    out.windows<<"stream,generation,segment,evidence_generation,nominal_window_s,window_index,pairs,first_rawx_gpst_ns,last_rawx_gpst_ns,first_sensor_tick,last_sensor_tick,first_sensor_offset,last_sensor_offset,span_s,file_order_rate_ticks_per_s,regression_rate_ticks_per_s,regression_rms_ticks,slope_iid_se_ticks_per_s,max_gap_s,coverage_fraction,adequate_600s_coverage\n";
    out.models<<"stream,generation,segment,evidence_generation,closing_reason,reference_gpst_ns,reference_tick,training_pairs,training_span_s,training_max_gap_s,training_coverage,training_rate_ticks_per_s,training_rms_ticks,slope_iid_se_ticks_per_s,intercept_relative_ticks,fit_status,holdout_count,holdout_min_ppm,holdout_max_ppm,holdout_mean_ppm,holdout_stddev_ppm,phase_count,phase_min_s,phase_max_s,phase_mean_s,phase_stddev_s,phase_rms_s\n";
    out.validation<<"stream,generation,segment,evidence_generation,nominal_window_s,window_index,first_rawx_gpst_ns,last_rawx_gpst_ns,span_s,phase_count,phase_min_s,phase_max_s,phase_mean_s,phase_stddev_s,phase_rms_s,phase_max_abs_s,local_rate_error_ppm,adequate_600s_coverage\n";
    out.uptime<<"generation,segment,boundary_reason,first_offset,last_offset,reference_uptime_ms,reference_itow_ms,training_count,training_span_s,training_max_gap_s,offset_at_reference_ms,offset_slope_ns_per_s,training_rms_ns,slope_iid_se_ns_per_s,fit_status,holdout_count,holdout_min_ns,holdout_max_ns,holdout_mean_ns,holdout_stddev_ns,holdout_span_s,holdout_max_gap_s,holdout_rms_ns,holdout_residual_slope_ns_per_s,holdout_residual_trend_rms_ns,holdout_slope_iid_se_ns_per_s\n";
    out.calibrated<<"provider,record_kind,parent_segment,generation,segment,boundary_reason,first_offset,last_offset,reference_meas_tick,reference_calib_ms,pairs,meas_span_ticks,max_gap_ticks,calib_ms_per_meas_tick,rms_calib_ms,slope_iid_se_ms_per_tick,intercept_calib_ms,unwrapped_numeric_difference_count,unwrapped_numeric_difference_min,unwrapped_numeric_difference_max,unwrapped_numeric_difference_mean,unwrapped_numeric_difference_stddev,last_meas_unwrapped_tick,last_calib_unwrapped_ms\n";
    out.events<<"byte_offset,generation,evidence_generation,event,detail\n";
    Assessment a{out,{}, {}, {}, {}, {},0,0,0,0,{}};UbxReader reader(input);std::uint64_t end=0;
    std::optional<std::uint32_t> startup;
    std::set<std::string> observed_streams;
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
                const bool reset=x.epoch.receiver_clock_reset.value_or(false);
                const bool backward=t&&a.gpst&&t->gpst_ns()<*a.gpst;
                if(reset||backward||(!t&&a.gpst))a.cut_evidence(offset,reset?"rawx_reset":backward?"rawx_backward":"rawx_invalid",reset||backward);
                if(t) {
                    if(a.gpst&&t->gpst_ns()-*a.gpst>10*kNs)a.cut_evidence(offset,"rawx_outage",false);
                    ++a.result.rawx_timed;a.anchor(t->gpst_ns(),offset);
                }
            } else if(is_nav_status(f)) {
                const auto x=decode_nav_status(f,receiver_id,source_id);
                if(startup&&x.milliseconds_since_startup<*startup&&
                   kMod-*startup+x.milliseconds_since_startup>10000)a.cut(offset,"startup_backward");
                startup=x.milliseconds_since_startup;a.status(x,offset);
            } else if(is_nav_clock(f)) {
                static_cast<void>(decode_nav_clock(f,receiver_id,source_id));++a.result.clock_frames;
            } else if(is_esf(f)) {
                const auto x=decode_esf(f,receiver_id,source_id);
                if(const auto* r=std::get_if<EsfRaw>(&x.payload)) {
                    ++a.result.raw_frames;
                    for(const auto& v:r->measurements)if(axis(v.measurement.sensor_type)&&v.measurement.compatibility==EsfTypeCompatibility::Supported){
                        observed_streams.insert(a.name("RAW",v.measurement.data_type));
                        a.sensor("RAW",v.measurement,v.sensor_time_tag,offset,1000000);
                    }
                } else if(const auto* m=std::get_if<EsfMeas>(&x.payload)) {
                    ++a.result.meas_frames;a.providers.insert(m->provider_id);
                    if(a.providers.size()>32)throw std::runtime_error("Clock assessment supports at most 32 MEAS providers");
                    a.calibration(*m,offset);
                    const auto label="MEAS:"+std::to_string(m->provider_id);
                    for(const auto& v:m->measurements)if(axis(v.sensor_type)&&v.compatibility==EsfTypeCompatibility::Supported){
                        observed_streams.insert(a.name(label,v.data_type));a.sensor(label,v,m->time_tag,offset,10000);
                    }
                }
            }
        } catch(const std::invalid_argument& e) {
            ++a.result.decode_failures;a.event(offset,"decode_failure",e.what());
            if(is_esf(f)){a.cut(offset,"decode_failure");startup.reset();}
            else if(is_rawx(f)||is_nav_status(f))a.cut_evidence(offset,"decode_failure",true);
        }
    }
    a.result.reader=reader.stats();
    if(a.result.reader.bytes_read>end)a.event(end,"wire_tail","Unparsed trailing bytes");
    a.result.sensor_streams=observed_streams.size();
    for(auto& [label,d]:a.domains)a.close_domain(label,d,"eof");
    a.close_pair(a.uptime,"eof");
    for(auto& [p,s]:a.calibrated){a.close_pair(s.window,"eof",p,true,s.segment.segment);a.close_pair(s.segment,"eof",p);}
    a.result.basic_coverage=a.result.raw_cadence_segments||a.result.meas_cadence_segments||a.result.uptime_fits||a.result.calibrated_fits;
    for(auto* o:outputs)if(!*o)throw std::runtime_error("Clock assessment output failure");
    return a.result;
}
}
