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
#include <sstream>
#include <vector>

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
struct GapCadence {
    std::uint64_t n{0};double nominal{0};
    std::array<std::uint64_t,8> initial{};
    /**
     * @brief Estimate candidate missing slots from a learned native cadence.
     * @param step Positive interval in native ticks.
     * @param tolerance Absolute allowed native-tick residual.
     * @return Missing slots, or zero if not identifiable.
     */
    std::uint64_t observe(std::uint64_t step,double tolerance) {
        if(!step)return 0;
        if(n<8){initial[n++]=step;if(n==8){auto v=initial;std::sort(v.begin(),v.end());nominal=(double(v[3])+double(v[4]))/2;}return 0;}
        if(nominal<=0)return 0;
        const double ratio=double(step)/nominal;
        const auto slots=std::uint64_t(std::llround(ratio));
        if(slots>=2&&std::abs(double(step)-double(slots)*nominal)<=tolerance)return slots-1;
        if(std::abs(double(step)-nominal)<=tolerance){++n;nominal+=(double(step)-nominal)/double(n);}
        return 0;
    }
};
struct Axis {
    std::uint64_t n{0},duplicates{0},first_tick{0},last_tick{0},first_offset{0},last_offset{0};
    std::uint64_t last_paired_offset{0};
    bool paired{false};
    Moments cadence;
    GapCadence gap;
    Evidence evidence;
};
struct Domain {
    Counter counter;
    GapCadence epoch_gap;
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
constexpr std::uint64_t kTagWindow=65536;
constexpr std::size_t kBufferCap=1024;
constexpr std::uint64_t kEventExamples=16;
struct TagStats {
    std::uint64_t n{0},equal{0},different{0},first_offset{0},last_offset{0};
    Moments difference;
    std::optional<std::uint32_t> min_x,max_x,min_y,max_y;
    /**
     * @brief Compare raw paired tags without an ordering or unit assumption.
     * @param x Native timeTag.
     * @param y Calibrated tag.
     * @param offset Wire location.
     */
    void add(std::uint32_t x,std::uint32_t y,std::uint64_t offset) {
        if(!n){first_offset=offset;min_x=max_x=x;min_y=max_y=y;}
        ++n;last_offset=offset;equal+=x==y;different+=x!=y;
        min_x=std::min(*min_x,x);max_x=std::max(*max_x,x);
        min_y=std::min(*min_y,y);max_y=std::max(*max_y,y);
        difference.add(double(y)-double(x));
    }
};
struct CalibrationState {TagStats total,window;std::uint64_t index{0};};
struct OrderStats {
    std::optional<std::int64_t> previous,high;
    std::uint64_t n{0},backwards{0},wraps{0},duplicates{0},first_offset{0},last_offset{0};
    std::uint64_t recovery_start{0},unrecovered{0};
    std::array<std::uint64_t,33> buckets{};
    Moments depth,recovery,highwater_lag;
    std::array<std::uint64_t,33> highwater_buckets{};
    /**
     * @brief Record wire order independently of any reconstruction.
     * @param tick Native counter.
     * @param offset Wire location.
     */
    void add(std::uint32_t tick,std::uint64_t offset) {
        if(!n){first_offset=offset;high=tick;}
        ++n;last_offset=offset;
        const auto high_raw=std::uint64_t(*high)%kMod;
        const auto mod=(std::uint64_t(tick)+kMod-high_raw)%kMod;
        const auto delta=mod<kMod/2?std::int64_t(mod):std::int64_t(mod)-std::int64_t(kMod);
        const auto value=*high+delta;
        if(previous&&value<*previous) {
            ++backwards;const auto d=std::uint64_t(*previous-value);
            unsigned b=0;for(auto v=d;v>1;v>>=1)++b;
            ++buckets[b];depth.add(double(d));
            if(!recovery_start)recovery_start=n;
        } else if(previous&&value==*previous)++duplicates;
        if(value<*high) {
            const auto lag=std::uint64_t(*high-value);
            unsigned b=0;for(auto v=lag;v>1;v>>=1)++b;
            ++highwater_buckets[b];highwater_lag.add(double(lag));
        }
        if(value>=*high) {
            if(delta>0&&delta<=10000&&std::uint64_t(tick)<high_raw)++wraps;
            if(recovery_start&&n>recovery_start){recovery.add(double(n-recovery_start));recovery_start=0;}
            high=value;
        }
        previous=value;
    }
};
struct EventCount {std::uint64_t n{0},first{0},last{0};};
struct Pending {EsfSensorWord word;std::uint32_t raw;std::uint64_t offset;};
struct Reorder {
    std::optional<std::uint32_t> high_raw;
    std::uint64_t high{0};
    std::optional<std::uint64_t> emitted;
    std::multimap<std::uint64_t,Pending> pending;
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
    OrderStats all_meas;
    std::map<std::string,OrderStats> order;
    std::map<std::pair<std::string,std::string>,EventCount> event_counts;
    std::map<std::string,Reorder> reorder;

    /**
     * @brief Emit event provenance.
     * @param offset Wire offset.
     * @param kind Category.
     * @param detail Bounded aggregation key.
     * @param sample_detail Optional per-event numeric detail.
     */
    void event(std::uint64_t offset,const std::string& kind,const std::string& detail,const std::string& sample_detail={}) {
        auto& count=event_counts[{kind,detail}];
        if(!count.n)count.first=offset;
        ++count.n;count.last=offset;
        if(count.n>kEventExamples&&kind!="boundary"&&kind!="evidence_boundary"&&kind!="decode_failure"){
            ++result.suppressed_events;return;
        }
        out.events<<offset<<','<<generation<<','<<evidence_generation<<',';quote(out.events,kind);
        out.events<<',';quote(out.events,sample_detail.empty()?detail:detail+":"+sample_detail);out.events<<'\n';
    }
    /**
     * @brief Identify a sensor stream.
     * @param domain Domain label.
     * @param type Original type ID.
     * @return Stream label.
     */
    std::string name(const std::string& domain,unsigned type) const {return domain.find(":type:")!=std::string::npos?domain:domain+":type:"+std::to_string(type);}
    /**
     * @brief Retain bounded examples of repetitive short MEAS details, but count every row.
     * @param kind Detail category.
     * @param label Stream.
     * @param samples Sample or pair count.
     * @param offset Original first offset.
     * @return Whether to export this detail row.
     */
    bool detail_allowed(const char* kind,const std::string& label,std::uint64_t samples,std::uint64_t offset) {
        if(label.rfind("MEAS:",0)!=0||samples>=30)return true;
        auto& count=event_counts[{kind,label}];
        if(!count.n)count.first=offset;
        ++count.n;count.last=offset;
        return samples>=2&&count.n<=kEventExamples;
    }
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
        const bool export_detail=detail_allowed("short_window",label,w.reg.n,w.first->offset);
        const auto& f=*w.first;const auto& l=*w.last;
        const double span=double(l.gpst-f.gpst)/kNs;
        const bool rate=w.reg.usable()&&w.reg.slope()>0;
        const bool adequate=w.reg.dense()&&w.coverage()>=kMinCoverage&&rate;
        auto prefix=[&](std::ostream& o) {
            quote(o,label);o<<','<<generation<<','<<d.segment<<','<<evidence_generation<<','<<seconds<<','<<w.bucket;
        };
        if(export_detail){
        auto& o=out.windows;prefix(o);
        o<<','<<w.reg.n<<','<<f.gpst<<','<<l.gpst<<','<<f.tick<<','<<l.tick<<','<<f.offset<<','<<l.offset<<','<<span<<',';
        if(span>0&&l.tick>f.tick)o<<double(l.tick-f.tick)/span;
        o<<',';w.reg.write(o);o<<','<<w.reg.max_gap<<','<<w.coverage()<<','<<adequate<<'\n';
        } else ++result.suppressed_short_windows;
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
        if(e.origin&&!detail_allowed("short_model",label,e.training.reg.n,e.origin->offset))++result.suppressed_short_models;
        else if(e.origin) {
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
            if(a.cadence.n)++(label=="RAW"?result.raw_cadence_segments:result.meas_cadence_segments);
            if(!detail_allowed("short_segment",stream,a.n,a.first_offset)){++result.suppressed_short_segments;continue;}
            auto& o=out.segments;quote(o,stream);o<<','<<generation<<','<<d.segment<<',';quote(o,d.reason);
            o<<','<<a.first_offset<<','<<a.last_offset<<','<<a.first_tick<<','<<a.last_tick<<','<<a.n<<','<<a.duplicates<<','<<d.wraps<<',';
            a.cadence.write(o);o<<'\n';
        }
        const auto next=d.segment+(d.counter.last?1:0);d={};d.segment=next;d.reason=reason;
    }
    /**
     * @brief Close same-message pair fit.
     * @param f Pair state.
     * @param reason Next boundary.
     */
    void close_pair(PairFit& f,const std::string& reason) {
        if(f.training.n) {
            auto& o=out.uptime;
            o<<generation<<','<<f.segment<<',';quote(o,f.reason);
            o<<','<<f.first_offset<<','<<f.last_offset<<','<<f.x0<<','<<f.y0<<','<<f.training.n<<','<<f.training.last-f.training.first<<','<<f.training.max_gap<<',';
            if(f.training.usable()){o<<double(f.y0)-double(f.x0)+f.training.predict(0)*1e-6;++result.uptime_fits;}
            const bool validated=f.training.dense()&&f.holdout_trend.dense();
            o<<',';f.training.write(o);o<<','<<(validated?"ValidatedCoverage":f.training.dense()?"TrainingOnly":"InsufficientCoverage")<<',';
            f.holdout.write(o);o<<','<<f.holdout_trend.last-f.holdout_trend.first<<','<<f.holdout_trend.max_gap<<',';
            if(f.holdout.n)o<<f.holdout.rms();
            o<<',';f.holdout_trend.write(o);
            if(validated)++result.uptime_validated;
            o<<'\n';
        }
        const auto next=f.segment+(f.training.n?1:0);f={};f.segment=next;f.reason=reason;
    }
    /**
     * @brief Emit an ordering-independent tag comparison aggregate.
     * @param p Provider ID.
     * @param s Aggregate.
     * @param kind Segment or fixed-count window.
     * @param index Window index.
     */
    void tag_row(unsigned p,const TagStats& s,const char* kind,std::uint64_t index) {
        if(!s.n)return;
        auto& o=out.calibrated;o<<p<<','<<kind<<','<<generation<<','<<index<<','<<s.first_offset<<','<<s.last_offset
            <<','<<s.n<<','<<s.equal<<','<<s.different<<','<<*s.min_x<<','<<*s.max_x<<','<<*s.min_y<<','<<*s.max_y<<',';
        s.difference.write(o);o<<'\n';
    }
    /**
     * @brief Flush aggregate tag comparison windows at an integrity boundary.
     */
    void close_tags() {
        for(auto& [p,s]:calibrated) {
            tag_row(p,s.window,"window",s.index);tag_row(p,s.total,"generation",0);s={};
        }
    }
    /**
     * @brief Emit wire-order distributions and recovery statistics.
     * @param label Scope identity.
     * @param s Order statistics.
     */
    void order_row(const std::string& label,const OrderStats& s) {
        if(!s.n)return;
        auto& o=out.sequence;quote(o,label);o<<','<<generation<<','<<s.first_offset<<','<<s.last_offset<<','<<s.n<<','<<s.backwards
            <<','<<s.duplicates<<','<<s.wraps<<','<<s.unrecovered+(s.recovery_start?1:0)<<',';
        s.depth.write(o);o<<',';s.recovery.write(o);
        for(auto n:s.buckets)o<<','<<n;
        o<<',';s.highwater_lag.write(o);
        for(auto n:s.highwater_buckets)o<<','<<n;
        o<<'\n';
    }
    /**
     * @brief Flush sequence diagnostics before an integrity generation change.
     */
    void close_order() {
        order_row("ALL",all_meas);all_meas={};
        for(auto& [label,s]:order){order_row(label,s);s={};}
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
        flush_reorder();
        for(auto& [label,d]:domains)close_domain(label,d,reason);
        close_pair(uptime,reason);close_tags();close_order();reorder.clear();
        gpst.reset();last_rawx_offset=offset;++generation;++evidence_generation;++result.global_boundaries;
    }
    /**
     * @brief Unwrap shared candidate domain clock and update independent axis cadence.
     * @param label Domain identity.
     * @param word Sensor word.
     * @param tick Native tag.
     * @param offset Wire offset.
     * @param limit Maximum accepted forward increment.
     * @return True if native counter accepted the sample.
     */
    bool sensor(const std::string& label,const EsfSensorWord& word,std::uint32_t tick,std::uint64_t offset,std::uint64_t limit) {
        const auto k=axis(word.sensor_type);if(!k||word.compatibility!=EsfTypeCompatibility::Supported)return false;
        auto& d=domains[label];const auto prior=d.counter.last?std::optional<std::uint64_t>(d.counter.unwrapped):std::nullopt;
        const auto step=d.counter.update(tick,kMod,limit,label=="RAW"?128:2);
        if(step==Step::Reordered){++result.reordered_tags;if(label!="RAW")++result.meas_late_dropped;event(offset,"reordered_tag",label);return false;}
        if(boundary(step)) {
            const char* reason=step==Step::ForwardGap?"forward_gap":"backward_tag";
            close_domain(label,d,reason);d.counter.update(tick,kMod,limit);
            ++result.sensor_boundaries;if(step==Step::ForwardGap)++result.forward_gaps;
            event(offset,"sensor_boundary",label+":"+reason);
        } else if(step==Step::Wrap){++d.wraps;++result.sensor_wraps;event(offset,"candidate_wrap",label);}
        auto& a=d.axes[*k];d.types[*k]=word.data_type;const auto u=d.counter.unwrapped;
        if(label=="RAW"&&prior&&!boundary(step)&&u>*prior) {
            const auto missing=d.epoch_gap.observe(u-*prior,0.0);
            if(missing){++result.raw_epoch_gaps;result.raw_missing_epochs_candidate+=missing;event(offset,"raw_epoch_gap","RAW","step="+std::to_string(u-*prior)+";candidate_missing="+std::to_string(missing));}
        }
        if(!a.n){a.first_tick=u;a.first_offset=offset;}
        else if(u==a.last_tick)++a.duplicates;
        else {
            const double dt=double(u-a.last_tick);
            if(label!="RAW") {
                const auto missing=a.gap.observe(u-a.last_tick,2.0);
                if(missing){++result.meas_axis_gaps;result.meas_missing_samples_candidate+=missing;event(offset,"meas_axis_gap",name(label,word.data_type),"step="+std::to_string(u-a.last_tick)+";candidate_missing="+std::to_string(missing));}
            }
            if(a.cadence.n>=8&&dt>5*a.cadence.mean){++result.forward_gaps;event(offset,"axis_long_interval",name(label,word.data_type));}
            a.cadence.add(dt);
        }
        ++a.n;a.last_tick=u;a.last_offset=std::max(a.last_offset,offset);a.first_offset=std::min(a.first_offset,offset);
        return true;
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
            // Delayed replay is only for native cadence, never RAWX file-order pairing.
            if(result.meas_reorder_ticks&&label.rfind("MEAS:",0)==0)continue;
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
        auto& s=calibrated[m.provider_id];
        s.total.add(m.time_tag,*m.calibrated_time_tag_ms,offset);
        s.window.add(m.time_tag,*m.calibrated_time_tag_ms,offset);
        if(s.window.n==kTagWindow){tag_row(m.provider_id,s.window,"window",s.index++);s.window={};}
    }
    /**
     * @brief Collect raw order at all, provider and provider-axis levels.
     * @param m MEAS message.
     * @param offset Wire offset.
     */
    void meas_order(const EsfMeas& m,std::uint64_t offset) {
        all_meas.add(m.time_tag,offset);
        const auto p="MEAS:"+std::to_string(m.provider_id);
        order[p].add(m.time_tag,offset);
        // Type mask and flags are bounded by a fixed diagnostic histogram: type-mask for six inertial axes.
        unsigned mask=0;
        for(const auto& v:m.measurements)if(axis(v.sensor_type)&&v.compatibility==EsfTypeCompatibility::Supported) {
            mask|=1u<<*axis(v.sensor_type);order[name(p,v.data_type)].add(m.time_tag,offset);
        }
        order[p+":mask:"+std::to_string(mask)].add(m.time_tag,offset);
        // Marginal flag-bit counts/order, not an unbounded map of arbitrary flag combinations.
        for(unsigned bit=0;bit<16;++bit)if(m.flags&(1u<<bit))order[p+":flag_bit:"+std::to_string(bit)].add(m.time_tag,offset);
    }
    /**
     * @brief Emit one sorted pending sample into the native counter.
     * @param label Per-axis identity.
     * @param r Buffer.
     */
    void emit_pending(const std::string& label,Reorder& r) {
        const auto it=r.pending.begin();
        const auto sample=it->second;r.emitted=it->first;r.pending.erase(it);
        sensor(label,sample.word,sample.raw,sample.offset,10000);
    }
    /**
     * @brief Drain pending samples before a known integrity boundary or EOF.
     */
    void flush_reorder() {
        for(auto& [label,r]:reorder)while(!r.pending.empty())emit_pending(label,r);
    }
    /**
     * @brief Reconstruct MEAS per-axis sequence, optionally with bounded native-tick lookahead.
     * @param label Per-provider per-axis identity.
     * @param word Sensor word.
     * @param tick Native tag.
     * @param offset Source offset.
     */
    void meas_sample(const std::string& label,const EsfSensorWord& word,std::uint32_t tick,std::uint64_t offset) {
        const auto horizon=result.meas_reorder_ticks;
        if(!horizon){sensor(label,word,tick,offset,10000);return;}
        auto& r=reorder[label];
        if(!r.high_raw){r.high_raw=tick;r.high=kMod+tick;}
        const auto modular=(std::uint64_t(tick)+kMod-*r.high_raw)%kMod;
        const auto delta=modular<kMod/2?std::int64_t(modular):std::int64_t(modular)-std::int64_t(kMod);
        if(delta< -std::int64_t(horizon)) {
            // A late sample cannot prove reset; a receiver restart or integrity cut resets the buffer.
            ++result.meas_late_dropped;event(offset,"meas_outside_horizon",label);return;
        }
        if(delta>10000) {
            while(!r.pending.empty())emit_pending(label,r);
            event(offset,"meas_outside_horizon",label);
            close_domain(label,domains[label],"forward_gap");++result.sensor_boundaries;++result.forward_gaps;
            r={};r.high_raw=tick;r.high=kMod+tick;
        }
        const auto key=std::uint64_t(std::int64_t(r.high)+(r.high_raw==tick?0:delta));
        if(r.emitted&&key<*r.emitted){++result.meas_late_dropped;event(offset,"meas_late",label);return;}
        if(key>r.high){r.high=key;r.high_raw=tick;}
        r.pending.emplace(key,Pending{word,tick,offset});
        while(!r.pending.empty()&&r.high-r.pending.begin()->first>=horizon)emit_pending(label,r);
        if(r.pending.size()>kBufferCap) {
            ++result.meas_buffer_overflows;event(offset,"meas_buffer_overflow",label);emit_pending(label,r);
        }
    }

};
}

/**
 * @brief Run bounded-state clock diagnostics.
 */
ClockAssessmentResult assess_clocks(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,ClockAssessmentOutputs out,std::uint32_t meas_reorder_ticks) {
    if(meas_reorder_ticks>10000)throw std::invalid_argument("MEAS reorder horizon exceeds 10000 native ticks");
    if(meas_reorder_ticks&&out.timebase)throw std::invalid_argument("Timebase export requires native wire-order mode (no MEAS reorder)");
    if(receiver_id.empty()||source_id.empty())throw std::invalid_argument("Empty clock assessment identity");
    std::set<std::ostream*> outputs{&out.segments,&out.windows,&out.uptime,&out.events,&out.models,&out.validation,&out.calibrated,&out.sequence,&out.event_summary};
    if(outputs.size()!=9)throw std::invalid_argument("Clock assessment outputs must be distinct");
    for(auto* o:outputs){o->imbue(std::locale::classic());*o<<std::setprecision(17);}
    out.segments<<"stream,generation,segment,boundary_reason,first_offset,last_offset,first_tick,last_tick,samples,duplicates,candidate_wraps,interval_count,min_tick,max_tick,mean_tick,stddev_tick\n";
    out.windows<<"stream,generation,segment,evidence_generation,nominal_window_s,window_index,pairs,first_rawx_gpst_ns,last_rawx_gpst_ns,first_sensor_tick,last_sensor_tick,first_sensor_offset,last_sensor_offset,span_s,file_order_rate_ticks_per_s,regression_rate_ticks_per_s,regression_rms_ticks,slope_iid_se_ticks_per_s,max_gap_s,coverage_fraction,adequate_600s_coverage\n";
    out.models<<"stream,generation,segment,evidence_generation,closing_reason,reference_gpst_ns,reference_tick,training_pairs,training_span_s,training_max_gap_s,training_coverage,training_rate_ticks_per_s,training_rms_ticks,slope_iid_se_ticks_per_s,intercept_relative_ticks,fit_status,holdout_count,holdout_min_ppm,holdout_max_ppm,holdout_mean_ppm,holdout_stddev_ppm,phase_count,phase_min_s,phase_max_s,phase_mean_s,phase_stddev_s,phase_rms_s\n";
    out.validation<<"stream,generation,segment,evidence_generation,nominal_window_s,window_index,first_rawx_gpst_ns,last_rawx_gpst_ns,span_s,phase_count,phase_min_s,phase_max_s,phase_mean_s,phase_stddev_s,phase_rms_s,phase_max_abs_s,local_rate_error_ppm,adequate_600s_coverage\n";
    out.uptime<<"generation,segment,boundary_reason,first_offset,last_offset,reference_uptime_ms,reference_itow_ms,training_count,training_span_s,training_max_gap_s,offset_at_reference_ms,offset_slope_ns_per_s,training_rms_ns,slope_iid_se_ns_per_s,fit_status,holdout_count,holdout_min_ns,holdout_max_ns,holdout_mean_ns,holdout_stddev_ns,holdout_span_s,holdout_max_gap_s,holdout_rms_ns,holdout_residual_slope_ns_per_s,holdout_residual_trend_rms_ns,holdout_slope_iid_se_ns_per_s\n";
    out.calibrated<<"provider,record_kind,generation,window_index,first_offset,last_offset,pairs,equal,different,min_meas_tick,max_meas_tick,min_calib_ms,max_calib_ms,numeric_difference_count,numeric_difference_min,numeric_difference_max,numeric_difference_mean,numeric_difference_stddev\n";
    out.sequence<<"scope,generation,first_offset,last_offset,records,backwards,duplicates,candidate_wraps,unrecovered,depth_count,depth_min,depth_max,depth_mean,depth_stddev,recovery_count,recovery_min_records,recovery_max_records,recovery_mean_records,recovery_stddev_records";
    for(unsigned b=0;b<33;++b)out.sequence<<",backstep_log2_"<<b;
    out.sequence<<",highwater_lag_count,highwater_lag_min,highwater_lag_max,highwater_lag_mean,highwater_lag_stddev";
    for(unsigned b=0;b<33;++b)out.sequence<<",highwater_lag_log2_"<<b;
    out.sequence<<'\n';
    out.event_summary<<"event,detail,count,first_offset,last_offset\n";
    out.events<<"byte_offset,generation,evidence_generation,event,detail\n";
    if(out.timebase){if(!outputs.insert(out.timebase).second)throw std::invalid_argument("Timebase output must be distinct");
        out.timebase->imbue(std::locale::classic());
        *out.timebase<<"byte_offset,generation,evidence_generation,kind,provider,mask,native_tag,calib_ms,itow_ms,startup_ms,gpst_ns,time_valid,clock_bias_ns,clock_drift_nsps,speed_raw_word,record_index,temperature_raw_word,temperature_c,rawx_clock_reset,tacc_ns,facc_psps,native_segment,native_acceptance,native_unwrapped_tick,calibrated_segment,calibrated_acceptance,calibrated_unwrapped_tick\n";
    }
    Assessment a{out,{}, {}, {}, {}, {},0,0,0,0,{}, {}, {}, {}, {}};
    a.result.timebase_exported=out.timebase!=nullptr;
    a.result.meas_reorder_ticks=meas_reorder_ticks;UbxReader reader(input);std::uint64_t end=0;
    std::optional<std::uint32_t> startup;
    std::set<std::string> observed_streams;
    struct ExportCounter {Counter counter;std::uint64_t segment{0},generation{0};};
    std::map<std::string,ExportCounter> export_counters;
    auto track=[&](const std::string& key,std::uint32_t tick){
        auto& s=export_counters[key];
        if(s.generation!=a.generation){s={};s.generation=a.generation;}
        const auto step=s.counter.update(tick,kMod,10000,2);
        if(boundary(step)){++s.segment;s.counter={};s.counter.update(tick,kMod,10000);}
        return std::make_tuple(std::to_string(s.segment),step==Step::Reordered?std::string("Rejected"):std::string("Accepted"),std::to_string(s.counter.unwrapped));
    };
    // Cells are kept separate so integer GPST is never converted to double.
    auto time_row=[&](std::uint64_t offset,const char* kind,const std::array<std::string,11>& cells,const std::array<std::string,12>& extra={}){
        if(!out.timebase)return;
        *out.timebase<<offset<<','<<a.generation<<','<<a.evidence_generation<<','<<kind;
        for(const auto& cell:cells)*out.timebase<<','<<cell;
        for(const auto& cell:extra)*out.timebase<<','<<cell;
        *out.timebase<<'\n';
    };
    while(const auto record=reader.next_record()) {
        const auto offset=std::visit([](const auto& x){return x.byte_offset;},*record);
        if(offset!=end){a.cut(offset,"wire_gap");startup.reset();}
        if(const auto* n=std::get_if<NmeaSentence>(&*record)){end=offset+n->text.size();continue;}
        const auto& f=std::get<UbxFrame>(*record);end=offset+f.payload.size()+8;
        try {
            if(is_navigation_poll(f))continue;
            if(is_empty_esf_meas(f)){++a.result.empty_esf_meas;a.event(offset,"empty_esf_meas","Unsupported empty control-shaped frame");continue;}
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
                if(out.timebase)time_row(offset,"RAWX",{"","","","","","",t?std::to_string(t->gpst_ns()):"",t?"1":"0","","",""},{"0","","",reset?"1":"0","","",""});
            } else if(is_nav_status(f)) {
                const auto x=decode_nav_status(f,receiver_id,source_id);
                if(startup&&x.milliseconds_since_startup<*startup&&
                   kMod-*startup+x.milliseconds_since_startup>10000)a.cut(offset,"startup_backward");
                startup=x.milliseconds_since_startup;a.status(x,offset);
                if(out.timebase)time_row(offset,"STATUS",{"","","","",std::to_string(x.itow_ms),std::to_string(x.milliseconds_since_startup),"",x.week_set&&x.tow_set&&x.measurement_time.native_tick?"1":"0","","",""},{"0","","","","","",std::to_string(a.uptime.segment)});
            } else if(is_nav_clock(f)) {
                const auto x=decode_nav_clock(f,receiver_id,source_id);++a.result.clock_frames;
                if(out.timebase)time_row(offset,"CLOCK",{"","","","",std::to_string(x.itow_ms),"","",x.measurement_time.native_tick?"1":"0",std::to_string(x.clock_bias_ns),std::to_string(x.clock_drift_nsps),""},{"0","","","",std::to_string(x.time_accuracy_ns),std::to_string(x.frequency_accuracy_psps),""});
            } else if(is_esf(f)) {
                const auto x=decode_esf(f,receiver_id,source_id);
                if(const auto* r=std::get_if<EsfRaw>(&x.payload)) {
                    ++a.result.raw_frames;
                    // Export distinct native tags, not a fabricated six-axis epoch. Preserve first wire appearance.
                    struct RawTag {std::uint32_t tag;unsigned mask;std::optional<std::uint32_t> temperature;std::optional<double> celsius;std::uint64_t segment;bool accepted;std::uint64_t unwrapped;};
                    std::vector<RawTag> tags;
                    for(const auto& v:r->measurements)if(v.measurement.compatibility==EsfTypeCompatibility::Supported){
                        const auto k=axis(v.measurement.sensor_type);
                        bool accepted=true;
                        if(k){
                            observed_streams.insert(a.name("RAW",v.measurement.data_type));
                            accepted=a.sensor("RAW",v.measurement,v.sensor_time_tag,offset,1000000);
                        }
                        if(out.timebase&&(k||v.measurement.sensor_type==EsfSensorType::Temperature)){
                            const auto it=a.domains.find("RAW");
                            const auto segment=it==a.domains.end()?0:it->second.segment;
                            // Consecutive same-tag words only; do not merge through a boundary.
                            if(tags.empty()||tags.back().tag!=v.sensor_time_tag||tags.back().segment!=segment)
                                tags.push_back({v.sensor_time_tag,0,std::nullopt,std::nullopt,segment,true,0});
                            auto& z=tags.back();
                            if(k){z.mask|=1u<<*k;z.accepted=z.accepted&&accepted;z.unwrapped=it->second.counter.unwrapped;}
                            else {z.temperature=v.measurement.raw_word;z.celsius=v.measurement.value;}
                        }
                    }
                    for(std::size_t k=0;k<tags.size();++k){
                        const auto& z=tags[k];
                        time_row(offset,"RAW",{"",std::to_string(z.mask),std::to_string(z.tag),"","","","","1","","",""},
                            {std::to_string(k),z.temperature?std::to_string(*z.temperature):"",z.celsius?std::to_string(*z.celsius):"","","","",std::to_string(z.segment),z.accepted?"Accepted":"Rejected",z.mask&&z.accepted?std::to_string(z.unwrapped):"","","",""});
                    }
                } else if(const auto* m=std::get_if<EsfMeas>(&x.payload)) {
                    ++a.result.meas_frames;a.providers.insert(m->provider_id);
                    if(a.providers.size()>32)throw std::runtime_error("Clock assessment supports at most 32 MEAS providers");
                    a.calibration(*m,offset);a.meas_order(*m,offset);
                    unsigned mask=0;std::optional<std::uint32_t> speed,temperature;
                    std::optional<double> celsius;
                    for(const auto& v:m->measurements)if(v.compatibility==EsfTypeCompatibility::Supported){
                        if(out.timebase){if(const auto k=axis(v.sensor_type))mask|=1u<<*k;}
                        if(v.sensor_type==EsfSensorType::SpeedTick)speed=v.raw_word;
                        if(v.sensor_type==EsfSensorType::Temperature){temperature=v.raw_word;celsius=v.value;}
                    }
                    if(speed)++a.result.speed_tick_messages;
                    const auto label="MEAS:"+std::to_string(m->provider_id);
                    bool accepted=true;
                    for(const auto& v:m->measurements)if(axis(v.sensor_type)&&v.compatibility==EsfTypeCompatibility::Supported){
                        const auto stream=a.name(label,v.data_type);observed_streams.insert(stream);
                        if(out.timebase){const bool ok=a.sensor(stream,v,m->time_tag,offset,10000);accepted=accepted&&ok;}
                        else a.meas_sample(stream,v,m->time_tag,offset);
                    }
                    if(out.timebase){
                        std::string segments;
                        std::map<unsigned,std::uint64_t> axis_segments;
                        for(const auto& v:m->measurements)if(axis(v.sensor_type)&&v.compatibility==EsfTypeCompatibility::Supported){
                            const auto it=a.domains.find(a.name(label,v.data_type));
                            if(it!=a.domains.end())axis_segments[v.data_type]=it->second.segment;
                        }
                        for(const auto& [type,seg]:axis_segments)segments+=std::to_string(type)+":"+std::to_string(seg)+";";
                        const auto group=label+":"+std::to_string(mask)+(speed?":speed":":meas");
                        const auto [ns,na,nu]=track(group+":native",m->time_tag);
                        std::string cs,ca,cu;
                        if(m->calibrated_time_tag_ms)std::tie(cs,ca,cu)=track(group+":calib",*m->calibrated_time_tag_ms);
                        segments+=ns;
                        time_row(offset,speed?"SPEED":"MEAS",{std::to_string(m->provider_id),std::to_string(mask),std::to_string(m->time_tag),m->calibrated_time_tag_ms?std::to_string(*m->calibrated_time_tag_ms):"","","","",m->calibrated_time_tag_ms?"1":"0","","",speed?std::to_string(*speed):""},{"0",temperature?std::to_string(*temperature):"",celsius?std::to_string(*celsius):"","","","",segments,accepted?na:"Rejected",accepted&&na=="Accepted"?nu:"",cs,ca,ca=="Accepted"?cu:""});
                    }
                }
            }
        } catch(const std::invalid_argument& e) {
            ++a.result.decode_failures;a.event(offset,"decode_failure",e.what());
            if(is_esf(f)){
                std::ostringstream info;info<<"class="<<unsigned(f.id.message_class)<<";id="<<unsigned(f.id.message_id)<<";payload_size="<<f.payload.size()<<";first_bytes="<<std::hex<<std::setfill('0');
                for(std::size_t k=0;k<std::min<std::size_t>(f.payload.size(),64);++k)info<<std::setw(2)<<unsigned(f.payload[k]);
                // Bounded payload excerpts, first 16 failures only, with original offsets.
                if(a.result.decode_failures<=16)a.event(offset,"decode_frame_excerpt",info.str());
                a.cut(offset,"decode_failure");startup.reset();
            }
            else if(is_rawx(f)||is_nav_status(f))a.cut_evidence(offset,"decode_failure",true);
            else if(is_nav_clock(f))time_row(offset,"CLOCK_BOUNDARY",{});
        }
    }
    a.result.reader=reader.stats();
    if(a.result.reader.bytes_read>end)a.event(end,"wire_tail","Unparsed trailing bytes");
    a.result.sensor_streams=observed_streams.size();
    a.flush_reorder();
    for(auto& [label,d]:a.domains)a.close_domain(label,d,"eof");
    a.close_pair(a.uptime,"eof");
    a.close_tags();a.close_order();
    for(const auto& [key,count]:a.event_counts) {
        quote(out.event_summary,key.first);out.event_summary<<',';quote(out.event_summary,key.second);
        out.event_summary<<','<<count.n<<','<<count.first<<','<<count.last<<'\n';
    }
    a.result.basic_coverage=a.result.raw_cadence_segments||a.result.meas_cadence_segments||a.result.uptime_fits||a.result.calibrated_tags;
    for(auto* o:outputs)if(!*o)throw std::runtime_error("Clock assessment output failure");
    return a.result;
}
}
