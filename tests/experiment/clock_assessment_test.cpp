#include "navref/experiment/clock_assessment.hpp"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <streambuf>
#include <cstring>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace navref::experiment {
namespace {

/**
 * @brief Write a little-endian wire integer.
 * @param p Payload.
 * @param o Offset.
 * @param value Bits.
 * @param n Width in bytes.
 */
void put(std::vector<std::uint8_t>& p,std::size_t o,std::uint64_t value,std::size_t n=4) {
    for(std::size_t i=0;i<n;++i)p.at(o+i)=static_cast<std::uint8_t>(value>>(8*i));
}

/**
 * @brief Encode a synthetic checksum-valid UBX frame.
 * @param cls Class.
 * @param id Message ID.
 * @param p Payload.
 * @return Wire bytes.
 */
std::string wire(unsigned cls,unsigned id,const std::vector<std::uint8_t>& p) {
    std::string s{char(0xb5),char(0x62),char(cls),char(id),char(p.size()&255),char((p.size()>>8)&255)};
    for(auto x:p)s.push_back(static_cast<char>(x));
    unsigned a=0,b=0;for(std::size_t i=2;i<s.size();++i){a=(a+static_cast<unsigned char>(s[i]))&255;b=(b+a)&255;}
    s.push_back(static_cast<char>(a));s.push_back(static_cast<char>(b));return s;
}

/**
 * @brief Generate a native RAWX time epoch.
 * @param tow Seconds of week.
 * @param week GPS week.
 * @param reset Clock reset flag.
 * @return Wire frame.
 */
std::string rawx(double tow,unsigned week=2448,bool reset=false) {
    std::vector<std::uint8_t> p(16);std::uint64_t bits;std::memcpy(&bits,&tow,8);put(p,0,bits,8);
    put(p,8,week,2);p[12]=reset?2:0;p[13]=1;return wire(2,0x15,p);
}

/**
 * @brief Generate a same-message uptime/iTOW pair.
 * @param itow Native iTOW.
 * @param uptime Startup ms.
 * @param flags Validity bits.
 * @return Wire frame.
 */
std::string status(unsigned itow,unsigned uptime,unsigned flags=12) {
    std::vector<std::uint8_t> p(16);put(p,0,itow);p[5]=static_cast<std::uint8_t>(flags);put(p,12,uptime);
    return wire(1,3,p);
}

/**
 * @brief Encode one raw gyro-Z word with a native counter.
 * @param tick Native tag.
 * @return Wire frame.
 */
std::string raw(std::uint32_t tick) {
    std::vector<std::uint8_t> p(12);put(p,4,5u<<24);put(p,8,tick);return wire(0x10,3,p);
}

/**
 * @brief Encode a MEAS word and optional local calibrated tag.
 * @param tick Native tag.
 * @param calibrated Receiver-local tag.
 * @param provider Provider ID.
 * @return Wire frame.
 */
std::string meas(std::uint32_t tick,std::uint32_t calibrated,unsigned provider=7,unsigned type=5) {
    std::vector<std::uint8_t> p(16);put(p,0,tick);put(p,4,(1u<<11)|8,2);put(p,6,provider,2);
    put(p,8,type<<24);put(p,12,calibrated);return wire(0x10,2,p);
}
struct Capture {
    std::ostringstream segments,windows,uptime,events,models,validation,calibrated,sequence,event_summary,timebase;
    /**
     * @brief Run assessment on a synthetic recording.
     * @param bytes Wire bytes.
     * @return Counts.
     */
    ClockAssessmentResult run(const std::string& bytes,std::uint32_t horizon=0,bool export_timebase=false) {
        std::istringstream in(bytes);return assess_clocks(in,"r","s",{segments,windows,uptime,events,models,validation,calibrated,sequence,event_summary,export_timebase?&timebase:nullptr},horizon);
    }
};

/**
 * @brief Parse simple fixture CSV rows into named columns.
 * @param csv CSV text (no embedded delimiters in fixture values).
 * @return Rows.
 */
std::vector<std::map<std::string,std::string>> rows(const std::string& csv) {
    auto split=[](const std::string& line) {
        std::vector<std::string> cells;std::string f;
        for(char ch:line){if(ch==','){cells.push_back(f);f.clear();}else if(ch!='"')f+=ch;}
        cells.push_back(f);return cells;
    };
    std::istringstream in(csv);std::string line;std::getline(in,line);const auto keys=split(line);
    std::vector<std::map<std::string,std::string>> result;
    while(std::getline(in,line)){const auto v=split(line);EXPECT_EQ(v.size(),keys.size());if(v.size()!=keys.size())continue;
        std::map<std::string,std::string> row;for(std::size_t i=0;i<keys.size();++i)row[keys[i]]=v[i];result.push_back(row);}
    return result;
}

/**
 * @brief Recover exact synthetic rates and validate held-out windows without NAV-CLOCK.
 */
TEST(ClockAssessment, LongDurationWithoutNavClock) {
    std::string bytes;
    for(unsigned sec=0;sec<=1800;++sec) {
        const unsigned u=100000+1000*sec;
        bytes+=status(u+200000,u)+raw(123+42726*sec)+meas(u,u)+rawx(300+sec);
    }
    Capture o;const auto r=o.run(bytes);
    EXPECT_TRUE(r.basic_coverage);EXPECT_EQ(r.clock_frames,0u);EXPECT_EQ(r.sensor_streams,2u);
    EXPECT_EQ(r.calibrated_tags,1801u);EXPECT_EQ(r.calibrated_equal,1801u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),2u);
    for(const auto& row:s)EXPECT_EQ(row.at("samples"),"1801");
    const auto models=rows(o.models.str());ASSERT_EQ(models.size(),2u);
    for(const auto& row:models) {
        const double expected=row.at("stream")=="RAW:type:5"?42726:1000;
        EXPECT_NEAR(std::stod(row.at("training_rate_ticks_per_s")),expected,1e-9);
        EXPECT_EQ(row.at("holdout_count"),"2");EXPECT_NEAR(std::stod(row.at("holdout_mean_ppm")),0,1e-6);
        EXPECT_EQ(row.at("fit_status"),"ValidatedCoverage");
        EXPECT_NEAR(std::stod(row.at("phase_rms_s")),0,1e-10);
    }
    const auto u=rows(o.uptime.str());ASSERT_EQ(u.size(),1u);
    EXPECT_EQ(u[0].at("training_count"),"600");EXPECT_EQ(u[0].at("holdout_count"),"1201");
    EXPECT_NEAR(std::stod(u[0].at("offset_at_reference_ms")),200000,1e-8);
    EXPECT_NEAR(std::stod(u[0].at("offset_slope_ns_per_s")),0,1e-8);
    EXPECT_NEAR(std::stod(u[0].at("training_rms_ns")),0,1e-8);
}

/**
 * @brief Preserve plausible wraps but cut non-wrap backsteps and wire discontinuities.
 */
TEST(ClockAssessment, CandidateWrapAndBoundary) {
    std::string bytes=raw(0xffffff00u)+raw(128)+raw(512)+raw(512)+raw(100);
    bytes+=raw(484)+std::string(1,'x')+raw(868)+raw(1252);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.sensor_wraps,1u);EXPECT_EQ(r.sensor_boundaries,1u);EXPECT_EQ(r.global_boundaries,1u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),3u);
    EXPECT_EQ(s[0].at("candidate_wraps"),"1");EXPECT_EQ(s[0].at("duplicates"),"1");
    EXPECT_EQ(s[0].at("interval_count"),"2");EXPECT_EQ(s[0].at("mean_tick"),"384");
    EXPECT_EQ(s[1].at("boundary_reason"),"backward_tag");EXPECT_EQ(s[2].at("boundary_reason"),"wire_gap");
}

/**
 * @brief Accept a week rollover in status pairs while respecting RAWX reset boundaries.
 */
TEST(ClockAssessment, WeekAndReset) {
    Capture o;const auto r=o.run(status(604799000,1000)+raw(10)+rawx(604799,2448)+
        status(0,2000)+raw(20)+rawx(0,2449)+status(1000,3000)+raw(30)+rawx(1,2449,true)+
        status(2000,4000)+raw(40)+rawx(2,2449));
    EXPECT_EQ(r.global_boundaries,0u);EXPECT_EQ(r.evidence_boundaries,1u);EXPECT_EQ(r.uptime_fits,1u);
    const auto u=rows(o.uptime.str());ASSERT_EQ(u.size(),2u);
    EXPECT_EQ(u[0].at("training_count"),"3");EXPECT_NEAR(std::stod(u[0].at("offset_slope_ns_per_s")),0,1e-9);
    EXPECT_EQ(u[1].at("training_count"),"1");EXPECT_TRUE(u[1].at("offset_slope_ns_per_s").empty());
}

/**
 * @brief Verify held-out offset residuals remain independent of a frozen training fit.
 */
TEST(ClockAssessment, HeldOutOffsetChange) {
    std::string bytes;
    for(unsigned i=0;i<=610;++i)bytes+=status(200000+1000*i+(i>=600?2:0),100000+1000*i);
    Capture o;o.run(bytes);const auto u=rows(o.uptime.str());ASSERT_EQ(u.size(),1u);
    EXPECT_EQ(u[0].at("training_count"),"600");EXPECT_EQ(u[0].at("holdout_count"),"11");
    EXPECT_NEAR(std::stod(u[0].at("holdout_mean_ns")),2e6,1e-6);
}

/**
 * @brief Preserve provider independence and avoid stale RAWX endpoint reuse.
 */
TEST(ClockAssessment, FreshEndpointsAndProviderIdentity) {
    Capture o;const auto r=o.run(meas(10,10,1)+meas(11,12,2)+rawx(1)+rawx(2)+rawx(3)+
        meas(20,20,1)+rawx(4)+status(100,100)+status(200,200));
    EXPECT_EQ(r.calibrated_equal,2u);EXPECT_EQ(r.calibrated_different,1u);EXPECT_EQ(r.sensor_streams,2u);
    for(const auto& row:rows(o.windows.str())) {
        EXPECT_EQ(row.at("stream"),"MEAS:1:type:5");EXPECT_EQ(row.at("pairs"),"2");
    }
}

/**
 * @brief Empty logs have no coverage and provider cardinality is explicitly bounded.
 */
TEST(ClockAssessment, EmptyAndProviderLimit) {
    Capture empty;EXPECT_FALSE(empty.run("").basic_coverage);
    std::string bytes;for(unsigned p=0;p<33;++p)bytes+=meas(10,10,p);
    Capture many;EXPECT_THROW(static_cast<void>(many.run(bytes)),std::runtime_error);
}
/**
 * @brief Exercise noninteger sampling ratio and variable output phase.
 */
TEST(ClockAssessment, AsynchronousSampling) {
    constexpr double rate=42726.25;
    std::string bytes;
    std::uint64_t sample=0;
    for(unsigned k=0;k<=12000;++k) {
        const double t=k*.1;
        const double phase=.006*std::sin(k*.17);
        const auto target=static_cast<std::uint64_t>(std::floor((t+.02+phase)*rate/384));
        while(sample<=target) {bytes+=raw(static_cast<std::uint32_t>(1000+384*sample));++sample;}
        bytes+=rawx(300+t);
    }
    Capture o;const auto r=o.run(bytes);EXPECT_EQ(r.raw_validated_models,1u);
    const auto models=rows(o.models.str());ASSERT_EQ(models.size(),1u);
    EXPECT_NEAR(std::stod(models[0].at("training_rate_ticks_per_s")),rate,.1);
    EXPECT_LT(std::stod(models[0].at("phase_rms_s")),.02);
    EXPECT_EQ(models[0].at("fit_status"),"ValidatedCoverage");
    EXPECT_GT(rows(o.validation.str()).size(),0u);
}

/**
 * @brief Require actual training coverage rather than two distant endpoints.
 */
TEST(ClockAssessment, SparseTrainingWindow) {
    Capture o;const auto r=o.run(raw(100)+rawx(1)+raw(200)+rawx(2)+raw(300)+rawx(3));
    EXPECT_TRUE(r.basic_coverage);EXPECT_EQ(r.raw_rate_models,0u);
    const auto model=rows(o.models.str());ASSERT_EQ(model.size(),1u);
    EXPECT_EQ(model[0].at("fit_status"),"InsufficientCoverage");
}

/**
 * @brief Shared candidate wrap is visible to an axis first observed after wrap.
 */
TEST(ClockAssessment, AxisMissingAcrossWrap) {
    std::vector<std::uint8_t> p(12);put(p,4,14u<<24);put(p,8,128);
    Capture o;const auto r=o.run(raw(0xffffff00u)+raw(128)+wire(0x10,3,p)+raw(512));
    EXPECT_EQ(r.sensor_wraps,1u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),2u);
    for(const auto& row:s)if(row.at("stream")=="RAW:type:14")
        EXPECT_EQ(row.at("first_tick"),std::to_string((1ULL<<32)+128));
}

/**
 * @brief Large forward jumps cut a candidate domain and small backward arrivals are rejected.
 */
TEST(ClockAssessment, ForwardCounterJump) {
    Capture o;const auto r=o.run(raw(1000)+raw(1384)+raw(1300)+raw(10000000)+raw(10000384));
    EXPECT_EQ(r.reordered_tags,1u);EXPECT_EQ(r.sensor_boundaries,1u);EXPECT_EQ(r.forward_gaps,1u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),2u);
    EXPECT_EQ(s[0].at("mean_tick"),"384");EXPECT_EQ(s[1].at("mean_tick"),"384");
    EXPECT_EQ(s[1].at("boundary_reason"),"forward_gap");
}

/**
 * @brief Preserve native sensor cadence through a missing-GNSS interval.
 */
TEST(ClockAssessment, GnssOutage) {
    std::string bytes=raw(1000)+rawx(1);
    for(unsigned i=1;i<=100;++i)bytes+=raw(1000+384*i);
    bytes+=rawx(30)+raw(1000+384*101)+rawx(31);
    Capture o;const auto r=o.run(bytes);EXPECT_EQ(r.evidence_boundaries,1u);EXPECT_EQ(r.global_boundaries,0u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),1u);
    EXPECT_EQ(s[0].at("samples"),"102");EXPECT_EQ(s[0].at("mean_tick"),"384");
    EXPECT_EQ(rows(o.models.str()).size(),2u);
}

/**
 * @brief Reject inconsistent status pairs without contaminating the prior fit.
 */
TEST(ClockAssessment, UptimeOutlier) {
    Capture o;const auto r=o.run(status(1000,100)+status(2000,1100)+status(2010,2100)+status(4000,3100));
    EXPECT_EQ(r.uptime_rejected,1u);EXPECT_EQ(r.uptime_fits,1u);
    const auto u=rows(o.uptime.str());ASSERT_EQ(u.size(),2u);
    EXPECT_NEAR(std::stod(u[0].at("offset_slope_ns_per_s")),0,1e-8);
}

/**
 * @brief Fit calibrated tags separately by provider, without assuming native units.
 */
TEST(ClockAssessment, CalibratedTagDrift) {
    Capture o;const auto r=o.run(meas(100,205,1)+meas(200,405,1)+meas(300,605,1)+
        meas(100,100,2)+meas(200,200,2));
    EXPECT_EQ(r.calibrated_tags,5u);EXPECT_EQ(r.calibrated_different,3u);
    const auto s=rows(o.calibrated.str());ASSERT_EQ(s.size(),4u);
    for(const auto& row:s)if(row.at("record_kind")=="generation"){
        const bool first=row.at("provider")=="1";
        EXPECT_EQ(row.at("pairs"),first?"3":"2");
        EXPECT_EQ(row.at("different"),first?"3":"0");
        EXPECT_NEAR(std::stod(row.at("numeric_difference_mean")),first?205:0,1e-12);
    }
}

/**
 * @brief Detect a held-out affine phase shift even with unchanged local rate.
 */
TEST(ClockAssessment, HeldOutPhaseShift) {
    std::string bytes;
    for(unsigned i=0;i<=1200;++i)
        bytes+=raw(1000+42726*i+(i>=600?427:0))+rawx(300+i);
    Capture o;const auto r=o.run(bytes);EXPECT_EQ(r.raw_validated_models,1u);
    const auto s=rows(o.models.str());ASSERT_EQ(s.size(),1u);
    EXPECT_NEAR(std::stod(s[0].at("phase_mean_s")),427.0/42726,1e-9);
    EXPECT_NEAR(std::stod(s[0].at("holdout_mean_ppm")),0,1e-6);
}

class GeneratedLog : public std::streambuf {
    unsigned i_{0};
    std::string buffer_;
protected:
    /**
     * @brief Generate one bounded wire frame at a time.
     * @return Next byte or EOF.
     */
    int_type underflow() override {
        if(gptr()&&gptr()<egptr())return traits_type::to_int_type(*gptr());
        if(i_==300000)return traits_type::eof();
        buffer_=raw(1000+384*i_++);
        setg(buffer_.data(),buffer_.data(),buffer_.data()+buffer_.size());
        return traits_type::to_int_type(*gptr());
    }
};
class NullOutput : public std::streambuf {
protected:
    /**
     * @brief Discard output without accumulating CSV text.
     * @param ch Byte.
     * @return Accepted byte marker.
     */
    int_type overflow(int_type ch) override {return traits_type::not_eof(ch);}
};

/**
 * @brief Exercise long input with bounded fixture and output buffers.
 */
TEST(ClockAssessment, GeneratedStreamingLog) {
    GeneratedLog source;std::istream in(&source);
    NullOutput a,b,c,d,e,f,g,h,j;
    std::ostream oa(&a),ob(&b),oc(&c),od(&d),oe(&e),of(&f),og(&g),oh(&h),oj(&j);
    const auto r=assess_clocks(in,"r","s",{oa,ob,oc,od,oe,of,og,oh,oj});
    EXPECT_EQ(r.raw_frames,300000u);EXPECT_EQ(r.sensor_streams,1u);
    EXPECT_EQ(r.raw_cadence_segments,1u);EXPECT_TRUE(r.basic_coverage);
}

/**
 * @brief Verify calibrated-tag drift is visible in local windows and the owning segment.
 */
TEST(ClockAssessment, CalibratedTagWindows) {
    std::string bytes;
    for(unsigned sec=0;sec<=1200;++sec)
        bytes+=meas(1000*sec,1000*sec+(sec>=600?sec-600:0));
    Capture o;const auto r=o.run(bytes);EXPECT_EQ(r.calibrated_tags,1201u);
    const auto s=rows(o.calibrated.str());ASSERT_EQ(s.size(),2u);
    EXPECT_EQ(s[0].at("record_kind"),"window");EXPECT_EQ(s[0].at("different"),"600");
    EXPECT_EQ(s[0].at("numeric_difference_max"),"600");
    EXPECT_EQ(s[1].at("record_kind"),"generation");
}

/**
 * @brief Interleaved types have monotonic own tags without provider-level monotonicity.
 */
TEST(ClockAssessment, InterleavedMeasAxes) {
    std::string bytes;
    for(unsigned k=0;k<200;++k)bytes+=meas(1000+10*k,1000+10*k,7,5)+meas(994+10*k,994+10*k,7,16);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.sensor_boundaries,0u);EXPECT_EQ(r.calibrated_equal,400u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),2u);
    for(const auto& row:s){EXPECT_EQ(row.at("samples"),"200");EXPECT_EQ(row.at("mean_tick"),"10");}
    const auto order=rows(o.sequence.str());
    for(const auto& row:order){
        if(row.at("scope")=="ALL"||row.at("scope")=="MEAS:7"){EXPECT_EQ(row.at("backwards"),"200");EXPECT_EQ(row.at("depth_max"),"6");}
        if(row.at("scope").find(":type:")!=std::string::npos)EXPECT_EQ(row.at("backwards"),"0");
    }
    EXPECT_EQ(rows(o.calibrated.str()).size(),2u);
}

/**
 * @brief Reorder a bounded same-axis sequence without assigning delayed data to RAWX.
 */
TEST(ClockAssessment, OptionalMeasReorder) {
    Capture o;const auto r=o.run(meas(100,100)+meas(120,120)+meas(110,110)+rawx(1)+meas(130,130)+rawx(2),25);
    EXPECT_EQ(r.meas_late_dropped,0u);EXPECT_EQ(r.sensor_boundaries,0u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),1u);
    EXPECT_EQ(s[0].at("samples"),"4");EXPECT_EQ(s[0].at("mean_tick"),"10");
    EXPECT_TRUE(rows(o.models.str()).empty());
}

/**
 * @brief Reject late samples outside the explicitly selected reorder horizon.
 */
TEST(ClockAssessment, ReorderLateAndWrap) {
    Capture o;const auto r=o.run(meas(0xfffffff0,0xfffffff0)+meas(4,4)+meas(0xfffffffa,0xfffffffa)+
        meas(14,14)+meas(1,1),12);
    EXPECT_EQ(r.meas_late_dropped,1u);EXPECT_EQ(r.sensor_wraps,1u);
    const auto s=rows(o.segments.str());ASSERT_EQ(s.size(),1u);
    EXPECT_EQ(s[0].at("samples"),"4");EXPECT_EQ(s[0].at("mean_tick"),"10");
}

/**
 * @brief Preserve event counts while limiting repetitive detail rows.
 */
TEST(ClockAssessment, CompactEvents) {
    std::string bytes;
    for(unsigned k=0;k<100;++k)bytes+=meas(1000,1000)+meas(100,100);
    Capture o;const auto r=o.run(bytes);
    EXPECT_GT(r.suppressed_short_segments,0u);EXPECT_GT(r.suppressed_events,0u);
    EXPECT_LT(rows(o.events.str()).size(),40u);
    const auto s=rows(o.event_summary.str());ASSERT_FALSE(s.empty());
    EXPECT_EQ(rows(o.calibrated.str()).size(),2u);
}

/**
 * @brief Record malformed ESF payload excerpts without relaxing semantic checks.
 */
TEST(ClockAssessment, DecodeFrameExcerpt) {
    Capture o;const auto r=o.run(wire(0x10,2,{0x12,0x34})+meas(100,100));
    EXPECT_EQ(r.decode_failures,1u);
    EXPECT_NE(o.events.str().find("payload_size=2;first_bytes=1234"),std::string::npos);
}

/**
 * @brief Empty ESF-MEAS is observable but neither a measurement nor a reset.
 */
TEST(ClockAssessment, EmptyMeasNoBoundary) {
    Capture o;const auto r=o.run(raw(1000)+meas(100,100)+wire(0x10,2,{})+raw(1384)+meas(118,118));
    EXPECT_EQ(r.empty_esf_meas,1u);EXPECT_EQ(r.decode_failures,0u);EXPECT_EQ(r.global_boundaries,0u);
    EXPECT_EQ(r.raw_frames,2u);EXPECT_EQ(r.meas_frames,2u);
}

/**
 * @brief Learn nominal cadence and detect two missing RAW epochs, without hard-coding 384.
 */
TEST(ClockAssessment, LearnedRawEpochGap) {
    std::string bytes;
    for(unsigned i=0;i<12;++i)bytes+=raw(1000+400*i);
    bytes+=raw(1000+400*14);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.raw_epoch_gaps,1u);EXPECT_EQ(r.raw_missing_epochs_candidate,2u);
}

/**
 * @brief Late pre-wrap records must not advance high-water mark or double-count wraps.
 */
TEST(ClockAssessment, OrderAcrossWrap) {
    Capture o;o.run(meas(0xfffffff0,0xfffffff0)+meas(4,4)+meas(0xfffffffa,0xfffffffa)+meas(14,14),12);
    for(const auto& row:rows(o.sequence.str()))if(row.at("scope")=="MEAS:7:type:5"){
        EXPECT_EQ(row.at("candidate_wraps"),"1");EXPECT_EQ(row.at("backwards"),"1");
        EXPECT_EQ(row.at("highwater_lag_max"),"10");
    }
}

/**
 * @brief Export speed, calibrated tags, native status and integer RAWX time without calibration.
 */
TEST(ClockAssessment, ReceiverTimebaseExport) {
    Capture o;const auto r=o.run(rawx(200)+status(200000,1000)+meas(1010,1010,0,10)+meas(1015,1015,0,16),0,true);
    EXPECT_TRUE(r.timebase_exported);EXPECT_EQ(r.speed_tick_messages,1u);
    const auto rs=rows(o.timebase.str());ASSERT_EQ(rs.size(),4u);
    EXPECT_EQ(rs[0].at("kind"),"RAWX");EXPECT_FALSE(rs[0].at("gpst_ns").empty());
    EXPECT_EQ(rs[1].at("kind"),"STATUS");EXPECT_EQ(rs[1].at("startup_ms"),"1000");
    EXPECT_EQ(rs[2].at("kind"),"SPEED");EXPECT_EQ(rs[2].at("native_tag"),"1010");
    EXPECT_EQ(rs[2].at("calib_ms"),"1010");EXPECT_FALSE(rs[2].at("speed_raw_word").empty());
    EXPECT_EQ(rs[3].at("kind"),"MEAS");EXPECT_EQ(rs[3].at("mask"),"8");
    EXPECT_TRUE(rs[2].at("gpst_ns").empty());
    EXPECT_EQ(rs[0].at("rawx_clock_reset"),"0");
    EXPECT_EQ(rs[2].at("record_index"),"0");
    EXPECT_EQ(rs[2].at("native_acceptance"),"Accepted");
    EXPECT_EQ(rs[2].at("calibrated_segment"),"0");
    EXPECT_EQ(rs[2].at("native_unwrapped_tick"),"1010");
}

/**
 * @brief Detect one shared RAW gap, not six axis-level missing-epoch counts.
 */
TEST(ClockAssessment, SharedRawGap) {
    std::string bytes;
    for(unsigned i=0;i<12;++i){
        std::vector<std::uint8_t> p(4+6*8);
        const unsigned types[]={14,13,5,16,17,18};
        for(unsigned k=0;k<6;++k){put(p,4+8*k,types[k]<<24);put(p,8+8*k,1000+400*i);}
        bytes+=wire(0x10,3,p);
    }
    std::vector<std::uint8_t> p(4+6*8);
    const unsigned types[]={14,13,5,16,17,18};
    for(unsigned k=0;k<6;++k){put(p,4+8*k,types[k]<<24);put(p,8+8*k,1000+400*14);}
    Capture o;const auto r=o.run(bytes+wire(0x10,3,p));
    EXPECT_EQ(r.raw_epoch_gaps,1u);EXPECT_EQ(r.raw_missing_epochs_candidate,2u);
    EXPECT_NE(o.events.str().find("step=1200;candidate_missing=2"),std::string::npos);
}

/**
 * @brief Preserve native RAW temperature and multiple distinct tags at one frame offset.
 */
TEST(ClockAssessment, RawTemperatureExport) {
    std::vector<std::uint8_t> p(20);
    put(p,4,5u<<24);put(p,8,1000);
    put(p,12,(12u<<24)|2500);put(p,16,1001);
    Capture o;o.run(wire(0x10,3,p)+meas(110,110,0,12),0,true);
    const auto rs=rows(o.timebase.str());ASSERT_EQ(rs.size(),3u);
    EXPECT_EQ(rs[0].at("native_tag"),"1000");
    EXPECT_EQ(rs[1].at("native_tag"),"1001");
    EXPECT_EQ(rs[1].at("record_index"),"1");
    EXPECT_NEAR(std::stod(rs[1].at("temperature_c")),25,1e-9);
    EXPECT_EQ(rs[0].at("byte_offset"),rs[1].at("byte_offset"));
    EXPECT_FALSE(rs[2].at("temperature_raw_word").empty());
}

/**
 * @brief Native timebase export must not use reordered segment metadata.
 */
TEST(ClockAssessment, TimebaseRejectsReorder) {
    Capture o;
    EXPECT_THROW(static_cast<void>(o.run(meas(100,100),10,true)),std::invalid_argument);
}

/**
 * @brief Preserve but exclude rejected RAW tag from accepted timebase evidence.
 */
TEST(ClockAssessment, RejectedRawTimebaseTag) {
    Capture o;o.run(raw(1000)+raw(1384)+raw(1300),0,true);
    const auto rs=rows(o.timebase.str());ASSERT_EQ(rs.size(),3u);
    EXPECT_EQ(rs[2].at("native_acceptance"),"Rejected");
    EXPECT_TRUE(rs[2].at("native_unwrapped_tick").empty());
}

/**
 * @brief One early missing interval must not bias nominal cadence initialization.
 */
TEST(ClockAssessment, RobustGapCadence) {
    std::string bytes=raw(1000);
    unsigned tick=1000;
    for(unsigned i=0;i<8;++i){tick+=i==3?1152:384;bytes+=raw(tick);}
    tick+=1152;bytes+=raw(tick);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.raw_epoch_gaps,1u);EXPECT_EQ(r.raw_missing_epochs_candidate,2u);
}

}
}
