#include "navref/experiment/clock_assessment.hpp"
#include <gtest/gtest.h>
#include <algorithm>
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
std::string meas(std::uint32_t tick,std::uint32_t calibrated,unsigned provider=7) {
    std::vector<std::uint8_t> p(16);put(p,0,tick);put(p,4,(1u<<11)|8,2);put(p,6,provider,2);
    put(p,8,5u<<24);put(p,12,calibrated);return wire(0x10,2,p);
}
struct Capture {
    std::ostringstream segments,windows,uptime,events;
    /**
     * @brief Run assessment on a synthetic recording.
     * @param bytes Wire bytes.
     * @return Counts.
     */
    ClockAssessmentResult run(const std::string& bytes) {
        std::istringstream in(bytes);return assess_clocks(in,"r","s",{segments,windows,uptime,events});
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
    for(const auto& row:s) {
        const double expected=row.at("stream")=="RAW:type:5"?42726:1000;
        EXPECT_NEAR(std::stod(row.at("training_rate_ticks_per_s")),expected,1e-9);
        EXPECT_EQ(row.at("holdout_count"),"2");EXPECT_NEAR(std::stod(row.at("holdout_mean_ppm")),0,1e-6);
        EXPECT_EQ(row.at("samples"),"1801");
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
    EXPECT_EQ(r.global_boundaries,1u);EXPECT_EQ(r.uptime_fits,1u);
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
        if(row.at("stream")=="MEAS:2:type:5")EXPECT_EQ(row.at("pairs"),"1");
        else EXPECT_EQ(row.at("pairs"),"2");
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
}
}
