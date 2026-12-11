#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"
#include <gtest/gtest.h>
#include <sstream>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace navref::experiment {
namespace {
using namespace io;
/**
 * @brief Write a little-endian integer.
 * @param p Payload.
 * @param o Offset.
 * @param x Bits.
 * @param n Width.
 */
void put(std::vector<std::uint8_t>& p,std::size_t o,std::uint32_t x,std::size_t n=4) {
    for(std::size_t i=0;i<n;++i) p.at(o+i)=static_cast<std::uint8_t>(x>>(8*i));
}
/**
 * @brief Construct a valid UBX wire frame.
 * @param cls Class.
 * @param id ID.
 * @param p Payload.
 * @return Bytes.
 */
std::string wire(std::uint8_t cls,std::uint8_t id,const std::vector<std::uint8_t>& p) {
    std::string s{static_cast<char>(0xb5),static_cast<char>(0x62),static_cast<char>(cls),static_cast<char>(id),
        static_cast<char>(p.size()&255),static_cast<char>((p.size()>>8)&255)};
    for(auto x:p) s.push_back(static_cast<char>(x));
    unsigned a=0,b=0;for(std::size_t i=2;i<s.size();++i){a=(a+static_cast<unsigned char>(s[i]))&255;b=(b+a)&255;}
    s.push_back(static_cast<char>(a));s.push_back(static_cast<char>(b));return s;
}
/**
 * @brief Verify signed fTOW, validity flags, week boundary and secondary identity.
 */
TEST(SensorAudit, TimeGps) {
    UbxFrame f{{1,0x20},20,std::vector<std::uint8_t>(16)};
    put(f.payload,0,1000);put(f.payload,4,static_cast<std::uint32_t>(-123));put(f.payload,8,2400,2);
    f.payload[11]=3;put(f.payload,12,50);
    const auto x=decode_nav_timegps(f,"r","s");ASSERT_TRUE(x.measurement_time.gpst);
    EXPECT_EQ(*x.measurement_time.gpst,GnssTime::from_week_tow(2400,999999877));
    EXPECT_EQ(x.navigation_group,NavigationGroup::PrimaryNonPriority);
    f.id.message_class=0x29;f.payload[11]=1;
    const auto y=decode_nav_timegps(f,"r","s");EXPECT_FALSE(y.measurement_time.gpst);
    EXPECT_EQ(y.navigation_group,NavigationGroup::Secondary);
    f.payload[11]=3;put(f.payload,4,500001);EXPECT_FALSE(decode_nav_timegps(f,"r","s").measurement_time.gpst);
    put(f.payload,0,0);put(f.payload,4,static_cast<std::uint32_t>(-1));
    const auto boundary=decode_nav_timegps(f,"r","s");
    ASSERT_TRUE(boundary.measurement_time.gpst);
    EXPECT_EQ(*boundary.measurement_time.gpst,GnssTime::from_week_tow(2399,kNanosecondsPerGpsWeek-1));
}

struct Capture {
    std::ostringstream sensors,gnss,frames,summary,diagnostics,segments,windows,histogram,epochs,association,pvt,attitude,dynamics,alignment,clock,nmea,configuration;
    /**
     * @brief Run audit with independent streams.
     * @param bytes Binary log.
     * @return Audit result.
     */
    SensorAuditResult run(const std::string& bytes) {
        std::istringstream input(bytes);
        return audit_sensor_timing(input,"r","s",{sensors,gnss,frames,summary,diagnostics,segments,windows,histogram,epochs,association,pvt,attitude,dynamics,alignment,clock,nmea,configuration});
    }
};
/**
 * @brief Read CSV rows by column name; test fixtures contain no embedded newlines.
 * @param text CSV.
 * @return Rows.
 */
std::vector<std::map<std::string,std::string>> rows(const std::string& text) {
    auto split=[](const std::string& line) {
        std::vector<std::string> cells;std::string field;bool quoted=false;
        for(std::size_t i=0;i<line.size();++i){
            const char ch=line[i];
            if(ch=='"') {if(quoted && i+1<line.size() && line[i+1]=='"'){field+='"';++i;}else quoted=!quoted;}
            else if(ch==','&&!quoted){cells.push_back(field);field.clear();}
            else field+=ch;
        }
        cells.push_back(field);return cells;
    };
    std::istringstream in(text);std::string line;std::getline(in,line);const auto names=split(line);
    std::vector<std::map<std::string,std::string>> result;
    while(std::getline(in,line)){
        const auto v=split(line);EXPECT_EQ(v.size(),names.size());if(v.size()!=names.size())continue;
        std::map<std::string,std::string> row;for(std::size_t i=0;i<v.size();++i)row[names[i]]=v[i];result.push_back(row);
    }
    return result;
}
constexpr unsigned types[]={14,13,5,16,17,18};
/**
 * @brief Generate RAW sensor words, optionally a subset of axes.
 * @param tick Tag.
 * @param value Signature seed.
 * @param first First axis.
 * @param count Axis count.
 * @return Wire frame.
 */
std::string raw(std::uint32_t tick,unsigned value,std::size_t first=0,std::size_t count=6) {
    std::vector<std::uint8_t> p(4+8*count);
    for(std::size_t i=0;i<count;++i){put(p,4+8*i,(types[first+i]<<24)|(value+first+i));put(p,8+8*i,tick);}
    return wire(0x10,3,p);
}
/**
 * @brief Generate matching MEAS signature.
 * @param tick Tag.
 * @param value Signature seed.
 * @param provider Provider.
 * @return Wire frame.
 */
std::string meas(std::uint32_t tick,unsigned value,unsigned provider=7) {
    std::vector<std::uint8_t> p(32);put(p,0,tick);put(p,4,6u<<11,2);put(p,6,provider,2);
    for(std::size_t i=0;i<6;++i)put(p,8+4*i,(types[i]<<24)|(value+i));
    return wire(0x10,2,p);
}
/**
 * @brief Generate a valid approximate RAWX epoch.
 * @param tow Seconds of week.
 * @param reset Reset flag.
 * @return Wire frame.
 */
std::string rawx(double tow,bool reset=false) {
    std::vector<std::uint8_t> p(16);std::uint64_t bits;std::memcpy(&bits,&tow,8);
    for(std::size_t i=0;i<8;++i)p[i]=static_cast<std::uint8_t>(bits>>(8*i));
    put(p,8,2400,2);p[12]=reset?2:0;p[13]=1;return wire(2,0x15,p);
}
/**
 * @brief Generate NAV-CLOCK.
 * @param ms Native iTOW.
 * @return Wire frame.
 */
std::string clock(unsigned ms) {
    std::vector<std::uint8_t> p(20);put(p,0,ms);put(p,4,static_cast<std::uint32_t>(-12));put(p,8,34);put(p,12,56);put(p,16,78);return wire(1,0x22,p);
}
/**
 * @brief Validate raw/meas candidate pairing, cross-frame assembly, window evidence and dynamic exports.
 */
TEST(SensorAudit, MixedGnssImuLog) {
    std::string bytes=rawx(1)+clock(1000);
    bytes+=raw(100,10,0,3)+raw(100,10,3,3)+meas(250,10);
    bytes+=raw(110,20)+meas(270,20)+rawx(11)+clock(11000);
    bytes+=raw(120,30)+meas(290,30)+rawx(61)+clock(61000);
    std::vector<std::uint8_t> pvt(92);put(pvt,0,61000);pvt[20]=3;pvt[21]=1;put(pvt,48,1234);
    bytes+=wire(0x29,7,pvt);
    std::vector<std::uint8_t> att(32);put(att,20,10);bytes+=wire(1,5,att);
    std::vector<std::uint8_t> ins(36);put(ins,0,1|(1u<<8));put(ins,12,1000);bytes+=wire(0x10,0x15,ins);
    std::vector<std::uint8_t> alg(16);alg[4]=1;bytes+=wire(0x10,0x14,alg);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.status,SensorAuditStatus::Success);EXPECT_EQ(r.rawx_timed,3u);EXPECT_EQ(r.clock_timed,3u);
    EXPECT_EQ(r.raw_complete,3u);EXPECT_EQ(r.meas_complete,3u);EXPECT_EQ(r.association_candidates,3u);
    const auto a=rows(o.association.str());ASSERT_EQ(a.size(),3u);
    for(std::size_t i=0;i<3;++i){EXPECT_EQ(a[i].at("status"),"unique_ordered_candidate");
        EXPECT_EQ(std::stoll(a[i].at("raw_tick")),100+10*i);EXPECT_EQ(std::stoll(a[i].at("meas_tick")),250+20*i);}
    // Synthetic clock ratio 2 and offset 50 are recoverable from the exported pairs, not GPST.
    EXPECT_EQ(std::stoll(a.back().at("meas_tick"))-std::stoll(a.front().at("meas_tick")),
              2*(std::stoll(a.back().at("raw_tick"))-std::stoll(a.front().at("raw_tick"))));
    const auto windows=rows(o.windows.str());
    bool ten=false,sixty=false;
    for(const auto& w:windows)if(w.at("stream")=="RAWX:gpst_ns"){
        ten|=w.at("nominal_rawx_window_s")=="10" && w.at("window_index")=="1";
        sixty|=w.at("nominal_rawx_window_s")=="60" && w.at("window_index")=="1";
    }
    EXPECT_TRUE(ten&&sixty);
    const auto pv=rows(o.pvt.str());ASSERT_EQ(pv.size(),1u);EXPECT_EQ(pv[0].at("group"),"3");
    EXPECT_NEAR(std::stod(pv[0].at("vn_mps")),1.234,1e-12);
    EXPECT_EQ(rows(o.attitude.str()).at(0).at("roll_valid"),"1");
    EXPECT_EQ(rows(o.dynamics.str()).at(0).at("gx_valid"),"1");
    EXPECT_EQ(rows(o.alignment.str()).at(0).at("usable_angles"),"1");
}
/**
 * @brief Repeated quantized signatures cannot produce a unique match.
 */
TEST(SensorAudit, AmbiguousStaticAssociation) {
    Capture o;const auto r=o.run(raw(100,10)+raw(110,10)+meas(200,10)+meas(210,10));
    EXPECT_EQ(r.association_candidates,0u);
    const auto a=rows(o.association.str());ASSERT_EQ(a.size(),2u);
    for(const auto& row:a)EXPECT_EQ(row.at("status"),"ambiguous_meas_signature");
}
/**
 * @brief Unique signatures with contradictory ordering are rejected.
 */
TEST(SensorAudit, AssociationOrderConflict) {
    Capture o;const auto r=o.run(raw(100,10)+raw(110,20)+meas(200,20)+meas(210,10));
    EXPECT_EQ(r.association_candidates,0u);
    for(const auto& row:rows(o.association.str()))EXPECT_EQ(row.at("status"),"order_conflict");
}
/**
 * @brief Segment wrap, reset and corrupted-log evidence without bridging intervals.
 */
TEST(SensorAudit, CounterAndIntegrityBoundaries) {
    std::string bytes=rawx(1)+raw(0xfffffff0u,1)+raw(0xfffffffau,2)+raw(4,3)+raw(14,4);
    bytes+=rawx(2,true)+raw(24,5);
    auto bad=raw(34,6);bad.back()^=1;bytes+=bad+raw(44,7)+raw(54,8);
    bytes+=wire(0x10,3,std::vector<std::uint8_t>(5))+raw(64,9);
    bytes+=raw(74,10).substr(0,10);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.status,SensorAuditStatus::PartialData);EXPECT_GE(r.reader.checksum_failures,1u);
    EXPECT_GE(r.reader.truncated_candidates,1u);EXPECT_EQ(r.decode_failures,1u);
    bool wrap=false,gap=false,decode=false,reset=false;
    for(const auto& row:rows(o.segments.str())){
        wrap|=row.at("boundary_reason")=="possible_counter_wrap";
        gap|=row.at("boundary_reason")=="wire_gap";
        decode|=row.at("boundary_reason")=="decode_failure";
        reset|=row.at("stream")=="RAWX:gpst_ns"&&row.at("boundary_reason")=="rawx_clock_reset";
        if(row.at("stream")=="r:esf_raw_sensor:type:14"&&!row.at("max").empty())
            EXPECT_EQ(std::stod(row.at("max")),10);
    }
    EXPECT_TRUE(wrap&&gap&&decode&&reset);
}
/**
 * @brief Validate repeated/missing axes and gyro/accelerometer label spread.
 */
TEST(SensorAudit, AxisTimingAndJitter) {
    std::string bytes=raw(100,1,0,3)+raw(100,1,0,1)+raw(100,1,3,2);
    std::vector<std::uint8_t> p(52);
    for(std::size_t i=0;i<6;++i){put(p,4+8*i,(types[i]<<24)|1);put(p,8+8*i,200+i);}
    bytes+=wire(0x10,3,p);
    for(unsigned t:{210,216,230,236,250})bytes+=raw(t,10+t);
    Capture o;const auto r=o.run(bytes);EXPECT_EQ(r.status,SensorAuditStatus::PartialData);
    bool duplicate=false;for(const auto& row:rows(o.epochs.str()))if(row.at("native_tick")=="100"){
        EXPECT_EQ(row.at("gx_count"),"2");EXPECT_EQ(row.at("az_count"),"0");duplicate=true;}
    EXPECT_TRUE(duplicate);
    const auto fs=rows(o.frames.str());ASSERT_GE(fs.size(),4u);
    EXPECT_EQ(fs[3].at("gyro_span_ticks"),"2");EXPECT_EQ(fs[3].at("accel_span_ticks"),"2");
    EXPECT_EQ(fs[3].at("gyro_minus_accel_median_ticks"),"-3");
    bool hist=false;for(const auto& row:rows(o.histogram.str()))if(row.at("stream")=="r:esf_raw_sensor:type:14"&&row.at("interval")=="6")hist=true;
    EXPECT_TRUE(hist);
}
/**
 * @brief Empty and partial inputs never report sufficient audit coverage.
 */
TEST(SensorAudit, EmptyAndPartialLog) {
    Capture empty;EXPECT_EQ(empty.run("").status,SensorAuditStatus::NoUsableData);
    Capture partial;EXPECT_EQ(partial.run(rawx(1)).status,SensorAuditStatus::PartialData);
    Capture malformed;EXPECT_EQ(malformed.run(wire(0x10,3,std::vector<std::uint8_t>(5))).status,SensorAuditStatus::NoUsableData);
}
}
}
