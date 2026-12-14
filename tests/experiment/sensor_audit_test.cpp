#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/io/nmea_protocol.hpp"
#include <stdexcept>
#include <algorithm>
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
    std::ostringstream sensors,gnss,frames,summary,diagnostics,segments,windows,histogram,epochs,association,pvt,attitude,dynamics,alignment,clock,nmea,configuration,clock_consistency;
    /**
     * @brief Run audit with independent streams.
     * @param bytes Binary log.
     * @return Audit result.
     */
    SensorAuditResult run(const std::string& bytes) {
        std::istringstream input(bytes);
        return audit_sensor_timing(input,"r","s",{sensors,gnss,frames,summary,diagnostics,segments,windows,histogram,epochs,association,pvt,attitude,dynamics,alignment,clock,nmea,configuration,clock_consistency});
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
 * @brief Encode NAV-STATUS time validity and startup counter.
 * @param ms Native navigation time.
 * @param flags Receiver validity flags.
 * @param startup Startup time.
 * @return Wire frame.
 */
std::string nav_status(unsigned ms,unsigned flags=12,unsigned startup=0) {
    std::vector<std::uint8_t> p(16);put(p,0,ms);p[5]=static_cast<std::uint8_t>(flags);
    put(p,12,startup?startup:ms);return wire(1,3,p);
}

/**
 * @brief Generate clock solution with specified signed bias and drift.
 * @param ms Navigation iTOW.
 * @param bias Bias in ns.
 * @param drift Drift in ns/s.
 * @return Wire frame.
 */
std::string clock_model(unsigned ms,int bias,int drift) {
    std::vector<std::uint8_t> p(20);put(p,0,ms);put(p,4,static_cast<std::uint32_t>(bias));
    put(p,8,static_cast<std::uint32_t>(drift));put(p,12,10);put(p,16,100);return wire(1,0x22,p);
}

/**
 * @brief Validate raw/meas candidate pairing, cross-frame assembly, window evidence and dynamic exports.
 */
TEST(SensorAudit, MixedGnssImuLog) {
    std::string bytes=rawx(1)+clock(1000)+nav_status(1000);
    bytes+=raw(100,10,0,3)+raw(100,10,3,3)+meas(250,10);
    bytes+=raw(110,20)+meas(270,20)+rawx(11)+nav_status(11000)+clock(11000);
    bytes+=raw(120,30)+meas(290,30)+rawx(61)+clock(61000)+nav_status(61000);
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
/**
 * @brief Encode a valid NMEA sentence from its body.
 * @param body Characters between delimiter and checksum.
 * @return Wire sentence.
 */
std::string nmea(const std::string& body) {
    unsigned x=0;for(unsigned char ch:body)x^=ch;
    const char* hex="0123456789ABCDEF";
    return "$"+body+"*"+hex[x>>4]+hex[x&15]+"\r\n";
}

/**
 * @brief Verify signed clock estimates, missing absolute time and malformed length.
 */
TEST(SensorAudit, NavClockDecoder) {
    std::istringstream input(clock(1234));UbxReader reader(input);
    const auto f=reader.next();ASSERT_TRUE(f);
    const auto x=decode_nav_clock(*f,"r","s");
    EXPECT_EQ(x.clock_bias_ns,-12);EXPECT_EQ(x.clock_drift_nsps,34);
    EXPECT_EQ(x.time_accuracy_ns,56u);EXPECT_EQ(x.frequency_accuracy_psps,78u);
    EXPECT_EQ(x.measurement_time.native_tick,1234);EXPECT_FALSE(x.measurement_time.gpst);
    auto bad=*f;put(bad.payload,0,604800000);EXPECT_FALSE(decode_nav_clock(bad,"r","s").measurement_time.native_tick);
    bad.payload.pop_back();EXPECT_THROW(static_cast<void>(decode_nav_clock(bad,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify mixed valid NMEA does not induce artificial timing discontinuities.
 */
TEST(SensorAudit, MixedNmeaAndConfiguration) {
    const auto rmc=nmea("GNRMC,123519.25,A,3112.000,S,12130.000,W,10.0,84.4,111226,2.0,W,A,V");
    const auto gga=nmea("GNGGA,123519.25,3112.000,S,12130.000,W,4,18,0.8,10.0,M,-2.0,M,1.0,0042");
    std::vector<std::uint8_t> ver(70);const std::string sw="EXT CORE",hw="00190000",ext="FWVER=LAP 1.50";
    std::copy(sw.begin(),sw.end(),ver.begin());std::copy(hw.begin(),hw.end(),ver.begin()+30);
    std::copy(ext.begin(),ext.end(),ver.begin()+40);
    std::vector<std::uint8_t> cfg(4+4+2+4+8);cfg[0]=1;cfg[1]=0;put(cfg,4,0x30210001);put(cfg,8,100,2);
    put(cfg,10,0x50001234);put(cfg,14,0x89abcdef);put(cfg,18,0x12345678);
    std::vector<std::uint8_t> poll(8);put(poll,4,0x0fffFFFFu);
    const auto bytes=rawx(1)+clock(1000)+raw(10,1)+rmc+wire(0x0a,4,ver)+wire(5,1,{6,0x8b})+
        wire(5,0,{6,0x8b})+wire(6,0x8b,poll)+wire(6,0x8b,cfg)+gga+nmea("GNTXT,01,01,02,hello")+
        raw(20,2)+nav_status(1000)+rawx(2)+clock(2000)+nav_status(2000);
    Capture o;const auto r=o.run(bytes);
    EXPECT_EQ(r.status,SensorAuditStatus::Success);EXPECT_EQ(r.reader.discarded_bytes,0u);
    EXPECT_EQ(r.reader.valid_nmea_sentences,3u);EXPECT_EQ(r.nmea_fix_frames,2u);
    EXPECT_EQ(r.mon_ver_frames,1u);EXPECT_EQ(r.ack_frames,2u);EXPECT_EQ(r.valget_frames,2u);
    const auto fixes=rows(o.nmea.str());ASSERT_EQ(fixes.size(),2u);
    EXPECT_EQ(fixes[0].at("date_ddmmyy"),"111226");EXPECT_NEAR(std::stod(fixes[0].at("speed_mps")),10*1852.0/3600,1e-12);
    EXPECT_NEAR(std::stod(fixes[0].at("latitude_deg")),-31.2,1e-12);
    EXPECT_NEAR(std::stod(fixes[0].at("longitude_deg")),-121.5,1e-12);
    EXPECT_EQ(fixes[1].at("fix_quality"),"4");EXPECT_EQ(fixes[1].at("position_validity"),"Unknown");EXPECT_EQ(fixes[1].at("ellipsoidal_height_m"),"8");
    EXPECT_EQ(fixes[0].at("byte_offset"),std::to_string(rawx(1).size()+clock(1000).size()+raw(10,1).size()));
    const auto configs=rows(o.configuration.str());ASSERT_EQ(configs.size(),8u);
    EXPECT_EQ(configs[2].at("detail"),ext);EXPECT_EQ(configs[3].at("message"),"ACK-ACK");
    EXPECT_EQ(configs[4].at("message"),"ACK-NAK");
    EXPECT_EQ(configs[5].at("record"),"query");EXPECT_TRUE(configs[5].at("raw_bits").empty());
    EXPECT_EQ(configs[6].at("key_name"),"CFG-RATE-MEAS");EXPECT_EQ(configs[6].at("raw_bits"),"100");
    EXPECT_NEAR(std::stod(configs[6].at("physical_value")),0.1,1e-12);EXPECT_EQ(configs[6].at("unit"),"s");
    EXPECT_EQ(configs[7].at("raw_bits"),std::to_string(0x1234567889abcdefULL));
    const auto clocks=rows(o.clock.str());ASSERT_EQ(clocks.size(),2u);
    EXPECT_EQ(clocks[1].at("segment_id"),clocks[0].at("segment_id"));
    EXPECT_EQ(clocks[0].at("clock_bias_ns"),"-12");
}

/**
 * @brief Verify malformed NMEA recovery and empty fix fields.
 */
TEST(SensorAudit, NmeaRecoveryAndNoFix) {
    const auto nofix=nmea("GNRMC,,V,,,,,,,,,,N,V");
    std::istringstream input(nofix);UbxReader reader(input);
    const auto r=reader.next_record();ASSERT_TRUE(r);
    const auto x=decode_nmea_fix(std::get<NmeaSentence>(*r),"s");
    EXPECT_FALSE(x.utc_seconds_of_day);EXPECT_FALSE(x.latitude_deg);EXPECT_FALSE(x.position_reported_valid);
    auto invalid=nmea("GNGGA,123519,3112.000,N,12130.000,E,1,08,1.0,10,M,0,M,,");
    invalid[invalid.size()-4]='Z';
    Capture o;const auto a=o.run(rawx(1)+invalid+rawx(2)+clock(2000));
    EXPECT_EQ(a.reader.invalid_nmea_candidates,1u);EXPECT_EQ(a.rawx_frames,2u);EXPECT_GT(a.reader.discarded_bytes,0u);
}

/**
 * @brief Verify CFG key widths, unknown keys and malformed response rejection.
 */
TEST(SensorAudit, ValgetBounds) {
    UbxFrame f{{6,0x8b},0,{1,0,0,0}};
    for(const unsigned code:{1u,2u,3u,4u,5u}) {
        const auto o=f.payload.size();const unsigned width=code<=2?1u:1u<<(code-2);
        f.payload.resize(o+4+width);put(f.payload,o,(code<<28)|0x1234);
        for(unsigned i=0;i<width;++i)f.payload[o+4+i]=static_cast<std::uint8_t>(i+1);
    }
    const auto x=decode_cfg_valget(f,"s");ASSERT_EQ(x.items.size(),5u);
    EXPECT_EQ(x.items[0].bytes.size(),1u);EXPECT_EQ(x.items[2].bytes.size(),2u);
    EXPECT_EQ(x.items[3].bytes.size(),4u);EXPECT_EQ(x.items[4].bytes.size(),8u);
    EXPECT_EQ(x.items[4].raw_bits,0x0807060504030201ULL);EXPECT_TRUE(x.items[4].name.empty());
    f.payload.pop_back();EXPECT_THROW(static_cast<void>(decode_cfg_valget(f,"s")),std::invalid_argument);
}

/**
 * @brief Confirm that cold-start native iTOW alone cannot satisfy audit coverage.
 */
TEST(SensorAudit, NavClockValidity) {
    const auto prefix=rawx(1)+raw(10,1)+clock(1000)+nav_status(1000,0);
    Capture o;auto r=o.run(prefix+rawx(2)+raw(20,2)+clock(2000));
    EXPECT_EQ(r.clock_timed,2u);EXPECT_EQ(r.clock_gnss_time_confirmed,0u);
    EXPECT_EQ(r.status,SensorAuditStatus::PartialData);
    const auto cs=rows(o.clock.str());ASSERT_EQ(cs.size(),2u);
    EXPECT_EQ(cs[0].at("gnss_time_evidence"),"week_or_tow_unset");
    EXPECT_EQ(cs[1].at("gnss_time_evidence"),"missing_status");
    Capture duplicate;r=duplicate.run(clock(1000)+nav_status(1000)+nav_status(1000)+clock(2000)+nav_status(2000));
    EXPECT_EQ(r.clock_gnss_time_confirmed,1u);
    EXPECT_EQ(rows(duplicate.clock.str()).at(0).at("gnss_time_evidence"),"ambiguous_status");
    Capture repeated;r=repeated.run(clock(1000)+clock(1000)+nav_status(1000));
    EXPECT_EQ(r.clock_gnss_time_confirmed,0u);
}

/**
 * @brief Validate drift integration on continuous confirmed clock pairs, excluding reset intervals.
 */
TEST(SensorAudit, NavClockConsistency) {
    Capture o;
    const auto r=o.run(rawx(1)+clock_model(1000,100,20)+nav_status(1000)+
        nav_status(2000)+clock_model(2000,130,40)+rawx(3,true)+
        clock_model(3000,-100,50)+nav_status(3000)+clock_model(4000,-40,70)+nav_status(4000));
    EXPECT_EQ(r.clock_gnss_time_confirmed,4u);EXPECT_EQ(r.clock_consistency_intervals,2u);
    const auto cs=rows(o.clock_consistency.str());ASSERT_EQ(cs.size(),2u);
    EXPECT_EQ(cs[0].at("delta_time_s"),"1");EXPECT_EQ(cs[0].at("delta_bias_ns"),"30");
    EXPECT_EQ(cs[0].at("integrated_drift_ns"),"30");EXPECT_EQ(cs[0].at("residual_ns"),"0");
    EXPECT_EQ(cs[1].at("delta_bias_ns"),"60");EXPECT_EQ(cs[1].at("residual_ns"),"0");
    EXPECT_NE(cs[0].at("segment_id"),cs[1].at("segment_id"));
}

/**
 * @brief Legal polls and configuration semantic failures do not interrupt native sensor cadence.
 */
TEST(SensorAudit, PollAndConfigurationIsolation) {
    Capture o;const auto r=o.run(raw(10,1)+wire(1,0x22,{})+wire(1,3,{})+
        wire(6,0x8b,{1,0,0,0,1})+wire(5,0,{6,0x8b})+raw(20,2));
    EXPECT_EQ(r.navigation_polls,2u);EXPECT_EQ(r.configuration_failures,1u);
    EXPECT_EQ(r.decode_failures,1u);
    for(const auto& row:rows(o.segments.str()))if(row.at("stream")=="r:esf_raw_sensor:type:14"){
        EXPECT_EQ(row.at("samples"),"2");EXPECT_EQ(row.at("positive_intervals"),"1");
        EXPECT_EQ(row.at("max"),"10");
    }
}

/**
 * @brief Preserve invalid auxiliary measurements and distinguish DR/GGA evidence.
 */
TEST(SensorAudit, NmeaFixValidity) {
    Capture o;o.run(nmea("GNRMC,235960,A,3112.000,N,12130.000,E,-1,361,111226,,,E,V")+
        nmea("GNRMC,123519,V,3112.000,N,12130.000,E,1,2,111226,,,E,V")+
        nmea("GNGGA,123519,3112.000,N,12130.000,E,6,18,-1,10,M,0,M,-2,")+
        nmea("GNGGA,123519,3112.000,N,12130.000,E,0,00,1,10,M,0,M,,"));
    const auto rs=rows(o.nmea.str());ASSERT_EQ(rs.size(),4u);
    EXPECT_EQ(rs[0].at("position_validity"),"ReportedValid");
    EXPECT_EQ(rs[0].at("utc_leap_second_candidate"),"1");
    EXPECT_EQ(rs[0].at("invalid_auxiliary_fields"),"speed_mps;course_deg");
    EXPECT_EQ(rs[1].at("position_validity"),"Invalid");
    EXPECT_EQ(rs[2].at("position_validity"),"Unknown");EXPECT_EQ(rs[2].at("invalid_auxiliary_fields"),"hdop;differential_age_s");
    EXPECT_EQ(rs[3].at("position_validity"),"Invalid");
}

/**
 * @brief Verify typed known configuration values and retained invalid request fields.
 */
TEST(SensorAudit, CfgTypedValues) {
    UbxFrame f{{6,0x8b},0,{1,0,0,0}};
    auto add=[&](unsigned key,unsigned value,unsigned width) {
        const auto o=f.payload.size();f.payload.resize(o+4+width);put(f.payload,o,key);put(f.payload,o+4,value,width);
    };
    add(0x10080001,1,1);add(0x3006002e,0xff9c,2);add(0x20210003,5,1);add(0x30210001,100,2);
    add(0x10080001,2,1);
    const auto x=decode_cfg_valget(f,"s");ASSERT_EQ(x.items.size(),5u);
    EXPECT_EQ(x.items[0].type,CfgDataType::L);EXPECT_EQ(x.items[0].physical_value,1);
    EXPECT_EQ(x.items[1].type,CfgDataType::I2);EXPECT_EQ(x.items[1].physical_value,-1);
    EXPECT_EQ(x.items[2].enum_label,"NAVIC");ASSERT_TRUE(x.items[3].physical_value);
    EXPECT_NEAR(*x.items[3].physical_value,.1,1e-12);
    EXPECT_EQ(x.items[4].semantic_valid,false);EXPECT_FALSE(x.items[4].physical_value);
    f.payload.assign(4+65*4,0);f.payload[1]=9;
    const auto q=decode_cfg_valget(f,"s");EXPECT_EQ(q.items.size(),65u);EXPECT_FALSE(q.protocol_constraints_valid);
}

/**
 * @brief NAV-CLOCK coverage needs no legacy TIMEGPS messages.
 */
TEST(SensorAudit, LegacyTimeGpsOptional) {
    Capture o;const auto r=o.run(rawx(1)+clock(1000)+nav_status(1000)+raw(10,1)+
        rawx(2)+clock(2000)+nav_status(2000)+raw(20,2));
    EXPECT_EQ(r.status,SensorAuditStatus::Success);EXPECT_EQ(r.legacy_timegps_frames,0u);
}

/**
 * @brief An unsupported empty ESF-MEAS does not erase valid sensor continuity.
 */
TEST(SensorAudit, EmptyMeasDiagnostic) {
    Capture o;const auto r=o.run(raw(10,1)+wire(0x10,2,{})+raw(20,2));
    EXPECT_EQ(r.empty_esf_meas,1u);EXPECT_EQ(r.decode_failures,0u);
    EXPECT_EQ(r.raw_frames,2u);EXPECT_NE(o.diagnostics.str().find("EMPTY_ESF_MEAS"),std::string::npos);
    for(const auto& row:rows(o.segments.str()))if(row.at("stream")=="r:esf_raw_sensor:type:14")
        EXPECT_EQ(row.at("samples"),"2");
}

}
}
