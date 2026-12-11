#include "navref/experiment/sensor_audit.hpp"
#include "navref/io/ubx_protocol.hpp"
#include <gtest/gtest.h>
#include <sstream>
#include <vector>

namespace navref::experiment {
namespace {
using namespace io;
/** @brief Write a little-endian integer. @param p Payload. @param o Offset. @param x Bits. @param n Width. */
void put(std::vector<std::uint8_t>& p,std::size_t o,std::uint32_t x,std::size_t n=4) {
    for(std::size_t i=0;i<n;++i) p.at(o+i)=static_cast<std::uint8_t>(x>>(8*i));
}
/** @brief Construct a valid UBX wire frame. @param cls Class. @param id ID. @param p Payload. @return Bytes. */
std::string wire(std::uint8_t cls,std::uint8_t id,const std::vector<std::uint8_t>& p) {
    std::string s{static_cast<char>(0xb5),static_cast<char>(0x62),static_cast<char>(cls),static_cast<char>(id),
        static_cast<char>(p.size()&255),static_cast<char>((p.size()>>8)&255)};
    for(auto x:p) s.push_back(static_cast<char>(x));
    unsigned a=0,b=0;for(std::size_t i=2;i<s.size();++i){a=(a+static_cast<unsigned char>(s[i]))&255;b=(b+a)&255;}
    s.push_back(static_cast<char>(a));s.push_back(static_cast<char>(b));return s;
}
/** @brief Verify signed fTOW, validity flags, week boundary and secondary identity. */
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
/** @brief Verify independent streams, cadence, duplicate/backward tags, and malformed frames. */
TEST(SensorAudit, NativeAudit) {
    std::string bytes;
    std::vector<std::uint8_t> raw(52);const unsigned types[]={14,13,5,16,17,18};
    for(unsigned tick:{100u,110u,110u,130u,5u,15u}) {
        for(std::size_t i=0;i<6;++i) {put(raw,4+8*i,(types[i]<<24)|1);put(raw,8+8*i,tick+(i==5?2:0));}
        bytes+=wire(0x10,3,raw);
    }
    std::vector<std::uint8_t> meas(12);put(meas,0,25);put(meas,6,7,2);put(meas,8,14u<<24);
    bytes+=wire(0x10,2,meas);put(meas,6,8,2);bytes+=wire(0x10,2,meas);
    bytes+=wire(0x10,3,std::vector<std::uint8_t>(5));
    std::vector<std::uint8_t> tg(16);put(tg,0,1000);put(tg,8,2400,2);tg[11]=3;
    bytes+=wire(1,0x20,tg);
    std::istringstream input(bytes);std::ostringstream sensors,gnss,frames,summary,diag;
    const auto result=audit_sensor_timing(input,"r","s",sensors,gnss,frames,summary,diag);
    EXPECT_EQ(result.raw_frames,6u);EXPECT_EQ(result.meas_frames,2u);EXPECT_EQ(result.timegps_frames,1u);
    EXPECT_EQ(result.decode_failures,1u);EXPECT_EQ(result.reader.valid_frames,10u);
    EXPECT_NE(summary.str().find("\"r:esf_raw_sensor:type:14\",native_tick,6,1,1,0,3,10,20,20,1"),std::string::npos);
    EXPECT_NE(summary.str().find("r:esf_meas_provider:7:type:14"),std::string::npos);
    EXPECT_NE(summary.str().find("r:esf_meas_provider:8:type:14"),std::string::npos);
    EXPECT_NE(frames.str().find("\"r:esf_raw_sensor\",6,0,2"),std::string::npos);
    EXPECT_NE(diag.str().find("UNRESOLVED"),std::string::npos);
    EXPECT_NE(diag.str().find("DECODE_FAILURE"),std::string::npos);
}
}
}
