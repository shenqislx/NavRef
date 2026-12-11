#include "navref/io/ubx_nav_pvt.hpp"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace navref::io {
namespace {

/** @brief Write a little-endian bit pattern. @param f Frame. @param o Offset.
 * @param v Bits. @param n Width. */
void put(UbxFrame& f,std::size_t o,std::uint32_t v,std::size_t n) {
    for(std::size_t i=0;i<n;++i) f.payload.at(o+i)=static_cast<std::uint8_t>(v>>(8*i));
}

/** @brief Synthetic F9 NAV-PVT payload with signed fields and nonzero flags.
 * @return Frame. */
UbxFrame sample() {
    UbxFrame f{{1,7},987,std::vector<std::uint8_t>(92)};
    put(f,0,345600123,4);put(f,4,2026,2);
    f.payload[6]=12;f.payload[7]=11;f.payload[8]=23;f.payload[9]=59;f.payload[10]=60;
    f.payload[11]=15;put(f,12,123,4);put(f,16,static_cast<std::uint32_t>(-125000000),4);
    f.payload[20]=4;f.payload[21]=0xa3;f.payload[22]=0xe0;f.payload[23]=19;
    put(f,24,static_cast<std::uint32_t>(-123456789),4);put(f,28,234567890,4);
    put(f,32,static_cast<std::uint32_t>(-1234),4);put(f,36,45678,4);
    put(f,40,1234,4);put(f,44,2345,4);
    put(f,48,12000,4);put(f,52,static_cast<std::uint32_t>(-7000),4);
    put(f,56,static_cast<std::uint32_t>(-3000),4);put(f,60,13892,4);
    put(f,64,33000000,4);put(f,68,75,4);put(f,72,12345,4);put(f,76,147,2);
    put(f,78,0x6016,2);put(f,84,32900000,4);put(f,88,static_cast<std::uint32_t>(-123),2);
    put(f,90,34,2);
    return f;
}

/** @brief Validate all decoded fields, signs, scaling, flags and source. */
TEST(NavPvt, DecodeFields) {
    const auto f=sample();ASSERT_TRUE(is_nav_pvt(f));
    const auto p=decode_nav_pvt(f,"f9k","recording");
    EXPECT_EQ(p.receiver_id,"f9k");EXPECT_EQ(p.source.source_id,"recording");
    EXPECT_EQ(p.source.byte_offset,987u);
    EXPECT_EQ(p.itow_ms,345600123u);EXPECT_EQ(p.measurement_time.native_tick,345600123);
    EXPECT_EQ(p.measurement_time.clock_domain,"f9k:nav_pvt_itow_ms");
    EXPECT_FALSE(p.measurement_time.resolved());EXPECT_FALSE(p.measurement_time.gpst);
    EXPECT_EQ(p.utc.year,2026);EXPECT_EQ(p.utc.month,12);EXPECT_EQ(p.utc.day,11);
    EXPECT_EQ(p.utc.hour,23);EXPECT_EQ(p.utc.minute,59);EXPECT_EQ(p.utc.second,60);
    EXPECT_EQ(p.utc.nano,-125000000);EXPECT_EQ(p.utc.accuracy_ns,123u);
    EXPECT_TRUE(p.utc.valid_date && p.utc.valid_time && p.utc.fully_resolved);
    EXPECT_EQ(p.native_fix_type,4);EXPECT_EQ(p.fix_type,NavPvtFixType::GnssDeadReckoning);
    EXPECT_EQ(p.carrier_solution,NavPvtCarrierSolution::Fixed);
    EXPECT_TRUE(p.fix_ok && p.differential_solution && p.vehicle_heading_valid && p.magnetic_declination_valid);
    EXPECT_FALSE(p.invalid_llh);EXPECT_EQ(p.flags3,0x6016);EXPECT_EQ(p.flags2,0xe0);
    EXPECT_EQ(p.valid,15);EXPECT_EQ(p.flags,0xa3);EXPECT_EQ(p.num_sv,19);
    EXPECT_NEAR(p.longitude_deg,-12.3456789,1e-10);EXPECT_NEAR(p.latitude_deg,23.456789,1e-10);
    EXPECT_NEAR(p.ellipsoidal_height_m,-1.234,1e-12);EXPECT_NEAR(p.msl_height_m,45.678,1e-12);
    EXPECT_NEAR(p.horizontal_accuracy_m,1.234,1e-12);EXPECT_NEAR(p.vertical_accuracy_m,2.345,1e-12);
    EXPECT_TRUE(p.velocity_ned_mps.isApprox(Eigen::Vector3d(12,-7,-3),1e-12));
    EXPECT_NEAR(p.ground_speed_mps,13.892,1e-12);EXPECT_NEAR(p.motion_heading_deg,330,1e-10);
    EXPECT_NEAR(p.speed_accuracy_mps,.075,1e-12);EXPECT_NEAR(p.heading_accuracy_deg,.12345,1e-12);
    EXPECT_NEAR(p.pdop,1.47,1e-12);EXPECT_NEAR(p.vehicle_heading_deg,329,1e-10);
    EXPECT_NEAR(p.magnetic_declination_deg,-1.23,1e-12);EXPECT_NEAR(p.magnetic_accuracy_deg,.34,1e-12);
    EXPECT_TRUE(p.usable_3d_position());
}

/** @brief Retain invalid payload values without promoting them to comparison positions. */
TEST(NavPvt, FixAndTimeValidity) {
    auto f=sample();
    for(unsigned type=0;type<=6;++type) {
        f.payload[20]=static_cast<std::uint8_t>(type);
        auto p=decode_nav_pvt(f,"r","s");
        EXPECT_EQ(p.usable_3d_position(),type==1 || type==3 || type==4);
        if(type==6) EXPECT_EQ(p.fix_type,NavPvtFixType::Unknown);
    }
    f.payload[20]=3;f.payload[21]=0xc0;f.payload[11]=0;
    auto p=decode_nav_pvt(f,"r","s");
    EXPECT_FALSE(p.usable_3d_position());EXPECT_FALSE(nav_pvt_wgs84_ecef(p));
    EXPECT_EQ(p.carrier_solution,NavPvtCarrierSolution::Reserved);
    EXPECT_FALSE(p.utc.valid_date || p.utc.valid_time || p.utc.fully_resolved);
    EXPECT_FALSE(p.vehicle_heading_valid || p.magnetic_declination_valid);
    EXPECT_NEAR(p.longitude_deg,-12.3456789,1e-10);
    f.payload[21]=1;f.payload[78]|=1;
    EXPECT_FALSE(decode_nav_pvt(f,"r","s").usable_3d_position());
    f.payload[78]&=0xfe;put(f,28,910000000,4);
    EXPECT_FALSE(decode_nav_pvt(f,"r","s").usable_3d_position());
    put(f,28,0,4);put(f,0,604800000,4);
    p=decode_nav_pvt(f,"r","s");EXPECT_EQ(p.itow_ms,604800000u);
    EXPECT_FALSE(p.measurement_time.resolved());
}

/** @brief Independently check WGS84 equatorial geometry and signed NED rotation. */
TEST(NavPvt, EcefAtEquator) {
    auto f=sample();put(f,24,0,4);put(f,28,0,4);put(f,32,1000,4);
    const auto p=decode_nav_pvt(f,"r","s");
    const auto e=nav_pvt_wgs84_ecef(p);ASSERT_TRUE(e);
    EXPECT_TRUE(e->position_ecef_m.isApprox(Eigen::Vector3d(6378138,0,0),1e-12));
    EXPECT_TRUE(e->velocity_ecef_mps.isApprox(Eigen::Vector3d(3,-7,12),1e-12));
    put(f,24,900000000,4);
    const auto east=nav_pvt_wgs84_ecef(decode_nav_pvt(f,"r","s"));ASSERT_TRUE(east);
    EXPECT_NEAR(east->position_ecef_m.x(),0,1e-8);EXPECT_NEAR(east->position_ecef_m.y(),6378138,1e-8);
    EXPECT_TRUE(east->velocity_ecef_mps.isApprox(Eigen::Vector3d(7,3,12),1e-12));
}

/** @brief Reject structurally invalid inputs; NAV2 is not silently treated as primary PVT. */
TEST(NavPvt, RejectMalformed) {
    auto f=sample();f.id.message_class=0x29;
    EXPECT_FALSE(is_nav_pvt(f));EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.payload.pop_back();EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.payload.push_back(0);EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(sample(),"","s")),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(sample(),"r","")),std::invalid_argument);
}

}
}
