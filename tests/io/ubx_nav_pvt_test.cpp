#include "navref/io/ubx_protocol.hpp"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace navref::io {
namespace {

/**
 * @brief Write a little-endian bit pattern.
 * @param f Frame.
 * @param o Offset.
 * @param v Bits.
 * @param n Width.
 */
void put(UbxFrame& f,std::size_t o,std::uint32_t v,std::size_t n) {
    for(std::size_t i=0;i<n;++i) f.payload.at(o+i)=static_cast<std::uint8_t>(v>>(8*i));
}

/**
 * @brief Synthetic F9 NAV-PVT payload with signed fields and nonzero flags.
 * @return Frame.
 */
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

/**
 * @brief Validate all decoded fields, signs, scaling, flags and source.
 */
TEST(NavPvt, DecodeFields) {
    const auto f=sample();ASSERT_TRUE(is_nav_pvt(f));
    const auto p=decode_nav_pvt(f,"f9k","recording");
    EXPECT_EQ(p.receiver_id,"f9k");EXPECT_EQ(p.source.source_id,"recording");
    EXPECT_EQ(p.navigation_source,NavPvtSource::Primary);
    EXPECT_EQ(p.source.byte_offset,987u);
    EXPECT_EQ(p.itow_ms,345600123u);EXPECT_EQ(p.measurement_time.native_tick,345600123);
    EXPECT_EQ(p.measurement_time.clock_domain,"f9k:navigation_itow_ms");
    EXPECT_FALSE(p.measurement_time.resolved());EXPECT_FALSE(p.measurement_time.gpst);
    EXPECT_EQ(p.utc.year,2026);EXPECT_EQ(p.utc.month,12);EXPECT_EQ(p.utc.day,11);
    EXPECT_EQ(p.utc.hour,23);EXPECT_EQ(p.utc.minute,59);EXPECT_EQ(p.utc.second,60);
    EXPECT_EQ(p.utc.nano,-125000000);EXPECT_EQ(p.utc.accuracy_ns,123u);
    EXPECT_TRUE(p.utc.valid_date && p.utc.valid_time && p.utc.fully_resolved);
    EXPECT_TRUE(p.utc.calendar_fields_valid());EXPECT_TRUE(p.utc.usable_calendar());
    EXPECT_EQ(p.native_fix_type,4);EXPECT_EQ(p.fix_type,NavPvtFixType::GnssDeadReckoning);
    EXPECT_EQ(p.carrier_solution,NavPvtCarrierSolution::Fixed);
    EXPECT_TRUE(p.fix_ok && p.differential_solution && p.vehicle_heading_valid && p.magnetic_declination_valid);
    EXPECT_FALSE(p.invalid_llh);EXPECT_EQ(p.flags3,0x6016);EXPECT_EQ(p.flags2,0xe0);
    EXPECT_EQ(p.last_correction_age_code,11);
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

/**
 * @brief Retain invalid payload values without promoting them to comparison positions.
 */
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
    EXPECT_FALSE(p.measurement_time.resolved());EXPECT_FALSE(p.measurement_time.native_tick);
}

/**
 * @brief Independently check WGS84 equatorial geometry and signed NED rotation.
 */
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

/**
 * @brief Reject structurally invalid inputs for both recognized message classes.
 */
TEST(NavPvt, RejectMalformed) {
    auto f=sample();f.id.message_class=0x02;
    EXPECT_FALSE(is_nav_pvt(f));EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.id.message_id=0x17;
    EXPECT_FALSE(is_nav_pvt(f));EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.id.message_class=0x29;f.payload.resize(91);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.id.message_class=0x29;f.payload.resize(93);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.payload.pop_back();EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    f=sample();f.payload.push_back(0);EXPECT_THROW(static_cast<void>(decode_nav_pvt(f,"r","s")),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(sample(),"","s")),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(decode_nav_pvt(sample(),"r","")),std::invalid_argument);
}

/**
 * @brief Keep both PVT streams distinct even at identical native epochs.
 */
TEST(NavPvt, SecondaryStreamIdentity) {
    auto f=sample();
    const auto primary=decode_nav_pvt(f,"r","s");
    f.id.message_class=0x29;f.byte_offset+=100;
    ASSERT_TRUE(is_nav_pvt(f));
    const auto secondary=decode_nav_pvt(f,"r","s");
    EXPECT_EQ(secondary.navigation_source,NavPvtSource::Secondary);
    EXPECT_EQ(secondary.source.byte_offset,1087u);
    EXPECT_EQ(secondary.itow_ms,primary.itow_ms);
    EXPECT_EQ(secondary.measurement_time.native_tick,primary.measurement_time.native_tick);
    EXPECT_EQ(secondary.measurement_time.clock_domain,"r:navigation_itow_ms");
    EXPECT_EQ(secondary.measurement_time.clock_domain,primary.measurement_time.clock_domain);
    EXPECT_EQ(primary.navigation_group,NavigationGroup::PrimaryPriority);
    EXPECT_EQ(secondary.navigation_group,NavigationGroup::Secondary);
    EXPECT_FALSE(secondary.measurement_time.resolved());
    EXPECT_EQ(secondary.utc.nano,primary.utc.nano);
    EXPECT_EQ(secondary.fix_type,primary.fix_type);
    EXPECT_EQ(secondary.flags3,primary.flags3);
    EXPECT_EQ(secondary.last_correction_age_code,primary.last_correction_age_code);
    EXPECT_EQ(secondary.longitude_deg,primary.longitude_deg);
    EXPECT_EQ(secondary.ellipsoidal_height_m,primary.ellipsoidal_height_m);
    EXPECT_TRUE(secondary.velocity_ned_mps.isApprox(primary.velocity_ned_mps));
}

/**
 * @brief Reject out-of-range native ticks without discarding the raw iTOW or position.
 */
TEST(NavPvt, NativeTimeBoundaries) {
    for(const auto cls:{0x01,0x29}) {
        auto f=sample();f.id.message_class=static_cast<std::uint8_t>(cls);
        for(const std::uint32_t tick:{0u,604799999u,604800000u,std::numeric_limits<std::uint32_t>::max()}) {
            put(f,0,tick,4);
            const auto p=decode_nav_pvt(f,"r","s");
            EXPECT_EQ(p.itow_ms,tick);
            EXPECT_FALSE(p.measurement_time.resolved());EXPECT_FALSE(p.measurement_time.gpst);
            if(tick<604800000u) {
                ASSERT_TRUE(p.measurement_time.native_tick);
                EXPECT_EQ(*p.measurement_time.native_tick,tick);
            } else EXPECT_FALSE(p.measurement_time.native_tick);
            EXPECT_TRUE(p.usable_3d_position());
        }
    }
}

/**
 * @brief Separate structural UTC validation from receiver-reported validity.
 */
TEST(NavPvt, UtcCalendarValidity) {
    auto f=sample();
    const auto calendar=[&]() {return decode_nav_pvt(f,"r","s").utc;};
    put(f,4,2000,2);f.payload[6]=2;f.payload[7]=29;
    EXPECT_TRUE(calendar().usable_calendar());
    put(f,4,1900,2);EXPECT_FALSE(calendar().calendar_fields_valid());
    put(f,4,2024,2);EXPECT_TRUE(calendar().usable_calendar());
    put(f,4,2025,2);EXPECT_FALSE(calendar().usable_calendar());
    put(f,4,0,2);EXPECT_FALSE(calendar().calendar_fields_valid());
    put(f,4,2026,2);f.payload[6]=4;f.payload[7]=31;
    EXPECT_FALSE(calendar().calendar_fields_valid());
    f.payload[7]=30;
    for(const auto month:{0,13}) {
        f.payload[6]=static_cast<std::uint8_t>(month);
        EXPECT_FALSE(calendar().calendar_fields_valid());
    }
    f.payload[6]=4;f.payload[7]=0;EXPECT_FALSE(calendar().calendar_fields_valid());
    f.payload[7]=30;f.payload[8]=24;EXPECT_FALSE(calendar().calendar_fields_valid());
    f.payload[8]=23;f.payload[9]=60;EXPECT_FALSE(calendar().calendar_fields_valid());
    f.payload[9]=59;f.payload[10]=61;EXPECT_FALSE(calendar().calendar_fields_valid());
    f.payload[10]=60;EXPECT_TRUE(calendar().calendar_fields_valid()); // No leap table.
    for(const std::int32_t n:{-1000000001,-1000000000,0,1000000000,1000000001}) {
        put(f,16,static_cast<std::uint32_t>(n),4);
        EXPECT_EQ(calendar().calendar_fields_valid(),n>=-1000000000 && n<=1000000000);
    }
    put(f,16,0,4);
    for(unsigned flags=0;flags<8;++flags) {
        f.payload[11]=static_cast<std::uint8_t>(flags);
        const auto utc=calendar();
        EXPECT_TRUE(utc.calendar_fields_valid());
        EXPECT_EQ(utc.usable_calendar(),flags==7);
        EXPECT_EQ(utc.valid_date,(flags&1)!=0);
        EXPECT_EQ(utc.valid_time,(flags&2)!=0);
        EXPECT_EQ(utc.fully_resolved,(flags&4)!=0);
    }
}

/**
 * @brief Default-constructed public records are deterministic and unusable as fixes.
 */
TEST(NavPvt, SafeDefaults) {
    NavPvtResult p;
    EXPECT_EQ(p.navigation_source,NavPvtSource::Unknown);
    EXPECT_EQ(p.navigation_group,NavigationGroup::Unknown);
    EXPECT_EQ(p.fix_type,NavPvtFixType::Unknown);
    EXPECT_FALSE(p.fix_ok);EXPECT_TRUE(p.invalid_llh);
    EXPECT_FALSE(p.usable_3d_position());EXPECT_FALSE(nav_pvt_wgs84_ecef(p));
    EXPECT_FALSE(p.measurement_time.native_tick);EXPECT_FALSE(p.measurement_time.resolved());
    EXPECT_FALSE(p.utc.calendar_fields_valid());EXPECT_FALSE(p.utc.usable_calendar());
    EXPECT_TRUE(p.velocity_ned_mps.isZero());
    EXPECT_EQ(p.last_correction_age_code,0);
    NavPvtEcef e;EXPECT_TRUE(e.position_ecef_m.isZero());EXPECT_TRUE(e.velocity_ecef_mps.isZero());
}

/**
 * @brief Decode every correction-age code independently of other flags.
 */
TEST(NavPvt, CorrectionAgeBits) {
    auto f=sample();
    for(unsigned code=0;code<16;++code) {
        const auto flags=0x6001u|(code<<1);
        put(f,78,flags,2);
        const auto p=decode_nav_pvt(f,"r","s");
        EXPECT_EQ(p.last_correction_age_code,code);
        EXPECT_EQ(p.flags3,flags);EXPECT_TRUE(p.invalid_llh);
    }
}

/**
 * @brief Check general LLH geometry and local NED basis independently of Atlas.
 */
TEST(NavPvt, EcefAtGeneralPosition) {
    auto f=sample();
    put(f,24,1210000000u,4);put(f,28,310000000u,4);put(f,32,30000u,4);
    const auto p=decode_nav_pvt(f,"r","s");
    const auto e=nav_pvt_wgs84_ecef(p);ASSERT_TRUE(e);
    constexpr double pi=3.14159265358979323846;
    const double lat=31*pi/180,lon=121*pi/180;
    const double sp=std::sin(lat),cp=std::cos(lat),sl=std::sin(lon),cl=std::cos(lon);
    constexpr double a=6378137.0,flattening=1.0/298.257223563;
    constexpr double e2=flattening*(2-flattening);
    const double n=a/std::sqrt(1-e2*sp*sp);
    const Eigen::Vector3d reference_position((n+30)*cp*cl,(n+30)*cp*sl,(n*(1-e2)+30)*sp);
    Eigen::Matrix3d ned_to_ecef;
    ned_to_ecef<<-sp*cl,-sl,-cp*cl,
                 -sp*sl, cl,-cp*sl,
                  cp,    0,-sp;
    const Eigen::Vector3d reference_velocity=ned_to_ecef*Eigen::Vector3d(12,-7,-3);
    EXPECT_LT((e->position_ecef_m-reference_position).norm(),1e-6);
    EXPECT_LT((e->velocity_ecef_mps-reference_velocity).norm(),1e-12);
    EXPECT_NEAR(e->velocity_ecef_mps.norm(),p.velocity_ned_mps.norm(),1e-12);
    put(f,36,static_cast<std::uint32_t>(-99999),4);
    const auto other=nav_pvt_wgs84_ecef(decode_nav_pvt(f,"r","s"));
    ASSERT_TRUE(other);
    EXPECT_TRUE(other->position_ecef_m.isApprox(e->position_ecef_m,1e-14));
    EXPECT_TRUE(other->velocity_ecef_mps.isApprox(e->velocity_ecef_mps,1e-14));
}

/**
 * @brief Encode a decoded NAV-PVT payload and recover the scaled fields.
 */
TEST(NavPvt, EncodeRoundTrip) {
    const auto original = decode_nav_pvt(sample(), "r", "s");
    const auto payload = encode_nav_pvt_payload(original);
    ASSERT_EQ(payload.size(), 92u);
    UbxFrame frame{{1, 7}, 0, payload};
    const auto decoded = decode_nav_pvt(frame, "r", "s");
    EXPECT_EQ(decoded.itow_ms, original.itow_ms);
    EXPECT_EQ(decoded.utc.year, original.utc.year);
    EXPECT_EQ(decoded.utc.nano, original.utc.nano);
    EXPECT_EQ(decoded.native_fix_type, original.native_fix_type);
    EXPECT_EQ(decoded.carrier_solution, original.carrier_solution);
    EXPECT_TRUE(decoded.fix_ok && decoded.differential_solution && decoded.vehicle_heading_valid);
    EXPECT_NEAR(decoded.longitude_deg, original.longitude_deg, 1e-10);
    EXPECT_NEAR(decoded.latitude_deg, original.latitude_deg, 1e-10);
    EXPECT_NEAR(decoded.ellipsoidal_height_m, original.ellipsoidal_height_m, 1e-12);
    EXPECT_TRUE(decoded.velocity_ned_mps.isApprox(original.velocity_ned_mps, 1e-12));
    EXPECT_NEAR(decoded.motion_heading_deg, original.motion_heading_deg, 1e-10);
    const auto bytes = encode_ubx_frame(0x01, 0x07, payload);
    ASSERT_EQ(bytes.size(), 100u);
    EXPECT_EQ(bytes[0], 0xb5);
    EXPECT_EQ(bytes[1], 0x62);
    EXPECT_EQ(bytes[2], 0x01);
    EXPECT_EQ(bytes[3], 0x07);
}

}
}
