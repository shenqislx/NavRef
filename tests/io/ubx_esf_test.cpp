#include "navref/io/ubx_protocol.hpp"
#include <sstream>
#include <limits>
#include <gtest/gtest.h>
#include <stdexcept>

namespace navref::io {
namespace {
constexpr double deg=0.017453292519943295769;

/**
 * @brief Write a little-endian integer.
 * @param f Frame.
 * @param o Offset.
 * @param v Bits.
 * @param n Width.
 */
void put(UbxFrame& f,std::size_t o,std::uint32_t v,std::size_t n=4) {
    for(std::size_t i=0;i<n;++i) f.payload.at(o+i)=static_cast<std::uint8_t>(v>>(8*i));
}

/**
 * @brief Construct an empty synthetic message.
 * @param cls Class.
 * @param id ID.
 * @param n Length.
 * @return Frame.
 */
UbxFrame frame(std::uint8_t cls,std::uint8_t id,std::size_t n) {
    return {{cls,id},42,std::vector<std::uint8_t>(n)};
}

/**
 * @brief Encode a sensor word.
 * @param type Sensor type.
 * @param bits Data.
 * @return Packed word.
 */
std::uint32_t word(std::uint8_t type,std::uint32_t bits) {
    return (static_cast<std::uint32_t>(type)<<24)|(bits&0xffffffu);
}

/**
 * @brief Verify RAW 8-bit types, signed fields, independent timestamps and unknown types.
 */
TEST(Esf, RawSensorWords) {
    auto f=frame(0x10,3,4+6*8);
    const std::uint32_t words[]={word(5,-4096),word(13,0x800000),word(14,0x7fffff),
        word(16,-1024),word(12,-123),word(0x85,1)};
    for(std::size_t i=0;i<6;++i) {put(f,4+8*i,words[i]);put(f,8+8*i,100+i);}
    const auto r=decode_esf(f,"r","s");EXPECT_EQ(r.source.byte_offset,42u);
    const auto& m=std::get<EsfRaw>(r.payload).measurements;ASSERT_EQ(m.size(),6u);
    ASSERT_TRUE(m[0].measurement.value);EXPECT_NEAR(*m[0].measurement.value,-deg,1e-14);
    EXPECT_EQ(m[0].measurement.unit,EsfSensorUnit::AngularRateRadps);
    EXPECT_NEAR(*m[1].measurement.value,-2048*deg,1e-12);
    EXPECT_NEAR(*m[2].measurement.value,8388607*deg/4096,1e-12);
    EXPECT_DOUBLE_EQ(*m[3].measurement.value,-1);
    EXPECT_NEAR(*m[4].measurement.value,-1.23,1e-12);
    EXPECT_EQ(m[5].measurement.data_type,0x85);EXPECT_FALSE(m[5].measurement.value);
    for(std::size_t i=0;i<6;++i) {
        EXPECT_EQ(m[i].measurement.raw_word,words[i]);EXPECT_EQ(m[i].sensor_time_tag,100+i);
    }
    f.payload.pop_back();EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify optional MEAS count/tag, 6-bit type, wheel direction and malformed lengths.
 */
TEST(Esf, MeasSensorWords) {
    auto f=frame(0x10,2,24);put(f,0,123);
    put(f,4,(3u<<11)|8|4|2,2);put(f,6,321,2);
    put(f,8,word(0xd0,-2048));put(f,12,word(8,0x800123));put(f,16,word(11,-1500));put(f,20,999);
    const auto r=decode_esf(f,"r","s");const auto& m=std::get<EsfMeas>(r.payload);
    EXPECT_EQ(m.time_tag,123u);EXPECT_EQ(m.provider_id,321);EXPECT_EQ(m.time_mark_sent,2);
    EXPECT_TRUE(m.falling_edge);EXPECT_EQ(m.reported_count,3);EXPECT_EQ(m.calibrated_time_tag_ms,999u);
    ASSERT_EQ(m.measurements.size(),3u);EXPECT_EQ(m.measurements[0].data_type,16);
    EXPECT_DOUBLE_EQ(*m.measurements[0].value,-2);
    EXPECT_EQ(m.measurements[1].unit,EsfSensorUnit::WheelTicks);
    EXPECT_DOUBLE_EQ(*m.measurements[1].value,291);EXPECT_EQ(m.measurements[1].backwards,true);
    EXPECT_DOUBLE_EQ(*m.measurements[2].value,-1.5);
    put(f,4,8,2);EXPECT_EQ(std::get<EsfMeas>(decode_esf(f,"r","s").payload).measurements.size(),3u);
    put(f,4,8|(2u<<11),2);EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    f.payload.resize(8);EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    put(f,4,0,2);EXPECT_TRUE(std::get<EsfMeas>(decode_esf(f,"r","s").payload).measurements.empty());
}

/**
 * @brief Verify ALG orientation fields and alignment flags, not navigation attitude.
 */
TEST(Esf, Alignment) {
    auto f=frame(0x10,0x14,16);put(f,0,1234);f.payload[4]=1;f.payload[5]=9;f.payload[6]=7;
    put(f,8,12345);put(f,12,-1234,2);put(f,14,-2345,2);
    const auto r=decode_esf(f,"r","s");const auto& a=std::get<EsfAlg>(r.payload);
    EXPECT_EQ(a.measurement_time.native_tick,1234);EXPECT_FALSE(a.measurement_time.resolved());
    EXPECT_TRUE(a.automatic_alignment_running);EXPECT_EQ(a.alignment_status,4);
    EXPECT_EQ(a.navigation_group,NavigationGroup::PrimaryNonPriority);
    EXPECT_TRUE(a.angles_in_range());EXPECT_FALSE(a.usable_alignment_angles());
    EXPECT_TRUE(a.tilt_error && a.yaw_error && a.angle_error);
    EXPECT_NEAR(a.yaw_rad,123.45*deg,1e-12);EXPECT_NEAR(a.pitch_rad,-12.34*deg,1e-12);
    EXPECT_NEAR(a.roll_rad,-23.45*deg,1e-12);
    f.payload[4]=2;EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify six independently valid compensated INS channels.
 */
TEST(Esf, VehicleDynamics) {
    auto f=frame(0x10,0x15,36);put(f,0,1|(1u<<8)|(1u<<10)|(1u<<12));put(f,8,456);
    const std::int32_t rates[]={-1000,2000,-3000},accels[]={123,-234,345};
    for(std::size_t i=0;i<3;++i) {put(f,12+4*i,static_cast<std::uint32_t>(rates[i]));put(f,24+4*i,static_cast<std::uint32_t>(accels[i]));}
    const auto r=decode_esf(f,"r","s");const auto& s=std::get<EsfIns>(r.payload);
    EXPECT_EQ(s.itow_ms,456u);EXPECT_FALSE(s.measurement_time.resolved());
    EXPECT_EQ(s.navigation_group,NavigationGroup::PrimaryPriority);
    for(std::size_t i=0;i<3;++i) {
        EXPECT_EQ(s.angular_rate_radps[i].usable(),i!=1);
        EXPECT_EQ(s.gravity_free_acceleration_mps2[i].usable(),i==1);
        EXPECT_NEAR(*s.angular_rate_radps[i].value,rates[i]*0.001*deg,1e-14);
        EXPECT_NEAR(*s.gravity_free_acceleration_mps2[i].value,accels[i]*0.01,1e-14);
    }
    f.payload[0]=0;EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify fusion initialization and sensor faults with exact count validation.
 */
TEST(Esf, Status) {
    auto f=frame(0x10,0x10,24);put(f,0,604800000);f.payload[4]=2;
    f.payload[5]=2|(3<<2)|(2<<5);f.payload[6]=1;f.payload[12]=1;f.payload[15]=2;
    f.payload[16]=5|64;f.payload[17]=2|(3<<2);f.payload[18]=100;f.payload[19]=15;
    f.payload[20]=16|128;f.payload[21]=1|(2<<2);f.payload[22]=50;
    const auto r=decode_esf(f,"r","s");const auto& s=std::get<EsfStatus>(r.payload);
    EXPECT_FALSE(s.measurement_time.native_tick);EXPECT_EQ(s.fusion_mode,1);
    EXPECT_EQ(s.navigation_group,NavigationGroup::PrimaryNonPriority);
    EXPECT_EQ(s.wheel_tick_init,2);EXPECT_EQ(s.mount_alignment_init,3);EXPECT_EQ(s.ins_init,2);EXPECT_EQ(s.imu_init,1);
    ASSERT_EQ(s.sensors.size(),2u);const auto& a=s.sensors[0];const auto& b=s.sensors[1];
    EXPECT_EQ(a.data_type,5);EXPECT_TRUE(a.used);EXPECT_FALSE(a.ready);EXPECT_EQ(a.calibration_status,2);
    EXPECT_EQ(a.time_status,3);EXPECT_EQ(a.frequency_hz,100);
    EXPECT_TRUE(a.bad_measurement && a.bad_time_tag && a.missing_measurement && a.noisy_measurement);
    EXPECT_TRUE(b.ready);EXPECT_FALSE(b.used);EXPECT_EQ(b.data_type,16);EXPECT_EQ(b.time_status,2);
    f.payload[15]=1;EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    f.payload[15]=2;f.payload[4]=1;EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify command recognition and rejection of unknown IDs and poll-shaped payloads.
 */
TEST(Esf, CommandAndMalformed) {
    auto f=frame(0x10,0x13,0);EXPECT_TRUE(is_esf(f));
    EXPECT_TRUE(std::holds_alternative<EsfResetAlg>(decode_esf(f,"r","s").payload));
    f.payload.push_back(0);EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    for(auto id:{2,3,0x10,0x14,0x15}) {
        f=frame(0x10,static_cast<std::uint8_t>(id),0);EXPECT_TRUE(is_esf(f));
        EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    }
    f=frame(0x10,0xff,0);EXPECT_FALSE(is_esf(f));
    EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    f=frame(0x10,0x13,0);EXPECT_THROW(static_cast<void>(decode_esf(f,"","s")),std::invalid_argument);
}

/**
 * @brief Verify NAV-ATT angles, independent unavailable accuracy and native time.
 */
TEST(NavAux, Attitude) {
    auto f=frame(1,5,32);put(f,0,99);put(f,8,-100000);put(f,12,200000);put(f,16,27000000);
    put(f,20,1000);put(f,24,0);put(f,28,500);
    const auto a=decode_nav_att(f,"r","s");EXPECT_TRUE(is_nav_att(f));EXPECT_EQ(a.source.byte_offset,42u);
    EXPECT_FALSE(a.measurement_time.resolved());EXPECT_EQ(a.measurement_time.native_tick,99);
    EXPECT_EQ(a.navigation_group,NavigationGroup::PrimaryPriority);
    EXPECT_NEAR(*a.attitude_rad[0].value,-deg,1e-14);EXPECT_TRUE(a.attitude_rad[0].usable());
    EXPECT_NEAR(a.reported_accuracy_rad[0],0.01*deg,1e-14);
    EXPECT_FALSE(a.attitude_rad[0].standard_deviation);
    EXPECT_NEAR(*a.attitude_rad[1].value,2*deg,1e-14);EXPECT_FALSE(a.attitude_rad[1].usable());
    EXPECT_FALSE(a.attitude_rad[1].standard_deviation);EXPECT_DOUBLE_EQ(a.reported_accuracy_rad[1],0);
    EXPECT_NEAR(*a.attitude_rad[2].value,270*deg,1e-12);
    f.payload[4]=1;EXPECT_THROW(static_cast<void>(decode_nav_att(f,"r","s")),std::invalid_argument);
    f.payload.resize(31);EXPECT_THROW(static_cast<void>(decode_nav_att(f,"r","s")),std::invalid_argument);
}

/**
 * @brief Verify NAV-STATUS bit positions and no inferred GPST.
 */
TEST(NavAux, Status) {
    auto f=frame(1,3,16);put(f,0,100);f.payload[4]=4;f.payload[5]=15;
    f.payload[6]=0xc3;f.payload[7]=0x93;put(f,8,4567);put(f,12,7654321);
    const auto s=decode_nav_status(f,"r","s");EXPECT_TRUE(is_nav_status(f));
    EXPECT_TRUE(s.fix_ok && s.differential_solution && s.week_set && s.tow_set);
    EXPECT_EQ(s.navigation_group,NavigationGroup::PrimaryNonPriority);
    EXPECT_TRUE(s.differential_corrections_available && s.carrier_solution_valid);
    EXPECT_EQ(s.map_matching,3);EXPECT_EQ(s.power_save_state,3);
    EXPECT_EQ(s.spoof_detection_state,2);EXPECT_EQ(s.carrier_solution,2);
    EXPECT_EQ(s.gps_fix,4);EXPECT_EQ(s.time_to_first_fix_ms,4567u);
    EXPECT_EQ(s.milliseconds_since_startup,7654321u);EXPECT_FALSE(s.measurement_time.resolved());
    f.payload.resize(17);EXPECT_THROW(static_cast<void>(decode_nav_status(f,"r","s")),std::invalid_argument);
}
/**
 * @brief Check duplicate nonzero types including unknown IDs; zero placeholders remain legal.
 */
TEST(Esf, DuplicateMeasTypes) {
    auto f=frame(0x10,2,16);
    for(const auto type:{5,63,0}) {
        put(f,8,word(static_cast<std::uint8_t>(type),1));
        put(f,12,word(static_cast<std::uint8_t>(type),2));
        for(const auto count:{0,2}) {
            put(f,4,static_cast<unsigned>(count)<<11,2);
            if(type==0) EXPECT_EQ(std::get<EsfMeas>(decode_esf(f,"r","s").payload).measurements.size(),2u);
            else EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
        }
    }
    // RAW can carry repeated types with independent native tags.
    f=frame(0x10,3,20);put(f,4,word(5,1));put(f,8,100);put(f,12,word(5,2));put(f,16,101);
    EXPECT_EQ(std::get<EsfRaw>(decode_esf(f,"r","s").payload).measurements.size(),2u);
}

/**
 * @brief Distinguish supported, unknown, placeholder and unsupported message/type pairs.
 */
TEST(Esf, TypeCompatibility) {
    for(const auto type:{0,5,8,9,10,11,12,13,14,16,17,18,63}) {
        auto f=frame(0x10,2,12);put(f,8,word(static_cast<std::uint8_t>(type),1024));
        const auto m=std::get<EsfMeas>(decode_esf(f,"r","s").payload).measurements.front();
        f=frame(0x10,3,12);put(f,4,word(static_cast<std::uint8_t>(type),1024));
        const auto s=std::get<EsfRaw>(decode_esf(f,"r","s").payload).measurements.front().measurement;
        EXPECT_EQ(m.data_type,type);EXPECT_EQ(s.raw_word,m.raw_word);
        EXPECT_EQ(m.sensor_type,s.sensor_type);
        if(type==0) {
            EXPECT_EQ(m.compatibility,EsfTypeCompatibility::NoData);EXPECT_FALSE(m.value);
            EXPECT_EQ(s.compatibility,EsfTypeCompatibility::NoData);EXPECT_FALSE(s.value);
        } else if(type==63) {
            EXPECT_EQ(m.sensor_type,EsfSensorType::Unknown);
            EXPECT_EQ(s.compatibility,EsfTypeCompatibility::UnknownType);EXPECT_FALSE(s.value);
        } else {
            EXPECT_EQ(m.compatibility,EsfTypeCompatibility::Supported);EXPECT_TRUE(m.value);
            if(type>=8 && type<=11) {
                EXPECT_EQ(s.compatibility,EsfTypeCompatibility::UnsupportedInMessage);EXPECT_FALSE(s.value);
            } else {
                EXPECT_EQ(s.compatibility,EsfTypeCompatibility::Supported);EXPECT_EQ(s.value,m.value);
            }
        }
    }
    EXPECT_EQ(static_cast<unsigned>(EsfSensorType::GyroscopeX),14u);
    EXPECT_EQ(static_cast<unsigned>(EsfSensorType::GyroscopeY),13u);
    EXPECT_EQ(static_cast<unsigned>(EsfSensorType::GyroscopeZ),5u);
}

/**
 * @brief Keep receiver-local calibrated and provider-native sensor clocks separate.
 */
TEST(Esf, NativeClockIdentity) {
    auto f=frame(0x10,2,16);put(f,0,0xffffffffu);put(f,4,8|(1u<<11),2);
    put(f,6,7,2);put(f,8,word(5,1));put(f,12,123);
    const auto a=std::get<EsfMeas>(decode_esf(f,"r","s").payload);
    EXPECT_EQ(a.sensor_time.native_tick,4294967295LL);
    EXPECT_EQ(a.sensor_time.clock_domain,"r:esf_meas_provider:7");
    EXPECT_EQ(a.calibrated_receiver_time.native_tick,123);
    EXPECT_EQ(a.calibrated_receiver_time.clock_domain,"r:esf_receiver_local_ms");
    EXPECT_FALSE(a.sensor_time.resolved());EXPECT_FALSE(a.calibrated_receiver_time.resolved());
    EXPECT_FALSE(a.sensor_time.uncertainty_s);
    put(f,6,8,2);
    const auto b=std::get<EsfMeas>(decode_esf(f,"r","s").payload);
    EXPECT_NE(a.sensor_time.clock_domain,b.sensor_time.clock_domain);
    EXPECT_EQ(a.calibrated_receiver_time.clock_domain,b.calibrated_receiver_time.clock_domain);
    f.payload.resize(12);put(f,4,1u<<11,2);
    EXPECT_FALSE(std::get<EsfMeas>(decode_esf(f,"r","s").payload).calibrated_receiver_time.native_tick);
    f=frame(0x10,3,20);put(f,4,word(14,2));put(f,8,0xffffffffu);put(f,12,word(16,3));put(f,16,0);
    const auto raw=std::get<EsfRaw>(decode_esf(f,"r","s").payload);
    ASSERT_EQ(raw.measurements.size(),2u);
    EXPECT_EQ(raw.measurements[0].sensor_time.native_tick,4294967295LL);
    EXPECT_EQ(raw.measurements[1].sensor_time.native_tick,0);
    EXPECT_EQ(raw.measurements[0].sensor_time.clock_domain,"r:esf_raw_sensor");
    EXPECT_NE(raw.measurements[0].sensor_time.clock_domain,a.sensor_time.clock_domain);
    EXPECT_FALSE(raw.measurements[0].sensor_time.resolved());
}

/**
 * @brief Check fixed-angle usability, status/errors, protocol range endpoints and default safety.
 */
TEST(Esf, AlignmentRangeAndStatus) {
    auto f=frame(0x10,0x14,16);f.payload[4]=1;
    put(f,8,36000);put(f,12,-9000,2);put(f,14,18000,2);
    auto decode=[&]() {return std::get<EsfAlg>(decode_esf(f,"r","s").payload);};
    EXPECT_TRUE(decode().angles_in_range());EXPECT_TRUE(decode().usable_alignment_angles());
    EXPECT_FALSE(decode().automatic_alignment_running);
    for(unsigned state=0;state<8;++state) {
        f.payload[5]=static_cast<std::uint8_t>(state<<1);
        EXPECT_EQ(decode().usable_alignment_angles(),state==0 || state==3 || state==4);
    }
    f.payload[5]=0;
    for(auto error:{1,2,4}) {f.payload[6]=static_cast<std::uint8_t>(error);EXPECT_FALSE(decode().usable_alignment_angles());}
    f.payload[6]=0;put(f,8,36001);EXPECT_FALSE(decode().angles_in_range());
    put(f,8,0);put(f,12,9001,2);EXPECT_FALSE(decode().angles_in_range());
    put(f,12,9000,2);put(f,14,-18001,2);EXPECT_FALSE(decode().angles_in_range());
    put(f,14,-18000,2);EXPECT_TRUE(decode().angles_in_range());
    EsfAlg empty;EXPECT_FALSE(empty.usable_alignment_angles());
    empty.yaw_rad=std::numeric_limits<double>::quiet_NaN();EXPECT_FALSE(empty.angles_in_range());
}

/**
 * @brief Verify structural empty RAW and zero/max ESF-STATUS sensor counts.
 */
TEST(Esf, VariableLengthBoundaries) {
    auto f=frame(0x10,3,4);
    EXPECT_TRUE(std::get<EsfRaw>(decode_esf(f,"r","s").payload).measurements.empty());
    for(unsigned count:{0u,255u}) {
        f=frame(0x10,0x10,16+4*count);f.payload[4]=2;f.payload[15]=static_cast<std::uint8_t>(count);
        EXPECT_EQ(std::get<EsfStatus>(decode_esf(f,"r","s").payload).sensors.size(),count);
        f.payload.push_back(0);EXPECT_THROW(static_cast<void>(decode_esf(f,"r","s")),std::invalid_argument);
    }
}

/**
 * @brief Serialize one synthetic UBX wire frame with independent checksum.
 * @param f Frame.
 * @return Complete binary message.
 */
std::string wire(const UbxFrame& f) {
    std::string out;
    out.push_back(static_cast<char>(0xb5));out.push_back(static_cast<char>(0x62));
    out.push_back(static_cast<char>(f.id.message_class));out.push_back(static_cast<char>(f.id.message_id));
    out.push_back(static_cast<char>(f.payload.size()&255));out.push_back(static_cast<char>((f.payload.size()>>8)&255));
    for(auto b:f.payload) out.push_back(static_cast<char>(b));
    unsigned a=0,b=0;
    for(std::size_t i=2;i<out.size();++i) {a=(a+static_cast<unsigned char>(out[i]))&255;b=(b+a)&255;}
    out.push_back(static_cast<char>(a));out.push_back(static_cast<char>(b));return out;
}

/**
 * @brief Integrate the reader and all message decoders on a mixed binary log.
 */
TEST(Esf, MixedWireLog) {
    std::vector<UbxFrame> frames;
    auto f=frame(2,0x15,16);f.payload[13]=1;put(f,8,2400,2);frames.push_back(f);
    f=frame(0x10,3,12);put(f,4,word(14,4096));put(f,8,55);frames.push_back(f);
    f=frame(0x10,2,12);put(f,8,word(16,1024));frames.push_back(f);
    f=frame(1,7,92);put(f,0,123);frames.push_back(f);
    f=frame(0x10,0x15,36);f.payload[0]=1;put(f,8,123);frames.push_back(f);
    f=frame(1,5,32);put(f,0,123);frames.push_back(f);
    f=frame(1,3,16);put(f,0,123);frames.push_back(f);
    f=frame(0x10,0x10,16);f.payload[4]=2;put(f,0,123);frames.push_back(f);
    f=frame(0x10,0x14,16);f.payload[4]=1;put(f,0,123);frames.push_back(f);
    frames.push_back(frame(0x10,0x13,0));
    f=frame(0x29,7,92);put(f,0,123);frames.push_back(f);
    std::string bytes;std::vector<std::size_t> offsets;
    for(const auto& x:frames) {offsets.push_back(bytes.size());bytes+=wire(x);}
    std::istringstream input(bytes);UbxReader reader(input);
    for(std::size_t i=0;i<frames.size();++i) {
        const auto x=reader.next();ASSERT_TRUE(x);EXPECT_EQ(x->byte_offset,offsets[i]);
        EXPECT_EQ(x->id.message_class,frames[i].id.message_class);EXPECT_EQ(x->id.message_id,frames[i].id.message_id);
        EXPECT_EQ(x->payload,frames[i].payload);
        if(is_rawx(*x)) EXPECT_EQ(decode_rawx(*x,"r","s").epoch.source.byte_offset,offsets[i]);
        else if(is_esf(*x)) {
            const auto e=decode_esf(*x,"r","s");EXPECT_EQ(e.source.byte_offset,offsets[i]);
            if(const auto* ins=std::get_if<EsfIns>(&e.payload)) {
                EXPECT_EQ(ins->navigation_group,NavigationGroup::PrimaryPriority);
                EXPECT_EQ(ins->measurement_time.clock_domain,"r:navigation_itow_ms");
            }
        } else if(is_nav_pvt(*x)) {
            const auto p=decode_nav_pvt(*x,"r","s");EXPECT_EQ(p.source.byte_offset,offsets[i]);
            EXPECT_EQ(p.measurement_time.clock_domain,"r:navigation_itow_ms");
            EXPECT_EQ(p.navigation_group,x->id.message_class==1?NavigationGroup::PrimaryPriority:NavigationGroup::Secondary);
        } else if(is_nav_att(*x)) {
            const auto a=decode_nav_att(*x,"r","s");EXPECT_EQ(a.source.byte_offset,offsets[i]);
            EXPECT_EQ(a.navigation_group,NavigationGroup::PrimaryPriority);
        } else if(is_nav_status(*x)) {
            const auto s=decode_nav_status(*x,"r","s");EXPECT_EQ(s.source.byte_offset,offsets[i]);
            EXPECT_EQ(s.navigation_group,NavigationGroup::PrimaryNonPriority);
        } else FAIL()<<"Unrecognized message";
    }
    EXPECT_FALSE(reader.next());EXPECT_EQ(reader.stats().valid_frames,frames.size());
    EXPECT_EQ(reader.stats().checksum_failures,0u);
}

}
}
