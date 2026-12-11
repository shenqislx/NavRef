#include "navref/io/ubx_esf.hpp"
#include "navref/io/ubx_payload.hpp"

#include <bitset>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace navref::io {
namespace {
constexpr double kDegToRad=0.017453292519943295769;

/** @brief Preserve a sensor-native tick and domain without scale or time alignment.
 * @param tick Original tick. @param domain Native source identity. @return Unresolved time. */
MeasurementTime sensor_time(std::uint32_t tick,std::string domain) {
    MeasurementTime t;t.native_tick=tick;t.clock_domain=std::move(domain);return t;
}

/** @brief Normalize known F9K sensor type codes. @param type Raw ID. @return Named type. */
EsfSensorType sensor_type(std::uint8_t type) {
    switch(static_cast<EsfSensorType>(type)) {
    case EsfSensorType::None:case EsfSensorType::GyroscopeZ:case EsfSensorType::WheelTickLeft:
    case EsfSensorType::WheelTickRight:case EsfSensorType::SpeedTick:case EsfSensorType::Speed:
    case EsfSensorType::Temperature:case EsfSensorType::GyroscopeY:case EsfSensorType::GyroscopeX:
    case EsfSensorType::AccelerometerX:case EsfSensorType::AccelerometerY:case EsfSensorType::AccelerometerZ:
        return static_cast<EsfSensorType>(type);
    default:return EsfSensorType::Unknown;
    }
}

/** @brief Sign-extend 24 bits without implementation-defined signed conversion.
 * @param value Original 24-bit field. @return Signed integer. */
std::int32_t signed24(std::uint32_t value) {
    const auto v=static_cast<std::int32_t>(value&0xffffffu);
    return (v&0x800000)?v-0x1000000:v;
}

/** @brief Decode sensor words according to F9K integration manual sensor table.
 * @param word Original word. @param raw True for RAW 8-bit type; MEAS uses 6 bits.
 * @return Physical value when recognized and full raw field regardless. */
EsfSensorWord sensor_word(std::uint32_t word,bool raw) {
    EsfSensorWord s;s.raw_word=word;s.data_field=word&0xffffffu;
    s.data_type=static_cast<std::uint8_t>((word>>24)&(raw?0xffu:0x3fu));
    s.sensor_type=sensor_type(s.data_type);
    if(s.sensor_type==EsfSensorType::None) return s;
    if(s.sensor_type==EsfSensorType::Unknown) {
        s.compatibility=EsfTypeCompatibility::UnknownType;return s;
    }
    const bool odometer=s.sensor_type==EsfSensorType::Speed ||
        s.sensor_type==EsfSensorType::WheelTickLeft || s.sensor_type==EsfSensorType::WheelTickRight ||
        s.sensor_type==EsfSensorType::SpeedTick;
    if(raw && odometer) {
        s.compatibility=EsfTypeCompatibility::UnsupportedInMessage;return s;
    }
    s.compatibility=EsfTypeCompatibility::Supported;
    const auto value=signed24(s.data_field);
    switch(s.sensor_type) {
    case EsfSensorType::GyroscopeZ:case EsfSensorType::GyroscopeY:case EsfSensorType::GyroscopeX:
        s.unit=EsfSensorUnit::AngularRateRadps;s.value=value*kDegToRad/4096.0;break;
    case EsfSensorType::AccelerometerX:case EsfSensorType::AccelerometerY:case EsfSensorType::AccelerometerZ:
        s.unit=EsfSensorUnit::SpecificForceMps2;s.value=value/1024.0;break;
    case EsfSensorType::Temperature:s.unit=EsfSensorUnit::Celsius;s.value=value*0.01;break;
    case EsfSensorType::Speed:s.unit=EsfSensorUnit::SpeedMps;s.value=value*0.001;break;
    case EsfSensorType::WheelTickLeft:case EsfSensorType::WheelTickRight:case EsfSensorType::SpeedTick:
        s.unit=EsfSensorUnit::WheelTicks;s.value=s.data_field&0x7fffffu;
        s.backwards=(s.data_field&0x800000u)!=0;break;
    default:break;
    }
    return s;
}

/** @brief Decode variable MEAS layout including optional calibration tag.
 * @param p Checked payload. @param id Receiver. @return Sensor measurements with original provider/time metadata. */
EsfMeas meas(const UbxPayloadView& p,const std::string& id) {
    if(p.size()<8 || (p.size()-8)%4) throw std::invalid_argument("Invalid ESF-MEAS length");
    EsfMeas m;m.time_tag=p.u4(0);m.flags=p.u2(4);m.provider_id=p.u2(6);
    m.time_mark_sent=m.flags&3;m.falling_edge=(m.flags&4)!=0;
    const bool calibrated=(m.flags&8)!=0;
    m.reported_count=static_cast<std::uint8_t>((m.flags>>11)&31);
    const auto words=(p.size()-8)/4;
    if(calibrated && words==0) throw std::invalid_argument("Missing ESF-MEAS calibration tag");
    const auto count=words-(calibrated?1u:0u);
    // numMeas is optional; zero permits deriving the count from length.
    if(count>31 || (m.reported_count!=0 && m.reported_count!=count))
        throw std::invalid_argument("ESF-MEAS count mismatch");
    m.sensor_time=sensor_time(m.time_tag,id+":esf_meas_provider:"+std::to_string(m.provider_id));
    std::bitset<64> seen;
    for(std::size_t i=0;i<count;++i) {
        auto s=sensor_word(p.u4(8+4*i),false);
        if(s.data_type!=0) {
            if(seen.test(s.data_type)) throw std::invalid_argument("Duplicate ESF-MEAS sensor type");
            seen.set(s.data_type);
        }
        m.measurements.push_back(std::move(s));
    }
    // Compatibility parsing only: LAP 1.50 requires calibTtagValid zero on transmission.
    if(calibrated) {
        m.calibrated_time_tag_ms=p.u4(8+4*count);
        m.calibrated_receiver_time=sensor_time(*m.calibrated_time_tag_ms,id+":esf_receiver_local_ms");
    }
    return m;
}

/** @brief Decode per-record native sensor tags. @param p Checked payload. @param id Receiver. @return Raw samples. */
EsfRaw raw(const UbxPayloadView& p,const std::string& id) {
    if(p.size()<4 || (p.size()-4)%8) throw std::invalid_argument("Invalid ESF-RAW length");
    EsfRaw r;
    for(std::size_t i=4;i<p.size();i+=8) {
        const auto tick=p.u4(i+4);
        r.measurements.push_back({sensor_word(p.u4(i),true),tick,sensor_time(tick,id+":esf_raw_sensor")});
    }
    return r;
}

/** @brief Decode mounting alignment version 1. @param p Payload. @param id Receiver. @return Alignment. */
EsfAlg alg(const UbxPayloadView& p,const std::string& id) {
    if(p.size()!=16 || p.u1(4)!=1) throw std::invalid_argument("Invalid ESF-ALG length/version");
    EsfAlg a;a.itow_ms=p.u4(0);a.measurement_time=navigation_itow(a.itow_ms,id);
    a.navigation_group=NavigationGroup::PrimaryNonPriority;
    a.version=p.u1(4);a.flags=p.u1(5);a.error=p.u1(6);
    a.automatic_alignment_running=(a.flags&1)!=0;a.alignment_status=(a.flags>>1)&7;
    a.tilt_error=(a.error&1)!=0;a.yaw_error=(a.error&2)!=0;a.angle_error=(a.error&4)!=0;
    a.yaw_rad=p.u4(8)*0.01*kDegToRad;a.pitch_rad=p.i2(12)*0.01*kDegToRad;
    a.roll_rad=p.i2(14)*0.01*kDegToRad;
    return a;
}

/** @brief Decode compensated vehicle dynamics v1. @param p Payload. @param id Receiver.
 * @return Six independently flagged rate/acceleration values. */
EsfIns ins(const UbxPayloadView& p,const std::string& id) {
    if(p.size()!=36 || p.u1(0)!=1) throw std::invalid_argument("Invalid ESF-INS length/version");
    EsfIns s;s.bitfield=p.u4(0);s.version=p.u1(0);s.itow_ms=p.u4(8);
    s.measurement_time=navigation_itow(s.itow_ms,id);
    s.navigation_group=NavigationGroup::PrimaryPriority;
    for(std::size_t i=0;i<3;++i) {
        s.angular_rate_radps[i]={p.i4(12+4*i)*0.001*kDegToRad,
            (s.bitfield&(1u<<(8+i)))?MeasurementStatus::Valid:MeasurementStatus::Invalid,std::nullopt};
        s.gravity_free_acceleration_mps2[i]={p.i4(24+4*i)*0.01,
            (s.bitfield&(1u<<(11+i)))?MeasurementStatus::Valid:MeasurementStatus::Invalid,std::nullopt};
    }
    return s;
}

/** @brief Decode fusion status v2 and all sensor records. @param p Payload. @param id Receiver.
 * @return Native mode, initialization, calibration, timing and fault status. */
EsfStatus status(const UbxPayloadView& p,const std::string& id) {
    if(p.size()<16 || p.u1(4)!=2 || p.size()!=16u+4u*p.u1(15))
        throw std::invalid_argument("Invalid ESF-STATUS length/version/count");
    EsfStatus s;s.itow_ms=p.u4(0);s.measurement_time=navigation_itow(s.itow_ms,id);
    s.navigation_group=NavigationGroup::PrimaryNonPriority;
    s.version=p.u1(4);s.init_status1=p.u1(5);s.init_status2=p.u1(6);s.fusion_mode=p.u1(12);
    s.wheel_tick_init=s.init_status1&3;s.mount_alignment_init=(s.init_status1>>2)&7;
    s.ins_init=(s.init_status1>>5)&3;s.imu_init=s.init_status2&3;
    for(std::size_t i=16;i<p.size();i+=4) {
        EsfSensorStatus x;x.status1=p.u1(i);x.status2=p.u1(i+1);
        x.frequency_hz=p.u1(i+2);x.faults=p.u1(i+3);
        x.data_type=x.status1&63;x.sensor_type=sensor_type(x.data_type);x.used=(x.status1&64)!=0;x.ready=(x.status1&128)!=0;
        x.calibration_status=x.status2&3;x.time_status=(x.status2>>2)&3;
        x.bad_measurement=(x.faults&1)!=0;x.bad_time_tag=(x.faults&2)!=0;
        x.missing_measurement=(x.faults&4)!=0;x.noisy_measurement=(x.faults&8)!=0;
        s.sensors.push_back(x);
    }
    return s;
}

}

/** @brief Validate finite installation angles in protocol ranges. @return Range validity. */
bool EsfAlg::angles_in_range() const noexcept {
    return std::isfinite(yaw_rad) && std::isfinite(pitch_rad) && std::isfinite(roll_rad) &&
        yaw_rad>=0 && yaw_rad<=360*kDegToRad && std::abs(pitch_rad)<=90*kDegToRad &&
        std::abs(roll_rad)<=180*kDegToRad;
}

/** @brief Gate alignment status and reported errors, not calibration integrity. @return Candidate validity. */
bool EsfAlg::usable_alignment_angles() const noexcept {
    return version==1 && angles_in_range() && !tilt_error && !yaw_error && !angle_error &&
        (alignment_status==0 || alignment_status==3 || alignment_status==4);
}

/** @brief Match supported ESF message IDs. @param frame Frame. @return Match. */
bool is_esf(const UbxFrame& frame) noexcept {
    if(frame.id.message_class!=0x10) return false;
    switch(frame.id.message_id) {
    case 0x02:case 0x03:case 0x10:case 0x13:case 0x14:case 0x15:return true;
    default:return false;
    }
}

/** @brief Decode a supported ESF message. @param frame Validated frame.
 * @param receiver_id Receiver identity. @param source_id Log identity. @return Typed record. */
EsfResult decode_esf(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_esf(frame) || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Unsupported ESF message or empty source identity");
    const UbxPayloadView p(frame.payload);
    EsfResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.message_id=frame.id;
    switch(frame.id.message_id) {
    case 0x02:r.payload=meas(p,receiver_id);break;
    case 0x03:r.payload=raw(p,receiver_id);break;
    case 0x10:r.payload=status(p,receiver_id);break;
    case 0x13:
        if(p.size()!=0) throw std::invalid_argument("Invalid ESF-RESETALG length");
        r.payload=EsfResetAlg{};break;
    case 0x14:r.payload=alg(p,receiver_id);break;
    case 0x15:r.payload=ins(p,receiver_id);break;
    default:throw std::invalid_argument("Unknown ESF ID");
    }
    return r;
}

}
