#include "navref/io/ubx_nav_pvt.hpp"
#include "navref/io/ubx_payload.hpp"
#include "navref/math/atlas.hpp"

#include <cmath>
#include <stdexcept>

namespace navref::io {
namespace {
constexpr std::size_t kPayloadBytes=92;
constexpr std::uint32_t kMillisecondsPerGpsWeek=604800000u;
constexpr double kDegToRad=0.017453292519943295769;

/** @brief Map documented fix types without losing unknown native values.
 * @param value Native code. @return Recognized type or Unknown. */
NavPvtFixType fix_type(std::uint8_t value) {
    return value<=5?static_cast<NavPvtFixType>(value):NavPvtFixType::Unknown;
}

}

/** @brief Identify either documented PVT navigation stream. @param frame UBX frame. @return Match. */
bool is_nav_pvt(const UbxFrame& frame) noexcept {
    return (frame.id.message_class==0x01 || frame.id.message_class==0x29) &&
        frame.id.message_id==0x07;
}

/** @brief Check Gregorian date and protocol time ranges. @return Structural validity. */
bool NavPvtUtc::calendar_fields_valid() const noexcept {
    if(year==0 || month<1 || month>12 || day<1 || hour>23 || minute>59 ||
        second>60 || nano < -1000000000 || nano>1000000000) return false;
    constexpr unsigned days_per_month[]={31,28,31,30,31,30,31,31,30,31,30,31};
    const bool leap=(year%4==0 && (year%100!=0 || year%400==0));
    return day<=days_per_month[month-1]+(month==2 && leap?1u:0u);
}

/** @brief Check receiver flags and calendar structure. @return Calendar-use eligibility. */
bool NavPvtUtc::usable_calendar() const noexcept {
    return valid_date && valid_time && fully_resolved && calendar_fields_valid();
}

/** @brief Gate only 3D position candidates. @return Receiver flag and plausible LLH. */
bool NavPvtResult::usable_3d_position() const noexcept {
    const bool three_d=fix_type==NavPvtFixType::Fix3D ||
        fix_type==NavPvtFixType::GnssDeadReckoning || fix_type==NavPvtFixType::DeadReckoning;
    return fix_ok && three_d && !invalid_llh &&
        std::isfinite(longitude_deg) && std::abs(longitude_deg)<=180.0 &&
        std::isfinite(latitude_deg) && std::abs(latitude_deg)<=90.0 &&
        std::isfinite(ellipsoidal_height_m);
}

/** @brief Decode F9 LAP 1.50 sections 3.15.14 and 3.16.9. @param frame Validated UBX frame.
 * @param receiver_id Receiver identity. @param source_id Log identity. @return Decoded PVT. */
NavPvtResult decode_nav_pvt(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id) {
    if(!is_nav_pvt(frame) || frame.payload.size()!=kPayloadBytes ||
       receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("PVT requires message 01/07 or 29/07, 92 bytes and nonempty source identities");
    const UbxPayloadView p(frame.payload);
    NavPvtResult out{};
    out.receiver_id=receiver_id;out.source={source_id,frame.byte_offset,std::nullopt};
    out.navigation_source=frame.id.message_class==0x01?NavPvtSource::Primary:NavPvtSource::Secondary;
    out.itow_ms=p.u4(0);
    out.measurement_time.clock_domain=receiver_id+
        (out.navigation_source==NavPvtSource::Primary?":nav_pvt_itow_ms":":nav2_pvt_itow_ms");
    if(out.itow_ms<kMillisecondsPerGpsWeek) out.measurement_time.native_tick=out.itow_ms;
    out.valid=p.u1(11);out.flags=p.u1(21);out.flags2=p.u1(22);out.flags3=p.u2(78);
    out.last_correction_age_code=static_cast<std::uint8_t>((out.flags3>>1)&0x0fu);
    out.utc={p.u2(4),p.u1(6),p.u1(7),p.u1(8),p.u1(9),p.u1(10),p.i4(16),p.u4(12),
        (out.valid&1)!=0,(out.valid&2)!=0,(out.valid&4)!=0};
    out.native_fix_type=p.u1(20);out.fix_type=fix_type(out.native_fix_type);
    out.num_sv=p.u1(23);
    out.carrier_solution=static_cast<NavPvtCarrierSolution>((out.flags>>6)&3);
    out.fix_ok=(out.flags&1)!=0;out.differential_solution=(out.flags&2)!=0;
    out.vehicle_heading_valid=(out.flags&32)!=0;out.invalid_llh=(out.flags3&1)!=0;
    out.magnetic_declination_valid=(out.valid&8)!=0;
    out.longitude_deg=p.i4(24)*1e-7;out.latitude_deg=p.i4(28)*1e-7;
    out.ellipsoidal_height_m=p.i4(32)*1e-3;out.msl_height_m=p.i4(36)*1e-3;
    out.horizontal_accuracy_m=p.u4(40)*1e-3;out.vertical_accuracy_m=p.u4(44)*1e-3;
    out.velocity_ned_mps=Eigen::Vector3d(p.i4(48),p.i4(52),p.i4(56))*1e-3;
    out.ground_speed_mps=p.i4(60)*1e-3;out.motion_heading_deg=p.i4(64)*1e-5;
    out.speed_accuracy_mps=p.u4(68)*1e-3;out.heading_accuracy_deg=p.u4(72)*1e-5;
    out.pdop=p.u2(76)*1e-2;out.vehicle_heading_deg=p.i4(84)*1e-5;
    out.magnetic_declination_deg=p.i2(88)*1e-2;out.magnetic_accuracy_deg=p.u2(90)*1e-2;
    return out;
}

/** @brief Convert WGS84 LLH and NED velocity to ECEF. @param pvt Decoded PVT.
 * @return Physical coordinates if usable; no time or reference-point inference. */
std::optional<NavPvtEcef> nav_pvt_wgs84_ecef(const NavPvtResult& pvt) {
    if(!pvt.usable_3d_position() || !pvt.velocity_ned_mps.allFinite()) return std::nullopt;
    const atlas::GeodeticPosition llh{pvt.latitude_deg*kDegToRad,pvt.longitude_deg*kDegToRad,
        pvt.ellipsoidal_height_m};
    const NavPvtEcef out{atlas::geodetic_to_ecef(llh),
        atlas::rotation_ecef_to_ned(llh).transpose()*pvt.velocity_ned_mps};
    if(!out.position_ecef_m.allFinite() || !out.velocity_ecef_mps.allFinite()) return std::nullopt;
    return out;
}

}
