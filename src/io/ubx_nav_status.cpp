#include "navref/io/ubx_nav_status.hpp"
#include "navref/io/ubx_payload.hpp"

#include <stdexcept>

namespace navref::io {
namespace {
constexpr double kAngleScale=1e-5*0.017453292519943295769;

/** @brief Retain native navigation time without assigning a GPS week.
 * @param itow Native tick. @param receiver Receiver identity. @return Unresolved time. */
MeasurementTime native_time(std::uint32_t itow,const std::string& receiver) {
    MeasurementTime t;t.clock_domain=receiver+":nav_pvt_itow_ms";
    if(itow<604800000u) t.native_tick=itow;
    return t;
}
}

/** @brief Identify NAV-ATT. @param frame Frame. @return Match. */
bool is_nav_att(const UbxFrame& frame) noexcept {
    return frame.id.message_class==1 && frame.id.message_id==5;
}

/** @brief Decode NAV-ATT v0, with independent angle availability.
 * @param frame Validated frame. @param receiver_id Receiver. @param source_id Source. @return Attitude. */
NavAttResult decode_nav_att(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_att(frame) || frame.payload.size()!=32 || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Invalid NAV-ATT input");
    const UbxPayloadView p(frame.payload);
    if(p.u1(4)!=0) throw std::invalid_argument("Unsupported NAV-ATT version");
    NavAttResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.itow_ms=p.u4(0);r.measurement_time=native_time(r.itow_ms,receiver_id);r.version=p.u1(4);
    for(std::size_t i=0;i<3;++i) {
        const auto acc=p.u4(20+4*i);
        r.attitude_rad[i]={p.i4(8+4*i)*kAngleScale,
            acc?MeasurementStatus::Valid:MeasurementStatus::Invalid,
            acc?std::optional<double>(acc*kAngleScale):std::nullopt};
    }
    return r;
}

/** @brief Identify NAV-STATUS. @param frame Frame. @return Match. */
bool is_nav_status(const UbxFrame& frame) noexcept {
    return frame.id.message_class==1 && frame.id.message_id==3;
}

/** @brief Decode NAV-STATUS. @param frame Validated frame. @param receiver_id Receiver.
 * @param source_id Source. @return Native navigation status. */
NavStatusResult decode_nav_status(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_status(frame) || frame.payload.size()!=16 || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Invalid NAV-STATUS input");
    const UbxPayloadView p(frame.payload);
    NavStatusResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.itow_ms=p.u4(0);r.measurement_time=native_time(r.itow_ms,receiver_id);
    r.gps_fix=p.u1(4);r.flags=p.u1(5);r.fix_status=p.u1(6);r.flags2=p.u1(7);
    r.fix_ok=(r.flags&1)!=0;r.differential_solution=(r.flags&2)!=0;
    r.week_set=(r.flags&4)!=0;r.tow_set=(r.flags&8)!=0;
    r.differential_corrections_available=(r.fix_status&1)!=0;r.carrier_solution_valid=(r.fix_status&2)!=0;
    r.map_matching=(r.fix_status>>6)&3;r.power_save_state=r.flags2&3;
    r.spoof_detection_state=(r.flags2>>3)&3;r.carrier_solution=(r.flags2>>6)&3;
    r.time_to_first_fix_ms=p.u4(8);r.milliseconds_since_startup=p.u4(12);
    return r;
}

}
