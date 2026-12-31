#include "navref/io/ubx_protocol.hpp"
#include "navref/io/ubx_payload.hpp"
#include "navref/math/atlas.hpp"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace navref::io {
namespace {
constexpr double kDegToRad=0.017453292519943295769;
}

// RXM-RAWX

namespace {

constexpr std::size_t kHeaderBytes = 16;
constexpr std::size_t kRecordBytes = 32;

struct SignalMapping {
    std::uint8_t gnss_id;
    std::uint8_t signal_id;
    SignalId signal;
};

constexpr SignalMapping kSignalMappings[] = {
    {0, 0, SignalId::GpsL1Ca}, {0, 3, SignalId::GpsL2Cl},
    {0, 4, SignalId::GpsL2Cm}, {0, 6, SignalId::GpsL5I}, {0, 7, SignalId::GpsL5Q},
    {2, 0, SignalId::GalileoE1C}, {2, 1, SignalId::GalileoE1B},
    {2, 3, SignalId::GalileoE5aI}, {2, 4, SignalId::GalileoE5aQ},
    {2, 5, SignalId::GalileoE5bI}, {2, 6, SignalId::GalileoE5bQ},
    {3, 0, SignalId::BeidouB1I}, {3, 1, SignalId::BeidouB1I},
    {3, 4, SignalId::BeidouB3I}, {3, 10, SignalId::BeidouB3I},
    {3, 5, SignalId::BeidouB1CPilot}, {3, 6, SignalId::BeidouB1CData},
    {3, 7, SignalId::BeidouB2aPilot}, {3, 8, SignalId::BeidouB2aData},
    {5, 0, SignalId::QzssL1Ca}, {5, 8, SignalId::QzssL5I}, {5, 9, SignalId::QzssL5Q},
    {6, 0, SignalId::GlonassG1Ca}, {6, 2, SignalId::GlonassG2Ca}
};

/**
 * @brief Normalize a UBX constellation and satellite number.
 * @param gnss_id UBX constellation identifier.
 * @param sv_id UBX constellation-local satellite identifier.
 * @return Satellite identity; number zero indicates an unknown or out-of-range satellite.
 * @see u-blox F9 LAP 1.50 Interface Description, Table 2.
 */
SatelliteId satellite_from_ubx(std::uint8_t gnss_id, std::uint8_t sv_id) {
    Constellation system = Constellation::Unknown;
    unsigned first = 1;
    unsigned last = 0;
    switch (gnss_id) {
        case 0: system = Constellation::Gps; last = 32; break;
        case 1: system = Constellation::Sbas; first = 120; last = 158; break;
        case 2: system = Constellation::Galileo; last = 36; break;
        case 3: system = Constellation::Beidou; last = 63; break;
        case 5: system = Constellation::Qzss; last = 10; break;
        case 6: system = Constellation::Glonass; last = 31; break;
        case 7: system = Constellation::Navic; last = 14; break;
        default: break;
    }
    return {system, static_cast<std::uint16_t>(sv_id >= first && sv_id <= last ? sv_id : 0)};
}

/**
 * @brief Map a UBX constellation/signal pair to the supported signal catalog.
 * @param gnss_id UBX constellation ID.
 * @param signal_id UBX signal ID.
 * @return Catalog signal, or Unknown if unsupported.
 * @see u-blox F9 LAP 1.50 Interface Description, Table 4.
 */
SignalId signal_from_ubx(std::uint8_t gnss_id, std::uint8_t signal_id) {
    for (const auto& mapping : kSignalMappings) {
        if (mapping.gnss_id == gnss_id && mapping.signal_id == signal_id) {
            return mapping.signal;
        }
    }
    return SignalId::Unknown;
}

/**
 * @brief Create a scalar measurement while preserving the decoded value.
 * @param value Raw physical-unit value.
 * @param reported_valid Receiver validity flag, or true where no dedicated flag exists.
 * @param sigma Optional reported standard deviation in the same unit.
 * @return Measurement with independent validity and uncertainty.
 */
ScalarMeasurement measurement(double value, bool reported_valid,
                              std::optional<double> sigma = std::nullopt) {
    return {value, reported_valid && std::isfinite(value) ? MeasurementStatus::Valid :
            MeasurementStatus::Invalid, sigma};
}

/**
 * @brief Form an approximate GPS-aligned receiver epoch without claiming time calibration.
 * @param week Receiver-reported full GPS week.
 * @param tow_s Receiver-local seconds of week.
 * @param receiver_id Receiver identity used to scope the clock domain.
 * @return Approximate time if representable and plausible, otherwise unresolved.
 * @note Week zero is conservatively unresolved for contemporary F9 recordings.
 */
MeasurementTime receiver_time(std::uint16_t week, double tow_s,
                              const std::string& receiver_id) {
    MeasurementTime time;
    time.clock_domain = receiver_id + ":rawx_receiver_time";
    if (week == 0 || !std::isfinite(tow_s) || tow_s < 0.0 || tow_s >= 604800.0) {
        return time;
    }
    const auto tow_ns = static_cast<std::int64_t>(std::llround(
        tow_s * static_cast<double>(kNanosecondsPerSecond)));
    try {
        const auto carry = tow_ns == kNanosecondsPerGpsWeek ? 1 : 0;
        time.gpst = GnssTime::from_week_tow(static_cast<std::int64_t>(week) + carry,
                                          tow_ns % kNanosecondsPerGpsWeek);
        time.quality = SyncQuality::Approximate;
    } catch (const std::overflow_error&) {
        /* A representational overflow leaves the original receiver time unresolved. */
    }
    return time;
}

/**
 * @brief Decode a single RAWX measurement block and retain vendor metadata.
 * @param payload Checked read-only payload view.
 * @param offset Start of the 32-byte block within the payload.
 * @param source Frame source and byte offset.
 * @param metadata Output for original identifiers and tracking/uncertainty codes.
 * @return Common GNSS observation, including unsupported identities for diagnostics.
 */
GnssObservation decode_record(const UbxPayloadView& payload, std::size_t offset,
                              const SourceLocation& source, RawxRecordMetadata& metadata) {
    metadata = {payload.u1(offset + 20), payload.u1(offset + 21), payload.u1(offset + 22),
                payload.u1(offset + 23), payload.u2(offset + 24), payload.u1(offset + 27),
                payload.u1(offset + 28), payload.u1(offset + 29), payload.u1(offset + 30)};
    GnssObservation observation;
    observation.satellite = satellite_from_ubx(metadata.gnss_id, metadata.sv_id);
    observation.signal = signal_from_ubx(metadata.gnss_id, metadata.signal_id);
    observation.native_signal_id = metadata.signal_id;
    if (metadata.gnss_id == 6) {
        observation.frequency_channel = static_cast<int>(metadata.frequency_id) - 7;
    }
    const int pr_std = metadata.pseudorange_std_code & 0x0f;
    const int cp_std = metadata.carrier_phase_std_code & 0x0f;
    const int do_std = metadata.doppler_std_code & 0x0f;
    const auto status = metadata.tracking_status;
    const std::optional<double> phase_sigma =
        cp_std == 15 ? std::nullopt : std::optional<double>(0.004 * cp_std);
    observation.pseudorange_m = measurement(payload.r8(offset), (status & 1) != 0,
                                             std::ldexp(0.01, pr_std));
    observation.carrier_phase_cycles = measurement(payload.r8(offset + 8), (status & 2) != 0,
                                                   phase_sigma);
    observation.doppler_hz = measurement(payload.r4(offset + 16), true,
                                        std::ldexp(0.002, do_std));
    observation.cn0_dbhz = measurement(payload.u1(offset + 26), true);
    observation.tracking.lock_time_s = metadata.lock_time_ms * 0.001;
    observation.tracking.half_cycle_resolved = (status & 4) != 0;
    observation.tracking.half_cycle_subtracted = (status & 8) != 0;
    observation.source = source;
    return observation;
}

}

/**
 * @brief Identify a UBX-RXM-RAWX message by class and ID.
 * @param frame UBX frame.
 * @return True for class 0x02, ID 0x15.
 */
bool is_rawx(const UbxFrame& frame) noexcept {
    return frame.id.message_class == 0x02 && frame.id.message_id == 0x15;
}

/**
 * @brief Decode a checksum-validated RAWX v1 frame into common observations and raw metadata.
 * @param frame Frame from UbxReader; checksum validation is the caller's responsibility.
 * @param receiver_id Nonempty receiver identity.
 * @param source_id Nonempty source identity.
 * @return Epoch and one metadata record per observation in original order.
 * @throws std::invalid_argument If the message ID, version, size or identifiers are invalid.
 * @note Time is approximate, clock validity is unknown, and no cycle-slip or arc inference
 * is performed. Measurement flags do not imply estimator acceptance.
 * @see u-blox F9 LAP 1.50 Interface Description, Section 3.17.6.
 */
RawxResult decode_rawx(const UbxFrame& frame, const std::string& receiver_id,
                      const std::string& source_id) {
    if (!is_rawx(frame) || receiver_id.empty() || source_id.empty()) {
        throw std::invalid_argument("RAWX requires message 02/15 and nonempty source identities");
    }
    const UbxPayloadView payload(frame.payload);
    if (payload.size() < kHeaderBytes || payload.u1(13) != 1) {
        throw std::invalid_argument("Unsupported or truncated RAWX header");
    }
    const auto count = payload.u1(11);
    if (payload.size() != kHeaderBytes + kRecordBytes * count) {
        throw std::invalid_argument("RAWX payload length does not match numMeas");
    }
    RawxResult result{};
    result.version = payload.u1(13);
    result.leap_seconds = payload.i1(10);
    result.receiver_status = payload.u1(12);
    result.leap_seconds_valid = (result.receiver_status & 1) != 0;
    auto& epoch = result.epoch;
    epoch.receiver_id = receiver_id;
    const auto week = payload.u2(8);
    const auto tow_s = payload.r8(0);
    epoch.native_gps_week = week;
    epoch.native_tow_s = tow_s;
    epoch.measurement_time = receiver_time(week, tow_s, receiver_id);
    epoch.receiver_clock_reset = (result.receiver_status & 2) != 0;
    epoch.source = {source_id, frame.byte_offset, std::nullopt};
    epoch.observations.reserve(count);
    result.records.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        RawxRecordMetadata metadata{};
        auto observation = decode_record(payload, kHeaderBytes + i * kRecordBytes,
                                         epoch.source, metadata);
        epoch.observations.push_back(std::move(observation));
        result.records.push_back(metadata);
    }
    return result;
}

// NAV-PVT / NAV2-PVT

namespace {
constexpr std::size_t kPayloadBytes=92;

/**
 * @brief Map documented fix types without losing unknown native values.
 * @param value Native code.
 * @return Recognized type or Unknown.
 */
NavPvtFixType fix_type(std::uint8_t value) {
    return value<=5?static_cast<NavPvtFixType>(value):NavPvtFixType::Unknown;
}

}

/**
 * @brief Identify either documented PVT navigation stream.
 * @param frame UBX frame.
 * @return Match.
 */
bool is_nav_pvt(const UbxFrame& frame) noexcept {
    return (frame.id.message_class==0x01 || frame.id.message_class==0x29) &&
        frame.id.message_id==0x07;
}

/**
 * @brief Check Gregorian date and protocol time ranges.
 * @return Structural validity.
 */
bool NavPvtUtc::calendar_fields_valid() const noexcept {
    if(year==0 || month<1 || month>12 || day<1 || hour>23 || minute>59 ||
        second>60 || nano < -1000000000 || nano>1000000000) return false;
    constexpr unsigned days_per_month[]={31,28,31,30,31,30,31,31,30,31,30,31};
    const bool leap=(year%4==0 && (year%100!=0 || year%400==0));
    return day<=days_per_month[month-1]+(month==2 && leap?1u:0u);
}

/**
 * @brief Check receiver flags and calendar structure.
 * @return Calendar-use eligibility.
 */
bool NavPvtUtc::usable_calendar() const noexcept {
    return valid_date && valid_time && fully_resolved && calendar_fields_valid();
}

/**
 * @brief Gate only 3D position candidates.
 * @return Receiver flag and plausible LLH.
 */
bool NavPvtResult::usable_3d_position() const noexcept {
    const bool three_d=fix_type==NavPvtFixType::Fix3D ||
        fix_type==NavPvtFixType::GnssDeadReckoning || fix_type==NavPvtFixType::DeadReckoning;
    return fix_ok && three_d && !invalid_llh &&
        std::isfinite(longitude_deg) && std::abs(longitude_deg)<=180.0 &&
        std::isfinite(latitude_deg) && std::abs(latitude_deg)<=90.0 &&
        std::isfinite(ellipsoidal_height_m);
}

/**
 * @brief Decode F9 LAP 1.50 sections 3.15.14 and 3.16.9.
 * @param frame Validated UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Decoded PVT.
 */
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
    out.measurement_time=navigation_itow(out.itow_ms,receiver_id);
    out.navigation_group=out.navigation_source==NavPvtSource::Primary?
        NavigationGroup::PrimaryPriority:NavigationGroup::Secondary;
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

/**
 * @brief Convert WGS84 LLH and NED velocity to ECEF.
 * @param pvt Decoded PVT.
 * @return Physical coordinates if usable; no time or reference-point inference.
 */
std::optional<NavPvtEcef> nav_pvt_wgs84_ecef(const NavPvtResult& pvt) {
    if(!pvt.usable_3d_position() || !pvt.velocity_ned_mps.allFinite()) return std::nullopt;
    const atlas::GeodeticPosition llh{pvt.latitude_deg*kDegToRad,pvt.longitude_deg*kDegToRad,
        pvt.ellipsoidal_height_m};
    const NavPvtEcef out{atlas::geodetic_to_ecef(llh),
        atlas::rotation_ecef_to_ned(llh).transpose()*pvt.velocity_ned_mps};
    if(!out.position_ecef_m.allFinite() || !out.velocity_ecef_mps.allFinite()) return std::nullopt;
    return out;
}

namespace {

/**
 * @brief Write one little-endian unsigned field into a payload.
 * @param payload Destination payload.
 * @param offset Byte offset.
 * @param value Unsigned bits.
 * @param width Field width in bytes.
 */
void put_unsigned(std::vector<std::uint8_t>& payload, std::size_t offset, std::uint64_t value,
                  std::size_t width) {
    for (std::size_t i = 0; i < width; ++i) {
        payload.at(offset + i) = static_cast<std::uint8_t>(value >> (8 * i));
    }
}

/**
 * @brief Quantize a finite scaled integer, rejecting overflow.
 * @param value Physical value.
 * @param lsb Protocol least-significant-bit scale.
 * @param minimum Inclusive lower bound.
 * @param maximum Inclusive upper bound.
 * @return Rounded integer.
 * @throws std::invalid_argument If the value is non-finite or outside the integer range.
 */
std::int64_t quantize(double value, double lsb, std::int64_t minimum, std::int64_t maximum) {
    if (!std::isfinite(value) || !(lsb > 0.0)) {
        throw std::invalid_argument("NAV-PVT field is non-finite");
    }
    const double scaled = std::round(value / lsb);
    if (scaled < static_cast<double>(minimum) || scaled > static_cast<double>(maximum)) {
        throw std::invalid_argument("NAV-PVT field exceeds the protocol integer range");
    }
    return static_cast<std::int64_t>(scaled);
}

}

/**
 * @brief Encode one F9 LAP 92-byte NAV-PVT payload from scaled fields.
 * @param pvt Solution fields to pack.
 * @return Little-endian payload.
 */
std::vector<std::uint8_t> encode_nav_pvt_payload(const NavPvtResult& pvt) {
    std::vector<std::uint8_t> payload(kPayloadBytes, 0);
    put_unsigned(payload, 0, pvt.itow_ms, 4);
    put_unsigned(payload, 4, pvt.utc.year, 2);
    payload[6] = pvt.utc.month;
    payload[7] = pvt.utc.day;
    payload[8] = pvt.utc.hour;
    payload[9] = pvt.utc.minute;
    payload[10] = pvt.utc.second;
    std::uint8_t valid = 0;
    if (pvt.utc.valid_date) {
        valid = static_cast<std::uint8_t>(valid | 0x01);
    }
    if (pvt.utc.valid_time) {
        valid = static_cast<std::uint8_t>(valid | 0x02);
    }
    if (pvt.utc.fully_resolved) {
        valid = static_cast<std::uint8_t>(valid | 0x04);
    }
    if (pvt.magnetic_declination_valid) {
        valid = static_cast<std::uint8_t>(valid | 0x08);
    }
    payload[11] = valid;
    put_unsigned(payload, 12, pvt.utc.accuracy_ns, 4);
    put_unsigned(payload, 16, static_cast<std::uint32_t>(pvt.utc.nano), 4);
    payload[20] = pvt.native_fix_type;
    std::uint8_t flags = 0;
    if (pvt.fix_ok) {
        flags = static_cast<std::uint8_t>(flags | 0x01);
    }
    if (pvt.differential_solution) {
        flags = static_cast<std::uint8_t>(flags | 0x02);
    }
    if (pvt.vehicle_heading_valid) {
        flags = static_cast<std::uint8_t>(flags | 0x20);
    }
    flags = static_cast<std::uint8_t>(
        flags | (static_cast<std::uint8_t>(pvt.carrier_solution) & 0x03) << 6);
    payload[21] = flags;
    payload[22] = pvt.flags2;
    payload[23] = pvt.num_sv;
    put_unsigned(
        payload, 24,
        static_cast<std::uint32_t>(quantize(pvt.longitude_deg, 1e-7, -1800000000, 1800000000)), 4);
    put_unsigned(payload, 28,
                 static_cast<std::uint32_t>(quantize(pvt.latitude_deg, 1e-7, -900000000, 900000000)),
                 4);
    put_unsigned(payload, 32,
                 static_cast<std::uint32_t>(quantize(pvt.ellipsoidal_height_m, 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 36,
                 static_cast<std::uint32_t>(quantize(pvt.msl_height_m, 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 40,
                 static_cast<std::uint32_t>(quantize(pvt.horizontal_accuracy_m, 1e-3, 0,
                                                     std::numeric_limits<std::uint32_t>::max())),
                 4);
    put_unsigned(payload, 44,
                 static_cast<std::uint32_t>(quantize(pvt.vertical_accuracy_m, 1e-3, 0,
                                                     std::numeric_limits<std::uint32_t>::max())),
                 4);
    put_unsigned(payload, 48,
                 static_cast<std::uint32_t>(quantize(pvt.velocity_ned_mps.x(), 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 52,
                 static_cast<std::uint32_t>(quantize(pvt.velocity_ned_mps.y(), 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 56,
                 static_cast<std::uint32_t>(quantize(pvt.velocity_ned_mps.z(), 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 60,
                 static_cast<std::uint32_t>(quantize(pvt.ground_speed_mps, 1e-3,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 64,
                 static_cast<std::uint32_t>(quantize(pvt.motion_heading_deg, 1e-5,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 68,
                 static_cast<std::uint32_t>(quantize(pvt.speed_accuracy_mps, 1e-3, 0,
                                                     std::numeric_limits<std::uint32_t>::max())),
                 4);
    put_unsigned(payload, 72,
                 static_cast<std::uint32_t>(quantize(pvt.heading_accuracy_deg, 1e-5, 0,
                                                     std::numeric_limits<std::uint32_t>::max())),
                 4);
    put_unsigned(payload, 76,
                 static_cast<std::uint32_t>(quantize(pvt.pdop, 1e-2, 0,
                                                     std::numeric_limits<std::uint16_t>::max())),
                 2);
    std::uint16_t flags3 = pvt.flags3;
    if (pvt.invalid_llh) {
        flags3 = static_cast<std::uint16_t>(flags3 | 0x0001);
    } else {
        flags3 = static_cast<std::uint16_t>(flags3 & ~0x0001);
    }
    put_unsigned(payload, 78, flags3, 2);
    put_unsigned(payload, 84,
                 static_cast<std::uint32_t>(quantize(pvt.vehicle_heading_deg, 1e-5,
                                                     std::numeric_limits<std::int32_t>::min(),
                                                     std::numeric_limits<std::int32_t>::max())),
                 4);
    put_unsigned(payload, 88,
                 static_cast<std::uint32_t>(static_cast<std::int16_t>(
                     quantize(pvt.magnetic_declination_deg, 1e-2,
                              std::numeric_limits<std::int16_t>::min(),
                              std::numeric_limits<std::int16_t>::max()))),
                 2);
    put_unsigned(payload, 90,
                 static_cast<std::uint32_t>(quantize(pvt.magnetic_accuracy_deg, 1e-2, 0,
                                                     std::numeric_limits<std::uint16_t>::max())),
                 2);
    return payload;
}

/**
 * @brief Wrap a payload in a checksum-valid UBX frame.
 * @param message_class UBX class byte.
 * @param message_id UBX identifier byte.
 * @param payload Message payload.
 * @return Complete frame.
 */
std::vector<std::uint8_t> encode_ubx_frame(std::uint8_t message_class, std::uint8_t message_id,
                                           const std::vector<std::uint8_t>& payload) {
    if (payload.size() > 65535) {
        throw std::invalid_argument("UBX payload exceeds uint16 length");
    }
    std::vector<std::uint8_t> frame(8 + payload.size());
    frame[0] = 0xb5;
    frame[1] = 0x62;
    frame[2] = message_class;
    frame[3] = message_id;
    frame[4] = static_cast<std::uint8_t>(payload.size() & 0xff);
    frame[5] = static_cast<std::uint8_t>((payload.size() >> 8) & 0xff);
    std::copy(payload.begin(), payload.end(), frame.begin() + 6);
    std::uint8_t ck_a = 0;
    std::uint8_t ck_b = 0;
    for (std::size_t i = 2; i < frame.size() - 2; ++i) {
        ck_a = static_cast<std::uint8_t>(ck_a + frame[i]);
        ck_b = static_cast<std::uint8_t>(ck_b + ck_a);
    }
    frame[frame.size() - 2] = ck_a;
    frame[frame.size() - 1] = ck_b;
    return frame;
}

// NAV-ATT / NAV-STATUS

namespace {
constexpr double kAngleScale=1e-5*0.017453292519943295769;


}

/**
 * @brief Identify NAV-ATT.
 * @param frame Frame.
 * @return Match.
 */
bool is_nav_att(const UbxFrame& frame) noexcept {
    return frame.id.message_class==1 && frame.id.message_id==5;
}

/**
 * @brief Decode NAV-ATT v0, with independent angle availability.
 * @param frame Validated frame.
 * @param receiver_id Receiver.
 * @param source_id Source.
 * @return Attitude.
 */
NavAttResult decode_nav_att(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_att(frame) || frame.payload.size()!=32 || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Invalid NAV-ATT input");
    const UbxPayloadView p(frame.payload);
    if(p.u1(4)!=0) throw std::invalid_argument("Unsupported NAV-ATT version");
    NavAttResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.itow_ms=p.u4(0);r.measurement_time=navigation_itow(r.itow_ms,receiver_id);r.version=p.u1(4);
    r.navigation_group=NavigationGroup::PrimaryPriority;
    for(std::size_t i=0;i<3;++i) {
        const auto acc=p.u4(20+4*i);
        r.reported_accuracy_rad[i]=acc*kAngleScale;
        r.attitude_rad[i]={p.i4(8+4*i)*kAngleScale,
            acc?MeasurementStatus::Valid:MeasurementStatus::Invalid,std::nullopt};
    }
    return r;
}

/**
 * @brief Identify NAV-STATUS.
 * @param frame Frame.
 * @return Match.
 */
bool is_nav_status(const UbxFrame& frame) noexcept {
    return frame.id.message_class==1 && frame.id.message_id==3;
}

/**
 * @brief Decode NAV-STATUS.
 * @param frame Validated frame.
 * @param receiver_id Receiver.
 * @param source_id Source.
 * @return Native navigation status.
 */
NavStatusResult decode_nav_status(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_status(frame) || frame.payload.size()!=16 || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Invalid NAV-STATUS input");
    const UbxPayloadView p(frame.payload);
    NavStatusResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.itow_ms=p.u4(0);r.measurement_time=navigation_itow(r.itow_ms,receiver_id);
    r.navigation_group=NavigationGroup::PrimaryNonPriority;
    r.gps_fix=p.u1(4);r.flags=p.u1(5);r.fix_status=p.u1(6);r.flags2=p.u1(7);
    r.fix_ok=(r.flags&1)!=0;r.differential_solution=(r.flags&2)!=0;
    r.week_set=(r.flags&4)!=0;r.tow_set=(r.flags&8)!=0;
    r.differential_corrections_available=(r.fix_status&1)!=0;r.carrier_solution_valid=(r.fix_status&2)!=0;
    r.map_matching=(r.fix_status>>6)&3;r.power_save_state=r.flags2&3;
    r.spoof_detection_state=(r.flags2>>3)&3;r.carrier_solution=(r.flags2>>6)&3;
    r.time_to_first_fix_ms=p.u4(8);r.milliseconds_since_startup=p.u4(12);
    return r;
}

// NAV-TIMEGPS / NAV2-TIMEGPS

/**
 * @brief Identify either GPS navigation time message.
 * @param frame UBX frame.
 * @return Match.
 */
bool is_nav_timegps(const UbxFrame& frame) noexcept {
    return (frame.id.message_class==1 || frame.id.message_class==0x29) && frame.id.message_id==0x20;
}

/**
 * @brief Decode GPS navigation time per LAP 1.50.
 * @param frame UBX frame.
 * @param receiver_id Receiver.
 * @param source_id Source.
 * @return Native time and validity.
 */
NavTimeGpsResult decode_nav_timegps(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_timegps(frame) || frame.payload.size()!=16 || receiver_id.empty() || source_id.empty())
        throw std::invalid_argument("Invalid NAV-TIMEGPS input");
    const UbxPayloadView p(frame.payload);
    NavTimeGpsResult r;r.receiver_id=receiver_id;r.source={source_id,frame.byte_offset,std::nullopt};
    r.navigation_group=frame.id.message_class==1?NavigationGroup::PrimaryNonPriority:NavigationGroup::Secondary;
    r.itow_ms=p.u4(0);r.ftow_ns=p.i4(4);r.week=p.i2(8);r.leap_seconds=p.i1(10);
    r.valid=p.u1(11);r.accuracy_ns=p.u4(12);
    r.tow_valid=(r.valid&1)!=0;r.week_valid=(r.valid&2)!=0;r.leap_seconds_valid=(r.valid&4)!=0;
    r.measurement_time=navigation_itow(r.itow_ms,receiver_id);
    if(r.tow_valid && r.week_valid && r.week>0 && r.measurement_time.native_tick &&
       r.ftow_ns>=-500000 && r.ftow_ns<=500000) {
        try {
            r.measurement_time.gpst=GnssTime::from_week_tow(r.week,
                static_cast<std::int64_t>(r.itow_ms)*1000000).add_ns(r.ftow_ns);
            r.measurement_time.quality=SyncQuality::NativeGpst;
        } catch(const std::overflow_error&) {
            // Keep native fields if GPST overflows.
        }
    }
    return r;
}

// ESF

namespace {

/**
 * @brief Preserve a sensor-native tick and domain without scale or time alignment.
 * @param tick Original tick.
 * @param domain Native source identity.
 * @return Unresolved time.
 */
MeasurementTime sensor_time(std::uint32_t tick,std::string domain) {
    MeasurementTime t;t.native_tick=tick;t.clock_domain=std::move(domain);return t;
}

/**
 * @brief Normalize known F9K sensor type codes.
 * @param type Raw ID.
 * @return Named type.
 */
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

/**
 * @brief Sign-extend 24 bits without implementation-defined signed conversion.
 * @param value Original 24-bit field.
 * @return Signed integer.
 */
std::int32_t signed24(std::uint32_t value) {
    const auto v=static_cast<std::int32_t>(value&0xffffffu);
    return (v&0x800000)?v-0x1000000:v;
}

/**
 * @brief Decode sensor words according to F9K integration manual sensor table.
 * @param word Original word.
 * @param raw True for RAW 8-bit type; MEAS uses 6 bits.
 * @return Physical value when recognized and full raw field regardless.
 */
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

/**
 * @brief Decode variable MEAS layout including optional calibration tag.
 * @param p Checked payload.
 * @param id Receiver.
 * @return Sensor measurements with original provider/time metadata.
 */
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

/**
 * @brief Decode per-record native sensor tags.
 * @param p Checked payload.
 * @param id Receiver.
 * @return Raw samples.
 */
EsfRaw raw(const UbxPayloadView& p,const std::string& id) {
    if(p.size()<4 || (p.size()-4)%8) throw std::invalid_argument("Invalid ESF-RAW length");
    EsfRaw r;
    for(std::size_t i=4;i<p.size();i+=8) {
        const auto tick=p.u4(i+4);
        r.measurements.push_back({sensor_word(p.u4(i),true),tick,sensor_time(tick,id+":esf_raw_sensor")});
    }
    return r;
}

/**
 * @brief Decode mounting alignment version 1.
 * @param p Payload.
 * @param id Receiver.
 * @return Alignment.
 */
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

/**
 * @brief Decode compensated vehicle dynamics v1.
 * @param p Payload.
 * @param id Receiver.
 * @return Six independently flagged rate/acceleration values.
 */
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

/**
 * @brief Decode fusion status v2 and all sensor records.
 * @param p Payload.
 * @param id Receiver.
 * @return Native mode, initialization, calibration, timing and fault status.
 */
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

/**
 * @brief Validate finite installation angles in protocol ranges.
 * @return Range validity.
 */
bool EsfAlg::angles_in_range() const noexcept {
    return std::isfinite(yaw_rad) && std::isfinite(pitch_rad) && std::isfinite(roll_rad) &&
        yaw_rad>=0 && yaw_rad<=360*kDegToRad && std::abs(pitch_rad)<=90*kDegToRad &&
        std::abs(roll_rad)<=180*kDegToRad;
}

/**
 * @brief Gate alignment status and reported errors, not calibration integrity.
 * @return Candidate validity.
 */
bool EsfAlg::usable_alignment_angles() const noexcept {
    return version==1 && angles_in_range() && !tilt_error && !yaw_error && !angle_error &&
        (alignment_status==0 || alignment_status==3 || alignment_status==4);
}

/**
 * @brief Match supported ESF message IDs.
 * @param frame Frame.
 * @return Match.
 */
bool is_esf(const UbxFrame& frame) noexcept {
    if(frame.id.message_class!=0x10) return false;
    switch(frame.id.message_id) {
    case 0x02:case 0x03:case 0x10:case 0x13:case 0x14:case 0x15:return true;
    default:return false;
    }
}

/**
 * @brief Identify an empty ESF-MEAS control-shaped frame.
 */
bool is_empty_esf_meas(const UbxFrame& frame) noexcept {
    return frame.id.message_class==0x10&&frame.id.message_id==0x02&&frame.payload.empty();
}

/**
 * @brief Decode a supported ESF message.
 * @param frame Validated frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Typed record.
 */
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


// Receiver clock and configuration diagnostics

/**
 * @brief Identify documented NAV poll messages.
 * @param f UBX frame.
 * @return True for a supported empty poll.
 */
bool is_navigation_poll(const UbxFrame& f) noexcept {
    if(!f.payload.empty())return false;
    // Primary NAV and legacy TIMEGPS/NAV2-PVT poll layouts.
    return is_nav_clock(f)||is_nav_status(f)||is_nav_att(f)||is_nav_pvt(f)||is_nav_timegps(f);
}

/**
 * @brief Identify the message by class and ID.
 * @param f UBX frame.
 * @return ID match.
 */
bool is_nav_clock(const UbxFrame& f) noexcept {return f.id.message_class==1 && f.id.message_id==0x22;}

/**
 * @brief Decode NAV-CLOCK's 20-byte solution.
 * @param f Validated frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Native clock estimates.
 */
NavClockResult decode_nav_clock(const UbxFrame& f,const std::string& receiver_id,const std::string& source_id) {
    if(!is_nav_clock(f)||f.payload.size()!=20||receiver_id.empty()||source_id.empty())
        throw std::invalid_argument("Invalid NAV-CLOCK");
    const UbxPayloadView p(f.payload);NavClockResult r;
    r.receiver_id=receiver_id;r.source={source_id,f.byte_offset,std::nullopt};
    r.itow_ms=p.u4(0);r.measurement_time=navigation_itow(r.itow_ms,receiver_id);
    r.clock_bias_ns=p.i4(4);r.clock_drift_nsps=p.i4(8);r.time_accuracy_ns=p.u4(12);r.frequency_accuracy_psps=p.u4(16);
    return r;
}
/**
 * @brief Identify the message by class and ID.
 * @param f UBX frame.
 * @return ID match.
 */
bool is_mon_ver(const UbxFrame& f) noexcept {return f.id.message_class==0x0a && f.id.message_id==4;}
/**
 * @brief Decode bounded MON-VER strings or a zero-payload poll.
 * @param f Validated frame.
 * @param source_id Log identity.
 * @return Version metadata.
 */
MonVerResult decode_mon_ver(const UbxFrame& f,const std::string& source_id) {
    if(!is_mon_ver(f)||source_id.empty()||(!f.payload.empty()&&(f.payload.size()<40||(f.payload.size()-40)%30)))
        throw std::invalid_argument("Invalid MON-VER");
    MonVerResult r;r.source={source_id,f.byte_offset,std::nullopt};r.poll=f.payload.empty();
    if(r.poll)return r;
    auto str=[&](std::size_t o,std::size_t n) {
        std::string v;
        for(std::size_t i=0;i<n && f.payload[o+i];++i) {
            const auto x=f.payload[o+i];
            if(x<32||x>126)throw std::invalid_argument("Invalid MON-VER string");
            v.push_back(static_cast<char>(x));
        }
        return v;
    };
    r.software=str(0,30);r.hardware=str(30,10);
    for(std::size_t i=40;i<f.payload.size();i+=30)r.extensions.push_back(str(i,30));
    return r;
}
/**
 * @brief Identify the message by class and ID.
 * @param f UBX frame.
 * @return ID match.
 */
bool is_ack(const UbxFrame& f) noexcept {return f.id.message_class==5 && f.id.message_id<=1;}
/**
 * @brief Decode ACK-ACK/NAK.
 * @param f Validated frame.
 * @param source_id Log identity.
 * @return Acknowledgement evidence.
 */
AckResult decode_ack(const UbxFrame& f,const std::string& source_id) {
    if(!is_ack(f)||f.payload.size()!=2||source_id.empty())throw std::invalid_argument("Invalid ACK");
    return {{source_id,f.byte_offset,std::nullopt},f.id.message_id==1,{f.payload[0],f.payload[1]}};
}
/**
 * @brief Identify the message by class and ID.
 * @param f UBX frame.
 * @return ID match.
 */
bool is_cfg_valget(const UbxFrame& f) noexcept {return f.id.message_class==6&&f.id.message_id==0x8b;}
/**
 * @brief Parse VALGET records using key storage size, preserving raw bytes.
 * @param f Validated frame.
 * @param source_id Log identity.
 * @return Configuration query or response.
 */
CfgValgetResult decode_cfg_valget(const UbxFrame& f,const std::string& source_id) {
    if(!is_cfg_valget(f)||f.payload.size()<4||source_id.empty())throw std::invalid_argument("Invalid CFG-VALGET");
    const UbxPayloadView p(f.payload);CfgValgetResult r;
    r.source={source_id,f.byte_offset,std::nullopt};r.version=p.u1(0);r.layer=p.u1(1);r.position=p.u2(2);
    if(r.version>1)throw std::invalid_argument("Unsupported CFG-VALGET version");
    // LAP 1.50 sections 6.9.13, 6.9.17-18, 6.9.27. Values in documented units.
    constexpr CfgKeyDescriptor catalog[]={
        {0x30210001,"CFG-RATE-MEAS",CfgDataType::U2,0.001,"s"},
        {0x30210002,"CFG-RATE-NAV",CfgDataType::U2,1,"ratio"},
        {0x20210003,"CFG-RATE-TIMEREF",CfgDataType::E1,1,""},
        {0x20210004,"CFG-RATE-NAV_PRIO",CfgDataType::U1,1,"Hz"},
        {0x10080001,"CFG-SFCORE-USE_SF",CfgDataType::L,1,""},
        {0x20060009,"CFG-SFIMU-GYRO_FREQUENCY",CfgDataType::U1,1,"Hz"},
        {0x3006000a,"CFG-SFIMU-GYRO_LATENCY",CfgDataType::U2,1,"ms"},
        {0x20060016,"CFG-SFIMU-ACCEL_FREQUENCY",CfgDataType::U1,1,"Hz"},
        {0x30060017,"CFG-SFIMU-ACCEL_LATENCY",CfgDataType::U2,1,"ms"},
        {0x30060020,"CFG-SFIMU-IMU2ANT_LA_X",CfgDataType::I2,1,"cm"},
        {0x30060021,"CFG-SFIMU-IMU2ANT_LA_Y",CfgDataType::I2,1,"cm"},
        {0x30060022,"CFG-SFIMU-IMU2ANT_LA_Z",CfgDataType::I2,1,"cm"},
        {0x10060027,"CFG-SFIMU-AUTO_MNTALG_ENA",CfgDataType::L,1,""},
        {0x4006002d,"CFG-SFIMU-IMU_MNTALG_YAW",CfgDataType::U4,0.01,"deg"},
        {0x3006002e,"CFG-SFIMU-IMU_MNTALG_PITCH",CfgDataType::I2,0.01,"deg"},
        {0x3006002f,"CFG-SFIMU-IMU_MNTALG_ROLL",CfgDataType::I2,0.01,"deg"},
        {0x40520001,"CFG-UART1-BAUDRATE",CfgDataType::U4,1,"bit/s"}
    };
    r.protocol_constraints_valid=r.layer==0||r.layer==1||r.layer==2||r.layer==7;
    for(std::size_t i=4;i<p.size();) {
        if(p.size()-i<4)throw std::invalid_argument("Invalid CFG-VALGET key length");
        CfgValue v;v.key=p.u4(i);i+=4;
        const CfgKeyDescriptor* desc=nullptr;
        for(const auto& d:catalog)if(d.key==v.key){desc=&d;break;}
        if(desc){v.name=desc->name;v.type=desc->type;v.unit=desc->unit;}
        if(r.version==1) {
            const unsigned size_id=(v.key>>28)&7u;
            const std::size_t width=size_id==1||size_id==2?1:size_id==3?2:size_id==4?4:size_id==5?8:0;
            if(!width||p.size()-i<width)throw std::invalid_argument("Invalid CFG-VALGET value width");
            std::uint64_t bits=0;
            for(std::size_t j=0;j<width;++j){const auto b=p.u1(i+j);v.bytes.push_back(b);bits|=std::uint64_t(b)<<(8*j);}
            v.raw_bits=bits;i+=width;
            if(desc) {
                bool valid=true;
                double numeric=static_cast<double>(bits);
                if(desc->type==CfgDataType::I2 && (bits&0x8000u))numeric-=65536;
                if(desc->type==CfgDataType::L)valid=bits<=1;
                if(desc->type==CfgDataType::E1) {
                    constexpr const char* labels[]={"UTC","GPS","GLONASS","BEIDOU","GALILEO","NAVIC"};
                    valid=bits<6;if(valid)v.enum_label=labels[bits];
                }
                if(v.key==0x30210001)valid=bits>0;
                if(v.key==0x30210002)valid=bits>=1&&bits<=127;
                v.semantic_valid=valid;
                if(valid)v.physical_value=numeric*desc->scale;
            }
        }
        r.items.push_back(std::move(v));
    }
    r.protocol_constraints_valid=r.protocol_constraints_valid&&r.items.size()<=64&&
        (r.version==1||!r.items.empty());
    return r;
}

}
