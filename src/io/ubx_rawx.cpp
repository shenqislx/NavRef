#include "navref/io/ubx_rawx.hpp"
#include "navref/io/ubx_payload.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace navref::io {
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

}
