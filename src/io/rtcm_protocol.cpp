#include "navref/io/rtcm_protocol.hpp"
#include "navref/io/nmea_protocol.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace navref::io {
namespace {

constexpr double kRangeMsM = kSpeedOfLightMps * 0.001;
constexpr std::int64_t kSecondsPerGpsWeek = 604800;
constexpr std::int64_t kBeidouGpsOffsetS = 14;
constexpr int kGpsEpochYear = 1980;
constexpr int kGpsEpochMonth = 1;
constexpr int kGpsEpochDay = 6;

class BitReader {
public:
    explicit BitReader(const std::vector<std::uint8_t>& payload) : payload_(payload) {}

    [[nodiscard]] std::size_t remaining() const noexcept {
        return payload_.size() * 8 - bit_;
    }

    std::uint64_t u(int width) {
        if (width <= 0 || width > 64 || remaining() < static_cast<std::size_t>(width)) {
            throw std::invalid_argument("RTCM bit field exceeds payload");
        }
        std::uint64_t value = 0;
        for (int i = 0; i < width; ++i) {
            const auto byte = payload_[bit_ / 8];
            const auto shift = 7 - static_cast<int>(bit_ % 8);
            value = (value << 1) | ((byte >> shift) & 1u);
            ++bit_;
        }
        return value;
    }

    std::int64_t i(int width) {
        const auto raw = u(width);
        const auto sign = std::uint64_t{1} << (width - 1);
        if ((raw & sign) == 0) {
            return static_cast<std::int64_t>(raw);
        }
        return static_cast<std::int64_t>(raw) - static_cast<std::int64_t>(sign << 1);
    }

private:
    const std::vector<std::uint8_t>& payload_;
    std::size_t bit_{0};
};

/**
 * @brief Create a scalar measurement while preserving decoded values.
 * @param value Physical-unit value.
 * @param valid True when the protocol field is present and usable.
 * @return Measurement with independent validity.
 */
ScalarMeasurement measurement(double value, bool valid) {
    ScalarMeasurement out;
    out.value = value;
    out.status = valid && std::isfinite(value) ? MeasurementStatus::Valid
                                               : MeasurementStatus::Invalid;
    if (!valid) {
        out.value.reset();
        out.status = MeasurementStatus::Missing;
    }
    return out;
}

/**
 * @brief Count Gregorian days from the GPS epoch date to a civil UTC date.
 * @param year Full year.
 * @param month Month 1-12.
 * @param day Day of month.
 * @return Days since 1980-01-06.
 */
int days_since_gps_epoch(int year, int month, int day) {
    auto is_leap = [](int y) {
        return (y % 4 == 0 && y % 100 != 0) || (y % 400 == 0);
    };
    constexpr int month_days[] = {0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    int days = 0;
    for (int y = kGpsEpochYear; y < year; ++y) {
        days += is_leap(y) ? 366 : 365;
    }
    for (int m = 1; m < month; ++m) {
        days += month_days[m];
        if (m == 2 && is_leap(year)) {
            ++days;
        }
    }
    days += day - 1;
    int epoch_days = kGpsEpochDay - 1;
    return days - epoch_days;
}

/**
 * @brief Convert a civil UTC date and seconds of day to GPS week.
 * @param year Full UTC year.
 * @param month UTC month.
 * @param day UTC day.
 * @param utc_seconds_of_day UTC seconds of day.
 * @param gps_minus_utc_s Leap-second offset.
 * @return Full GPS week.
 */
std::int64_t gps_week_from_utc(int year, int month, int day, double utc_seconds_of_day,
                               int gps_minus_utc_s) {
    const double gpst_s =
        static_cast<double>(days_since_gps_epoch(year, month, day)) * 86400.0 +
        utc_seconds_of_day + static_cast<double>(gps_minus_utc_s);
    if (!std::isfinite(gpst_s) || gpst_s < 0.0) {
        throw std::invalid_argument("UTC date is outside the GPS epoch");
    }
    return static_cast<std::int64_t>(std::floor(gpst_s / 604800.0));
}

/**
 * @brief Convert DF407 lock-time indicator to the bin lower bound in seconds.
 * @param indicator MSM7 lock-time indicator.
 * @return Lower bound in seconds, or absence if reserved.
 */
std::optional<double> lock_time_lower_bound_s(std::uint16_t indicator) {
    if (indicator <= 63) {
        return static_cast<double>(indicator) * 0.001;
    }
    if (indicator <= 703) {
        const int b = static_cast<int>(indicator / 32) - 1;
        const int step = 1 << b;
        const int lower_ms = (static_cast<int>(indicator) - 32 * b) * step;
        return static_cast<double>(lower_ms) * 0.001;
    }
    if (indicator == 704) {
        return 67108.864;
    }
    return std::nullopt;
}

/**
 * @brief Map an MSM constellation family to a NavRef constellation.
 * @param message_type RTCM message number.
 * @return Constellation or Unknown.
 */
Constellation constellation_from_msm(std::uint16_t message_type) {
    switch (message_type / 10) {
        case 107: return Constellation::Gps;
        case 108: return Constellation::Glonass;
        case 109: return Constellation::Galileo;
        case 112: return Constellation::Beidou;
        default: return Constellation::Unknown;
    }
}

/**
 * @brief Map a modern MSM signal ID to the NavRef catalog.
 * @param constellation Observation constellation.
 * @param msm_signal_id One-based MSM signal identifier.
 * @return Catalog signal or Unknown.
 */
SignalId signal_from_msm(Constellation constellation, std::uint8_t msm_signal_id) {
    switch (constellation) {
        case Constellation::Gps:
            switch (msm_signal_id) {
                case 2: return SignalId::GpsL1Ca;
                case 15: return SignalId::GpsL2Cm;
                case 16: return SignalId::GpsL2Cl;
                case 22: return SignalId::GpsL5I;
                case 23: return SignalId::GpsL5Q;
                default: return SignalId::Unknown;
            }
        case Constellation::Glonass:
            switch (msm_signal_id) {
                case 2: return SignalId::GlonassG1Ca;
                case 8: return SignalId::GlonassG2Ca;
                default: return SignalId::Unknown;
            }
        case Constellation::Galileo:
            switch (msm_signal_id) {
                case 2: return SignalId::GalileoE1C;
                case 4: return SignalId::GalileoE1B;
                case 14: return SignalId::GalileoE5bI;
                case 15: return SignalId::GalileoE5bQ;
                case 22: return SignalId::GalileoE5aI;
                case 23: return SignalId::GalileoE5aQ;
                default: return SignalId::Unknown;
            }
        case Constellation::Beidou:
            switch (msm_signal_id) {
                case 2: return SignalId::BeidouB1I;
                case 8: return SignalId::BeidouB3I;
                case 22: return SignalId::BeidouB2aData;
                case 23: return SignalId::BeidouB2aPilot;
                case 30: return SignalId::BeidouB1CData;
                case 31: return SignalId::BeidouB1CPilot;
                default: return SignalId::Unknown;
            }
        default:
            return SignalId::Unknown;
    }
}

/**
 * @brief Nominal carrier frequency for MSM wavelength conversion.
 * @param constellation Observation constellation.
 * @param msm_signal_id MSM signal identifier.
 * @param channel GLONASS FDMA channel when required.
 * @return Frequency in Hz or absence.
 */
std::optional<double> msm_frequency_hz(Constellation constellation,
                                       std::uint8_t msm_signal_id,
                                       std::optional<int> channel) {
    const auto catalog = signal_from_msm(constellation, msm_signal_id);
    if (catalog != SignalId::Unknown) {
        return carrier_frequency_hz(catalog, channel);
    }
    if (constellation == Constellation::Gps) {
        if (msm_signal_id == 3 || msm_signal_id == 4 || msm_signal_id == 30 ||
            msm_signal_id == 31 || msm_signal_id == 32) {
            return 1575420000.0;
        }
        if (msm_signal_id == 8 || msm_signal_id == 9 || msm_signal_id == 10 ||
            msm_signal_id == 17) {
            return 1227600000.0;
        }
        if (msm_signal_id == 24) {
            return 1176450000.0;
        }
    }
    if (constellation == Constellation::Galileo) {
        if (msm_signal_id == 3 || msm_signal_id == 5 || msm_signal_id == 6) {
            return 1575420000.0;
        }
        if (msm_signal_id == 16) {
            return 1207140000.0;
        }
        if (msm_signal_id == 18 || msm_signal_id == 19 || msm_signal_id == 20) {
            return 1191795000.0;
        }
        if (msm_signal_id == 24) {
            return 1176450000.0;
        }
    }
    if (constellation == Constellation::Beidou) {
        if (msm_signal_id == 3 || msm_signal_id == 4) {
            return 1561098000.0;
        }
        if (msm_signal_id == 9 || msm_signal_id == 10) {
            return 1268520000.0;
        }
        if (msm_signal_id == 14 || msm_signal_id == 15 || msm_signal_id == 16 ||
            msm_signal_id == 25) {
            return 1207140000.0;
        }
        if (msm_signal_id == 24) {
            return 1176450000.0;
        }
        if (msm_signal_id == 32) {
            return 1575420000.0;
        }
    }
    if (constellation == Constellation::Glonass && channel && *channel >= -7 &&
        *channel <= 6) {
        if (msm_signal_id == 3) {
            return 1602000000.0 + *channel * 562500.0;
        }
        if (msm_signal_id == 9) {
            return 1246000000.0 + *channel * 437500.0;
        }
    }
    return std::nullopt;
}

/**
 * @brief Validate a constellation-local satellite mask index.
 * @param constellation Observation constellation.
 * @param index Mask index 1-64.
 * @return Satellite identity; number zero if out of range.
 */
SatelliteId satellite_from_msm(Constellation constellation, std::uint8_t index) {
    unsigned last = 0;
    switch (constellation) {
        case Constellation::Gps: last = 32; break;
        case Constellation::Glonass: last = 24; break;
        case Constellation::Galileo: last = 36; break;
        case Constellation::Beidou: last = 63; break;
        default: break;
    }
    return {constellation, static_cast<std::uint16_t>(index >= 1 && index <= last ? index : 0)};
}

/**
 * @brief Choose a GPS week from a UTC date and a GPST time of week.
 * @param hint Session date and leap-second offset.
 * @param tow_ms GPST milliseconds of week.
 * @return GPS week or absence if the hint is incomplete or ambiguous.
 */
std::optional<std::int64_t> gps_week_from_hint(const RtcmTimeHint& hint, std::int64_t tow_ms) {
    if (hint.gps_week) {
        return hint.gps_week;
    }
    if (!hint.utc_year || !hint.utc_month || !hint.utc_day || !hint.gps_minus_utc_s) {
        return std::nullopt;
    }
    const auto noon_week = gps_week_from_utc(*hint.utc_year, *hint.utc_month, *hint.utc_day,
                                             43200.0, *hint.gps_minus_utc_s);
    const std::int64_t start_ms =
        (static_cast<std::int64_t>(
             days_since_gps_epoch(*hint.utc_year, *hint.utc_month, *hint.utc_day)) *
             86400 +
         *hint.gps_minus_utc_s) *
        1000;
    const std::int64_t end_ms = start_ms + 86400000;
    std::optional<std::int64_t> matched;
    for (const std::int64_t week : {noon_week - 1, noon_week, noon_week + 1}) {
        const std::int64_t gpst_ms = week * kSecondsPerGpsWeek * 1000 + tow_ms;
        if (gpst_ms >= start_ms - 60000 && gpst_ms <= end_ms + 60000) {
            if (matched) {
                return std::nullopt;
            }
            matched = week;
        }
    }
    return matched;
}

/**
 * @brief Assign GPST when the hint uniquely determines the week.
 * @param result Decode result to stamp.
 * @param hint Caller or NMEA time hint.
 */
void assign_msm_time(Msm7Result& result, const RtcmTimeHint& hint) {
    auto& time = result.epoch.measurement_time;
    time.clock_domain = result.epoch.receiver_id + ":rtcm_msm_epoch";
    std::int64_t tow_ms = static_cast<std::int64_t>(result.native_epoch_ms);
    std::optional<std::int64_t> week;
    if (result.constellation == Constellation::Beidou) {
        tow_ms += kBeidouGpsOffsetS * 1000;
        std::int64_t carry = 0;
        if (tow_ms >= kSecondsPerGpsWeek * 1000) {
            tow_ms -= kSecondsPerGpsWeek * 1000;
            carry = 1;
        }
        if (hint.gps_week) {
            week = *hint.gps_week + carry;
        } else {
            /* Date lookup already uses the converted GPST TOW, so carry is not added again. */
            week = gps_week_from_hint(hint, tow_ms);
        }
    } else if (result.constellation == Constellation::Glonass) {
        if (!hint.utc_year || !hint.utc_month || !hint.utc_day || !hint.gps_minus_utc_s ||
            !result.glonass_day_of_week || *result.glonass_day_of_week > 6 ||
            tow_ms < 0 || tow_ms >= 86400000) {
            return;
        }
        const int session_days =
            days_since_gps_epoch(*hint.utc_year, *hint.utc_month, *hint.utc_day);
        const int glo_dow_session = session_days % 7; /* 1980-01-06 was Sunday. */
        int delta = static_cast<int>(*result.glonass_day_of_week) - glo_dow_session;
        if (delta > 3) {
            delta -= 7;
        } else if (delta < -3) {
            delta += 7;
        }
        const std::int64_t utc_ms =
            static_cast<std::int64_t>(session_days + delta) * 86400000 + tow_ms - 3 * 3600 * 1000;
        const std::int64_t gpst_ms =
            utc_ms + static_cast<std::int64_t>(*hint.gps_minus_utc_s) * 1000;
        if (gpst_ms < 0) {
            return;
        }
        week = gpst_ms / (kSecondsPerGpsWeek * 1000);
        tow_ms = gpst_ms % (kSecondsPerGpsWeek * 1000);
    } else {
        week = gps_week_from_hint(hint, tow_ms);
    }
    if (!week || tow_ms < 0 || tow_ms >= kSecondsPerGpsWeek * 1000) {
        return;
    }
    result.epoch.native_gps_week = *week;
    result.epoch.native_tow_s = static_cast<double>(tow_ms) * 0.001;
    time.gpst = GnssTime::from_week_tow(*week, tow_ms * 1000000);
    time.quality = SyncQuality::Approximate;
    time.native_tick = tow_ms;
}

}

/**
 * @brief Identify MT1005 or MT1006.
 * @param frame RTCM frame.
 * @return True for station-coordinate messages.
 */
bool is_rtcm_station(const RtcmFrame& frame) noexcept {
    return frame.message_type == 1005 || frame.message_type == 1006;
}

/**
 * @brief Identify supported MSM7 observation messages.
 * @param frame RTCM frame.
 * @return True for 1077, 1087, 1097 or 1127.
 */
bool is_rtcm_msm7(const RtcmFrame& frame) noexcept {
    return frame.message_type == 1077 || frame.message_type == 1087 ||
           frame.message_type == 1097 || frame.message_type == 1127;
}

/**
 * @brief Decode MT1005/1006 station coordinates.
 * @param frame CRC-valid frame.
 * @param source_id Source identity.
 * @return Base station record.
 */
BaseStation decode_rtcm_station(const RtcmFrame& frame, const std::string& source_id) {
    if (!is_rtcm_station(frame) || source_id.empty()) {
        throw std::invalid_argument("Station decode requires MT1005/1006 and a source identity");
    }
    const std::size_t expected = frame.message_type == 1006 ? 21 : 19;
    if (frame.payload.size() != expected) {
        throw std::invalid_argument("MT1005/1006 payload length is invalid");
    }
    BitReader bits(frame.payload);
    BaseStation station;
    station.message_type = static_cast<std::uint16_t>(bits.u(12));
    station.station_id = static_cast<std::uint16_t>(bits.u(12));
    station.itrf_realization_year = static_cast<std::uint8_t>(bits.u(6));
    station.gps_supported = bits.u(1) != 0;
    station.glonass_supported = bits.u(1) != 0;
    station.galileo_supported = bits.u(1) != 0;
    station.reference_station = bits.u(1) != 0;
    station.arp_ecef_m[0] = static_cast<double>(bits.i(38)) * 0.0001;
    station.single_receiver_oscillator = bits.u(1) != 0;
    bits.u(1);
    station.arp_ecef_m[1] = static_cast<double>(bits.i(38)) * 0.0001;
    station.quarter_cycle_indicator = static_cast<std::uint8_t>(bits.u(2));
    station.arp_ecef_m[2] = static_cast<double>(bits.i(38)) * 0.0001;
    if (frame.message_type == 1006) {
        station.antenna_height_m = static_cast<double>(bits.u(16)) * 0.0001;
    }
    station.source = {source_id, frame.byte_offset, std::nullopt};
    return station;
}

/**
 * @brief Decode one MSM7 observation message.
 * @param frame CRC-valid frame.
 * @param receiver_id Receiver identity.
 * @param source_id Source identity.
 * @param hint Optional unique time hint.
 * @return MSM7 decode result.
 */
Msm7Result decode_rtcm_msm7(const RtcmFrame& frame, const std::string& receiver_id,
                            const std::string& source_id, const RtcmTimeHint& hint) {
    if (!is_rtcm_msm7(frame) || receiver_id.empty() || source_id.empty()) {
        throw std::invalid_argument("MSM7 decode requires 1077/1087/1097/1127 and identities");
    }
    BitReader bits(frame.payload);
    Msm7Result result;
    result.message_type = static_cast<std::uint16_t>(bits.u(12));
    result.station_id = static_cast<std::uint16_t>(bits.u(12));
    result.constellation = constellation_from_msm(result.message_type);
    if (result.constellation == Constellation::Glonass) {
        result.glonass_day_of_week = static_cast<std::uint8_t>(bits.u(3));
        result.native_epoch_ms = static_cast<std::uint32_t>(bits.u(27));
    } else {
        result.native_epoch_ms = static_cast<std::uint32_t>(bits.u(30));
    }
    result.multiple_message = bits.u(1) != 0;
    result.iods = static_cast<std::uint8_t>(bits.u(3));
    bits.u(7);
    bits.u(2);
    bits.u(2);
    bits.u(1);
    bits.u(3);
    std::vector<std::uint8_t> sats;
    std::vector<std::uint8_t> sigs;
    for (int i = 1; i <= 64; ++i) {
        if (bits.u(1) != 0) {
            sats.push_back(static_cast<std::uint8_t>(i));
        }
    }
    for (int i = 1; i <= 32; ++i) {
        if (bits.u(1) != 0) {
            sigs.push_back(static_cast<std::uint8_t>(i));
        }
    }
    if (sats.size() * sigs.size() > 64) {
        throw std::invalid_argument("MSM cell mask exceeds 64 bits");
    }
    std::vector<std::uint8_t> cells;
    cells.reserve(sats.size() * sigs.size());
    for (std::size_t i = 0; i < sats.size() * sigs.size(); ++i) {
        cells.push_back(static_cast<std::uint8_t>(bits.u(1)));
    }
    const auto nsat = sats.size();
    std::vector<std::uint16_t> rough_ms(nsat), rough_mod(nsat), ext(nsat);
    std::vector<std::int16_t> rough_rate(nsat);
    for (std::size_t i = 0; i < nsat; ++i) {
        rough_ms[i] = static_cast<std::uint16_t>(bits.u(8));
    }
    for (std::size_t i = 0; i < nsat; ++i) {
        ext[i] = static_cast<std::uint16_t>(bits.u(4));
    }
    for (std::size_t i = 0; i < nsat; ++i) {
        rough_mod[i] = static_cast<std::uint16_t>(bits.u(10));
    }
    for (std::size_t i = 0; i < nsat; ++i) {
        rough_rate[i] = static_cast<std::int16_t>(bits.i(14));
    }
    std::size_t ncell = 0;
    for (auto cell : cells) {
        ncell += cell;
    }
    std::vector<std::int32_t> fine_pr(ncell), fine_cp(ncell), fine_rate(ncell);
    std::vector<std::uint16_t> lock(ncell), cnr(ncell);
    std::vector<std::uint8_t> half(ncell);
    for (std::size_t i = 0; i < ncell; ++i) {
        fine_pr[i] = static_cast<std::int32_t>(bits.i(20));
    }
    for (std::size_t i = 0; i < ncell; ++i) {
        fine_cp[i] = static_cast<std::int32_t>(bits.i(24));
    }
    for (std::size_t i = 0; i < ncell; ++i) {
        lock[i] = static_cast<std::uint16_t>(bits.u(10));
    }
    for (std::size_t i = 0; i < ncell; ++i) {
        half[i] = static_cast<std::uint8_t>(bits.u(1));
    }
    for (std::size_t i = 0; i < ncell; ++i) {
        cnr[i] = static_cast<std::uint16_t>(bits.u(10));
    }
    for (std::size_t i = 0; i < ncell; ++i) {
        fine_rate[i] = static_cast<std::int32_t>(bits.i(15));
    }

    result.epoch.receiver_id = receiver_id;
    result.epoch.source = {source_id, frame.byte_offset, std::nullopt};
    assign_msm_time(result, hint);

    std::size_t cell_index = 0;
    for (std::size_t sat_i = 0; sat_i < nsat; ++sat_i) {
        std::optional<int> channel;
        if (result.constellation == Constellation::Glonass && ext[sat_i] <= 13) {
            channel = static_cast<int>(ext[sat_i]) - 7;
        }
        const bool rough_valid = rough_ms[sat_i] != 255;
        const double rough_m =
            rough_valid ? (static_cast<double>(rough_ms[sat_i]) +
                           static_cast<double>(rough_mod[sat_i]) / 1024.0) *
                              kRangeMsM
                        : 0.0;
        const bool rough_rate_valid = rough_rate[sat_i] != -8192;
        for (std::size_t sig_i = 0; sig_i < sigs.size(); ++sig_i) {
            const auto cell = cells[sat_i * sigs.size() + sig_i];
            if (cell == 0) {
                continue;
            }
            GnssObservation observation;
            observation.satellite = satellite_from_msm(result.constellation, sats[sat_i]);
            observation.signal = signal_from_msm(result.constellation, sigs[sig_i]);
            observation.native_signal_id = sigs[sig_i];
            observation.frequency_channel = channel;
            observation.source = result.epoch.source;
            const bool pr_valid = rough_valid && fine_pr[cell_index] != -524288;
            const bool cp_valid = rough_valid && fine_cp[cell_index] != -8388608;
            const auto frequency =
                msm_frequency_hz(result.constellation, sigs[sig_i], channel);
            const bool have_wavelength = frequency.has_value();
            const double wavelength_m =
                have_wavelength ? kSpeedOfLightMps / frequency.value() : 0.0;
            if (pr_valid) {
                const double pr_m =
                    rough_m + static_cast<double>(fine_pr[cell_index]) * std::ldexp(kRangeMsM, -29);
                observation.pseudorange_m = measurement(pr_m, true);
            } else {
                observation.pseudorange_m = measurement(0.0, false);
            }
            if (cp_valid && have_wavelength) {
                const double phase_m =
                    rough_m + static_cast<double>(fine_cp[cell_index]) * std::ldexp(kRangeMsM, -31);
                observation.carrier_phase_cycles = measurement(phase_m / wavelength_m, true);
            } else {
                observation.carrier_phase_cycles = measurement(0.0, false);
            }
            if (rough_rate_valid && fine_rate[cell_index] != -16384 && have_wavelength) {
                const double range_rate =
                    static_cast<double>(rough_rate[sat_i]) +
                    static_cast<double>(fine_rate[cell_index]) * 0.0001;
                observation.doppler_hz = measurement(-range_rate / wavelength_m, true);
            } else {
                observation.doppler_hz = measurement(0.0, false);
            }
            if (cnr[cell_index] != 0) {
                observation.cn0_dbhz =
                    measurement(static_cast<double>(cnr[cell_index]) * 0.0625, true);
            } else {
                observation.cn0_dbhz = measurement(0.0, false);
            }
            observation.tracking.lock_time_s = lock_time_lower_bound_s(lock[cell_index]);
            observation.tracking.half_cycle_resolved = half[cell_index] == 0;
            observation.tracking.half_cycle_subtracted = false;
            MsmObservationMetadata metadata;
            metadata.satellite_mask_index = sats[sat_i];
            metadata.msm_signal_id = sigs[sig_i];
            metadata.lock_time_indicator = lock[cell_index];
            metadata.half_cycle_ambiguity = half[cell_index] != 0;
            metadata.glonass_frequency_channel = channel;
            result.epoch.observations.push_back(std::move(observation));
            result.records.push_back(metadata);
            ++cell_index;
        }
    }
    return result;
}

/**
 * @brief Fill a session UTC date from NMEA RMC when the century is already known.
 * @param sentence NMEA sentence.
 * @param hint Time hint.
 * @return True if the hint date was updated.
 */
bool apply_nmea_rmc_date(const NmeaSentence& sentence, RtcmTimeHint& hint) {
    if (!is_nmea_fix(sentence) || sentence.text.size() < 7 ||
        sentence.text.compare(3, 3, "RMC") != 0 || !hint.utc_year) {
        return false;
    }
    try {
        const auto decoded = decode_nmea_fix(sentence, "rtcm");
        if (decoded.utc_date_ddmmyy.size() != 6) {
            return false;
        }
        const int day = std::stoi(decoded.utc_date_ddmmyy.substr(0, 2));
        const int month = std::stoi(decoded.utc_date_ddmmyy.substr(2, 2));
        const int yy = std::stoi(decoded.utc_date_ddmmyy.substr(4, 2));
        const int hint_yy = *hint.utc_year % 100;
        if (yy == hint_yy) {
            hint.utc_month = month;
            hint.utc_day = day;
            return true;
        }
        if (yy == (hint_yy + 1) % 100) {
            ++*hint.utc_year;
        } else if (yy == (hint_yy + 99) % 100) {
            --*hint.utc_year;
        } else {
            return false;
        }
        hint.utc_month = month;
        hint.utc_day = day;
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

/**
 * @brief Assemble multi-message MSM7 fragments that share station, system and epoch.
 * @param fragment Decoded MSM7 message.
 * @return Completed epoch or absence while more fragments are expected.
 */
std::vector<Msm7Result> MsmEpochAssembler::push(Msm7Result fragment) {
    std::vector<Msm7Result> done;
    if (!pending_) {
        if (!fragment.multiple_message) {
            done.push_back(std::move(fragment));
            return done;
        }
        pending_ = std::move(fragment);
        return done;
    }
    const bool same = pending_->station_id == fragment.station_id &&
                      pending_->message_type == fragment.message_type &&
                      pending_->native_epoch_ms == fragment.native_epoch_ms;
    if (!same) {
        done.push_back(std::move(*pending_));
        pending_.reset();
        if (fragment.multiple_message) {
            pending_ = std::move(fragment);
        } else {
            done.push_back(std::move(fragment));
        }
        return done;
    }
    pending_->epoch.observations.insert(pending_->epoch.observations.end(),
                                        fragment.epoch.observations.begin(),
                                        fragment.epoch.observations.end());
    pending_->records.insert(pending_->records.end(), fragment.records.begin(),
                             fragment.records.end());
    pending_->multiple_message = fragment.multiple_message;
    if (!fragment.multiple_message) {
        done.push_back(std::move(*pending_));
        pending_.reset();
    }
    return done;
}

/**
 * @brief Emit a pending MSM epoch at end of stream.
 * @return Pending epoch or absence.
 */
std::optional<Msm7Result> MsmEpochAssembler::flush() {
    if (!pending_) {
        return std::nullopt;
    }
    auto done = std::move(*pending_);
    pending_.reset();
    return done;
}

/**
 * @brief Clear any unfinished multi-message state.
 */
void MsmEpochAssembler::reset() noexcept {
    pending_.reset();
}

}
