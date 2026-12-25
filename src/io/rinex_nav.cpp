#include "navref/io/rinex_nav.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace navref::io {
namespace {

using gnss::BeidouCnav2Ephemeris;
using gnss::BeidouEphemeris;
using gnss::GalileoEphemeris;
using gnss::GlonassEphemeris;
using gnss::GpsCnavEphemeris;
using gnss::GpsCnavMessage;
using gnss::GpsLnavEphemeris;
using NavRows = std::array<std::string, 10>;
constexpr std::int64_t kSecondsPerWeek = 604800;

/**
 * @brief Remove surrounding ASCII spaces from a fixed-width field.
 * @param value Input field.
 * @return Trimmed view.
 */
std::string_view trim(std::string_view value) {
    const auto first = value.find_first_not_of(" ");
    if (first == std::string_view::npos) {
        return {};
    }
    return value.substr(first, value.find_last_not_of(" ") - first + 1);
}

/**
 * @brief Extract a field allowing omitted trailing blanks.
 * @param line Input record line.
 * @param start Zero-based field start.
 * @param width Maximum field width.
 * @return Available characters or an empty view.
 */
std::string_view field(std::string_view line, std::size_t start, std::size_t width) {
    return start >= line.size() ? std::string_view{} : line.substr(start, width);
}

/**
 * @brief Parse a finite locale-independent RINEX real or a blank optional field.
 * @param value Fixed-width numeric field.
 * @return Parsed value, or nullopt for blanks.
 * @throws std::invalid_argument On malformed or nonfinite numeric data.
 */
std::optional<double> optional_real(std::string_view value) {
    value = trim(value);
    if (value.empty()) {
        return std::nullopt;
    }
    std::string normalized(value);
    std::replace(normalized.begin(), normalized.end(), 'D', 'E');
    std::replace(normalized.begin(), normalized.end(), 'd', 'e');
    std::istringstream input(normalized);
    input.imbue(std::locale::classic());
    double parsed = 0.0;
    if (!(input >> parsed) || !input.eof() || !std::isfinite(parsed)) {
        throw std::invalid_argument("Invalid RINEX numeric field: " + normalized);
    }
    return parsed;
}

/**
 * @brief Parse a required finite real field.
 * @param value Fixed-width numeric field.
 * @return Numeric value.
 * @throws std::invalid_argument If blank or malformed.
 */
double real(std::string_view value) {
    const auto parsed = optional_real(value);
    if (!parsed) {
        throw std::invalid_argument("Missing required RINEX numeric field");
    }
    return *parsed;
}

/**
 * @brief Check whether a parsed RINEX optional numeric field encodes an unknown sentinel.
 * @param value Parsed real field value.
 * @return True for documented RINEX 3/4 unknown-value sentinels (999999999.999, 0.9999e9, 0.9999e10).
 * @see IGS RINEX 3.05 Tables A6/A8/A14 and RINEX 4.00-4.02.
 */
bool is_unknown_sentinel(double value) noexcept {
    return value == 999999999.999 || value == 999900000.0 || value == 9999000000.0;
}

/**
 * @brief Validate an integral numeric field before narrowing.
 * @param value Parsed real field.
 * @param minimum Inclusive minimum.
 * @param maximum Inclusive maximum.
 * @return Integer value.
 * @throws std::invalid_argument If nonintegral or outside the permitted range.
 */
int integer(double value, int minimum, int maximum) {
    if (!std::isfinite(value) || std::trunc(value) != value ||
        value < minimum || value > maximum) {
        throw std::invalid_argument("RINEX integer field out of range");
    }
    return static_cast<int>(value);
}

/**
 * @brief Decode a decimal calendar or satellite field without exponent notation.
 * @param value Fixed-width integer field.
 * @param minimum Inclusive minimum.
 * @param maximum Inclusive maximum.
 * @return Integer value.
 * @throws std::invalid_argument For malformed or out-of-range text.
 */
int decimal(std::string_view value, int minimum, int maximum) {
    value = trim(value);
    if (value.empty() || value.find_first_not_of("0123456789") != std::string_view::npos) {
        throw std::invalid_argument("Invalid RINEX decimal field");
    }
    int result = 0;
    for (const char digit : value) {
        result = result * 10 + digit - '0';
    }
    return integer(result, minimum, maximum);
}

/**
 * @brief Check the Gregorian leap-year rule.
 * @param year Gregorian calendar year.
 * @return True for a leap year.
 */
bool leap_year(int year) {
    return year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
}

/**
 * @brief Convert a GPS-calendar epoch to exact GPST, without UTC or leap-second conversion.
 * @param line First line of a GPS ephemeris record.
 * @return Clock reference epoch.
 * @throws std::exception If the date is invalid or outside the int64 GPST range.
 */
GnssTime calendar_gpst(std::string_view line) {
    if (line.size() < 23 || line[3] != ' ' || line[8] != ' ' ||
        line[11] != ' ' || line[14] != ' ' || line[17] != ' ' || line[20] != ' ') {
        throw std::invalid_argument("Malformed GPS calendar epoch");
    }
    const int year = decimal(field(line, 4, 4), 1980, 2272);
    const int month = decimal(field(line, 9, 2), 1, 12);
    const int day = decimal(field(line, 12, 2), 1, 31);
    const int hour = decimal(field(line, 15, 2), 0, 23);
    const int minute = decimal(field(line, 18, 2), 0, 59);
    const int second = decimal(field(line, 21, 2), 0, 59);
    std::array<int, 12> months{31, leap_year(year) ? 29 : 28, 31, 30, 31, 30,
                               31, 31, 30, 31, 30, 31};
    if (day > months[month - 1]) {
        throw std::invalid_argument("Invalid Gregorian day of month");
    }
    std::int64_t days = -5;
    for (int y = 1980; y < year; ++y) {
        days += leap_year(y) ? 366 : 365;
    }
    for (int m = 1; m < month; ++m) {
        days += months[m - 1];
    }
    days += day - 1;
    if (days < 0) {
        throw std::invalid_argument("GPS epoch precedes GPS time origin");
    }
    const auto seconds = days * 86400 + hour * 3600 + minute * 60 + second;
    return GnssTime::from_week_tow(seconds / kSecondsPerWeek,
        (seconds % kSecondsPerWeek) * kNanosecondsPerSecond);
}

/**
 * @brief Read a text line and count its one-based source position.
 * @param stream Input stream.
 * @param line Output line, with a trailing carriage return removed.
 * @param number In/out line counter.
 * @return True for a line, false at clean EOF.
 * @throws std::runtime_error On a non-EOF I/O failure.
 */
bool read_line(std::istream& stream, std::string& line, std::uint64_t& number) {
    if (!std::getline(stream, line)) {
        if (stream.bad() || !stream.eof()) {
            throw std::runtime_error("RINEX input read failed");
        }
        return false;
    }
    ++number;
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    return true;
}

/**
 * @brief Check a RINEX 3/4 continuation line's required four-space prefix.
 * @param line Record continuation.
 * @param final_line Whether an entirely blank trailing optional row is allowed.
 * @throws std::invalid_argument If a record boundary or malformed prefix is encountered.
 */
void check_continuation(std::string_view line, bool final_line) {
    if (final_line && trim(line).empty()) {
        return;
    }
    if (line.size() < 4 || line.substr(0, 4) != "    ") {
        throw std::invalid_argument("Missing RINEX continuation line");
    }
}

/**
 * @brief Decode one GPS LNAV record using the common RINEX 3/4 field layout.
 * @param rows First eight data lines in row storage, excluding any RINEX 4 marker.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Parsed broadcast parameters; not selected or evaluated ephemeris.
 * @throws std::exception On invalid required data or time.
 */
GpsLnavEphemeris decode_gps(const NavRows& rows,
                            const std::string& source_id, std::uint64_t source_line) {
    const auto& first = rows[0];
    if (first.size() < 23 || (first[0] != 'G' && first[0] != 'J')) {
        throw std::invalid_argument("Expected GPS or QZSS LNAV epoch line");
    }
    const bool qzss = first[0] == 'J';
    const auto prn = decimal(field(first, 1, 2), 1, qzss ? 10 : 32);
    const auto toc = calendar_gpst(first);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const int week = integer(at(5, 2), 0, 15250);
    const double toe_s = at(3, 0);
    const double eccentricity = at(2, 1);
    const double sqrt_a = at(2, 3);
    if (toe_s < 0.0 || toe_s >= kSecondsPerWeek ||
        eccentricity < 0.0 || eccentricity >= 1.0 || sqrt_a <= 0.0) {
        throw std::invalid_argument("Invalid GPS LNAV orbit parameters");
    }
    const auto toe_ns = std::llround(toe_s * kNanosecondsPerSecond);
    if (toe_ns >= kNanosecondsPerGpsWeek) {
        throw std::invalid_argument("GPS TOE rounds outside its reported week");
    }
    const auto toe = GnssTime::from_week_tow(week, toe_ns);
    if (std::abs(static_cast<std::int64_t>(week) - toc.week_tow().week) > 1 ||
        std::abs(toe.difference_seconds(toc)) > kSecondsPerWeek) {
        throw std::invalid_argument("GPS TOE full week inconsistent with TOC calendar");
    }

    auto transmission_s = optional_real(field(rows[7], 4, 19));
    if (transmission_s && is_unknown_sentinel(*transmission_s)) {
        transmission_s.reset();
    }
    std::optional<GnssTime> transmission;
    if (transmission_s) {
        if (*transmission_s < -kSecondsPerWeek || *transmission_s >= 2 * kSecondsPerWeek) {
            throw std::invalid_argument("GPS message transmission time outside adjusted week range");
        }
        transmission = GnssTime::from_week_tow(week, 0).add_ns(
            std::llround(*transmission_s * kNanosecondsPerSecond));
    }
    auto fit = optional_real(field(rows[7], 23, 19));
    if (qzss) {
        /* QZSS LNAV stores a fit-interval flag, not a GPS hour count. */
        fit.reset();
    } else {
        if (fit && *fit < 0.0) {
            throw std::invalid_argument("Negative GPS fit interval");
        }
        if (fit && *fit == 0.0) {
            fit.reset();
        }
    }
    const double accuracy = at(6, 0);
    if (accuracy < 0.0) {
        throw std::invalid_argument("Negative GPS SV accuracy");
    }
    return GpsLnavEphemeris{
        {qzss ? Constellation::Qzss : Constellation::Gps, static_cast<std::uint16_t>(prn)},
        toc, toe, week, toe_s,
        real(field(first, 23, 19)), real(field(first, 42, 19)), real(field(first, 61, 19)),
        static_cast<std::uint16_t>(integer(at(1, 0), 0, 255)),
        at(1, 1), at(1, 2), at(1, 3), at(2, 0), eccentricity, at(2, 2), sqrt_a,
        at(3, 1), at(3, 2), at(3, 3), at(4, 0), at(4, 1), at(4, 2), at(4, 3), at(5, 0),
        static_cast<std::uint8_t>(integer(at(5, 1), 0, 3)),
        static_cast<std::uint8_t>(integer(at(5, 3), 0, 1)),
        accuracy, static_cast<std::uint8_t>(integer(at(6, 1), 0, 63)),
        qzss ? [&]() {
            const auto parsed = optional_real(field(rows[6], 42, 19));
            if (!parsed || is_unknown_sentinel(*parsed)) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            return *parsed;
        }() : at(6, 2),
        static_cast<std::uint16_t>(integer(at(6, 3), 0, 1023)),
        transmission_s, transmission, fit, source_id, source_line};
}

/**
 * @brief Decode a modern GPS group delay, distinguishing unavailable from zero.
 * @param value Fixed-width RINEX field, in seconds.
 * @return Delay in seconds, or nullopt for an unavailable value.
 * @throws std::invalid_argument For malformed or out-of-range numeric values.
 * @note Accept the legacy RINEX 4.00 example sentinel, blank fields and the
 * historical 13-bit unavailable pattern (allowing decimal serialization rounding).
 * @see RINEX 4.00 Table A12, 4.01 Table A12, IS-GPS-200M Table 30-IV.
 */
std::optional<double> modern_delay(std::string_view value) {
    const auto parsed = optional_real(value);
    constexpr double unavailable = -0x1p-23;
    constexpr double decimal_tolerance = 1e-18;
    constexpr double maximum = 4095.0 * 0x1p-35;
    if (!parsed || is_unknown_sentinel(*parsed) ||
        std::abs(*parsed - unavailable) <= decimal_tolerance) {
        return std::nullopt;
    }
    if (std::abs(*parsed) > maximum + decimal_tolerance) {
        throw std::invalid_argument("GPS modern group delay outside broadcast range");
    }
    return parsed;
}

/**
 * @brief Decode a GPS CNAV or CNAV-2 record without mixing clock and prediction weeks.
 * @param rows Nine CNAV or ten CNAV-2 data rows, excluding the marker.
 * @param message Modern GPS message family.
 * @param version RINEX version string.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Modern GPS ephemeris and optional code biases.
 * @throws std::exception On malformed fields or unrepresentable time.
 * @see RINEX 4.00–4.02 Tables A10 and A11.
 */
GpsCnavEphemeris decode_modern_gps(const NavRows& rows, GpsCnavMessage message,
                                  const std::string& version, const std::string& source_id,
                                  std::uint64_t source_line) {
    const bool cnav2 = message == GpsCnavMessage::Cnav2;
    const std::size_t last = cnav2 ? 9 : 8;
    const auto& first = rows[0];
    if (first.size() < 23 || (first[0] != 'G' && first[0] != 'J')) {
        throw std::invalid_argument("Expected modern GPS or QZSS epoch line");
    }
    const bool qzss = first[0] == 'J';
    const int prn = decimal(field(first, 1, 2), 1, qzss ? 10 : 32);
    const auto toc = calendar_gpst(first);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const auto delay = [&rows](std::size_t row, std::size_t column) {
        return modern_delay(field(rows[row], 4 + 19 * column, 19));
    };
    const int prediction_week = integer(at(last, 1), 0, 15250);
    const double top_s = at(3, 0);
    const double eccentricity = at(2, 1);
    const double sqrt_a0 = at(2, 3);
    if (top_s < 0.0 || top_s >= kSecondsPerWeek ||
        eccentricity < 0.0 || eccentricity >= 1.0 || sqrt_a0 <= 0.0) {
        throw std::invalid_argument("Invalid GPS modern orbit parameters");
    }
    const auto top_ns = std::llround(top_s * kNanosecondsPerSecond);
    const auto top = GnssTime::from_week_tow(prediction_week, top_ns);

    auto transmission_s = optional_real(field(rows[last], 4, 19));
    if (transmission_s && is_unknown_sentinel(*transmission_s)) {
        transmission_s.reset();
    }
    std::optional<GnssTime> transmission;
    if (transmission_s) {
        if (*transmission_s < -kSecondsPerWeek || *transmission_s >= 2 * kSecondsPerWeek) {
            throw std::invalid_argument("GPS modern transmission time outside adjusted week range");
        }
        transmission = GnssTime::from_week_tow(toc.week_tow().week, 0).add_ns(
            std::llround(*transmission_s * kNanosecondsPerSecond));
    }
    std::optional<std::uint8_t> flags;
    if (const auto raw = optional_real(field(rows[last], 42, 19))) {
        if (version != "4.02") {
            throw std::invalid_argument("Modern GPS flags require RINEX 4.02");
        }
        flags = static_cast<std::uint8_t>(integer(*raw, 0, cnav2 ? 1 : 7));
    }
    gnss::GpsModernCodeBiases biases{
        delay(6, 2), delay(7, 0), delay(7, 1), delay(7, 2), delay(7, 3),
        std::nullopt, std::nullopt};
    if (cnav2) {
        biases.isc_l1cd_s = delay(8, 0);
        biases.isc_l1cp_s = delay(8, 1);
    }
    return GpsCnavEphemeris{
        {qzss ? Constellation::Qzss : Constellation::Gps, static_cast<std::uint16_t>(prn)}, message,
        toc, toc, top, prediction_week, top_s,
        real(field(first, 23, 19)), real(field(first, 42, 19)), real(field(first, 61, 19)),
        at(1, 0), at(1, 1), at(1, 2), at(1, 3),
        at(2, 0), eccentricity, at(2, 2), sqrt_a0,
        at(3, 1), at(3, 2), at(3, 3), at(4, 0), at(4, 1), at(4, 2), at(4, 3),
        at(5, 0), at(5, 1),
        static_cast<std::int8_t>(integer(at(5, 2), -16, 15)),
        static_cast<std::uint8_t>(integer(at(5, 3), 0, 7)),
        static_cast<std::int8_t>(integer(at(6, 0), -16, 15)),
        static_cast<std::uint8_t>(integer(at(6, 1), 0, cnav2 ? 1 : 7)),
        static_cast<std::uint8_t>(integer(at(6, 3), 0, 7)),
        biases, transmission_s, transmission, flags, source_id, source_line};
}

/**
 * @brief Parse an optional Galileo broadcast group delay in seconds.
 * @param value Fixed-width RINEX field.
 * @return Delay in seconds, or nullopt when blank or sentinel-encoded.
 * @throws std::invalid_argument For malformed values or delays outside the 10-bit broadcast range.
 * @see Galileo OS SIS ICD v2.1, Tables 57 and 60.
 */
std::optional<double> galileo_bgd(std::string_view value) {
    const auto parsed = optional_real(value);
    if (!parsed || is_unknown_sentinel(*parsed)) {
        return std::nullopt;
    }
    if (!gnss::galileo_valid_bgd(parsed)) {
        throw std::invalid_argument("Galileo BGD outside broadcast range");
    }
    return parsed;
}

/**
 * @brief Decode one Galileo INAV or FNAV record using the RINEX 3/4 Table A8/A18 layout.
 * @param rows First eight data lines, excluding any RINEX 4 marker.
 * @param rinex4_message Optional RINEX 4 message tag ("INAV" or "FNAV") to cross-check data sources.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Parsed Galileo broadcast parameters; not selected or evaluated ephemeris.
 * @throws std::exception On invalid required fields, message mismatch or invalid time.
 */
GalileoEphemeris decode_galileo(const NavRows& rows,
                                std::optional<std::string_view> rinex4_message,
                                const std::string& source_id, std::uint64_t source_line) {
    const auto& first = rows[0];
    if (first.size() < 23 || first[0] != 'E') {
        throw std::invalid_argument("Expected Galileo epoch line");
    }
    const auto prn = decimal(field(first, 1, 2), 1, 36);
    const auto toc = calendar_gpst(first);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const int week = integer(at(5, 2), 0, 15250);
    const double toe_s = at(3, 0);
    const double eccentricity = at(2, 1);
    const double sqrt_a = at(2, 3);
    if (toe_s < 0.0 || toe_s >= kSecondsPerWeek ||
        eccentricity < 0.0 || eccentricity >= 1.0 || sqrt_a <= 0.0) {
        throw std::invalid_argument("Invalid Galileo orbit parameters");
    }
    const auto toe_ns = std::llround(toe_s * kNanosecondsPerSecond);
    if (toe_ns >= kNanosecondsPerGpsWeek) {
        throw std::invalid_argument("Galileo TOE rounds outside its reported week");
    }
    const auto toe = GnssTime::from_week_tow(week, toe_ns);
    if (std::abs(static_cast<std::int64_t>(week) - toc.week_tow().week) > 1 ||
        std::abs(toe.difference_seconds(toc)) > kSecondsPerWeek) {
        throw std::invalid_argument("Galileo TOE full week inconsistent with TOC calendar");
    }
    const auto data_sources = static_cast<std::uint16_t>(integer(at(5, 1), 0, 1023));
    if (rinex4_message) {
        const bool expected_ok = (*rinex4_message == "INAV" && gnss::galileo_inav_clock(data_sources)) ||
                                 (*rinex4_message == "FNAV" && gnss::galileo_fnav_clock(data_sources));
        if (!expected_ok) {
            throw std::invalid_argument("Galileo RINEX 4 message type inconsistent with data sources");
        }
    }
    /* All negative RINEX SISA values indicate NAPA (No Accuracy Prediction Available). */
    std::optional<double> sisa = optional_real(field(rows[6], 4, 19));
    if (sisa && *sisa < 0.0) {
        sisa.reset();
    }
    const auto sv_health = static_cast<std::uint16_t>(integer(at(6, 1), 0, 511));
    const auto bgd_e5a = galileo_bgd(field(rows[6], 42, 19));
    const auto bgd_e5b = galileo_bgd(field(rows[6], 61, 19));

    auto transmission_s = optional_real(field(rows[7], 4, 19));
    if (transmission_s && is_unknown_sentinel(*transmission_s)) {
        transmission_s.reset();
    }
    std::optional<GnssTime> transmission;
    if (transmission_s) {
        if (*transmission_s < -kSecondsPerWeek || *transmission_s >= 2 * kSecondsPerWeek) {
            throw std::invalid_argument("Galileo message transmission time outside adjusted week range");
        }
        transmission = GnssTime::from_week_tow(week, 0).add_ns(
            std::llround(*transmission_s * kNanosecondsPerSecond));
    }
    return GalileoEphemeris{
        {Constellation::Galileo, static_cast<std::uint16_t>(prn)}, toc, toe, week, toe_s,
        real(field(first, 23, 19)), real(field(first, 42, 19)), real(field(first, 61, 19)),
        static_cast<std::uint16_t>(integer(at(1, 0), 0, 1023)),
        at(1, 1), at(1, 2), at(1, 3), at(2, 0), eccentricity, at(2, 2), sqrt_a,
        at(3, 1), at(3, 2), at(3, 3), at(4, 0), at(4, 1), at(4, 2), at(4, 3), at(5, 0),
        data_sources, sisa, sv_health, bgd_e5a, bgd_e5b,
        transmission_s, transmission, source_id, source_line};
}

/**
 * @brief Parse an optional BeiDou TGD1 or TGD2 group delay in seconds.
 * @param value Fixed-width RINEX field.
 * @return Delay in seconds, or nullopt when blank or sentinel-encoded.
 * @throws std::invalid_argument For malformed values or delays outside the 10-bit broadcast range.
 * @see BDS-SIS-ICD-B1I-3.0, Table 5-6.
 */
std::optional<double> beidou_tgd(std::string_view value) {
    const auto parsed = optional_real(value);
    if (!parsed || is_unknown_sentinel(*parsed)) {
        return std::nullopt;
    }
    if (!gnss::beidou_valid_tgd(parsed)) {
        throw std::invalid_argument("BeiDou TGD outside broadcast range");
    }
    return parsed;
}

/**
 * @brief Decode one BeiDou D1 or D2 record using the RINEX 3/4 Table A14/A26 layout.
 * @param rows First eight data lines, excluding any RINEX 4 marker.
 * @param rinex4_message Optional RINEX 4 message tag ("D1" or "D2") to cross-check GEO/MEO identity.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Parsed BeiDou broadcast parameters with GPST-converted toc/toe/transmission epochs.
 * @throws std::exception On invalid required fields, D1/D2 mismatch or invalid BDT time.
 */
BeidouEphemeris decode_beidou(const NavRows& rows,
                              std::optional<std::string_view> rinex4_message,
                              const std::string& source_id, std::uint64_t source_line) {
    const auto& first = rows[0];
    if (first.size() < 23 || first[0] != 'C') {
        throw std::invalid_argument("Expected BeiDou epoch line");
    }
    const auto prn = decimal(field(first, 1, 2), 1, 63);
    const SatelliteId satellite{Constellation::Beidou, static_cast<std::uint16_t>(prn)};
    if (rinex4_message) {
        const bool is_geo = gnss::beidou_is_geo(satellite);
        const bool expected_ok = (*rinex4_message == "D2" && is_geo) ||
                                 (*rinex4_message == "D1" && !is_geo);
        if (!expected_ok) {
            throw std::invalid_argument("BeiDou RINEX 4 message type inconsistent with satellite orbit class");
        }
    }
    /* RINEX BeiDou Toc is in BDT calendar; convert to exact GPST via +14 s. */
    const auto toc_bdt = calendar_gpst(first);
    if (toc_bdt.week_tow().week < gnss::kBdtWeekOffset) {
        throw std::invalid_argument("BeiDou TOC precedes BDT origin");
    }
    const auto toc = toc_bdt.add_ns(gnss::kBdtToGpstOffsetNs);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const int bdt_week = integer(at(5, 2), 0, 15250 - static_cast<int>(gnss::kBdtWeekOffset));
    const double toe_bdt_s = at(3, 0);
    const double eccentricity = at(2, 1);
    const double sqrt_a = at(2, 3);
    if (toe_bdt_s < 0.0 || toe_bdt_s >= kSecondsPerWeek ||
        eccentricity < 0.0 || eccentricity >= 1.0 || sqrt_a <= 0.0) {
        throw std::invalid_argument("Invalid BeiDou orbit parameters");
    }
    const auto toe_bdt_ns = std::llround(toe_bdt_s * kNanosecondsPerSecond);
    if (toe_bdt_ns >= kNanosecondsPerGpsWeek) {
        throw std::invalid_argument("BeiDou TOE rounds outside its reported BDT week");
    }
    const std::int64_t toe_gps_grid_week = static_cast<std::int64_t>(bdt_week) + gnss::kBdtWeekOffset;
    const auto toe_bdt = GnssTime::from_week_tow(toe_gps_grid_week, toe_bdt_ns);
    if (std::abs(toe_gps_grid_week - toc_bdt.week_tow().week) > 1 ||
        std::abs(toe_bdt.difference_seconds(toc_bdt)) > kSecondsPerWeek) {
        throw std::invalid_argument("BeiDou TOE BDT week inconsistent with TOC calendar");
    }
    const auto toe = toe_bdt.add_ns(gnss::kBdtToGpstOffsetNs);

    const double accuracy = at(6, 0);
    if (accuracy < 0.0) {
        throw std::invalid_argument("Negative BeiDou SV accuracy");
    }
    /* RINEX 3.05/gfzrnx converters may emit multi-bit unhealthy BDS health flags (e.g. 4); Oracle still requires sat_h1 == 0. */
    const auto sat_h1 = static_cast<std::uint8_t>(integer(at(6, 1), 0, 255));
    const auto tgd1 = beidou_tgd(field(rows[6], 42, 19));
    const auto tgd2 = beidou_tgd(field(rows[6], 61, 19));

    auto transmission_bdt_s = optional_real(field(rows[7], 4, 19));
    if (transmission_bdt_s && is_unknown_sentinel(*transmission_bdt_s)) {
        transmission_bdt_s.reset();
    }
    std::optional<GnssTime> transmission;
    if (transmission_bdt_s) {
        if (*transmission_bdt_s < -kSecondsPerWeek || *transmission_bdt_s >= 2 * kSecondsPerWeek) {
            throw std::invalid_argument("BeiDou message transmission time outside adjusted BDT week range");
        }
        transmission = GnssTime::from_week_tow(toe_gps_grid_week, 0).add_ns(
            std::llround(*transmission_bdt_s * kNanosecondsPerSecond) + gnss::kBdtToGpstOffsetNs);
    }
    std::optional<std::uint16_t> aodc;
    if (const auto raw_aodc = optional_real(field(rows[7], 23, 19))) {
        aodc = static_cast<std::uint16_t>(integer(*raw_aodc, 0, 31));
    }
    return BeidouEphemeris{
        satellite, toc, toe, bdt_week, toe_bdt_s,
        real(field(first, 23, 19)), real(field(first, 42, 19)), real(field(first, 61, 19)),
        static_cast<std::uint16_t>(integer(at(1, 0), 0, 31)),
        at(1, 1), at(1, 2), at(1, 3), at(2, 0), eccentricity, at(2, 2), sqrt_a,
        at(3, 1), at(3, 2), at(3, 3), at(4, 0), at(4, 1), at(4, 2), at(4, 3), at(5, 0),
        accuracy, sat_h1, tgd1, tgd2, aodc,
        transmission_bdt_s, transmission, source_id, source_line};
}

/**
 * @brief Parse an optional BeiDou CNAV group delay in seconds.
 * @param value Fixed-width RINEX field.
 * @return Delay in seconds, or nullopt when blank or sentinel-encoded.
 * @throws std::invalid_argument For malformed or out-of-range values.
 */
std::optional<double> beidou_cnav_delay(std::string_view value) {
    const auto parsed = optional_real(value);
    if (!parsed || is_unknown_sentinel(*parsed)) {
        return std::nullopt;
    }
    if (!gnss::beidou_valid_cnav_delay(parsed)) {
        throw std::invalid_argument("BeiDou CNAV delay outside broadcast range");
    }
    return parsed;
}

/**
 * @brief Decode one BeiDou CNAV-2 record from the B2a navigation message.
 * @param rows Ten data lines, excluding the RINEX 4 marker.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Parsed CNAV-2 parameters with GPST-converted epochs.
 * @throws std::exception On invalid fields or BDT time.
 * @see RINEX 4.02 Table A25 and BDS-SIS-ICD-B2a-1.0.
 */
BeidouCnav2Ephemeris decode_beidou_cnav2(const NavRows& rows, const std::string& source_id,
                                         std::uint64_t source_line) {
    const auto& first = rows[0];
    if (first.size() < 23 || first[0] != 'C') {
        throw std::invalid_argument("Expected BeiDou CNAV-2 epoch line");
    }
    const auto prn = decimal(field(first, 1, 2), 1, 63);
    const SatelliteId satellite{Constellation::Beidou, static_cast<std::uint16_t>(prn)};
    const auto toc_bdt = calendar_gpst(first);
    if (toc_bdt.week_tow().week < gnss::kBdtWeekOffset) {
        throw std::invalid_argument("BeiDou CNAV-2 TOC precedes BDT origin");
    }
    const auto toc = toc_bdt.add_ns(gnss::kBdtToGpstOffsetNs);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const double toe_bdt_s = at(3, 0);
    const double eccentricity = at(2, 1);
    const double sqrt_a0 = at(2, 3);
    if (toe_bdt_s < 0.0 || toe_bdt_s >= kSecondsPerWeek ||
        eccentricity < 0.0 || eccentricity >= 1.0 || sqrt_a0 <= 0.0) {
        throw std::invalid_argument("Invalid BeiDou CNAV-2 orbit parameters");
    }
    const auto toe_bdt_ns = std::llround(toe_bdt_s * kNanosecondsPerSecond);
    if (toe_bdt_ns >= kNanosecondsPerGpsWeek) {
        throw std::invalid_argument("BeiDou CNAV-2 TOE rounds outside its BDT week");
    }
    std::int64_t bdt_week = toc_bdt.week_tow().week - gnss::kBdtWeekOffset;
    auto toe_bdt = GnssTime::from_week_tow(toc_bdt.week_tow().week, toe_bdt_ns);
    const double toc_tow =
        static_cast<double>(toc_bdt.week_tow().tow_ns) / kNanosecondsPerSecond;
    if (toe_bdt_s - toc_tow > kSecondsPerWeek / 2) {
        toe_bdt = toe_bdt.add_ns(-kSecondsPerWeek * kNanosecondsPerSecond);
        --bdt_week;
    } else if (toc_tow - toe_bdt_s > kSecondsPerWeek / 2) {
        toe_bdt = toe_bdt.add_ns(kSecondsPerWeek * kNanosecondsPerSecond);
        ++bdt_week;
    }
    const auto toe = toe_bdt.add_ns(gnss::kBdtToGpstOffsetNs);
    const auto sat_type = static_cast<std::uint8_t>(integer(at(5, 2), 0, 3));
    const auto health = static_cast<std::uint8_t>(integer(at(8, 1), 0, 3));
    auto transmission_bdt_s = optional_real(field(rows[9], 4, 19));
    if (transmission_bdt_s && is_unknown_sentinel(*transmission_bdt_s)) {
        transmission_bdt_s.reset();
    }
    std::optional<GnssTime> transmission;
    if (transmission_bdt_s) {
        if (*transmission_bdt_s < -kSecondsPerWeek || *transmission_bdt_s >= 2 * kSecondsPerWeek) {
            throw std::invalid_argument("BeiDou CNAV-2 transmission time outside adjusted BDT week range");
        }
        transmission = GnssTime::from_week_tow(toe_bdt.week_tow().week, 0).add_ns(
            std::llround(*transmission_bdt_s * kNanosecondsPerSecond) + gnss::kBdtToGpstOffsetNs);
    }
    return BeidouCnav2Ephemeris{
        satellite, toc, toe, bdt_week, toe_bdt_s,
        real(field(first, 23, 19)), real(field(first, 42, 19)), real(field(first, 61, 19)),
        at(1, 0), at(1, 1), at(1, 2), at(1, 3),
        at(2, 0), eccentricity, at(2, 2), sqrt_a0,
        at(3, 1), at(3, 2), at(3, 3), at(4, 0), at(4, 1), at(4, 2), at(4, 3),
        at(5, 0), at(5, 1), sat_type, at(5, 3), health,
        beidou_cnav_delay(field(rows[7], 23, 19)),
        beidou_cnav_delay(field(rows[7], 42, 19)),
        beidou_cnav_delay(field(rows[7], 61, 19)),
        transmission_bdt_s, transmission, source_id, source_line};
}

/**
 * @brief Decode one GLONASS FDMA broadcast record and convert its UTC epoch to GPST.
 * @param rows Four or five data lines.
 * @param leap_seconds GPS-UTC leap seconds from the navigation header.
 * @param source_id Input identity.
 * @param source_line One-based first data line.
 * @return Parsed GLONASS state in PZ-90 units converted to SI.
 * @throws std::exception On invalid fields or missing leap seconds.
 * @see RINEX 4.02 Table A15 and GLONASS ICD 5.1.
 */
GlonassEphemeris decode_glonass(const NavRows& rows, int leap_seconds,
                               const std::string& source_id, std::uint64_t source_line) {
    const auto& first = rows[0];
    if (first.size() < 23 || first[0] != 'R') {
        throw std::invalid_argument("Expected GLONASS epoch line");
    }
    const auto slot = decimal(field(first, 1, 2), 1, 31);
    const auto toc = calendar_gpst(first).add_ns(
        static_cast<std::int64_t>(leap_seconds) * kNanosecondsPerSecond);
    const auto at = [&rows](std::size_t row, std::size_t column) {
        return real(field(rows[row], 4 + 19 * column, 19));
    };
    const int channel = integer(at(2, 3), -7, 13);
    const auto health = static_cast<std::uint8_t>(integer(at(1, 3), 0, 1));
    return GlonassEphemeris{
        {Constellation::Glonass, static_cast<std::uint16_t>(slot)},
        toc, toc, leap_seconds,
        real(field(first, 23, 19)), real(field(first, 42, 19)),
        Eigen::Vector3d(at(1, 0), at(2, 0), at(3, 0)) * 1000.0,
        Eigen::Vector3d(at(1, 1), at(2, 1), at(3, 1)) * 1000.0,
        Eigen::Vector3d(at(1, 2), at(2, 2), at(3, 2)) * 1000.0,
        health, channel, toc, source_id, source_line};
}

/**
 * @brief Determine the number of data rows in a known RINEX 3 satellite record.
 * @param system RINEX constellation code.
 * @param version RINEX file version.
 * @return Number of rows including the first epoch row.
 * @throws std::invalid_argument For an unknown constellation.
 */
std::size_t record_rows(char system, const std::string& version) {
    switch (system) {
        case 'G': case 'E': case 'C': case 'J': case 'I': return 8;
        case 'R': return version == "3.05" ? 5 : 4;
        case 'S': return 4;
        default: throw std::invalid_argument("Unknown RINEX 3 constellation");
    }
}

/**
 * @brief Read exactly the remaining lines of a fixed-length navigation record.
 * @param stream Input stream.
 * @param number In/out one-based line counter.
 * @param rows Output row storage; first row is already present.
 * @param count Total expected rows, from one through ten.
 * @param modern Whether modern GPS optional bias rows may be entirely blank.
 * @throws std::exception For truncation, invalid row boundaries or I/O failure.
 */
void read_rows(std::istream& stream, std::uint64_t& number,
               NavRows& rows, std::size_t count, bool modern = false) {
    for (std::size_t i = 1; i < count; ++i) {
        if (!read_line(stream, rows[i], number)) {
            throw std::invalid_argument("Truncated RINEX navigation record");
        }
        const bool optional_bias_row = modern && (i == 7 || (count == 10 && i == 8));
        check_continuation(rows[i], i + 1 == count || optional_bias_row);
    }
}

}

/**
 * @brief Read GPS (LNAV, CNAV, CNAV-2), Galileo (I/NAV, F/NAV), and BeiDou (D1, D2) ephemerides from a supported RINEX navigation stream.
 * @param stream Input stream positioned at the first header line.
 * @param source_id Nonempty input provenance identifier.
 * @return Header lines, decoded GPS, Galileo and BeiDou records in file order within each collection, and skipped count.
 * @throws std::runtime_error With source/line context on malformed input or I/O failure.
 * @note GPS LNAV/CNAV/CNAV-2, Galileo INAV/FNAV and BeiDou D1/D2 are decoded. RINEX 3 other known constellation records are
 * skipped by version-dependent row count; RINEX 4 unsupported records are skipped by record marker.
 * @see IGS RINEX 3.05 Tables A6/A8/A14 and RINEX 4.02 Tables A9–A11/A18/A26.
 */
RinexNavData read_rinex_nav(std::istream& stream, const std::string& source_id) {
    std::uint64_t number = 0;
    try {
        if (source_id.empty()) {
            throw std::invalid_argument("RINEX source identity must not be empty");
        }
        std::string line;
        if (!read_line(stream, line, number) ||
            trim(field(line, 60, 20)) != "RINEX VERSION / TYPE" ||
            line.size() < 41 || line[20] != 'N') {
            throw std::invalid_argument("Expected RINEX navigation version/type header");
        }
        RinexNavData result{};
        result.version = std::string(trim(field(line, 0, 9)));
        result.file_system = line[40];
        if (std::string_view("GREJCISM").find(result.file_system) == std::string_view::npos) {
            throw std::invalid_argument("Unsupported RINEX file system");
        }
        const bool v3 = result.version == "3.04" || result.version == "3.05";
        const bool v4 = result.version == "4.00" || result.version == "4.01" ||
                        result.version == "4.02";
        if (!v3 && !v4) {
            throw std::invalid_argument("Unsupported RINEX navigation version");
        }
        result.header_lines.push_back(line);
        bool end_header = false;
        while (read_line(stream, line, number)) {
            result.header_lines.push_back(line);
            if (trim(field(line, 60, 20)) == "LEAP SECONDS") {
                result.leap_seconds = integer(real(field(line, 0, 6)), 0, 128);
            }
            if (trim(field(line, 60, 20)) == "END OF HEADER") {
                end_header = true;
                break;
            }
        }
        if (!end_header) {
            throw std::invalid_argument("Missing RINEX END OF HEADER");
        }
        bool available = read_line(stream, line, number);
        while (available) {
            if (trim(line).empty()) {
                available = read_line(stream, line, number);
                continue;
            }
            NavRows rows;
            if (v3) {
                if (line.size() < 3) {
                    throw std::invalid_argument("Truncated RINEX 3 epoch line");
                }
                const char system = line[0];
                if (result.file_system != 'M' && result.file_system != system) {
                    throw std::invalid_argument("Record constellation differs from file header");
                }
                const auto count = record_rows(system, result.version);
                const auto start = number;
                rows[0] = line;
                read_rows(stream, number, rows, count);
                if (system == 'G') {
                    result.gps_lnav.push_back(decode_gps(rows, source_id, start));
                } else if (system == 'E') {
                    result.galileo.push_back(decode_galileo(rows, std::nullopt, source_id, start));
                } else if (system == 'C') {
                    result.beidou.push_back(decode_beidou(rows, std::nullopt, source_id, start));
                } else if (system == 'J') {
                    result.qzss_lnav.push_back(decode_gps(rows, source_id, start));
                } else if (system == 'R' && result.leap_seconds) {
                    result.glonass.push_back(
                        decode_glonass(rows, *result.leap_seconds, source_id, start));
                } else {
                    ++result.skipped_records;
                }
                available = read_line(stream, line, number);
            } else {
                if (line[0] != '>') {
                    throw std::invalid_argument("Expected RINEX 4 record marker");
                }
                std::istringstream marker(line.substr(1));
                marker.imbue(std::locale::classic());
                std::string type, satellite, message, subtype;
                if (!(marker >> type >> satellite >> message) ||
                    (satellite.size() != 3 && (type == "EPH" || satellite.size() != 1))) {
                    throw std::invalid_argument("Malformed RINEX 4 record marker");
                }
                if (type == "EPH" && result.file_system != 'M' &&
                    satellite[0] != result.file_system) {
                    throw std::invalid_argument("Record constellation differs from file header");
                }
                const bool gps = type == "EPH" && satellite[0] == 'G';
                const bool gps_lnav = gps && message == "LNAV";
                const bool gps_modern = gps && (message == "CNAV" || message == "CNV2");
                const bool gal_eph = type == "EPH" && satellite[0] == 'E' &&
                                     (message == "INAV" || message == "FNAV");
                const bool bds_eph = type == "EPH" && satellite[0] == 'C' &&
                                     (message == "D1" || message == "D2");
                const bool bds_cnav2 = type == "EPH" && satellite[0] == 'C' && message == "CNV2";
                const bool qzss_lnav = type == "EPH" && satellite[0] == 'J' && message == "LNAV";
                const bool qzss_modern = type == "EPH" && satellite[0] == 'J' &&
                                         (message == "CNAV" || message == "CNV2");
                const bool glo_eph = type == "EPH" && satellite[0] == 'R' && message == "FDMA";
                if (gps_lnav || gps_modern || gal_eph || bds_eph || bds_cnav2 ||
                    qzss_lnav || qzss_modern || glo_eph) {
                    if (marker >> subtype) {
                        throw std::invalid_argument("Unexpected ephemeris subtype");
                    }
                    if (!read_line(stream, rows[0], number) ||
                        rows[0].compare(0, 3, satellite) != 0) {
                        throw std::invalid_argument("RINEX 4 marker/epoch satellite mismatch");
                    }
                    const auto start = number;
                    if (gps_lnav) {
                        read_rows(stream, number, rows, 8);
                        result.gps_lnav.push_back(decode_gps(rows, source_id, start));
                    } else if (gal_eph) {
                        read_rows(stream, number, rows, 8);
                        result.galileo.push_back(decode_galileo(rows, message, source_id, start));
                    } else if (bds_eph) {
                        read_rows(stream, number, rows, 8);
                        result.beidou.push_back(decode_beidou(rows, message, source_id, start));
                    } else if (bds_cnav2) {
                        read_rows(stream, number, rows, 10, true);
                        result.beidou_cnav2.push_back(decode_beidou_cnav2(rows, source_id, start));
                    } else if (qzss_lnav) {
                        read_rows(stream, number, rows, 8);
                        result.qzss_lnav.push_back(decode_gps(rows, source_id, start));
                    } else if (glo_eph) {
                        read_rows(stream, number, rows, 5);
                        if (result.leap_seconds) {
                            result.glonass.push_back(
                                decode_glonass(rows, *result.leap_seconds, source_id, start));
                        } else {
                            ++result.skipped_records;
                        }
                    } else if (gps_modern || qzss_modern) {
                        const auto family = message == "CNAV" ? GpsCnavMessage::Cnav :
                                                               GpsCnavMessage::Cnav2;
                        read_rows(stream, number, rows, family == GpsCnavMessage::Cnav ? 9 : 10, true);
                        auto modern = decode_modern_gps(rows, family, result.version, source_id, start);
                        if (qzss_modern) {
                            result.qzss_cnav.push_back(std::move(modern));
                        } else {
                            result.gps_cnav.push_back(std::move(modern));
                        }
                    } else {
                        throw std::invalid_argument("Unhandled supported RINEX 4 ephemeris");
                    }
                    available = read_line(stream, line, number);
                } else {
                    bool body_seen = false;
                    while ((available = read_line(stream, line, number)) &&
                           (line.empty() || line[0] != '>')) {
                        body_seen |= !trim(line).empty();
                    }
                    if (!body_seen) {
                        throw std::invalid_argument("Empty RINEX 4 navigation record");
                    }
                    ++result.skipped_records;
                }
            }
        }
        return result;
    } catch (const std::exception& error) {
        throw std::runtime_error(source_id + ":" + std::to_string(number) + ": " + error.what());
    }
}

}
