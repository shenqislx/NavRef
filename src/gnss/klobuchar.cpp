#include "navref/gnss/klobuchar.hpp"

#include "navref/core/signal_id.hpp"
#include "navref/math/physical_constants.hpp"

#include <cmath>
#include <sstream>
#include <string_view>

namespace navref::gnss {
namespace {

constexpr double kHalfPi = 0.5 * kPi;
constexpr double kNightVerticalDelayS = 5.0e-9;

/** @brief Trim ASCII whitespace from a header field.
 * @param s Input text.
 * @return Trimmed view. */
std::string_view trim_view(std::string_view s) {
    const auto first = s.find_first_not_of(" \t\r");
    if (first == std::string_view::npos) {
        return {};
    }
    return s.substr(first, s.find_last_not_of(" \t\r") - first + 1);
}

/** @brief Parse one finite floating-point token.
 * @param token Numeric text, allowing Fortran D exponents.
 * @return Parsed value, or absence on failure. */
std::optional<double> parse_real(std::string token) {
    for (char& c : token) {
        if (c == 'D' || c == 'd') {
            c = 'E';
        }
    }
    std::istringstream in(token);
    double value = 0.0;
    if (!(in >> value) || !in.eof() || !std::isfinite(value)) {
        return std::nullopt;
    }
    return value;
}

/** @brief Convert a GPS week-time of week into seconds of day.
 * @param time Physical GPST.
 * @return Seconds of GPS day in [0, 86400). */
double gps_seconds_of_day(GnssTime time) noexcept {
    const auto tow_ns = time.week_tow().tow_ns;
    const auto day_ns = tow_ns % (86400LL * kNanosecondsPerSecond);
    return static_cast<double>(day_ns) * 1.0e-9;
}

}

/**
 * @brief Validate finite Klobuchar broadcast coefficients.
 * @param coefficients GPS alpha/beta ionosphere parameters.
 * @return True when every coefficient is finite.
 */
bool valid_klobuchar_coefficients(const KlobucharCoefficients& coefficients) noexcept {
    for (double value : coefficients.alpha_s) {
        if (!std::isfinite(value)) {
            return false;
        }
    }
    for (double value : coefficients.beta_s) {
        if (!std::isfinite(value)) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Evaluate the GPS Klobuchar slant L1 ionosphere delay.
 * @param receiver WGS84 geodetic receiver position.
 * @param azimuth_rad Reception-epoch azimuth clockwise from north, in radians.
 * @param elevation_rad Reception-epoch elevation above the horizon, in radians.
 * @param time Physical reception GPST.
 * @param coefficients Broadcast Klobuchar alpha/beta parameters.
 * @return Slant L1 group delay in metres, or absence outside the model domain.
 */
std::optional<double> klobuchar_delay_l1_m(
    const atlas::GeodeticPosition& receiver,
    double azimuth_rad,
    double elevation_rad,
    GnssTime time,
    const KlobucharCoefficients& coefficients) noexcept {
    if (!valid_klobuchar_coefficients(coefficients) ||
        !std::isfinite(receiver.latitude_rad) || !std::isfinite(receiver.longitude_rad) ||
        std::abs(receiver.latitude_rad) > kHalfPi || std::abs(receiver.longitude_rad) > kPi ||
        !std::isfinite(azimuth_rad) || !std::isfinite(elevation_rad) ||
        elevation_rad <= 0.0 || elevation_rad > kHalfPi) {
        return std::nullopt;
    }
    const double lat_sc = receiver.latitude_rad / kPi;
    const double lon_sc = receiver.longitude_rad / kPi;
    const double az_sc = azimuth_rad / kPi;
    const double el_sc = elevation_rad / kPi;
    const double psi = 0.0137 / (el_sc + 0.11) - 0.022;
    double lat_i = lat_sc + psi * std::cos(az_sc * kPi);
    if (lat_i > 0.416) {
        lat_i = 0.416;
    } else if (lat_i < -0.416) {
        lat_i = -0.416;
    }
    const double lon_i = lon_sc + psi * std::sin(az_sc * kPi) / std::cos(lat_i * kPi);
    const double lat_m = lat_i + 0.064 * std::cos((lon_i - 1.617) * kPi);
    double local_time = 43200.0 * lon_i + gps_seconds_of_day(time);
    local_time = std::fmod(local_time, 86400.0);
    if (local_time < 0.0) {
        local_time += 86400.0;
    }
    const double mapping = 1.0 + 16.0 * std::pow(0.53 - el_sc, 3);
    double period = coefficients.beta_s[0] + coefficients.beta_s[1] * lat_m +
                    coefficients.beta_s[2] * lat_m * lat_m +
                    coefficients.beta_s[3] * lat_m * lat_m * lat_m;
    if (period < 72000.0) {
        period = 72000.0;
    }
    double amplitude = coefficients.alpha_s[0] + coefficients.alpha_s[1] * lat_m +
                       coefficients.alpha_s[2] * lat_m * lat_m +
                       coefficients.alpha_s[3] * lat_m * lat_m * lat_m;
    if (amplitude < 0.0) {
        amplitude = 0.0;
    }
    const double phase = 2.0 * kPi * (local_time - 50400.0) / period;
    const double vertical_s = std::abs(phase) < 1.57
        ? kNightVerticalDelayS + amplitude * (1.0 - phase * phase / 2.0 +
                                              phase * phase * phase * phase / 24.0)
        : kNightVerticalDelayS;
    const double delay_m = kSpeedOfLightMps * mapping * vertical_s;
    if (!std::isfinite(delay_m) || delay_m < 0.0) {
        return std::nullopt;
    }
    return delay_m;
}

/**
 * @brief Parse GPS Klobuchar coefficients from RINEX navigation header lines.
 * @param header_lines Complete RINEX header records, including END OF HEADER.
 * @return GPSA/GPSB coefficients when both records are present and finite.
 */
std::optional<KlobucharCoefficients> parse_rinex_gps_klobuchar(
    const std::vector<std::string>& header_lines) noexcept {
    std::optional<std::array<double, 4>> alpha;
    std::optional<std::array<double, 4>> beta;
    for (const auto& line : header_lines) {
        if (line.size() < 60) {
            continue;
        }
        const auto tag = trim_view(std::string_view(line).substr(60));
        if (tag != "IONOSPHERIC CORR") {
            continue;
        }
        const auto body = trim_view(std::string_view(line).substr(0, 60));
        if (body.size() < 4) {
            return std::nullopt;
        }
        const auto kind = body.substr(0, 4);
        if (kind != "GPSA" && kind != "GPSB") {
            continue;
        }
        std::istringstream in{std::string(body.substr(4))};
        std::array<double, 4> values{};
        for (double& value : values) {
            std::string token;
            if (!(in >> token)) {
                return std::nullopt;
            }
            const auto parsed = parse_real(token);
            if (!parsed) {
                return std::nullopt;
            }
            value = *parsed;
        }
        if (kind == "GPSA") {
            alpha = values;
        } else {
            beta = values;
        }
    }
    if (!alpha || !beta) {
        return std::nullopt;
    }
    KlobucharCoefficients coefficients{*alpha, *beta};
    if (!valid_klobuchar_coefficients(coefficients)) {
        return std::nullopt;
    }
    return coefficients;
}

}
