#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/math/atlas.hpp"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace navref::gnss {

/* GPS broadcast Klobuchar ionosphere coefficients in IS-GPS-200 units.
 * alpha terms are seconds, seconds/semicircle, seconds/semicircle^2 and
 * seconds/semicircle^3. beta terms are the corresponding period coefficients. */
struct KlobucharCoefficients {
    std::array<double, 4> alpha_s{};
    std::array<double, 4> beta_s{};
};

/**
 * @brief Validate finite Klobuchar broadcast coefficients.
 * @param coefficients GPS alpha/beta ionosphere parameters.
 * @return True when every coefficient is finite.
 */
[[nodiscard]] bool valid_klobuchar_coefficients(
    const KlobucharCoefficients& coefficients) noexcept;

/**
 * @brief Evaluate the GPS Klobuchar slant L1 ionosphere delay.
 * @param receiver WGS84 geodetic receiver position.
 * @param azimuth_rad Reception-epoch azimuth clockwise from north, in radians.
 * @param elevation_rad Reception-epoch elevation above the horizon, in radians.
 * @param time Physical reception GPST.
 * @param coefficients Broadcast Klobuchar alpha/beta parameters.
 * @return Slant L1 group delay in metres, or absence outside the model domain.
 * @note Uses the IS-GPS-200 thin-shell Klobuchar mapping. Night-time delay is
 * the mapped 5 ns vertical floor. No rate is inferred.
 * @see Mathematical Reference, broadcast Klobuchar ionosphere.
 */
[[nodiscard]] std::optional<double> klobuchar_delay_l1_m(
    const atlas::GeodeticPosition& receiver,
    double azimuth_rad,
    double elevation_rad,
    GnssTime time,
    const KlobucharCoefficients& coefficients) noexcept;

/**
 * @brief Parse GPS Klobuchar coefficients from RINEX navigation header lines.
 * @param header_lines Complete RINEX header records, including END OF HEADER.
 * @return GPSA/GPSB coefficients when both records are present and finite.
 * @note Missing ionosphere records return absence; malformed GPSA/GPSB records
 * also return absence rather than inventing default coefficients.
 */
[[nodiscard]] std::optional<KlobucharCoefficients> parse_rinex_gps_klobuchar(
    const std::vector<std::string>& header_lines) noexcept;

}
