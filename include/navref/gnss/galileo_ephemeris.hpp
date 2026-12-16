#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cmath>
#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

struct GalileoEphemeris {
    SatelliteId satellite;
    GnssTime toc;
    GnssTime toe;
    std::int64_t gal_week;
    double toe_s;
    double af0_s;
    double af1_sps;
    double af2_sps2;
    std::uint16_t iod_nav;
    double crs_m;
    double delta_n_radps;
    double m0_rad;
    double cuc_rad;
    double eccentricity;
    double cus_rad;
    double sqrt_a_sqrt_m;
    double cic_rad;
    double omega0_rad;
    double cis_rad;
    double i0_rad;
    double crc_m;
    double argument_of_perigee_rad;
    double omega_dot_radps;
    double idot_radps;
    std::uint16_t data_sources;
    std::optional<double> sisa_m;
    std::uint16_t sv_health;
    std::optional<double> bgd_e5a_e1_s;
    std::optional<double> bgd_e5b_e1_s;
    std::optional<double> transmission_time_s;
    std::optional<GnssTime> transmission_time;
    std::string source_id;
    std::uint64_t source_line;
};

inline constexpr double kGalileoBgdMinS = -512.0 * 0x1p-32;
inline constexpr double kGalileoBgdMaxS = 511.0 * 0x1p-32;
inline constexpr double kGalileoBgdToleranceS = 1e-18;

/**
 * @brief Validate that a Galileo broadcast group delay is finite and within the 10-bit signed broadcast range.
 * @param bgd_s Optional BGD in seconds.
 * @return True if present, finite and within [-512*2^-32, +511*2^-32] s (within decimal rounding tolerance).
 */
[[nodiscard]] inline bool galileo_valid_bgd(const std::optional<double>& bgd_s) noexcept {
    return bgd_s && std::isfinite(*bgd_s) &&
           *bgd_s >= kGalileoBgdMinS - kGalileoBgdToleranceS &&
           *bgd_s <= kGalileoBgdMaxS + kGalileoBgdToleranceS;
}

/**
 * @brief Test whether a Galileo RINEX data-sources bitmask unambiguously carries an I/NAV E1/E5b clock.
 * @param data_sources RINEX Galileo data sources word.
 * @return True if bit 9 (512) is set and bit 8 (256) is clear.
 */
[[nodiscard]] inline bool galileo_inav_clock(std::uint16_t data_sources) noexcept {
    return (data_sources & 512u) != 0u && (data_sources & 256u) == 0u;
}

/**
 * @brief Test whether a Galileo RINEX data-sources bitmask unambiguously carries an F/NAV E1/E5a clock.
 * @param data_sources RINEX Galileo data sources word.
 * @return True if bit 8 (256) is set and bit 9 (512) is clear.
 */
[[nodiscard]] inline bool galileo_fnav_clock(std::uint16_t data_sources) noexcept {
    return (data_sources & 256u) != 0u && (data_sources & 512u) == 0u;
}

/**
 * @brief Check Galileo per-signal broadcast health bits (DVS and HS) for a catalog signal.
 * @param sv_health Nine-bit Galileo health word (E1B bits 0-2, E5a bits 3-5, E5b bits 6-8).
 * @param signal Galileo catalog signal.
 * @return True if the corresponding signal health and data validity bits are all zero.
 */
[[nodiscard]] inline bool galileo_signal_healthy(std::uint16_t sv_health, SignalId signal) noexcept {
    switch (signal) {
        case SignalId::GalileoE1B:
        case SignalId::GalileoE1C:
            return (sv_health & 0x07u) == 0u;
        case SignalId::GalileoE5aI:
        case SignalId::GalileoE5aQ:
            return ((sv_health >> 3u) & 0x07u) == 0u;
        case SignalId::GalileoE5bI:
        case SignalId::GalileoE5bQ:
            return ((sv_health >> 6u) & 0x07u) == 0u;
        default:
            return false;
    }
}

/**
 * @brief Check whether a Galileo broadcast record is compatible with a catalog signal's clock, SISA and health.
 * @param ephemeris Galileo broadcast record.
 * @param signal Requested Galileo signal.
 * @return True if the record supplies an unambiguous clock reference, non-NAPA SISA and healthy status for the signal.
 * @note E1B/E1C require I/NAV because F/NAV does not broadcast E1B health bits. BGD availability is checked
 * separately for code observations so missing BGD does not invalidate Doppler or phase rows.
 */
[[nodiscard]] inline bool galileo_record_compatible(
    const GalileoEphemeris& ephemeris, SignalId signal) noexcept {
    if (!ephemeris.sisa_m || !std::isfinite(*ephemeris.sisa_m) || *ephemeris.sisa_m < 0.0) {
        return false;
    }
    if (!galileo_signal_healthy(ephemeris.sv_health, signal)) {
        return false;
    }
    switch (signal) {
        case SignalId::GalileoE1B:
        case SignalId::GalileoE1C:
        case SignalId::GalileoE5bI:
        case SignalId::GalileoE5bQ:
            return galileo_inav_clock(ephemeris.data_sources);
        case SignalId::GalileoE5aI:
        case SignalId::GalileoE5aQ:
            return galileo_fnav_clock(ephemeris.data_sources);
        default:
            return false;
    }
}

}
