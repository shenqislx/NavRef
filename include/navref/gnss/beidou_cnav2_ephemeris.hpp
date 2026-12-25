#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cmath>
#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

/* BDS-SIS-ICD-B2a-1.0 Table 7-6: 12-bit signed TGD/ISC with LSB 2^-34 s. */
inline constexpr double kBeidouCnavDelayMinS = -2048.0 * 0x1p-34;
inline constexpr double kBeidouCnavDelayMaxS = 2047.0 * 0x1p-34;
inline constexpr double kBeidouCnavDelayToleranceS = 1e-18;

struct BeidouCnav2Ephemeris {
    SatelliteId satellite;
    /* Clock and orbit reference epochs converted to exact GPST (BDT + 14 s). */
    GnssTime toc;
    GnssTime toe;
    std::int64_t bdt_week;
    double toe_bdt_s;
    double af0_s;
    double af1_sps;
    double af2_sps2;
    double a_dot_mps;
    double crs_m;
    double delta_n0_radps;
    double m0_rad;
    double cuc_rad;
    double eccentricity;
    double cus_rad;
    double sqrt_a0_sqrt_m;
    double cic_rad;
    double omega0_rad;
    double cis_rad;
    double i0_rad;
    double crc_m;
    double argument_of_perigee_rad;
    double omega_dot_radps;
    double idot_radps;
    double delta_n0_dot_radps2;
    /* 1=GEO, 2=IGSO, 3=MEO. B2a is broadcast by IGSO and MEO only. */
    std::uint8_t sat_type;
    double top_s;
    std::uint8_t health;
    std::optional<double> isc_b2ad_s;
    std::optional<double> tgd_b1cp_s;
    std::optional<double> tgd_b2ap_s;
    std::optional<double> transmission_time_bdt_s;
    std::optional<GnssTime> transmission_time;
    std::string source_id;
    std::uint64_t source_line;
};

/**
 * @brief Validate a BeiDou CNAV group delay or inter-signal correction.
 * @param delay_s Optional delay in seconds.
 * @return True if present, finite and inside the 12-bit broadcast range.
 */
[[nodiscard]] inline bool beidou_valid_cnav_delay(const std::optional<double>& delay_s) noexcept {
    return delay_s && std::isfinite(*delay_s) &&
           *delay_s >= kBeidouCnavDelayMinS - kBeidouCnavDelayToleranceS &&
           *delay_s <= kBeidouCnavDelayMaxS + kBeidouCnavDelayToleranceS;
}

/**
 * @brief Check whether a BeiDou CNAV-2 record can support a catalog signal.
 * @param ephemeris BeiDou CNAV-2 record from the B2a message.
 * @param signal Requested signal.
 * @return True for healthy IGSO/MEO B2a data or pilot.
 */
[[nodiscard]] inline bool beidou_cnav2_record_compatible(
    const BeidouCnav2Ephemeris& ephemeris, SignalId signal) noexcept {
    if (ephemeris.health != 0u || (ephemeris.sat_type != 2u && ephemeris.sat_type != 3u)) {
        return false;
    }
    return signal == SignalId::BeidouB2aData || signal == SignalId::BeidouB2aPilot;
}

}
