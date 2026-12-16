#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cmath>
#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

/* BDT epoch (2006-01-01 00:00:00 UTC) equals GPS week 1356, TOW 14 s. */
inline constexpr std::int64_t kBdtWeekOffset = 1356;
inline constexpr std::int64_t kBdtToGpstOffsetS = 14;
inline constexpr std::int64_t kBdtToGpstOffsetNs = kBdtToGpstOffsetS * kNanosecondsPerSecond;

/* BDS-SIS-ICD-B1I-3.0 Table 5-6: 10-bit signed TGD1/TGD2 with LSB 0.1 ns. */
inline constexpr double kBeidouTgdMinS = -512.0e-10;
inline constexpr double kBeidouTgdMaxS = 511.0e-10;
inline constexpr double kBeidouTgdToleranceS = 1e-18;

struct BeidouEphemeris {
    SatelliteId satellite;
    /* Clock and orbit reference epochs converted to exact GPST (BDT + 14 s). */
    GnssTime toc;
    GnssTime toe;
    /* Native RINEX BDT week (GPS week - 1356) and BDT seconds of week in [0, 604800). */
    std::int64_t bdt_week;
    double toe_bdt_s;
    double af0_s;
    double af1_sps;
    double af2_sps2;
    std::uint16_t aode;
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
    double sv_accuracy_m;
    std::uint8_t sat_h1;
    std::optional<double> tgd1_s;
    std::optional<double> tgd2_s;
    std::optional<std::uint16_t> aodc;
    std::optional<double> transmission_time_bdt_s;
    /* Reported message transmission instant converted to exact GPST (BDT + 14 s). */
    std::optional<GnssTime> transmission_time;
    std::string source_id;
    std::uint64_t source_line;
};

/**
 * @brief Identify BeiDou GEO satellites (PRNs C01-C05 and C59-C63) requiring D2/GEO ECEF rotation.
 * @param satellite Satellite identity.
 * @return True for BeiDou GEO PRNs 1-5 or 59-63.
 * @see BDS-SIS-ICD-B1I-3.0, Section 5.2.4.11, Table 5-11.
 */
[[nodiscard]] inline bool beidou_is_geo(SatelliteId satellite) noexcept {
    return satellite.constellation == Constellation::Beidou &&
           ((satellite.number >= 1 && satellite.number <= 5) ||
            (satellite.number >= 59 && satellite.number <= 63));
}

/**
 * @brief Validate that a BeiDou broadcast group delay is finite and within the 10-bit signed broadcast range.
 * @param tgd_s Optional TGD1 or TGD2 in seconds.
 * @return True if present, finite and within [-51.2 ns, +51.1 ns] (within decimal rounding tolerance).
 */
[[nodiscard]] inline bool beidou_valid_tgd(const std::optional<double>& tgd_s) noexcept {
    return tgd_s && std::isfinite(*tgd_s) &&
           *tgd_s >= kBeidouTgdMinS - kBeidouTgdToleranceS &&
           *tgd_s <= kBeidouTgdMaxS + kBeidouTgdToleranceS;
}

/**
 * @brief Check whether a BeiDou D1/D2 broadcast record is eligible for a catalog signal.
 * @param ephemeris BeiDou broadcast record.
 * @param signal Requested BeiDou signal.
 * @return True if SatH1 is zero and the signal is supported by D1/D2 (B1I or B3I).
 * @note B1I TGD1 availability is checked separately for code rows so missing TGD1 does not
 * invalidate Doppler or phase observations.
 */
[[nodiscard]] inline bool beidou_record_compatible(
    const BeidouEphemeris& ephemeris, SignalId signal) noexcept {
    if (ephemeris.sat_h1 != 0u) {
        return false;
    }
    return signal == SignalId::BeidouB1I || signal == SignalId::BeidouB3I;
}

}
