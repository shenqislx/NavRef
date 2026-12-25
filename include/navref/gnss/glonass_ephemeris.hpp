#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cstdint>
#include <optional>
#include <string>

#include <Eigen/Core>

namespace navref::gnss {

struct GlonassEphemeris {
    SatelliteId satellite;
    /* Clock epoch converted from the RINEX UTC tag to GPST with the file leap seconds. */
    GnssTime toc;
    GnssTime toe;
    int leap_seconds{0};
    /* RINEX SV clock bias, already stored as -TauN in seconds. */
    double clock_bias_s;
    /* Relative frequency bias GammaN in s/s. */
    double relative_frequency_bias;
    Eigen::Vector3d position_pz90_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d velocity_pz90_mps{Eigen::Vector3d::Zero()};
    Eigen::Vector3d acceleration_pz90_mps2{Eigen::Vector3d::Zero()};
    std::uint8_t health{1};
    int frequency_channel{0};
    std::optional<GnssTime> transmission_time;
    std::string source_id;
    std::uint64_t source_line;
};

/**
 * @brief Check whether a GLONASS FDMA record can support a catalog signal.
 * @param ephemeris GLONASS broadcast record.
 * @param signal Requested signal.
 * @return True for a healthy G1 or G2 C/A record with a valid channel.
 */
[[nodiscard]] inline bool glonass_record_compatible(
    const GlonassEphemeris& ephemeris, SignalId signal) noexcept {
    if (ephemeris.health != 0u || ephemeris.frequency_channel < -7 ||
        ephemeris.frequency_channel > 6) {
        return false;
    }
    return signal == SignalId::GlonassG1Ca || signal == SignalId::GlonassG2Ca;
}

}
