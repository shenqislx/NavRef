#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

enum class GpsCnavMessage { Cnav, Cnav2 };

struct GpsModernCodeBiases {
    std::optional<double> tgd_s;
    std::optional<double> isc_l1ca_s;
    std::optional<double> isc_l2c_s;
    std::optional<double> isc_l5i5_s;
    std::optional<double> isc_l5q5_s;
    std::optional<double> isc_l1cd_s;
    std::optional<double> isc_l1cp_s;
};

struct GpsCnavEphemeris {
    SatelliteId satellite;
    GpsCnavMessage message;
    GnssTime toc;
    GnssTime toe;
    GnssTime top;
    std::int64_t prediction_week;
    double top_s;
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
    std::int8_t urai_ned0;
    std::uint8_t urai_ned1;
    std::int8_t urai_ed;
    std::uint8_t sv_health; /* CNAV L1/L2/L5 bits or CNAV-2 L1C bit. */
    std::uint8_t urai_ned2;
    GpsModernCodeBiases code_biases;
    std::optional<double> transmission_time_s;
    std::optional<GnssTime> transmission_time;
    std::optional<std::uint8_t> flags;
    std::string source_id;
    std::uint64_t source_line;
};

}
