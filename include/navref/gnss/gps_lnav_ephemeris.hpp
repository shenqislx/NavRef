#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

struct GpsLnavEphemeris {
    SatelliteId satellite;
    GnssTime toc;
    GnssTime toe;
    std::int64_t gps_week;
    double toe_s;
    double af0_s;
    double af1_sps;
    double af2_sps2;
    std::uint16_t iode;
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
    std::uint8_t codes_on_l2;
    std::uint8_t l2_p_data_flag;
    double sv_accuracy_m;
    std::uint8_t sv_health;
    double tgd_s;
    std::uint16_t iodc;
    std::optional<double> transmission_time_s;
    std::optional<GnssTime> transmission_time;
    std::optional<double> fit_interval_hours;
    std::string source_id;
    std::uint64_t source_line;
};

}
