#pragma once

#include "navref/gnss/beidou_cnav2_ephemeris.hpp"
#include "navref/gnss/beidou_ephemeris.hpp"
#include "navref/gnss/galileo_ephemeris.hpp"
#include "navref/gnss/glonass_ephemeris.hpp"
#include "navref/gnss/gps_cnav_ephemeris.hpp"
#include "navref/gnss/gps_lnav_ephemeris.hpp"

#include <cstdint>
#include <istream>
#include <optional>
#include <string>
#include <vector>

namespace navref::io {

struct RinexNavData {
    std::string version;
    char file_system;
    std::vector<std::string> header_lines;
    std::vector<gnss::GpsLnavEphemeris> gps_lnav;
    std::vector<gnss::GpsCnavEphemeris> gps_cnav;
    std::vector<gnss::GalileoEphemeris> galileo;
    std::vector<gnss::BeidouEphemeris> beidou;
    std::vector<gnss::GpsLnavEphemeris> qzss_lnav;
    std::vector<gnss::GpsCnavEphemeris> qzss_cnav;
    std::vector<gnss::BeidouCnav2Ephemeris> beidou_cnav2;
    std::vector<gnss::GlonassEphemeris> glonass;
    std::optional<int> leap_seconds;
    std::uint64_t skipped_records{0};
};

[[nodiscard]] RinexNavData read_rinex_nav(std::istream& stream, const std::string& source_id);

}
