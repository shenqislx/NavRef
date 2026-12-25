#pragma once

#include "navref/gnss/beidou_cnav2_ephemeris.hpp"
#include "navref/gnss/beidou_ephemeris.hpp"
#include "navref/gnss/galileo_ephemeris.hpp"
#include "navref/gnss/glonass_ephemeris.hpp"
#include "navref/gnss/gps_cnav_ephemeris.hpp"
#include "navref/gnss/gps_lnav_ephemeris.hpp"

#include <Eigen/Core>

#include <map>
#include <optional>
#include <variant>
#include <vector>

namespace navref::gnss {

inline constexpr double kGpsGravitationalParameterM3ps2 = 3.986005e14;
inline constexpr double kGpsEarthRotationRadps = 7.2921151467e-5;
inline constexpr double kGpsRelativitySPerSqrtM = -4.442807633e-10;
inline constexpr double kGalileoGravitationalParameterM3ps2 = 3.986004418e14;
inline constexpr double kGalileoEarthRotationRadps = 7.2921151467e-5;
inline constexpr double kGalileoRelativitySPerSqrtM = -4.442807309e-10;
inline constexpr double kBeidouGravitationalParameterM3ps2 = 3.986004418e14;
inline constexpr double kBeidouEarthRotationRadps = 7.2921150e-5;
inline constexpr double kBeidouRelativitySPerSqrtM = -4.442807309e-10;

using GpsBroadcastEphemeris =
    std::variant<GpsLnavEphemeris, GpsCnavEphemeris, GalileoEphemeris, BeidouEphemeris,
                 BeidouCnav2Ephemeris, GlonassEphemeris>;
using BroadcastEphemeris = GpsBroadcastEphemeris;

struct SatelliteState {
    SatelliteId satellite;
    GnssTime time;
    Eigen::Vector3d position_ecef_m;
    Eigen::Vector3d velocity_ecef_mps;
    double clock_bias_s;
    double clock_drift_sps;
    double relativistic_bias_s;
    double relativistic_drift_sps;
};

enum class OrbitStatus { Success, InvalidEphemeris, TimeOutsideDomain, NonConvergence };

struct OrbitResult {
    OrbitStatus status;
    std::optional<SatelliteState> state;
};

[[nodiscard]] OrbitResult propagate_gps(const GpsBroadcastEphemeris& ephemeris,
                                        GnssTime time);

enum class EphemerisAvailability { ReportedTransmission, Offline };

struct EphemerisSelectionPolicy {
    double lnav_max_age_s{7200.0};
    double modern_max_age_s{5400.0};
    double galileo_max_age_s{14400.0};
    double beidou_max_age_s{7200.0};
    double max_clock_age_s{7200.0};
    double galileo_max_clock_age_s{14400.0};
    double beidou_max_clock_age_s{7200.0};
    double qzss_max_age_s{7200.0};
    double qzss_max_clock_age_s{7200.0};
    double glonass_max_age_s{1800.0};
    bool allow_cnav_fallback{false};
    EphemerisAvailability availability{EphemerisAvailability::ReportedTransmission};
};

class Oracle {
public:
    Oracle(std::vector<GpsLnavEphemeris> lnav, std::vector<GpsCnavEphemeris> modern,
           std::vector<GalileoEphemeris> galileo = {},
           std::vector<BeidouEphemeris> beidou = {},
           std::vector<GpsLnavEphemeris> qzss_lnav = {},
           std::vector<GpsCnavEphemeris> qzss_cnav = {},
           std::vector<BeidouCnav2Ephemeris> beidou_cnav2 = {},
           std::vector<GlonassEphemeris> glonass = {});

    [[nodiscard]] std::optional<GpsBroadcastEphemeris> select(
        SatelliteId satellite, GnssTime time,
        GnssTime available_at, const EphemerisSelectionPolicy& policy = {}) const;

    [[nodiscard]] std::optional<BroadcastEphemeris> select_for_signal(
        SatelliteId satellite, SignalId signal, GnssTime time,
        GnssTime available_at, const EphemerisSelectionPolicy& policy = {}) const;

private:
    std::map<SatelliteId, std::vector<GpsBroadcastEphemeris>> records_;
};

}
