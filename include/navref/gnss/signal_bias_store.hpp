#pragma once

#include "navref/gnss/oracle.hpp"

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

#ifndef NAVREF_BYPASS_GPS_L5_HEALTH
#define NAVREF_BYPASS_GPS_L5_HEALTH 1
#endif

namespace navref::gnss {

enum class SignalHealth { Unknown, Healthy, Unhealthy };

struct SignalBiasPolicy {
    double l5_bias_max_age_s{86400.0};
    double l5_health_max_age_s{7200.0};
    EphemerisAvailability availability{EphemerisAvailability::ReportedTransmission};
    /* Admit GPS L5 even when the CNAV L5 health bit is set. The alert flag still
     * marks the report Unhealthy. Default follows NAVREF_BYPASS_GPS_L5_HEALTH. */
    bool bypass_gps_l5_health{NAVREF_BYPASS_GPS_L5_HEALTH != 0};
};

struct L5BiasRecord {
    SatelliteId satellite;
    SignalId signal;
    GpsCnavMessage message;
    GnssTime toc;
    std::optional<GnssTime> transmission_time;
    double isc_s;
    std::optional<double> modern_tgd_s;
    std::string source_id;
    std::uint64_t source_line;
};

enum class CodeBiasConvention { L1TgdOnly, L5TgdAndIsc };

struct GpsCodeBias {
    CodeBiasConvention convention;
    double predicted_range_bias_m;
    double orbit_tgd_s;
    std::optional<L5BiasRecord> l5;
    std::optional<double> modern_minus_orbit_tgd_s;
};

class SignalBiasStore {
public:
    explicit SignalBiasStore(const std::vector<GpsCnavEphemeris>& modern);

    [[nodiscard]] SignalHealth l5_health(
        SatelliteId satellite, GnssTime time, GnssTime available_at,
        const SignalBiasPolicy& policy = {}) const;

    [[nodiscard]] std::optional<L5BiasRecord> select_l5(
        SatelliteId satellite, SignalId signal, GnssTime time, GnssTime available_at,
        const SignalBiasPolicy& policy = {}) const;

private:
    struct Metadata {
        GpsCnavMessage message;
        GnssTime toc;
        std::optional<GnssTime> transmission_time;
        std::uint8_t sv_health;
        std::optional<std::uint8_t> flags;
        std::optional<double> tgd_s;
        std::optional<double> isc_l5i5_s;
        std::optional<double> isc_l5q5_s;
        std::string source_id;
        std::uint64_t source_line;
    };

    std::map<SatelliteId, std::vector<Metadata>> records_;
};

[[nodiscard]] std::optional<GpsCodeBias> gps_code_bias(
    const GpsBroadcastEphemeris& orbit, SignalId signal,
    const std::optional<L5BiasRecord>& l5 = std::nullopt);

[[nodiscard]] std::optional<double> galileo_code_bias_m(
    const GalileoEphemeris& orbit, SignalId signal);

[[nodiscard]] std::optional<double> beidou_code_bias_m(
    const BeidouEphemeris& orbit, SignalId signal);

[[nodiscard]] std::optional<double> beidou_cnav2_code_bias_m(
    const BeidouCnav2Ephemeris& orbit, SignalId signal);

}
