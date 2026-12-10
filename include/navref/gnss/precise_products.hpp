#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <Eigen/Core>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace navref::gnss {

struct PreciseOrbitSample {
    GnssTime time;
    std::optional<Eigen::Vector3d> position_ecef_m;
    bool maneuver;
    bool predicted;
    bool clock_event;
    std::string source_id;
};

struct PreciseClockSample {
    GnssTime time;
    double bias_s;
    std::optional<double> sigma_s;
    std::string source_id;
};

struct Sp3Data {
    std::string source_id;
    std::string frame;
    std::string agency;
    double interval_s;
    std::map<SatelliteId, std::vector<PreciseOrbitSample>> satellites;
    std::vector<std::string> header;
};

struct ClockData {
    std::string source_id;
    bool assumed_gps_time;
    std::vector<std::string> header;
    std::map<SatelliteId, std::vector<PreciseClockSample>> satellites;
};

struct PreciseInterpolationPolicy {
    std::size_t orbit_nodes{9};
    double max_orbit_gap_s{900};
    double max_clock_gap_s{30};
    double max_clock_jump_s{1e-7};
};

enum class PreciseStatus {
    Success, MissingSatellite, OutsideCoverage, InsufficientNodes,
    Gap, InvalidOrbit, PredictedOrbit, Maneuver, ClockEvent, ClockJump,
    NumericalFailure
};

struct PreciseOrbit {
    Eigen::Vector3d position_ecef_m;
    Eigen::Vector3d velocity_ecef_mps;
    Eigen::Vector3d acceleration_ecef_mps2;
    GnssTime first_epoch;
    GnssTime last_epoch;
    std::string source_id;
    std::string frame;
};

struct PreciseClock {
    double bias_s;
    double drift_sps;
    std::optional<double> sigma_indicator_s;
    GnssTime first_epoch;
    GnssTime last_epoch;
    std::string source_id;
};

struct PreciseStateResult {
    PreciseStatus orbit_status;
    PreciseStatus clock_status;
    std::optional<PreciseOrbit> orbit;
    std::optional<PreciseClock> clock;
};

class PreciseProducts {
public:
    PreciseProducts(std::vector<Sp3Data> orbits, std::vector<ClockData> clocks,
                    PreciseInterpolationPolicy policy = {});

    [[nodiscard]] PreciseStateResult evaluate(SatelliteId satellite, GnssTime time) const;

private:
    std::vector<Sp3Data> orbits_;
    std::vector<ClockData> clocks_;
    PreciseInterpolationPolicy policy_;
};

}
