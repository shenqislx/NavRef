#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/signal_id.hpp"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>
#include <utility>

namespace navref::gnss {

struct PreciseOrbitSample {
    GnssTime time;
    std::optional<Eigen::Vector3d> position_ecef_m;
    bool maneuver;
    bool predicted;
    bool clock_event;
    std::string source_id;
    std::array<std::optional<double>,3> position_sigma_m{};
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
    std::string orbit_type;
    std::vector<std::string> declared_satellites;
};

struct ClockReferenceGroup {
    std::optional<GnssTime> first;
    std::optional<GnssTime> last;
    std::vector<std::string> references;
};

struct ClockMetadata {
    std::string analysis_center;
    std::vector<std::string> observation_types;
    std::vector<std::string> dcbs_applied;
    std::vector<std::string> pcvs_applied;
    std::vector<ClockReferenceGroup> reference_groups;
};

struct ClockData {
    std::string source_id;
    bool assumed_gps_time;
    std::vector<std::string> header;
    std::map<SatelliteId, std::vector<PreciseClockSample>> satellites;
    ClockMetadata metadata;
};

struct PreciseInterpolationPolicy {
    std::size_t orbit_nodes{11};
    double max_orbit_gap_s{900};
    double max_clock_gap_s{30};
    double max_clock_jump_s{1e-7};
    bool rotate_orbit_nodes{true};
    double max_clock_prediction_residual_s{5e-9};
    double overlap_position_tolerance_m{0.01};
    double overlap_clock_tolerance_s{1e-9};
    double max_orbit_seam_residual_m{0.25};
};

/* A nonempty ID is an explicit caller attestation of a homogeneous product
 * series, including product class, frame, antenna/clock datum and daily alignment.
 * Header checks and numerical checks are necessary, not sufficient. */
struct ClockDatum {
    std::string datum_id;
    std::string reference1;
    std::string reference2;
    std::string product_family;
};

struct CompatibleProductSet {
    std::string id;
    bool allow_cross_file_clock{false};
    std::optional<ClockDatum> clock_datum{};
};

enum class PreciseStatus {
    Success, MissingSatellite, OutsideCoverage, InsufficientNodes,
    Gap, InvalidOrbit, PredictedOrbit, Maneuver, ClockEvent, ClockJump,
    NumericalFailure, IncompatibleProducts, ClockReferenceBoundary
};

/* A local polynomial lock, valid only with the same immutable product series.
 * Node identities are epoch/source pairs in interpolation order. */
struct OrbitInterpolationContext {
    SatelliteId satellite;
    std::string product_set_id;
    bool rotated;
    std::vector<std::pair<GnssTime,std::string>> nodes;
};

struct PreciseOrbit {
    Eigen::Vector3d position_ecef_m;
    Eigen::Vector3d velocity_ecef_mps;
    Eigen::Vector3d acceleration_ecef_mps2;
    GnssTime first_epoch;
    GnssTime last_epoch;
    std::string source_id;
    std::string frame;
    std::vector<std::string> source_ids;
    std::array<std::optional<double>,3> node_sigma_max_m{};
    std::optional<OrbitInterpolationContext> interpolation_context;
};

struct PreciseClock {
    double bias_s;
    std::optional<double> drift_sps;
    std::optional<double> sigma_indicator_s;
    GnssTime first_epoch;
    GnssTime last_epoch;
    std::string source_id;
    std::vector<std::string> source_ids;
    SatelliteId satellite{};
    std::optional<GnssTime> query_time{};
    std::optional<ClockDatum> datum{};
};

struct PreciseOrbitResult {
    PreciseStatus status;
    std::optional<PreciseOrbit> orbit;
};

struct PreciseClockResult {
    PreciseStatus status;
    PreciseStatus drift_status;
    std::optional<PreciseClock> clock;
};

struct PreciseStateResult {
    PreciseStatus orbit_status;
    PreciseStatus clock_status;
    std::optional<PreciseOrbit> orbit;
    std::optional<PreciseClock> clock;
    PreciseStatus clock_drift_status;
};

class PreciseProducts {
public:
    PreciseProducts(std::vector<Sp3Data> orbits, std::vector<ClockData> clocks,
                    PreciseInterpolationPolicy policy = {},
                    CompatibleProductSet compatibility = {});

    [[nodiscard]] PreciseOrbitResult evaluate_orbit(SatelliteId satellite, GnssTime time,
        const std::optional<OrbitInterpolationContext>& context = std::nullopt) const;
    [[nodiscard]] PreciseClockResult evaluate_clock(SatelliteId satellite, GnssTime time) const;
    [[nodiscard]] PreciseStateResult evaluate(SatelliteId satellite, GnssTime time) const;
    [[nodiscard]] PreciseStatus clock_continuity(SatelliteId satellite,
        GnssTime first, GnssTime last) const;

private:
    std::vector<Sp3Data> orbits_;
    std::vector<ClockData> clocks_;
    PreciseInterpolationPolicy policy_;
    CompatibleProductSet compatibility_;
    std::map<SatelliteId, std::vector<PreciseOrbitSample>> orbit_index_;
    std::map<SatelliteId, std::vector<PreciseClockSample>> clock_index_;
};

}
