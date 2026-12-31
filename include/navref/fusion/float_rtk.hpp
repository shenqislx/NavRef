#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/gnss/differential.hpp"
#include "navref/gnss/oracle.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <optional>
#include <vector>

namespace navref::fusion {

enum class FloatRtkStatus {
    Success,
    InvalidInput,
    NoBaseMatch,
    InsufficientObservations,
    GeometryFailure,
    EstimationFailure,
    NonConvergence
};

struct FloatRtkPolicy {
    gnss::EpochMatchPolicy match;
    gnss::DifferentialNoisePolicy noise;
    estimation::WlsPolicy wls;
    double min_elevation_rad{0.17453292519943295};
    std::size_t max_iterations{12};
    double position_tolerance_m{1e-4};
    bool enable_code{true};
    bool enable_phase{true};
    bool include_glonass{false};
};

struct FloatRtkInput {
    GnssEpoch rover;
    std::vector<GnssEpoch> base_epochs;
    Eigen::Vector3d base_position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d rover_seed_ecef_m{Eigen::Vector3d::Zero()};
};

struct FloatAmbiguityState {
    SatelliteId satellite;
    SatelliteId reference;
    SignalId signal{SignalId::Unknown};
    double ambiguity_cycles{0.0};
    std::optional<double> sigma_cycles;
};

struct FloatRtkResult {
    FloatRtkStatus status{FloatRtkStatus::InvalidInput};
    std::optional<Eigen::Vector3d> position_ecef_m;
    std::optional<Eigen::Matrix3d> position_covariance_m2;
    std::vector<FloatAmbiguityState> ambiguities;
    std::size_t code_rows{0};
    std::size_t phase_rows{0};
    std::optional<double> age_s;
    std::optional<estimation::WlsStatus> estimation_status;
};

/**
 * @brief Solve one GNSS-only float RTK epoch from rover and base observations.
 * @param input Rover epoch, base candidates, known base ARP and rover seed.
 * @param oracle Broadcast ephemeris index.
 * @param policy Match, noise, elevation and iteration settings.
 * @return Float position, optional float ambiguities and status.
 */
[[nodiscard]] FloatRtkResult solve_float_rtk_epoch(const FloatRtkInput& input,
                                                  const gnss::Oracle& oracle,
                                                  const FloatRtkPolicy& policy = {});

}
