#include "navref/fusion/float_rtk.hpp"

#include "navref/gnss/observation_model.hpp"

#include <cmath>
#include <map>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace navref::fusion {
namespace {

constexpr double kHalfPi = 1.57079632679489661923;

/**
 * @brief Check whether a signal belongs to the first CDMA float-RTK baseline.
 * @param signal Signal identity.
 * @param include_glonass Whether GLONASS FDMA is enabled.
 * @return True for supported GPS, Galileo, BeiDou, or optional GLONASS signals.
 */
bool supported_rtk_signal(SignalId signal, bool include_glonass) {
    switch (signal) {
        case SignalId::GpsL1Ca:
        case SignalId::GpsL5Q:
        case SignalId::GalileoE1C:
        case SignalId::GalileoE5aQ:
        case SignalId::BeidouB1I:
        case SignalId::BeidouB2aPilot:
            return true;
        case SignalId::GlonassG1Ca:
        case SignalId::GlonassG2Ca:
            return include_glonass;
        default:
            return false;
    }
}

/**
 * @brief Compute a geocentric elevation angle.
 * @param receiver Receiver ECEF position.
 * @param satellite Satellite ECEF position.
 * @return Elevation in radians.
 */
double elevation_rad(const Eigen::Vector3d& receiver, const Eigen::Vector3d& satellite) {
    const Eigen::Vector3d los = satellite - receiver;
    const double los_norm = los.norm();
    const double receiver_norm = receiver.norm();
    if (!(los_norm > 0.0) || !(receiver_norm > 0.0)) {
        return -kHalfPi;
    }
    const double sine = los.dot(receiver) / (los_norm * receiver_norm);
    return std::asin(std::max(-1.0, std::min(1.0, sine)));
}

struct RangePrediction {
    double range_m{0.0};
    Eigen::Vector3d satellite_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d position_gradient{Eigen::Vector3d::Zero()};
};

/**
 * @brief Predict one undifferenced geometric range including satellite clock.
 * @param oracle Broadcast index.
 * @param observation Observation identity.
 * @param reception_time Reception GPST.
 * @param position Receiver ECEF position.
 * @return Range in metres and satellite position, or absence.
 */
std::optional<RangePrediction> predict_range(const gnss::Oracle& oracle,
                                             const GnssObservation& observation,
                                             GnssTime reception_time,
                                             const Eigen::Vector3d& position) {
    const auto ephemeris = oracle.select_for_signal(observation.satellite, observation.signal,
                                                    reception_time, reception_time);
    if (!ephemeris) {
        return std::nullopt;
    }
    gnss::AntennaKinematics antenna;
    antenna.position_ecef_m = position;
    antenna.velocity_ecef_mps = Eigen::Vector3d::Zero();
    const auto geometry = gnss::solve_gps_geometry(*ephemeris, reception_time, antenna);
    if (!geometry.geometry) {
        return std::nullopt;
    }
    const auto& link = *geometry.geometry;
    const double drift = link.satellite.clock_drift_sps;
    const double fraction =
        reception_time.difference_seconds(link.satellite.time) - link.transit_time_s;
    RangePrediction prediction;
    prediction.range_m =
        link.range_m - kSpeedOfLightMps * (link.satellite.clock_bias_s + drift * fraction);
    prediction.satellite_ecef_m = link.satellite_position_at_reception_ecef_m;
    prediction.position_gradient = (1.0 + drift) * link.range_position_gradient;
    return prediction;
}

struct LinkKey {
    Constellation constellation{Constellation::Unknown};
    std::uint16_t satellite{0};
    SignalId signal{SignalId::Unknown};

    /**
     * @brief Order link keys by constellation, satellite and signal.
     * @param other Other key.
     * @return True if this key precedes the other.
     */
    bool operator<(const LinkKey& other) const {
        return std::tie(constellation, satellite, signal) <
               std::tie(other.constellation, other.satellite, other.signal);
    }
};

struct SignalGroup {
    Constellation constellation{Constellation::Unknown};
    SignalId signal{SignalId::Unknown};

    /**
     * @brief Order signal groups by constellation and signal.
     * @param other Other group.
     * @return True if this group precedes the other.
     */
    bool operator<(const SignalGroup& other) const {
        return std::tie(constellation, signal) < std::tie(other.constellation, other.signal);
    }
};

struct AmbiguityKey {
    Constellation constellation{Constellation::Unknown};
    std::uint16_t satellite{0};
    SignalId signal{SignalId::Unknown};

    /**
     * @brief Order ambiguity keys by constellation, satellite and signal.
     * @param other Other key.
     * @return True if this key precedes the other.
     */
    bool operator<(const AmbiguityKey& other) const {
        return std::tie(constellation, satellite, signal) <
               std::tie(other.constellation, other.satellite, other.signal);
    }
};

/**
 * @brief Report whether a single-difference row can serve as a reference.
 * @param row Single-difference observation.
 * @param policy Code and phase enable flags.
 * @param require_complete True to require every enabled observable.
 * @return True when the row has the requested usable measurements.
 */
bool usable_reference(const gnss::SingleDifference& row, const FloatRtkPolicy& policy,
                      bool require_complete) {
    const bool has_code = row.pseudorange_m.usable();
    const bool has_phase = row.carrier_phase_cycles.usable();
    if (require_complete) {
        return (!policy.enable_code || has_code) && (!policy.enable_phase || has_phase);
    }
    return (policy.enable_code && has_code) || (policy.enable_phase && has_phase);
}

/**
 * @brief Remap or reset float ambiguities after a reference-satellite change.
 * @param ambiguity_m Current float ambiguities in metres.
 * @param constellation Constellation of the signal group.
 * @param signal Signal of the group.
 * @param previous_reference Previous reference satellite.
 * @param next_reference Newly selected reference satellite.
 */
void remap_group_ambiguities(std::map<AmbiguityKey, double>& ambiguity_m,
                             Constellation constellation, SignalId signal,
                             SatelliteId previous_reference, SatelliteId next_reference) {
    const AmbiguityKey next_key{constellation, next_reference.number, signal};
    const auto next_found = ambiguity_m.find(next_key);
    std::map<AmbiguityKey, double> remapped;
    if (next_found == ambiguity_m.end()) {
        for (const auto& item : ambiguity_m) {
            if (item.first.constellation != constellation || item.first.signal != signal) {
                remapped[item.first] = item.second;
            }
        }
        ambiguity_m.swap(remapped);
        return;
    }
    const double next_ambiguity_m = next_found->second;
    for (const auto& item : ambiguity_m) {
        if (item.first.constellation != constellation || item.first.signal != signal) {
            remapped[item.first] = item.second;
            continue;
        }
        if (item.first.satellite == next_reference.number) {
            continue;
        }
        remapped[item.first] = item.second - next_ambiguity_m;
    }
    remapped[{constellation, previous_reference.number, signal}] = -next_ambiguity_m;
    ambiguity_m.swap(remapped);
}

struct MeasurementRow {
    Eigen::Vector3d position_jacobian{Eigen::Vector3d::Zero()};
    double residual{0.0};
    int ambiguity_column{-1};
    bool phase{false};
    double wavelength_m{1.0};
    std::uint16_t satellite{0};
};

/**
 * @brief Find the packed covariance index of one double-difference field.
 * @param dual Double-difference epoch.
 * @param satellite Target satellite number.
 * @param field 0 for code, 1 for phase.
 * @return Covariance index or absence.
 */
std::optional<Eigen::Index> covariance_slot(const gnss::DoubleDifferenceEpoch& dual,
                                            std::uint16_t satellite, int field) {
    Eigen::Index index = 0;
    for (const auto& row : dual.observations) {
        const ScalarMeasurement* fields[3] = {&row.pseudorange_m, &row.carrier_phase_cycles,
                                              &row.doppler_hz};
        for (int k = 0; k < 3; ++k) {
            if (!fields[k]->usable()) {
                continue;
            }
            if (row.satellite.number == satellite && k == field) {
                return index;
            }
            ++index;
        }
    }
    return std::nullopt;
}

}

/**
 * @brief Solve one GNSS-only float RTK epoch from rover and base observations.
 * @param input Rover epoch, base candidates, known base ARP and rover seed.
 * @param oracle Broadcast ephemeris index.
 * @param policy Match, noise, elevation and iteration settings.
 * @return Float position, optional float ambiguities and status.
 */
FloatRtkResult solve_float_rtk_epoch(const FloatRtkInput& input, const gnss::Oracle& oracle,
                                    const FloatRtkPolicy& policy) {
    FloatRtkResult result;
    if (!input.rover.measurement_time.resolved() || !input.base_position_ecef_m.allFinite() ||
        !input.rover_seed_ecef_m.allFinite() || input.rover_seed_ecef_m.norm() < 1.0e6 ||
        input.base_position_ecef_m.norm() < 1.0e6 ||
        (!policy.enable_code && !policy.enable_phase) || policy.max_iterations == 0 ||
        !std::isfinite(policy.min_elevation_rad) || !std::isfinite(policy.position_tolerance_m) ||
        policy.position_tolerance_m <= 0.0) {
        return result;
    }
    const auto match = gnss::match_base_epoch(input.rover, input.base_epochs, policy.match);
    result.age_s = match.age_s;
    if (match.status != gnss::EpochMatchStatus::Matched || !match.base_epoch) {
        result.status = FloatRtkStatus::NoBaseMatch;
        return result;
    }
    gnss::SingleDifferenceEpoch single;
    try {
        single = gnss::form_single_differences(input.rover, *match.base_epoch, policy.noise);
    } catch (const std::invalid_argument&) {
        result.status = FloatRtkStatus::InvalidInput;
        return result;
    }

    const GnssTime rover_time = *input.rover.measurement_time.gpst;
    const GnssTime base_time = *match.base_epoch->measurement_time.gpst;
    std::map<LinkKey, const GnssObservation*> rover_obs;
    std::map<LinkKey, const GnssObservation*> base_obs;
    for (const auto& observation : input.rover.observations) {
        rover_obs[{observation.satellite.constellation, observation.satellite.number,
                   observation.signal}] = &observation;
    }
    for (const auto& observation : match.base_epoch->observations) {
        base_obs[{observation.satellite.constellation, observation.satellite.number,
                  observation.signal}] = &observation;
    }

    Eigen::Vector3d position = input.rover_seed_ecef_m;
    std::map<AmbiguityKey, double> ambiguity_m;
    std::map<SignalGroup, SatelliteId> group_reference;
    bool estimated = false;
    bool converged = false;
    for (std::size_t iteration = 0; iteration < policy.max_iterations; ++iteration) {
        std::map<SignalGroup, std::vector<const gnss::SingleDifference*>> groups;
        for (const auto& row : single.observations) {
            if (supported_rtk_signal(row.signal, policy.include_glonass)) {
                groups[{row.satellite.constellation, row.signal}].push_back(&row);
            }
        }

        std::vector<MeasurementRow> rows;
        std::vector<FloatAmbiguityState> ambiguity_meta;
        std::map<AmbiguityKey, int> ambiguity_index;
        std::vector<Eigen::MatrixXd> blocks;
        std::size_t code_rows = 0;
        std::size_t phase_rows = 0;

        for (const auto& group : groups) {
            std::map<std::uint16_t, RangePrediction> rover_pred;
            std::map<std::uint16_t, RangePrediction> base_pred;
            const gnss::SingleDifference* complete_reference = nullptr;
            const gnss::SingleDifference* partial_reference = nullptr;
            double best_complete_elevation = -kHalfPi;
            double best_partial_elevation = -kHalfPi;
            for (const auto* row : group.second) {
                const LinkKey key{row->satellite.constellation, row->satellite.number, row->signal};
                const auto rover_found = rover_obs.find(key);
                const auto base_found = base_obs.find(key);
                if (rover_found == rover_obs.end() || base_found == base_obs.end()) {
                    continue;
                }
                const auto rover_range =
                    predict_range(oracle, *rover_found->second, rover_time, position);
                const auto base_range = predict_range(oracle, *base_found->second, base_time,
                                                      input.base_position_ecef_m);
                if (!rover_range || !base_range) {
                    continue;
                }
                const double elevation = elevation_rad(position, rover_range->satellite_ecef_m);
                if (elevation < policy.min_elevation_rad) {
                    continue;
                }
                rover_pred[row->satellite.number] = *rover_range;
                base_pred[row->satellite.number] = *base_range;
                if (usable_reference(*row, policy, true) && elevation > best_complete_elevation) {
                    complete_reference = row;
                    best_complete_elevation = elevation;
                }
                if (usable_reference(*row, policy, false) && elevation > best_partial_elevation) {
                    partial_reference = row;
                    best_partial_elevation = elevation;
                }
            }
            const gnss::SingleDifference* reference =
                complete_reference != nullptr ? complete_reference : partial_reference;
            if (reference == nullptr) {
                continue;
            }
            const auto previous = group_reference.find(group.first);
            if (previous != group_reference.end() &&
                !(previous->second == reference->satellite)) {
                remap_group_ambiguities(ambiguity_m, group.first.constellation, group.first.signal,
                                        previous->second, reference->satellite);
            }
            group_reference[group.first] = reference->satellite;
            gnss::DoubleDifferenceEpoch dual;
            try {
                dual = gnss::form_double_differences(single, reference->satellite,
                                                     group.first.signal);
            } catch (const std::invalid_argument&) {
                continue;
            }
            const auto wavelength = wavelength_m(group.first.signal, reference->frequency_channel);
            if (!wavelength || !dual.covariance) {
                continue;
            }
            const auto& ref_rover = rover_pred[reference->satellite.number];
            const auto& ref_base = base_pred[reference->satellite.number];
            const double ref_sd_range = ref_rover.range_m - ref_base.range_m;
            const Eigen::Index first_row = static_cast<Eigen::Index>(rows.size());
            std::vector<Eigen::Index> slots;
            std::vector<bool> slot_phase;
            for (const auto& row : dual.observations) {
                if (!rover_pred.count(row.satellite.number) ||
                    !base_pred.count(row.satellite.number)) {
                    continue;
                }
                const auto& target_rover = rover_pred[row.satellite.number];
                const auto& target_base = base_pred[row.satellite.number];
                const double dd_range = (target_rover.range_m - target_base.range_m) - ref_sd_range;
                const Eigen::Vector3d dd_gradient =
                    target_rover.position_gradient - ref_rover.position_gradient;
                if (policy.enable_code && row.pseudorange_m.usable()) {
                    const auto slot = covariance_slot(dual, row.satellite.number, 0);
                    if (!slot) {
                        result.status = FloatRtkStatus::EstimationFailure;
                        return result;
                    }
                    MeasurementRow measurement;
                    measurement.position_jacobian = dd_gradient;
                    measurement.residual = *row.pseudorange_m.value - dd_range;
                    measurement.satellite = row.satellite.number;
                    rows.push_back(measurement);
                    slots.push_back(*slot);
                    slot_phase.push_back(false);
                    ++code_rows;
                }
                if (policy.enable_phase && row.carrier_phase_cycles.usable()) {
                    const auto slot = covariance_slot(dual, row.satellite.number, 1);
                    if (!slot) {
                        result.status = FloatRtkStatus::EstimationFailure;
                        return result;
                    }
                    const AmbiguityKey key{row.satellite.constellation, row.satellite.number,
                                           row.signal};
                    if (!ambiguity_index.count(key)) {
                        ambiguity_index[key] = static_cast<int>(ambiguity_meta.size());
                        FloatAmbiguityState state;
                        state.satellite = row.satellite;
                        state.reference = reference->satellite;
                        state.signal = row.signal;
                        ambiguity_meta.push_back(state);
                        if (!ambiguity_m.count(key)) {
                            ambiguity_m[key] =
                                *wavelength * (*row.carrier_phase_cycles.value) - dd_range;
                        }
                    }
                    MeasurementRow measurement;
                    measurement.position_jacobian = dd_gradient;
                    measurement.residual = *wavelength * (*row.carrier_phase_cycles.value) -
                                           (dd_range + ambiguity_m[key]);
                    measurement.ambiguity_column = ambiguity_index[key];
                    measurement.phase = true;
                    measurement.wavelength_m = *wavelength;
                    measurement.satellite = row.satellite.number;
                    rows.push_back(measurement);
                    slots.push_back(*slot);
                    slot_phase.push_back(true);
                    ++phase_rows;
                }
            }
            const Eigen::Index group_count = static_cast<Eigen::Index>(rows.size()) - first_row;
            if (group_count == 0) {
                continue;
            }
            Eigen::MatrixXd block(group_count, group_count);
            for (Eigen::Index i = 0; i < group_count; ++i) {
                for (Eigen::Index j = 0; j < group_count; ++j) {
                    block(i, j) = (*dual.covariance)(slots[static_cast<std::size_t>(i)],
                                                     slots[static_cast<std::size_t>(j)]);
                    if (slot_phase[static_cast<std::size_t>(i)]) {
                        block(i, j) *= rows[static_cast<std::size_t>(first_row + i)].wavelength_m;
                    }
                    if (slot_phase[static_cast<std::size_t>(j)]) {
                        block(i, j) *= rows[static_cast<std::size_t>(first_row + j)].wavelength_m;
                    }
                }
            }
            blocks.push_back(block);
        }

        const Eigen::Index n_obs = static_cast<Eigen::Index>(rows.size());
        const Eigen::Index n_amb = static_cast<Eigen::Index>(ambiguity_meta.size());
        const Eigen::Index n_state = 3 + n_amb;
        if (n_obs < n_state || n_obs == 0) {
            result.status = FloatRtkStatus::InsufficientObservations;
            result.code_rows = code_rows;
            result.phase_rows = phase_rows;
            return result;
        }
        Eigen::MatrixXd H = Eigen::MatrixXd::Zero(n_obs, n_state);
        Eigen::VectorXd residual(n_obs);
        Eigen::MatrixXd covariance = Eigen::MatrixXd::Zero(n_obs, n_obs);
        Eigen::Index offset = 0;
        for (const auto& block : blocks) {
            covariance.block(offset, offset, block.rows(), block.cols()) = block;
            offset += block.rows();
        }
        if (offset != n_obs) {
            result.status = FloatRtkStatus::EstimationFailure;
            return result;
        }
        for (Eigen::Index i = 0; i < n_obs; ++i) {
            H.block<1, 3>(i, 0) = rows[static_cast<std::size_t>(i)].position_jacobian.transpose();
            residual(i) = rows[static_cast<std::size_t>(i)].residual;
            if (rows[static_cast<std::size_t>(i)].ambiguity_column >= 0) {
                H(i, 3 + rows[static_cast<std::size_t>(i)].ambiguity_column) = 1.0;
            }
        }

        const auto wls = estimation::solve_wls_covariance(H, residual, covariance, policy.wls);
        result.estimation_status = wls.status;
        if (wls.status != estimation::WlsStatus::Success || !wls.increment) {
            result.status = FloatRtkStatus::EstimationFailure;
            result.code_rows = code_rows;
            result.phase_rows = phase_rows;
            return result;
        }
        position += wls.increment->head<3>();
        for (Eigen::Index i = 0; i < n_amb; ++i) {
            const auto& meta = ambiguity_meta[static_cast<std::size_t>(i)];
            ambiguity_m[{meta.satellite.constellation, meta.satellite.number, meta.signal}] +=
                (*wls.increment)(3 + i);
        }
        result.code_rows = code_rows;
        result.phase_rows = phase_rows;
        result.ambiguities = ambiguity_meta;
        if (wls.covariance) {
            result.position_covariance_m2 = wls.covariance->topLeftCorner<3, 3>();
            for (Eigen::Index i = 0; i < n_amb; ++i) {
                auto& state = result.ambiguities[static_cast<std::size_t>(i)];
                const auto wavelength = wavelength_m(state.signal);
                if (!wavelength) {
                    continue;
                }
                state.ambiguity_cycles =
                    ambiguity_m[{state.satellite.constellation, state.satellite.number,
                                 state.signal}] /
                    *wavelength;
                state.sigma_cycles =
                    std::sqrt(std::max(0.0, (*wls.covariance)(3 + i, 3 + i))) / *wavelength;
            }
        }
        estimated = true;
        if (wls.increment->head<3>().norm() <= policy.position_tolerance_m) {
            converged = true;
            break;
        }
    }
    if (!estimated) {
        result.status = FloatRtkStatus::EstimationFailure;
        return result;
    }
    if (!converged) {
        result.status = FloatRtkStatus::NonConvergence;
        return result;
    }
    result.status = FloatRtkStatus::Success;
    result.position_ecef_m = position;
    return result;
}

}
