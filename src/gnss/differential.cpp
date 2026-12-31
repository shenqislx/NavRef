#include "navref/gnss/differential.hpp"

#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace navref::gnss {
namespace {

using ObservationKey = std::tuple<Constellation, std::uint16_t, SignalId, int>;

/**
 * @brief Build a comparable key for one satellite/signal/channel observation.
 * @param observation GNSS observation.
 * @return Key with missing channel stored as zero.
 */
ObservationKey observation_key(const GnssObservation& observation) {
    return {observation.satellite.constellation, observation.satellite.number, observation.signal,
            observation.frequency_channel.value_or(0)};
}

/**
 * @brief Check whether two observations are a compatible differential pair.
 * @param rover Rover observation.
 * @param base Base observation.
 * @return True for the same supported satellite, signal and channel.
 */
bool compatible_pair(const GnssObservation& rover, const GnssObservation& base) {
    if (!rover.has_supported_signal() || !base.has_supported_signal()) {
        return false;
    }
    if (!(rover.satellite == base.satellite) || rover.signal != base.signal) {
        return false;
    }
    if (rover.satellite.constellation == Constellation::Glonass) {
        return rover.frequency_channel && base.frequency_channel &&
               rover.frequency_channel == base.frequency_channel;
    }
    return rover.frequency_channel == base.frequency_channel;
}

/**
 * @brief Check whether a carrier-phase pair can form a continuous difference.
 * @param rover Rover observation.
 * @param base Base observation.
 * @return True when both phases are usable, half-cycles are not unresolved, and
 * neither side reports a cycle slip.
 */
bool phase_pair_usable(const GnssObservation& rover, const GnssObservation& base) {
    if (!rover.carrier_phase_cycles.usable() || !base.carrier_phase_cycles.usable()) {
        return false;
    }
    if ((rover.tracking.half_cycle_resolved && !*rover.tracking.half_cycle_resolved) ||
        (base.tracking.half_cycle_resolved && !*base.tracking.half_cycle_resolved)) {
        return false;
    }
    if ((rover.tracking.cycle_slip && *rover.tracking.cycle_slip) ||
        (base.tracking.cycle_slip && *base.tracking.cycle_slip)) {
        return false;
    }
    return true;
}

/**
 * @brief Check whether a single-difference phase pair can form a double difference.
 * @param target Target single difference.
 * @param reference Reference single difference.
 * @return True when both single-difference phases remain usable.
 */
bool phase_pair_usable(const SingleDifference& target, const SingleDifference& reference) {
    return target.carrier_phase_cycles.usable() && reference.carrier_phase_cycles.usable();
}

/**
 * @brief Validate the fallback noise policy.
 * @param noise Noise policy.
 */
void validate_noise_policy(const DifferentialNoisePolicy& noise) {
    if (!std::isfinite(noise.default_code_sigma_m) || noise.default_code_sigma_m <= 0.0 ||
        !std::isfinite(noise.default_phase_sigma_cycles) ||
        noise.default_phase_sigma_cycles <= 0.0 ||
        !std::isfinite(noise.default_doppler_sigma_hz) || noise.default_doppler_sigma_hz <= 0.0 ||
        !std::isfinite(noise.cn0_reference_dbhz) || noise.cn0_reference_dbhz <= 0.0) {
        throw std::invalid_argument("Differential noise policy requires positive finite defaults");
    }
}

/**
 * @brief Obtain one undifferenced sigma from the receiver report or the fallback model.
 * @param measurement Scalar observation.
 * @param observation Parent observation, used for C/N0.
 * @param fallback Default sigma in the measurement unit.
 * @param noise Fallback policy.
 * @return Positive sigma.
 */
double observable_sigma(const ScalarMeasurement& measurement, const GnssObservation& observation,
                        double fallback, const DifferentialNoisePolicy& noise) {
    if (measurement.has_valid_stddev()) {
        return *measurement.standard_deviation;
    }
    double sigma = fallback;
    if (noise.scale_with_cn0 && observation.cn0_dbhz.usable() &&
        *observation.cn0_dbhz.value > 0.0 && *observation.cn0_dbhz.value <= 80.0) {
        sigma *= std::pow(10.0, (noise.cn0_reference_dbhz - *observation.cn0_dbhz.value) / 20.0);
    }
    return sigma;
}

/**
 * @brief Difference one scalar observable when both sides are usable.
 * @param rover Rover measurement.
 * @param base Base measurement.
 * @param rover_sigma Rover undifferenced sigma.
 * @param base_sigma Base undifferenced sigma.
 * @return Rover-minus-base measurement, or Missing if either side is unusable.
 */
ScalarMeasurement difference_measurement(const ScalarMeasurement& rover,
                                         const ScalarMeasurement& base, double rover_sigma,
                                         double base_sigma) {
    ScalarMeasurement out;
    if (!rover.usable() || !base.usable()) {
        out.status = MeasurementStatus::Missing;
        return out;
    }
    out.value = *rover.value - *base.value;
    out.status = MeasurementStatus::Valid;
    out.standard_deviation = std::sqrt(rover_sigma * rover_sigma + base_sigma * base_sigma);
    return out;
}

/**
 * @brief Difference one already-formed single-difference observable.
 * @param target Target measurement.
 * @param reference Reference measurement.
 * @return Target-minus-reference measurement, or Missing if either side is unusable.
 */
ScalarMeasurement difference_measurement(const ScalarMeasurement& target,
                                         const ScalarMeasurement& reference) {
    ScalarMeasurement out;
    if (!target.usable() || !reference.usable()) {
        out.status = MeasurementStatus::Missing;
        return out;
    }
    out.value = *target.value - *reference.value;
    out.status = MeasurementStatus::Valid;
    if (target.has_valid_stddev() && reference.has_valid_stddev()) {
        const double variance =
            (*target.standard_deviation) * (*target.standard_deviation) +
            (*reference.standard_deviation) * (*reference.standard_deviation);
        out.standard_deviation = std::sqrt(variance);
    }
    return out;
}

/**
 * @brief Collect usable standard deviations for one differenced observable.
 * @param measurement Differenced measurement.
 * @param variances Output variance list.
 * @return True if a positive variance is available.
 */
bool append_variance(const ScalarMeasurement& measurement, std::vector<double>& variances) {
    if (!measurement.usable()) {
        return true;
    }
    if (!measurement.has_valid_stddev()) {
        return false;
    }
    variances.push_back((*measurement.standard_deviation) * (*measurement.standard_deviation));
    return true;
}

/**
 * @brief Append observations from one fragment, rejecting duplicate keys.
 * @param destination Combined epoch.
 * @param fragment Source epoch.
 * @param seen Keys already present.
 */
void append_fragment(GnssEpoch& destination, const GnssEpoch& fragment,
                     std::map<ObservationKey, bool>& seen) {
    for (const auto& observation : fragment.observations) {
        if (observation.has_supported_signal()) {
            const auto key = observation_key(observation);
            if (!seen.emplace(key, true).second) {
                throw std::invalid_argument(
                    "Duplicate satellite/signal observation in merged epoch");
            }
        }
        destination.observations.push_back(observation);
    }
}

}

/**
 * @brief Merge base fragments that share one resolved GPST into a single epoch.
 * @param epochs Per-constellation or otherwise split base epochs.
 * @return Epochs ordered by first appearance of each resolved time.
 */
std::vector<GnssEpoch> merge_same_time_epochs(const std::vector<GnssEpoch>& epochs) {
    std::vector<GnssEpoch> merged;
    std::map<std::int64_t, std::size_t> resolved_index;
    std::map<std::int64_t, std::map<ObservationKey, bool>> seen;
    for (const auto& epoch : epochs) {
        if (!epoch.measurement_time.resolved()) {
            merged.push_back(epoch);
            continue;
        }
        const auto key = epoch.measurement_time.gpst->gpst_ns();
        const auto found = resolved_index.find(key);
        if (found == resolved_index.end()) {
            resolved_index.emplace(key, merged.size());
            GnssEpoch combined = epoch;
            combined.observations.clear();
            append_fragment(combined, epoch, seen[key]);
            merged.push_back(std::move(combined));
            continue;
        }
        auto& destination = merged[found->second];
        if (!destination.receiver_id.empty() && !epoch.receiver_id.empty() &&
            destination.receiver_id != epoch.receiver_id) {
            throw std::invalid_argument("Cannot merge base epochs from different receivers");
        }
        if (destination.receiver_id.empty()) {
            destination.receiver_id = epoch.receiver_id;
        }
        append_fragment(destination, epoch, seen[key]);
    }
    return merged;
}

/**
 * @brief Match one rover epoch to the nearest resolved base epoch.
 * @param rover Rover epoch.
 * @param base_epochs Base epoch candidates.
 * @param policy Age gate.
 * @return Match result.
 */
EpochMatch match_base_epoch(const GnssEpoch& rover, const std::vector<GnssEpoch>& base_epochs,
                            const EpochMatchPolicy& policy) {
    EpochMatch match;
    if (!rover.measurement_time.resolved() || !std::isfinite(policy.max_age_s) ||
        policy.max_age_s < 0.0) {
        match.status = EpochMatchStatus::UnresolvedTime;
        return match;
    }
    const auto merged = merge_same_time_epochs(base_epochs);
    std::optional<std::size_t> best;
    double best_abs = 0.0;
    bool tied = false;
    for (std::size_t i = 0; i < merged.size(); ++i) {
        if (!merged[i].measurement_time.resolved()) {
            continue;
        }
        const double age =
            rover.measurement_time.gpst->difference_seconds(*merged[i].measurement_time.gpst);
        const double abs_age = std::abs(age);
        if (!best || abs_age + 1e-12 < best_abs) {
            best = i;
            best_abs = abs_age;
            tied = false;
        } else if (std::abs(abs_age - best_abs) <= 1e-12) {
            tied = true;
        }
    }
    if (!best) {
        match.status = EpochMatchStatus::NoCandidate;
        return match;
    }
    if (tied) {
        match.status = EpochMatchStatus::Ambiguous;
        return match;
    }
    match.base_index = best;
    match.age_s =
        rover.measurement_time.gpst->difference_seconds(*merged[*best].measurement_time.gpst);
    match.base_epoch = merged[*best];
    if (best_abs > policy.max_age_s) {
        match.status = EpochMatchStatus::AgeExceeded;
        return match;
    }
    match.status = EpochMatchStatus::Matched;
    return match;
}

/**
 * @brief Form rover-minus-base single differences.
 * @param rover Rover epoch.
 * @param base Base epoch.
 * @param noise Fallback undifferenced noise.
 * @return Single-difference epoch.
 */
SingleDifferenceEpoch form_single_differences(const GnssEpoch& rover, const GnssEpoch& base,
                                              const DifferentialNoisePolicy& noise) {
    if (!rover.measurement_time.resolved() || !base.measurement_time.resolved()) {
        throw std::invalid_argument("Single differences require resolved rover and base times");
    }
    validate_noise_policy(noise);
    std::map<ObservationKey, const GnssObservation*> base_index;
    for (const auto& observation : base.observations) {
        if (!observation.has_supported_signal()) {
            continue;
        }
        const auto key = observation_key(observation);
        if (!base_index.emplace(key, &observation).second) {
            throw std::invalid_argument("Duplicate base satellite/signal observation");
        }
    }
    SingleDifferenceEpoch epoch;
    epoch.rover_time = *rover.measurement_time.gpst;
    epoch.base_time = *base.measurement_time.gpst;
    epoch.age_s = epoch.rover_time->difference_seconds(*epoch.base_time);
    std::map<ObservationKey, bool> seen;
    std::vector<double> variances;
    bool covariance_complete = true;
    for (const auto& observation : rover.observations) {
        if (!observation.has_supported_signal()) {
            continue;
        }
        const auto key = observation_key(observation);
        if (!seen.emplace(key, true).second) {
            throw std::invalid_argument("Duplicate rover satellite/signal observation");
        }
        const auto found = base_index.find(key);
        if (found == base_index.end() || !compatible_pair(observation, *found->second)) {
            continue;
        }
        const auto& base_observation = *found->second;
        SingleDifference row;
        row.satellite = observation.satellite;
        row.signal = observation.signal;
        row.frequency_channel = observation.frequency_channel;
        row.rover_tracking = observation.tracking;
        row.base_tracking = base_observation.tracking;
        row.pseudorange_m = difference_measurement(
            observation.pseudorange_m, base_observation.pseudorange_m,
            observable_sigma(observation.pseudorange_m, observation, noise.default_code_sigma_m,
                             noise),
            observable_sigma(base_observation.pseudorange_m, base_observation,
                             noise.default_code_sigma_m, noise));
        if (phase_pair_usable(observation, base_observation)) {
            row.carrier_phase_cycles = difference_measurement(
                observation.carrier_phase_cycles, base_observation.carrier_phase_cycles,
                observable_sigma(observation.carrier_phase_cycles, observation,
                                 noise.default_phase_sigma_cycles, noise),
                observable_sigma(base_observation.carrier_phase_cycles, base_observation,
                                 noise.default_phase_sigma_cycles, noise));
        } else {
            row.carrier_phase_cycles.status = MeasurementStatus::Missing;
        }
        row.doppler_hz = difference_measurement(
            observation.doppler_hz, base_observation.doppler_hz,
            observable_sigma(observation.doppler_hz, observation, noise.default_doppler_sigma_hz,
                             noise),
            observable_sigma(base_observation.doppler_hz, base_observation,
                             noise.default_doppler_sigma_hz, noise));
        if (!row.pseudorange_m.usable() && !row.carrier_phase_cycles.usable() &&
            !row.doppler_hz.usable()) {
            continue;
        }
        covariance_complete = append_variance(row.pseudorange_m, variances) && covariance_complete;
        covariance_complete =
            append_variance(row.carrier_phase_cycles, variances) && covariance_complete;
        covariance_complete = append_variance(row.doppler_hz, variances) && covariance_complete;
        epoch.observations.push_back(std::move(row));
    }
    if (covariance_complete && !variances.empty()) {
        epoch.covariance = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(variances.size()),
                                                 static_cast<Eigen::Index>(variances.size()));
        for (std::size_t i = 0; i < variances.size(); ++i) {
            (*epoch.covariance)(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i)) =
                variances[i];
        }
    }
    return epoch;
}

/**
 * @brief Form double differences against one reference satellite and signal.
 * @param single Single-difference epoch.
 * @param reference Reference satellite.
 * @param signal Common signal.
 * @return Double-difference epoch.
 */
DoubleDifferenceEpoch form_double_differences(const SingleDifferenceEpoch& single,
                                              SatelliteId reference, SignalId signal) {
    if (!reference.valid() || signal == SignalId::Unknown) {
        throw std::invalid_argument("Double differences require a reference satellite and signal");
    }
    const SingleDifference* reference_row = nullptr;
    std::vector<const SingleDifference*> targets;
    for (const auto& row : single.observations) {
        if (row.signal != signal) {
            continue;
        }
        if (row.satellite == reference) {
            if (reference_row != nullptr) {
                throw std::invalid_argument("Duplicate reference single difference");
            }
            reference_row = &row;
        } else if (row.satellite.constellation == reference.constellation) {
            targets.push_back(&row);
        }
    }
    if (reference_row == nullptr) {
        throw std::invalid_argument("Reference satellite is absent from the single differences");
    }
    DoubleDifferenceEpoch epoch;
    epoch.rover_time = single.rover_time;
    epoch.base_time = single.base_time;
    epoch.reference = reference;
    epoch.signal = signal;

    for (const auto* target : targets) {
        if (reference.constellation == Constellation::Glonass &&
            (!target->frequency_channel || !reference_row->frequency_channel ||
             target->frequency_channel != reference_row->frequency_channel)) {
            continue;
        }
        DoubleDifference row;
        row.satellite = target->satellite;
        row.reference = reference;
        row.signal = signal;
        row.frequency_channel = target->frequency_channel;
        row.rover_tracking = target->rover_tracking;
        row.base_tracking = target->base_tracking;
        row.reference_rover_tracking = reference_row->rover_tracking;
        row.reference_base_tracking = reference_row->base_tracking;
        row.pseudorange_m =
            difference_measurement(target->pseudorange_m, reference_row->pseudorange_m);
        if (phase_pair_usable(*target, *reference_row)) {
            row.carrier_phase_cycles = difference_measurement(target->carrier_phase_cycles,
                                                              reference_row->carrier_phase_cycles);
        } else {
            row.carrier_phase_cycles.status = MeasurementStatus::Missing;
        }
        row.doppler_hz = difference_measurement(target->doppler_hz, reference_row->doppler_hz);
        if (!row.pseudorange_m.usable() && !row.carrier_phase_cycles.usable() &&
            !row.doppler_hz.usable()) {
            continue;
        }
        epoch.observations.push_back(std::move(row));
    }

    if (single.covariance && !epoch.observations.empty()) {
        /* Rebuild the usable SD order used by form_single_differences. */
        std::vector<const ScalarMeasurement*> sd_rows;
        for (const auto& row : single.observations) {
            if (row.pseudorange_m.usable()) {
                sd_rows.push_back(&row.pseudorange_m);
            }
            if (row.carrier_phase_cycles.usable()) {
                sd_rows.push_back(&row.carrier_phase_cycles);
            }
            if (row.doppler_hz.usable()) {
                sd_rows.push_back(&row.doppler_hz);
            }
        }
        if (static_cast<Eigen::Index>(sd_rows.size()) != single.covariance->rows()) {
            throw std::invalid_argument("Single-difference covariance size mismatch");
        }
        auto sd_slot = [&](const SingleDifference& row, int kind) -> std::optional<int> {
            int index = 0;
            for (const auto& candidate : single.observations) {
                const ScalarMeasurement* fields[3] = {&candidate.pseudorange_m,
                                                      &candidate.carrier_phase_cycles,
                                                      &candidate.doppler_hz};
                for (int k = 0; k < 3; ++k) {
                    if (!fields[k]->usable()) {
                        continue;
                    }
                    if (&candidate == &row && k == kind) {
                        return index;
                    }
                    ++index;
                }
            }
            return std::nullopt;
        };
        std::vector<std::pair<int, int>> pairs;
        for (const auto& row : epoch.observations) {
            const SingleDifference* target = nullptr;
            for (const auto& candidate : single.observations) {
                if (candidate.satellite == row.satellite && candidate.signal == row.signal) {
                    target = &candidate;
                    break;
                }
            }
            if (target == nullptr) {
                continue;
            }
            const ScalarMeasurement* dd_fields[3] = {&row.pseudorange_m, &row.carrier_phase_cycles,
                                                     &row.doppler_hz};
            for (int kind = 0; kind < 3; ++kind) {
                if (!dd_fields[kind]->usable()) {
                    continue;
                }
                const auto target_slot = sd_slot(*target, kind);
                const auto reference_slot = sd_slot(*reference_row, kind);
                if (!target_slot || !reference_slot) {
                    throw std::invalid_argument("Double-difference covariance mapping failed");
                }
                pairs.push_back({*target_slot, *reference_slot});
            }
        }
        Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(
            static_cast<Eigen::Index>(pairs.size()), single.covariance->rows());
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            matrix(static_cast<Eigen::Index>(i), pairs[i].first) = 1.0;
            matrix(static_cast<Eigen::Index>(i), pairs[i].second) = -1.0;
        }
        Eigen::VectorXd measurements(single.covariance->rows());
        int value_index = 0;
        for (const auto* measurement : sd_rows) {
            measurements(value_index++) = *measurement->value;
        }
        const auto transformed =
            transform_differenced_measurements(matrix, measurements, *single.covariance);
        epoch.covariance = transformed.covariance;
    }
    return epoch;
}

/**
 * @brief Apply a linear differencing transform to values and covariance.
 * @param matrix Differencing matrix.
 * @param measurements Input measurements.
 * @param covariance Input covariance.
 * @return Transformed measurements.
 */
DifferencedMeasurements transform_differenced_measurements(const Eigen::MatrixXd& matrix,
                                                           const Eigen::VectorXd& measurements,
                                                           const Eigen::MatrixXd& covariance) {
    if (matrix.cols() != measurements.size() || covariance.rows() != covariance.cols() ||
        covariance.rows() != measurements.size()) {
        throw std::invalid_argument("Differencing matrix and covariance sizes are inconsistent");
    }
    DifferencedMeasurements out;
    out.values = matrix * measurements;
    out.covariance = matrix * covariance * matrix.transpose();
    return out;
}

}
