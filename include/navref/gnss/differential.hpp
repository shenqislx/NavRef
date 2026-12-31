#pragma once

#include "navref/core/observations.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <optional>
#include <vector>

namespace navref::gnss {

enum class EpochMatchStatus {
    Matched,
    UnresolvedTime,
    NoCandidate,
    AgeExceeded,
    Ambiguous
};

struct EpochMatchPolicy {
    double max_age_s{0.5};
};

struct EpochMatch {
    EpochMatchStatus status{EpochMatchStatus::NoCandidate};
    std::optional<std::size_t> base_index;
    std::optional<double> age_s;
    std::optional<GnssEpoch> base_epoch;
};

/**
 * @brief Illustrative undifferenced noise used when a receiver sigma is absent.
 * @note These defaults are engineering placeholders, not calibrated base-station performance.
 */
struct DifferentialNoisePolicy {
    double default_code_sigma_m{0.30};
    double default_phase_sigma_cycles{0.01};
    double default_doppler_sigma_hz{0.10};
    double cn0_reference_dbhz{45.0};
    bool scale_with_cn0{true};
};

struct SingleDifference {
    SatelliteId satellite;
    SignalId signal{SignalId::Unknown};
    std::optional<int> frequency_channel;
    ScalarMeasurement pseudorange_m;
    ScalarMeasurement carrier_phase_cycles;
    ScalarMeasurement doppler_hz;
    PhaseTracking rover_tracking;
    PhaseTracking base_tracking;
};

struct SingleDifferenceEpoch {
    std::optional<GnssTime> rover_time;
    std::optional<GnssTime> base_time;
    double age_s{0.0};
    std::vector<SingleDifference> observations;
    std::optional<Eigen::MatrixXd> covariance;
};

struct DoubleDifference {
    SatelliteId satellite;
    SatelliteId reference;
    SignalId signal{SignalId::Unknown};
    std::optional<int> frequency_channel;
    ScalarMeasurement pseudorange_m;
    ScalarMeasurement carrier_phase_cycles;
    ScalarMeasurement doppler_hz;
    PhaseTracking rover_tracking;
    PhaseTracking base_tracking;
    PhaseTracking reference_rover_tracking;
    PhaseTracking reference_base_tracking;
};

struct DoubleDifferenceEpoch {
    std::optional<GnssTime> rover_time;
    std::optional<GnssTime> base_time;
    SatelliteId reference;
    SignalId signal{SignalId::Unknown};
    std::vector<DoubleDifference> observations;
    std::optional<Eigen::MatrixXd> covariance;
};

/**
 * @brief Transform a measurement vector and full covariance by a differencing matrix.
 * @param matrix Differencing matrix A.
 * @param measurements Stacked undifferenced or single-difference measurements.
 * @param covariance Full covariance of those measurements.
 * @return Pair of A y and A R A^T.
 */
struct DifferencedMeasurements {
    Eigen::VectorXd values;
    Eigen::MatrixXd covariance;
};

/**
 * @brief Merge base fragments that share one resolved GPST into a single epoch.
 * @param epochs Per-constellation or otherwise split base epochs.
 * @return Epochs ordered by first appearance of each resolved time.
 */
[[nodiscard]] std::vector<GnssEpoch> merge_same_time_epochs(const std::vector<GnssEpoch>& epochs);

/**
 * @brief Select the nearest resolved base epoch for one rover epoch.
 * @param rover Rover epoch with resolved GPST.
 * @param base_epochs Candidate base epochs.
 * @param policy Maximum absolute age.
 * @return Match status, merged-base index, rover-minus-base age and merged epoch.
 */
[[nodiscard]] EpochMatch match_base_epoch(const GnssEpoch& rover,
                                         const std::vector<GnssEpoch>& base_epochs,
                                         const EpochMatchPolicy& policy = {});

/**
 * @brief Form rover-minus-base single differences for common satellite/signal pairs.
 * @param rover Rover epoch.
 * @param base Matched base epoch.
 * @param noise Fallback undifferenced noise when a standard deviation is absent.
 * @return Single-difference epoch with a diagonal covariance of the usable rows.
 */
[[nodiscard]] SingleDifferenceEpoch form_single_differences(
    const GnssEpoch& rover, const GnssEpoch& base, const DifferentialNoisePolicy& noise = {});

/**
 * @brief Form target-minus-reference double differences within one signal group.
 * @param single Single-difference epoch.
 * @param reference Reference satellite.
 * @param signal Common signal identity.
 * @return Double-difference epoch.
 */
[[nodiscard]] DoubleDifferenceEpoch form_double_differences(
    const SingleDifferenceEpoch& single, SatelliteId reference, SignalId signal);

/**
 * @brief Apply y_d = A y and R_d = A R A^T.
 * @param matrix Differencing matrix.
 * @param measurements Measurement vector.
 * @param covariance Full measurement covariance.
 * @return Differenced values and covariance.
 */
[[nodiscard]] DifferencedMeasurements transform_differenced_measurements(
    const Eigen::MatrixXd& matrix, const Eigen::VectorXd& measurements,
    const Eigen::MatrixXd& covariance);

}
