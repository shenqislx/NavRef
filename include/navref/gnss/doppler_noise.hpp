#pragma once

#include "navref/gnss/stochastic_model.hpp"

namespace navref::gnss {

enum class DopplerNoiseStatus { Success, InvalidInput, BelowElevationMask, MissingTrackingNoise,
    NumericalFailure };

 /** Initial illustrative coefficients in m/s; not calibrated F9K performance. */
struct DopplerTrackingPolicy {
    TrackingNoiseMode mode{TrackingNoiseMode::Hybrid};
    double floor_mps{0.02};
    double receiver_scale{1.0};
    double cn0_reference_dbhz{45.0};
    double cn0_reference_sigma_mps{0.05};
    bool allow_single_source_hybrid{true};
};

/** Range-rate domain residual sigmas, after projection/conversion. */
struct DopplerProductBudget {
    double orbit_rate_sigma_mps;
    double clock_rate_sigma_mps;
};

struct DopplerNoisePolicy {
    DopplerTrackingPolicy tracking;
    std::map<SignalId,DopplerTrackingPolicy> signal_tracking;
    double min_elevation_rad{0.08726646259971647};
    double multipath_zenith_sigma_mps{0.03};
    DopplerProductBudget broadcast{0.02,0.02};
    DopplerProductBudget precise{0.005,0.005};
    double zenith_tropo_rate_sigma_mps{0.003};
    double zenith_iono_l1_rate_sigma_mps{0.005};
    double other_independent_rate_sigma_mps{0.01};
    ElevationMapping multipath_mapping{ElevationMapping::Cosecant};
    ElevationMapping tropo_mapping{ElevationMapping::Cosecant};
    ElevationMapping iono_mapping{ElevationMapping::ThinShell};
    double iono_earth_radius_m{6371000.0};
    double iono_shell_height_m{450000.0};
};

/** Overrides replace the corresponding residual budgets, never add a second copy.
 * Slant atmospheric sigmas already include mapping; ionosphere is L1-referenced.
 * The caller attests residual errors are zero mean and independent of current raw
 * Doppler unless an explicit shared term is supplied. No endogenous rate propagation.
 * A shared loading is a receiver/exact-signal residual rate error, not a nominal
 * correction or a common receiver clock drift. All rows must refer to one receiver. */
struct DopplerCorrectionContext {
    std::optional<double> slant_tropo_rate_sigma_mps;
    std::optional<double> slant_iono_l1_rate_sigma_mps;
    std::optional<double> orbit_rate_sigma_mps;
    std::optional<double> clock_rate_sigma_mps;
    std::optional<double> other_independent_rate_sigma_mps;
    double receiver_signal_rate_loading_mps{0.0};
};

/** Independent terms in m/s; the final loading is shared across exact-signal rows. */
struct DopplerNoiseTerms {
    SatelliteId satellite;
    SignalId signal;
    double tracking_sigma_mps{0.0};
    double multipath_sigma_mps{0.0};
    double orbit_rate_sigma_mps{0.0};
    double clock_rate_sigma_mps{0.0};
    double tropo_rate_sigma_mps{0.0};
    double iono_rate_sigma_mps{0.0};
    double other_independent_rate_sigma_mps{0.0};
    double external_independent_sigma_mps{0.0};
    double receiver_signal_rate_loading_mps{0.0};
};

struct DopplerNoiseResult {
    DopplerNoiseStatus status{DopplerNoiseStatus::InvalidInput};
    std::optional<DopplerNoiseTerms> terms;
    std::optional<double> elevation_rad;
    bool used_receiver_sigma{false};
    bool used_cn0{false};
    std::optional<double> receiver_candidate_sigma_mps;
    std::optional<double> cn0_candidate_sigma_mps;
    std::optional<TrackingNoiseDominantSource> dominant_source;
};

/** @brief Validate the entire configured noise policy. @param policy Policy.
 * @return True for finite physically admissible parameters. */
[[nodiscard]] bool valid_doppler_noise_policy(const DopplerNoisePolicy& policy) noexcept;

/** @brief Construct the GPS Doppler residual noise budget at a known elevation.
 * @param observation Raw signal and tracking quality. @param elevation_rad Elevation.
 * @param mode Locked product mode. @param context Residual overrides and shared loading.
 * @param policy Empirical noise parameters. @return Components and diagnostics. */
[[nodiscard]] DopplerNoiseResult evaluate_doppler_noise(const GnssObservation& observation,
    double elevation_rad, ProductMode mode, const DopplerCorrectionContext& context = {},
    const DopplerNoisePolicy& policy = {});

/** @brief Evaluate noise at selected geometry; caller attests compatible ECEF ellipsoid.
 * @param link Doppler-enabled product link. @param context Residual budgets.
 * @param policy Noise policy. @return Components and diagnostics. */
[[nodiscard]] DopplerNoiseResult evaluate_link_doppler_noise(const EpochProductLink& link,
    const DopplerCorrectionContext& context = {}, const DopplerNoisePolicy& policy = {});

/** @brief Assemble one row per satellite in supplied order, R = D + B B^T.
 * @param rows Accepted budgets for one receiver and epoch.
 * @return Finite covariance with positive independent variance, or absence.
 * @note No inferred cross-satellite/temporal correlation, jitter or native product RMS conversion. */
[[nodiscard]] std::optional<Eigen::MatrixXd> assemble_doppler_covariance(
    const std::vector<DopplerNoiseTerms>& rows);

}
