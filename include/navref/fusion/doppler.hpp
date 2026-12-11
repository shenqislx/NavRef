#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/gnss/epoch_products.hpp"
#include "navref/gnss/doppler_noise.hpp"

#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace navref::fusion {

using DopplerPathEvaluator = std::function<std::optional<gnss::PathCorrections>(const gnss::EpochProductLink&)>;
/** Caller-supplied total independent range-rate standard deviation, in m/s.
 * Raw receiver tracking sigma alone is not a calibrated total error budget. */
using DopplerNoiseEvaluator = std::function<std::optional<double>(const gnss::EpochProductLink&)>;

enum class DopplerStatus { Success, InvalidInput, ProductSelectionFailed, InsufficientDoppler,
    RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance };
enum class DopplerExclusionReason { MissingPath, InvalidWeight, PredictionFailure, DuplicateSatellite,
    BelowElevationMask };

/** Noise reports retain failed candidates; accepted terms are in solution row order. */
struct DopplerNoiseDiagnostic {
    SatelliteId satellite;
    SignalId signal;
    gnss::DopplerNoiseResult report;
};

/** The callback supplies residual budgets consistent with the actual path-rate terms. */
using DopplerStochasticEvaluator = std::function<gnss::DopplerNoiseResult(
    const gnss::EpochProductLink&,const gnss::PathCorrections&)>;

struct DopplerExclusion {
    SatelliteId satellite;
    SignalId signal;
    DopplerExclusionReason reason;
    std::optional<gnss::ObservationStatus> status;
};

struct DopplerRow {
    SatelliteId satellite;
    SignalId signal;
    double residual_mps;
    double sigma_mps;
};

struct DopplerSolution {
    Eigen::Vector3d position_ecef_m;
    Eigen::Vector3d velocity_ecef_mps;
    double clock_drift_mps;
    /** Conditional covariance in (m/s)^2, ordered ECEF [vx, vy, vz, clock drift].
     * Fixed position and frozen path-rate/noise model; excludes unmodeled errors. */
    Eigen::Matrix4d covariance;
    gnss::ProductMode mode;
    std::string frame;
    std::string clock_datum;
    GnssTime reception_time;
    std::vector<DopplerRow> rows;
    double weighted_residual_sum_squares;
    Eigen::Index degrees_of_freedom;
    /** Actual observation covariance in (m/s)^2, ordered as rows. */
    Eigen::MatrixXd measurement_covariance_m2ps2;
    double correlation_condition_number{1.0};
};

struct DopplerResult {
    DopplerStatus status{DopplerStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    std::vector<DopplerExclusion> exclusions;
    std::optional<estimation::WlsResult> linear_diagnostics;
    std::optional<DopplerSolution> solution;
    std::vector<DopplerNoiseDiagnostic> noise_diagnostics;
    std::vector<gnss::DopplerNoiseTerms> accepted_noise;
};

/** @brief Convert receiver-reported Doppler tracking sigma in Hz to range-rate sigma in m/s.
 * @param link Product-available observation link.
 * @return Positive finite sigma, or no value if unavailable.
 * @note This is a tracking component only, not total residual uncertainty.
 * Using it as the WLS callback is an explicitly simplified noise model. */
[[nodiscard]] std::optional<double> raw_doppler_sigma(const gnss::EpochProductLink& link);

/** @brief Solve velocity and common receiver clock drift at the fixed antenna
 * position in an immutable Doppler-enabled plan. First usable signal per satellite
 * wins in plan order. Legacy absolute independent weights are frozen with path rates; position
 * uncertainty and cross-observation correlations are not propagated.
 * @param plan Product plan containing eligible Doppler observations.
 * @param path Explicit deterministic path rate corrections.
 * @param noise Absolute range-rate sigma callback.
 * @param policy Generic WLS numerical policy.
 * @return Conditional four-state solution and diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_plan(const gnss::EpochProductContext& plan,
    const DopplerPathEvaluator& path, const DopplerNoiseEvaluator& noise,
    const estimation::WlsPolicy& policy = {});

/** @brief Select Doppler products once and solve at the given antenna position.
 * @param selector Dedicated processing stream; do not call after SPP has already
 * consumed this epoch on the same selector.
 * @param reception Physical GPST reception epoch.
 * @param available_at Broadcast information cutoff.
 * @param antenna Fixed frame-specific position and finite velocity linearization seed.
 * @param requests Observations and independent health; only requested Doppler is used.
 * @param path Explicit path-rate callback.
 * @param noise Absolute range-rate sigma callback.
 * @param policy Generic WLS policy.
 * @return Selection, exclusions, solution and WLS diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests, const DopplerPathEvaluator& path,
    const DopplerNoiseEvaluator& noise, const estimation::WlsPolicy& policy = {});


/** @brief Solve with explicit component budgets and full covariance on an immutable plan.
 * @param plan Doppler plan. @param path Frozen path rates. @param noise Budget callback.
 * @param policy WLS and covariance policy. @return Conditional solution and diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_plan_correlated(const gnss::EpochProductContext& plan,
    const DopplerPathEvaluator& path,const DopplerStochasticEvaluator& noise,
    const estimation::WlsPolicy& policy = {});

/** @brief Select one epoch and solve correlated Doppler WLS.
 * @param selector Dedicated stream. @param reception GPST. @param available_at Cutoff.
 * @param antenna Fixed antenna kinematics. @param requests Raw links. @param path Path rates.
 * @param noise Budget callback. @param policy Numerical policy. @return Solution and diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_epoch_correlated(gnss::EpochProductSelector& selector,
    GnssTime reception,GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const DopplerStochasticEvaluator& noise,const estimation::WlsPolicy& policy = {});

/** @brief Use the built-in empirical model with default residual context.
 * @param plan Doppler plan in an ellipsoid-compatible ECEF frame. @param path Path rates.
 * @param noise Noise policy. @param policy WLS policy. @return Solution and diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_plan_modeled(const gnss::EpochProductContext& plan,
    const DopplerPathEvaluator& path,const gnss::DopplerNoisePolicy& noise = {},
    const estimation::WlsPolicy& policy = {});

/** @brief Validate built-in noise policy before consuming an epoch and solve.
 * @param selector Dedicated stream. @param reception GPST. @param available_at Cutoff.
 * @param antenna Ellipsoid-compatible ECEF antenna. @param requests Raw links.
 * @param path Path rates. @param noise Noise policy. @param policy WLS policy.
 * @return Conditional solution and diagnostics. */
[[nodiscard]] DopplerResult solve_doppler_epoch_modeled(gnss::EpochProductSelector& selector,
    GnssTime reception,GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const gnss::DopplerNoisePolicy& noise = {},const estimation::WlsPolicy& policy = {});

}
