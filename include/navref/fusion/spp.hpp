#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/gnss/stochastic_model.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace navref::fusion {

struct SppPathTerms {
    gnss::PathCorrections corrections;
    /* Total additive code-path derivative in ECEF m/m (including frequency scaling).
     * Absence explicitly means frozen-path Jacobian approximation. */
    std::optional<Eigen::Vector3d> code_position_gradient;
};
using SppPathEvaluator = std::function<std::optional<SppPathTerms>(const gnss::EpochProductLink&)>;
/* Absolute independent code sigma in metres, evaluated once at initialization. */
using SppNoiseEvaluator = std::function<std::optional<double>(const gnss::EpochProductLink&)>;
/* Correlated noise terms evaluated once, in the accepted link order. */
using SppStochasticEvaluator = std::function<gnss::CodeNoiseResult(const gnss::EpochProductLink&)>;

enum class SppExclusionReason { MissingPath, InvalidWeight, PredictionFailure, DuplicateSatellite };

struct SppPolicy {
    estimation::WlsPolicy wls;
    std::size_t max_iterations{15};
    std::size_t max_backtracks{8};
    double position_tolerance_m{1e-4};
    double clock_tolerance_m{1e-4};
    bool allow_independent_multicode{false};
};

enum class SppStatus {
    Success, InvalidInput, ProductSelectionFailed, InsufficientCode,
    RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance, ModelUnavailable,
    LocalContextChanged, GeometryFailure, NoDescent, NonConvergence
};

struct SppRow {
    SatelliteId satellite;
    SignalId signal;
    double residual_m;
    double sigma_m;
};

struct SppExclusion {
    SatelliteId satellite;
    SignalId signal;
    SppExclusionReason reason;
    std::optional<gnss::ObservationStatus> status;
};

struct SppNoiseDiagnostic {
    SatelliteId satellite;
    SignalId signal;
    gnss::CodeNoiseResult result;
};

struct SppSolution {
    Eigen::Vector3d position_ecef_m;
    double clock_bias_m;
    Eigen::Matrix4d covariance;
    gnss::ProductMode mode;
    std::string frame;
    std::string clock_datum;
    GnssTime reception_time;
    std::vector<SppRow> rows;
    double weighted_residual_sum_squares;
    Eigen::Index degrees_of_freedom;
    bool frozen_path_jacobian;
    std::size_t distinct_satellites;
    Eigen::MatrixXd measurement_covariance_m2;
};

struct SppResult {
    SppStatus status{SppStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    std::vector<SppExclusion> exclusions;
    std::vector<gnss::EpochLinkDiagnostic> local_diagnostics;
    std::optional<estimation::WlsResult> linear_diagnostics;
    std::size_t iterations{0};
    std::size_t context_refreshes{0};
    std::optional<SppSolution> solution;
    std::vector<gnss::CodeNoiseTerms> accepted_noise;
    std::vector<SppNoiseDiagnostic> noise_diagnostics;
};

/* GPS code-only four-state SPP, with caller-provided seed, corrections and
 * noise. One begin_epoch per call. No automatic cold start, product switch,
 * outlier rejection, time-tag adjustment or state carry-over. */
[[nodiscard]] SppResult solve_spp_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppPathEvaluator& path, const SppNoiseEvaluator& noise,
    const SppPolicy& policy = {});

/* Correlated multicode path: retain all valid signals, build and factor R once.
 * No implicit independent multicode approximation. */
[[nodiscard]] SppResult solve_spp_epoch_correlated(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppPathEvaluator& path, const SppStochasticEvaluator& noise,
    const SppPolicy& policy = {});

}
