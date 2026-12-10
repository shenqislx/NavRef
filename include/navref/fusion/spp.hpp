#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/gnss/epoch_products.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace navref::fusion {

struct SppCodeTerms {
    gnss::PathCorrections corrections;
    double sigma_m;
};

/* Evaluate path corrections for the supplied geometry; absence excludes a row
 * at initialization. Sigma is an absolute independent code error standard
 * deviation, frozen at initialization. The callback must be deterministic. */
using SppCodeEvaluator = std::function<std::optional<SppCodeTerms>(const gnss::EpochProductLink&)>;

struct SppPolicy {
    estimation::WlsPolicy wls;
    std::size_t max_iterations{15};
    std::size_t max_backtracks{8};
    double position_tolerance_m{1e-4};
    double clock_tolerance_m{1e-4};
};

enum class SppStatus {
    Success, InvalidInput, ProductSelectionFailed, InsufficientCode,
    RankDeficient, IllConditioned, NumericalFailure, ModelUnavailable,
    LocalContextChanged, NoDescent, NonConvergence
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
    gnss::ObservationStatus status;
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
};

struct SppResult {
    SppStatus status{SppStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    std::vector<SppExclusion> exclusions;
    std::vector<gnss::EpochLinkDiagnostic> local_diagnostics;
    std::optional<estimation::WlsResult> linear_diagnostics;
    std::size_t iterations{0};
    std::optional<SppSolution> solution;
};

/* GPS code-only four-state SPP, with caller-provided seed, corrections and
 * noise. One begin_epoch per call. No automatic cold start, product switch,
 * outlier rejection, time-tag adjustment or state carry-over. */
[[nodiscard]] SppResult solve_spp_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppCodeEvaluator& evaluate, const SppPolicy& policy = {});

}
