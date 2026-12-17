#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/fusion/robust_weighting.hpp"
#include "navref/gnss/epoch_products.hpp"
#include "navref/gnss/doppler_noise.hpp"

#include <functional>
#include <optional>
#include <string>
#include <vector>
#include <utility>

namespace navref::fusion {

struct DopplerPathTerms {
    gnss::PathCorrections corrections;
    gnss::DopplerCorrectionContext noise_context;
    /** @brief Bind path and residual budgets. @param path Corrections. @param context Residual budgets. */
    DopplerPathTerms(gnss::PathCorrections path,gnss::DopplerCorrectionContext context = {})
        :corrections(std::move(path)),noise_context(std::move(context)) {}
};
using DopplerPathEvaluator = std::function<std::optional<DopplerPathTerms>(const gnss::EpochProductLink&)>;
struct DopplerPolicy {
    estimation::WlsPolicy wls;
    gnss::DopplerNoisePolicy noise;
    RobustWeightingPolicy robust;
};
/** Caller-supplied total independent range-rate standard deviation, in m/s.
 * Raw receiver tracking sigma alone is not a calibrated total error budget. */
using DopplerNoiseEvaluator = std::function<std::optional<double>(const gnss::EpochProductLink&)>;

enum class DopplerStatus { Success, InvalidInput, ProductSelectionFailed, InsufficientDoppler,
    RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance };
enum class DopplerExclusionReason { MissingPath, InvalidWeight, PredictionFailure, DuplicateSatellite,
    BelowElevationMask, AboveSigmaLimit };

/** Noise reports retain failed candidates; accepted terms are in solution row order. */
struct DopplerNoiseDiagnostic {
    SatelliteId satellite;
    SignalId signal;
    gnss::DopplerNoiseResult report;
};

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
    double weight{1.0};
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
    GnssTime epoch_time;
    /* Propagated from EpochProductContext: CallerAttestedPhysicalGpst or
     * ClockCorrectedPhysicalGpst in sequential position/velocity, and
     * UnrefinedEpochTag for standalone velocity solves. */
    gnss::ReceptionTimeStatus reception_time_status{gnss::ReceptionTimeStatus::UnrefinedEpochTag};
    std::size_t irls_iterations{0};
    std::size_t downweighted_count{0};
    bool irls_converged{true};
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

/**
 * @brief Validate a Doppler velocity policy including WLS, noise and robust weighting fields.
 * @param policy Doppler policy.
 * @return True if all policy parameters are valid.
 */
[[nodiscard]] bool valid_doppler_policy(const DopplerPolicy& policy) noexcept;

/** @brief Convert receiver-reported Doppler tracking sigma in Hz to range-rate sigma in m/s.
 * @param link Product-available observation link.
 * @return Positive finite sigma, or no value if unavailable.
 * @note This is a tracking component only, not total residual uncertainty.
 * Using it as the WLS callback is an explicitly simplified noise model. */
[[nodiscard]] std::optional<double> raw_doppler_sigma(const gnss::EpochProductLink& link);

/** @brief Bind a non-initial GF ionosphere estimate to the Doppler path.
 * @param path Path and residual budget. @param estimate Existing GF state.
 * @param link Selected link. @param receiver_id Expected receiver. @return True on success.
 * @note Caller decides whether prediction-only estimates are acceptable. */
[[nodiscard]] bool apply_ionosphere_rate(DopplerPathTerms& path,const gnss::IonosphereEstimate& estimate,
    const gnss::EpochProductLink& link,const std::string& receiver_id);

/** @brief Solve fixed-position velocity with built-in independent noise.
 * @param context Selected epoch products. @param path Path terms. @param policy Solver/noise policy.
 * @return Conditional four-state result. */
[[nodiscard]] DopplerResult solve_doppler_velocity(const gnss::EpochProductContext& context,
    const DopplerPathEvaluator& path,const DopplerPolicy& policy = {});

/** @brief Solve fixed-position velocity with external absolute independent sigma.
 * @param context Selected epoch products. @param path Path terms. @param noise Total sigma.
 * @param policy Solver and sigma bounds. @return Conditional four-state result. */
[[nodiscard]] DopplerResult solve_doppler_velocity(const gnss::EpochProductContext& context,
    const DopplerPathEvaluator& path,const DopplerNoiseEvaluator& noise,const DopplerPolicy& policy = {});

/** @brief Select an epoch and solve using built-in independent noise.
 * @param selector Stream. @param reception GPST. @param available_at Cutoff. @param antenna Fixed state.
 * @param requests Raw links. @param path Path terms. @param policy Solver/noise policy. @return Result. */
[[nodiscard]] DopplerResult solve_doppler_velocity_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception,GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const DopplerPolicy& policy = {});

/** @brief Select an epoch and solve with external independent sigma.
 * @param selector Stream. @param reception GPST. @param available_at Cutoff. @param antenna Fixed state.
 * @param requests Raw links. @param path Path terms. @param noise Total sigma.
 * @param policy Solver/noise policy. @return Result. */
[[nodiscard]] DopplerResult solve_doppler_velocity_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception,GnssTime available_at,const gnss::EpochAntennaKinematics& antenna,
    const std::vector<gnss::EpochLinkRequest>& requests,const DopplerPathEvaluator& path,
    const DopplerNoiseEvaluator& noise,const DopplerPolicy& policy = {});

}
