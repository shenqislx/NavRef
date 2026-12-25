#pragma once

#include "navref/estimation/wls.hpp"
#include "navref/fusion/robust_weighting.hpp"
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
    gnss::CodeCorrectionContext correction_context;
};
using SppPathEvaluator = std::function<std::optional<SppPathTerms>(const gnss::EpochProductLink&)>;
/* Absolute independent code sigma in metres (excluding explicit receiver
 * calibration residual and, for a filtered ionosphere context, its ionosphere
 * error), evaluated at outer screening boundaries. */
using SppNoiseEvaluator = std::function<std::optional<double>(const gnss::EpochProductLink&)>;
/* Correlated noise terms evaluated at outer screening boundaries, with the
 * deterministic correction's independence provenance and replacement budgets. */
using SppStochasticEvaluator = std::function<gnss::CodeNoiseResult(const gnss::EpochProductLink&,
    const gnss::CodeCorrectionContext&)>;

enum class SppExclusionReason { MissingPath, InvalidWeight, PredictionFailure, DuplicateSatellite,
    DuplicateFrequency, UncalibratedReceiverBias, UnsupportedCorrectionProvenance,
    RedundantIonosphereFreeCode, RaimFde };

struct SppReceiverBiasCalibration {
    std::string source_id;
    GnssTime valid_from;
    GnssTime valid_until;
    double additive_range_bias_m;
    double residual_sigma_m;
};

enum class ReceptionTimeConvention {
    PhysicalGpst,
    ReceiverLocalTag
};

struct SppPolicy {
    estimation::WlsPolicy wls;
    std::size_t max_iterations{15};
    std::size_t max_backtracks{8};
    double position_tolerance_m{1e-4};
    double clock_tolerance_m{1e-4};
    bool allow_independent_multicode{true};
    /* Clock absorbs receiver bias of this exact signal. Every other signal uses a
     * caller-attested calibration when supplied, otherwise the default estimator
     * adds one receiver-bias state. Do not also put that bias in other_code_m. */
    SignalId clock_reference_signal{SignalId::GpsL1Ca};
    /* Reference Galileo signal absorbed into the Galileo-minus-GPS ISB state
     * when Galileo observations are present alongside GPS (or into the four-state
     * receiver clock for Galileo-only epochs). */
    SignalId galileo_clock_reference_signal{SignalId::GalileoE1C};
    /* Reference BeiDou signal absorbed into the BeiDou ISB state when BeiDou
     * observations are present alongside GPS or Galileo (or into the four-state
     * receiver clock for BeiDou-only epochs). */
    SignalId beidou_clock_reference_signal{SignalId::BeidouB1I};
    /* Reference QZSS signal absorbed into the QZSS ISB, or into the clock for QZSS-only epochs. */
    SignalId qzss_clock_reference_signal{SignalId::QzssL1Ca};
    /* Reference GLONASS signal absorbed into the GLONASS ISB, or into the clock for GLONASS-only epochs. */
    SignalId glonass_clock_reference_signal{SignalId::GlonassG1Ca};
    std::string receiver_id;
    std::map<SignalId,SppReceiverBiasCalibration> receiver_bias_calibration;
    /* Number of additional outer solves after the initial solve. Zero freezes
     * the initial model but still reports final consistency diagnostics. */
    std::size_t max_outer_reweights{2};
    double relative_covariance_tolerance{1e-3};
    gnss::CodeNoisePolicy noise; /* Built-in noise model. */
    /* Declares whether the caller-supplied reception epoch is already physical
     * reception GPST or a receiver-local tag t_rcv requiring outer fixed-point
     * refinement t_phys = t_rcv - b_m / c. */
    ReceptionTimeConvention reception_time_convention{ReceptionTimeConvention::PhysicalGpst};
    std::size_t max_reception_time_updates{3};
    double reception_time_tolerance_s{1e-8};
    double max_reception_time_correction_s{1.0};
    /* Opt-in Huber-IRLS on post-fit code residuals. Default None preserves L2 WLS. */
    RobustWeightingPolicy robust{};
    /* Optional unweighted PDOP gate; absence disables the geometry check. */
    std::optional<double> max_pdop{};
    /* Optional post-fit residual RMS gate in metres; absence disables the check. */
    std::optional<double> max_residual_rms_m{};
    /* Enable chi-square RAIM on original whitened residuals after the solve. */
    bool enable_raim{false};
    /* Upper-tail false-alarm probability used by the RAIM chi-square gate. */
    double raim_false_alarm{1.0e-3};
    /* Maximum code rows removed by FDE after a RAIM or residual-RMS failure.
     * One satellite may keep its other frequencies after a single row is removed. */
    std::size_t max_fde_exclusions{3};
    /* Optional minimum residual degrees of freedom; zero disables the check. */
    std::size_t min_degrees_of_freedom{0};
    /* Opt-in offline subset consensus. Default false preserves greedy FDE. */
    bool enable_subset_consensus{false};
    /* Worst satellites, ranked by absolute residual and leave-one-out shift. */
    std::size_t subset_candidate_satellites{6};
    /* Maximum satellites omitted from a consensus seed subset. */
    std::size_t subset_max_exclusions{3};
    /* Inlier gate |r| / sigma used when expanding a seed subset. */
    double subset_inlier_sigma{3.0};
    /* Reject the epoch when two large consistent subsets differ by more than this horizontal distance. */
    double subset_separation_m{10.0};
    /* Minimum accepted satellites; zero uses the active state dimension plus minimum redundancy. */
    std::size_t subset_min_satellites{0};
    /* Estimate one receiver bias per uncalibrated non-reference code signal.
     * Default true admits every frequency of a satellite before RAIM. */
    bool estimate_uncalibrated_signal_bias{true};
};

enum class SppStatus {
    Success, InvalidInput, ProductSelectionFailed, InsufficientCode,
    RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance, ModelUnavailable,
    LocalContextChanged, GeometryFailure, NoDescent, NonConvergence, ReweightingNonConvergence,
    ReceptionTimeNonConvergence, IntegrityFailure, PoorGeometry
};

struct SppRow {
    SatelliteId satellite;
    SignalId signal;
    double residual_m;
    double sigma_m;
    double weight{1.0};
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
    SignalId clock_reference_signal;
    std::string receiver_id;
    std::map<SignalId,SppReceiverBiasCalibration> applied_receiver_bias_calibration;
    double measurement_correlation_condition;
    GnssTime epoch_time;
    gnss::ReceptionTimeStatus reception_time_status{gnss::ReceptionTimeStatus::CallerAttestedPhysicalGpst};
    /* Galileo-minus-GPS inter-system clock bias in metres (present when both GPS and Galileo are used). */
    std::optional<double> galileo_isb_m{};
    std::optional<double> galileo_isb_sigma_m{};
    /* Galileo reference signal whose receiver bias is absorbed into galileo_isb_m (mixed)
     * or clock_bias_m (Galileo-only / Galileo+BeiDou); absent when no Galileo rows are used. */
    std::optional<SignalId> galileo_clock_reference_signal{};
    /* BeiDou-minus-base-clock inter-system clock bias in metres (present when BeiDou is paired
     * with GPS or Galileo). */
    std::optional<double> beidou_isb_m{};
    std::optional<double> beidou_isb_sigma_m{};
    /* BeiDou reference signal whose receiver bias is absorbed into beidou_isb_m (mixed)
     * or clock_bias_m (BeiDou-only); absent when no BeiDou rows are used. */
    std::optional<SignalId> beidou_clock_reference_signal{};
    /* Full conditional covariance (4x4 single-, 5x5 dual-, or 6x6 triple-constellation). */
    std::optional<Eigen::MatrixXd> full_covariance{};
    /* Unweighted geometry PDOP from the accepted design matrix. */
    double pdop{0.0};
    /* Unweighted post-fit residual RMS in metres. */
    double residual_rms_m{0.0};
    /* Whitened residual sum of squares used by the optional RAIM gate. */
    double raim_statistic{0.0};
    std::size_t irls_iterations{0};
    std::size_t downweighted_count{0};
    bool irls_converged{true};
    /* Code rows removed by FDE. With one code per satellite this equals the satellite count. */
    std::size_t fde_excluded_satellites{0};
    /* Distinct satellites in the accepted consensus inlier set; zero if consensus is off. */
    std::size_t consensus_inlier_satellites{0};
    /* Largest horizontal separation among comparable consensus candidates, in metres. */
    double consensus_separation_m{0.0};
    /* Estimated receiver bias of each uncalibrated non-reference signal, in metres. */
    std::map<SignalId,double> estimated_signal_bias_m{};
    /* Marginal standard deviation of each estimated signal bias, in metres. */
    std::map<SignalId,double> estimated_signal_bias_sigma_m{};
    std::optional<double> qzss_isb_m{};
    std::optional<double> qzss_isb_sigma_m{};
    std::optional<SignalId> qzss_clock_reference_signal{};
    std::optional<double> glonass_isb_m{};
    std::optional<double> glonass_isb_sigma_m{};
    std::optional<SignalId> glonass_clock_reference_signal{};
};

struct SppResult {
    SppStatus status{SppStatus::InvalidInput};
    std::optional<gnss::EpochSelectionResult> selection;
    std::vector<SppExclusion> exclusions;
    std::vector<gnss::EpochLinkDiagnostic> local_diagnostics;
    std::optional<estimation::WlsResult> linear_diagnostics;
    std::size_t iterations{0}; /* Total accepted inner updates across outer solves. */
    std::size_t context_refreshes{0};
    std::optional<SppSolution> solution;
    std::vector<gnss::CodeNoiseTerms> accepted_noise;
    std::vector<gnss::CodeCorrectionContext> accepted_correction_contexts;
    std::vector<gnss::IonosphereCovarianceDiagnostic> ionosphere_covariance_diagnostics;
    std::vector<gnss::IonosphereCovarianceDiagnostic> final_ionosphere_covariance_diagnostics;
    std::vector<SppNoiseDiagnostic> noise_diagnostics;
    std::vector<SppNoiseDiagnostic> final_noise_diagnostics;
    std::vector<SppExclusion> final_screen_exclusions;
    std::vector<gnss::EpochLinkDiagnostic> outer_product_diagnostics;
    std::optional<bool> final_weight_consistent;
    std::optional<double> final_relative_covariance_change;
    std::size_t outer_reweights{0};
    std::size_t reception_time_updates{0};
    std::vector<gnss::EpochLinkDiagnostic> reception_time_diagnostics;
};

/* Multi-constellation GPS/Galileo/BeiDou code-only SPP (4-state single-,
 * 5-state dual-, or 6-state triple-constellation with ISBs), with caller-provided
 * seed, corrections and noise. One begin_epoch per call. ReceptionTimeConvention
 * defaults to PhysicalGpst (no time-tag shift); ReceiverLocalTag performs bounded
 * outer fixed-point refinement t_phys = t_rcv - b_m / c. No automatic cold start,
 * product switch, outlier rejection or inter-epoch state carry-over.
 * Optional subset consensus is an offline search over leave-k-out and
 * constellation-pair seeds; it is disabled by default.
 * Uncalibrated non-reference codes are estimated by default: each such signal
 * with at least two accepted rows adds one receiver-bias state. Set
 * estimate_uncalibrated_signal_bias to false to restore exclusion. */
[[nodiscard]] SppResult solve_pseudorange_position_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppPathEvaluator& path, const SppNoiseEvaluator& noise,
    const SppPolicy& policy = {});

/* Correlated multicode path: one eligible code per satellite/frequency band.
 * Uncalibrated non-reference signals are estimated by default. Each inner solve
 * freezes R; outer re-screening may change weights and accepted rows. */
[[nodiscard]] SppResult solve_pseudorange_position_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppPathEvaluator& path, const SppStochasticEvaluator& noise,
    const SppPolicy& policy = {});


/** @brief Solve GPS/Galileo/BeiDou pseudorange position using the built-in code error model.
 * @param selector Session selector. @param reception GPST. @param available_at Cutoff.
 * @param seed Initial antenna. @param clock_seed_m Initial clock metres. @param requests Code links.
 * @param path Corrections with provenance. @param policy Solver and noise policy.
 * @return SPP result; existing GF covariance and calibrated multicode retained. */
[[nodiscard]] SppResult solve_pseudorange_position_epoch(gnss::EpochProductSelector& selector,
    GnssTime reception, GnssTime available_at, const gnss::EpochAntennaKinematics& seed,
    double clock_seed_m, const std::vector<gnss::EpochLinkRequest>& requests,
    const SppPathEvaluator& path, const SppPolicy& policy = {});


/** @brief Validate built-in SPP configuration without consuming an epoch.
 * @param policy Solver and noise policy. @return Validity. */
[[nodiscard]] bool valid_spp_policy(const SppPolicy& policy) noexcept;

/**
 * @brief Compute an upper-tail chi-square quantile for RAIM gating.
 * @param degrees_of_freedom Positive residual degrees of freedom.
 * @param false_alarm Upper-tail probability in (0, 0.5].
 * @return Quantile q such that P(X > q) ~= false_alarm, or absence on invalid input.
 */
[[nodiscard]] std::optional<double> spp_raim_chi2_threshold(
    Eigen::Index degrees_of_freedom, double false_alarm) noexcept;

/** @brief Solve position from an already selected context, without begin_epoch.
 * @param selector Owning selector. @param context Current selected products.
 * @param clock_seed_m Clock seed. @param path Corrections. @param policy Built-in model.
 * @return Position solution and diagnostics; only eligible code rows are used. */
[[nodiscard]] SppResult solve_pseudorange_position(gnss::EpochProductSelector& selector,
    const gnss::EpochProductContext& context,double clock_seed_m,const SppPathEvaluator& path,
    const SppPolicy& policy = {});

}
