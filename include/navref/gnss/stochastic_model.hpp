#pragma once

#include "navref/gnss/epoch_products.hpp"
#include "navref/gnss/ionosphere.hpp"

#include <Eigen/Core>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace navref::gnss {

enum class TrackingNoiseMode { ReceiverReported, Cn0Based, Hybrid };
enum class CodeNoiseStatus { Success, InvalidInput, BelowElevationMask, MissingTrackingNoise,
    NumericalFailure, UnsupportedCorrectionProvenance };
enum class TrackingNoiseDominantSource { Floor, ReceiverReported, Cn0Based, External };
enum class IonosphereCorrectionSource { Unknown, ExternalIndependent, HistoryIndependent,
    ExplicitlyNeglected, SameEpochCodeDerived, JointlyEstimated, FilteredDualFrequency };
enum class ElevationMapping { Cosecant, ThinShell, Constant };

/* Current-epoch conditional sensitivity and uncertainty of the GF filter.
 * The original L1 C/A and exact L5 tracking code define the GF input.
 * History and phase residuals are modeled independent of current raw code. */
struct FilteredIonosphereCoupling {
    std::string receiver_id;
    SatelliteId satellite;
    SignalId l5_signal;
    GnssTime time;
    std::uint64_t arc_id;
    double delay_l1_m;
    double posterior_variance_m2;
    double current_code_sensitivity;
    bool initialized_this_epoch;
    std::optional<double> gf_code_variance_m2;
};

enum class IonosphereCovarianceMethod {
    IndependentApproximation, FilterPrediction, MatchedPairPropagation, MissingPairBound
};

struct IonosphereCovarianceDiagnostic {
    SatelliteId satellite;
    IonosphereCovarianceMethod method;
    double current_code_sensitivity;
    bool initialized_this_epoch;
    std::optional<double> modeled_gf_variance_m2;
    std::optional<double> raw_gf_variance_m2;
    double history_phase_variance_m2;
};

/* Source IDs are diagnostic model/series identities. Unknown source uses an
 * explicitly reported independent approximation; filtered sources carry the
 * current GF coupling. Overrides replace residual budgets, not add copies.
 * Slant overrides already include mapping and are L1-referenced. */
struct CodeCorrectionContext {
    IonosphereCorrectionSource ionosphere_source{IonosphereCorrectionSource::Unknown};
    std::string ionosphere_source_id;
    std::string troposphere_source_id;
    std::optional<double> slant_iono_l1_sigma_m;
    std::optional<double> slant_tropo_sigma_m;
    std::optional<double> orbit_clock_sigma_m;
    std::optional<double> satellite_bias_sigma_m;
    std::optional<FilteredIonosphereCoupling> filtered;
};

[[nodiscard]] CodeCorrectionContext filtered_ionosphere_context(const IonosphereEstimate& estimate,
    std::string source_id, std::string tropo_source_id);
[[nodiscard]] bool valid_code_correction(const CodeCorrectionContext& context) noexcept;
[[nodiscard]] bool same_filtered_ionosphere(const FilteredIonosphereCoupling& a,
    const FilteredIonosphereCoupling& b) noexcept;

/* Illustrative initial coefficients, not calibrated F9K performance. */
struct CodeTrackingPolicy {
    TrackingNoiseMode mode{TrackingNoiseMode::Hybrid};
    double floor_m{0.30};
    double receiver_scale{1.0};
    double cn0_reference_dbhz{45.0};
    double cn0_reference_sigma_m{0.50};
    bool allow_single_source_hybrid{true};
};

struct CodeErrorBudget {
    double orbit_clock_sigma_m;
    double independent_bias_sigma_m;
};

struct CodeNoisePolicy {
    CodeTrackingPolicy tracking;
    std::map<SignalId,CodeTrackingPolicy> signal_tracking;
    double min_elevation_rad{0.08726646259971647};
    double multipath_zenith_sigma_m{0.50};
    /* Multipath CN0 law is 10^((C_ref-C)/divisor). Default 10 makes a 10 dB drop a factor of 10. */
    double multipath_cn0_reference_dbhz{45.0};
    double multipath_cn0_divisor{10.0};
    /* Multipath elevation blend: 1 + gain*(mapping-1). Default 0.25 keeps elevation weaker than CN0. */
    double multipath_elevation_gain{0.25};
    CodeErrorBudget broadcast{2.0,0.30};
    CodeErrorBudget precise{0.10,0.10};
    double zenith_tropo_sigma_m{0.15};
    double zenith_iono_l1_sigma_m{0.50};
    ElevationMapping multipath_mapping{ElevationMapping::Cosecant};
    ElevationMapping tropo_mapping{ElevationMapping::Cosecant};
    ElevationMapping iono_mapping{ElevationMapping::ThinShell};
    double iono_earth_radius_m{6371000.0};
    double iono_shell_height_m{450000.0};
};

/* All terms are standard deviations or nonnegative loadings in metres.
 * Shared components represent independent unit-variance sources per satellite.
 * Tracking, multipath and code bias are independent per row in this baseline. */
struct CodeNoiseTerms {
    SatelliteId satellite;
    SignalId signal;
    double tracking_sigma_m;
    double multipath_sigma_m;
    double independent_bias_sigma_m;
    double orbit_clock_loading_m;
    double tropo_loading_m;
    double iono_loading_m;
    /* Absolute externally supplied independent uncertainty, not tracking noise. */
    double external_independent_sigma_m{0.0};
    /* Shared receiver calibration residual, keyed by exact signal across satellites. */
    double receiver_bias_loading_m{0.0};
    std::optional<FilteredIonosphereCoupling> filtered_ionosphere;
};

struct CodeNoiseResult {
    CodeNoiseStatus status{CodeNoiseStatus::InvalidInput};
    std::optional<CodeNoiseTerms> terms;
    std::optional<double> elevation_rad;
    bool used_receiver_sigma{false};
    bool used_cn0{false};
    std::optional<double> receiver_candidate_sigma_m;
    std::optional<double> cn0_candidate_sigma_m;
    std::optional<TrackingNoiseDominantSource> dominant_source;
};

/** @brief Validate built-in code policy before consuming an epoch. @param policy Policy. @return Validity. */
[[nodiscard]] bool valid_code_noise_policy(const CodeNoisePolicy& policy) noexcept;

[[nodiscard]] CodeNoiseResult evaluate_code_noise(const GnssObservation& observation,
    double elevation_rad, ProductMode mode, const CodeCorrectionContext& context,
    const CodeNoisePolicy& policy = {});

/* Convenience adapter using the selected geometry and reference ellipsoid.
 * Caller attests that the selected ECEF frame is compatible with Atlas's
 * WGS84 ellipsoid approximation; otherwise supply an external elevation. */
[[nodiscard]] CodeNoiseResult evaluate_link_code_noise(const EpochProductLink& link,
    const CodeCorrectionContext& context, const CodeNoisePolicy& policy = {});

/* Row order is input order. Reject invalid/duplicate identities and invalid
 * variances; no diagonal jitter. Satellite sources are independent across satellites;
 * receiver calibration residuals are shared across satellites of the same signal. */
[[nodiscard]] std::optional<Eigen::MatrixXd> assemble_code_covariance(
    const std::vector<CodeNoiseTerms>& rows,
    std::vector<IonosphereCovarianceDiagnostic>* diagnostics = nullptr);

}
