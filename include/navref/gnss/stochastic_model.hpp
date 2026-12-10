#pragma once

#include "navref/gnss/epoch_products.hpp"

#include <Eigen/Core>
#include <map>
#include <optional>
#include <vector>

namespace navref::gnss {

enum class TrackingNoiseMode { ReceiverReported, Cn0Based, Hybrid };
enum class CodeNoiseStatus { Success, InvalidInput, BelowElevationMask, MissingTrackingNoise, NumericalFailure };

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
    double zenith_tropo_sigma_m;
    double zenith_iono_l1_sigma_m;
    double independent_bias_sigma_m;
};

struct CodeNoisePolicy {
    CodeTrackingPolicy tracking;
    std::map<SignalId,CodeTrackingPolicy> signal_tracking;
    double min_elevation_rad{0.08726646259971647};
    double multipath_zenith_sigma_m{0.50};
    CodeErrorBudget broadcast{2.0,0.15,0.50,0.30};
    CodeErrorBudget precise{0.10,0.15,0.50,0.10};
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
};

struct CodeNoiseResult {
    CodeNoiseStatus status{CodeNoiseStatus::InvalidInput};
    std::optional<CodeNoiseTerms> terms;
    std::optional<double> elevation_rad;
    bool used_receiver_sigma{false};
    bool used_cn0{false};
};

[[nodiscard]] CodeNoiseResult evaluate_code_noise(const GnssObservation& observation,
    double elevation_rad, ProductMode mode, const CodeNoisePolicy& policy = {});

/* Convenience adapter using the selected geometry and reference ellipsoid.
 * Caller attests that the selected ECEF frame is compatible with Atlas's
 * WGS84 ellipsoid approximation; otherwise supply an external elevation. */
[[nodiscard]] CodeNoiseResult evaluate_link_code_noise(const EpochProductLink& link,
    const CodeNoisePolicy& policy = {});

/* Row order is input order. Reject invalid/duplicate identities and invalid
 * variances; no diagonal jitter. Shared sources are independent across satellites. */
[[nodiscard]] std::optional<Eigen::MatrixXd> assemble_code_covariance(
    const std::vector<CodeNoiseTerms>& rows);

}
