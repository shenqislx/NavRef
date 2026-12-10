#pragma once

#include "navref/core/observations.hpp"
#include "navref/gnss/signal_bias_store.hpp"

#include <Eigen/Core>

#include <cstdint>
#include <optional>
#include <string>

namespace navref::gnss {

inline constexpr double kGpsL1L5Gamma =
    (1575420000.0 / 1176450000.0) * (1575420000.0 / 1176450000.0);
inline constexpr double kGpsL1L5Kappa = kGpsL1L5Gamma - 1.0;

enum class GfStatus { Ready, MissingPair, UnknownHealth, Unhealthy };

struct GeometryFreeEpoch {
    std::string receiver_id;
    SatelliteId satellite;
    SignalId l5_signal;
    GnssTime time;
    SyncQuality time_quality;
    std::string clock_domain;
    std::optional<std::uint64_t> clock_segment;
    bool clock_reset;
    GfStatus status;
    std::optional<double> code_51_m;
    std::optional<double> phase_15_m;
    PhaseTracking l1_tracking;
    PhaseTracking l5_tracking;
    SourceLocation epoch_source;
    std::optional<SourceLocation> l1_source;
    std::optional<SourceLocation> l5_source;
};

[[nodiscard]] GeometryFreeEpoch make_geometry_free_epoch(
    const GnssEpoch& epoch, SatelliteId satellite, SignalId l5_signal,
    SignalHealth health, bool allow_approximate_time = false);

struct SlantIonospherePrior {
    std::string receiver_id;
    SatelliteId satellite;
    GnssTime time;
    double delay_l1_m;
    double variance_m2;
    std::string source_id;
};

enum class GfCodeBiasConvention { Unknown, RawP5MinusP1 };

struct GfCodeCalibration {
    std::string receiver_id;
    SatelliteId satellite;
    SignalId l5_signal;
    GnssTime valid_from;
    GnssTime valid_until;
    GfCodeBiasConvention convention;
    double satellite_51_m;
    double receiver_51_m;
    std::string source_id;
};

struct IonospherePolicy {
    double code_variance_m2;
    double phase_variance_m2;
    double initial_rate_variance_m2ps2;
    double acceleration_spectral_density_m2ps3;
    double max_prediction_gap_s;
    double max_phase_gap_s;
    bool allow_approximate_time{false};
    double lock_time_tolerance_s{0.002};
    std::optional<double> lock_time_saturation_s{64.5};
    std::optional<double> code_nis_limit{25.0};
    std::optional<double> phase_nis_limit{25.0};
};

enum class IonosphereAnchor { ExternalPrior, CalibratedCode };
enum class IonosphereStatus {
    Success, PredictionOnly, PredictionHorizonExceeded, NoPhasePair,
    AwaitingAnchor, PhaseInnovationRejected, NumericalFailure
};

enum class TrackingContinuity { Unknown, Continuous, Discontinuous };

enum class ArcBreakReason {
    None, TrackingMetadata, ClockDiscontinuity, PhaseGapExceeded,
    UnhealthySignal, PhaseInnovationRejected, NumericalFailure
};

enum class MeasurementUpdateStatus { Accepted, Rejected, NumericalFailure };

struct InnovationDiagnostics {
    double innovation_m;
    double variance_m2;
    double nis;
    MeasurementUpdateStatus status;
    /* Gain of an accepted update, absent for rejected/failed updates. */
    std::optional<Eigen::Vector3d> gain;
};

struct IonosphereEstimate {
    GnssTime time;
    std::uint64_t arc_id;
    double delay_l1_m;
    double rate_l1_mps;
    double phase_offset_m;
    Eigen::Matrix3d covariance;
    IonosphereAnchor anchor;
    std::string anchor_source;
    std::optional<std::string> code_source;
    /* Conditional derivative of final L1 delay wrt current raw GF P5-P1.
     * Holds the update/arc acceptance decisions and gains fixed. */
    double current_code_sensitivity{0.0};
    bool initialized_this_epoch{false};
    std::optional<double> current_gf_code_variance_m2;
    std::string receiver_id;
    SatelliteId satellite;
    SignalId l5_signal{SignalId::Unknown};
};

struct IonosphereResult {
    IonosphereStatus status;
    std::optional<std::uint64_t> arc_id;
    std::optional<IonosphereEstimate> estimate;
    std::optional<InnovationDiagnostics> code_innovation;
    std::optional<InnovationDiagnostics> phase_innovation;
    TrackingContinuity continuity;
    ArcBreakReason arc_break_reason;
};

class IonosphereFilter {
public:
    IonosphereFilter(std::string receiver_id, SatelliteId satellite, SignalId l5_signal,
                     IonospherePolicy policy);

    [[nodiscard]] IonosphereResult process_epoch(
        const GeometryFreeEpoch& sample,
        const std::optional<GfCodeCalibration>& calibration = std::nullopt,
        const std::optional<SlantIonospherePrior>& prior = std::nullopt);

private:
    struct State {
        Eigen::Vector3d mean;
        Eigen::Matrix3d covariance;
        IonosphereAnchor anchor;
        std::string anchor_source;
    };

    std::string receiver_id_;
    SatelliteId satellite_;
    SignalId l5_signal_;
    IonospherePolicy policy_;
    std::optional<GeometryFreeEpoch> last_epoch_;
    std::optional<GeometryFreeEpoch> last_valid_phase_;
    std::optional<GnssTime> last_update_time_;
    std::uint64_t arc_id_{0};
    std::optional<State> state_;
};

}
