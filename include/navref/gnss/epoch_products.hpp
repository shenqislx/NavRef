#pragma once

#include "navref/gnss/precise_observation_model.hpp"

#include <memory>
#include <string>
#include <variant>
#include <vector>

namespace navref::gnss {

struct RequiredObservables {
    bool code{false};
    bool phase{false};
    bool doppler{false};
};

/* Quality/health and requested row types are independent of product mode.
 * The caller establishes health (including L5 health) before selection. */
struct EpochLinkRequest {
    GnssObservation observation;
    SignalHealth health;
    RequiredObservables required;
};

struct EpochAntennaKinematics {
    std::optional<AntennaKinematics> broadcast;
    std::optional<AntennaKinematics> precise;
    std::string precise_frame;
};

struct EpochProductPolicy {
    ProductMode requested_mode{ProductMode::Broadcast};
    bool allow_broadcast_fallback{false};
    EphemerisSelectionPolicy ephemeris;
    SignalBiasPolicy signal_bias;
};

struct PreciseProductBundle {
    PreciseProducts products;
    PreciseBiasStore biases;
    PreciseModelBinding binding;
    SatelliteAntennaEvaluator antenna_evaluator;
};

enum class EpochLinkStatus {
    Ready, NotRequested, UnsupportedSignal, UnknownHealth, Unhealthy,
    InvalidMeasurement, MissingEphemeris, MissingBroadcastBias,
    MissingPreciseBundle, PreciseModelFailure, MissingPreciseBias,
    MissingClockDrift, BroadcastBoundary, LocalContextChanged, GeometryFailure
};

struct EpochLinkDiagnostic {
    SatelliteId satellite;
    SignalId signal;
    RequiredObservables eligible;
    EpochLinkStatus status;
    std::optional<GeometryStatus> geometry_status{};
    std::optional<OrbitStatus> broadcast_orbit_status{};
    std::optional<PreciseModelStatus> precise_model_status{};
    std::optional<PreciseStatus> orbit_status{};
    std::optional<PreciseStatus> clock_status{};
    std::optional<PreciseStatus> clock_drift_status{};
    std::optional<PreciseBiasStatus> bias_status{};
    RequiredObservables requested{};
};

struct EpochProductAttempt {
    ProductMode mode;
    std::vector<EpochLinkDiagnostic> links;
    std::size_t required_links{0};
    std::size_t ready_links{0};
};

enum class EpochProductStatus {
    Success, InvalidInput, NoEligibleObservations, ProductsUnavailable,
    GeometryFailure, StalePlan, LocalContextChanged
};

enum class ProductTransition {
    Initial, Unchanged, Fallback, Recovery, DatumChanged, AfterOutage
};

/* A conservative estimator notification, not an actual state reset. A stable
 * datum identity is caller-attested; unverified phase continuity is not implied. */
enum class LinkTransitionReason {
    NewLink, BroadcastRecordChanged, BroadcastBiasChanged,
    PreciseClockDiscontinuity, PreciseBiasChanged
};

struct EpochLinkTransition {
    SatelliteId satellite;
    SignalId signal;
    LinkTransitionReason reason;
    std::optional<PreciseStatus> clock_status{};
};

struct EpochProductTransition {
    ProductTransition kind;
    std::optional<ProductMode> previous_mode;
    std::string previous_datum;
    std::string current_datum;
    bool requires_state_reinitialization;
    bool after_outage{false};
    std::vector<EpochLinkTransition> link_changes;
};

struct EpochProductLink {
    EpochLinkRequest request;
    std::variant<GpsSignalGeometry,PreciseLinkGeometry> geometry;
    std::optional<L5BiasRecord> broadcast_l5_bias;
};

class EpochProductSelector;

class EpochProductPlan {
public:
    [[nodiscard]] ProductMode mode() const noexcept;
    [[nodiscard]] GnssTime reception_time() const noexcept;
    [[nodiscard]] const std::vector<EpochProductLink>& links() const noexcept;
    [[nodiscard]] const EpochProductTransition& transition() const noexcept;

private:
    friend class EpochProductSelector;
    EpochProductPlan(std::shared_ptr<const int> owner, ProductMode mode,
        GnssTime reception_time, GnssTime available_at, std::vector<EpochProductLink> links,
        EpochProductTransition transition);
    std::shared_ptr<const int> owner_;
    ProductMode mode_;
    GnssTime reception_time_;
    GnssTime available_at_;
    std::vector<EpochProductLink> links_;
    EpochProductTransition transition_;
};

struct EpochSelectionResult {
    EpochProductStatus status;
    ProductMode requested_mode;
    std::optional<ProductMode> actual_mode;
    std::vector<EpochLinkDiagnostic> exclusions;
    std::vector<EpochProductAttempt> attempts;
    std::optional<EpochProductPlan> plan;
};

struct LockedEpochResult {
    EpochProductStatus status;
    std::vector<EpochLinkDiagnostic> diagnostics;
    std::optional<EpochProductPlan> plan;
};

/* One selector per receiver processing stream. Own immutable product inputs and
 * reject repeated/out-of-order begin_epoch calls. No mode change is permitted
 * when relinearizing an already selected epoch. */
class EpochProductSelector {
public:
    EpochProductSelector(Oracle oracle, SignalBiasStore broadcast_biases,
        EpochProductPolicy policy, std::optional<PreciseProductBundle> precise = std::nullopt);
    EpochProductSelector(const EpochProductSelector&) = delete;
    EpochProductSelector& operator=(const EpochProductSelector&) = delete;

    [[nodiscard]] EpochSelectionResult begin_epoch(GnssTime reception_time,
        GnssTime available_at, const EpochAntennaKinematics& antenna,
        const std::vector<EpochLinkRequest>& requests);

    [[nodiscard]] LockedEpochResult relinearize(const EpochProductPlan& plan,
        const EpochAntennaKinematics& antenna) const;

private:
    Oracle oracle_;
    SignalBiasStore broadcast_biases_;
    EpochProductPolicy policy_;
    std::optional<PreciseProductBundle> precise_;
    std::shared_ptr<const int> owner_;
    std::optional<GnssTime> last_epoch_;
    std::optional<ProductMode> last_mode_;
    std::string last_datum_;
    bool outage_{false};
    std::vector<EpochProductLink> last_links_;
};

/* Predict requested eligible rows only; corrections must be evaluated for
 * this link's actual mode, antenna reference and current geometry. */
[[nodiscard]] LinkObservationPrediction predict_epoch_link(
    const EpochProductLink& link, const ReceiverClock& clock,
    const PathCorrections& corrections, std::optional<double> ambiguity_cycles);

}
