#pragma once

#include "navref/gnss/precise_observation_model.hpp"

#include <cstddef>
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
    Ready, PartialReady, NotRequested, UnsupportedSignal, UnknownHealth, Unhealthy,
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
    RequiredObservables ready{};
    std::optional<EpochLinkStatus> code_rejection{};
    std::optional<EpochLinkStatus> doppler_rejection{};
};

struct EpochProductAttempt {
    ProductMode mode;
    std::vector<EpochLinkDiagnostic> links;
    std::size_t required_links{0};
    std::size_t ready_links{0}; // At least one usable row.
    std::size_t eligible_rows{0};
    std::size_t ready_rows{0};
    std::size_t eligible_satellites{0};
    std::size_t ready_satellites{0};
};

enum class EpochProductStatus {
    Success, InvalidInput, NoEligibleObservations, ProductsUnavailable,
    GeometryFailure, StaleContext, LocalContextChanged
};

enum class ProductTransition {
    Initial, Unchanged, DatumChanged, AfterOutage
};

/* A conservative estimator notification, not an actual state reset. A stable
 * datum identity is caller-attested; unverified phase continuity is not implied. */
enum class LinkTransitionReason {
    NewLink, BroadcastRecordChanged, BroadcastBiasChanged,
    PreciseClockDiscontinuity, PreciseBiasChanged,
    LinkResumed, PhaseRowResumed, CodeRowResumed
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

enum class ReceptionTimeStatus {
    UnrefinedEpochTag,
    CallerAttestedPhysicalGpst,
    ClockCorrectedPhysicalGpst
};

class EpochProductSelector;

class EpochProductContext {
public:
    [[nodiscard]] ProductMode mode() const noexcept;
    [[nodiscard]] GnssTime epoch_time() const noexcept;
    [[nodiscard]] GnssTime reception_time() const noexcept;
    [[nodiscard]] ReceptionTimeStatus reception_time_status() const noexcept;
    [[nodiscard]] const std::vector<EpochProductLink>& links() const noexcept;
    [[nodiscard]] const EpochProductTransition& transition() const noexcept;

private:
    friend class EpochProductSelector;
    EpochProductContext(std::shared_ptr<const int> owner, ProductMode mode,
        GnssTime epoch_time, GnssTime reception_time,
        ReceptionTimeStatus reception_time_status, GnssTime available_at,
        std::vector<EpochProductLink> links, EpochProductTransition transition);
    std::shared_ptr<const int> owner_;
    ProductMode mode_;
    GnssTime epoch_time_;
    GnssTime reception_time_;
    ReceptionTimeStatus reception_time_status_{ReceptionTimeStatus::UnrefinedEpochTag};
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
    std::optional<EpochProductContext> context;
};

struct LockedEpochResult {
    EpochProductStatus status;
    std::vector<EpochLinkDiagnostic> diagnostics;
    std::optional<EpochProductContext> context;
};

/* One selector per receiver processing stream. Own immutable product inputs and
 * lock the requested product mode and datum for the entire stream; reject
 * repeated/out-of-order begin_epoch calls. Missing coverage never changes mode. */
class EpochProductSelector {
public:
    EpochProductSelector(Oracle oracle, SignalBiasStore broadcast_biases,
        EpochProductPolicy policy, std::optional<PreciseProductBundle> precise = std::nullopt);
    EpochProductSelector(const EpochProductSelector&) = delete;
    EpochProductSelector& operator=(const EpochProductSelector&) = delete;

    [[nodiscard]] EpochSelectionResult begin_epoch(GnssTime reception_time,
        GnssTime available_at, const EpochAntennaKinematics& antenna,
        const std::vector<EpochLinkRequest>& requests);

    [[nodiscard]] std::optional<EpochProductContext> restrict_links(const EpochProductContext& plan,
        const std::vector<std::size_t>& indices) const;

    /** @brief Keep only the requested observable types already eligible in context.
     * @param context Current selector-owned context. @param mask Observable types.
     * @return Nonempty projected context or absence; never adds a row or advances history. */
    [[nodiscard]] std::optional<EpochProductContext> restrict_observables(
        const EpochProductContext& context,RequiredObservables mask) const;

    [[nodiscard]] LockedEpochResult relinearize(const EpochProductContext& plan,
        const EpochAntennaKinematics& antenna) const;

    [[nodiscard]] LockedEpochResult refresh_local_context(const EpochProductContext& plan,
        const EpochAntennaKinematics& antenna) const;

    /* Outer iteration only: independently refresh initial product-available
     * links, keeping available subset and explicit product failure diagnostics. */
    [[nodiscard]] LockedEpochResult refresh_available_links(const EpochProductContext& initial,
        const EpochAntennaKinematics& antenna) const;

    /* Outer reception-time refinement: re-evaluate initial product-available
     * links at a separate physical reception GPST while preserving immutable
     * epoch_time(), selector history and product provenance invariants. */
    [[nodiscard]] LockedEpochResult refresh_available_links_at_reception(
        const EpochProductContext& initial, const EpochAntennaKinematics& antenna,
        GnssTime reception_time,
        ReceptionTimeStatus status = ReceptionTimeStatus::ClockCorrectedPhysicalGpst) const;

private:
    Oracle oracle_;
    SignalBiasStore broadcast_biases_;
    const EpochProductPolicy policy_;
    std::optional<PreciseProductBundle> precise_;
    std::shared_ptr<const int> owner_;
    std::optional<GnssTime> last_epoch_;
    std::optional<ProductMode> last_mode_;
    std::string last_datum_;
    bool outage_{false};
    std::vector<EpochProductLink> last_links_;
    // Last usable context per GPS satellite/signal, retained across partial gaps.
    std::vector<EpochProductLink> link_history_;
    // Last usable code context, even when phase/Doppler continued without code.
    std::vector<EpochProductLink> code_history_;
};

/**
 * @brief Resolve the canonical broadcast clock datum identifier from active constellations.
 * @param has_gps True if GPS rows are present.
 * @param has_galileo True if Galileo rows are present.
 * @param has_beidou True if BeiDou rows are present.
 * @return Canonical broadcast clock datum identifier for the constellation subset.
 */
[[nodiscard]] inline std::string broadcast_clock_datum(
    bool has_gps, bool has_galileo, bool has_beidou,
    bool has_qzss = false, bool has_glonass = false) {
    if (has_qzss || has_glonass) {
        std::string datum = has_gps ? "gps" : (has_galileo ? "galileo" :
            (has_beidou ? "beidou" : (has_qzss ? "qzss" : "glonass")));
        if (has_gps && has_galileo) datum += "-galileo";
        if ((has_gps || has_galileo) && has_beidou) datum += "-beidou";
        if (has_qzss && datum != "qzss") datum += "-qzss";
        if (has_glonass && datum != "glonass") datum += "-glonass";
        return datum + "-broadcast-reference";
    }
    if (has_gps && has_galileo && has_beidou) {
        return "gps-galileo-beidou-broadcast-reference";
    }
    if (has_gps && has_galileo) {
        return "gps-galileo-broadcast-if-reference";
    }
    if (has_gps && has_beidou) {
        return "gps-beidou-broadcast-reference";
    }
    if (has_galileo && has_beidou) {
        return "galileo-beidou-broadcast-reference";
    }
    if (has_galileo) {
        return "galileo-broadcast-if-reference";
    }
    if (has_beidou) {
        return "beidou-broadcast-b3i-reference";
    }
    return "gps-broadcast-if-reference";
}

/**
 * @brief Resolve the broadcast coordinate frame identifier from active constellations.
 * @param has_gps True if GPS rows are present.
 * @param has_galileo True if Galileo rows are present.
 * @return WGS84 when GPS is present, GTRF for Galileo without GPS, CGCS2000 for BeiDou-only.
 */
[[nodiscard]] inline std::string broadcast_frame(
    bool has_gps, bool has_galileo, bool has_qzss = false, bool has_glonass = false) {
    if (has_gps || has_qzss) {
        return "WGS84";
    }
    if (has_galileo) {
        return "GTRF";
    }
    if (has_glonass) {
        return "PZ-90";
    }
    return "CGCS2000";
}

/* Predict requested eligible rows only; corrections must be evaluated for
 * this link's actual mode, antenna reference and current geometry. */
[[nodiscard]] LinkObservationPrediction predict_epoch_link(
    const EpochProductLink& link, const ReceiverClock& clock,
    const PathCorrections& corrections, std::optional<double> ambiguity_cycles);

}
