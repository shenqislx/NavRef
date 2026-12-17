#pragma once

#include "navref/core/chronos_clock_mapper.hpp"
#include "navref/core/gnss_time.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace navref {

enum class ClockSyncStatus {
    Unresolved,
    RelativeRateTracked,
    PhysicalOffsetCalibrated
};

enum class ClockResetMode {
    BiasOnly,
    FullReset,
    Reject
};

enum class ClockUpdateStatus {
    Initialized,
    Updated,
    InvalidInput,
    NonMonotonicTick,
    ResetRejected,
    InnovationRejected,
    NumericalFailure
};

struct ThermalFeedforwardModel {
    double reference_temperature_c{25.0};
    /* Nominal oscillator rate at reference_temperature_c, in tick/s. */
    double reference_rate_ticks_per_s{0.0};
    /* Linear thermal rate slope dr/dT in tick / (s * degC). */
    double rate_slope_ticks_per_s_per_c{0.0};
};

struct PhysicalOffsetCalibration {
    std::string source_id;
    /* Additive physical offset in seconds: t_sensor_phys = t_anchor_timeline + offset_s. */
    double offset_s{0.0};
    /* One-sigma calibration uncertainty in seconds, combined in quadrature when mapping. */
    double sigma_s{0.0};
};

struct ChronosClockPolicy {
    /* Caller-supplied nominal oscillator rate in tick/s (never hardcoded). */
    double nominal_rate_ticks_per_s{0.0};
    /* Prior initial state standard deviations. */
    double initial_bias_sigma_s{0.1};
    double initial_drift_sigma_sps{1e-4};
    /* Default measurement noise standard deviation in seconds. */
    double measurement_sigma_s{3e-3};
    /* Drift random-walk spectral density root sqrt(q_d) in s/s / sqrt(s). */
    double drift_random_walk_sps_per_sqrt_s{1.5e-7};
    /* Optional small bias random-walk spectral density root sqrt(q_b) in s / sqrt(s). */
    double bias_random_walk_s_per_sqrt_s{0.0};
    /* Optional cold-start process-noise inflation for the initial warmup duration. */
    double warmup_duration_s{0.0};
    double warmup_q_multiplier{1.0};
    /* Receiver clock reset handling. */
    ClockResetMode reset_mode{ClockResetMode::BiasOnly};
    double reset_bias_sigma_s{1.0};
    /* Optional dimensionless Mahalanobis innovation gate (sqrt(NIS)); absent disables gating. */
    std::optional<double> max_innovation_sigma{};
    /* Maximum nominal gap between anchor updates before holdover flag triggers on mapping. */
    double max_holdover_s{600.0};
    /* Optional calibrated thermal feedforward model (disabled by default). */
    std::optional<ThermalFeedforwardModel> thermal_feedforward{};
};

struct ClockAnchor {
    std::int64_t unwrapped_tick{0};
    /* Physical anchor GPST (e.g. t_phys = rcvTow - b_rcv from SPP). */
    GnssTime anchor_gpst{GnssTime::from_gpst_ns(0)};
    std::optional<double> temperature_c{};
    bool receiver_clock_reset{false};
};

struct ClockUpdateResult {
    ClockUpdateStatus status{ClockUpdateStatus::InvalidInput};
    ClockSyncStatus sync_status{ClockSyncStatus::Unresolved};
    std::uint64_t segment_id{0};
    double bias_s{0.0};
    double residual_drift_sps{0.0};
    double feedforward_drift_sps{0.0};
    double total_drift_sps{0.0};
    Eigen::Matrix2d covariance{Eigen::Matrix2d::Zero()};
    std::optional<double> innovation_s{};
    std::optional<double> nis{};
};

struct MappedClockTime {
    /* Time on the tracked anchor timeline (without physical offset). */
    GnssTime anchor_time{GnssTime::from_gpst_ns(0)};
    /* Physical sensor time (equals anchor_time + calibrated offset when PhysicalOffsetCalibrated). */
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    /* One-sigma uncertainty in seconds (includes calibration sigma in quadrature when calibrated). */
    double sigma_s{0.0};
    double holdover_s{0.0};
    bool within_holdover_limit{false};
    ClockSyncStatus status{ClockSyncStatus::Unresolved};
    std::uint64_t segment_id{0};
};

/**
 * @brief Validate a thermal feedforward clock model.
 * @param model Linear thermal rate model.
 * @return True if reference rate is positive finite and temperature/slope are finite.
 */
[[nodiscard]] bool valid_thermal_feedforward(const ThermalFeedforwardModel& model) noexcept;

/**
 * @brief Validate an explicit physical time-offset calibration record.
 * @param calibration Physical offset and uncertainty metadata.
 * @return True if source_id is nonempty, offset is finite and sigma is finite nonnegative.
 */
[[nodiscard]] bool valid_physical_offset_calibration(
    const PhysicalOffsetCalibration& calibration) noexcept;

/**
 * @brief Validate a ChronosClockTracker policy.
 * @param policy Tracker configuration.
 * @return True if all rates, sigmas, reset options and optional models are valid.
 */
[[nodiscard]] bool valid_chronos_clock_policy(const ChronosClockPolicy& policy) noexcept;

/**
 * @brief Two-state bias-drift Kalman tracker with optional thermal feedforward and explicit sync status.
 */
class ChronosClockTracker {
public:
    /**
     * @brief Construct an uninitialized Chronos clock tracker.
     * @param policy Validated clock tracker policy.
     * @throws std::invalid_argument If policy fails valid_chronos_clock_policy.
     */
    explicit ChronosClockTracker(ChronosClockPolicy policy);

    /**
     * @brief Process a single monotonic unwrapped-tick anchor observation.
     * @param anchor Anchor tick, physical GPST, optional temperature and reset indicator.
     * @param measurement_sigma_s Optional per-update measurement sigma override in seconds.
     * @return Update status, posterior state/covariance and innovation diagnostics.
     */
    [[nodiscard]] ClockUpdateResult update(
        const ClockAnchor& anchor,
        std::optional<double> measurement_sigma_s = std::nullopt);

    /**
     * @brief Average multiple consecutive same-segment anchors and perform one tracker update.
     * @param anchors Nonempty strictly increasing unwrapped-tick anchors without internal resets.
     * @param measurement_sigma_s Optional measurement sigma override in seconds for the averaged anchor
     *        (defaults to policy.measurement_sigma_s without automatic 1/sqrt(N) scaling).
     * @return Update status, posterior state/covariance and innovation diagnostics.
     */
    [[nodiscard]] ClockUpdateResult update_averaged(
        const std::vector<ClockAnchor>& anchors,
        std::optional<double> measurement_sigma_s = std::nullopt);

    /**
     * @brief Apply an explicitly calibrated physical sensor-to-GNSS time offset.
     * @param calibration Validated physical offset calibration record.
     * @return True if valid and applied, false otherwise (leaving existing state unchanged).
     */
    [[nodiscard]] bool set_physical_offset(PhysicalOffsetCalibration calibration);

    /**
     * @brief Remove any applied physical offset, downgrading PhysicalOffsetCalibrated to RelativeRateTracked.
     */
    void clear_physical_offset() noexcept;

    /**
     * @brief Map an unwrapped sensor tick to GPST with uncertainty and explicit sync status.
     * @param unwrapped_tick Unwrapped sensor tick in the active native counter domain.
     * @param temperature_c Optional sensor temperature in degC for thermal feedforward propagation.
     * @return Mapped time and uncertainty, or nullopt if tracker is unresolved or tick overflows.
     */
    [[nodiscard]] std::optional<MappedClockTime> map_to_gpst(
        std::int64_t unwrapped_tick,
        std::optional<double> temperature_c = std::nullopt) const noexcept;

    /**
     * @brief Export a frozen local affine ChronosClockMapper at the current tracker anchor.
     * @param temperature_c Optional sensor temperature in degC for effective local tick scale.
     * @return Local affine mapper reflecting physical offset if calibrated, or nullopt if unresolved.
     */
    [[nodiscard]] std::optional<ChronosClockMapper> snapshot_mapper(
        std::optional<double> temperature_c = std::nullopt) const noexcept;

    [[nodiscard]] ClockSyncStatus status() const noexcept;
    [[nodiscard]] bool initialized() const noexcept;
    [[nodiscard]] std::uint64_t segment_id() const noexcept;
    [[nodiscard]] std::size_t update_count() const noexcept;
    [[nodiscard]] std::size_t bias_reset_count() const noexcept;
    [[nodiscard]] const std::optional<PhysicalOffsetCalibration>& physical_offset() const noexcept;
    [[nodiscard]] double bias_s() const noexcept;
    [[nodiscard]] double residual_drift_sps() const noexcept;
    [[nodiscard]] const Eigen::Matrix2d& covariance() const noexcept;

private:
    [[nodiscard]] double feedforward_drift(std::optional<double> temperature_c) const noexcept;
    void populate_current_state(ClockUpdateResult& out) const noexcept;
    [[nodiscard]] ClockUpdateResult process_effective_anchor(
        double tick_offset_from_origin, GnssTime anchor_gpst, std::int64_t last_tick_int,
        std::optional<double> temperature_c, bool receiver_clock_reset,
        std::optional<double> measurement_sigma_s);

    ChronosClockPolicy policy_;
    bool initialized_{false};
    std::int64_t origin_tick_{0};
    GnssTime origin_time_{GnssTime::from_gpst_ns(0)};
    std::int64_t last_tick_int_{0};
    double last_tau_s_{0.0};
    std::optional<double> last_temperature_c_{};
    Eigen::Vector2d state_{Eigen::Vector2d::Zero()};
    Eigen::Matrix2d covariance_{Eigen::Matrix2d::Zero()};
    std::uint64_t segment_id_{0};
    std::size_t update_count_{0};
    std::size_t bias_reset_count_{0};
    std::optional<PhysicalOffsetCalibration> physical_offset_{};
};

}
