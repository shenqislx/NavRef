#pragma once

#include "navref/core/chronos_clock_tracker.hpp"
#include "navref/fusion/tdcp_time_offset_calibrator.hpp"
#include "navref/io/ubx_reader.hpp"

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <optional>
#include <string>

namespace navref::experiment {

enum class TimeAnchorMode {
    WireOrder,
    CalibTagDeembedded
};

struct TimeCalibrationOptions {
    std::string receiver_id{"f9k"};
    /* Optional nominal oscillator rate in tick/s; if absent, estimated from session SPP anchors. */
    std::optional<double> nominal_rate_ticks_per_s{};
    std::optional<ThermalFeedforwardModel> thermal_feedforward{};
    TimeAnchorMode anchor_mode{TimeAnchorMode::WireOrder};
    std::size_t anchor_averaging{1};
    fusion::CalibrationWeighting weighting{fusion::CalibrationWeighting::StudentT};
    double min_offset_s{-0.5};
    double max_offset_s{0.5};
    std::size_t bootstrap_samples{2000};
    std::uint64_t bootstrap_seed{42};
    /* Optional evaluation window relative to the first solved SPP epoch, in seconds. */
    std::optional<double> evaluation_start_rel_s{};
    std::optional<double> evaluation_end_rel_s{};
};

struct TimeCalibrationOutputs {
    std::ostream* profile_csv{nullptr};
    std::ostream* residuals_csv{nullptr};
    std::ostream* anchors_csv{nullptr};
};

struct TimeCalibrationResult {
    io::UbxReaderStats reader_stats{};
    std::string rinex_version;
    std::uint64_t gps_lnav_records{0};
    std::uint64_t gps_cnav_records{0};
    std::uint64_t galileo_records{0};
    std::uint64_t beidou_records{0};
    std::uint64_t skipped_rinex_records{0};
    std::uint64_t imu_samples{0};
    std::uint64_t valid_rawx_epochs{0};
    std::uint64_t spp_solved_epochs{0};
    std::uint64_t spp_failed_epochs{0};
    std::uint64_t tdcp_intervals{0};
    std::uint64_t tdcp_failed_intervals{0};
    std::uint64_t deembedded_anchor_count{0};
    double nominal_rate_ticks_per_s{0.0};
    double empirical_rate_ticks_per_s{0.0};
    std::size_t chronos_updates{0};
    double chronos_final_drift_ppm{0.0};
    double chronos_post_warmup_innov_rms_ms{0.0};
    std::size_t hardware_latency_samples{0};
    std::optional<double> hardware_latency_median_ms{};
    std::optional<double> hardware_latency_p10_ms{};
    std::optional<double> hardware_latency_p90_ms{};
    fusion::TdcpTimeOffsetCalibrationResult calibration{};
    std::optional<PhysicalOffsetCalibration> handoff{};
    ClockSyncStatus final_sync_status{ClockSyncStatus::Unresolved};
    double horizontal_p95_m{0.0};
    double wall_time_s{0.0};
};

/**
 * @brief Return stable canonical name for a TimeAnchorMode value.
 * @param mode Anchor pairing strategy.
 * @return Lowercase string identifier.
 */
[[nodiscard]] const char* time_anchor_mode_name(TimeAnchorMode mode) noexcept;

/**
 * @brief Return stable canonical name for a TimeOffsetCalibrationStatus value.
 * @param status Calibration outcome status.
 * @return PascalCase status string.
 */
[[nodiscard]] const char* time_offset_calibration_status_name(
    fusion::TimeOffsetCalibrationStatus status) noexcept;

/**
 * @brief Return stable canonical name for a ClockSyncStatus value.
 * @param status Clock synchronization lifecycle state.
 * @return PascalCase status string.
 */
[[nodiscard]] const char* clock_sync_status_name(ClockSyncStatus status) noexcept;

/**
 * @brief Validate time-calibration pipeline options before decoding inputs.
 * @param options Caller options.
 * @return True if all bounds, receiver identity, averaging and optional models are valid.
 */
[[nodiscard]] bool valid_time_calibration_options(const TimeCalibrationOptions& options) noexcept;

/**
 * @brief Run end-to-end Phase 1.8 + 1.9b + 1.9c GNSS/IMU dynamic time-offset calibration.
 * @param ubx_stream Binary UBX recording containing ESF-RAW and RXM-RAWX (plus optional NAV-PVT/NAV-STATUS/ESF-MEAS).
 * @param nav_stream RINEX 3.04/3.05 or 4.00-4.02 multi-constellation broadcast navigation stream.
 * @param ubx_source_id Nonempty UBX input provenance identifier.
 * @param nav_source_id Nonempty RINEX navigation provenance identifier.
 * @param options Calibration policy and anchor mode options.
 * @param outputs Optional CSV diagnostic output streams (distinct, writable if nonnull).
 * @return Calibration outcome, diagnostics, hardware latency summary and optional PhysicalOffsetCalibration handoff.
 * @throws std::invalid_argument On invalid options or empty source identities.
 */
[[nodiscard]] TimeCalibrationResult calibrate_ubx_time_alignment(
    std::istream& ubx_stream,
    std::istream& nav_stream,
    const std::string& ubx_source_id,
    const std::string& nav_source_id,
    const TimeCalibrationOptions& options = {},
    TimeCalibrationOutputs outputs = {});

}
