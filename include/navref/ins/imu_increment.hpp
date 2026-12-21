#pragma once

#include "navref/core/chronos_clock_tracker.hpp"
#include "navref/core/gnss_time.hpp"

#include <Eigen/Core>

#include <cstdint>
#include <optional>

namespace navref::ins {

enum class ImuIncrementStatus {
    Success,
    InvalidSample,
    UncalibratedTime,
    ClockSegmentMismatch,
    NonMonotonicTime,
    ExcessiveTimeGap
};

struct ImuRateSample {
    /* Physical IMU sampling epoch in GPST. */
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    /* Explicit synchronization status; Unresolved or uncalibrated timestamps are gated by policy. */
    ClockSyncStatus sync_status{ClockSyncStatus::Unresolved};
    /* Raw body-frame angular rate in rad/s (body wrt inertial, expressed in body). */
    Eigen::Vector3d gyro_radps{Eigen::Vector3d::Zero()};
    /* Raw body-frame specific force in m/s^2. */
    Eigen::Vector3d accel_mps2{Eigen::Vector3d::Zero()};
    /* Optional native counter provenance for diagnostics and gap tracking. */
    std::optional<std::int64_t> native_tick{};
    std::optional<std::uint64_t> clock_segment_id{};
    /* False if any inertial axis was missing, clipped or flagged invalid. */
    bool valid{true};
};

struct ImuIncrement {
    GnssTime start_time{GnssTime::from_gpst_ns(0)};
    GnssTime end_time{GnssTime::from_gpst_ns(0)};
    double dt_s{0.0};
    /* Coning-corrected body rotation increment over [start_time, end_time], in rad. */
    Eigen::Vector3d delta_theta_rad{Eigen::Vector3d::Zero()};
    /* Sculling-corrected specific-force velocity increment in midpoint body frame b_mid, in m/s. */
    Eigen::Vector3d delta_velocity_mid_mps{Eigen::Vector3d::Zero()};
    /* Bias-corrected midpoint angular rate in rad/s (for error-state linearization). */
    Eigen::Vector3d mean_angular_rate_radps{Eigen::Vector3d::Zero()};
    /* Bias-corrected midpoint specific force in m/s^2 (for error-state linearization). */
    Eigen::Vector3d mean_specific_force_mps2{Eigen::Vector3d::Zero()};
};

struct ImuIncrementPolicy {
    /* Maximum permitted interval duration between consecutive samples, in seconds. */
    double max_dt_s{0.05};
    /* When true, require ClockSyncStatus::PhysicalOffsetCalibrated on both samples. */
    bool require_calibrated_time{true};
    /* When true, reject pairs spanning different non-empty clock_segment_id values. */
    bool require_same_clock_segment{true};
};

struct ImuIncrementResult {
    ImuIncrementStatus status{ImuIncrementStatus::InvalidSample};
    std::optional<ImuIncrement> increment{};
};

/**
 * @brief Check structural validity of an instantaneous 6-axis IMU rate sample.
 * @param sample Instantaneous IMU sample.
 * @return True if valid flag is set and gyro/accel vectors are finite.
 */
[[nodiscard]] bool valid_imu_rate_sample(const ImuRateSample& sample) noexcept;

/**
 * @brief Validate an IMU increment assembly policy.
 * @param policy Policy bounds and synchronization gates.
 * @return True if max_dt_s is finite and strictly positive.
 */
[[nodiscard]] bool valid_imu_increment_policy(const ImuIncrementPolicy& policy) noexcept;

/**
 * @brief Linearly interpolate an instantaneous IMU rate sample at an intervening GPST epoch.
 * @param s0 Start-of-interval rate sample.
 * @param s1 End-of-interval rate sample (strictly later than s0).
 * @param target_time Intervening GPST instant in [s0.physical_time, s1.physical_time].
 * @param policy Synchronization, segment continuity and gap bounds.
 * @return Interpolated rate sample preserving piecewise-linear integral conservation, or nullopt on violation.
 * @see Mathematical Reference Section 1.
 */
[[nodiscard]] std::optional<ImuRateSample> interpolate_imu_rate(
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    GnssTime target_time,
    const ImuIncrementPolicy& policy = {}) noexcept;

/**
 * @brief Assemble a two-sample coning- and sculling-corrected IMU increment from consecutive rate samples.
 * @param s0 Start-of-interval raw rate sample.
 * @param s1 End-of-interval raw rate sample.
 * @param gyro_bias_radps Current estimated gyroscope bias in body frame (rad/s).
 * @param accel_bias_mps2 Current estimated accelerometer bias in body frame (m/s^2).
 * @param policy Synchronization, segment continuity and maximum gap policy.
 * @return Assembled increment or explicit failure status without fabricating missing data.
 * @see Mathematical Reference Section 3 and docs/native-ins-design.md.
 */
[[nodiscard]] ImuIncrementResult build_imu_increment(
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    const Eigen::Vector3d& gyro_bias_radps,
    const Eigen::Vector3d& accel_bias_mps2,
    const ImuIncrementPolicy& policy = {}) noexcept;

}
