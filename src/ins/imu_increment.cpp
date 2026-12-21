#include "navref/ins/imu_increment.hpp"

#include <Eigen/Geometry>

#include <cmath>

namespace navref::ins {
namespace {

/**
 * @brief Validate common pairwise preconditions (validity, sync status, segment continuity, gap bounds).
 * @param s0 Start-of-interval IMU sample.
 * @param s1 End-of-interval IMU sample.
 * @param policy Synchronization, segment continuity and gap bounds.
 * @param dt_out Output interval duration in seconds when valid.
 * @return ImuIncrementStatus::Success or explicit diagnostic failure code.
 */
ImuIncrementStatus validate_sample_pair(
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    const ImuIncrementPolicy& policy,
    double& dt_out) noexcept {
    if (!valid_imu_increment_policy(policy) ||
        !valid_imu_rate_sample(s0) || !valid_imu_rate_sample(s1)) {
        return ImuIncrementStatus::InvalidSample;
    }
    if (policy.require_calibrated_time &&
        (s0.sync_status != ClockSyncStatus::PhysicalOffsetCalibrated ||
         s1.sync_status != ClockSyncStatus::PhysicalOffsetCalibrated)) {
        return ImuIncrementStatus::UncalibratedTime;
    }
    if (policy.require_same_clock_segment &&
        s0.clock_segment_id != s1.clock_segment_id) {
        return ImuIncrementStatus::ClockSegmentMismatch;
    }
    if (s1.physical_time <= s0.physical_time) {
        return ImuIncrementStatus::NonMonotonicTime;
    }
    const std::uint64_t dt_ns =
        static_cast<std::uint64_t>(s1.physical_time.gpst_ns()) -
        static_cast<std::uint64_t>(s0.physical_time.gpst_ns());
    const double dt_s = static_cast<double>(dt_ns) * 1e-9;
    if (!std::isfinite(dt_s) || dt_s <= 0.0) {
        return ImuIncrementStatus::NonMonotonicTime;
    }
    if (dt_s > policy.max_dt_s) {
        return ImuIncrementStatus::ExcessiveTimeGap;
    }
    dt_out = dt_s;
    return ImuIncrementStatus::Success;
}

}

/**
 * @brief Check structural validity of an instantaneous 6-axis IMU rate sample.
 * @param sample Instantaneous IMU sample.
 * @return True if valid flag is set and gyro/accel vectors are finite.
 */
bool valid_imu_rate_sample(const ImuRateSample& sample) noexcept {
    return sample.valid && sample.gyro_radps.allFinite() && sample.accel_mps2.allFinite();
}

/**
 * @brief Validate an IMU increment assembly policy.
 * @param policy Policy bounds and synchronization gates.
 * @return True if max_dt_s is finite and strictly positive.
 */
bool valid_imu_increment_policy(const ImuIncrementPolicy& policy) noexcept {
    return std::isfinite(policy.max_dt_s) && policy.max_dt_s > 0.0;
}

/**
 * @brief Linearly interpolate an instantaneous IMU rate sample at an intervening GPST epoch.
 * @param s0 Start-of-interval rate sample.
 * @param s1 End-of-interval rate sample (strictly later than s0).
 * @param target_time Intervening GPST instant in [s0.physical_time, s1.physical_time].
 * @param policy Synchronization, segment continuity and gap bounds.
 * @return Interpolated rate sample preserving piecewise-linear integral conservation, or nullopt on violation.
 * @see Mathematical Reference Section 1.
 */
std::optional<ImuRateSample> interpolate_imu_rate(
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    GnssTime target_time,
    const ImuIncrementPolicy& policy) noexcept {
    double dt_s = 0.0;
    if (validate_sample_pair(s0, s1, policy, dt_s) != ImuIncrementStatus::Success) {
        return std::nullopt;
    }
    const std::int64_t t0_ns = s0.physical_time.gpst_ns();
    const std::int64_t t1_ns = s1.physical_time.gpst_ns();
    const std::int64_t tm_ns = target_time.gpst_ns();
    if (tm_ns < t0_ns || tm_ns > t1_ns) {
        return std::nullopt;
    }
    if (tm_ns == t0_ns) {
        return s0;
    }
    if (tm_ns == t1_ns) {
        return s1;
    }
    const double eta =
        static_cast<double>(static_cast<std::uint64_t>(tm_ns) - static_cast<std::uint64_t>(t0_ns)) /
        static_cast<double>(static_cast<std::uint64_t>(t1_ns) - static_cast<std::uint64_t>(t0_ns));
    ImuRateSample out{};
    out.physical_time = target_time;
    out.sync_status = (s0.sync_status == s1.sync_status)
        ? s0.sync_status : ClockSyncStatus::Unresolved;
    out.gyro_radps = (1.0 - eta) * s0.gyro_radps + eta * s1.gyro_radps;
    out.accel_mps2 = (1.0 - eta) * s0.accel_mps2 + eta * s1.accel_mps2;
    if (s0.clock_segment_id && s1.clock_segment_id && *s0.clock_segment_id == *s1.clock_segment_id) {
        out.clock_segment_id = s0.clock_segment_id;
    }
    out.valid = out.gyro_radps.allFinite() && out.accel_mps2.allFinite();
    if (!out.valid) {
        return std::nullopt;
    }
    return out;
}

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
ImuIncrementResult build_imu_increment(
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    const Eigen::Vector3d& gyro_bias_radps,
    const Eigen::Vector3d& accel_bias_mps2,
    const ImuIncrementPolicy& policy) noexcept {
    ImuIncrementResult res{};
    if (!gyro_bias_radps.allFinite() || !accel_bias_mps2.allFinite()) {
        res.status = ImuIncrementStatus::InvalidSample;
        return res;
    }
    double dt_s = 0.0;
    const auto st = validate_sample_pair(s0, s1, policy, dt_s);
    if (st != ImuIncrementStatus::Success) {
        res.status = st;
        return res;
    }

    const Eigen::Vector3d w0 = s0.gyro_radps - gyro_bias_radps;
    const Eigen::Vector3d w1 = s1.gyro_radps - gyro_bias_radps;
    const Eigen::Vector3d f0 = s0.accel_mps2 - accel_bias_mps2;
    const Eigen::Vector3d f1 = s1.accel_mps2 - accel_bias_mps2;

    const Eigen::Vector3d w_mean = 0.5 * (w0 + w1);
    const Eigen::Vector3d f_mean = 0.5 * (f0 + f1);
    const Eigen::Vector3d dtheta_raw = w_mean * dt_s;
    const Eigen::Vector3d dv_raw = f_mean * dt_s;
    const double dt2 = dt_s * dt_s;

    /* Exact two-sample piecewise-linear coning and midpoint-frame sculling increments. */
    const Eigen::Vector3d coning = (dt2 / 12.0) * w0.cross(w1);
    const Eigen::Vector3d sculling = (dt2 / 12.0) * (w0.cross(f1) + f0.cross(w1));

    ImuIncrement inc{};
    inc.start_time = s0.physical_time;
    inc.end_time = s1.physical_time;
    inc.dt_s = dt_s;
    inc.delta_theta_rad = dtheta_raw + coning;
    inc.delta_velocity_mid_mps = dv_raw + sculling;
    inc.mean_angular_rate_radps = w_mean;
    inc.mean_specific_force_mps2 = f_mean;

    if (!inc.delta_theta_rad.allFinite() || !inc.delta_velocity_mid_mps.allFinite()) {
        res.status = ImuIncrementStatus::InvalidSample;
        return res;
    }
    res.status = ImuIncrementStatus::Success;
    res.increment = inc;
    return res;
}

}
