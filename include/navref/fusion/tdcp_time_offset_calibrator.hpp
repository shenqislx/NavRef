#pragma once

#include "navref/core/chronos_clock_tracker.hpp"
#include "navref/core/gnss_time.hpp"
#include "navref/fusion/tdcp.hpp"
#include "navref/math/atlas.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace navref::fusion {

enum class CalibrationWeighting {
    StudentT,
    SmoothHuber
};

enum class TimeOffsetCalibrationStatus {
    Success,
    InvalidInput,
    InsufficientData,
    InsufficientExcitation,
    BoundaryOptimum,
    NumericalFailure
};

struct ImuCalibrationSample {
    /* Uncalibrated anchor-timeline timestamp (e.g. ChronosClockTracker::map_to_gpst()->anchor_time). */
    GnssTime anchor_time{GnssTime::from_gpst_ns(0)};
    /* Raw body-frame angular rate in rad/s. */
    Eigen::Vector3d gyro_radps{Eigen::Vector3d::Zero()};
    /* Raw body-frame specific force in m/s^2 (reaction to gravity when stationary). */
    Eigen::Vector3d accel_mps2{Eigen::Vector3d::Zero()};
};

struct TdcpCalibrationInterval {
    /* Physical GPST start and end epochs of the carrier-phase displacement interval. */
    GnssTime t0{GnssTime::from_gpst_ns(0)};
    GnssTime t1{GnssTime::from_gpst_ns(0)};
    /* Measured 3D GNSS antenna displacement over [t0, t1] in local NED metres. */
    Eigen::Vector3d displacement_ned_m{Eigen::Vector3d::Zero()};
    /* Symmetric positive definite 3x3 displacement covariance in NED m^2. */
    Eigen::Matrix3d covariance_ned_m2{Eigen::Matrix3d::Identity() * 1e-4};
};

struct TdcpTimeOffsetPolicy {
    /* Local normal gravity magnitude in m/s^2 (positive Down in NED). */
    double gravity_mps2{9.80665};
    /* Time-offset search bounds and coarse/fine grid spacing in seconds. */
    double min_offset_s{-0.5};
    double max_offset_s{0.5};
    double coarse_step_s{0.01};
    double fine_half_window_s{0.025};
    double fine_step_s{0.0005};
    /* Optional fixed evaluation window in physical GPST (defaults to all covered intervals). */
    std::optional<GnssTime> evaluation_start_time{};
    std::optional<GnssTime> evaluation_end_time{};
    /* Continuous-time IMU white noise and bias random-walk spectral densities. */
    double gyro_noise_radps_per_sqrt_hz{0.005};
    double accel_noise_mps2_per_sqrt_hz{0.05};
    double gyro_bias_rw_radps_per_sqrt_s{1e-4};
    double accel_bias_rw_mps2_per_sqrt_s{2e-3};
    double lever_arm_rw_m_per_sqrt_s{0.0};
    /* Initial 21-state ESKF prior standard deviations. */
    double initial_velocity_sigma_mps{0.5};
    double initial_tilt_sigma_rad{0.1};
    double initial_yaw_sigma_rad{0.5};
    double initial_accel_bias_sigma_mps2{0.3};
    double initial_gyro_bias_sigma_radps{0.01};
    Eigen::Vector3d initial_lever_arm_body_m{Eigen::Vector3d::Zero()};
    double initial_lever_arm_sigma_m{0.5};
    /* Optional explicit initial body-to-NED attitude override (auto-aligned if absent). */
    std::optional<Eigen::Quaterniond> initial_attitude_body_to_ned{};
    /* Isotropic TDCP measurement floor sigma added in quadrature (metres). */
    double tdcp_sigma_floor_m{0.015};
    /* Everywhere-continuous robust update weighting and profile scoring kernel. */
    CalibrationWeighting weighting{CalibrationWeighting::StudentT};
    double student_t_dof{4.0};
    double smooth_huber_delta{3.0};
    /* Maximum allowable gap between consecutive IMU samples during interval integration (seconds). */
    double max_imu_gap_s{0.25};
    /* Maximum TDCP outage propagated continuously before velocity re-seeding (seconds). */
    double max_tdcp_coast_s{10.0};
    /* Identifiability gates ensuring static or unexcited logs are never falsely calibrated. */
    std::size_t min_evaluated_intervals{10};
    double min_dynamic_displacement_m{0.5};
    std::size_t min_dynamic_intervals{5};
    double min_profile_curvature_inv_s2{1.0};
    /* Deterministic block-bootstrap configuration for temporal-correlation-aware uncertainty. */
    std::size_t bootstrap_block_size{5};
    std::size_t bootstrap_samples{1000};
    std::uint64_t bootstrap_seed{42};
};

struct TimeOffsetProfilePoint {
    double offset_s{0.0};
    double student_t_nll{0.0};
    double smooth_huber_nll{0.0};
    double horizontal_median_m{0.0};
    double horizontal_rms_m{0.0};
    Eigen::Vector3d lever_arm_body_m{Eigen::Vector3d::Zero()};
};

struct TdcpEpochResidual {
    GnssTime t0{GnssTime::from_gpst_ns(0)};
    GnssTime t1{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d innovation_ned_m{Eigen::Vector3d::Zero()};
    double mahalanobis_sq{0.0};
    double update_weight{1.0};
    double student_t_nll{0.0};
    double smooth_huber_nll{0.0};
};

struct TdcpEskfEvaluation {
    double offset_s{0.0};
    std::size_t evaluated_intervals{0};
    double student_t_nll{0.0};
    double smooth_huber_nll{0.0};
    double horizontal_median_m{0.0};
    double horizontal_rms_m{0.0};
    Eigen::Vector3d final_lever_arm_body_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d final_accel_bias_mps2{Eigen::Vector3d::Zero()};
    Eigen::Vector3d final_gyro_bias_radps{Eigen::Vector3d::Zero()};
    Eigen::Quaterniond initial_attitude_body_to_ned{Eigen::Quaterniond::Identity()};
    std::vector<TdcpEpochResidual> residuals;
};

struct TdcpTimeOffsetCalibrationResult {
    TimeOffsetCalibrationStatus status{TimeOffsetCalibrationStatus::InvalidInput};
    /* Calibrated physical offset in seconds: t_imu_phys = t_imu_anchor + optimal_offset_s. */
    double optimal_offset_s{0.0};
    /* Profile-likelihood curvature uncertainty 1 / sqrt(d^2 NLL / d(dt)^2) in seconds. */
    double profile_sigma_s{0.0};
    double bootstrap_median_s{0.0};
    double bootstrap_sigma_s{0.0};
    double ci95_low_s{0.0};
    double ci95_high_s{0.0};
    double profile_curvature_inv_s2{0.0};
    std::size_t evaluated_intervals{0};
    std::size_t dynamic_intervals{0};
    std::vector<TimeOffsetProfilePoint> coarse_profile;
    std::vector<TimeOffsetProfilePoint> fine_profile;
    std::optional<TdcpEskfEvaluation> optimal_evaluation;

    /**
     * @brief Export a conservative PhysicalOffsetCalibration for ChronosClockTracker.
     * @param source_id Nonempty provenance identifier for the calibration run.
     * @return Calibration record using max(profile_sigma_s, bootstrap_sigma_s), or nullopt if unsuccessful.
     */
    [[nodiscard]] std::optional<PhysicalOffsetCalibration> to_physical_offset_calibration(
        const std::string& source_id) const;
};

/**
 * @brief Compute WGS-84 Somigliana normal gravity with free-air altitude correction.
 * @param latitude_rad Finite geodetic latitude in radians.
 * @param ellipsoidal_height_m Finite ellipsoidal height in metres.
 * @return Local normal gravity magnitude in m/s^2.
 */
[[nodiscard]] double normal_gravity_mps2(
    double latitude_rad, double ellipsoidal_height_m = 0.0) noexcept;

/**
 * @brief Convert a solved ECEF TDCP displacement solution into a local NED calibration interval.
 * @param solution Valid multi-constellation TDCP displacement solution.
 * @param origin Geodetic reference point defining the local NED frame.
 * @return NED calibration interval, or nullopt if the solution or covariance is nonfinite/invalid.
 */
[[nodiscard]] std::optional<TdcpCalibrationInterval> make_tdcp_calibration_interval(
    const TdcpSolution& solution, const atlas::GeodeticPosition& origin) noexcept;

/**
 * @brief Validate a 21-state TDCP-ESKF time-offset calibration policy.
 * @param policy Calibration policy.
 * @return True if all bounds, noise densities, priors and identifiability gates are valid.
 */
[[nodiscard]] bool valid_tdcp_time_offset_policy(const TdcpTimeOffsetPolicy& policy) noexcept;

/**
 * @brief Evaluate the 21-state Delayed-State TDCP-ESKF at one candidate physical time offset.
 * @param imu_samples Strictly increasing 6-axis IMU samples on the uncalibrated anchor timeline.
 * @param tdcp_intervals Chronological non-overlapping TDCP displacement intervals in NED.
 * @param candidate_offset_s Candidate additive offset in seconds: t_imu_phys = t_imu_anchor + offset.
 * @param policy Filter, noise, weighting and evaluation window policy.
 * @return Evaluation diagnostics and per-epoch innovations, or nullopt on invalid input/failure.
 */
[[nodiscard]] std::optional<TdcpEskfEvaluation> evaluate_tdcp_eskf_offset(
    const std::vector<ImuCalibrationSample>& imu_samples,
    const std::vector<TdcpCalibrationInterval>& tdcp_intervals,
    double candidate_offset_s,
    const TdcpTimeOffsetPolicy& policy = {});

/**
 * @brief Calibrate physical IMU-to-GNSS time offset via smooth profile likelihood on the 21-state TDCP-ESKF.
 * @param imu_samples Strictly increasing 6-axis IMU samples on the uncalibrated anchor timeline.
 * @param tdcp_intervals Chronological non-overlapping TDCP displacement intervals in NED.
 * @param policy Search grid, ESKF, weighting, identifiability and block-bootstrap policy.
 * @return Calibration result with optimal offset, profile/bootstrap uncertainties, and diagnostics.
 */
[[nodiscard]] TdcpTimeOffsetCalibrationResult calibrate_tdcp_time_offset(
    const std::vector<ImuCalibrationSample>& imu_samples,
    const std::vector<TdcpCalibrationInterval>& tdcp_intervals,
    const TdcpTimeOffsetPolicy& policy = {});

}
