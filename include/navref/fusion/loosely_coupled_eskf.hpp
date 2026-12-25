#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/nav_state.hpp"
#include "navref/fusion/doppler.hpp"
#include "navref/fusion/spp.hpp"
#include "navref/fusion/tdcp.hpp"
#include "navref/ins/error_model.hpp"
#include "navref/ins/imu_increment.hpp"
#include "navref/ins/mechanization.hpp"
#include "navref/math/numerical.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cstddef>
#include <optional>
#include <vector>

namespace navref::fusion {

enum class EskfRobustKernel {
    None,
    Huber,
    SmoothHuber,
    StudentT
};

struct EskfRobustPolicy {
    EskfRobustKernel kernel{EskfRobustKernel::Huber};
    /* Degrees of freedom nu > 0 for StudentT: w = nu / (nu + maha2). */
    double student_t_dof{6.0};
    /* Transition threshold k > 0 for Huber and SmoothHuber on sqrt(maha2). */
    double huber_threshold{3.0};
    /* Positive lower weight floor in (0, 1] preventing singular effective covariance. */
    double min_weight{1e-4};
    /* Optional hard chi-squared gate on nominal Mahalanobis^2; absent disables hard rejection. */
    std::optional<double> max_mahalanobis_sq{};
};

struct EskfInitialUncertainty {
    double position_sigma_m{3.0};
    double velocity_sigma_mps{0.5};
    /* Local NED horizontal tilt (roll/pitch) 1-sigma uncertainty in radians. */
    double tilt_sigma_rad{0.1};
    /* Local NED vertical-axis yaw 1-sigma uncertainty in radians. */
    double yaw_sigma_rad{0.75};
    double gyro_bias_sigma_radps{0.01};
    double accel_bias_sigma_mps2{0.3};
    /* Rigid IMU-to-GNSS-antenna lever arm in body frame (m) and prior 1-sigma when estimated. */
    Eigen::Vector3d lever_arm_body_m{Eigen::Vector3d::Zero()};
    double lever_arm_sigma_m{0.25};
};

struct LooselyCoupledEskfPolicy {
    ins::ImuIncrementPolicy imu_policy{};
    ins::InsNoisePolicy noise_policy{};
    ins::ErrorDiscretizationMethod discretization_method{
        ins::ErrorDiscretizationMethod::FastSecondOrder};
    /* When true, augment the 15D INS error state with 3D body-frame lever arm l^b (indices 15..17). */
    bool estimate_lever_arm{false};
    /* Optional lever-arm random-walk spectral density root in m / sqrt(s) (0 = constant parameter). */
    double lever_arm_rw_m_per_sqrt_s{0.0};
    /* Maximum timestamp mismatch in seconds when verifying TDCP clone anchor alignment. */
    double tdcp_anchor_time_tolerance_s{1e-6};
    /* Per-measurement-type robust weighting and optional chi-squared gating policies. */
    EskfRobustPolicy position_robust{EskfRobustKernel::Huber, 6.0, 3.0, 1e-4, std::nullopt};
    EskfRobustPolicy velocity_robust{EskfRobustKernel::Huber, 6.0, 3.0, 1e-4, std::nullopt};
    EskfRobustPolicy tdcp_robust{EskfRobustKernel::StudentT, 4.0, 3.0, 1e-4, std::nullopt};
    EskfRobustPolicy zupt_robust{EskfRobustKernel::Huber, 6.0, 3.0, 1e-4, std::nullopt};
    EskfRobustPolicy zaru_robust{EskfRobustKernel::Huber, 6.0, 3.0, 1e-4, std::nullopt};
    EskfRobustPolicy nhc_robust{EskfRobustKernel::Huber, 6.0, 3.0, 1e-4, std::nullopt};
    /* Optional isotropic measurement sigma floors added in quadrature to caller R_m. */
    double position_sigma_floor_m{0.0};
    double velocity_sigma_floor_mps{0.0};
    double tdcp_sigma_floor_m{0.0};
};

struct StaticDetectionPolicy {
    std::size_t min_samples{10};
    double min_window_s{0.4};
    double max_gyro_std_radps{0.02};
    double max_accel_std_mps2{0.08};
    double max_mean_gyro_radps{0.05};
    double max_gravity_residual_mps2{0.5};
    double max_gnss_speed_mps{0.3};
};

struct StaticDetectionResult {
    bool is_static{false};
    std::size_t sample_count{0};
    double window_duration_s{0.0};
    Eigen::Vector3d mean_gyro_radps{Eigen::Vector3d::Zero()};
    Eigen::Vector3d mean_accel_mps2{Eigen::Vector3d::Zero()};
    double gyro_std_radps{0.0};
    double accel_std_mps2{0.0};
    double gravity_residual_mps2{0.0};
};

struct CoarseAlignmentResult {
    NavState state{};
    /* ZYX aerospace body-to-NED Euler angles in radians (roll, pitch, yaw). */
    double roll_rad{0.0};
    double pitch_rad{0.0};
    double yaw_rad{0.0};
    double gravity_magnitude_mps2{0.0};
};

struct KinematicMotionPair {
    /* Leveled-frame (zero-yaw NED) horizontal/3D velocity increment integrated from IMU over [t0, t1]. */
    Eigen::Vector3d delta_v_leveled_mps{Eigen::Vector3d::Zero()};
    /* True NED velocity increment from GNSS (Doppler or TDCP mean-velocity difference) over [t0, t1]. */
    Eigen::Vector3d delta_v_ned_mps{Eigen::Vector3d::Zero()};
};

struct KinematicYawAlignmentResult {
    /* Heading rotation around local Down mapping leveled IMU frame to NED, in (-pi, pi] rad. */
    double yaw_rad{0.0};
    std::size_t pairs_used{0};
    /* Vector-sum coherence score in [0, 1] measuring consistency across excited motion pairs. */
    double coherence{0.0};
};

enum class TwoStageAlignmentPhase {
    WaitingForStatic,
    CollectingMotion,
    Ready
};

struct TwoStageAlignmentPolicy {
    StaticDetectionPolicy static_policy{};
    ins::ImuIncrementPolicy imu_policy{};
    /* Minimum GNSS horizontal speed in m/s before a motion pair may be formed. */
    double min_horizontal_speed_mps{3.0};
    /* Minimum horizontal velocity-change norm in m/s required to keep a Kabsch pair. */
    double min_horizontal_dv_mps{0.25};
    /* Minimum Kabsch coherence in (0, 1] required to accept kinematic yaw. */
    double min_coherence{0.90};
    std::size_t min_motion_pairs{4};
    /* Minimum elapsed motion-collection span in seconds. */
    double min_motion_span_s{4.0};
};

struct TwoStageAlignmentResult {
    CoarseAlignmentResult coarse{};
    KinematicYawAlignmentResult yaw{};
    /* Current-epoch state: yaw-corrected attitude with GNSS position and velocity. */
    NavState state{};
    TwoStageAlignmentPhase phase{TwoStageAlignmentPhase::WaitingForStatic};
};

struct BodyToVehicleCalibrationPolicy {
    double min_horizontal_speed_mps{5.0};
    double max_abs_yaw_rate_radps{0.08};
    double max_lateral_specific_force_mps2{0.8};
    std::size_t min_samples{15};
    /* Maximum accepted RMS rotation residual of retained mounting samples, in radians. */
    double max_residual_rms_rad{0.12};
};

struct BodyToVehicleCalibrationResult {
    /* Body-to-vehicle rotation R_b^v with vehicle x forward, y right, z down. */
    Eigen::Quaterniond body_to_vehicle{Eigen::Quaterniond::Identity()};
    std::size_t samples_used{0};
    double residual_rms_rad{0.0};
};

struct GnssPositionMeasurement {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Matrix3d covariance_ecef_m2{Eigen::Matrix3d::Identity()};
};

struct GnssVelocityMeasurement {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d velocity_ecef_mps{Eigen::Vector3d::Zero()};
    Eigen::Matrix3d covariance_ecef_mps2{Eigen::Matrix3d::Identity()};
    /* Optional raw body angular rate at measurement epoch for lever-arm velocity compensation. */
    std::optional<Eigen::Vector3d> raw_gyro_radps{};
};

struct TdcpDisplacementMeasurement {
    GnssTime t0{GnssTime::from_gpst_ns(0)};
    GnssTime t1{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d displacement_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Matrix3d covariance_ecef_m2{Eigen::Matrix3d::Identity() * 1e-4};
};

struct ZuptMeasurement {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    double velocity_sigma_mps{0.02};
};

struct ZaruMeasurement {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d raw_gyro_radps{Eigen::Vector3d::Zero()};
    double gyro_sigma_radps{0.005};
};

struct NhcMeasurement {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    /* Explicit caller-attested body-to-vehicle rotation R_b^v (vehicle x = forward, y = lateral, z = vertical). */
    Eigen::Quaterniond body_to_vehicle{Eigen::Quaterniond::Identity()};
    /* Optional rigid lever arm from IMU origin to vehicle non-holonomic reference point in body frame (m). */
    Eigen::Vector3d vehicle_lever_arm_body_m{Eigen::Vector3d::Zero()};
    /* Optional raw body angular rate at measurement epoch (used when vehicle_lever_arm_body_m != 0). */
    std::optional<Eigen::Vector3d> raw_gyro_radps{};
    double lateral_sigma_mps{0.15};
    double vertical_sigma_mps{0.15};
};

struct TdcpClonedPose {
    GnssTime physical_time{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Quaterniond attitude_body_to_ecef{Eigen::Quaterniond::Identity()};
};

struct EskfMeasurementModel {
    /* Measurement innovation r = z - h(x). */
    Eigen::VectorXd innovation;
    /* Exact measurement Jacobian H = dh(x boxplus delta) / d(delta) evaluated at delta = 0. */
    Eigen::MatrixXd H;
    /* Symmetric positive-definite nominal measurement covariance R_m. */
    Eigen::MatrixXd R;
};

enum class EskfPropagationStatus {
    Success,
    NotInitialized,
    InvalidTime,
    ImuDataFailure,
    MechanizationFailure,
    ErrorModelFailure,
    NumericalFailure
};

struct EskfPropagationResult {
    EskfPropagationStatus status{EskfPropagationStatus::NotInitialized};
    ins::ImuIncrementStatus imu_status{ins::ImuIncrementStatus::Success};
    ins::InsMechanizationStatus mechanization_status{ins::InsMechanizationStatus::Success};
    std::size_t steps_propagated{0};
    double total_dt_s{0.0};
    /* Composite 15x15 discrete INS transition Phi across the propagated interval. */
    InsErrorCovariance phi_15{InsErrorCovariance::Identity()};
    /* Composite 15x15 discrete INS process covariance Q_d across the propagated interval. */
    InsErrorCovariance q_d_15{InsErrorCovariance::Zero()};
};

enum class EskfUpdateStatus {
    Success,
    NotInitialized,
    InvalidMeasurement,
    MissingTdcpClone,
    TimestampMismatch,
    RejectedByGate,
    NumericalFailure
};

struct EskfUpdateResult {
    EskfUpdateStatus status{EskfUpdateStatus::InvalidMeasurement};
    Eigen::VectorXd innovation;
    /* Nominal Mahalanobis^2 = r^T (H P H^T + R)^{-1} r before robust downweighting. */
    double nis{0.0};
    /* Applied continuous robust weight in [min_weight, 1.0] (0.0 if rejected by hard gate). */
    double robust_weight{1.0};
    /* Injected 15D core INS tangent correction (zero if rejected). */
    InsErrorState injected_ins_error{InsErrorState::Zero()};
    /* Core 15x15 SO(3) right-Jacobian reset matrix applied to P_post. */
    InsErrorCovariance reset_jacobian_15{InsErrorCovariance::Identity()};
    /* Injected 3D lever-arm error correction when online lever-arm estimation is active. */
    std::optional<Eigen::Vector3d> injected_lever_arm_error_m{};
};

/**
 * @brief Validate a robust ESKF update kernel policy.
 * @param policy Robust kernel and optional chi-squared gate parameters.
 * @return True if all parameters are finite and within admissible domains.
 */
[[nodiscard]] bool valid_eskf_robust_policy(const EskfRobustPolicy& policy) noexcept;

/**
 * @brief Validate initial ESKF prior uncertainty parameters.
 * @param uncertainty Initial standard deviations and body-frame lever arm.
 * @return True if all sigmas are strictly positive finite and lever arm is finite.
 */
[[nodiscard]] bool valid_eskf_initial_uncertainty(
    const EskfInitialUncertainty& uncertainty) noexcept;

/**
 * @brief Validate a complete loosely coupled GNSS/INS ESKF policy.
 * @param policy IMU, noise, discretization, lever-arm and robust update policies.
 * @return True if all sub-policies and floors are valid.
 */
[[nodiscard]] bool valid_loosely_coupled_eskf_policy(
    const LooselyCoupledEskfPolicy& policy) noexcept;

/**
 * @brief Validate a static-window detection policy.
 * @param policy Sample count, duration and dispersion limits.
 * @return True if all thresholds are finite and positive.
 */
[[nodiscard]] bool valid_static_detection_policy(
    const StaticDetectionPolicy& policy) noexcept;

/**
 * @brief Compute the continuous robust ESKF measurement weight for a nominal Mahalanobis^2 statistic.
 * @param mahalanobis_sq Nonnegative squared Mahalanobis innovation norm.
 * @param policy Robust kernel parameters.
 * @return Weight in [policy.min_weight, 1.0].
 */
[[nodiscard]] double compute_eskf_robust_weight(
    double mahalanobis_sq, const EskfRobustPolicy& policy) noexcept;

/**
 * @brief Inspect ESKF covariance symmetry and PSD in normalized dimensionless correlation coordinates.
 * @param covariance Square covariance matrix (15x15, 18x18, 21x21 or 24x24).
 * @param tolerance Dimensionless symmetry and minimum-eigenvalue tolerance.
 * @return Covariance diagnostics on correlation-normalized coordinates, or nullopt if invalid/nonfinite.
 */
[[nodiscard]] std::optional<CovarianceDiagnostics> inspect_eskf_covariance(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,
    double tolerance = 1e-10) noexcept;

/**
 * @brief Detect whether an IMU rate window represents a stationary vehicle interval.
 * @param samples Chronological instantaneous IMU rate samples over the candidate window.
 * @param position_ecef_m Optional ECEF position for exact local WGS-84 gravity reference.
 * @param gnss_speed_mps Optional external GNSS speed confirmation in m/s.
 * @param policy Static detection thresholds.
 * @return Static detection summary including sample means, standard deviations and gravity residual.
 */
[[nodiscard]] StaticDetectionResult detect_static_window(
    const std::vector<ins::ImuRateSample>& samples,
    const std::optional<Eigen::Vector3d>& position_ecef_m = std::nullopt,
    const std::optional<double>& gnss_speed_mps = std::nullopt,
    const StaticDetectionPolicy& policy = {}) noexcept;

/**
 * @brief Compute local NED course-over-ground yaw in (-pi, pi] rad from ECEF position and velocity.
 * @param position_ecef_m ECEF position in metres.
 * @param velocity_ecef_mps ECEF velocity in m/s.
 * @param min_horizontal_speed_mps Minimum horizontal speed threshold in m/s (default 3.0 m/s).
 * @return Heading angle clockwise from North around Down, or nullopt below threshold or on invalid input.
 */
[[nodiscard]] std::optional<double> compute_course_over_ground_yaw_rad(
    const Eigen::Vector3d& position_ecef_m,
    const Eigen::Vector3d& velocity_ecef_mps,
    double min_horizontal_speed_mps = 3.0) noexcept;

/**
 * @brief Perform coarse static leveling and optional gyro-bias seeding directly in ECEF.
 * @param position_ecef_m Initial IMU-origin ECEF position in metres.
 * @param velocity_ecef_mps Initial IMU-origin ECEF velocity in m/s.
 * @param mean_accel_mps2 Mean stationary body specific force in m/s^2.
 * @param mean_gyro_radps Mean stationary body angular rate in rad/s.
 * @param initial_yaw_ned_rad Initial heading around local Down (radians, clockwise from North).
 * @param body_to_vehicle Optional explicit body-to-vehicle rotation R_b^v; when provided,
 *        initial_yaw_ned_rad specifies vehicle heading rather than body heading.
 * @param estimate_gyro_bias When true, seed gyro bias as mean_gyro - R_e^b * omega_ie^e.
 * @return Aligned ECEF NavState and body-to-NED Euler diagnostics, or nullopt on invalid inputs.
 */
[[nodiscard]] std::optional<CoarseAlignmentResult> align_coarse_leveling(
    const Eigen::Vector3d& position_ecef_m,
    const Eigen::Vector3d& velocity_ecef_mps,
    const Eigen::Vector3d& mean_accel_mps2,
    const Eigen::Vector3d& mean_gyro_radps,
    double initial_yaw_ned_rad = 0.0,
    const std::optional<Eigen::Quaterniond>& body_to_vehicle = std::nullopt,
    bool estimate_gyro_bias = true) noexcept;

/**
 * @brief Resolve mounting-agnostic 2D heading rotation from matched leveled IMU and NED GNSS velocity increments.
 * @param pairs Matched dynamic motion pairs (delta_v_leveled_mps vs delta_v_ned_mps).
 * @param min_horizontal_dv_mps Minimum horizontal velocity change norm in m/s required to include a pair.
 * @return Optimal Kabsch yaw angle around local Down and coherence score, or nullopt if unexcited.
 */
[[nodiscard]] std::optional<KinematicYawAlignmentResult> align_kinematic_yaw_from_acceleration(
    const std::vector<KinematicMotionPair>& pairs,
    double min_horizontal_dv_mps = 0.3) noexcept;

/**
 * @brief Validate a two-stage static-then-kinematic yaw alignment policy.
 * @param policy Static, IMU, speed, excitation and coherence gates.
 * @return True if nested policies and scalar gates are finite and admissible.
 */
[[nodiscard]] bool valid_two_stage_alignment_policy(
    const TwoStageAlignmentPolicy& policy) noexcept;

/**
 * @brief Validate a straight-drive body-to-vehicle mounting calibration policy.
 * @param policy Speed, yaw-rate, sample-count and residual gates.
 * @return True if all thresholds are finite and admissible.
 */
[[nodiscard]] bool valid_body_to_vehicle_calibration_policy(
    const BodyToVehicleCalibrationPolicy& policy) noexcept;

/**
 * @brief Rebuild a coarse-leveled ECEF attitude with a new local-NED heading.
 * @param position_ecef_m ECEF position in metres.
 * @param current_attitude_body_to_ecef Current body-to-ECEF attitude.
 * @param yaw_ned_rad Target heading around local Down (radians, clockwise from North).
 * @return Body-to-ECEF quaternion with the current roll/pitch and the supplied yaw, or nullopt.
 */
[[nodiscard]] std::optional<Eigen::Quaterniond> attitude_with_ned_yaw(
    const Eigen::Vector3d& position_ecef_m,
    const Eigen::Quaterniond& current_attitude_body_to_ecef,
    double yaw_ned_rad) noexcept;

/**
 * @brief Two-stage INS alignment: static leveling, then kinematic Kabsch yaw from IMU/GNSS motion.
 *
 * Stage 1 stores a yaw-zero coarse leveling and gyro-bias seed from a detected static window.
 * Stage 2 open-loop propagates that leveled state and forms Kabsch pairs from leveled IMU and
 * NED GNSS velocity increments. ESF-ALG is never consulted.
 */
class TwoStageInsAligner {
public:
    explicit TwoStageInsAligner(const TwoStageAlignmentPolicy& policy = {});

    [[nodiscard]] bool valid_policy() const noexcept;
    [[nodiscard]] TwoStageAlignmentPhase phase() const noexcept;
    void reset() noexcept;

    /**
     * @brief Attempt stage-1 static leveling from one GNSS epoch and a trailing IMU window.
     * @param time Physical GNSS epoch.
     * @param position_ecef_m GNSS/IMU ECEF position seed in metres.
     * @param velocity_ecef_mps GNSS ECEF velocity seed in m/s.
     * @param imu_window Chronological IMU samples covering the static detection window.
     * @return True if a static window was accepted and yaw-zero leveling succeeded.
     */
    [[nodiscard]] bool ingest_static_epoch(
        GnssTime time,
        const Eigen::Vector3d& position_ecef_m,
        const Eigen::Vector3d& velocity_ecef_mps,
        const std::vector<ins::ImuRateSample>& imu_window) noexcept;

    /**
     * @brief Propagate the leveled open-loop state and accumulate one kinematic yaw pair.
     * @param time Physical GNSS epoch, strictly after the previous alignment epoch.
     * @param position_ecef_m GNSS ECEF position in metres.
     * @param velocity_ecef_mps GNSS ECEF velocity in m/s.
     * @param imu_cover Chronological IMU samples covering [previous_time, time], including a
     *        sample at or after the static GNSS epoch when the static window ended early.
     * @return True if the epoch was consumed; false on policy, timing or IMU failure.
     */
    [[nodiscard]] bool ingest_motion_epoch(
        GnssTime time,
        const Eigen::Vector3d& position_ecef_m,
        const Eigen::Vector3d& velocity_ecef_mps,
        const std::vector<ins::ImuRateSample>& imu_cover) noexcept;

    /**
     * @brief Return the completed two-stage alignment when kinematic yaw is accepted.
     * @return Alignment result at the completing GNSS epoch, or nullopt while incomplete.
     */
    [[nodiscard]] std::optional<TwoStageAlignmentResult> result() const noexcept;

private:
    TwoStageAlignmentPolicy policy_{};
    bool policy_valid_{false};
    TwoStageAlignmentPhase phase_{TwoStageAlignmentPhase::WaitingForStatic};
    CoarseAlignmentResult coarse_{};
    NavState open_loop_state_{};
    GnssTime last_time_{GnssTime::from_gpst_ns(0)};
    Eigen::Vector3d last_gnss_velocity_ecef_mps_{Eigen::Vector3d::Zero()};
    Eigen::Vector3d last_leveled_velocity_mps_{Eigen::Vector3d::Zero()};
    std::vector<KinematicMotionPair> pairs_{};
    std::optional<ins::ImuRateSample> last_imu_{};
    std::optional<KinematicYawAlignmentResult> yaw_{};
    double motion_span_s_{0.0};
};

/**
 * @brief Online body-to-vehicle mounting estimator from straight GNSS course and INS attitude.
 *
 * Vehicle axes are x forward, y right, z down. Samples are accepted only during sufficiently
 * fast, low-yaw-rate motion after INS heading is usable. ESF-ALG is never consulted.
 */
class BodyToVehicleMountingCalibrator {
public:
    explicit BodyToVehicleMountingCalibrator(
        const BodyToVehicleCalibrationPolicy& policy = {});

    [[nodiscard]] bool valid_policy() const noexcept;
    void reset() noexcept;
    [[nodiscard]] std::size_t sample_count() const noexcept;

    /**
     * @brief Offer one straight-drive sample for mounting calibration.
     * @param state Current INS nominal state.
     * @param gnss_velocity_ecef_mps GNSS ECEF velocity in m/s.
     * @param raw_gyro_radps Raw body angular rate in rad/s.
     * @param raw_accel_mps2 Raw body specific force in m/s^2.
     * @return True if the sample passed the straight-drive gates and was retained.
     */
    [[nodiscard]] bool add_sample(
        const NavState& state,
        const Eigen::Vector3d& gnss_velocity_ecef_mps,
        const Eigen::Vector3d& raw_gyro_radps,
        const Eigen::Vector3d& raw_accel_mps2) noexcept;

    /**
     * @brief Return the averaged body-to-vehicle rotation when sample count and residual gates pass.
     * @return Mounting calibration, or nullopt while incomplete or inconsistent.
     */
    [[nodiscard]] std::optional<BodyToVehicleCalibrationResult> result() const noexcept;

private:
    BodyToVehicleCalibrationPolicy policy_{};
    bool policy_valid_{false};
    std::vector<Eigen::Matrix3d> samples_r_b_v_{};
};

/**
 * @brief Pure measurement model for ECEF GNSS antenna position updates with rigid lever arm.
 * @param state Nominal ECEF NavState.
 * @param lever_arm_body_m Rigid IMU-to-antenna lever arm in body frame (m).
 * @param estimate_lever_arm True if error state includes 3D lever-arm block at columns 15..17.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement GNSS position observation and covariance.
 * @param sigma_floor_m Nonnegative isotropic floor sigma added in quadrature to R_m.
 * @return Innovation, exact Jacobian H and nominal covariance R_m, or nullopt on invalid inputs.
 * @see Mathematical Reference Sections 5 and 6.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_gnss_position_model(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    bool estimate_lever_arm,
    int active_state_dim,
    const GnssPositionMeasurement& measurement,
    double sigma_floor_m = 0.0) noexcept;

/**
 * @brief Pure measurement model for ECEF GNSS antenna velocity updates with rigid lever arm.
 * @param state Nominal ECEF NavState.
 * @param lever_arm_body_m Rigid IMU-to-antenna lever arm in body frame (m).
 * @param raw_gyro_radps Raw body angular rate at measurement epoch (rad/s).
 * @param estimate_lever_arm True if error state includes 3D lever-arm block at columns 15..17.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement GNSS velocity observation and covariance.
 * @param sigma_floor_mps Nonnegative isotropic floor sigma added in quadrature to R_m.
 * @return Innovation, exact Jacobian H and nominal covariance R_m, or nullopt on invalid inputs.
 * @see Mathematical Reference Sections 5 and 6.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_gnss_velocity_model(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    const Eigen::Vector3d& raw_gyro_radps,
    bool estimate_lever_arm,
    int active_state_dim,
    const GnssVelocityMeasurement& measurement,
    double sigma_floor_mps = 0.0) noexcept;

/**
 * @brief Pure measurement model for stochastic-cloning ECEF TDCP antenna displacement updates.
 * @param state Nominal ECEF NavState at t1.
 * @param cloned_pose Cloned nominal ECEF pose (r0, q0) at t0.
 * @param lever_arm_body_m Rigid IMU-to-antenna lever arm in body frame (m).
 * @param estimate_lever_arm True if error state includes 3D lever-arm block at columns 15..17.
 * @param clone_offset Starting column index of [dr0^e, dtheta0^b] in the augmented error state.
 * @param active_state_dim Total augmented error-state dimension (clone_offset + 6).
 * @param measurement TDCP displacement observation and covariance.
 * @param sigma_floor_m Nonnegative isotropic floor sigma added in quadrature to R_m.
 * @return Innovation, exact Jacobian H and nominal covariance R_m, or nullopt on invalid inputs.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_tdcp_displacement_model(
    const NavState& state,
    const TdcpClonedPose& cloned_pose,
    const Eigen::Vector3d& lever_arm_body_m,
    bool estimate_lever_arm,
    int clone_offset,
    int active_state_dim,
    const TdcpDisplacementMeasurement& measurement,
    double sigma_floor_m = 0.0) noexcept;

/**
 * @brief Pure measurement model for zero-velocity updates (ZUPT) in ECEF.
 * @param state Nominal ECEF NavState.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement ZUPT epoch and 1-sigma velocity noise.
 * @return Innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_zupt_model(
    const NavState& state,
    int active_state_dim,
    const ZuptMeasurement& measurement) noexcept;

/**
 * @brief Pure measurement model for Earth-rate-aware zero-angular-rate updates (ZARU).
 * @param state Nominal ECEF NavState.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement Stationary raw gyro rate and 1-sigma noise.
 * @return Innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_zaru_model(
    const NavState& state,
    int active_state_dim,
    const ZaruMeasurement& measurement) noexcept;

/**
 * @brief Pure measurement model for opt-in vehicle non-holonomic constraints (lateral and vertical v = 0).
 * @param state Nominal ECEF NavState.
 * @param raw_gyro_radps Raw body angular rate at measurement epoch (rad/s).
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement Opt-in NHC mounting rotation, optional vehicle lever arm and noise sigmas.
 * @return 2D innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
[[nodiscard]] std::optional<EskfMeasurementModel> build_nhc_model(
    const NavState& state,
    const Eigen::Vector3d& raw_gyro_radps,
    int active_state_dim,
    const NhcMeasurement& measurement) noexcept;

/**
 * @brief Convert a solved multi-constellation SPP epoch into a GNSS position measurement.
 * @param solution Converged SPP solution.
 * @param sigma_floor_m Optional isotropic floor sigma added in quadrature (m).
 * @return GNSS position measurement at solution.reception_time, or nullopt if invalid.
 */
[[nodiscard]] std::optional<GnssPositionMeasurement> make_gnss_position_measurement(
    const SppSolution& solution, double sigma_floor_m = 0.0) noexcept;

/**
 * @brief Convert a solved Doppler velocity epoch into a GNSS velocity measurement.
 * @param solution Converged Doppler velocity solution.
 * @param sigma_floor_mps Optional isotropic floor sigma added in quadrature (m/s).
 * @return GNSS velocity measurement at solution.reception_time, or nullopt if invalid.
 */
[[nodiscard]] std::optional<GnssVelocityMeasurement> make_gnss_velocity_measurement(
    const DopplerSolution& solution, double sigma_floor_mps = 0.0) noexcept;

/**
 * @brief Convert a solved multi-constellation TDCP displacement into a TDCP measurement.
 * @param solution Converged TDCP displacement solution.
 * @param sigma_floor_m Optional isotropic floor sigma added in quadrature (m).
 * @return TDCP displacement measurement spanning [previous_reception_time, current_reception_time], or nullopt.
 */
[[nodiscard]] std::optional<TdcpDisplacementMeasurement> make_tdcp_displacement_measurement(
    const TdcpSolution& solution, double sigma_floor_m = 0.0) noexcept;

/**
 * @brief Loosely coupled native ECEF GNSS/INS Error-State Kalman Filter.
 *
 * Maintains a core 15D ECEF NavState error covariance [dr^e, dv^e, dtheta^b, db_g^b, db_a^b],
 * optional 3D online body-frame lever arm [dl^b], and transient 6D stochastic-cloned TDCP
 * anchor pose [dr_0^e, dtheta_0^b]. Enforces synchronized calibrated IMU timestamps via
 * navref::ins::ImuIncrementPolicy and performs unified Joseph-form robust updates with
 * exact SO(3) right-Jacobian covariance resets.
 */
class LooselyCoupledEskf {
public:
    explicit LooselyCoupledEskf(const LooselyCoupledEskfPolicy& policy = {});

    [[nodiscard]] bool valid_policy() const noexcept;
    [[nodiscard]] bool initialized() const noexcept;
    [[nodiscard]] const LooselyCoupledEskfPolicy& policy() const noexcept;
    [[nodiscard]] GnssTime current_time() const noexcept;
    [[nodiscard]] const NavState& state() const noexcept;
    [[nodiscard]] const Eigen::Vector3d& lever_arm_body_m() const noexcept;
    [[nodiscard]] int base_state_dimension() const noexcept;
    [[nodiscard]] int active_state_dimension() const noexcept;
    [[nodiscard]] bool has_tdcp_clone() const noexcept;
    [[nodiscard]] std::optional<TdcpClonedPose> tdcp_clone() const noexcept;
    [[nodiscard]] const Eigen::MatrixXd& covariance() const noexcept;
    [[nodiscard]] InsErrorCovariance ins_covariance() const noexcept;
    [[nodiscard]] std::optional<Eigen::Matrix3d> lever_arm_covariance() const noexcept;
    [[nodiscard]] std::optional<CovarianceDiagnostics> check_covariance(
        double tolerance = 1e-10) const noexcept;
    [[nodiscard]] bool accelerometer_bias_frozen() const noexcept;
    [[nodiscard]] bool lever_arm_frozen() const noexcept;
    /**
     * @brief Return local-NED heading 1-sigma uncertainty in radians.
     * @return Yaw standard deviation, or nullopt if the filter is uninitialized or attitude covariance is invalid.
     */
    [[nodiscard]] std::optional<double> heading_sigma_rad() const noexcept;

    /**
     * @brief Initialize the filter from a nominal ECEF NavState and local-NED prior uncertainties.
     * @param epoch Physical GPST epoch of initial_state.
     * @param initial_state Valid nominal ECEF NavState.
     * @param uncertainty Prior standard deviations (with tilt/yaw rotated from local NED to body tangent).
     * @return True if policy, state and prior covariance are valid.
     */
    [[nodiscard]] bool initialize(
        GnssTime epoch,
        const NavState& initial_state,
        const EskfInitialUncertainty& uncertainty) noexcept;

    /**
     * @brief Initialize the filter from a nominal ECEF NavState and explicit prior covariance matrix.
     * @param epoch Physical GPST epoch of initial_state.
     * @param initial_state Valid nominal ECEF NavState.
     * @param initial_covariance Valid symmetric PSD matrix of size base_state_dimension().
     * @param lever_arm_body_m Fixed or initial body-frame antenna lever arm in metres.
     * @return True if policy, state and covariance pass validation.
     */
    [[nodiscard]] bool initialize(
        GnssTime epoch,
        const NavState& initial_state,
        const Eigen::MatrixXd& initial_covariance,
        const Eigen::Vector3d& lever_arm_body_m = Eigen::Vector3d::Zero()) noexcept;

    /**
     * @brief Propagate nominal state and full active covariance across one consecutive IMU sample pair.
     * @param s0 Start-of-interval instantaneous IMU rate sample (must match current_time()).
     * @param s1 End-of-interval instantaneous IMU rate sample.
     * @return Propagation diagnostics including 15x15 transition Phi and process covariance Q_d.
     */
    [[nodiscard]] EskfPropagationResult propagate_step(
        const ins::ImuRateSample& s0,
        const ins::ImuRateSample& s1) noexcept;

    /**
     * @brief Propagate state and covariance from current_time() to target_time with exact sub-sample splitting.
     * @param target_time Target physical GPST epoch (>= current_time()).
     * @param samples Chronological IMU rate samples covering [current_time(), target_time].
     * @return Composite propagation status, step count, accumulated Phi_15 and Q_d_15.
     */
    [[nodiscard]] EskfPropagationResult propagate_to(
        GnssTime target_time,
        const std::vector<ins::ImuRateSample>& samples) noexcept;

    /**
     * @brief Augment the error state with a stochastic clone of the current pose (r^e, q_b^e) for TDCP.
     * @return True if initialized and cloned successfully (replaces any prior clone cleanly).
     */
    [[nodiscard]] bool clone_tdcp_anchor() noexcept;

    /**
     * @brief Marginally remove the active TDCP cloned pose block without imposing a constraint.
     */
    void marginalize_tdcp_clone() noexcept;

    /**
     * @brief Apply an ECEF GNSS antenna position measurement update.
     * @param measurement GNSS position observation and covariance.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     */
    [[nodiscard]] EskfUpdateResult update_gnss_position(
        const GnssPositionMeasurement& measurement) noexcept;

    /**
     * @brief Apply an ECEF GNSS antenna velocity measurement update.
     * @param measurement GNSS velocity observation, covariance and optional raw gyro rate.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     * @note When measurement.raw_gyro_radps is absent, uses the last propagated raw IMU gyro rate,
     *       or falls back to gyroscope_bias_radps (zero angular rate) before any IMU step has run;
     *       supply raw_gyro_radps explicitly if updating with a nonzero lever arm prior to IMU propagation.
     */
    [[nodiscard]] EskfUpdateResult update_gnss_velocity(
        const GnssVelocityMeasurement& measurement) noexcept;

    /**
     * @brief Apply a stochastic-cloning ECEF TDCP displacement measurement update over [t0, t1].
     * @param measurement TDCP displacement observation spanning [cloned_time, current_time].
     * @param marginalize_clone_after_update When true, marginalize the t0 clone after the update.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     */
    [[nodiscard]] EskfUpdateResult update_tdcp_displacement(
        const TdcpDisplacementMeasurement& measurement,
        bool marginalize_clone_after_update = true) noexcept;

    /**
     * @brief Apply a zero-velocity update (ZUPT) at the current epoch.
     * @param measurement ZUPT timing and velocity sigma.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     */
    [[nodiscard]] EskfUpdateResult update_zupt(const ZuptMeasurement& measurement) noexcept;

    /**
     * @brief Apply an Earth-rate-aware zero-angular-rate update (ZARU) at the current epoch.
     * @param measurement Stationary raw gyro rate and sigma.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     */
    [[nodiscard]] EskfUpdateResult update_zaru(const ZaruMeasurement& measurement) noexcept;

    /**
     * @brief Apply an opt-in vehicle non-holonomic constraint (lateral/vertical velocity = 0).
     * @param measurement Explicit body-to-vehicle mounting rotation, optional lever arm and sigmas.
     * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
     * @note When measurement.raw_gyro_radps is absent, uses the last propagated raw IMU gyro rate,
     *       or falls back to gyroscope_bias_radps before any IMU step has run; supply raw_gyro_radps
     *       explicitly if vehicle_lever_arm_body_m is nonzero prior to IMU propagation.
     */
    [[nodiscard]] EskfUpdateResult update_nhc(const NhcMeasurement& measurement) noexcept;

    /**
     * @brief Freeze or unfreeze accelerometer-bias injection on subsequent measurement updates.
     * @param frozen When true, measurement updates leave b_a^b unchanged.
     */
    void set_accelerometer_bias_frozen(bool frozen) noexcept;

    /**
     * @brief Freeze or unfreeze online lever-arm injection on subsequent measurement updates.
     * @param frozen When true, measurement updates leave l^b unchanged.
     */
    void set_lever_arm_frozen(bool frozen) noexcept;

    /**
     * @brief Snap body heading to a kinematic yaw and reset the local-NED yaw covariance.
     * @param yaw_ned_rad Heading around local Down (radians, clockwise from North).
     * @param yaw_sigma_rad Positive yaw 1-sigma uncertainty in radians after the snap.
     * @return True if initialized, no TDCP clone is active, and the attitude/covariance reset succeeds.
     */
    [[nodiscard]] bool apply_heading_alignment(
        double yaw_ned_rad, double yaw_sigma_rad) noexcept;

    /**
     * @brief Execute the unified Joseph-form robust ESKF update and SO(3) right-Jacobian reset.
     * @param model Pure measurement model (innovation, H, R_m) matching active_state_dimension().
     * @param robust Robust weighting and optional chi-squared gating policy.
     * @return Update status, diagnostics and 15D reset Jacobian.
     */
    [[nodiscard]] EskfUpdateResult apply_measurement_model(
        const EskfMeasurementModel& model,
        const EskfRobustPolicy& robust) noexcept;

private:
    LooselyCoupledEskfPolicy policy_{};
    bool policy_valid_{false};
    bool initialized_{false};
    GnssTime current_time_{GnssTime::from_gpst_ns(0)};
    NavState state_{};
    Eigen::Vector3d lever_arm_body_m_{Eigen::Vector3d::Zero()};
    std::optional<TdcpClonedPose> tdcp_clone_{};
    Eigen::MatrixXd covariance_{};
    Eigen::Vector3d last_raw_gyro_radps_{Eigen::Vector3d::Zero()};
    bool has_last_gyro_{false};
    bool freeze_accelerometer_bias_{false};
    bool freeze_lever_arm_{false};
};

}
