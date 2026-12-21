#include "navref/fusion/loosely_coupled_eskf.hpp"

#include "navref/ins/gravity.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace navref::fusion {
namespace {

constexpr int kTdcpCloneDim = 6;
constexpr double kQuaternionNormTolerance = 1e-10;
constexpr double kSymmetryTolerance = 1e-9;

/**
 * @brief Check whether a quaternion has finite coefficients and unit norm within tolerance.
 * @param q Input quaternion.
 * @return True if finite and |norm(q) - 1| <= 1e-10.
 */
bool valid_unit_quaternion(const Eigen::Quaterniond& q) noexcept {
    if (!q.coeffs().allFinite()) {
        return false;
    }
    const double n = q.coeffs().stableNorm();
    return std::isfinite(n) && std::abs(n - 1.0) <= kQuaternionNormTolerance;
}

/**
 * @brief Normalize a quaternion and canonicalize to nonnegative scalar hemisphere.
 * @param q Valid unit quaternion.
 * @return Normalized canonical quaternion.
 */
Eigen::Quaterniond canonicalize_quaternion(const Eigen::Quaterniond& q) noexcept {
    Eigen::Quaterniond out = q.normalized();
    if (out.w() < 0.0) {
        out.coeffs() = -out.coeffs();
    }
    return out;
}

/**
 * @brief Apply SO(3) boxplus safely without throwing on nonfinite or overflowing rotation vectors.
 * @param q Valid unit quaternion.
 * @param delta_rad Right-local rotation vector in radians.
 * @return Canonicalized updated quaternion, or nullopt on invalid input.
 */
std::optional<Eigen::Quaterniond> safe_so3_boxplus(
    const Eigen::Quaterniond& q, const Eigen::Vector3d& delta_rad) noexcept {
    if (!valid_unit_quaternion(q) || !delta_rad.allFinite() ||
        !std::isfinite(delta_rad.stableNorm())) {
        return std::nullopt;
    }
    try {
        return canonicalize_quaternion(so3::boxplus(q, delta_rad));
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Evaluate the SO(3) right Jacobian safely without throwing.
 * @param delta_rad Rotation vector in radians.
 * @return 3x3 right Jacobian matrix, or nullopt on invalid input.
 */
std::optional<Eigen::Matrix3d> safe_so3_right_jacobian(
    const Eigen::Vector3d& delta_rad) noexcept {
    if (!delta_rad.allFinite() || !std::isfinite(delta_rad.stableNorm())) {
        return std::nullopt;
    }
    try {
        const Eigen::Matrix3d jr = so3::right_jacobian(delta_rad);
        if (!jr.allFinite()) {
            return std::nullopt;
        }
        return jr;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Compute exact signed time difference (a - b) in seconds without signed overflow UB.
 * @param a First GPST instant.
 * @param b Second GPST instant.
 * @return Signed difference in seconds.
 */
double safe_time_diff_s(GnssTime a, GnssTime b) noexcept {
    if (a >= b) {
        const std::uint64_t diff_ns =
            static_cast<std::uint64_t>(a.gpst_ns()) - static_cast<std::uint64_t>(b.gpst_ns());
        return static_cast<double>(diff_ns) * 1e-9;
    }
    const std::uint64_t diff_ns =
        static_cast<std::uint64_t>(b.gpst_ns()) - static_cast<std::uint64_t>(a.gpst_ns());
    return -static_cast<double>(diff_ns) * 1e-9;
}

/**
 * @brief Check whether two GPST timestamps agree within a nonnegative second tolerance.
 * @param a First timestamp.
 * @param b Second timestamp.
 * @param tolerance_s Nonnegative tolerance in seconds.
 * @return True if |a - b| <= tolerance_s.
 */
bool timestamps_match(GnssTime a, GnssTime b, double tolerance_s) noexcept {
    const double diff = std::abs(safe_time_diff_s(a, b));
    return std::isfinite(diff) && diff <= tolerance_s;
}

/**
 * @brief Validate a symmetric positive-definite measurement covariance matrix.
 * @param covariance Candidate square covariance matrix.
 * @param out_symmetric Symmetrized copy on success.
 * @return True if finite, symmetric within tolerance, and strictly positive definite.
 */
bool validate_spd_matrix(
    const Eigen::MatrixXd& covariance, Eigen::MatrixXd& out_symmetric) noexcept {
    if (covariance.rows() == 0 || covariance.rows() != covariance.cols() ||
        !covariance.allFinite()) {
        return false;
    }
    const double scale = std::max(1.0, covariance.cwiseAbs().maxCoeff());
    const double max_asym = (covariance - covariance.transpose()).cwiseAbs().maxCoeff();
    if (!std::isfinite(max_asym) || max_asym > kSymmetryTolerance * scale) {
        return false;
    }
    out_symmetric = 0.5 * (covariance + covariance.transpose());
    Eigen::LLT<Eigen::MatrixXd> llt(out_symmetric);
    return llt.info() == Eigen::Success;
}

/**
 * @brief Validate a 3x3 measurement covariance and optionally add an isotropic floor sigma in quadrature.
 * @param covariance Input 3x3 covariance matrix.
 * @param sigma_floor Nonnegative isotropic floor sigma added as sigma_floor^2 * I_3.
 * @param out_symmetric Validated symmetrized 3x3 covariance with floor applied.
 * @return True if floor is valid and resulting matrix is SPD.
 */
bool validate_3d_measurement_covariance(
    const Eigen::Matrix3d& covariance,
    double sigma_floor,
    Eigen::Matrix3d& out_symmetric) noexcept {
    if (!std::isfinite(sigma_floor) || sigma_floor < 0.0 || !covariance.allFinite()) {
        return false;
    }
    const double scale = std::max(1.0, covariance.cwiseAbs().maxCoeff());
    const double max_asym = (covariance - covariance.transpose()).cwiseAbs().maxCoeff();
    if (!std::isfinite(max_asym) || max_asym > kSymmetryTolerance * scale) {
        return false;
    }
    out_symmetric = 0.5 * (covariance + covariance.transpose());
    if (sigma_floor > 0.0) {
        out_symmetric += (sigma_floor * sigma_floor) * Eigen::Matrix3d::Identity();
    }
    Eigen::LLT<Eigen::Matrix3d> llt(out_symmetric);
    return llt.info() == Eigen::Success;
}

/**
 * @brief Build the shortest-arc rotation matrix mapping unit vector u to unit vector v.
 * @param u Source unit vector.
 * @param v Target unit vector.
 * @return Proper orthogonal 3x3 rotation matrix R satisfying R * u = v.
 */
Eigen::Matrix3d shortest_arc_rotation(
    const Eigen::Vector3d& u, const Eigen::Vector3d& v) noexcept {
    const Eigen::Vector3d cross = u.cross(v);
    const double cross_norm = cross.norm();
    const double dot = std::clamp(u.dot(v), -1.0, 1.0);
    if (cross_norm <= 1e-15 && dot > 0.0) {
        return Eigen::Matrix3d::Identity();
    }
    if (cross_norm <= 1e-15 && dot < 0.0) {
        /* Pick an arbitrary unit axis orthogonal to u for a 180-degree rotation. */
        const Eigen::Vector3d basis =
            (std::abs(u.x()) < 0.9) ? Eigen::Vector3d::UnitX() : Eigen::Vector3d::UnitY();
        const Eigen::Vector3d axis = u.cross(basis).normalized();
        return Eigen::AngleAxisd(kPi, axis).toRotationMatrix();
    }
    const Eigen::Vector3d axis = cross / cross_norm;
    const double angle = std::atan2(cross_norm, dot);
    return Eigen::AngleAxisd(angle, axis).toRotationMatrix();
}

/**
 * @brief Compute safe geodetic coordinates and ECEF-to-NED rotation for an ECEF position.
 * @param position_ecef_m ECEF position in metres.
 * @param out_r_e_n Output 3x3 rotation matrix mapping ECEF vectors to local NED.
 * @return True if position lies within WGS-84 exterior domain and conversion succeeds.
 */
bool safe_rotation_ecef_to_ned(
    const Eigen::Vector3d& position_ecef_m, Eigen::Matrix3d& out_r_e_n) noexcept {
    if (!position_ecef_m.allFinite() ||
        position_ecef_m.norm() < 0.5 * kWgs84SemiMajorAxisM) {
        return false;
    }
    try {
        const atlas::GeodeticPosition geo = atlas::ecef_to_geodetic(position_ecef_m);
        out_r_e_n = atlas::rotation_ecef_to_ned(geo);
        return out_r_e_n.allFinite();
    } catch (const std::exception&) {
        return false;
    }
}

/**
 * @brief Check whether active_state_dim is compatible with base state layout.
 * @param estimate_lever_arm True if 3D lever arm occupies columns 15..17.
 * @param active_state_dim Candidate column count.
 * @return True if active_state_dim equals base_dim or base_dim + 6.
 */
bool valid_active_dimension(bool estimate_lever_arm, int active_state_dim) noexcept {
    const int base_dim = estimate_lever_arm ? (kInsErrorStateDimension + 3) : kInsErrorStateDimension;
    return active_state_dim == base_dim || active_state_dim == base_dim + kTdcpCloneDim;
}

/**
 * @brief Check whether active_state_dim matches any legal ESKF layout (15, 18, 21 or 24).
 * @param active_state_dim Candidate column count.
 * @return True if active_state_dim is 15, 18, 21 or 24.
 */
bool valid_any_active_dimension(int active_state_dim) noexcept {
    return active_state_dim == kInsErrorStateDimension ||
           active_state_dim == kInsErrorStateDimension + 3 ||
           active_state_dim == kInsErrorStateDimension + kTdcpCloneDim ||
           active_state_dim == kInsErrorStateDimension + 3 + kTdcpCloneDim;
}

/**
 * @brief Query the exact ImuIncrementStatus explaining why a sample pair failed interpolation.
 * @param s0 Start-of-interval IMU sample.
 * @param s1 End-of-interval IMU sample.
 * @param policy Synchronization, clock-segment and gap bounds.
 * @return Specific ImuIncrementStatus failure code (falls back to InvalidSample if pair itself passed).
 */
ins::ImuIncrementStatus diagnose_imu_pair_failure(
    const ins::ImuRateSample& s0,
    const ins::ImuRateSample& s1,
    const ins::ImuIncrementPolicy& policy) noexcept {
    const auto res = ins::build_imu_increment(
        s0, s1, Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero(), policy);
    return (res.status != ins::ImuIncrementStatus::Success)
               ? res.status
               : ins::ImuIncrementStatus::InvalidSample;
}

}

/**
 * @brief Validate a robust ESKF update kernel policy.
 * @param policy Robust kernel and optional chi-squared gate parameters.
 * @return True if all parameters are finite and within admissible domains.
 */
bool valid_eskf_robust_policy(const EskfRobustPolicy& policy) noexcept {
    if (policy.kernel != EskfRobustKernel::None &&
        policy.kernel != EskfRobustKernel::Huber &&
        policy.kernel != EskfRobustKernel::SmoothHuber &&
        policy.kernel != EskfRobustKernel::StudentT) {
        return false;
    }
    if (!std::isfinite(policy.min_weight) || policy.min_weight <= 0.0 ||
        policy.min_weight > 1.0) {
        return false;
    }
    if (policy.kernel == EskfRobustKernel::StudentT &&
        (!std::isfinite(policy.student_t_dof) || policy.student_t_dof <= 0.0)) {
        return false;
    }
    if ((policy.kernel == EskfRobustKernel::Huber ||
         policy.kernel == EskfRobustKernel::SmoothHuber) &&
        (!std::isfinite(policy.huber_threshold) || policy.huber_threshold <= 0.0)) {
        return false;
    }
    if (policy.max_mahalanobis_sq &&
        (!std::isfinite(*policy.max_mahalanobis_sq) || *policy.max_mahalanobis_sq <= 0.0)) {
        return false;
    }
    return true;
}

/**
 * @brief Validate initial ESKF prior uncertainty parameters.
 * @param uncertainty Initial standard deviations and body-frame lever arm.
 * @return True if all sigmas are strictly positive finite and lever arm is finite.
 */
bool valid_eskf_initial_uncertainty(const EskfInitialUncertainty& uncertainty) noexcept {
    return std::isfinite(uncertainty.position_sigma_m) && uncertainty.position_sigma_m > 0.0 &&
           std::isfinite(uncertainty.velocity_sigma_mps) && uncertainty.velocity_sigma_mps > 0.0 &&
           std::isfinite(uncertainty.tilt_sigma_rad) && uncertainty.tilt_sigma_rad > 0.0 &&
           std::isfinite(uncertainty.yaw_sigma_rad) && uncertainty.yaw_sigma_rad > 0.0 &&
           std::isfinite(uncertainty.gyro_bias_sigma_radps) &&
           uncertainty.gyro_bias_sigma_radps > 0.0 &&
           std::isfinite(uncertainty.accel_bias_sigma_mps2) &&
           uncertainty.accel_bias_sigma_mps2 > 0.0 &&
           uncertainty.lever_arm_body_m.allFinite() &&
           std::isfinite(uncertainty.lever_arm_sigma_m) && uncertainty.lever_arm_sigma_m > 0.0;
}

/**
 * @brief Validate a complete loosely coupled GNSS/INS ESKF policy.
 * @param policy IMU, noise, discretization, lever-arm and robust update policies.
 * @return True if all sub-policies and floors are valid.
 */
bool valid_loosely_coupled_eskf_policy(const LooselyCoupledEskfPolicy& policy) noexcept {
    if (!ins::valid_imu_increment_policy(policy.imu_policy) ||
        !ins::valid_ins_noise_policy(policy.noise_policy)) {
        return false;
    }
    if (policy.discretization_method != ins::ErrorDiscretizationMethod::VanLoanExact &&
        policy.discretization_method != ins::ErrorDiscretizationMethod::FastSecondOrder) {
        return false;
    }
    if (!std::isfinite(policy.lever_arm_rw_m_per_sqrt_s) ||
        policy.lever_arm_rw_m_per_sqrt_s < 0.0 ||
        !std::isfinite(policy.tdcp_anchor_time_tolerance_s) ||
        policy.tdcp_anchor_time_tolerance_s < 0.0) {
        return false;
    }
    if (!valid_eskf_robust_policy(policy.position_robust) ||
        !valid_eskf_robust_policy(policy.velocity_robust) ||
        !valid_eskf_robust_policy(policy.tdcp_robust) ||
        !valid_eskf_robust_policy(policy.zupt_robust) ||
        !valid_eskf_robust_policy(policy.zaru_robust) ||
        !valid_eskf_robust_policy(policy.nhc_robust)) {
        return false;
    }
    return std::isfinite(policy.position_sigma_floor_m) && policy.position_sigma_floor_m >= 0.0 &&
           std::isfinite(policy.velocity_sigma_floor_mps) &&
           policy.velocity_sigma_floor_mps >= 0.0 &&
           std::isfinite(policy.tdcp_sigma_floor_m) && policy.tdcp_sigma_floor_m >= 0.0;
}

/**
 * @brief Validate a static-window detection policy.
 * @param policy Sample count, duration and dispersion limits.
 * @return True if all thresholds are finite and positive.
 */
bool valid_static_detection_policy(const StaticDetectionPolicy& policy) noexcept {
    return policy.min_samples >= 2u &&
           std::isfinite(policy.min_window_s) && policy.min_window_s > 0.0 &&
           std::isfinite(policy.max_gyro_std_radps) && policy.max_gyro_std_radps > 0.0 &&
           std::isfinite(policy.max_accel_std_mps2) && policy.max_accel_std_mps2 > 0.0 &&
           std::isfinite(policy.max_mean_gyro_radps) && policy.max_mean_gyro_radps > 0.0 &&
           std::isfinite(policy.max_gravity_residual_mps2) &&
           policy.max_gravity_residual_mps2 > 0.0 &&
           std::isfinite(policy.max_gnss_speed_mps) && policy.max_gnss_speed_mps > 0.0;
}

/**
 * @brief Compute the continuous robust ESKF measurement weight for a nominal Mahalanobis^2 statistic.
 * @param mahalanobis_sq Nonnegative squared Mahalanobis innovation norm.
 * @param policy Robust kernel parameters.
 * @return Weight in [policy.min_weight, 1.0].
 */
double compute_eskf_robust_weight(
    double mahalanobis_sq, const EskfRobustPolicy& policy) noexcept {
    if (!valid_eskf_robust_policy(policy) || !std::isfinite(mahalanobis_sq) ||
        mahalanobis_sq < 0.0) {
        return std::clamp(policy.min_weight, 1e-12, 1.0);
    }
    switch (policy.kernel) {
        case EskfRobustKernel::None:
            return 1.0;
        case EskfRobustKernel::Huber: {
            const double u = std::sqrt(mahalanobis_sq);
            if (u <= policy.huber_threshold) {
                return 1.0;
            }
            return std::clamp(policy.huber_threshold / u, policy.min_weight, 1.0);
        }
        case EskfRobustKernel::SmoothHuber: {
            const double delta2 = policy.huber_threshold * policy.huber_threshold;
            const double w = 1.0 / std::sqrt(1.0 + mahalanobis_sq / delta2);
            return std::clamp(w, policy.min_weight, 1.0);
        }
        case EskfRobustKernel::StudentT: {
            const double nu = policy.student_t_dof;
            const double w = nu / (nu + mahalanobis_sq);
            return std::clamp(w, policy.min_weight, 1.0);
        }
    }
    return policy.min_weight;
}

/**
 * @brief Inspect ESKF covariance symmetry and PSD in normalized dimensionless correlation coordinates.
 * @param covariance Square covariance matrix (15x15, 18x18, 21x21 or 24x24).
 * @param tolerance Dimensionless symmetry and minimum-eigenvalue tolerance.
 * @return Covariance diagnostics on correlation-normalized coordinates, or nullopt if invalid/nonfinite.
 */
std::optional<CovarianceDiagnostics> inspect_eskf_covariance(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,
    double tolerance) noexcept {
    if (covariance.rows() == 0 || covariance.rows() != covariance.cols() ||
        !covariance.allFinite() || !std::isfinite(tolerance) || tolerance < 0.0) {
        return std::nullopt;
    }

    const Eigen::Index n = covariance.rows();
    const double max_abs = std::max(1.0, covariance.cwiseAbs().maxCoeff());
    constexpr double kMinPositiveDiag = 1e-300;
    constexpr double kZeroRoundoffFloor = 1e-30;
    Eigen::VectorXd scale(n);
    bool zero_diag_violation = false;
    bool neg_diag_violation = false;
    for (Eigen::Index i = 0; i < n; ++i) {
        const double diag = covariance(i, i);
        if (diag > kMinPositiveDiag) {
            scale(i) = std::sqrt(diag);
        } else if (diag >= -kZeroRoundoffFloor) {
            const double row_max = covariance.row(i).cwiseAbs().maxCoeff();
            const double col_max = covariance.col(i).cwiseAbs().maxCoeff();
            if (std::max(row_max, col_max) > tolerance * max_abs) {
                zero_diag_violation = true;
            }
            scale(i) = 1.0;
        } else {
            /* Materially negative diagonal variance: preserve -1 on diagonal so PSD fails clearly. */
            neg_diag_violation = true;
            scale(i) = std::sqrt(-diag);
        }
    }

    Eigen::MatrixXd normalized(n, n);
    for (Eigen::Index i = 0; i < n; ++i) {
        for (Eigen::Index j = 0; j < n; ++j) {
            const double denom = scale(i) * scale(j);
            if (!std::isfinite(denom) || denom <= 0.0) {
                return std::nullopt;
            }
            normalized(i, j) = covariance(i, j) / denom;
        }
    }
    if (!normalized.allFinite()) {
        try {
            CovarianceDiagnostics fallback = inspect_covariance(covariance, tolerance, tolerance);
            if (zero_diag_violation || neg_diag_violation) {
                fallback.positive_semidefinite = false;
            }
            return fallback;
        } catch (const std::exception&) {
            return std::nullopt;
        }
    }

    try {
        CovarianceDiagnostics diag = inspect_covariance(normalized, tolerance, tolerance);
        if (zero_diag_violation || neg_diag_violation) {
            diag.positive_semidefinite = false;
        }
        return diag;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Detect whether an IMU rate window represents a stationary vehicle interval.
 * @param samples Chronological instantaneous IMU rate samples over the candidate window.
 * @param position_ecef_m Optional ECEF position for exact local WGS-84 gravity reference.
 * @param gnss_speed_mps Optional external GNSS speed confirmation in m/s.
 * @param policy Static detection thresholds.
 * @return Static detection summary including sample means, standard deviations and gravity residual.
 */
StaticDetectionResult detect_static_window(
    const std::vector<ins::ImuRateSample>& samples,
    const std::optional<Eigen::Vector3d>& position_ecef_m,
    const std::optional<double>& gnss_speed_mps,
    const StaticDetectionPolicy& policy) noexcept {
    StaticDetectionResult out{};
    if (!valid_static_detection_policy(policy) || samples.size() < policy.min_samples) {
        return out;
    }
    if (gnss_speed_mps && (!std::isfinite(*gnss_speed_mps) || *gnss_speed_mps < 0.0)) {
        return out;
    }

    double g_ref = 9.80665;
    if (position_ecef_m) {
        const auto g_eval = ins::wgs84_gravity_ecef(*position_ecef_m);
        if (!g_eval) {
            return out;
        }
        g_ref = g_eval->gravity_ecef_mps2.norm();
    }

    Eigen::Vector3d gyro_sum = Eigen::Vector3d::Zero();
    Eigen::Vector3d accel_sum = Eigen::Vector3d::Zero();
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& s = samples[i];
        if (!ins::valid_imu_rate_sample(s)) {
            return out;
        }
        if (i > 0 && s.physical_time <= samples[i - 1].physical_time) {
            return out;
        }
        gyro_sum += s.gyro_radps;
        accel_sum += s.accel_mps2;
    }

    const double span_s =
        safe_time_diff_s(samples.back().physical_time, samples.front().physical_time);
    if (!std::isfinite(span_s) || span_s < policy.min_window_s) {
        return out;
    }

    const double inv_n = 1.0 / static_cast<double>(samples.size());
    const Eigen::Vector3d mean_gyro = gyro_sum * inv_n;
    const Eigen::Vector3d mean_accel = accel_sum * inv_n;

    double gyro_sq_sum = 0.0;
    double accel_sq_sum = 0.0;
    for (const auto& s : samples) {
        gyro_sq_sum += (s.gyro_radps - mean_gyro).squaredNorm();
        accel_sq_sum += (s.accel_mps2 - mean_accel).squaredNorm();
    }
    const double denom = static_cast<double>(samples.size() - 1u);
    const double gyro_std = std::sqrt(gyro_sq_sum / denom);
    const double accel_std = std::sqrt(accel_sq_sum / denom);
    const double gravity_residual = std::abs(mean_accel.norm() - g_ref);

    out.sample_count = samples.size();
    out.window_duration_s = span_s;
    out.mean_gyro_radps = mean_gyro;
    out.mean_accel_mps2 = mean_accel;
    out.gyro_std_radps = gyro_std;
    out.accel_std_mps2 = accel_std;
    out.gravity_residual_mps2 = gravity_residual;

    const bool gnss_ok = !gnss_speed_mps || (*gnss_speed_mps <= policy.max_gnss_speed_mps);
    out.is_static = gnss_ok &&
                    gyro_std <= policy.max_gyro_std_radps &&
                    accel_std <= policy.max_accel_std_mps2 &&
                    mean_gyro.norm() <= policy.max_mean_gyro_radps &&
                    gravity_residual <= policy.max_gravity_residual_mps2;
    return out;
}

/**
 * @brief Compute local NED course-over-ground yaw in (-pi, pi] rad from ECEF position and velocity.
 * @param position_ecef_m ECEF position in metres.
 * @param velocity_ecef_mps ECEF velocity in m/s.
 * @param min_horizontal_speed_mps Minimum horizontal speed threshold in m/s (default 3.0 m/s).
 * @return Heading angle clockwise from North around Down, or nullopt below threshold or on invalid input.
 */
std::optional<double> compute_course_over_ground_yaw_rad(
    const Eigen::Vector3d& position_ecef_m,
    const Eigen::Vector3d& velocity_ecef_mps,
    double min_horizontal_speed_mps) noexcept {
    if (!velocity_ecef_mps.allFinite() || !std::isfinite(min_horizontal_speed_mps) ||
        min_horizontal_speed_mps <= 0.0) {
        return std::nullopt;
    }
    Eigen::Matrix3d r_e_n;
    if (!safe_rotation_ecef_to_ned(position_ecef_m, r_e_n)) {
        return std::nullopt;
    }
    const Eigen::Vector3d v_ned = r_e_n * velocity_ecef_mps;
    const double v_horiz = std::hypot(v_ned.x(), v_ned.y());
    if (!std::isfinite(v_horiz) || v_horiz < min_horizontal_speed_mps) {
        return std::nullopt;
    }
    return std::atan2(v_ned.y(), v_ned.x());
}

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
std::optional<CoarseAlignmentResult> align_coarse_leveling(
    const Eigen::Vector3d& position_ecef_m,
    const Eigen::Vector3d& velocity_ecef_mps,
    const Eigen::Vector3d& mean_accel_mps2,
    const Eigen::Vector3d& mean_gyro_radps,
    double initial_yaw_ned_rad,
    const std::optional<Eigen::Quaterniond>& body_to_vehicle,
    bool estimate_gyro_bias) noexcept {
    if (!velocity_ecef_mps.allFinite() || !mean_accel_mps2.allFinite() ||
        !mean_gyro_radps.allFinite() || !std::isfinite(initial_yaw_ned_rad)) {
        return std::nullopt;
    }
    if (body_to_vehicle && !valid_unit_quaternion(*body_to_vehicle)) {
        return std::nullopt;
    }
    const double accel_norm = mean_accel_mps2.norm();
    if (!std::isfinite(accel_norm) || accel_norm < 1.0) {
        return std::nullopt;
    }
    const auto g_eval = ins::wgs84_gravity_ecef(position_ecef_m);
    if (!g_eval) {
        return std::nullopt;
    }
    const double g_mag = g_eval->gravity_ecef_mps2.norm();
    if (!std::isfinite(g_mag) || g_mag < 1.0) {
        return std::nullopt;
    }
    Eigen::Matrix3d r_e_n;
    if (!safe_rotation_ecef_to_ned(position_ecef_m, r_e_n)) {
        return std::nullopt;
    }

    const Eigen::Vector3d down_n = (r_e_n * (g_eval->gravity_ecef_mps2 / g_mag)).normalized();
    const Eigen::Matrix3d r_plumb = shortest_arc_rotation(Eigen::Vector3d::UnitZ(), down_n);

    const Eigen::Vector3d down_b = (-mean_accel_mps2 / accel_norm).normalized();
    const Eigen::Matrix3d r_b_v =
        body_to_vehicle ? body_to_vehicle->normalized().toRotationMatrix()
                        : Eigen::Matrix3d::Identity();
    const Eigen::Vector3d down_v = (r_b_v * down_b).normalized();

    Eigen::Matrix3d r_level_v = Eigen::Matrix3d::Identity();
    const double hyz = std::hypot(down_v.y(), down_v.z());
    if (hyz > 1e-12) {
        const double roll_v = std::atan2(down_v.y(), down_v.z());
        const double pitch_v = std::atan2(-down_v.x(), hyz);
        r_level_v = (Eigen::AngleAxisd(pitch_v, Eigen::Vector3d::UnitY()) *
                     Eigen::AngleAxisd(roll_v, Eigen::Vector3d::UnitX()))
                        .toRotationMatrix();
    } else {
        r_level_v = shortest_arc_rotation(down_v, Eigen::Vector3d::UnitZ());
    }

    const Eigen::Matrix3d r_yaw =
        Eigen::AngleAxisd(initial_yaw_ned_rad, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    const Eigen::Matrix3d r_b_n = r_plumb * r_yaw * r_level_v * r_b_v;
    const Eigen::Matrix3d r_b_e = r_e_n.transpose() * r_b_n;

    CoarseAlignmentResult out{};
    out.state.position_ecef_m = position_ecef_m;
    out.state.velocity_ecef_mps = velocity_ecef_mps;
    out.state.attitude_body_to_ecef = canonicalize_quaternion(Eigen::Quaterniond(r_b_e));
    if (estimate_gyro_bias) {
        const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
        out.state.gyroscope_bias_radps = mean_gyro_radps - r_b_e.transpose() * omega_ie;
    } else {
        out.state.gyroscope_bias_radps.setZero();
    }
    out.state.accelerometer_bias_mps2.setZero();

    out.pitch_rad = std::asin(std::clamp(-r_b_n(2, 0), -1.0, 1.0));
    out.roll_rad = std::atan2(r_b_n(2, 1), r_b_n(2, 2));
    out.yaw_rad = std::atan2(r_b_n(1, 0), r_b_n(0, 0));
    out.gravity_magnitude_mps2 = g_mag;
    return out;
}

/**
 * @brief Resolve mounting-agnostic 2D heading rotation from matched leveled IMU and NED GNSS velocity increments.
 * @param pairs Matched dynamic motion pairs (delta_v_leveled_mps vs delta_v_ned_mps).
 * @param min_horizontal_dv_mps Minimum horizontal velocity change norm in m/s required to include a pair.
 * @return Optimal Kabsch yaw angle around local Down and coherence score, or nullopt if unexcited.
 */
std::optional<KinematicYawAlignmentResult> align_kinematic_yaw_from_acceleration(
    const std::vector<KinematicMotionPair>& pairs,
    double min_horizontal_dv_mps) noexcept {
    if (pairs.empty() || !std::isfinite(min_horizontal_dv_mps) || min_horizontal_dv_mps <= 0.0) {
        return std::nullopt;
    }

    double c_sum = 0.0;
    double s_sum = 0.0;
    double norm_prod_sum = 0.0;
    std::size_t used = 0;

    for (const auto& pair : pairs) {
        if (!pair.delta_v_leveled_mps.allFinite() || !pair.delta_v_ned_mps.allFinite()) {
            return std::nullopt;
        }
        const double l_norm = std::hypot(pair.delta_v_leveled_mps.x(), pair.delta_v_leveled_mps.y());
        const double n_norm = std::hypot(pair.delta_v_ned_mps.x(), pair.delta_v_ned_mps.y());
        if (l_norm < min_horizontal_dv_mps || n_norm < min_horizontal_dv_mps) {
            continue;
        }
        /* Maximize sum_k (R_z(psi) * dv_lev_k)^T * dv_ned_k over 2D rotation psi. */
        c_sum += pair.delta_v_leveled_mps.x() * pair.delta_v_ned_mps.x() +
                 pair.delta_v_leveled_mps.y() * pair.delta_v_ned_mps.y();
        s_sum += pair.delta_v_leveled_mps.x() * pair.delta_v_ned_mps.y() -
                 pair.delta_v_leveled_mps.y() * pair.delta_v_ned_mps.x();
        norm_prod_sum += l_norm * n_norm;
        ++used;
    }

    const double resultant = std::hypot(c_sum, s_sum);
    if (used == 0u || norm_prod_sum <= 0.0 || resultant < 1e-9) {
        return std::nullopt;
    }

    KinematicYawAlignmentResult out{};
    out.yaw_rad = std::atan2(s_sum, c_sum);
    out.pairs_used = used;
    out.coherence = std::clamp(resultant / norm_prod_sum, 0.0, 1.0);
    return out;
}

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
std::optional<EskfMeasurementModel> build_gnss_position_model(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    bool estimate_lever_arm,
    int active_state_dim,
    const GnssPositionMeasurement& measurement,
    double sigma_floor_m) noexcept {
    if (!ins::valid_nav_state(state) || !lever_arm_body_m.allFinite() ||
        !measurement.position_ecef_m.allFinite() ||
        !valid_active_dimension(estimate_lever_arm, active_state_dim)) {
        return std::nullopt;
    }
    Eigen::Matrix3d R_sym;
    if (!validate_3d_measurement_covariance(
            measurement.covariance_ecef_m2, sigma_floor_m, R_sym)) {
        return std::nullopt;
    }

    const Eigen::Matrix3d R_b_e = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Vector3d h_pos = state.position_ecef_m + R_b_e * lever_arm_body_m;

    EskfMeasurementModel model{};
    model.innovation = measurement.position_ecef_m - h_pos;
    model.H = Eigen::MatrixXd::Zero(3, active_state_dim);
    model.H.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    model.H.block<3, 3>(0, 6) = -R_b_e * so3::skew(lever_arm_body_m);
    if (estimate_lever_arm) {
        model.H.block<3, 3>(0, kInsErrorStateDimension) = R_b_e;
    }
    model.R = R_sym;
    return model;
}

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
std::optional<EskfMeasurementModel> build_gnss_velocity_model(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    const Eigen::Vector3d& raw_gyro_radps,
    bool estimate_lever_arm,
    int active_state_dim,
    const GnssVelocityMeasurement& measurement,
    double sigma_floor_mps) noexcept {
    if (!ins::valid_nav_state(state) || !lever_arm_body_m.allFinite() ||
        !raw_gyro_radps.allFinite() || !measurement.velocity_ecef_mps.allFinite() ||
        !valid_active_dimension(estimate_lever_arm, active_state_dim)) {
        return std::nullopt;
    }
    Eigen::Matrix3d R_sym;
    if (!validate_3d_measurement_covariance(
            measurement.covariance_ecef_mps2, sigma_floor_mps, R_sym)) {
        return std::nullopt;
    }

    const Eigen::Matrix3d R_b_e = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Vector3d omega_b = raw_gyro_radps - state.gyroscope_bias_radps;
    const Eigen::Matrix3d Omega =
        so3::skew(Eigen::Vector3d(0.0, 0.0, kWgs84EarthRotationRadps));
    const Eigen::Vector3d omega_cross_l = omega_b.cross(lever_arm_body_m);
    const Eigen::Matrix3d l_skew = so3::skew(lever_arm_body_m);

    const Eigen::Vector3d h_vel =
        state.velocity_ecef_mps + R_b_e * omega_cross_l - Omega * R_b_e * lever_arm_body_m;

    EskfMeasurementModel model{};
    model.innovation = measurement.velocity_ecef_mps - h_vel;
    model.H = Eigen::MatrixXd::Zero(3, active_state_dim);
    model.H.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
    model.H.block<3, 3>(0, 6) = -R_b_e * so3::skew(omega_cross_l) + Omega * R_b_e * l_skew;
    model.H.block<3, 3>(0, 9) = R_b_e * l_skew;
    if (estimate_lever_arm) {
        model.H.block<3, 3>(0, kInsErrorStateDimension) =
            R_b_e * so3::skew(omega_b) - Omega * R_b_e;
    }
    model.R = R_sym;
    return model;
}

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
std::optional<EskfMeasurementModel> build_tdcp_displacement_model(
    const NavState& state,
    const TdcpClonedPose& cloned_pose,
    const Eigen::Vector3d& lever_arm_body_m,
    bool estimate_lever_arm,
    int clone_offset,
    int active_state_dim,
    const TdcpDisplacementMeasurement& measurement,
    double sigma_floor_m) noexcept {
    const int expected_base_dim =
        estimate_lever_arm ? (kInsErrorStateDimension + 3) : kInsErrorStateDimension;
    if (!ins::valid_nav_state(state) || !cloned_pose.position_ecef_m.allFinite() ||
        !valid_unit_quaternion(cloned_pose.attitude_body_to_ecef) ||
        !lever_arm_body_m.allFinite() || !measurement.displacement_ecef_m.allFinite() ||
        measurement.t1 <= measurement.t0 || clone_offset != expected_base_dim ||
        active_state_dim != clone_offset + kTdcpCloneDim) {
        return std::nullopt;
    }
    Eigen::Matrix3d R_sym;
    if (!validate_3d_measurement_covariance(
            measurement.covariance_ecef_m2, sigma_floor_m, R_sym)) {
        return std::nullopt;
    }

    const Eigen::Matrix3d R1 = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Matrix3d R0 = cloned_pose.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Matrix3d l_skew = so3::skew(lever_arm_body_m);

    const Eigen::Vector3d h_disp =
        (state.position_ecef_m - cloned_pose.position_ecef_m) + (R1 - R0) * lever_arm_body_m;

    EskfMeasurementModel model{};
    model.innovation = measurement.displacement_ecef_m - h_disp;
    model.H = Eigen::MatrixXd::Zero(3, active_state_dim);
    model.H.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    model.H.block<3, 3>(0, 6) = -R1 * l_skew;
    if (estimate_lever_arm) {
        model.H.block<3, 3>(0, kInsErrorStateDimension) = R1 - R0;
    }
    model.H.block<3, 3>(0, clone_offset) = -Eigen::Matrix3d::Identity();
    model.H.block<3, 3>(0, clone_offset + 3) = R0 * l_skew;
    model.R = R_sym;
    return model;
}

/**
 * @brief Pure measurement model for zero-velocity updates (ZUPT) in ECEF.
 * @param state Nominal ECEF NavState.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement ZUPT epoch and 1-sigma velocity noise.
 * @return Innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
std::optional<EskfMeasurementModel> build_zupt_model(
    const NavState& state,
    int active_state_dim,
    const ZuptMeasurement& measurement) noexcept {
    if (!ins::valid_nav_state(state) || !valid_any_active_dimension(active_state_dim) ||
        !std::isfinite(measurement.velocity_sigma_mps) || measurement.velocity_sigma_mps <= 0.0) {
        return std::nullopt;
    }

    EskfMeasurementModel model{};
    model.innovation = -state.velocity_ecef_mps;
    model.H = Eigen::MatrixXd::Zero(3, active_state_dim);
    model.H.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
    model.R = (measurement.velocity_sigma_mps * measurement.velocity_sigma_mps) *
              Eigen::Matrix3d::Identity();
    return model;
}

/**
 * @brief Pure measurement model for Earth-rate-aware zero-angular-rate updates (ZARU).
 * @param state Nominal ECEF NavState.
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement Stationary raw gyro rate and 1-sigma noise.
 * @return Innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
std::optional<EskfMeasurementModel> build_zaru_model(
    const NavState& state,
    int active_state_dim,
    const ZaruMeasurement& measurement) noexcept {
    if (!ins::valid_nav_state(state) || !valid_any_active_dimension(active_state_dim) ||
        !measurement.raw_gyro_radps.allFinite() ||
        !std::isfinite(measurement.gyro_sigma_radps) || measurement.gyro_sigma_radps <= 0.0) {
        return std::nullopt;
    }

    const Eigen::Matrix3d R_b_e = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Vector3d omega_ie_e(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d omega_ie_b = R_b_e.transpose() * omega_ie_e;
    const Eigen::Vector3d h_gyro = omega_ie_b + state.gyroscope_bias_radps;

    EskfMeasurementModel model{};
    model.innovation = measurement.raw_gyro_radps - h_gyro;
    model.H = Eigen::MatrixXd::Zero(3, active_state_dim);
    model.H.block<3, 3>(0, 6) = so3::skew(omega_ie_b);
    model.H.block<3, 3>(0, 9) = Eigen::Matrix3d::Identity();
    model.R = (measurement.gyro_sigma_radps * measurement.gyro_sigma_radps) *
              Eigen::Matrix3d::Identity();
    return model;
}

/**
 * @brief Pure measurement model for opt-in vehicle non-holonomic constraints (lateral and vertical v = 0).
 * @param state Nominal ECEF NavState.
 * @param raw_gyro_radps Raw body angular rate at measurement epoch (rad/s).
 * @param active_state_dim Total error-state dimension (15, 18, 21 or 24).
 * @param measurement Opt-in NHC mounting rotation, optional vehicle lever arm and noise sigmas.
 * @return 2D innovation, exact Jacobian H and covariance R_m, or nullopt on invalid inputs.
 */
std::optional<EskfMeasurementModel> build_nhc_model(
    const NavState& state,
    const Eigen::Vector3d& raw_gyro_radps,
    int active_state_dim,
    const NhcMeasurement& measurement) noexcept {
    if (!ins::valid_nav_state(state) || !raw_gyro_radps.allFinite() ||
        !valid_any_active_dimension(active_state_dim) ||
        !valid_unit_quaternion(measurement.body_to_vehicle) ||
        !measurement.vehicle_lever_arm_body_m.allFinite() ||
        !std::isfinite(measurement.lateral_sigma_mps) || measurement.lateral_sigma_mps <= 0.0 ||
        !std::isfinite(measurement.vertical_sigma_mps) || measurement.vertical_sigma_mps <= 0.0) {
        return std::nullopt;
    }

    const Eigen::Matrix3d R_b_e = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Matrix3d R_e_b = R_b_e.transpose();
    const Eigen::Matrix3d R_b_v = measurement.body_to_vehicle.normalized().toRotationMatrix();

    const Eigen::Vector3d omega_ie_b = R_e_b * Eigen::Vector3d(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d omega_eb_b = (raw_gyro_radps - state.gyroscope_bias_radps) - omega_ie_b;
    const Eigen::Vector3d v_imu_b = R_e_b * state.velocity_ecef_mps;
    const Eigen::Vector3d v_ref_b = v_imu_b + omega_eb_b.cross(measurement.vehicle_lever_arm_body_m);
    const Eigen::Vector3d v_ref_v = R_b_v * v_ref_b;

    /* Select lateral (y, row 1) and vertical (z, row 2) components of vehicle velocity. */
    const Eigen::Matrix<double, 2, 3> S_nhc = R_b_v.bottomRows<2>();
    const Eigen::Matrix3d lv_skew = so3::skew(measurement.vehicle_lever_arm_body_m);

    EskfMeasurementModel model{};
    model.innovation = -v_ref_v.tail<2>();
    model.H = Eigen::MatrixXd::Zero(2, active_state_dim);
    model.H.block<2, 3>(0, 3) = S_nhc * R_e_b;
    model.H.block<2, 3>(0, 6) =
        S_nhc * (so3::skew(v_imu_b) + lv_skew * so3::skew(omega_ie_b));
    model.H.block<2, 3>(0, 9) = S_nhc * lv_skew;
    model.R = Eigen::Matrix2d::Zero();
    model.R(0, 0) = measurement.lateral_sigma_mps * measurement.lateral_sigma_mps;
    model.R(1, 1) = measurement.vertical_sigma_mps * measurement.vertical_sigma_mps;
    return model;
}

/**
 * @brief Convert a solved multi-constellation SPP epoch into a GNSS position measurement.
 * @param solution Converged SPP solution.
 * @param sigma_floor_m Optional isotropic floor sigma added in quadrature (m).
 * @return GNSS position measurement at solution.reception_time, or nullopt if invalid.
 */
std::optional<GnssPositionMeasurement> make_gnss_position_measurement(
    const SppSolution& solution, double sigma_floor_m) noexcept {
    Eigen::Matrix3d R_sym;
    if (!solution.position_ecef_m.allFinite() ||
        !validate_3d_measurement_covariance(
            solution.covariance.topLeftCorner<3, 3>(), sigma_floor_m, R_sym)) {
        return std::nullopt;
    }
    return GnssPositionMeasurement{solution.reception_time, solution.position_ecef_m, R_sym};
}

/**
 * @brief Convert a solved Doppler velocity epoch into a GNSS velocity measurement.
 * @param solution Converged Doppler velocity solution.
 * @param sigma_floor_mps Optional isotropic floor sigma added in quadrature (m/s).
 * @return GNSS velocity measurement at solution.reception_time, or nullopt if invalid.
 */
std::optional<GnssVelocityMeasurement> make_gnss_velocity_measurement(
    const DopplerSolution& solution, double sigma_floor_mps) noexcept {
    Eigen::Matrix3d R_sym;
    if (!solution.velocity_ecef_mps.allFinite() ||
        !validate_3d_measurement_covariance(
            solution.covariance.topLeftCorner<3, 3>(), sigma_floor_mps, R_sym)) {
        return std::nullopt;
    }
    return GnssVelocityMeasurement{
        solution.reception_time, solution.velocity_ecef_mps, R_sym, std::nullopt};
}

/**
 * @brief Convert a solved multi-constellation TDCP displacement into a TDCP measurement.
 * @param solution Converged TDCP displacement solution.
 * @param sigma_floor_m Optional isotropic floor sigma added in quadrature (m).
 * @return TDCP displacement measurement spanning [previous_reception_time, current_reception_time], or nullopt.
 */
std::optional<TdcpDisplacementMeasurement> make_tdcp_displacement_measurement(
    const TdcpSolution& solution, double sigma_floor_m) noexcept {
    Eigen::Matrix3d R_sym;
    if (!solution.displacement_ecef_m.allFinite() ||
        solution.current_reception_time <= solution.previous_reception_time ||
        !validate_3d_measurement_covariance(
            solution.covariance.topLeftCorner<3, 3>(), sigma_floor_m, R_sym)) {
        return std::nullopt;
    }
    return TdcpDisplacementMeasurement{
        solution.previous_reception_time,
        solution.current_reception_time,
        solution.displacement_ecef_m,
        R_sym};
}

LooselyCoupledEskf::LooselyCoupledEskf(const LooselyCoupledEskfPolicy& policy)
    : policy_(policy), policy_valid_(valid_loosely_coupled_eskf_policy(policy)) {}

bool LooselyCoupledEskf::valid_policy() const noexcept {
    return policy_valid_;
}

bool LooselyCoupledEskf::initialized() const noexcept {
    return initialized_;
}

const LooselyCoupledEskfPolicy& LooselyCoupledEskf::policy() const noexcept {
    return policy_;
}

GnssTime LooselyCoupledEskf::current_time() const noexcept {
    return current_time_;
}

const NavState& LooselyCoupledEskf::state() const noexcept {
    return state_;
}

const Eigen::Vector3d& LooselyCoupledEskf::lever_arm_body_m() const noexcept {
    return lever_arm_body_m_;
}

int LooselyCoupledEskf::base_state_dimension() const noexcept {
    return policy_.estimate_lever_arm ? (kInsErrorStateDimension + 3) : kInsErrorStateDimension;
}

int LooselyCoupledEskf::active_state_dimension() const noexcept {
    return base_state_dimension() + (tdcp_clone_ ? kTdcpCloneDim : 0);
}

bool LooselyCoupledEskf::has_tdcp_clone() const noexcept {
    return tdcp_clone_.has_value();
}

std::optional<TdcpClonedPose> LooselyCoupledEskf::tdcp_clone() const noexcept {
    return tdcp_clone_;
}

const Eigen::MatrixXd& LooselyCoupledEskf::covariance() const noexcept {
    return covariance_;
}

InsErrorCovariance LooselyCoupledEskf::ins_covariance() const noexcept {
    if (!initialized_ || covariance_.rows() < kInsErrorStateDimension ||
        covariance_.cols() < kInsErrorStateDimension) {
        return InsErrorCovariance::Zero();
    }
    return covariance_.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>();
}

std::optional<Eigen::Matrix3d> LooselyCoupledEskf::lever_arm_covariance() const noexcept {
    if (!initialized_ || !policy_.estimate_lever_arm ||
        covariance_.rows() < kInsErrorStateDimension + 3) {
        return std::nullopt;
    }
    return covariance_.block<3, 3>(kInsErrorStateDimension, kInsErrorStateDimension);
}

std::optional<CovarianceDiagnostics> LooselyCoupledEskf::check_covariance(
    double tolerance) const noexcept {
    if (!initialized_) {
        return std::nullopt;
    }
    return inspect_eskf_covariance(covariance_, tolerance);
}

/**
 * @brief Initialize the filter from a nominal ECEF NavState and local-NED prior uncertainties.
 * @param epoch Physical GPST epoch of initial_state.
 * @param initial_state Valid nominal ECEF NavState.
 * @param uncertainty Prior standard deviations (with tilt/yaw rotated from local NED to body tangent).
 * @return True if policy, state and prior covariance are valid.
 */
bool LooselyCoupledEskf::initialize(
    GnssTime epoch,
    const NavState& initial_state,
    const EskfInitialUncertainty& uncertainty) noexcept {
    if (!policy_valid_ || !ins::valid_nav_state(initial_state) ||
        !valid_eskf_initial_uncertainty(uncertainty)) {
        return false;
    }
    Eigen::Matrix3d r_e_n;
    if (!safe_rotation_ecef_to_ned(initial_state.position_ecef_m, r_e_n)) {
        return false;
    }

    const int dim = base_state_dimension();
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(dim, dim);
    const double p_var = uncertainty.position_sigma_m * uncertainty.position_sigma_m;
    const double v_var = uncertainty.velocity_sigma_mps * uncertainty.velocity_sigma_mps;
    const double bg_var = uncertainty.gyro_bias_sigma_radps * uncertainty.gyro_bias_sigma_radps;
    const double ba_var = uncertainty.accel_bias_sigma_mps2 * uncertainty.accel_bias_sigma_mps2;

    P.block<3, 3>(0, 0) = p_var * Eigen::Matrix3d::Identity();
    P.block<3, 3>(3, 3) = v_var * Eigen::Matrix3d::Identity();

    /* Map local-NED [roll, pitch, yaw] prior covariance into right-local body tangent space. */
    Eigen::Matrix3d P_theta_ned = Eigen::Matrix3d::Zero();
    P_theta_ned(0, 0) = uncertainty.tilt_sigma_rad * uncertainty.tilt_sigma_rad;
    P_theta_ned(1, 1) = uncertainty.tilt_sigma_rad * uncertainty.tilt_sigma_rad;
    P_theta_ned(2, 2) = uncertainty.yaw_sigma_rad * uncertainty.yaw_sigma_rad;
    const Eigen::Matrix3d R_b_e =
        initial_state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Matrix3d R_b_n = r_e_n * R_b_e;
    P.block<3, 3>(6, 6) = R_b_n.transpose() * P_theta_ned * R_b_n;

    P.block<3, 3>(9, 9) = bg_var * Eigen::Matrix3d::Identity();
    P.block<3, 3>(12, 12) = ba_var * Eigen::Matrix3d::Identity();
    if (policy_.estimate_lever_arm) {
        const double l_var = uncertainty.lever_arm_sigma_m * uncertainty.lever_arm_sigma_m;
        P.block<3, 3>(kInsErrorStateDimension, kInsErrorStateDimension) =
            l_var * Eigen::Matrix3d::Identity();
    }
    P = 0.5 * (P + P.transpose());

    return initialize(epoch, initial_state, P, uncertainty.lever_arm_body_m);
}

/**
 * @brief Initialize the filter from a nominal ECEF NavState and explicit prior covariance matrix.
 * @param epoch Physical GPST epoch of initial_state.
 * @param initial_state Valid nominal ECEF NavState.
 * @param initial_covariance Valid symmetric PSD matrix of size base_state_dimension().
 * @param lever_arm_body_m Fixed or initial body-frame antenna lever arm in metres.
 * @return True if policy, state and covariance pass validation.
 */
bool LooselyCoupledEskf::initialize(
    GnssTime epoch,
    const NavState& initial_state,
    const Eigen::MatrixXd& initial_covariance,
    const Eigen::Vector3d& lever_arm_body_m) noexcept {
    if (!policy_valid_ || !ins::valid_nav_state(initial_state) ||
        !lever_arm_body_m.allFinite() || !ins::wgs84_gravity_ecef(initial_state.position_ecef_m)) {
        return false;
    }
    const int dim = base_state_dimension();
    if (initial_covariance.rows() != dim || initial_covariance.cols() != dim ||
        !initial_covariance.allFinite()) {
        return false;
    }
    const auto diag = inspect_eskf_covariance(initial_covariance, 1e-9);
    if (!diag || !diag->symmetric || !diag->positive_semidefinite) {
        return false;
    }

    state_ = initial_state;
    state_.attitude_body_to_ecef = canonicalize_quaternion(state_.attitude_body_to_ecef);
    current_time_ = epoch;
    lever_arm_body_m_ = lever_arm_body_m;
    covariance_ = 0.5 * (initial_covariance + initial_covariance.transpose());
    tdcp_clone_.reset();
    last_raw_gyro_radps_.setZero();
    has_last_gyro_ = false;
    initialized_ = true;
    return true;
}

/**
 * @brief Propagate nominal state and full active covariance across one consecutive IMU sample pair.
 * @param s0 Start-of-interval instantaneous IMU rate sample (must match current_time()).
 * @param s1 End-of-interval instantaneous IMU rate sample.
 * @return Propagation diagnostics including 15x15 transition Phi and process covariance Q_d.
 */
EskfPropagationResult LooselyCoupledEskf::propagate_step(
    const ins::ImuRateSample& s0,
    const ins::ImuRateSample& s1) noexcept {
    EskfPropagationResult out{};
    if (!initialized_) {
        out.status = EskfPropagationStatus::NotInitialized;
        return out;
    }
    if (s0.physical_time != current_time_) {
        out.status = EskfPropagationStatus::InvalidTime;
        return out;
    }

    const ins::InsPropagationResult prop =
        ins::propagate_ins_step(state_, s0, s1, policy_.imu_policy);
    out.imu_status = prop.imu_status;
    out.mechanization_status = prop.status;
    if (prop.status != ins::InsMechanizationStatus::Success || !prop.state || !prop.increment) {
        out.status = (prop.status == ins::InsMechanizationStatus::ImuDataFailure)
                         ? EskfPropagationStatus::ImuDataFailure
                         : EskfPropagationStatus::MechanizationFailure;
        return out;
    }

    const auto discrete = ins::build_ins_discrete_error_model(
        state_, *prop.state, *prop.increment, policy_.noise_policy, policy_.discretization_method);
    if (!discrete || !discrete->phi.allFinite() || !discrete->q_d.allFinite()) {
        out.status = EskfPropagationStatus::ErrorModelFailure;
        return out;
    }

    const int dim = active_state_dimension();
    const int tail_dim = dim - kInsErrorStateDimension;
    Eigen::MatrixXd P_next = covariance_;

    /* Core 15x15 INS covariance propagation: P_15 <- Phi P_15 Phi^T + Q_d. */
    P_next.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>() =
        ins::propagate_ins_covariance(
            covariance_.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>(),
            *discrete);

    /* Cross-covariance with constant/random-walk lever arm and frozen TDCP clone. */
    if (tail_dim > 0) {
        const Eigen::MatrixXd P_15_tail =
            discrete->phi * covariance_.block(0, kInsErrorStateDimension, kInsErrorStateDimension, tail_dim);
        P_next.block(0, kInsErrorStateDimension, kInsErrorStateDimension, tail_dim) = P_15_tail;
        P_next.block(kInsErrorStateDimension, 0, tail_dim, kInsErrorStateDimension) =
            P_15_tail.transpose();
    }

    if (policy_.estimate_lever_arm && policy_.lever_arm_rw_m_per_sqrt_s > 0.0) {
        const double q_l =
            policy_.lever_arm_rw_m_per_sqrt_s * policy_.lever_arm_rw_m_per_sqrt_s *
            prop.increment->dt_s;
        for (int i = 0; i < 3; ++i) {
            P_next(kInsErrorStateDimension + i, kInsErrorStateDimension + i) += q_l;
        }
    }

    P_next = 0.5 * (P_next + P_next.transpose());
    if (!P_next.allFinite()) {
        out.status = EskfPropagationStatus::NumericalFailure;
        return out;
    }

    state_ = *prop.state;
    state_.attitude_body_to_ecef = canonicalize_quaternion(state_.attitude_body_to_ecef);
    current_time_ = s1.physical_time;
    covariance_ = std::move(P_next);
    last_raw_gyro_radps_ = s1.gyro_radps;
    has_last_gyro_ = true;

    out.status = EskfPropagationStatus::Success;
    out.steps_propagated = 1u;
    out.total_dt_s = prop.increment->dt_s;
    out.phi_15 = discrete->phi;
    out.q_d_15 = discrete->q_d;
    return out;
}

/**
 * @brief Propagate state and covariance from current_time() to target_time with exact sub-sample splitting.
 * @param target_time Target physical GPST epoch (>= current_time()).
 * @param samples Chronological IMU rate samples covering [current_time(), target_time].
 * @return Composite propagation status, step count, accumulated Phi_15 and Q_d_15.
 */
EskfPropagationResult LooselyCoupledEskf::propagate_to(
    GnssTime target_time,
    const std::vector<ins::ImuRateSample>& samples) noexcept {
    EskfPropagationResult out{};
    if (!initialized_) {
        out.status = EskfPropagationStatus::NotInitialized;
        return out;
    }
    if (target_time < current_time_) {
        out.status = EskfPropagationStatus::InvalidTime;
        return out;
    }
    if (target_time == current_time_) {
        out.status = EskfPropagationStatus::Success;
        return out;
    }
    if (samples.size() < 2u ||
        samples.front().physical_time > current_time_ ||
        samples.back().physical_time < target_time) {
        out.status = EskfPropagationStatus::ImuDataFailure;
        out.imu_status = ins::ImuIncrementStatus::InvalidSample;
        return out;
    }

    /* Snapshot for atomic rollback if any sub-step fails. */
    const NavState saved_state = state_;
    const GnssTime saved_time = current_time_;
    const Eigen::MatrixXd saved_cov = covariance_;
    const Eigen::Vector3d saved_gyro = last_raw_gyro_radps_;
    const bool saved_has_gyro = has_last_gyro_;

    auto rollback = [&](EskfPropagationResult failure) -> EskfPropagationResult {
        state_ = saved_state;
        current_time_ = saved_time;
        covariance_ = saved_cov;
        last_raw_gyro_radps_ = saved_gyro;
        has_last_gyro_ = saved_has_gyro;
        return failure;
    };

    auto it = std::lower_bound(
        samples.begin(), samples.end(), current_time_,
        [](const ins::ImuRateSample& sample, GnssTime t) {
            return sample.physical_time < t;
        });
    if (it == samples.end()) {
        out.status = EskfPropagationStatus::ImuDataFailure;
        out.imu_status = ins::ImuIncrementStatus::InvalidSample;
        return out;
    }

    ins::ImuRateSample s_curr{};
    std::size_t next_idx = static_cast<std::size_t>(it - samples.begin());
    if (it->physical_time == current_time_) {
        s_curr = *it;
        ++next_idx;
    } else {
        if (next_idx == 0u) {
            out.status = EskfPropagationStatus::ImuDataFailure;
            out.imu_status = ins::ImuIncrementStatus::InvalidSample;
            return out;
        }
        const auto interp = ins::interpolate_imu_rate(
            samples[next_idx - 1u], samples[next_idx], current_time_, policy_.imu_policy);
        if (!interp) {
            out.status = EskfPropagationStatus::ImuDataFailure;
            out.imu_status = diagnose_imu_pair_failure(
                samples[next_idx - 1u], samples[next_idx], policy_.imu_policy);
            return out;
        }
        s_curr = *interp;
    }

    InsErrorCovariance phi_acc = InsErrorCovariance::Identity();
    InsErrorCovariance qd_acc = InsErrorCovariance::Zero();
    std::size_t step_count = 0u;
    double total_dt_s = 0.0;

    while (current_time_ < target_time) {
        if (next_idx >= samples.size()) {
            out.status = EskfPropagationStatus::ImuDataFailure;
            out.imu_status = ins::ImuIncrementStatus::InvalidSample;
            return rollback(out);
        }
        const ins::ImuRateSample& s_raw_next = samples[next_idx];
        ins::ImuRateSample s_next{};
        if (s_raw_next.physical_time <= target_time) {
            s_next = s_raw_next;
            ++next_idx;
        } else {
            const auto interp = ins::interpolate_imu_rate(
                s_curr, s_raw_next, target_time, policy_.imu_policy);
            if (!interp) {
                out.status = EskfPropagationStatus::ImuDataFailure;
                out.imu_status = diagnose_imu_pair_failure(
                    s_curr, s_raw_next, policy_.imu_policy);
                return rollback(out);
            }
            s_next = *interp;
        }

        const EskfPropagationResult step = propagate_step(s_curr, s_next);
        if (step.status != EskfPropagationStatus::Success) {
            return rollback(step);
        }

        phi_acc = step.phi_15 * phi_acc;
        const InsErrorCovariance q_prop =
            step.phi_15 * qd_acc * step.phi_15.transpose() + step.q_d_15;
        qd_acc = 0.5 * (q_prop + q_prop.transpose());
        total_dt_s += step.total_dt_s;
        ++step_count;
        s_curr = s_next;
    }

    out.status = EskfPropagationStatus::Success;
    out.imu_status = ins::ImuIncrementStatus::Success;
    out.mechanization_status = ins::InsMechanizationStatus::Success;
    out.steps_propagated = step_count;
    out.total_dt_s = total_dt_s;
    out.phi_15 = phi_acc;
    out.q_d_15 = qd_acc;
    return out;
}

/**
 * @brief Augment the error state with a stochastic clone of the current pose (r^e, q_b^e) for TDCP.
 * @return True if initialized and cloned successfully (replaces any prior clone cleanly).
 */
bool LooselyCoupledEskf::clone_tdcp_anchor() noexcept {
    if (!initialized_) {
        return false;
    }

    const int base_dim = base_state_dimension();
    const int aug_dim = base_dim + kTdcpCloneDim;
    if (covariance_.rows() < base_dim || covariance_.cols() < base_dim) {
        return false;
    }

    /* Build augmented covariance from the active base block before mutating any state. */
    const Eigen::MatrixXd P_base = covariance_.topLeftCorner(base_dim, base_dim);

    Eigen::MatrixXd J_clone = Eigen::MatrixXd::Zero(kTdcpCloneDim, base_dim);
    J_clone.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    J_clone.block<3, 3>(3, 6) = Eigen::Matrix3d::Identity();

    Eigen::MatrixXd P_aug = Eigen::MatrixXd::Zero(aug_dim, aug_dim);
    P_aug.topLeftCorner(base_dim, base_dim) = P_base;
    P_aug.topRightCorner(base_dim, kTdcpCloneDim) = P_base * J_clone.transpose();
    P_aug.bottomLeftCorner(kTdcpCloneDim, base_dim) = J_clone * P_base;
    P_aug.bottomRightCorner(kTdcpCloneDim, kTdcpCloneDim) =
        J_clone * P_base * J_clone.transpose();
    P_aug = 0.5 * (P_aug + P_aug.transpose());
    if (!P_aug.allFinite()) {
        return false;
    }

    covariance_ = std::move(P_aug);
    tdcp_clone_ = TdcpClonedPose{
        current_time_, state_.position_ecef_m, state_.attitude_body_to_ecef};
    return true;
}

/**
 * @brief Marginally remove the active TDCP cloned pose block without imposing a constraint.
 */
void LooselyCoupledEskf::marginalize_tdcp_clone() noexcept {
    if (!tdcp_clone_) {
        return;
    }
    const int base_dim = base_state_dimension();
    if (covariance_.rows() >= base_dim && covariance_.cols() >= base_dim) {
        covariance_ = covariance_.topLeftCorner(base_dim, base_dim).eval();
    }
    tdcp_clone_.reset();
}

/**
 * @brief Apply an ECEF GNSS antenna position measurement update.
 * @param measurement GNSS position observation and covariance.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_gnss_position(
    const GnssPositionMeasurement& measurement) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!timestamps_match(
            measurement.physical_time, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }
    const auto model = build_gnss_position_model(
        state_, lever_arm_body_m_, policy_.estimate_lever_arm, active_state_dimension(),
        measurement, policy_.position_sigma_floor_m);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }
    return apply_measurement_model(*model, policy_.position_robust);
}

/**
 * @brief Apply an ECEF GNSS antenna velocity measurement update.
 * @param measurement GNSS velocity observation, covariance and optional raw gyro rate.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_gnss_velocity(
    const GnssVelocityMeasurement& measurement) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!timestamps_match(
            measurement.physical_time, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }
    const Eigen::Vector3d raw_gyro =
        measurement.raw_gyro_radps
            ? *measurement.raw_gyro_radps
            : (has_last_gyro_ ? last_raw_gyro_radps_ : state_.gyroscope_bias_radps);
    const auto model = build_gnss_velocity_model(
        state_, lever_arm_body_m_, raw_gyro, policy_.estimate_lever_arm, active_state_dimension(),
        measurement, policy_.velocity_sigma_floor_mps);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }
    return apply_measurement_model(*model, policy_.velocity_robust);
}

/**
 * @brief Apply a stochastic-cloning ECEF TDCP displacement measurement update over [t0, t1].
 * @param measurement TDCP displacement observation spanning [cloned_time, current_time].
 * @param marginalize_clone_after_update When true, marginalize the t0 clone after the update.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_tdcp_displacement(
    const TdcpDisplacementMeasurement& measurement,
    bool marginalize_clone_after_update) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!tdcp_clone_) {
        out.status = EskfUpdateStatus::MissingTdcpClone;
        return out;
    }
    if (!timestamps_match(
            measurement.t0, tdcp_clone_->physical_time, policy_.tdcp_anchor_time_tolerance_s) ||
        !timestamps_match(
            measurement.t1, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }

    const auto model = build_tdcp_displacement_model(
        state_, *tdcp_clone_, lever_arm_body_m_, policy_.estimate_lever_arm,
        base_state_dimension(), active_state_dimension(), measurement, policy_.tdcp_sigma_floor_m);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }

    out = apply_measurement_model(*model, policy_.tdcp_robust);
    if (marginalize_clone_after_update &&
        (out.status == EskfUpdateStatus::Success ||
         out.status == EskfUpdateStatus::RejectedByGate)) {
        marginalize_tdcp_clone();
    }
    return out;
}

/**
 * @brief Apply a zero-velocity update (ZUPT) at the current epoch.
 * @param measurement ZUPT timing and velocity sigma.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_zupt(const ZuptMeasurement& measurement) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!timestamps_match(
            measurement.physical_time, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }
    const auto model = build_zupt_model(state_, active_state_dimension(), measurement);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }
    return apply_measurement_model(*model, policy_.zupt_robust);
}

/**
 * @brief Apply an Earth-rate-aware zero-angular-rate update (ZARU) at the current epoch.
 * @param measurement Stationary raw gyro rate and sigma.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_zaru(const ZaruMeasurement& measurement) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!timestamps_match(
            measurement.physical_time, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }
    const auto model = build_zaru_model(state_, active_state_dimension(), measurement);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }
    return apply_measurement_model(*model, policy_.zaru_robust);
}

/**
 * @brief Apply an opt-in vehicle non-holonomic constraint (lateral/vertical velocity = 0).
 * @param measurement Explicit body-to-vehicle mounting rotation, optional lever arm and sigmas.
 * @return Update status, innovation, NIS, robust weight and 15D reset diagnostics.
 */
EskfUpdateResult LooselyCoupledEskf::update_nhc(const NhcMeasurement& measurement) noexcept {
    EskfUpdateResult out{};
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    if (!timestamps_match(
            measurement.physical_time, current_time_, policy_.tdcp_anchor_time_tolerance_s)) {
        out.status = EskfUpdateStatus::TimestampMismatch;
        return out;
    }
    const Eigen::Vector3d raw_gyro =
        measurement.raw_gyro_radps
            ? *measurement.raw_gyro_radps
            : (has_last_gyro_ ? last_raw_gyro_radps_ : state_.gyroscope_bias_radps);
    const auto model = build_nhc_model(state_, raw_gyro, active_state_dimension(), measurement);
    if (!model) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }
    return apply_measurement_model(*model, policy_.nhc_robust);
}

/**
 * @brief Execute the unified Joseph-form robust ESKF update and SO(3) right-Jacobian reset.
 * @param model Pure measurement model (innovation, H, R_m) matching active_state_dimension().
 * @param robust Robust weighting and optional chi-squared gating policy.
 * @return Update status, diagnostics and 15D reset Jacobian.
 */
EskfUpdateResult LooselyCoupledEskf::apply_measurement_model(
    const EskfMeasurementModel& model,
    const EskfRobustPolicy& robust) noexcept {
    EskfUpdateResult out{};
    out.robust_weight = 0.0;
    if (!initialized_) {
        out.status = EskfUpdateStatus::NotInitialized;
        return out;
    }
    const int dim = active_state_dimension();
    const Eigen::Index m = model.innovation.size();
    if (!valid_eskf_robust_policy(robust) || m <= 0 ||
        !model.innovation.allFinite() ||
        model.H.rows() != m || model.H.cols() != dim || !model.H.allFinite() ||
        model.R.rows() != m || model.R.cols() != m) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }

    Eigen::MatrixXd R_sym;
    if (!validate_spd_matrix(model.R, R_sym)) {
        out.status = EskfUpdateStatus::InvalidMeasurement;
        return out;
    }

    const Eigen::MatrixXd PHT = covariance_ * model.H.transpose();
    const Eigen::MatrixXd S_raw = model.H * PHT + R_sym;
    const Eigen::MatrixXd S_nom = 0.5 * (S_raw + S_raw.transpose());
    if (!S_nom.allFinite()) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    Eigen::LLT<Eigen::MatrixXd> llt_nom(S_nom);
    if (llt_nom.info() != Eigen::Success) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }
    const Eigen::VectorXd whitened =
        llt_nom.matrixL().solve(model.innovation);
    const double nis = whitened.squaredNorm();
    if (!std::isfinite(nis)) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    out.innovation = model.innovation;
    out.nis = nis;

    if (robust.max_mahalanobis_sq && nis > *robust.max_mahalanobis_sq) {
        out.status = EskfUpdateStatus::RejectedByGate;
        out.robust_weight = 0.0;
        return out;
    }

    const double weight = compute_eskf_robust_weight(nis, robust);
    const Eigen::MatrixXd R_eff = R_sym / weight;
    const Eigen::MatrixXd S_eff_raw = model.H * PHT + R_eff;
    const Eigen::MatrixXd S_eff = 0.5 * (S_eff_raw + S_eff_raw.transpose());
    Eigen::LLT<Eigen::MatrixXd> llt_eff(S_eff);
    if (llt_eff.info() != Eigen::Success) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    const Eigen::MatrixXd K = llt_eff.solve(PHT.transpose()).transpose();
    const Eigen::VectorXd dx = K * model.innovation;
    if (!K.allFinite() || !dx.allFinite()) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    const Eigen::Vector3d dtheta = dx.segment<3>(6);
    const auto q_new = safe_so3_boxplus(state_.attitude_body_to_ecef, dtheta);
    const auto jr_body = safe_so3_right_jacobian(dtheta);
    if (!q_new || !jr_body) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    NavState next_state = state_;
    next_state.position_ecef_m += dx.segment<3>(0);
    next_state.velocity_ecef_mps += dx.segment<3>(3);
    next_state.attitude_body_to_ecef = *q_new;
    next_state.gyroscope_bias_radps += dx.segment<3>(9);
    next_state.accelerometer_bias_mps2 += dx.segment<3>(12);
    if (!ins::valid_nav_state(next_state) ||
        !ins::wgs84_gravity_ecef(next_state.position_ecef_m)) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    Eigen::Vector3d next_lever = lever_arm_body_m_;
    if (policy_.estimate_lever_arm) {
        next_lever += dx.segment<3>(kInsErrorStateDimension);
        if (!next_lever.allFinite()) {
            out.status = EskfUpdateStatus::NumericalFailure;
            return out;
        }
    }

    std::optional<TdcpClonedPose> next_clone = tdcp_clone_;
    Eigen::Matrix3d jr_clone = Eigen::Matrix3d::Identity();
    const int clone_offset = base_state_dimension();
    if (next_clone) {
        const Eigen::Vector3d dtheta0 = dx.segment<3>(clone_offset + 3);
        const auto q0_new = safe_so3_boxplus(next_clone->attitude_body_to_ecef, dtheta0);
        const auto jr0 = safe_so3_right_jacobian(dtheta0);
        if (!q0_new || !jr0) {
            out.status = EskfUpdateStatus::NumericalFailure;
            return out;
        }
        next_clone->position_ecef_m += dx.segment<3>(clone_offset);
        next_clone->attitude_body_to_ecef = *q0_new;
        if (!next_clone->position_ecef_m.allFinite()) {
            out.status = EskfUpdateStatus::NumericalFailure;
            return out;
        }
        jr_clone = *jr0;
    }

    /* Joseph-form covariance update for numerical PSD preservation. */
    const Eigen::MatrixXd I_KH = Eigen::MatrixXd::Identity(dim, dim) - K * model.H;
    const Eigen::MatrixXd P_post_raw =
        I_KH * covariance_ * I_KH.transpose() + K * R_eff * K.transpose();
    const Eigen::MatrixXd P_post = 0.5 * (P_post_raw + P_post_raw.transpose());

    /* Tangent-space SO(3) right-Jacobian covariance reset across all active attitude blocks. */
    Eigen::MatrixXd G_reset = Eigen::MatrixXd::Identity(dim, dim);
    G_reset.block<3, 3>(6, 6) = *jr_body;
    if (next_clone) {
        G_reset.block<3, 3>(clone_offset + 3, clone_offset + 3) = jr_clone;
    }
    const Eigen::MatrixXd P_reset_raw = G_reset * P_post * G_reset.transpose();
    const Eigen::MatrixXd P_next = 0.5 * (P_reset_raw + P_reset_raw.transpose());
    if (!P_next.allFinite()) {
        out.status = EskfUpdateStatus::NumericalFailure;
        return out;
    }

    state_ = next_state;
    lever_arm_body_m_ = next_lever;
    tdcp_clone_ = next_clone;
    covariance_ = P_next;

    out.status = EskfUpdateStatus::Success;
    out.robust_weight = weight;
    out.injected_ins_error = dx.head<kInsErrorStateDimension>();
    out.reset_jacobian_15 = G_reset.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>();
    if (policy_.estimate_lever_arm) {
        out.injected_lever_arm_error_m = dx.segment<3>(kInsErrorStateDimension);
    }
    return out;
}

}
