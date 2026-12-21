#include "navref/ins/error_model.hpp"

#include "navref/ins/gravity.hpp"
#include "navref/ins/mechanization.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>

namespace navref::ins {
namespace {

using Matrix30d = Eigen::Matrix<double, 2 * kInsErrorStateDimension, 2 * kInsErrorStateDimension>;

/**
 * @brief Compute the matrix exponential of a 30x30 double matrix via Higham (2005) scaling-and-squaring Pade(13,13).
 * @param input Square 30x30 real matrix M.
 * @return Matrix exponential exp(M), or nullopt on nonfinite inputs or excessive norm scaling.
 */
std::optional<Matrix30d> matrix_exp_30x30(const Matrix30d& input) noexcept {
    if (!input.allFinite()) {
        return std::nullopt;
    }
    /* Matrix 1-norm (maximum absolute column sum). */
    const double norm1 = input.cwiseAbs().colwise().sum().maxCoeff();
    if (!std::isfinite(norm1)) {
        return std::nullopt;
    }
    constexpr double kTheta13 = 5.371920351148152;
    int squarings = 0;
    if (norm1 > kTheta13) {
        const double ratio = norm1 / kTheta13;
        squarings = std::max(0, static_cast<int>(std::ceil(std::log2(ratio))));
        if (squarings > 30) {
            return std::nullopt;
        }
    }
    const double scale = std::ldexp(1.0, -squarings);
    const Matrix30d a = input * scale;
    const Matrix30d a2 = a * a;
    const Matrix30d a4 = a2 * a2;
    const Matrix30d a6 = a2 * a4;
    const Matrix30d eye = Matrix30d::Identity();

    /* Exact [13/13] diagonal Pade coefficients b_k = (26 - k)! / (k! * (13 - k)!). */
    constexpr double b0 = 64764752532480000.0;
    constexpr double b1 = 32382376266240000.0;
    constexpr double b2 = 7771770303897600.0;
    constexpr double b3 = 1187353796428800.0;
    constexpr double b4 = 129060195264000.0;
    constexpr double b5 = 10559470521600.0;
    constexpr double b6 = 670442572800.0;
    constexpr double b7 = 33522128640.0;
    constexpr double b8 = 1323241920.0;
    constexpr double b9 = 40840800.0;
    constexpr double b10 = 960960.0;
    constexpr double b11 = 16380.0;
    constexpr double b12 = 182.0;
    constexpr double b13 = 1.0;

    const Matrix30d u =
        a * (a6 * (b13 * a6 + b11 * a4 + b9 * a2) + b7 * a6 + b5 * a4 + b3 * a2 + b1 * eye);
    const Matrix30d v =
        a6 * (b12 * a6 + b10 * a4 + b8 * a2) + b6 * a6 + b4 * a4 + b2 * a2 + b0 * eye;

    const Matrix30d denom = v - u;
    const Matrix30d numer = v + u;
    const Eigen::PartialPivLU<Matrix30d> lu(denom);
    Matrix30d result = lu.solve(numer);
    if (!result.allFinite()) {
        return std::nullopt;
    }
    for (int i = 0; i < squarings; ++i) {
        result = result * result;
        if (!result.allFinite()) {
            return std::nullopt;
        }
    }
    return result;
}

}

/**
 * @brief Validate an INS continuous noise and bias correlation policy.
 * @param policy Continuous IMU noise densities and optional correlation times.
 * @return True if all noise densities are finite nonnegative and correlation times are finite nonnegative.
 */
bool valid_ins_noise_policy(const InsNoisePolicy& policy) noexcept {
    return std::isfinite(policy.accel_noise_mps2_per_sqrt_hz) &&
           policy.accel_noise_mps2_per_sqrt_hz >= 0.0 &&
           std::isfinite(policy.gyro_noise_radps_per_sqrt_hz) &&
           policy.gyro_noise_radps_per_sqrt_hz >= 0.0 &&
           std::isfinite(policy.gyro_bias_rw_radps_per_sqrt_s) &&
           policy.gyro_bias_rw_radps_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.accel_bias_rw_mps2_per_sqrt_s) &&
           policy.accel_bias_rw_mps2_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.gyro_bias_correlation_time_s) &&
           policy.gyro_bias_correlation_time_s >= 0.0 &&
           std::isfinite(policy.accel_bias_correlation_time_s) &&
           policy.accel_bias_correlation_time_s >= 0.0;
}

/**
 * @brief Assemble the 15-state continuous ECEF INS error-state model (F, L, Q_c, S).
 * @param state Nominal ECEF INS state at the linearization point.
 * @param corrected_angular_rate_radps Bias-corrected body angular rate omega^b in rad/s.
 * @param corrected_specific_force_mps2 Bias-corrected body specific force f^b in m/s^2.
 * @param noise Continuous IMU noise and bias correlation policy.
 * @return Continuous error model, or nullopt for invalid state, nonfinite inputs, invalid policy or gravity failure.
 * @see Mathematical Reference Section 4.
 */
std::optional<InsContinuousErrorModel> build_ins_continuous_error_model(
    const NavState& state,
    const Eigen::Vector3d& corrected_angular_rate_radps,
    const Eigen::Vector3d& corrected_specific_force_mps2,
    const InsNoisePolicy& noise) noexcept {
    if (!valid_nav_state(state) || !valid_ins_noise_policy(noise) ||
        !corrected_angular_rate_radps.allFinite() ||
        !corrected_specific_force_mps2.allFinite()) {
        return std::nullopt;
    }
    const auto grav = wgs84_gravity_ecef(state.position_ecef_m);
    if (!grav) {
        return std::nullopt;
    }

    const Eigen::Matrix3d r_be = state.attitude_body_to_ecef.normalized().toRotationMatrix();
    const Eigen::Matrix3d omega_ie_skew =
        so3::skew(Eigen::Vector3d(0.0, 0.0, kWgs84EarthRotationRadps));

    InsContinuousErrorModel out{};
    /* Tangent ordering: [dr^e(0..2), dv^e(3..5), dtheta^b(6..8), db_g^b(9..11), db_a^b(12..14)]. */
    out.F.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();
    out.F.block<3, 3>(3, 0) = grav->gradient_ecef_s2;
    out.F.block<3, 3>(3, 3) = -2.0 * omega_ie_skew;
    out.F.block<3, 3>(3, 6) = -r_be * so3::skew(corrected_specific_force_mps2);
    out.F.block<3, 3>(3, 12) = -r_be;
    out.F.block<3, 3>(6, 6) = -so3::skew(corrected_angular_rate_radps);
    out.F.block<3, 3>(6, 9) = -Eigen::Matrix3d::Identity();
    if (noise.gyro_bias_correlation_time_s > 0.0) {
        out.F.block<3, 3>(9, 9) =
            (-1.0 / noise.gyro_bias_correlation_time_s) * Eigen::Matrix3d::Identity();
    }
    if (noise.accel_bias_correlation_time_s > 0.0) {
        out.F.block<3, 3>(12, 12) =
            (-1.0 / noise.accel_bias_correlation_time_s) * Eigen::Matrix3d::Identity();
    }

    /* Noise ordering: [n_a(0..2), n_g(3..5), w_g(6..8), w_a(9..11)]. */
    out.L.block<3, 3>(3, 0) = -r_be;
    out.L.block<3, 3>(6, 3) = -Eigen::Matrix3d::Identity();
    out.L.block<3, 3>(9, 6) = Eigen::Matrix3d::Identity();
    out.L.block<3, 3>(12, 9) = Eigen::Matrix3d::Identity();

    const double sa2 = noise.accel_noise_mps2_per_sqrt_hz * noise.accel_noise_mps2_per_sqrt_hz;
    const double sg2 = noise.gyro_noise_radps_per_sqrt_hz * noise.gyro_noise_radps_per_sqrt_hz;
    const double sbg2 = noise.gyro_bias_rw_radps_per_sqrt_s * noise.gyro_bias_rw_radps_per_sqrt_s;
    const double sba2 = noise.accel_bias_rw_mps2_per_sqrt_s * noise.accel_bias_rw_mps2_per_sqrt_s;

    out.Q_c.block<3, 3>(0, 0) = sa2 * Eigen::Matrix3d::Identity();
    out.Q_c.block<3, 3>(3, 3) = sg2 * Eigen::Matrix3d::Identity();
    out.Q_c.block<3, 3>(6, 6) = sbg2 * Eigen::Matrix3d::Identity();
    out.Q_c.block<3, 3>(9, 9) = sba2 * Eigen::Matrix3d::Identity();

    const InsErrorCovariance s_raw = out.L * out.Q_c * out.L.transpose();
    out.S = 0.5 * (s_raw + s_raw.transpose());
    if (!out.F.allFinite() || !out.S.allFinite()) {
        return std::nullopt;
    }
    return out;
}

/**
 * @brief Discretize a continuous 15-state INS error model over duration dt_s.
 * @param continuous Continuous error model (F, L, Q_c, S); attitude rate is extracted from F(6..8, 6..8).
 * @param dt_s Strictly positive interval duration in seconds.
 * @param method Exact Van Loan matrix exponential or fast second/third-order discretization.
 * @return Discrete transition Phi and process covariance Q_d, or nullopt on invalid inputs or numerical failure.
 * @see Mathematical Reference Section 4.
 */
std::optional<InsDiscreteErrorModel> discretize_ins_error_model(
    const InsContinuousErrorModel& continuous,
    double dt_s,
    ErrorDiscretizationMethod method) noexcept {
    if (!std::isfinite(dt_s) || dt_s <= 0.0 ||
        !continuous.F.allFinite() || !continuous.S.allFinite()) {
        return std::nullopt;
    }
    if (method != ErrorDiscretizationMethod::VanLoanExact &&
        method != ErrorDiscretizationMethod::FastSecondOrder) {
        return std::nullopt;
    }

    InsDiscreteErrorModel out{};
    out.dt_s = dt_s;
    out.method = method;

    if (method == ErrorDiscretizationMethod::VanLoanExact) {
        /* Van Loan block matrix: [F, S; 0, -F^T] * dt -> [Phi, B; 0, Phi^{-T}], Q_d = B * Phi^T. */
        Matrix30d van_loan = Matrix30d::Zero();
        van_loan.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>() =
            continuous.F * dt_s;
        van_loan.topRightCorner<kInsErrorStateDimension, kInsErrorStateDimension>() =
            continuous.S * dt_s;
        van_loan.bottomRightCorner<kInsErrorStateDimension, kInsErrorStateDimension>() =
            -continuous.F.transpose() * dt_s;
        const auto exp_m = matrix_exp_30x30(van_loan);
        if (!exp_m) {
            return std::nullopt;
        }
        out.phi = exp_m->topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>();
        const InsErrorCovariance b_block =
            exp_m->topRightCorner<kInsErrorStateDimension, kInsErrorStateDimension>();
        const InsErrorCovariance qd_raw = b_block * out.phi.transpose();
        out.q_d = 0.5 * (qd_raw + qd_raw.transpose());
    } else {
        /* Extract body angular rate directly from F(6..8, 6..8) = -[omega^b]_x for single-source consistency. */
        const Eigen::Matrix3d neg_w_skew = continuous.F.block<3, 3>(6, 6);
        const double skew_scale = std::max(1.0, neg_w_skew.cwiseAbs().maxCoeff());
        if ((neg_w_skew + neg_w_skew.transpose()).cwiseAbs().maxCoeff() > 1e-12 * skew_scale) {
            return std::nullopt;
        }
        const Eigen::Vector3d neg_w_dt(
            -0.5 * (neg_w_skew(1, 2) - neg_w_skew(2, 1)) * dt_s,
            -0.5 * (neg_w_skew(2, 0) - neg_w_skew(0, 2)) * dt_s,
            -0.5 * (neg_w_skew(0, 1) - neg_w_skew(1, 0)) * dt_s);
        if (!neg_w_dt.allFinite() || !std::isfinite(neg_w_dt.stableNorm())) {
            return std::nullopt;
        }
        /* Fast third-order Taylor transition with exact SO(3) attitude block and trapezoidal Q_d. */
        const InsErrorCovariance f_dt = continuous.F * dt_s;
        const InsErrorCovariance f_dt2 = f_dt * f_dt;
        const InsErrorCovariance f_dt3 = f_dt2 * f_dt;
        out.phi = InsErrorCovariance::Identity() + f_dt + 0.5 * f_dt2 + (1.0 / 6.0) * f_dt3;
        out.phi.block<3, 3>(6, 6) = so3::exp(neg_w_dt).toRotationMatrix();
        const InsErrorCovariance qd_raw =
            0.5 * (out.phi * continuous.S * out.phi.transpose() + continuous.S) * dt_s;
        out.q_d = 0.5 * (qd_raw + qd_raw.transpose());
    }

    if (!out.phi.allFinite() || !out.q_d.allFinite()) {
        return std::nullopt;
    }
    return out;
}

/**
 * @brief Build the discrete 15-state error transition directly across one midpoint-linearized IMU increment.
 * @param state_start Nominal ECEF INS state at increment.start_time.
 * @param state_end Nominal ECEF INS state at increment.end_time.
 * @param increment Assembled IMU increment spanning [start_time, end_time].
 * @param noise Continuous IMU noise policy.
 * @param method Exact Van Loan or fast discretization method.
 * @return Discrete transition Phi and process covariance Q_d evaluated at the midpoint state, or nullopt on failure.
 */
std::optional<InsDiscreteErrorModel> build_ins_discrete_error_model(
    const NavState& state_start,
    const NavState& state_end,
    const ImuIncrement& increment,
    const InsNoisePolicy& noise,
    ErrorDiscretizationMethod method) noexcept {
    if (!valid_nav_state(state_start) || !valid_nav_state(state_end) ||
        !std::isfinite(increment.dt_s) || increment.dt_s <= 0.0 ||
        increment.end_time <= increment.start_time) {
        return std::nullopt;
    }
    const std::uint64_t dt_ns =
        static_cast<std::uint64_t>(increment.end_time.gpst_ns()) -
        static_cast<std::uint64_t>(increment.start_time.gpst_ns());
    const double dt_from_time = static_cast<double>(dt_ns) * 1e-9;
    if (!std::isfinite(dt_from_time) ||
        std::abs(increment.dt_s - dt_from_time) > 1e-9 * std::max(1.0, increment.dt_s)) {
        return std::nullopt;
    }
    Eigen::Quaterniond q0 = state_start.attitude_body_to_ecef.normalized();
    Eigen::Quaterniond q1 = state_end.attitude_body_to_ecef.normalized();
    if (q0.dot(q1) < 0.0) {
        q1.coeffs() = -q1.coeffs();
    }
    NavState mid{};
    mid.position_ecef_m = 0.5 * (state_start.position_ecef_m + state_end.position_ecef_m);
    mid.velocity_ecef_mps = 0.5 * (state_start.velocity_ecef_mps + state_end.velocity_ecef_mps);
    mid.attitude_body_to_ecef = q0.slerp(0.5, q1).normalized();
    mid.gyroscope_bias_radps =
        0.5 * (state_start.gyroscope_bias_radps + state_end.gyroscope_bias_radps);
    mid.accelerometer_bias_mps2 =
        0.5 * (state_start.accelerometer_bias_mps2 + state_end.accelerometer_bias_mps2);

    const auto cont = build_ins_continuous_error_model(
        mid, increment.mean_angular_rate_radps, increment.mean_specific_force_mps2, noise);
    if (!cont) {
        return std::nullopt;
    }
    return discretize_ins_error_model(*cont, increment.dt_s, method);
}

/**
 * @brief Propagate a 15x15 INS error covariance using P^- = Phi P^+ Phi^T + Q_d.
 * @param covariance Current 15x15 error covariance P^+.
 * @param discrete Discrete transition Phi and process covariance Q_d.
 * @return Symmetrized propagated 15x15 covariance P^-.
 * @note Symmetry averaging removes floating-point roundoff only; callers should check PSD via inspect_covariance.
 */
InsErrorCovariance propagate_ins_covariance(
    const InsErrorCovariance& covariance,
    const InsDiscreteErrorModel& discrete) noexcept {
    const InsErrorCovariance raw =
        discrete.phi * covariance * discrete.phi.transpose() + discrete.q_d;
    return 0.5 * (raw + raw.transpose());
}

}
