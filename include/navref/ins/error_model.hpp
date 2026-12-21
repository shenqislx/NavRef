#pragma once

#include "navref/core/nav_state.hpp"
#include "navref/ins/imu_increment.hpp"

#include <Eigen/Core>

#include <optional>

namespace navref::ins {

inline constexpr int kInsNoiseDimension = 12;
using InsContinuousTransition = Eigen::Matrix<double, kInsErrorStateDimension, kInsErrorStateDimension>;
using InsNoiseInputMatrix = Eigen::Matrix<double, kInsErrorStateDimension, kInsNoiseDimension>;
using InsNoiseSpectralDensity = Eigen::Matrix<double, kInsNoiseDimension, kInsNoiseDimension>;

enum class ErrorDiscretizationMethod {
    /* Exact 30x30 Van Loan matrix exponential via scaling-and-squaring Pade(13,13). */
    VanLoanExact,
    /* Fast third-order transition with exact SO(3) attitude block and symmetric trapezoidal Qd. */
    FastSecondOrder
};

struct InsNoisePolicy {
    /* Continuous-time white noise spectral density roots (random walk). */
    double accel_noise_mps2_per_sqrt_hz{0.05};
    double gyro_noise_radps_per_sqrt_hz{0.005};
    /* Bias random-walk spectral density roots (instability driving noise). */
    double gyro_bias_rw_radps_per_sqrt_s{1e-4};
    double accel_bias_rw_mps2_per_sqrt_s{2e-3};
    /* Optional first-order Gauss-Markov bias correlation times in seconds (0 = pure random walk). */
    double gyro_bias_correlation_time_s{0.0};
    double accel_bias_correlation_time_s{0.0};
};

struct InsContinuousErrorModel {
    /* Continuous 15x15 dynamics matrix F in tangent ordering [dr^e, dv^e, dtheta^b, db_g^b, db_a^b]. */
    InsContinuousTransition F{InsContinuousTransition::Zero()};
    /* Continuous 15x12 noise input matrix L for noise ordering [n_a, n_g, w_g, w_a]. */
    InsNoiseInputMatrix L{InsNoiseInputMatrix::Zero()};
    /* Continuous 12x12 diagonal noise PSD Q_c. */
    InsNoiseSpectralDensity Q_c{InsNoiseSpectralDensity::Zero()};
    /* Continuous 15x15 state-space PSD S = L Q_c L^T. */
    InsErrorCovariance S{InsErrorCovariance::Zero()};
};

struct InsDiscreteErrorModel {
    /* Discrete 15x15 error-state transition matrix Phi_k. */
    InsErrorCovariance phi{InsErrorCovariance::Identity()};
    /* Discrete symmetric 15x15 process noise covariance Q_{d,k}. */
    InsErrorCovariance q_d{InsErrorCovariance::Zero()};
    double dt_s{0.0};
    ErrorDiscretizationMethod method{ErrorDiscretizationMethod::FastSecondOrder};
};

/**
 * @brief Validate an INS continuous noise and bias correlation policy.
 * @param policy Continuous IMU noise densities and optional correlation times.
 * @return True if all noise densities are finite nonnegative and correlation times are finite nonnegative.
 */
[[nodiscard]] bool valid_ins_noise_policy(const InsNoisePolicy& policy) noexcept;

/**
 * @brief Assemble the 15-state continuous ECEF INS error-state model (F, L, Q_c, S).
 * @param state Nominal ECEF INS state at the linearization point.
 * @param corrected_angular_rate_radps Bias-corrected body angular rate omega^b in rad/s.
 * @param corrected_specific_force_mps2 Bias-corrected body specific force f^b in m/s^2.
 * @param noise Continuous IMU noise and bias correlation policy.
 * @return Continuous error model, or nullopt for invalid state, nonfinite inputs, invalid policy or gravity failure.
 * @see Mathematical Reference Section 4.
 */
[[nodiscard]] std::optional<InsContinuousErrorModel> build_ins_continuous_error_model(
    const NavState& state,
    const Eigen::Vector3d& corrected_angular_rate_radps,
    const Eigen::Vector3d& corrected_specific_force_mps2,
    const InsNoisePolicy& noise) noexcept;

/**
 * @brief Discretize a continuous 15-state INS error model over duration dt_s.
 * @param continuous Continuous error model (F, L, Q_c, S).
 * @param corrected_angular_rate_radps Bias-corrected body angular rate used for exact attitude block in fast mode.
 * @param dt_s Strictly positive interval duration in seconds.
 * @param method Exact Van Loan matrix exponential or fast second/third-order discretization.
 * @return Discrete transition Phi and process covariance Q_d, or nullopt on invalid inputs or numerical failure.
 * @see Mathematical Reference Section 4.
 */
[[nodiscard]] std::optional<InsDiscreteErrorModel> discretize_ins_error_model(
    const InsContinuousErrorModel& continuous,
    const Eigen::Vector3d& corrected_angular_rate_radps,
    double dt_s,
    ErrorDiscretizationMethod method = ErrorDiscretizationMethod::FastSecondOrder) noexcept;

/**
 * @brief Build the discrete 15-state error transition directly across one midpoint-linearized IMU increment.
 * @param state_start Nominal ECEF INS state at increment.start_time.
 * @param state_end Nominal ECEF INS state at increment.end_time.
 * @param increment Assembled IMU increment spanning [start_time, end_time].
 * @param noise Continuous IMU noise policy.
 * @param method Exact Van Loan or fast discretization method.
 * @return Discrete transition Phi and process covariance Q_d evaluated at the midpoint state, or nullopt on failure.
 */
[[nodiscard]] std::optional<InsDiscreteErrorModel> build_ins_discrete_error_model(
    const NavState& state_start,
    const NavState& state_end,
    const ImuIncrement& increment,
    const InsNoisePolicy& noise,
    ErrorDiscretizationMethod method = ErrorDiscretizationMethod::FastSecondOrder) noexcept;

/**
 * @brief Propagate a 15x15 INS error covariance using P^- = Phi P^+ Phi^T + Q_d.
 * @param covariance Current 15x15 error covariance P^+.
 * @param discrete Discrete transition Phi and process covariance Q_d.
 * @return Symmetrized propagated 15x15 covariance P^-.
 * @note Symmetry averaging removes floating-point roundoff only; callers should check PSD via inspect_covariance.
 */
[[nodiscard]] InsErrorCovariance propagate_ins_covariance(
    const InsErrorCovariance& covariance,
    const InsDiscreteErrorModel& discrete) noexcept;

}
