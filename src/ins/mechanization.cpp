#include "navref/ins/mechanization.hpp"

#include "navref/ins/gravity.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <cmath>

namespace navref::ins {
namespace {

/**
 * @brief Validate a pre-assembled IMU increment before propagation.
 * @param inc IMU increment structure.
 * @return True if duration is strictly positive finite and vectors are finite.
 */
bool valid_increment(const ImuIncrement& inc) noexcept {
    return std::isfinite(inc.dt_s) && inc.dt_s > 0.0 &&
           inc.end_time.gpst_ns() > inc.start_time.gpst_ns() &&
           inc.delta_theta_rad.allFinite() &&
           inc.delta_velocity_mid_mps.allFinite() &&
           inc.mean_angular_rate_radps.allFinite() &&
           inc.mean_specific_force_mps2.allFinite();
}

}

/**
 * @brief Check whether a nominal ECEF NavState has finite vectors and a valid unit quaternion.
 * @param state Nominal INS state in ECEF.
 * @return True if all fields are finite and the quaternion norm is within tolerance of unity.
 */
bool valid_nav_state(const NavState& state) noexcept {
    if (!state.position_ecef_m.allFinite() ||
        !state.velocity_ecef_mps.allFinite() ||
        !state.attitude_body_to_ecef.coeffs().allFinite() ||
        !state.gyroscope_bias_radps.allFinite() ||
        !state.accelerometer_bias_mps2.allFinite()) {
        return false;
    }
    const double q_norm = state.attitude_body_to_ecef.norm();
    return std::isfinite(q_norm) && std::abs(q_norm - 1.0) <= 1e-6;
}

/**
 * @brief Propagate a nominal ECEF NavState across one pre-assembled IMU increment.
 * @param state Nominal INS state at increment.start_time.
 * @param increment Two-sample coning/sculling-corrected IMU increment.
 * @return Propagated nominal NavState at increment.end_time, or explicit status on failure.
 * @see Mathematical Reference Section 3.
 */
InsPropagationResult propagate_ins_increment(
    const NavState& state,
    const ImuIncrement& increment) noexcept {
    InsPropagationResult out{};
    if (!valid_nav_state(state)) {
        out.status = InsMechanizationStatus::InvalidState;
        return out;
    }
    if (!valid_increment(increment)) {
        out.status = InsMechanizationStatus::InvalidIncrement;
        return out;
    }

    const double dt = increment.dt_s;
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Quaterniond q_b0_e = state.attitude_body_to_ecef.normalized();

    /* 1. Exact constant-rate ECEF attitude update: R_1 = Exp(-w_ie * dt) * R_0 * Exp(dtheta_b). */
    const Eigen::Quaterniond q_earth_full = so3::exp(-omega_ie * dt);
    const Eigen::Quaterniond q_body_step = so3::exp(increment.delta_theta_rad);
    Eigen::Quaterniond q_b1_e = (q_earth_full * q_b0_e * q_body_step).normalized();
    if (q_b1_e.w() < 0.0) {
        q_b1_e.coeffs() = -q_b1_e.coeffs();
    }

    /* 2. Rotate midpoint-frame velocity increment dv_f^{b_mid} into ECEF using exact midpoint attitude. */
    const Eigen::Quaterniond q_earth_half = so3::exp(-0.5 * omega_ie * dt);
    const Eigen::Quaterniond q_body_half = so3::exp(0.5 * increment.delta_theta_rad);
    const Eigen::Quaterniond q_bmid_e = (q_earth_half * q_b0_e * q_body_half).normalized();
    const Eigen::Vector3d dv_f_ecef =
        q_bmid_e.toRotationMatrix() * increment.delta_velocity_mid_mps;

    /* 3. Two-step midpoint gravity and Coriolis velocity/position integration. */
    const auto g0 = wgs84_gravity_ecef(state.position_ecef_m);
    if (!g0) {
        out.status = InsMechanizationStatus::GravityDomainFailure;
        return out;
    }
    const Eigen::Vector3d coriolis0 = 2.0 * omega_ie.cross(state.velocity_ecef_mps);
    const Eigen::Vector3d v_pred =
        state.velocity_ecef_mps + dv_f_ecef + (g0->gravity_ecef_mps2 - coriolis0) * dt;
    const Eigen::Vector3d v_mid = 0.5 * (state.velocity_ecef_mps + v_pred);
    const Eigen::Vector3d r_mid = state.position_ecef_m + 0.5 * v_mid * dt;

    const auto g_mid = wgs84_gravity_ecef(r_mid);
    if (!g_mid) {
        out.status = InsMechanizationStatus::GravityDomainFailure;
        return out;
    }
    const Eigen::Vector3d coriolis_mid = 2.0 * omega_ie.cross(v_mid);
    const Eigen::Vector3d v_next =
        state.velocity_ecef_mps + dv_f_ecef + (g_mid->gravity_ecef_mps2 - coriolis_mid) * dt;
    const Eigen::Vector3d r_next =
        state.position_ecef_m + 0.5 * (state.velocity_ecef_mps + v_next) * dt;

    NavState next = state;
    next.position_ecef_m = r_next;
    next.velocity_ecef_mps = v_next;
    next.attitude_body_to_ecef = q_b1_e;

    if (!valid_nav_state(next)) {
        out.status = InsMechanizationStatus::InvalidState;
        return out;
    }
    out.status = InsMechanizationStatus::Success;
    out.imu_status = ImuIncrementStatus::Success;
    out.state = next;
    out.increment = increment;
    return out;
}

/**
 * @brief Propagate a nominal ECEF NavState between two consecutive instantaneous IMU rate samples.
 * @param state Nominal INS state at s0.physical_time.
 * @param s0 Start-of-interval raw IMU rate sample.
 * @param s1 End-of-interval raw IMU rate sample.
 * @param policy Synchronization, clock-segment and gap bounds.
 * @return Propagated nominal NavState and assembled increment, or explicit failure status.
 * @see Mathematical Reference Section 3.
 */
InsPropagationResult propagate_ins_step(
    const NavState& state,
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    const ImuIncrementPolicy& policy) noexcept {
    InsPropagationResult out{};
    if (!valid_nav_state(state)) {
        out.status = InsMechanizationStatus::InvalidState;
        return out;
    }
    const auto inc_res = build_imu_increment(
        s0, s1, state.gyroscope_bias_radps, state.accelerometer_bias_mps2, policy);
    if (inc_res.status != ImuIncrementStatus::Success || !inc_res.increment) {
        out.status = InsMechanizationStatus::ImuDataFailure;
        out.imu_status = inc_res.status;
        return out;
    }
    return propagate_ins_increment(state, *inc_res.increment);
}

/**
 * @brief Propagate a nominal ECEF NavState across a chronological sequence of instantaneous IMU rate samples.
 * @param initial_state Nominal INS state at samples.front().physical_time.
 * @param samples Sequence of at least two instantaneous IMU rate samples.
 * @param policy Synchronization, clock-segment and gap bounds.
 * @return Final propagated nominal NavState, stopping immediately with explicit status on any gap or defect.
 */
InsPropagationResult propagate_ins_sequence(
    const NavState& initial_state,
    const std::vector<ImuRateSample>& samples,
    const ImuIncrementPolicy& policy) noexcept {
    InsPropagationResult out{};
    if (!valid_nav_state(initial_state)) {
        out.status = InsMechanizationStatus::InvalidState;
        return out;
    }
    if (samples.size() < 2u) {
        out.status = InsMechanizationStatus::ImuDataFailure;
        out.imu_status = ImuIncrementStatus::InvalidSample;
        return out;
    }
    NavState current = initial_state;
    std::optional<ImuIncrement> last_inc;
    for (std::size_t k = 0; k + 1u < samples.size(); ++k) {
        const auto step = propagate_ins_step(current, samples[k], samples[k + 1u], policy);
        if (step.status != InsMechanizationStatus::Success || !step.state) {
            return step;
        }
        current = *step.state;
        last_inc = step.increment;
    }
    out.status = InsMechanizationStatus::Success;
    out.imu_status = ImuIncrementStatus::Success;
    out.state = current;
    out.increment = last_inc;
    return out;
}

}
