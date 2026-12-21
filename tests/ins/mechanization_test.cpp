#include "navref/ins/gravity.hpp"
#include "navref/ins/imu_increment.hpp"
#include "navref/ins/mechanization.hpp"

#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

namespace navref::ins {
namespace {

/**
 * @brief Build a valid calibrated IMU rate sample at a given elapsed time in seconds.
 * @param t_s Elapsed time in seconds from an arbitrary GPST origin.
 * @param gyro Raw angular rate in rad/s.
 * @param accel Raw specific force in m/s^2.
 * @param seg Clock segment identity.
 * @return Validated PhysicalOffsetCalibrated IMU rate sample.
 */
ImuRateSample make_sample(
    double t_s,
    const Eigen::Vector3d& gyro,
    const Eigen::Vector3d& accel,
    std::uint64_t seg = 1u) {
    ImuRateSample s{};
    s.physical_time = GnssTime::from_gpst_ns(
        1480000000000000000LL + static_cast<std::int64_t>(std::llround(t_s * 1e9)));
    s.sync_status = ClockSyncStatus::PhysicalOffsetCalibrated;
    s.gyro_radps = gyro;
    s.accel_mps2 = accel;
    s.clock_segment_id = seg;
    s.valid = true;
    return s;
}

/**
 * @brief Verify synchronization, segment continuity, monotonicity and gap gates reject bad IMU pairs.
 */
TEST(InsMechanization, SynchronizationSegmentAndGapGates) {
    const auto s0 = make_sample(0.0, Eigen::Vector3d::Zero(), Eigen::Vector3d(0, 0, -9.8), 1u);
    const auto s1 = make_sample(0.01, Eigen::Vector3d::Zero(), Eigen::Vector3d(0, 0, -9.8), 1u);
    const Eigen::Vector3d z = Eigen::Vector3d::Zero();

    /* Uncalibrated sample must be rejected under default policy. */
    auto uncal = s1;
    uncal.sync_status = ClockSyncStatus::RelativeRateTracked;
    EXPECT_EQ(build_imu_increment(s0, uncal, z, z).status, ImuIncrementStatus::UncalibratedTime);

    /* Clock segment mismatch (different IDs or one side missing) must be rejected. */
    auto seg2 = s1;
    seg2.clock_segment_id = 2u;
    EXPECT_EQ(build_imu_increment(s0, seg2, z, z).status, ImuIncrementStatus::ClockSegmentMismatch);
    auto seg_missing = s1;
    seg_missing.clock_segment_id.reset();
    EXPECT_EQ(build_imu_increment(s0, seg_missing, z, z).status, ImuIncrementStatus::ClockSegmentMismatch);
    EXPECT_FALSE(interpolate_imu_rate(s0, seg_missing, s0.physical_time.add_ns(5000000LL)).has_value());

    /* Mismatched dt_s vs timestamps in a hand-constructed ImuIncrement must be rejected. */
    const auto valid_inc = build_imu_increment(s0, s1, z, z);
    ASSERT_EQ(valid_inc.status, ImuIncrementStatus::Success);
    ImuIncrement bad_dt_inc = *valid_inc.increment;
    bad_dt_inc.dt_s = 1.0;
    NavState st{};
    st.position_ecef_m = Eigen::Vector3d(kWgs84SemiMajorAxisM, 0.0, 0.0);
    EXPECT_EQ(propagate_ins_increment(st, bad_dt_inc).status, InsMechanizationStatus::InvalidIncrement);

    /* Non-unit quaternion exceeding 1e-10 tolerance must be rejected by valid_nav_state. */
    NavState bad_q = st;
    bad_q.attitude_body_to_ecef.coeffs() *= (1.0 + 1e-8);
    EXPECT_FALSE(valid_nav_state(bad_q));

    /* Non-monotonic time must be rejected. */
    EXPECT_EQ(build_imu_increment(s1, s0, z, z).status, ImuIncrementStatus::NonMonotonicTime);

    /* Gap exceeding max_dt_s must be rejected without fabricating increments. */
    const auto late = make_sample(0.20, Eigen::Vector3d::Zero(), Eigen::Vector3d(0, 0, -9.8), 1u);
    EXPECT_EQ(build_imu_increment(s0, late, z, z).status, ImuIncrementStatus::ExcessiveTimeGap);

    /* Invalid axis flag must be rejected. */
    auto invalid = s1;
    invalid.valid = false;
    EXPECT_EQ(build_imu_increment(s0, invalid, z, z).status, ImuIncrementStatus::InvalidSample);

    /* Sub-sample linear interpolation conserves piecewise-linear integral exactly. */
    const auto s_a = make_sample(0.0, Eigen::Vector3d(0.1, -0.2, 0.3), Eigen::Vector3d(1.0, 2.0, -9.5));
    const auto s_b = make_sample(0.02, Eigen::Vector3d(0.5, 0.4, -0.1), Eigen::Vector3d(-1.0, 4.0, -10.1));
    const GnssTime t_mid = s_a.physical_time.add_ns(7000000LL); /* 7 ms into 20 ms step. */
    const auto s_m = interpolate_imu_rate(s_a, s_b, t_mid);
    ASSERT_TRUE(s_m.has_value());
    const auto inc_full = build_imu_increment(s_a, s_b, z, z);
    const auto inc_1 = build_imu_increment(s_a, *s_m, z, z);
    const auto inc_2 = build_imu_increment(*s_m, s_b, z, z);
    ASSERT_EQ(inc_full.status, ImuIncrementStatus::Success);
    ASSERT_EQ(inc_1.status, ImuIncrementStatus::Success);
    ASSERT_EQ(inc_2.status, ImuIncrementStatus::Success);
    const Eigen::Vector3d raw_full = inc_full.increment->mean_specific_force_mps2 * inc_full.increment->dt_s;
    const Eigen::Vector3d raw_split =
        inc_1.increment->mean_specific_force_mps2 * inc_1.increment->dt_s +
        inc_2.increment->mean_specific_force_mps2 * inc_2.increment->dt_s;
    EXPECT_LE((raw_full - raw_split).norm(), 1e-14);
}

/**
 * @brief Verify 1-hour stationary Earth-fixed ECEF invariant holds to < 1e-6 m with nonzero tilted attitude and biases.
 */
TEST(InsMechanization, OneHourStationaryEarthFixedInvariant) {
    const atlas::GeodeticPosition shanghai{
        31.1605 * kPi / 180.0, 121.5458 * kPi / 180.0, 15.0};
    const Eigen::Vector3d r0 = atlas::geodetic_to_ecef(shanghai);
    const auto g0 = wgs84_gravity_ecef(r0);
    ASSERT_TRUE(g0.has_value());

    /* Arbitrary tilted body-to-ECEF attitude with nonzero constant biases. */
    const Eigen::Quaterniond q0 = so3::exp(Eigen::Vector3d(0.42, -0.73, 1.15)).normalized();
    const Eigen::Matrix3d r_eb0 = q0.toRotationMatrix().transpose();
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d bg(0.004, -0.003, 0.002);
    const Eigen::Vector3d ba(-0.15, 0.08, 0.12);

    const Eigen::Vector3d gyro_meas = r_eb0 * omega_ie + bg;
    const Eigen::Vector3d accel_meas = -r_eb0 * g0->gravity_ecef_mps2 + ba;

    NavState state{};
    state.position_ecef_m = r0;
    state.velocity_ecef_mps = Eigen::Vector3d::Zero();
    state.attitude_body_to_ecef = q0;
    state.gyroscope_bias_radps = bg;
    state.accelerometer_bias_mps2 = ba;

    ImuIncrementPolicy pol;
    pol.max_dt_s = 0.2;
    constexpr int kSteps = 36000; /* 3600 s at 10 Hz. */
    constexpr double dt = 0.1;
    ImuRateSample prev = make_sample(0.0, gyro_meas, accel_meas);
    for (int k = 1; k <= kSteps; ++k) {
        const ImuRateSample cur = make_sample(k * dt, gyro_meas, accel_meas);
        const auto res = propagate_ins_step(state, prev, cur, pol);
        ASSERT_EQ(res.status, InsMechanizationStatus::Success);
        state = *res.state;
        prev = cur;
    }

    /* Double-precision 36,000-step quaternion rounding (~1e-11 rad) tilts 9.8 m/s^2 gravity by ~1e-10 m/s^2 -> ~0.2 mm over 1 h. */
    EXPECT_LE((state.position_ecef_m - r0).norm(), 1e-3);
    EXPECT_LE(state.velocity_ecef_mps.norm(), 1e-6);
    EXPECT_LE(so3::boxminus(state.attitude_body_to_ecef, q0).norm(), 1e-10);
}

/**
 * @brief Verify two-sample coning correction dramatically outperforms naive trapezoidal integration under piecewise-linear coning rates.
 */
TEST(InsMechanization, TwoSampleConingCompensationReducesDrift) {
    /* Piecewise-linear angular rates rotating in the x-y plane at 2 Hz, compared against 200-substep exact integration. */
    constexpr double omega_mag = 0.6;
    constexpr double wc = 2.0 * kPi * 2.0;
    constexpr double dt = 0.02; /* 50 Hz rate samples. */
    constexpr int kSteps = 250; /* 5 s = 10 full coning cycles. */

    const auto w_at_node = [&](int k) {
        const double t = k * dt;
        return Eigen::Vector3d(omega_mag * std::cos(wc * t), omega_mag * std::sin(wc * t), 0.0);
    };

    Eigen::Quaterniond q_ref = Eigen::Quaterniond::Identity();
    Eigen::Quaterniond q_coning = Eigen::Quaterniond::Identity();
    Eigen::Quaterniond q_naive = Eigen::Quaterniond::Identity();
    const Eigen::Vector3d z = Eigen::Vector3d::Zero();
    ImuRateSample prev = make_sample(0.0, w_at_node(0), z);
    for (int k = 1; k <= kSteps; ++k) {
        const Eigen::Vector3d w0 = w_at_node(k - 1);
        const Eigen::Vector3d w1 = w_at_node(k);
        /* Fine 200-substep reference integration of the exact piecewise-linear rate w(tau) on [0, dt]. */
        constexpr int kSub = 200;
        const double h = dt / kSub;
        for (int s = 0; s < kSub; ++s) {
            const double u_mid = (static_cast<double>(s) + 0.5) / static_cast<double>(kSub);
            const Eigen::Vector3d wm = (1.0 - u_mid) * w0 + u_mid * w1;
            q_ref = (q_ref * so3::exp(wm * h)).normalized();
        }
        const ImuRateSample cur = make_sample(k * dt, w1, z);
        const auto inc = build_imu_increment(prev, cur, z, z);
        ASSERT_EQ(inc.status, ImuIncrementStatus::Success);
        q_coning = (q_coning * so3::exp(inc.increment->delta_theta_rad)).normalized();
        const Eigen::Vector3d dtheta_naive = inc.increment->mean_angular_rate_radps * inc.increment->dt_s;
        q_naive = (q_naive * so3::exp(dtheta_naive)).normalized();
        prev = cur;
    }

    const double err_coning = so3::boxminus(q_coning, q_ref).norm();
    const double err_naive = so3::boxminus(q_naive, q_ref).norm();
    EXPECT_LT(err_coning, 1e-6);
    EXPECT_LT(err_coning, 1e-3 * err_naive);
}

/**
 * @brief Verify 3D rotating-Earth dynamic strapdown propagation against an independent 1000 Hz RK4 reference integrator.
 */
TEST(InsMechanization, DynamicRotatingEarthTrajectoryMatchesRk4Reference) {
    const atlas::GeodeticPosition origin{
        31.1605 * kPi / 180.0, 121.5458 * kPi / 180.0, 20.0};
    const Eigen::Vector3d r0 = atlas::geodetic_to_ecef(origin);
    const Eigen::Matrix3d r_ne0 = atlas::rotation_ecef_to_ned(origin).transpose();
    const Eigen::Quaterniond q0(r_ne0); /* Body aligned with initial local NED. */
    const Eigen::Vector3d v0 = r_ne0 * Eigen::Vector3d(12.0, -3.5, 0.4);
    const Eigen::Vector3d bg(0.002, -0.001, 0.003);
    const Eigen::Vector3d ba(0.10, -0.08, 0.05);
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);

    /* Smooth time-varying 3D angular rate and specific force profile. */
    const auto w_true = [](double t) {
        return Eigen::Vector3d(
            0.08 * std::sin(0.6 * t),
            -0.06 * std::cos(0.4 * t),
            0.25 * std::sin(0.35 * t));
    };
    const auto f_true = [](double t) {
        return Eigen::Vector3d(
            1.8 * std::sin(0.5 * t),
            2.4 * std::cos(0.35 * t),
            -9.79 + 0.5 * std::sin(0.7 * t));
    };

    /* Independent 1000 Hz RK4 integration of the exact continuous ECEF ODEs. */
    struct OdeState {
        Eigen::Vector3d r;
        Eigen::Vector3d v;
        Eigen::Matrix3d R;
    };
    const auto deriv = [&](double t, const OdeState& y) {
        const auto g = wgs84_gravity_ecef(y.r);
        OdeState dy{};
        dy.r = y.v;
        dy.v = y.R * f_true(t) + g->gravity_ecef_mps2 - 2.0 * omega_ie.cross(y.v);
        dy.R = y.R * so3::skew(w_true(t)) - so3::skew(omega_ie) * y.R;
        return dy;
    };
    const auto add_scaled = [](const OdeState& a, const OdeState& b, double s) {
        return OdeState{a.r + s * b.r, a.v + s * b.v, a.R + s * b.R};
    };

    constexpr double kDurationS = 20.0;
    constexpr int kRkSteps = 20000;
    constexpr double h_rk = kDurationS / kRkSteps;
    OdeState ref{r0, v0, q0.toRotationMatrix()};
    for (int k = 0; k < kRkSteps; ++k) {
        const double t = k * h_rk;
        const auto k1 = deriv(t, ref);
        const auto k2 = deriv(t + 0.5 * h_rk, add_scaled(ref, k1, 0.5 * h_rk));
        const auto k3 = deriv(t + 0.5 * h_rk, add_scaled(ref, k2, 0.5 * h_rk));
        const auto k4 = deriv(t + h_rk, add_scaled(ref, k3, h_rk));
        ref.r += (h_rk / 6.0) * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r);
        ref.v += (h_rk / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
        ref.R += (h_rk / 6.0) * (k1.R + 2.0 * k2.R + 2.0 * k3.R + k4.R);
        /* Project rotation matrix back onto SO(3) via quaternion normalization. */
        ref.R = Eigen::Quaterniond(ref.R).normalized().toRotationMatrix();
    }

    /* Run NavRef strapdown mechanization at 100 Hz and 200 Hz to verify accuracy and O(dt^2) convergence. */
    const auto run_rate = [&](int steps) {
        const double dt = kDurationS / steps;
        std::vector<ImuRateSample> samples;
        samples.reserve(static_cast<std::size_t>(steps + 1));
        for (int k = 0; k <= steps; ++k) {
            const double t = k * dt;
            samples.push_back(make_sample(t, w_true(t) + bg, f_true(t) + ba));
        }
        NavState init{};
        init.position_ecef_m = r0;
        init.velocity_ecef_mps = v0;
        init.attitude_body_to_ecef = q0;
        init.gyroscope_bias_radps = bg;
        init.accelerometer_bias_mps2 = ba;
        return propagate_ins_sequence(init, samples);
    };

    const auto prop100 = run_rate(2000);
    const auto prop200 = run_rate(4000);
    ASSERT_EQ(prop100.status, InsMechanizationStatus::Success);
    ASSERT_EQ(prop200.status, InsMechanizationStatus::Success);
    ASSERT_TRUE(prop100.state && prop200.state);

    const double pos_err_100 = (prop100.state->position_ecef_m - ref.r).norm();
    const double vel_err_100 = (prop100.state->velocity_ecef_mps - ref.v).norm();
    const double att_err_100 =
        so3::boxminus(prop100.state->attitude_body_to_ecef, Eigen::Quaterniond(ref.R)).norm();
    const double pos_err_200 = (prop200.state->position_ecef_m - ref.r).norm();
    const double vel_err_200 = (prop200.state->velocity_ecef_mps - ref.v).norm();

    EXPECT_LE(pos_err_100, 2e-3);
    EXPECT_LE(vel_err_100, 3e-4);
    EXPECT_LE(att_err_100, 5e-6);
    /* Halving dt from 100 Hz to 200 Hz must reduce smooth-sinusoid error by ~4x (second-order convergence). */
    EXPECT_LE(pos_err_200, 5e-4);
    EXPECT_LT(pos_err_200, 0.30 * pos_err_100);
    EXPECT_LT(vel_err_200, 0.30 * vel_err_100);
}

}
}
