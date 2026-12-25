#include "navref/fusion/loosely_coupled_eskf.hpp"

#include "navref/ins/gravity.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/numerical.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <vector>

namespace navref::fusion {
namespace {

constexpr std::int64_t kNsPerSec = 1000000000LL;

/**
 * @brief Build a valid calibrated IMU rate sample at a GPST timestamp in nanoseconds.
 * @param t_ns GPST timestamp in nanoseconds.
 * @param gyro Raw angular rate in body frame (rad/s).
 * @param accel Raw specific force in body frame (m/s^2).
 * @param sync Clock synchronization status.
 * @return Populated ImuRateSample.
 */
ins::ImuRateSample make_imu_sample(
    std::int64_t t_ns,
    const Eigen::Vector3d& gyro,
    const Eigen::Vector3d& accel,
    ClockSyncStatus sync = ClockSyncStatus::PhysicalOffsetCalibrated) {
    ins::ImuRateSample s{};
    s.physical_time = GnssTime::from_gpst_ns(t_ns);
    s.sync_status = sync;
    s.gyro_radps = gyro;
    s.accel_mps2 = accel;
    s.clock_segment_id = 1u;
    s.valid = true;
    return s;
}

/**
 * @brief Build a canonical mid-latitude nominal ECEF NavState for Jacobian and filter tests.
 * @return Non-trivial NavState with non-zero velocity, tilted attitude and biases.
 */
NavState make_reference_state() {
    const atlas::GeodeticPosition origin{0.55, 2.05, 85.0};
    const Eigen::Matrix3d R_e_n = atlas::rotation_ecef_to_ned(origin);
    const Eigen::Matrix3d R_b_n =
        (Eigen::AngleAxisd(1.15, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(-0.08, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(0.14, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();

    NavState state{};
    state.position_ecef_m = atlas::geodetic_to_ecef(origin);
    state.velocity_ecef_mps = R_e_n.transpose() * Eigen::Vector3d(12.5, -4.2, 0.35);
    state.attitude_body_to_ecef = Eigen::Quaterniond(R_e_n.transpose() * R_b_n).normalized();
    state.gyroscope_bias_radps = Eigen::Vector3d(0.004, -0.003, 0.002);
    state.accelerometer_bias_mps2 = Eigen::Vector3d(-0.08, 0.11, -0.05);
    return state;
}

/**
 * @brief Compute exact central finite-difference Jacobian with respect to a 3D Euclidean parameter.
 * @param fn Vector function of a 3D parameter.
 * @param x Nominal 3D parameter.
 * @param eps Positive finite-difference step.
 * @return m x 3 finite-difference Jacobian matrix.
 */
Eigen::MatrixXd fd_vec3(
    const std::function<Eigen::VectorXd(const Eigen::Vector3d&)>& fn,
    const Eigen::Vector3d& x,
    double eps) {
    const Eigen::VectorXd y0 = fn(x);
    Eigen::MatrixXd J(y0.size(), 3);
    for (int i = 0; i < 3; ++i) {
        Eigen::Vector3d e = Eigen::Vector3d::Zero();
        e(i) = eps;
        J.col(i) = (fn(x + e) - fn(x - e)) / (2.0 * eps);
    }
    return J;
}

struct SyntheticTruthStep {
    std::int64_t t_ns{0};
    NavState state{};
    Eigen::Vector3d true_omega_b{Eigen::Vector3d::Zero()};
    Eigen::Vector3d true_f_b{Eigen::Vector3d::Zero()};
};

/**
 * @brief Generate a dynamically excited 3D ECEF driving trajectory via exact rotating-Earth kinematics.
 * @param duration_s Total trajectory duration in seconds.
 * @param dt_s IMU sample interval in seconds (e.g. 0.01 s for 100 Hz).
 * @param origin Initial geodetic origin.
 * @param b_g_true Constant true gyro bias in body frame (rad/s).
 * @param b_a_true Constant true accel bias in body frame (m/s^2).
 * @return Chronological ground-truth states and noise-free inertial rates.
 */
std::vector<SyntheticTruthStep> generate_driving_trajectory(
    double duration_s,
    double dt_s,
    const atlas::GeodeticPosition& origin,
    const Eigen::Vector3d& b_g_true,
    const Eigen::Vector3d& b_a_true) {
    const std::size_t steps = static_cast<std::size_t>(std::llround(duration_s / dt_s));
    const Eigen::Matrix3d R_e_n0 = atlas::rotation_ecef_to_ned(origin);
    const Eigen::Matrix3d R_b_n0 =
        (Eigen::AngleAxisd(-1.45, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.03, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(-0.04, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();

    NavState state{};
    state.position_ecef_m = atlas::geodetic_to_ecef(origin);
    state.velocity_ecef_mps.setZero();
    state.attitude_body_to_ecef = Eigen::Quaterniond(R_e_n0.transpose() * R_b_n0).normalized();
    state.gyroscope_bias_radps = b_g_true;
    state.accelerometer_bias_mps2 = b_a_true;

    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const auto compute_rates = [&](double t_s, const NavState& st) {
        const Eigen::Matrix3d R_b_e = st.attitude_body_to_ecef.toRotationMatrix();
        const auto g = ins::wgs84_gravity_ecef(st.position_ecef_m);
        const Eigen::Vector3d omega_ie_b = R_b_e.transpose() * omega_ie;

        /* Vehicle maneuver profile:
         * [0, 5): stationary; [5, 13): accelerate; [13, 35): S-turn cruise;
         * [35, 43): decelerate to stop; [43, 50]: stationary. */
        Eigen::Vector3d omega_eb_b = Eigen::Vector3d::Zero();
        Eigen::Vector3d a_kin_b = Eigen::Vector3d::Zero();
        if (t_s >= 5.0 && t_s < 13.0) {
            const double u = (t_s - 5.0) / 8.0;
            a_kin_b.x() = 1.6 * std::sin(kPi * u);
            omega_eb_b.z() = 0.08 * std::sin(kPi * u);
        } else if (t_s >= 13.0 && t_s < 35.0) {
            const double tau = t_s - 13.0;
            omega_eb_b.z() = 0.28 * std::sin(2.0 * kPi * tau / 11.0);
            omega_eb_b.x() = 0.16 * std::cos(2.0 * kPi * tau / 7.0);
            omega_eb_b.y() = 0.14 * std::sin(2.0 * kPi * tau / 9.0);
            a_kin_b.x() = 0.4 * std::cos(2.0 * kPi * tau / 11.0);
            a_kin_b.y() = 0.9 * std::sin(2.0 * kPi * tau / 11.0);
        } else if (t_s >= 35.0 && t_s < 43.0) {
            /* Exponentially brake all three velocity components to an exact stop before t = 43 s. */
            const Eigen::Vector3d v_b = R_b_e.transpose() * st.velocity_ecef_mps;
            a_kin_b = -1.5 * v_b;
        } else if (t_s >= 43.0) {
            const Eigen::Vector3d v_b = R_b_e.transpose() * st.velocity_ecef_mps;
            a_kin_b = -5.0 * v_b;
        }

        const Eigen::Vector3d omega_b = omega_ie_b + omega_eb_b;
        const Eigen::Vector3d coriolis_e = 2.0 * omega_ie.cross(st.velocity_ecef_mps);
        const Eigen::Vector3d a_e = R_b_e * a_kin_b;
        const Eigen::Vector3d f_b = R_b_e.transpose() * (a_e - g->gravity_ecef_mps2 + coriolis_e);
        return std::make_pair(omega_b, f_b);
    };

    std::vector<SyntheticTruthStep> truth;
    truth.reserve(steps + 1u);
    const std::int64_t t0_ns = 1400000000LL * kNsPerSec;

    for (std::size_t k = 0; k <= steps; ++k) {
        const double t_s = static_cast<double>(k) * dt_s;
        const auto [w0, f0] = compute_rates(t_s, state);
        truth.push_back(SyntheticTruthStep{
            t0_ns + static_cast<std::int64_t>(std::llround(t_s * 1e9)),
            state,
            w0,
            f0});

        if (k == steps) {
            break;
        }
        /* Exact midpoint propagation using NavRef's own WGS-84 strapdown integrator. */
        const auto s0 = make_imu_sample(
            truth.back().t_ns, w0 + b_g_true, f0 + b_a_true);
        const auto s1_approx = make_imu_sample(
            t0_ns + static_cast<std::int64_t>(std::llround((t_s + dt_s) * 1e9)),
            w0 + b_g_true, f0 + b_a_true);
        const auto pred = ins::propagate_ins_step(state, s0, s1_approx);
        const auto [w1, f1] = compute_rates(t_s + dt_s, *pred.state);
        const auto s1 = make_imu_sample(
            t0_ns + static_cast<std::int64_t>(std::llround((t_s + dt_s) * 1e9)),
            w1 + b_g_true, f1 + b_a_true);
        const auto step = ins::propagate_ins_step(state, s0, s1);
        state = *step.state;
    }
    return truth;
}

TEST(LooselyCoupledEskfTest, PolicyValidationAndRobustWeights) {
    LooselyCoupledEskfPolicy policy{};
    EXPECT_TRUE(valid_loosely_coupled_eskf_policy(policy));

    LooselyCoupledEskfPolicy bad = policy;
    bad.lever_arm_rw_m_per_sqrt_s = -0.1;
    EXPECT_FALSE(valid_loosely_coupled_eskf_policy(bad));

    bad = policy;
    bad.position_robust.student_t_dof = 0.0;
    bad.position_robust.kernel = EskfRobustKernel::StudentT;
    EXPECT_FALSE(valid_loosely_coupled_eskf_policy(bad));

    bad = policy;
    bad.tdcp_sigma_floor_m = -1e-3;
    EXPECT_FALSE(valid_loosely_coupled_eskf_policy(bad));

    EskfRobustPolicy huber{EskfRobustKernel::Huber, 4.0, 3.0, 1e-4, std::nullopt};
    EXPECT_DOUBLE_EQ(compute_eskf_robust_weight(0.0, huber), 1.0);
    EXPECT_DOUBLE_EQ(compute_eskf_robust_weight(9.0, huber), 1.0);
    EXPECT_NEAR(compute_eskf_robust_weight(9.0 + 1e-9, huber), 1.0, 1e-9);
    EXPECT_NEAR(compute_eskf_robust_weight(36.0, huber), 0.5, 1e-12);

    EskfRobustPolicy student_t{EskfRobustKernel::StudentT, 4.0, 3.0, 1e-4, std::nullopt};
    EXPECT_DOUBLE_EQ(compute_eskf_robust_weight(0.0, student_t), 1.0);
    EXPECT_NEAR(compute_eskf_robust_weight(4.0, student_t), 0.5, 1e-12);
    EXPECT_NEAR(compute_eskf_robust_weight(1e8, student_t), 1e-4, 1e-12);
}

TEST(LooselyCoupledEskfTest, AnalyticMeasurementJacobiansMatchNumericalFiniteDifferences) {
    const NavState state = make_reference_state();
    const Eigen::Vector3d lever_b(0.35, -0.22, -0.48);
    const Eigen::Vector3d raw_gyro(0.18, -0.09, 0.31);
    const GnssTime t0 = GnssTime::from_gpst_ns(100 * kNsPerSec);
    const GnssTime t1 = GnssTime::from_gpst_ns(101 * kNsPerSec);

    InsErrorState step;
    step << 1e-2, 1e-2, 1e-2,
            1e-5, 1e-5, 1e-5,
            1e-6, 1e-6, 1e-6,
            1e-6, 1e-6, 1e-6,
            1e-6, 1e-6, 1e-6;

    /* 1. GNSS Position measurement Jacobian (15D + 3D lever arm).
     * Subtract the constant nominal ECEF origin to avoid ~6.4e6 m ULP cancellation in FD. */
    const GnssPositionMeasurement pos_meas{
        t1, state.position_ecef_m + Eigen::Vector3d(1.0, -2.0, 0.5),
        Eigen::Matrix3d::Identity() * 2.0};
    const auto pos_model = build_gnss_position_model(state, lever_b, true, 18, pos_meas);
    ASSERT_TRUE(pos_model.has_value());
    const Eigen::Vector3d r0_const = state.position_ecef_m;
    const Eigen::MatrixXd H_pos_num = numerical_jacobian(
        [&](const NavState& s) -> Eigen::VectorXd {
            return (s.position_ecef_m - r0_const) +
                   s.attitude_body_to_ecef.toRotationMatrix() * lever_b;
        },
        state, step);
    const Eigen::MatrixXd H_pos_l_num = fd_vec3(
        [&](const Eigen::Vector3d& l) -> Eigen::VectorXd {
            return state.attitude_body_to_ecef.toRotationMatrix() * l;
        },
        lever_b, 1e-6);
    EXPECT_LT((pos_model->H.leftCols<15>() - H_pos_num).cwiseAbs().maxCoeff(), 1e-6);
    EXPECT_LT((pos_model->H.block<3, 3>(0, 15) - H_pos_l_num).cwiseAbs().maxCoeff(), 1e-9);

    /* 2. GNSS Velocity measurement Jacobian (15D + 3D lever arm). */
    const GnssVelocityMeasurement vel_meas{
        t1, state.velocity_ecef_mps + Eigen::Vector3d(-0.1, 0.2, -0.05),
        Eigen::Matrix3d::Identity() * 0.04, raw_gyro};
    const auto vel_model = build_gnss_velocity_model(state, lever_b, raw_gyro, true, 18, vel_meas);
    ASSERT_TRUE(vel_model.has_value());
    const Eigen::Matrix3d Omega = so3::skew(Eigen::Vector3d(0.0, 0.0, kWgs84EarthRotationRadps));
    const Eigen::MatrixXd H_vel_num = numerical_jacobian(
        [&](const NavState& s) -> Eigen::VectorXd {
            const Eigen::Matrix3d R = s.attitude_body_to_ecef.toRotationMatrix();
            const Eigen::Vector3d w = raw_gyro - s.gyroscope_bias_radps;
            return s.velocity_ecef_mps + R * w.cross(lever_b) - Omega * R * lever_b;
        },
        state, step);
    const Eigen::MatrixXd H_vel_l_num = fd_vec3(
        [&](const Eigen::Vector3d& l) -> Eigen::VectorXd {
            const Eigen::Matrix3d R = state.attitude_body_to_ecef.toRotationMatrix();
            const Eigen::Vector3d w = raw_gyro - state.gyroscope_bias_radps;
            return state.velocity_ecef_mps + R * w.cross(l) - Omega * R * l;
        },
        lever_b, 1e-6);
    EXPECT_LT((vel_model->H.leftCols<15>() - H_vel_num).cwiseAbs().maxCoeff(), 1e-7);
    EXPECT_LT((vel_model->H.block<3, 3>(0, 15) - H_vel_l_num).cwiseAbs().maxCoeff(), 1e-9);

    /* 3. Stochastic-cloning TDCP displacement Jacobian (24D: 15D + 3D lever + 6D clone). */
    const TdcpClonedPose clone{
        t0,
        state.position_ecef_m - Eigen::Vector3d(5.2, -3.1, 1.4),
        so3::boxplus(state.attitude_body_to_ecef, Eigen::Vector3d(-0.05, 0.07, -0.22))};
    const TdcpDisplacementMeasurement tdcp_meas{
        t0, t1, Eigen::Vector3d(5.0, -3.0, 1.3), Eigen::Matrix3d::Identity() * 1e-4};
    const auto tdcp_model =
        build_tdcp_displacement_model(state, clone, lever_b, true, 18, 24, tdcp_meas);
    ASSERT_TRUE(tdcp_model.has_value());
    const Eigen::MatrixXd H_tdcp_15 = numerical_jacobian(
        [&](const NavState& s) -> Eigen::VectorXd {
            return (s.position_ecef_m - clone.position_ecef_m) +
                   (s.attitude_body_to_ecef.toRotationMatrix() -
                    clone.attitude_body_to_ecef.toRotationMatrix()) * lever_b;
        },
        state, step);
    const Eigen::MatrixXd H_tdcp_l = fd_vec3(
        [&](const Eigen::Vector3d& l) -> Eigen::VectorXd {
            return (state.position_ecef_m - clone.position_ecef_m) +
                   (state.attitude_body_to_ecef.toRotationMatrix() -
                    clone.attitude_body_to_ecef.toRotationMatrix()) * l;
        },
        lever_b, 1e-6);
    const Eigen::MatrixXd H_tdcp_r0 = fd_vec3(
        [&](const Eigen::Vector3d& r0) -> Eigen::VectorXd {
            return (state.position_ecef_m - r0) +
                   (state.attitude_body_to_ecef.toRotationMatrix() -
                    clone.attitude_body_to_ecef.toRotationMatrix()) * lever_b;
        },
        clone.position_ecef_m, 1e-4);
    const Eigen::MatrixXd H_tdcp_q0 = fd_vec3(
        [&](const Eigen::Vector3d& dth0) -> Eigen::VectorXd {
            const Eigen::Matrix3d R0 =
                so3::boxplus(clone.attitude_body_to_ecef, dth0).toRotationMatrix();
            return (state.position_ecef_m - clone.position_ecef_m) +
                   (state.attitude_body_to_ecef.toRotationMatrix() - R0) * lever_b;
        },
        Eigen::Vector3d::Zero(), 1e-6);
    EXPECT_LT((tdcp_model->H.leftCols<15>() - H_tdcp_15).cwiseAbs().maxCoeff(), 5e-6);
    EXPECT_LT((tdcp_model->H.block<3, 3>(0, 15) - H_tdcp_l).cwiseAbs().maxCoeff(), 1e-9);
    EXPECT_LT((tdcp_model->H.block<3, 3>(0, 18) - H_tdcp_r0).cwiseAbs().maxCoeff(), 5e-6);
    EXPECT_LT((tdcp_model->H.block<3, 3>(0, 21) - H_tdcp_q0).cwiseAbs().maxCoeff(), 1e-9);

    /* 4. ZUPT and ZARU Jacobians. */
    const auto zupt_model = build_zupt_model(state, 15, ZuptMeasurement{t1, 0.02});
    ASSERT_TRUE(zupt_model.has_value());
    const Eigen::MatrixXd H_zupt_num = numerical_jacobian(
        [](const NavState& s) -> Eigen::VectorXd { return s.velocity_ecef_mps; },
        state, step);
    EXPECT_LT((zupt_model->H - H_zupt_num).cwiseAbs().maxCoeff(), 1e-10);

    const auto zaru_model = build_zaru_model(state, 15, ZaruMeasurement{t1, raw_gyro, 0.005});
    ASSERT_TRUE(zaru_model.has_value());
    const Eigen::MatrixXd H_zaru_num = numerical_jacobian(
        [](const NavState& s) -> Eigen::VectorXd {
            const Eigen::Vector3d w_ie(0.0, 0.0, kWgs84EarthRotationRadps);
            return s.attitude_body_to_ecef.toRotationMatrix().transpose() * w_ie +
                   s.gyroscope_bias_radps;
        },
        state, step);
    EXPECT_LT((zaru_model->H - H_zaru_num).cwiseAbs().maxCoeff(), 1e-9);

    /* 5. Opt-in NHC Jacobian with non-trivial body-to-vehicle rotation and vehicle lever arm. */
    const Eigen::Quaterniond q_b_v(
        Eigen::AngleAxisd(-1.51, Eigen::Vector3d::UnitZ()) *
        Eigen::AngleAxisd(0.06, Eigen::Vector3d::UnitY()) *
        Eigen::AngleAxisd(-0.04, Eigen::Vector3d::UnitX()));
    const Eigen::Vector3d l_veh(0.45, -0.18, 0.30);
    const NhcMeasurement nhc_meas{t1, q_b_v.normalized(), l_veh, raw_gyro, 0.15, 0.15};
    const auto nhc_model = build_nhc_model(state, raw_gyro, 15, nhc_meas);
    ASSERT_TRUE(nhc_model.has_value());
    const Eigen::MatrixXd H_nhc_num = numerical_jacobian(
        [&](const NavState& s) -> Eigen::VectorXd {
            const Eigen::Matrix3d R_b_e = s.attitude_body_to_ecef.toRotationMatrix();
            const Eigen::Vector3d w = raw_gyro - s.gyroscope_bias_radps;
            const Eigen::Vector3d v_ref_e =
                s.velocity_ecef_mps + R_b_e * w.cross(l_veh) - Omega * R_b_e * l_veh;
            const Eigen::Vector3d v_ref_v =
                q_b_v.normalized().toRotationMatrix() * R_b_e.transpose() * v_ref_e;
            return v_ref_v.tail<2>();
        },
        state, step);
    EXPECT_LT((nhc_model->H - H_nhc_num).cwiseAbs().maxCoeff(), 1e-7);
}

TEST(LooselyCoupledEskfTest, CoarseLevelingStaticDetectionAndKinematicYawAlignment) {
    const atlas::GeodeticPosition origin{0.545, 2.095, 42.0};
    const Eigen::Vector3d r_e = atlas::geodetic_to_ecef(origin);
    const auto g = ins::wgs84_gravity_ecef(r_e);
    ASSERT_TRUE(g.has_value());

    const Eigen::Matrix3d R_e_n = atlas::rotation_ecef_to_ned(origin);
    /* Arbitrary rotated mounting matching F9K road-test conditions (~274 deg yaw, tilted). */
    const Eigen::Matrix3d R_b_n_true =
        (Eigen::AngleAxisd(-1.503, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.038, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(0.010, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();
    const Eigen::Matrix3d R_b_e_true = R_e_n.transpose() * R_b_n_true;

    const Eigen::Vector3d b_g_true(0.006, -0.004, 0.003);
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d f_stat = -R_b_e_true.transpose() * g->gravity_ecef_mps2;
    const Eigen::Vector3d w_stat = R_b_e_true.transpose() * omega_ie + b_g_true;

    /* 1. Static detector approves stationary window and rejects moving window. */
    std::vector<ins::ImuRateSample> static_window;
    for (int i = 0; i < 60; ++i) {
        static_window.push_back(make_imu_sample(i * 10000000LL, w_stat, f_stat));
    }
    const auto static_ok = detect_static_window(static_window, r_e, 0.05);
    EXPECT_TRUE(static_ok.is_static);
    EXPECT_LT(static_ok.gravity_residual_mps2, 1e-12);

    const auto moving_reject = detect_static_window(static_window, r_e, 2.5);
    EXPECT_FALSE(moving_reject.is_static);

    /* 2. Coarse leveling recovers exact gravity alignment and gyro bias. */
    const auto aligned = align_coarse_leveling(r_e, Eigen::Vector3d::Zero(), f_stat, w_stat, -1.503);
    ASSERT_TRUE(aligned.has_value());
    const Eigen::Matrix3d R_aligned = aligned->state.attitude_body_to_ecef.toRotationMatrix();
    const Eigen::Vector3d g_dir_pred = R_aligned * (-f_stat.normalized());
    const Eigen::Vector3d g_dir_true = g->gravity_ecef_mps2.normalized();
    EXPECT_LT((g_dir_pred - g_dir_true).norm(), 1e-14);
    /* Plumb-line vs ellipsoidal normal deflection (~1e-3 rad) projects Earth rate by ~7e-12 rad/s. */
    EXPECT_LT((aligned->state.gyroscope_bias_radps - b_g_true).norm(), 1e-11);

    /* 3. Course-over-ground yaw from ECEF velocity. */
    const Eigen::Vector3d v_ned_east_north(4.0, 4.0, 0.0);
    const Eigen::Vector3d v_ecef = R_e_n.transpose() * v_ned_east_north;
    const auto cog = compute_course_over_ground_yaw_rad(r_e, v_ecef, 3.0);
    ASSERT_TRUE(cog.has_value());
    EXPECT_NEAR(*cog, 0.25 * kPi, 1e-12);
    EXPECT_FALSE(compute_course_over_ground_yaw_rad(r_e, 0.2 * v_ecef, 3.0).has_value());

    /* 4. Mounting-agnostic 2D Kabsch kinematic yaw alignment recovers -86.1 deg (~273.9 deg). */
    const double true_yaw = -1.503;
    const Eigen::Matrix3d R_z_true =
        Eigen::AngleAxisd(true_yaw, Eigen::Vector3d::UnitZ()).toRotationMatrix();
    std::vector<KinematicMotionPair> pairs;
    const std::vector<Eigen::Vector3d> dv_lev_list = {
        {1.8, 0.1, 0.0}, {1.2, -0.9, 0.0}, {-0.5, 1.5, 0.0}, {-1.4, -0.6, 0.0}, {0.1, 0.05, 0.0}};
    for (const auto& dv_lev : dv_lev_list) {
        pairs.push_back(KinematicMotionPair{dv_lev, R_z_true * dv_lev});
    }
    const auto yaw_res = align_kinematic_yaw_from_acceleration(pairs, 0.3);
    ASSERT_TRUE(yaw_res.has_value());
    EXPECT_EQ(yaw_res->pairs_used, 4u);
    EXPECT_NEAR(yaw_res->yaw_rad, true_yaw, 1e-12);
    EXPECT_NEAR(yaw_res->coherence, 1.0, 1e-12);
}

TEST(LooselyCoupledEskfTest, RejectsUncalibratedImuAndRollsBackOnMidIntervalGap) {
    LooselyCoupledEskfPolicy policy{};
    policy.imu_policy.require_calibrated_time = true;
    policy.imu_policy.max_dt_s = 0.05;

    LooselyCoupledEskf eskf(policy);
    const NavState state = make_reference_state();
    const GnssTime t0 = GnssTime::from_gpst_ns(1000 * kNsPerSec);
    ASSERT_TRUE(eskf.initialize(t0, state, EskfInitialUncertainty{}));

    /* Uncalibrated IMU sample must be rejected strictly. */
    const auto s0_bad = make_imu_sample(
        t0.gpst_ns(), Eigen::Vector3d::Zero(), Eigen::Vector3d(0.0, 0.0, -9.8),
        ClockSyncStatus::RelativeRateTracked);
    const auto s1_ok = make_imu_sample(
        t0.gpst_ns() + 10000000LL, Eigen::Vector3d::Zero(), Eigen::Vector3d(0.0, 0.0, -9.8));
    const auto res_uncal = eskf.propagate_step(s0_bad, s1_ok);
    EXPECT_EQ(res_uncal.status, EskfPropagationStatus::ImuDataFailure);
    EXPECT_EQ(res_uncal.imu_status, ins::ImuIncrementStatus::UncalibratedTime);
    EXPECT_EQ(eskf.current_time(), t0);

    /* Mid-interval excessive gap in propagate_to must roll back atomically to t0. */
    std::vector<ins::ImuRateSample> gapped_samples;
    gapped_samples.push_back(make_imu_sample(t0.gpst_ns(), Eigen::Vector3d::Zero(), Eigen::Vector3d(0.0, 0.0, -9.8)));
    gapped_samples.push_back(make_imu_sample(t0.gpst_ns() + 10000000LL, Eigen::Vector3d::Zero(), Eigen::Vector3d(0.0, 0.0, -9.8)));
    /* 100 ms gap exceeds max_dt_s = 50 ms. */
    gapped_samples.push_back(make_imu_sample(t0.gpst_ns() + 110000000LL, Eigen::Vector3d::Zero(), Eigen::Vector3d(0.0, 0.0, -9.8)));

    const Eigen::MatrixXd cov_before = eskf.covariance();
    const auto res_gap = eskf.propagate_to(GnssTime::from_gpst_ns(t0.gpst_ns() + 110000000LL), gapped_samples);
    EXPECT_EQ(res_gap.status, EskfPropagationStatus::ImuDataFailure);
    EXPECT_EQ(res_gap.imu_status, ins::ImuIncrementStatus::ExcessiveTimeGap);
    EXPECT_EQ(eskf.current_time(), t0);
    EXPECT_EQ(eskf.state().position_ecef_m, state.position_ecef_m);
    EXPECT_LT((eskf.covariance() - cov_before).cwiseAbs().maxCoeff(), 1e-15);

    /* Boundary interpolation failure at target_time inside a gapped tail interval preserves exact status. */
    const auto res_tail_gap =
        eskf.propagate_to(GnssTime::from_gpst_ns(t0.gpst_ns() + 60000000LL), gapped_samples);
    EXPECT_EQ(res_tail_gap.status, EskfPropagationStatus::ImuDataFailure);
    EXPECT_EQ(res_tail_gap.imu_status, ins::ImuIncrementStatus::ExcessiveTimeGap);
    EXPECT_EQ(eskf.current_time(), t0);
}

TEST(LooselyCoupledEskfTest, ClosedLoop3DDrivingTrajectoryNeesNisPsdAndLeverArmConvergence) {
    const atlas::GeodeticPosition origin{0.55, 2.09, 50.0};
    const Eigen::Vector3d b_g_true(0.0025, -0.0018, 0.0031);
    const Eigen::Vector3d b_a_true(-0.07, 0.09, -0.06);
    const Eigen::Vector3d lever_true(0.35, -0.20, -0.45);
    constexpr double kDt = 0.01;
    const auto truth = generate_driving_trajectory(50.0, kDt, origin, b_g_true, b_a_true);

    /* Portable deterministic Box-Muller normal generator independent of libstdc++/libc++. */
    std::mt19937_64 rng(20261221u);
    const auto uniform_01 = [&]() -> double {
        constexpr double kScale = 1.0 / 9007199254740992.0;
        return (static_cast<double>(rng() >> 11u) + 0.5) * kScale;
    };
    const auto rand_normal = [&]() -> double {
        const double u1 = uniform_01();
        const double u2 = uniform_01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * kPi * u2);
    };
    const auto rand_vec3 = [&](double sigma) -> Eigen::Vector3d {
        const double x = rand_normal();
        const double y = rand_normal();
        const double z = rand_normal();
        return Eigen::Vector3d(x * sigma, y * sigma, z * sigma);
    };

    /* Realistic IMU noise densities matching filter policy. */
    LooselyCoupledEskfPolicy policy{};
    policy.noise_policy.accel_noise_mps2_per_sqrt_hz = 0.02;
    policy.noise_policy.gyro_noise_radps_per_sqrt_hz = 0.002;
    policy.noise_policy.gyro_bias_rw_radps_per_sqrt_s = 1e-5;
    policy.noise_policy.accel_bias_rw_mps2_per_sqrt_s = 5e-4;
    policy.estimate_lever_arm = true;
    /* Pure Gaussian updates (no robust inflation) to validate exact chi-squared NEES/NIS. */
    policy.position_robust.kernel = EskfRobustKernel::None;
    policy.velocity_robust.kernel = EskfRobustKernel::None;
    policy.tdcp_robust.kernel = EskfRobustKernel::None;
    policy.zupt_robust.kernel = EskfRobustKernel::None;
    policy.zaru_robust.kernel = EskfRobustKernel::None;

    const double sigma_gyro_sample =
        policy.noise_policy.gyro_noise_radps_per_sqrt_hz / std::sqrt(kDt);
    const double sigma_accel_sample =
        policy.noise_policy.accel_noise_mps2_per_sqrt_hz / std::sqrt(kDt);

    std::vector<ins::ImuRateSample> imu_samples;
    imu_samples.reserve(truth.size());
    for (const auto& step : truth) {
        imu_samples.push_back(make_imu_sample(
            step.t_ns,
            step.true_omega_b + b_g_true + rand_vec3(sigma_gyro_sample),
            step.true_f_b + b_a_true + rand_vec3(sigma_accel_sample)));
    }

    /* Perturb initial nominal state consistent with initial prior sigmas. */
    EskfInitialUncertainty init_unc{};
    init_unc.position_sigma_m = 1.5;
    init_unc.velocity_sigma_mps = 0.2;
    init_unc.tilt_sigma_rad = 0.04;
    init_unc.yaw_sigma_rad = 0.15;
    init_unc.gyro_bias_sigma_radps = 0.005;
    init_unc.accel_bias_sigma_mps2 = 0.15;
    init_unc.lever_arm_body_m = lever_true + Eigen::Vector3d(-0.15, 0.12, 0.18);
    init_unc.lever_arm_sigma_m = 0.30;

    NavState init_state = truth.front().state;
    init_state.position_ecef_m += Eigen::Vector3d(1.1, -0.8, 0.9);
    init_state.velocity_ecef_mps += Eigen::Vector3d(-0.08, 0.06, -0.05);
    init_state.attitude_body_to_ecef =
        so3::boxplus(init_state.attitude_body_to_ecef, Eigen::Vector3d(0.025, -0.02, 0.11));
    init_state.gyroscope_bias_radps = Eigen::Vector3d::Zero();
    init_state.accelerometer_bias_mps2 = Eigen::Vector3d::Zero();

    LooselyCoupledEskf eskf(policy);
    ASSERT_TRUE(eskf.initialize(GnssTime::from_gpst_ns(truth.front().t_ns), init_state, init_unc));
    ASSERT_TRUE(eskf.clone_tdcp_anchor());

    constexpr double kPosSigmaM = 0.80;
    constexpr double kVelSigmaMps = 0.06;
    constexpr double kTdcpSigmaM = 0.015;
    const Eigen::Matrix3d Omega = so3::skew(Eigen::Vector3d(0.0, 0.0, kWgs84EarthRotationRadps));

    double nis_pos_sum = 0.0;
    double nis_vel_sum = 0.0;
    double nis_tdcp_sum = 0.0;
    double nees_15_sum = 0.0;
    std::size_t gnss_epochs = 0u;
    std::size_t nees_epochs = 0u;

    for (std::size_t sec = 1; sec <= 50; ++sec) {
        const std::size_t idx0 = (sec - 1u) * 100u;
        const std::size_t idx1 = sec * 100u;
        const auto& tr0 = truth[idx0];
        const auto& tr1 = truth[idx1];

        const InsErrorCovariance P15_before = eskf.ins_covariance();
        const auto prop = eskf.propagate_to(GnssTime::from_gpst_ns(tr1.t_ns), imu_samples);
        ASSERT_EQ(prop.status, EskfPropagationStatus::Success);
        EXPECT_EQ(prop.steps_propagated, 100u);

        /* Verify composite 15x15 transition and process noise match exact step-by-step covariance. */
        const InsErrorCovariance P15_expected =
            0.5 * ((prop.phi_15 * P15_before * prop.phi_15.transpose() + prop.q_d_15) +
                   (prop.phi_15 * P15_before * prop.phi_15.transpose() + prop.q_d_15).transpose());
        EXPECT_LT((eskf.ins_covariance() - P15_expected).cwiseAbs().maxCoeff(), 1e-10);

        const auto diag_prop = eskf.check_covariance();
        ASSERT_TRUE(diag_prop.has_value());
        EXPECT_TRUE(diag_prop->symmetric);
        EXPECT_TRUE(diag_prop->positive_semidefinite);

        /* 1. TDCP displacement update over [t0, t1]. */
        const Eigen::Matrix3d R0_true = tr0.state.attitude_body_to_ecef.toRotationMatrix();
        const Eigen::Matrix3d R1_true = tr1.state.attitude_body_to_ecef.toRotationMatrix();
        const Eigen::Vector3d r_a0 = tr0.state.position_ecef_m + R0_true * lever_true;
        const Eigen::Vector3d r_a1 = tr1.state.position_ecef_m + R1_true * lever_true;
        const TdcpDisplacementMeasurement tdcp_meas{
            GnssTime::from_gpst_ns(tr0.t_ns),
            GnssTime::from_gpst_ns(tr1.t_ns),
            (r_a1 - r_a0) + rand_vec3(kTdcpSigmaM),
            (kTdcpSigmaM * kTdcpSigmaM) * Eigen::Matrix3d::Identity()};
        const auto tdcp_upd = eskf.update_tdcp_displacement(tdcp_meas, true);
        ASSERT_EQ(tdcp_upd.status, EskfUpdateStatus::Success);
        nis_tdcp_sum += tdcp_upd.nis;

        /* 2. GNSS Doppler velocity update at t1. */
        const Eigen::Vector3d v_a1 =
            tr1.state.velocity_ecef_mps + R1_true * tr1.true_omega_b.cross(lever_true) -
            Omega * R1_true * lever_true;
        const GnssVelocityMeasurement vel_meas{
            GnssTime::from_gpst_ns(tr1.t_ns),
            v_a1 + rand_vec3(kVelSigmaMps),
            (kVelSigmaMps * kVelSigmaMps) * Eigen::Matrix3d::Identity(),
            imu_samples[idx1].gyro_radps};
        const auto vel_upd = eskf.update_gnss_velocity(vel_meas);
        ASSERT_EQ(vel_upd.status, EskfUpdateStatus::Success);
        nis_vel_sum += vel_upd.nis;

        /* 3. GNSS SPP position update at t1. */
        const GnssPositionMeasurement pos_meas{
            GnssTime::from_gpst_ns(tr1.t_ns),
            r_a1 + rand_vec3(kPosSigmaM),
            (kPosSigmaM * kPosSigmaM) * Eigen::Matrix3d::Identity()};
        const auto pos_upd = eskf.update_gnss_position(pos_meas);
        ASSERT_EQ(pos_upd.status, EskfUpdateStatus::Success);
        nis_pos_sum += pos_upd.nis;
        ++gnss_epochs;

        /* 4. Apply ZUPT + ZARU during stationary stop intervals. */
        if (sec <= 4 || sec >= 44) {
            const auto zupt_upd = eskf.update_zupt(
                ZuptMeasurement{GnssTime::from_gpst_ns(tr1.t_ns), 0.02});
            ASSERT_EQ(zupt_upd.status, EskfUpdateStatus::Success);
            const auto zaru_upd = eskf.update_zaru(
                ZaruMeasurement{
                    GnssTime::from_gpst_ns(tr1.t_ns), imu_samples[idx1].gyro_radps, 0.02});
            ASSERT_EQ(zaru_upd.status, EskfUpdateStatus::Success);
        }

        const auto diag_post = eskf.check_covariance();
        ASSERT_TRUE(diag_post.has_value());
        EXPECT_TRUE(diag_post->symmetric);
        EXPECT_TRUE(diag_post->positive_semidefinite);

        /* Record 15D NEES after initial transient (sec >= 15). */
        if (sec >= 15) {
            const InsErrorState err = boxminus(tr1.state, eskf.state());
            const InsErrorCovariance P15 = eskf.ins_covariance();
            Eigen::LLT<InsErrorCovariance> llt(P15);
            ASSERT_EQ(llt.info(), Eigen::Success);
            const double nees = llt.matrixL().solve(err).squaredNorm();
            nees_15_sum += nees;
            ++nees_epochs;
        }

        if (sec < 50) {
            ASSERT_TRUE(eskf.clone_tdcp_anchor());
        }
    }

    const double mean_nis_pos = nis_pos_sum / static_cast<double>(gnss_epochs);
    const double mean_nis_vel = nis_vel_sum / static_cast<double>(gnss_epochs);
    const double mean_nis_tdcp = nis_tdcp_sum / static_cast<double>(gnss_epochs);
    const double mean_nees_15 = nees_15_sum / static_cast<double>(nees_epochs);

    /* Expected chi^2 mean is 3.0 for 3D NIS and 15.0 for 15D NEES; require tight statistical consistency. */
    EXPECT_GT(mean_nis_pos, 1.5);
    EXPECT_LT(mean_nis_pos, 5.0);
    EXPECT_GT(mean_nis_vel, 1.5);
    EXPECT_LT(mean_nis_vel, 5.0);
    EXPECT_GT(mean_nis_tdcp, 1.5);
    EXPECT_LT(mean_nis_tdcp, 5.0);
    EXPECT_GT(mean_nees_15, 7.0);
    EXPECT_LT(mean_nees_15, 25.0);

    /* Final state and 3D lever-arm accuracy plus posterior covariance consistency checks. */
    const InsErrorState final_err = boxminus(truth.back().state, eskf.state());
    EXPECT_LT(final_err.segment<3>(0).norm(), 0.45);
    EXPECT_LT(final_err.segment<3>(3).norm(), 0.05);
    EXPECT_LT(final_err.segment<3>(6).norm(), 0.025);
    EXPECT_LT(final_err.segment<3>(9).norm(), 0.0015);
    EXPECT_LT(final_err.segment<3>(12).norm(), 0.06);
    const Eigen::Vector3d lever_err = eskf.lever_arm_body_m() - lever_true;
    EXPECT_LT(lever_err.norm(), 0.15);
    const auto P_ll = eskf.lever_arm_covariance();
    ASSERT_TRUE(P_ll.has_value());
    EXPECT_LT(std::sqrt((*P_ll)(0, 0)), 0.08);
    EXPECT_LT(std::sqrt((*P_ll)(1, 1)), 0.08);
    EXPECT_LT(std::sqrt((*P_ll)(2, 2)), 0.10);
    Eigen::LLT<Eigen::Matrix3d> llt_l(*P_ll);
    ASSERT_EQ(llt_l.info(), Eigen::Success);
    EXPECT_LT(llt_l.matrixL().solve(lever_err).squaredNorm(), 16.0);
}

TEST(LooselyCoupledEskfTest, RobustWeightingAndHardGatingSuppressGrossOutliers) {
    const atlas::GeodeticPosition origin{0.55, 2.09, 50.0};
    const Eigen::Vector3d b_g_true(0.001, -0.001, 0.001);
    const Eigen::Vector3d b_a_true(0.02, -0.03, 0.01);
    const auto truth = generate_driving_trajectory(25.0, 0.01, origin, b_g_true, b_a_true);

    std::vector<ins::ImuRateSample> imu_samples;
    imu_samples.reserve(truth.size());
    for (const auto& step : truth) {
        imu_samples.push_back(make_imu_sample(
            step.t_ns, step.true_omega_b + b_g_true, step.true_f_b + b_a_true));
    }

    LooselyCoupledEskfPolicy policy{};
    policy.position_robust = EskfRobustPolicy{EskfRobustKernel::StudentT, 4.0, 3.0, 1e-4, std::nullopt};
    policy.velocity_robust = EskfRobustPolicy{EskfRobustKernel::StudentT, 4.0, 3.0, 1e-4, std::nullopt};
    policy.tdcp_robust = EskfRobustPolicy{EskfRobustKernel::StudentT, 4.0, 3.0, 1e-4, 50.0};

    LooselyCoupledEskf eskf(policy);
    EskfInitialUncertainty unc{};
    unc.position_sigma_m = 1.0;
    unc.velocity_sigma_mps = 0.2;
    unc.tilt_sigma_rad = 0.02;
    unc.yaw_sigma_rad = 0.05;
    ASSERT_TRUE(eskf.initialize(GnssTime::from_gpst_ns(truth.front().t_ns), truth.front().state, unc));
    ASSERT_TRUE(eskf.clone_tdcp_anchor());

    for (std::size_t sec = 1; sec <= 25; ++sec) {
        const auto& tr0 = truth[(sec - 1u) * 100u];
        const auto& tr1 = truth[sec * 100u];
        ASSERT_EQ(eskf.propagate_to(GnssTime::from_gpst_ns(tr1.t_ns), imu_samples).status,
                  EskfPropagationStatus::Success);

        /* Inject a 2 m unflagged TDCP cycle slip at sec == 12 (should be hard-gated). */
        Eigen::Vector3d disp = tr1.state.position_ecef_m - tr0.state.position_ecef_m;
        if (sec == 12) {
            disp += Eigen::Vector3d(2.0, -1.5, 1.0);
        }
        const auto tdcp_upd = eskf.update_tdcp_displacement(
            TdcpDisplacementMeasurement{
                GnssTime::from_gpst_ns(tr0.t_ns), GnssTime::from_gpst_ns(tr1.t_ns),
                disp, Eigen::Matrix3d::Identity() * 1e-4},
            true);
        if (sec == 12) {
            EXPECT_EQ(tdcp_upd.status, EskfUpdateStatus::RejectedByGate);
            EXPECT_DOUBLE_EQ(tdcp_upd.robust_weight, 0.0);
            EXPECT_GT(tdcp_upd.nis, 50.0);
        } else {
            EXPECT_EQ(tdcp_upd.status, EskfUpdateStatus::Success);
        }

        /* Inject a 50 m SPP multipath jump at sec == 15 and 15 m/s Doppler spike at sec == 18. */
        Eigen::Vector3d pos_z = tr1.state.position_ecef_m;
        if (sec == 15) {
            pos_z += Eigen::Vector3d(50.0, -30.0, 20.0);
        }
        const auto pos_upd = eskf.update_gnss_position(
            GnssPositionMeasurement{
                GnssTime::from_gpst_ns(tr1.t_ns), pos_z, Eigen::Matrix3d::Identity() * 1.0});
        ASSERT_EQ(pos_upd.status, EskfUpdateStatus::Success);
        if (sec == 15) {
            EXPECT_LT(pos_upd.robust_weight, 0.01);
        }

        Eigen::Vector3d vel_z = tr1.state.velocity_ecef_mps;
        if (sec == 18) {
            vel_z += Eigen::Vector3d(15.0, -10.0, 5.0);
        }
        const auto vel_upd = eskf.update_gnss_velocity(
            GnssVelocityMeasurement{
                GnssTime::from_gpst_ns(tr1.t_ns), vel_z, Eigen::Matrix3d::Identity() * 0.01,
                std::nullopt});
        ASSERT_EQ(vel_upd.status, EskfUpdateStatus::Success);
        if (sec == 18) {
            EXPECT_LT(vel_upd.robust_weight, 0.01);
        }

        /* Position and velocity errors remain tightly bounded despite extreme gross outliers. */
        EXPECT_LT((eskf.state().position_ecef_m - tr1.state.position_ecef_m).norm(), 0.5);
        EXPECT_LT((eskf.state().velocity_ecef_mps - tr1.state.velocity_ecef_mps).norm(), 0.15);

        if (sec < 25) {
            ASSERT_TRUE(eskf.clone_tdcp_anchor());
        }
    }
}

TEST(LooselyCoupledEskfTest, SolutionAdaptersConvertAndValidateCovariances) {
    const GnssTime t0 = GnssTime::from_gpst_ns(122 * kNsPerSec);
    const GnssTime t1 = GnssTime::from_gpst_ns(123 * kNsPerSec);

    SppSolution spp{
        Eigen::Vector3d(-2400000.0, 4800000.0, 3400000.0),
        0.0,
        Eigen::Matrix4d::Identity() * 4.0,
        gnss::ProductMode::Broadcast,
        "WGS84",
        "gps-broadcast-if-reference",
        t1,
        {},
        0.0,
        0,
        true,
        4,
        Eigen::MatrixXd(),
        SignalId::GpsL1Ca,
        "test",
        {},
        1.0,
        t1};
    const auto pos_m = make_gnss_position_measurement(spp, 1.0);
    ASSERT_TRUE(pos_m.has_value());
    EXPECT_DOUBLE_EQ(pos_m->covariance_ecef_m2(0, 0), 5.0);

    spp.covariance(0, 0) = -1.0;
    EXPECT_FALSE(make_gnss_position_measurement(spp).has_value());

    DopplerSolution dop{
        Eigen::Vector3d(-2400000.0, 4800000.0, 3400000.0),
        Eigen::Vector3d(1.0, -2.0, 0.5),
        0.0,
        Eigen::Matrix4d::Identity() * 0.04,
        gnss::ProductMode::Broadcast,
        "WGS84",
        "gps-broadcast-if-reference",
        t1,
        {},
        0.0,
        0,
        t1};
    const auto vel_m = make_gnss_velocity_measurement(dop, 0.03);
    ASSERT_TRUE(vel_m.has_value());
    EXPECT_NEAR(vel_m->covariance_ecef_mps2(1, 1), 0.0409, 1e-12);

    TdcpSolution tdcp{
        Eigen::Vector3d(-2400000.0, 4800000.0, 3400000.0),
        Eigen::Vector3d(3.0, -1.0, 0.2),
        Eigen::Vector3d(3.0, -1.0, 0.2),
        0.0,
        Eigen::Matrix4d::Identity() * 1e-4,
        gnss::ProductMode::Broadcast,
        "WGS84",
        "gps-broadcast-if-reference",
        t0,
        t1,
        t0,
        t1,
        gnss::ReceptionTimeStatus::ClockCorrectedPhysicalGpst,
        gnss::ReceptionTimeStatus::ClockCorrectedPhysicalGpst,
        1.0,
        {},
        0.0,
        0};
    const auto tdcp_m = make_tdcp_displacement_measurement(tdcp, 0.01);
    ASSERT_TRUE(tdcp_m.has_value());
    EXPECT_NEAR(tdcp_m->covariance_ecef_m2(2, 2), 2e-4, 1e-12);
}

TEST(LooselyCoupledEskfTest, GuardStatusesNhcConstraintAndVanLoanDiscretizationConsistency) {
    const NavState state = make_reference_state();
    const GnssTime t0 = GnssTime::from_gpst_ns(500 * kNsPerSec);
    const GnssTime t1 = GnssTime::from_gpst_ns(500 * kNsPerSec + 10000000LL);

    /* 1. Uninitialized filter returns explicit NotInitialized statuses. */
    LooselyCoupledEskf uninit{};
    EXPECT_EQ(uninit.update_zupt(ZuptMeasurement{t0, 0.02}).status,
              EskfUpdateStatus::NotInitialized);
    EXPECT_FALSE(uninit.clone_tdcp_anchor());

    /* 2. Missing TDCP clone, timestamp mismatch, and non-SPD measurement rejection. */
    LooselyCoupledEskfPolicy policy{};
    policy.discretization_method = ins::ErrorDiscretizationMethod::VanLoanExact;
    LooselyCoupledEskf eskf_vl(policy);
    ASSERT_TRUE(eskf_vl.initialize(t0, state, EskfInitialUncertainty{}));

    const TdcpDisplacementMeasurement tdcp_m{
        t0, t1, Eigen::Vector3d::Zero(), Eigen::Matrix3d::Identity() * 1e-4};
    EXPECT_EQ(eskf_vl.update_tdcp_displacement(tdcp_m).status, EskfUpdateStatus::MissingTdcpClone);
    EXPECT_EQ(eskf_vl.update_zupt(ZuptMeasurement{t1, 0.02}).status,
              EskfUpdateStatus::TimestampMismatch);

    Eigen::Matrix3d bad_r = Eigen::Matrix3d::Identity();
    bad_r(2, 2) = -0.5;
    const auto bad_pos_upd = eskf_vl.update_gnss_position(
        GnssPositionMeasurement{t0, state.position_ecef_m, bad_r});
    EXPECT_EQ(bad_pos_upd.status, EskfUpdateStatus::InvalidMeasurement);

    /* Reject illegal state dimensions in ZUPT/ZARU/NHC pure builders. */
    EXPECT_FALSE(build_zupt_model(state, 16, ZuptMeasurement{t0, 0.02}).has_value());
    EXPECT_FALSE(build_zaru_model(state, 19, ZaruMeasurement{t0, Eigen::Vector3d::Zero(), 0.01}).has_value());
    EXPECT_FALSE(build_nhc_model(
        state, Eigen::Vector3d::Zero(), 17,
        NhcMeasurement{t0, Eigen::Quaterniond::Identity(), Eigen::Vector3d::Zero(), std::nullopt, 0.1, 0.1})
                     .has_value());

    /* Correlation-normalized covariance inspector boundary cases (singular PSD, roundoff zero, indefinite). */
    Eigen::MatrixXd singular_psd = Eigen::MatrixXd::Identity(15, 15);
    singular_psd(14, 14) = -1e-32;
    const auto diag_roundoff = inspect_eskf_covariance(singular_psd, 1e-10);
    ASSERT_TRUE(diag_roundoff.has_value());
    EXPECT_TRUE(diag_roundoff->positive_semidefinite);

    Eigen::MatrixXd bad_zero = Eigen::MatrixXd::Identity(15, 15);
    bad_zero(14, 14) = 0.0;
    bad_zero(0, 14) = 1e-3;
    bad_zero(14, 0) = 1e-3;
    const auto diag_bad_zero = inspect_eskf_covariance(bad_zero, 1e-10);
    ASSERT_TRUE(diag_bad_zero.has_value());
    EXPECT_FALSE(diag_bad_zero->positive_semidefinite);

    Eigen::MatrixXd neg_diag = Eigen::MatrixXd::Identity(15, 15);
    neg_diag(12, 12) = -1e-4;
    const auto diag_neg = inspect_eskf_covariance(neg_diag, 1e-10);
    ASSERT_TRUE(diag_neg.has_value());
    EXPECT_FALSE(diag_neg->positive_semidefinite);

    /* 3. Opt-in NHC constraint reduces lateral/vertical velocity error and preserves PSD covariance. */
    const Eigen::Quaterniond q_b_v(
        Eigen::AngleAxisd(-0.7, Eigen::Vector3d::UnitZ()) *
        Eigen::AngleAxisd(0.05, Eigen::Vector3d::UnitY()));
    const Eigen::Matrix3d R_b_e = state.attitude_body_to_ecef.toRotationMatrix();
    const Eigen::Vector3d v_v_before =
        q_b_v.normalized().toRotationMatrix() * R_b_e.transpose() * state.velocity_ecef_mps;
    const auto nhc_upd = eskf_vl.update_nhc(
        NhcMeasurement{t0, q_b_v.normalized(), Eigen::Vector3d::Zero(), std::nullopt, 0.1, 0.1});
    ASSERT_EQ(nhc_upd.status, EskfUpdateStatus::Success);
    const Eigen::Matrix3d R_b_e_after = eskf_vl.state().attitude_body_to_ecef.toRotationMatrix();
    const Eigen::Vector3d v_v_after =
        q_b_v.normalized().toRotationMatrix() * R_b_e_after.transpose() *
        eskf_vl.state().velocity_ecef_mps;
    EXPECT_LT(v_v_after.tail<2>().norm(), v_v_before.tail<2>().norm());
    const auto diag_nhc = eskf_vl.check_covariance();
    ASSERT_TRUE(diag_nhc.has_value());
    EXPECT_TRUE(diag_nhc->symmetric);
    EXPECT_TRUE(diag_nhc->positive_semidefinite);

    /* 4. VanLoanExact and FastSecondOrder produce tightly consistent state & covariance over one step. */
    LooselyCoupledEskfPolicy fast_policy = policy;
    fast_policy.discretization_method = ins::ErrorDiscretizationMethod::FastSecondOrder;
    LooselyCoupledEskf eskf_fast(fast_policy);
    LooselyCoupledEskf eskf_exact(policy);
    ASSERT_TRUE(eskf_fast.initialize(t0, state, EskfInitialUncertainty{}));
    ASSERT_TRUE(eskf_exact.initialize(t0, state, EskfInitialUncertainty{}));
    const auto s0 = make_imu_sample(t0.gpst_ns(), Eigen::Vector3d(0.05, -0.02, 0.1), Eigen::Vector3d(0.2, -0.3, -9.8));
    const auto s1 = make_imu_sample(t1.gpst_ns(), Eigen::Vector3d(0.06, -0.01, 0.12), Eigen::Vector3d(0.25, -0.28, -9.78));
    ASSERT_EQ(eskf_fast.propagate_step(s0, s1).status, EskfPropagationStatus::Success);
    ASSERT_EQ(eskf_exact.propagate_step(s0, s1).status, EskfPropagationStatus::Success);
    EXPECT_LT((eskf_fast.ins_covariance() - eskf_exact.ins_covariance()).cwiseAbs().maxCoeff(), 1e-6);
}

TEST(LooselyCoupledEskfTest, TwoStageYawFreezeHeadingAndMountingCalibration) {
    const atlas::GeodeticPosition origin{0.545, 2.095, 42.0};
    const Eigen::Vector3d r_e = atlas::geodetic_to_ecef(origin);
    const auto g = ins::wgs84_gravity_ecef(r_e);
    ASSERT_TRUE(g.has_value());
    const Eigen::Matrix3d r_e_n = atlas::rotation_ecef_to_ned(origin);
    const double true_yaw = -1.503;
    const Eigen::Matrix3d r_b_n_true =
        (Eigen::AngleAxisd(true_yaw, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.038, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(0.010, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();
    const Eigen::Matrix3d r_b_e_true = r_e_n.transpose() * r_b_n_true;
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d f_stat = -r_b_e_true.transpose() * g->gravity_ecef_mps2;
    const Eigen::Vector3d w_stat = r_b_e_true.transpose() * omega_ie;

    TwoStageAlignmentPolicy align_policy;
    align_policy.min_horizontal_speed_mps = 0.8;
    align_policy.min_horizontal_dv_mps = 0.20;
    align_policy.min_coherence = 0.90;
    align_policy.min_motion_pairs = 4;
    align_policy.min_motion_span_s = 4.0;
    TwoStageInsAligner aligner(align_policy);
    ASSERT_TRUE(aligner.valid_policy());

    const GnssTime t_static = GnssTime::from_gpst_ns(20 * kNsPerSec);
    std::vector<ins::ImuRateSample> static_window;
    for (int i = 0; i <= 50; ++i) {
        static_window.push_back(
            make_imu_sample(t_static.gpst_ns() - (50 - i) * 20000000LL, w_stat, f_stat));
    }
    ASSERT_TRUE(aligner.ingest_static_epoch(
        t_static, r_e, Eigen::Vector3d::Zero(), static_window));
    EXPECT_EQ(aligner.phase(), TwoStageAlignmentPhase::CollectingMotion);
    EXPECT_FALSE(aligner.result().has_value());

    const Eigen::Vector3d heading_ned(std::cos(true_yaw), std::sin(true_yaw), 0.0);
    const double accel_mps2 = 0.9;
    GnssTime t_prev = static_window.back().physical_time;
    Eigen::Vector3d velocity_ned = Eigen::Vector3d::Zero();
    std::vector<ins::ImuRateSample> imu_all = static_window;
    for (int epoch = 1; epoch <= 8; ++epoch) {
        const GnssTime t_now = GnssTime::from_gpst_ns(t_static.gpst_ns() + epoch * kNsPerSec);
        std::vector<ins::ImuRateSample> cover;
        cover.push_back(imu_all.back());
        for (std::int64_t t_ns = t_prev.gpst_ns() + 20000000LL; t_ns <= t_now.gpst_ns();
             t_ns += 20000000LL) {
            const double speed = accel_mps2 * static_cast<double>(epoch - 1) +
                                 accel_mps2 * static_cast<double>(t_ns - t_prev.gpst_ns()) * 1e-9;
            (void)speed;
            const Eigen::Vector3d a_ned = heading_ned * accel_mps2;
            const Eigen::Vector3d f_b =
                r_b_e_true.transpose() * (r_e_n.transpose() * a_ned - g->gravity_ecef_mps2);
            const auto sample = make_imu_sample(t_ns, w_stat, f_b);
            cover.push_back(sample);
            imu_all.push_back(sample);
        }
        velocity_ned = heading_ned * (accel_mps2 * static_cast<double>(epoch));
        const Eigen::Vector3d v_ecef = r_e_n.transpose() * velocity_ned;
        ASSERT_TRUE(aligner.ingest_motion_epoch(t_now, r_e, v_ecef, cover));
        t_prev = t_now;
        if (aligner.phase() == TwoStageAlignmentPhase::Ready) {
            break;
        }
    }
    const auto aligned = aligner.result();
    ASSERT_TRUE(aligned.has_value());
    EXPECT_NEAR(aligned->yaw.yaw_rad, true_yaw, 0.05);
    EXPECT_GE(aligned->yaw.coherence, 0.90);
    EXPECT_GT(aligned->state.velocity_ecef_mps.norm(), 3.0);
    EXPECT_NEAR(aligned->state.position_ecef_m.x(), r_e.x(), 1e-9);

    LooselyCoupledEskfPolicy policy;
    policy.estimate_lever_arm = true;
    LooselyCoupledEskf eskf(policy);
    EskfInitialUncertainty uncertainty;
    uncertainty.yaw_sigma_rad = 0.75;
    auto init_state = aligned->coarse.state;
    init_state.attitude_body_to_ecef =
        align_coarse_leveling(r_e, Eigen::Vector3d::Zero(), f_stat, w_stat, 0.0)->state
            .attitude_body_to_ecef;
    ASSERT_TRUE(eskf.initialize(t_static, init_state, uncertainty));
    const auto yaw_sigma0 = eskf.heading_sigma_rad();
    ASSERT_TRUE(yaw_sigma0.has_value());
    EXPECT_NEAR(*yaw_sigma0, 0.75, 1e-6);

    eskf.set_accelerometer_bias_frozen(true);
    eskf.set_lever_arm_frozen(true);
    EXPECT_TRUE(eskf.accelerometer_bias_frozen());
    EXPECT_TRUE(eskf.lever_arm_frozen());
    const Eigen::Vector3d ba_before = eskf.state().accelerometer_bias_mps2;
    const Eigen::Vector3d lever_before = eskf.lever_arm_body_m();
    GnssVelocityMeasurement vel;
    vel.physical_time = t_static;
    vel.velocity_ecef_mps = r_e_n.transpose() * Eigen::Vector3d(4.0, 0.0, 0.0);
    vel.covariance_ecef_mps2 = Eigen::Matrix3d::Identity() * 0.04;
    ASSERT_EQ(eskf.update_gnss_velocity(vel).status, EskfUpdateStatus::Success);
    EXPECT_LT((eskf.state().accelerometer_bias_mps2 - ba_before).norm(), 1e-12);
    EXPECT_LT((eskf.lever_arm_body_m() - lever_before).norm(), 1e-12);

    ASSERT_TRUE(eskf.apply_heading_alignment(aligned->yaw.yaw_rad, 0.08));
    const Eigen::Matrix3d r_b_n_snap =
        r_e_n * eskf.state().attitude_body_to_ecef.toRotationMatrix();
    const double snapped_yaw = std::atan2(r_b_n_snap(1, 0), r_b_n_snap(0, 0));
    EXPECT_NEAR(snapped_yaw, true_yaw, 0.05);
    const auto yaw_sigma1 = eskf.heading_sigma_rad();
    ASSERT_TRUE(yaw_sigma1.has_value());
    EXPECT_NEAR(*yaw_sigma1, 0.08, 1e-6);
    eskf.set_accelerometer_bias_frozen(false);
    eskf.set_lever_arm_frozen(false);

    const Eigen::Matrix3d r_b_v_true =
        (Eigen::AngleAxisd(0.35, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.04, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(kPi, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();
    BodyToVehicleCalibrationPolicy mount_policy;
    mount_policy.min_samples = 12;
    mount_policy.min_horizontal_speed_mps = 4.0;
    BodyToVehicleMountingCalibrator calibrator(mount_policy);
    NavState mount_state = eskf.state();
    mount_state.velocity_ecef_mps = r_e_n.transpose() * (heading_ned * 8.0);
    const Eigen::Vector3d gnss_vel = mount_state.velocity_ecef_mps;
    /* Re-express body attitude so that R_b^v matches the inverted mounting. */
    const Eigen::Matrix3d r_v_n =
        (Eigen::AngleAxisd(true_yaw, Eigen::Vector3d::UnitZ())).toRotationMatrix();
    mount_state.attitude_body_to_ecef =
        Eigen::Quaterniond(r_e_n.transpose() * r_v_n * r_b_v_true).normalized();
    const Eigen::Vector3d f_level =
        -mount_state.attitude_body_to_ecef.toRotationMatrix().transpose() *
        g->gravity_ecef_mps2;
    for (int i = 0; i < 16; ++i) {
        EXPECT_TRUE(calibrator.add_sample(mount_state, gnss_vel, w_stat, f_level));
    }
    const auto mounting = calibrator.result();
    ASSERT_TRUE(mounting.has_value());
    const Eigen::Matrix3d r_est = mounting->body_to_vehicle.toRotationMatrix();
    EXPECT_LT((r_est - r_b_v_true).norm(), 0.05);
    EXPECT_LT(mounting->residual_rms_rad, 0.05);
}

TEST(LooselyCoupledEskfTest, TwoStageAlignerSyncsImuEpochAndHeadingSnapRollsBack) {
    const atlas::GeodeticPosition origin{0.545, 2.095, 42.0};
    const Eigen::Vector3d r_e = atlas::geodetic_to_ecef(origin);
    const auto g = ins::wgs84_gravity_ecef(r_e);
    ASSERT_TRUE(g.has_value());
    const Eigen::Matrix3d r_e_n = atlas::rotation_ecef_to_ned(origin);
    const double true_yaw = -1.503;
    const Eigen::Matrix3d r_b_n_true =
        (Eigen::AngleAxisd(true_yaw, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.038, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(-3.134, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();
    const Eigen::Matrix3d r_b_e_true = r_e_n.transpose() * r_b_n_true;
    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const Eigen::Vector3d f_stat = -r_b_e_true.transpose() * g->gravity_ecef_mps2;
    const Eigen::Vector3d w_stat = r_b_e_true.transpose() * omega_ie;

    TwoStageAlignmentPolicy align_policy;
    align_policy.min_horizontal_speed_mps = 0.8;
    align_policy.min_horizontal_dv_mps = 0.20;
    align_policy.min_motion_pairs = 4;
    align_policy.min_motion_span_s = 4.0;
    TwoStageInsAligner aligner(align_policy);

    const GnssTime t_static = GnssTime::from_gpst_ns(20 * kNsPerSec);
    const std::int64_t lag_ns = 9000000LL;
    std::vector<ins::ImuRateSample> static_window;
    for (int i = 0; i <= 50; ++i) {
        static_window.push_back(make_imu_sample(
            t_static.gpst_ns() - lag_ns - (50 - i) * 20000000LL, w_stat, f_stat));
    }
    ASSERT_TRUE(aligner.ingest_static_epoch(
        t_static, r_e, Eigen::Vector3d::Zero(), static_window));

    const Eigen::Vector3d heading_ned(std::cos(true_yaw), std::sin(true_yaw), 0.0);
    std::vector<ins::ImuRateSample> imu_all = static_window;
    GnssTime t_prev = t_static;
    for (int epoch = 1; epoch <= 8; ++epoch) {
        const GnssTime t_now = GnssTime::from_gpst_ns(t_static.gpst_ns() + epoch * kNsPerSec);
        while (imu_all.back().physical_time < t_now.add_ns(20000000LL)) {
            const std::int64_t t_ns = imu_all.back().physical_time.gpst_ns() + 20000000LL;
            const Eigen::Vector3d a_ned = heading_ned * 0.9;
            const Eigen::Vector3d f_b =
                r_b_e_true.transpose() * (r_e_n.transpose() * a_ned - g->gravity_ecef_mps2);
            imu_all.push_back(make_imu_sample(t_ns, w_stat, f_b));
        }
        std::vector<ins::ImuRateSample> cover;
        for (const auto& sample : imu_all) {
            if (sample.physical_time < t_prev.add_ns(-20000000LL)) {
                continue;
            }
            cover.push_back(sample);
            if (sample.physical_time >= t_now.add_ns(20000000LL)) {
                break;
            }
        }
        const Eigen::Vector3d v_ecef =
            r_e_n.transpose() * (heading_ned * (0.9 * static_cast<double>(epoch)));
        const Eigen::Vector3d p_ecef =
            r_e + r_e_n.transpose() * (heading_ned * (0.5 * 0.9 * epoch * epoch));
        ASSERT_TRUE(aligner.ingest_motion_epoch(t_now, p_ecef, v_ecef, cover));
        t_prev = t_now;
        if (aligner.phase() == TwoStageAlignmentPhase::Ready) {
            break;
        }
    }
    const auto aligned = aligner.result();
    ASSERT_TRUE(aligned.has_value());
    EXPECT_NEAR(aligned->yaw.yaw_rad, true_yaw, 0.02);
    EXPECT_GT(aligned->state.velocity_ecef_mps.norm(), 3.0);
    EXPECT_GT((aligned->state.position_ecef_m - r_e).norm(), 1.0);

    LooselyCoupledEskf eskf;
    EskfInitialUncertainty uncertainty;
    ASSERT_TRUE(eskf.initialize(t_static, aligned->state, uncertainty));
    ASSERT_TRUE(eskf.clone_tdcp_anchor());
    const Eigen::Quaterniond attitude_before = eskf.state().attitude_body_to_ecef;
    const Eigen::MatrixXd covariance_before = eskf.covariance();
    EXPECT_FALSE(eskf.apply_heading_alignment(true_yaw, 0.08));
    EXPECT_LT(so3::log(attitude_before.conjugate() * eskf.state().attitude_body_to_ecef).norm(),
              1e-12);
    EXPECT_LT((eskf.covariance() - covariance_before).norm(), 1e-12);
}

}
}
