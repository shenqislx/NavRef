#include "navref/fusion/tdcp_time_offset_calibrator.hpp"

#include "navref/core/chronos_clock_tracker.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

namespace navref::fusion {
namespace {

struct SyntheticDataset {
    std::vector<ImuCalibrationSample> imu;
    std::vector<TdcpCalibrationInterval> tdcp;
    GnssTime eval_start{GnssTime::from_gpst_ns(0)};
    GnssTime eval_end{GnssTime::from_gpst_ns(0)};
};

/**
 * @brief Generate a 3D dynamic ground-vehicle trajectory with exact IMU kinematics and 1 Hz TDCP displacements.
 * @param true_offset_s True additive physical offset: t_phys = t_anchor + true_offset_s.
 * @param duration_s Total trajectory duration in seconds.
 * @param static_only If true, vehicle remains completely stationary for the entire duration.
 * @param lever_arm_b True antenna lever arm in IMU body frame (m).
 * @param mount_rpy_rad IMU body-to-vehicle mounting Euler angles [roll, pitch, yaw] in radians.
 * @return Synthetic 100 Hz IMU and 1 Hz NED TDCP dataset.
 */
SyntheticDataset build_synthetic_dataset(
    double true_offset_s,
    double duration_s,
    bool static_only,
    const Eigen::Vector3d& lever_arm_b,
    const Eigen::Vector3d& mount_rpy_rad) {
    SyntheticDataset ds;
    const GnssTime t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    const double g = 9.80665;
    const Eigen::Vector3d g_ned(0.0, 0.0, g);

    /* Body-to-vehicle rotation R_vb from arbitrary mounting angles. */
    const Eigen::Matrix3d R_vb =
        (Eigen::AngleAxisd(mount_rpy_rad.z(), Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(mount_rpy_rad.y(), Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(mount_rpy_rad.x(), Eigen::Vector3d::UnitX()))
            .toRotationMatrix();

    const Eigen::Vector3d true_ba(0.11, -0.07, 0.05);
    const Eigen::Vector3d true_bg(0.0018, -0.0012, 0.0009);

    auto vehicle_kinematics = [&](double t) {
        /* Returns {yaw, yaw_rate, speed, accel_fwd} with C^1-continuous transition out of static rest. */
        struct Kin {
            double yaw{0.65};
            double yaw_rate{0.0};
            double speed{0.0};
            double accel_fwd{0.0};
        };
        Kin k;
        if (static_only || t < 8.0) {
            return k;
        }
        const double u = t - 8.0;
        const double e = std::exp(-0.5 * u);
        const double ramp = (1.0 - e) * (1.0 - e);
        const double d_ramp = (1.0 - e) * e;
        /* Rich longitudinal acceleration + braking + alternating S-turns for full 3D observability. */
        const double w_v = 0.45;
        const double w_y = 0.28;
        const double base_v = 7.0 + 4.5 * std::sin(w_v * u) + 2.0 * std::cos(0.9 * u);
        const double d_base_v = 4.5 * w_v * std::cos(w_v * u) - 1.8 * std::sin(0.9 * u);
        k.speed = ramp * base_v;
        k.accel_fwd = d_ramp * base_v + ramp * d_base_v;
        k.yaw = 0.65 + 1.4 * (1.0 - std::cos(w_y * u)) + 0.35 * (1.0 - std::cos(0.55 * u));
        k.yaw_rate = 1.4 * w_y * std::sin(w_y * u) + 0.35 * 0.55 * std::sin(0.55 * u);
        return k;
    };

    /* Integrate true vehicle position on a fine 1000 Hz grid and emit 100 Hz IMU & 1 Hz TDCP. */
    const double dt_sim = 0.001;
    const int n_sim = static_cast<int>(std::llround(duration_s / dt_sim));
    Eigen::Vector3d p_imu = Eigen::Vector3d::Zero();
    std::vector<Eigen::Vector3d> ant_pos_1hz;

    for (int step = 0; step <= n_sim; ++step) {
        const double t_phys = static_cast<double>(step) * dt_sim;
        const auto kin = vehicle_kinematics(t_phys);
        const Eigen::Matrix3d R_nv =
            Eigen::AngleAxisd(kin.yaw, Eigen::Vector3d::UnitZ()).toRotationMatrix();
        const Eigen::Matrix3d R_nb = R_nv * R_vb;

        /* Vehicle-frame velocity, acceleration (including centripetal v * yaw_rate) and angular rate. */
        const Eigen::Vector3d v_v(kin.speed, 0.0, 0.0);
        const Eigen::Vector3d a_v(kin.accel_fwd, kin.speed * kin.yaw_rate, 0.0);
        const Eigen::Vector3d w_v(0.0, 0.0, kin.yaw_rate);

        const Eigen::Vector3d v_n = R_nv * v_v;
        const Eigen::Vector3d a_n = R_nv * a_v;
        const Eigen::Vector3d f_b = R_nb.transpose() * (a_n - g_ned) + true_ba;
        const Eigen::Vector3d w_b = R_vb.transpose() * w_v + true_bg;

        if (step % 10 == 0) {
            /* Record IMU sample at uncalibrated anchor time: t_anchor = t_phys - true_offset_s. */
            const double t_anchor = t_phys - true_offset_s;
            const auto t_anchor_ns = static_cast<std::int64_t>(std::llround(t_anchor * 1e9));
            ds.imu.push_back(ImuCalibrationSample{t0.add_ns(t_anchor_ns), w_b, f_b});
        }

        if (step % 1000 == 0) {
            const Eigen::Vector3d p_ant = p_imu + R_nb * lever_arm_b;
            ant_pos_1hz.push_back(p_ant);
        }

        if (step < n_sim) {
            p_imu += v_n * dt_sim + 0.5 * a_n * (dt_sim * dt_sim);
        }
    }

    const Eigen::Matrix3d cov_tdcp = Eigen::Matrix3d::Identity() * (0.005 * 0.005);
    for (std::size_t sec = 1; sec < ant_pos_1hz.size(); ++sec) {
        const auto t_a = t0.add_ns(static_cast<std::int64_t>(sec - 1) * kNanosecondsPerSecond);
        const auto t_b = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond);
        ds.tdcp.push_back(TdcpCalibrationInterval{
            t_a, t_b, ant_pos_1hz[sec] - ant_pos_1hz[sec - 1], cov_tdcp});
    }
    ds.eval_start = t0.add_ns(12LL * kNanosecondsPerSecond);
    ds.eval_end = t0.add_ns(static_cast<std::int64_t>(ant_pos_1hz.size() - 2) * kNanosecondsPerSecond);
    return ds;
}

/**
 * @brief Verify policy validation, WGS-84 Somigliana gravity, and ECEF-to-NED TDCP interval conversion.
 */
TEST(TdcpTimeOffsetCalibrator, PolicyValidationAndGravityHelpers) {
    TdcpTimeOffsetPolicy p;
    EXPECT_TRUE(valid_tdcp_time_offset_policy(p));

    TdcpTimeOffsetPolicy bad_range = p;
    bad_range.min_offset_s = 0.2;
    bad_range.max_offset_s = 0.1;
    EXPECT_FALSE(valid_tdcp_time_offset_policy(bad_range));

    TdcpTimeOffsetPolicy bad_dof = p;
    bad_dof.student_t_dof = 0.0;
    EXPECT_FALSE(valid_tdcp_time_offset_policy(bad_dof));

    TdcpTimeOffsetPolicy bad_coarse = p;
    bad_coarse.min_offset_s = 0.0;
    bad_coarse.max_offset_s = 0.05;
    bad_coarse.coarse_step_s = 0.04; /* Span < 2 * coarse_step_s -> cannot have interior minimum. */
    EXPECT_FALSE(valid_tdcp_time_offset_policy(bad_coarse));

    TdcpTimeOffsetPolicy bad_huge = p;
    bad_huge.coarse_step_s = 1e-6; /* Exceeds maximum grid segment bound. */
    EXPECT_FALSE(valid_tdcp_time_offset_policy(bad_huge));

    TdcpTimeOffsetPolicy bad_boot = p;
    bad_boot.bootstrap_samples = 1;
    EXPECT_FALSE(valid_tdcp_time_offset_policy(bad_boot));
    bad_boot.bootstrap_samples = 0;
    EXPECT_TRUE(valid_tdcp_time_offset_policy(bad_boot));

    /* WGS-84 normal gravity reference values at equator, 45 deg, pole and 1 km height. */
    EXPECT_NEAR(normal_gravity_mps2(0.0, 0.0), 9.7803253, 1e-6);
    EXPECT_NEAR(normal_gravity_mps2(45.0 * kPi / 180.0, 0.0), 9.8061978, 1e-6);
    EXPECT_NEAR(normal_gravity_mps2(90.0 * kPi / 180.0, 0.0), 9.8321849, 1e-6);
    EXPECT_NEAR(normal_gravity_mps2(0.0, 1000.0) - normal_gravity_mps2(0.0, 0.0), -0.003086, 1e-6);

    /* ECEF -> NED interval conversion preserves norm and symmetric positive-definite covariance. */
    const auto t_prev = GnssTime::from_week_tow(2449, 100000000000000LL);
    const auto t_curr = t_prev.add_ns(kNanosecondsPerSecond);
    TdcpSolution sol{
        Eigen::Vector3d::Zero(),
        Eigen::Vector3d(3.0, -4.0, 1.5),
        Eigen::Vector3d(3.0, -4.0, 1.5),
        0.0,
        Eigen::Matrix4d::Identity() * 1e-4,
        gnss::ProductMode::Broadcast,
        "WGS84",
        "GPST",
        t_prev,
        t_curr,
        t_prev,
        t_curr,
        gnss::ReceptionTimeStatus::ClockCorrectedPhysicalGpst,
        gnss::ReceptionTimeStatus::ClockCorrectedPhysicalGpst,
        1.0,
        {},
        0.0,
        4,
        1,
        0,
        0,
        true};
    const atlas::GeodeticPosition origin{31.2 * kPi / 180.0, 121.5 * kPi / 180.0, 20.0};
    const auto iv = make_tdcp_calibration_interval(sol, origin);
    ASSERT_TRUE(iv);
    EXPECT_NEAR(iv->displacement_ned_m.norm(), sol.displacement_ecef_m.norm(), 1e-12);
    EXPECT_TRUE(iv->covariance_ned_m2.isApprox(Eigen::Matrix3d::Identity() * 1e-4, 1e-12));
}

/**
 * @brief Verify exact recovery of physical time offset, arbitrary 3D IMU mounting, shift invariance and Chronos handoff.
 */
TEST(TdcpTimeOffsetCalibrator, SyntheticRoadManeuverRecoversExactOffsetAndShiftInvariance) {
    constexpr double kTrueOffsetS = 0.1835;
    const Eigen::Vector3d lever_b(0.10, -0.25, -0.55);
    /* Non-trivial 3D mounting misalignment (+28 deg yaw, +5 deg pitch, -4 deg roll), auto-aligned without prior. */
    const Eigen::Vector3d mount_rpy(
        -4.0 * kPi / 180.0, 5.0 * kPi / 180.0, 28.0 * kPi / 180.0);

    const auto ds = build_synthetic_dataset(kTrueOffsetS, 70.0, false, lever_b, mount_rpy);

    TdcpTimeOffsetPolicy policy;
    policy.min_offset_s = -0.10;
    policy.max_offset_s = 0.40;
    policy.coarse_step_s = 0.02;
    policy.fine_half_window_s = 0.025;
    policy.fine_step_s = 0.001;
    policy.evaluation_start_time = ds.eval_start;
    policy.evaluation_end_time = ds.eval_end;
    policy.initial_lever_arm_sigma_m = 1.0;
    policy.bootstrap_samples = 200;

    const auto res = calibrate_tdcp_time_offset(ds.imu, ds.tdcp, policy);
    ASSERT_EQ(res.status, TimeOffsetCalibrationStatus::Success);
    EXPECT_NEAR(res.optimal_offset_s, kTrueOffsetS, 0.0015);
    EXPECT_GT(res.profile_sigma_s, 0.0);
    EXPECT_LT(res.profile_sigma_s, 0.02);
    ASSERT_TRUE(res.optimal_evaluation);
    EXPECT_LT(res.optimal_evaluation->horizontal_median_m, 0.015);
    /* Coarse grid covers exact lower and upper bounds even when span / step is non-integer. */
    ASSERT_GE(res.coarse_profile.size(), 3u);
    EXPECT_DOUBLE_EQ(res.coarse_profile.front().offset_s, policy.min_offset_s);
    EXPECT_DOUBLE_EQ(res.coarse_profile.back().offset_s, policy.max_offset_s);

    /* Direct single-point API agrees closely with optimal_evaluation. */
    const auto direct_eval = evaluate_tdcp_eskf_offset(ds.imu, ds.tdcp, res.optimal_offset_s, policy);
    ASSERT_TRUE(direct_eval);
    EXPECT_EQ(direct_eval->evaluated_intervals, res.optimal_evaluation->evaluated_intervals);
    EXPECT_LT(direct_eval->horizontal_median_m, 0.015);

    /* Synthetic shift invariance: shifting IMU anchor times by -37.5 ms must shift offset by +37.5 ms. */
    constexpr double kInjectedShiftS = 0.0375;
    auto shifted_imu = ds.imu;
    const auto shift_ns = static_cast<std::int64_t>(std::llround(-kInjectedShiftS * 1e9));
    for (auto& s : shifted_imu) {
        s.anchor_time = s.anchor_time.add_ns(shift_ns);
    }
    const auto res_shifted = calibrate_tdcp_time_offset(shifted_imu, ds.tdcp, policy);
    ASSERT_EQ(res_shifted.status, TimeOffsetCalibrationStatus::Success);
    EXPECT_NEAR(res_shifted.optimal_offset_s - res.optimal_offset_s, kInjectedShiftS, 0.0008);

    /* Export directly into ChronosClockTracker to upgrade status to PhysicalOffsetCalibrated. */
    const auto cal = res.to_physical_offset_calibration("tdcp-eskf-synth");
    ASSERT_TRUE(cal);
    ChronosClockPolicy clock_pol;
    clock_pol.nominal_rate_ticks_per_s = 42726.6;
    ChronosClockTracker tracker(clock_pol);
    ASSERT_EQ(tracker.update({100000, ds.eval_start}).status, ClockUpdateStatus::Initialized);
    EXPECT_EQ(tracker.status(), ClockSyncStatus::RelativeRateTracked);
    ASSERT_TRUE(tracker.set_physical_offset(*cal));
    EXPECT_EQ(tracker.status(), ClockSyncStatus::PhysicalOffsetCalibrated);
}

/**
 * @brief Verify everywhere-continuous Student-t and SmoothHuber weighting reject large TDCP outliers smoothly.
 */
TEST(TdcpTimeOffsetCalibrator, ContinuousWeightingResistsOutliersSmoothly) {
    constexpr double kTrueOffsetS = 0.1450;
    const auto ds = build_synthetic_dataset(
        kTrueOffsetS, 65.0, false, Eigen::Vector3d(0.0, 0.2, -0.4), Eigen::Vector3d::Zero());

    /* Inject two huge 5 m TDCP cycle-slip outliers into the dynamic window. */
    auto corrupted_tdcp = ds.tdcp;
    ASSERT_GT(corrupted_tdcp.size(), 40u);
    corrupted_tdcp[25].displacement_ned_m += Eigen::Vector3d(5.0, -3.0, 2.0);
    corrupted_tdcp[38].displacement_ned_m += Eigen::Vector3d(-4.5, 4.0, -1.5);

    TdcpTimeOffsetPolicy policy;
    policy.min_offset_s = -0.05;
    policy.max_offset_s = 0.35;
    policy.coarse_step_s = 0.02;
    policy.fine_half_window_s = 0.015;
    policy.fine_step_s = 0.001;
    policy.evaluation_start_time = ds.eval_start;
    policy.evaluation_end_time = ds.eval_end;
    policy.weighting = CalibrationWeighting::StudentT;
    policy.bootstrap_samples = 100;

    const auto res_t = calibrate_tdcp_time_offset(ds.imu, corrupted_tdcp, policy);
    ASSERT_EQ(res_t.status, TimeOffsetCalibrationStatus::Success);
    EXPECT_NEAR(res_t.optimal_offset_s, kTrueOffsetS, 0.002);
    ASSERT_TRUE(res_t.optimal_evaluation);

    /* Confirm outlier epochs were smoothly downweighted while inliers remained near 1.0. */
    std::size_t heavily_downweighted = 0;
    std::size_t near_unity = 0;
    for (const auto& r : res_t.optimal_evaluation->residuals) {
        if (r.update_weight < 0.05) {
            ++heavily_downweighted;
        } else if (r.update_weight > 0.7) {
            ++near_unity;
        }
    }
    EXPECT_GE(heavily_downweighted, 2u);
    EXPECT_GT(near_unity, 30u);

    /* Verify fine profile NLL has no sharp step discontinuity between consecutive 1 ms points. */
    ASSERT_GE(res_t.fine_profile.size(), 10u);
    double max_abs_second_diff = 0.0;
    for (std::size_t i = 1; i + 1 < res_t.fine_profile.size(); ++i) {
        const double d2 = res_t.fine_profile[i - 1].student_t_nll -
                          2.0 * res_t.fine_profile[i].student_t_nll +
                          res_t.fine_profile[i + 1].student_t_nll;
        max_abs_second_diff = std::max(max_abs_second_diff, std::abs(d2));
    }
    EXPECT_LT(max_abs_second_diff, 5.0);

    /* Also verify SmoothHuber weighting with bootstrap_samples == 0 recovers the same offset accurately. */
    policy.weighting = CalibrationWeighting::SmoothHuber;
    policy.bootstrap_samples = 0;
    const auto res_h = calibrate_tdcp_time_offset(ds.imu, corrupted_tdcp, policy);
    ASSERT_EQ(res_h.status, TimeOffsetCalibrationStatus::Success);
    EXPECT_NEAR(res_h.optimal_offset_s, kTrueOffsetS, 0.0025);
    EXPECT_DOUBLE_EQ(res_h.bootstrap_sigma_s, 0.0);
    const auto cal_h = res_h.to_physical_offset_calibration("huber-no-boot");
    ASSERT_TRUE(cal_h);
    EXPECT_DOUBLE_EQ(cal_h->sigma_s, res_h.profile_sigma_s);
}

/**
 * @brief Verify purely static recordings are rejected as InsufficientExcitation and never produce fake calibrations.
 */
TEST(TdcpTimeOffsetCalibrator, StaticRecordingRejectedAsInsufficientExcitation) {
    const auto ds = build_synthetic_dataset(
        0.200, 40.0, true, Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());

    TdcpTimeOffsetPolicy policy;
    policy.min_offset_s = -0.10;
    policy.max_offset_s = 0.30;
    policy.coarse_step_s = 0.05;
    policy.fine_half_window_s = 0.02;
    policy.fine_step_s = 0.005;
    policy.evaluation_start_time = ds.eval_start;
    policy.evaluation_end_time = ds.eval_end;

    const auto res = calibrate_tdcp_time_offset(ds.imu, ds.tdcp, policy);
    EXPECT_EQ(res.status, TimeOffsetCalibrationStatus::InsufficientExcitation);
    EXPECT_FALSE(res.to_physical_offset_calibration("static-should-fail"));
}

/**
 * @brief Verify boundary-pinned optima and invalid/non-monotonic inputs are rejected cleanly.
 */
TEST(TdcpTimeOffsetCalibrator, BoundaryOptimumAndInvalidInputsRejected) {
    const auto ds = build_synthetic_dataset(
        0.250, 50.0, false, Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());

    /* Search window excludes the true +0.250 s offset -> optimum pins to upper boundary. */
    TdcpTimeOffsetPolicy narrow;
    narrow.min_offset_s = -0.05;
    narrow.max_offset_s = 0.10;
    narrow.coarse_step_s = 0.025;
    narrow.fine_half_window_s = 0.01;
    narrow.fine_step_s = 0.005;
    narrow.evaluation_start_time = ds.eval_start;
    narrow.evaluation_end_time = ds.eval_end;
    const auto res_bound = calibrate_tdcp_time_offset(ds.imu, ds.tdcp, narrow);
    EXPECT_EQ(res_bound.status, TimeOffsetCalibrationStatus::BoundaryOptimum);
    EXPECT_FALSE(res_bound.to_physical_offset_calibration("boundary-fail"));

    /* Non-monotonic IMU timestamps return InvalidInput. */
    auto bad_imu = ds.imu;
    bad_imu[5].anchor_time = bad_imu[4].anchor_time;
    const auto res_bad = calibrate_tdcp_time_offset(bad_imu, ds.tdcp, narrow);
    EXPECT_EQ(res_bad.status, TimeOffsetCalibrationStatus::InvalidInput);
}

/**
 * @brief Verify continuous IMU attitude propagation across a 15 s TDCP outage during vehicle turns.
 */
TEST(TdcpTimeOffsetCalibrator, ContinuousAttitudePropagationAcrossLongTdcpOutage) {
    constexpr double kTrueOffsetS = 0.1750;
    const auto ds = build_synthetic_dataset(
        kTrueOffsetS, 70.0, false, Eigen::Vector3d(0.05, 0.20, -0.35), Eigen::Vector3d::Zero());

    /* Drop a 15-second block of TDCP intervals [25 s, 40 s] (> max_tdcp_coast_s = 10 s) mid-maneuver. */
    std::vector<TdcpCalibrationInterval> gapped_tdcp;
    for (std::size_t i = 0; i < ds.tdcp.size(); ++i) {
        if (i >= 25 && i < 40) {
            continue;
        }
        gapped_tdcp.push_back(ds.tdcp[i]);
    }

    TdcpTimeOffsetPolicy policy;
    policy.min_offset_s = -0.05;
    policy.max_offset_s = 0.35;
    policy.coarse_step_s = 0.02;
    policy.fine_half_window_s = 0.015;
    policy.fine_step_s = 0.001;
    policy.max_tdcp_coast_s = 10.0;
    policy.evaluation_start_time = ds.eval_start;
    policy.evaluation_end_time = ds.eval_end;
    policy.bootstrap_samples = 100;

    const auto res = calibrate_tdcp_time_offset(ds.imu, gapped_tdcp, policy);
    ASSERT_EQ(res.status, TimeOffsetCalibrationStatus::Success);
    EXPECT_NEAR(res.optimal_offset_s, kTrueOffsetS, 0.002);
    ASSERT_TRUE(res.optimal_evaluation);
    EXPECT_LT(res.optimal_evaluation->horizontal_median_m, 0.02);
}

}
}
