#include "navref/fusion/rts_smoother.hpp"

#include "navref/ins/gravity.hpp"
#include "navref/ins/mechanization.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <optional>
#include <random>
#include <vector>

namespace navref::fusion {
namespace {

constexpr std::int64_t kNsPerSec = 1000000000LL;
constexpr double kPi = 3.14159265358979323846;

/**
 * @brief Build a valid calibrated IMU rate sample at a GPST timestamp in nanoseconds.
 * @param t_ns GPST timestamp in nanoseconds.
 * @param gyro Raw angular rate in body frame (rad/s).
 * @param accel Raw specific force in body frame (m/s^2).
 * @return Populated ImuRateSample.
 */
ins::ImuRateSample make_imu_sample(
    std::int64_t t_ns,
    const Eigen::Vector3d& gyro,
    const Eigen::Vector3d& accel) {
    ins::ImuRateSample sample{};
    sample.physical_time = GnssTime::from_gpst_ns(t_ns);
    sample.sync_status = ClockSyncStatus::PhysicalOffsetCalibrated;
    sample.gyro_radps = gyro;
    sample.accel_mps2 = accel;
    sample.clock_segment_id = 1u;
    sample.valid = true;
    return sample;
}

/**
 * @brief Pack a 15D Euclidean vector into a NavState with identity attitude reference.
 * @param state 15D vector in INS tangent order, with attitude stored as a rotation vector.
 * @return NavState whose attitude is Exp(state[6:9]).
 */
NavState unpack_euclidean_state(const Eigen::Matrix<double, 15, 1>& state) {
    NavState nav{};
    nav.position_ecef_m = state.segment<3>(0);
    nav.velocity_ecef_mps = state.segment<3>(3);
    nav.attitude_body_to_ecef = so3::exp(state.segment<3>(6));
    nav.gyroscope_bias_radps = state.segment<3>(9);
    nav.accelerometer_bias_mps2 = state.segment<3>(12);
    return nav;
}

/**
 * @brief Unpack a NavState with near-identity attitude into a 15D Euclidean vector.
 * @param state Nominal NavState.
 * @return 15D vector using Log(attitude) for the rotation block.
 */
Eigen::Matrix<double, 15, 1> pack_euclidean_state(const NavState& state) {
    Eigen::Matrix<double, 15, 1> packed;
    packed.segment<3>(0) = state.position_ecef_m;
    packed.segment<3>(3) = state.velocity_ecef_mps;
    packed.segment<3>(6) = so3::log(state.attitude_body_to_ecef);
    packed.segment<3>(9) = state.gyroscope_bias_radps;
    packed.segment<3>(12) = state.accelerometer_bias_mps2;
    return packed;
}

/**
 * @brief Build a portable deterministic standard-normal generator.
 * @param seed RNG seed.
 * @return Lambda drawing N(0,1) samples from mt19937_64 Box-Muller pairs.
 */
auto make_normal_rng(std::uint64_t seed) {
    auto rng = std::make_shared<std::mt19937_64>(seed);
    auto spare = std::make_shared<std::optional<double>>();
    return [rng, spare]() -> double {
        if (spare->has_value()) {
            const double value = **spare;
            spare->reset();
            return value;
        }
        constexpr double kScale = 1.0 / 9007199254740992.0;
        const double u1 = (static_cast<double>((*rng)() >> 11u) + 0.5) * kScale;
        const double u2 = (static_cast<double>((*rng)() >> 11u) + 0.5) * kScale;
        const double radius = std::sqrt(-2.0 * std::log(u1));
        *spare = radius * std::sin(2.0 * kPi * u2);
        return radius * std::cos(2.0 * kPi * u2);
    };
}

struct CruiseTruthStep {
    std::int64_t t_ns{0};
    NavState state{};
    Eigen::Vector3d true_omega_b{Eigen::Vector3d::Zero()};
    Eigen::Vector3d true_f_b{Eigen::Vector3d::Zero()};
};

/**
 * @brief Generate a long ECEF cruise trajectory that remains dynamically excited after departure.
 * @param duration_s Total duration in seconds.
 * @param dt_s IMU sample interval in seconds.
 * @param origin Initial geodetic origin.
 * @param gyro_bias_radps Constant true gyro bias.
 * @param accel_bias_mps2 Constant true accelerometer bias.
 * @return Chronological truth samples.
 */
std::vector<CruiseTruthStep> generate_cruise_trajectory(
    double duration_s,
    double dt_s,
    const atlas::GeodeticPosition& origin,
    const Eigen::Vector3d& gyro_bias_radps,
    const Eigen::Vector3d& accel_bias_mps2) {
    const std::size_t steps = static_cast<std::size_t>(std::llround(duration_s / dt_s));
    const Eigen::Matrix3d R_e_n0 = atlas::rotation_ecef_to_ned(origin);
    const Eigen::Matrix3d R_b_n0 =
        (Eigen::AngleAxisd(-1.20, Eigen::Vector3d::UnitZ()) *
         Eigen::AngleAxisd(0.02, Eigen::Vector3d::UnitY()) *
         Eigen::AngleAxisd(-0.03, Eigen::Vector3d::UnitX()))
            .toRotationMatrix();

    NavState state{};
    state.position_ecef_m = atlas::geodetic_to_ecef(origin);
    state.velocity_ecef_mps.setZero();
    state.attitude_body_to_ecef = Eigen::Quaterniond(R_e_n0.transpose() * R_b_n0).normalized();
    state.gyroscope_bias_radps = gyro_bias_radps;
    state.accelerometer_bias_mps2 = accel_bias_mps2;

    const Eigen::Vector3d omega_ie(0.0, 0.0, kWgs84EarthRotationRadps);
    const auto compute_rates = [&](double t_s, const NavState& st) {
        const Eigen::Matrix3d R_b_e = st.attitude_body_to_ecef.toRotationMatrix();
        const auto gravity = ins::wgs84_gravity_ecef(st.position_ecef_m);
        const Eigen::Vector3d omega_ie_b = R_b_e.transpose() * omega_ie;
        Eigen::Vector3d omega_eb_b = Eigen::Vector3d::Zero();
        Eigen::Vector3d accel_kin_b = Eigen::Vector3d::Zero();
        if (t_s >= 4.0 && t_s < 12.0) {
            const double u = (t_s - 4.0) / 8.0;
            accel_kin_b.x() = 1.4 * std::sin(kPi * u);
            omega_eb_b.z() = 0.05 * std::sin(kPi * u);
        } else if (t_s >= 12.0) {
            const double tau = t_s - 12.0;
            omega_eb_b.z() = 0.12 * std::sin(2.0 * kPi * tau / 17.0);
            omega_eb_b.x() = 0.04 * std::cos(2.0 * kPi * tau / 9.0);
            accel_kin_b.x() = 0.15 * std::cos(2.0 * kPi * tau / 13.0);
            accel_kin_b.y() = 0.35 * std::sin(2.0 * kPi * tau / 17.0);
        }
        const Eigen::Vector3d omega_b = omega_ie_b + omega_eb_b;
        const Eigen::Vector3d coriolis_e = 2.0 * omega_ie.cross(st.velocity_ecef_mps);
        const Eigen::Vector3d accel_e = R_b_e * accel_kin_b;
        const Eigen::Vector3d specific_force_b =
            R_b_e.transpose() * (accel_e - gravity->gravity_ecef_mps2 + coriolis_e);
        return std::make_pair(omega_b, specific_force_b);
    };

    std::vector<CruiseTruthStep> truth;
    truth.reserve(steps + 1u);
    const std::int64_t t0_ns = 1500000000LL * kNsPerSec;
    for (std::size_t k = 0; k <= steps; ++k) {
        const double t_s = static_cast<double>(k) * dt_s;
        const auto [omega_b, specific_force_b] = compute_rates(t_s, state);
        truth.push_back(CruiseTruthStep{
            t0_ns + static_cast<std::int64_t>(std::llround(t_s * 1e9)),
            state,
            omega_b,
            specific_force_b});
        if (k == steps) {
            break;
        }
        const auto s0 = make_imu_sample(
            truth.back().t_ns, omega_b + gyro_bias_radps, specific_force_b + accel_bias_mps2);
        const auto s1_approx = make_imu_sample(
            t0_ns + static_cast<std::int64_t>(std::llround((t_s + dt_s) * 1e9)),
            omega_b + gyro_bias_radps,
            specific_force_b + accel_bias_mps2);
        const auto predicted = ins::propagate_ins_step(state, s0, s1_approx);
        const auto [omega_1, force_1] = compute_rates(t_s + dt_s, *predicted.state);
        const auto s1 = make_imu_sample(
            t0_ns + static_cast<std::int64_t>(std::llround((t_s + dt_s) * 1e9)),
            omega_1 + gyro_bias_radps,
            force_1 + accel_bias_mps2);
        const auto propagated = ins::propagate_ins_step(state, s0, s1);
        state = *propagated.state;
    }
    return truth;
}

}

TEST(RtsSmootherTest, LinearGaussianHistoryMatchesBatchMap) {
    constexpr int kDim = 15;
    constexpr int kEpochs = 8;
    constexpr double kDt = 1.0;
    auto randn = make_normal_rng(20261225u);

    Eigen::Matrix<double, 15, 15> transition = Eigen::Matrix<double, 15, 15>::Identity();
    transition.block<3, 3>(0, 3) = kDt * Eigen::Matrix3d::Identity();
    Eigen::Matrix<double, 15, 15> process = 1e-4 * Eigen::Matrix<double, 15, 15>::Identity();
    process.block<3, 3>(6, 6) = 1e-12 * Eigen::Matrix3d::Identity();
    Eigen::Matrix<double, 6, 15> measurement = Eigen::Matrix<double, 6, 15>::Zero();
    measurement.block<3, 3>(0, 0) = Eigen::Matrix3d::Identity();
    measurement.block<3, 3>(3, 3) = Eigen::Matrix3d::Identity();
    const Eigen::Matrix<double, 6, 6> measurement_cov =
        0.05 * 0.05 * Eigen::Matrix<double, 6, 6>::Identity();

    Eigen::Matrix<double, 15, 1> truth = Eigen::Matrix<double, 15, 1>::Zero();
    truth.segment<3>(0) = Eigen::Vector3d(10.0, -4.0, 2.0);
    truth.segment<3>(3) = Eigen::Vector3d(1.2, 0.4, -0.1);

    Eigen::Matrix<double, 15, 1> prior = truth;
    prior.segment<3>(0) += Eigen::Vector3d(0.8, -0.5, 0.3);
    prior.segment<3>(3) += Eigen::Vector3d(-0.15, 0.08, 0.04);
    Eigen::Matrix<double, 15, 15> prior_cov = 0.4 * Eigen::Matrix<double, 15, 15>::Identity();
    prior_cov.block<3, 3>(6, 6) = 1e-4 * Eigen::Matrix3d::Identity();

    std::vector<Eigen::Matrix<double, 15, 1>> predicted_mean(kEpochs);
    std::vector<Eigen::Matrix<double, 15, 15>> predicted_cov(kEpochs);
    std::vector<Eigen::Matrix<double, 15, 1>> filtered_mean(kEpochs);
    std::vector<Eigen::Matrix<double, 15, 15>> filtered_cov(kEpochs);
    std::vector<Eigen::Matrix<double, 6, 1>> observations(kEpochs);

    Eigen::Matrix<double, 15, 1> mean = prior;
    Eigen::Matrix<double, 15, 15> covariance = prior_cov;
    for (int k = 0; k < kEpochs; ++k) {
        if (k > 0) {
            truth = transition * truth;
            Eigen::Matrix<double, 15, 1> process_noise;
            for (int i = 0; i < 15; ++i) {
                process_noise(i) = (i >= 6 && i < 9) ? 1e-6 * randn() : 0.01 * randn();
            }
            truth += process_noise;
            mean = transition * mean;
            covariance = transition * covariance * transition.transpose() + process;
        }
        predicted_mean[static_cast<std::size_t>(k)] = mean;
        predicted_cov[static_cast<std::size_t>(k)] = covariance;

        Eigen::Matrix<double, 6, 1> noise;
        for (int i = 0; i < 6; ++i) {
            noise(i) = 0.05 * randn();
        }
        observations[static_cast<std::size_t>(k)] = measurement * truth + noise;
        const Eigen::Matrix<double, 6, 6> innovation_cov =
            measurement * covariance * measurement.transpose() + measurement_cov;
        const Eigen::Matrix<double, 15, 6> gain =
            covariance * measurement.transpose() * innovation_cov.inverse();
        const Eigen::Matrix<double, 6, 1> innovation =
            observations[static_cast<std::size_t>(k)] - measurement * mean;
        mean = mean + gain * innovation;
        const Eigen::Matrix<double, 15, 15> identity =
            Eigen::Matrix<double, 15, 15>::Identity();
        covariance = (identity - gain * measurement) * covariance *
                         (identity - gain * measurement).transpose() +
                     gain * measurement_cov * gain.transpose();
        filtered_mean[static_cast<std::size_t>(k)] = mean;
        filtered_cov[static_cast<std::size_t>(k)] = 0.5 * (covariance + covariance.transpose());
    }

    MnemosyneFilterHistory history;
    const std::int64_t t0_ns = 1600000000LL * kNsPerSec;
    for (int k = 0; k < kEpochs; ++k) {
        FilterHistoryEpoch epoch{};
        epoch.time = GnssTime::from_gpst_ns(t0_ns + static_cast<std::int64_t>(k) * kNsPerSec);
        epoch.predicted_state = unpack_euclidean_state(predicted_mean[static_cast<std::size_t>(k)]);
        epoch.filtered_state = unpack_euclidean_state(filtered_mean[static_cast<std::size_t>(k)]);
        epoch.predicted_covariance = predicted_cov[static_cast<std::size_t>(k)];
        epoch.filtered_covariance = filtered_cov[static_cast<std::size_t>(k)];
        epoch.has_filtered_update = true;
        if (k > 0) {
            epoch.transition = transition;
            epoch.process_covariance = process;
        }
        ASSERT_TRUE(history.append_epoch(epoch));
    }

    const PenelopeRtsSmoother smoother;
    const RtsSmootherResult smoothed = smoother.smooth(history);
    ASSERT_EQ(smoothed.status, RtsSmootherStatus::Success);
    ASSERT_EQ(smoothed.epochs.size(), static_cast<std::size_t>(kEpochs));

    const int joint_dim = kEpochs * kDim;
    Eigen::MatrixXd information = Eigen::MatrixXd::Zero(joint_dim, joint_dim);
    Eigen::VectorXd eta = Eigen::VectorXd::Zero(joint_dim);
    const Eigen::Matrix<double, 15, 15> prior_info = prior_cov.inverse();
    information.topLeftCorner<15, 15>() += prior_info;
    eta.head<15>() += prior_info * prior;
    const Eigen::Matrix<double, 15, 15> process_info = process.inverse();
    for (int k = 0; k < kEpochs - 1; ++k) {
        const int i = k * kDim;
        const int j = (k + 1) * kDim;
        information.block<15, 15>(i, i) += transition.transpose() * process_info * transition;
        information.block<15, 15>(j, j) += process_info;
        information.block<15, 15>(i, j) -= transition.transpose() * process_info;
        information.block<15, 15>(j, i) -= process_info * transition;
    }
    const Eigen::Matrix<double, 6, 6> measurement_info = measurement_cov.inverse();
    for (int k = 0; k < kEpochs; ++k) {
        const int i = k * kDim;
        information.block<15, 15>(i, i) += measurement.transpose() * measurement_info * measurement;
        eta.segment<15>(i) +=
            measurement.transpose() * measurement_info * observations[static_cast<std::size_t>(k)];
    }
    const Eigen::VectorXd batch_mean = information.ldlt().solve(eta);
    const Eigen::MatrixXd batch_cov = information.inverse();
    ASSERT_TRUE(batch_mean.allFinite());
    ASSERT_TRUE(batch_cov.allFinite());

    for (int k = 0; k < kEpochs; ++k) {
        const Eigen::Matrix<double, 15, 1> rts_mean =
            pack_euclidean_state(smoothed.epochs[static_cast<std::size_t>(k)].state);
        EXPECT_LT((rts_mean - batch_mean.segment<15>(k * kDim)).cwiseAbs().maxCoeff(), 1e-8);
        EXPECT_LT(
            (smoothed.epochs[static_cast<std::size_t>(k)].covariance -
             batch_cov.block<15, 15>(k * kDim, k * kDim))
                .cwiseAbs()
                .maxCoeff(),
            1e-8);
        const auto contracted = smoothed_covariance_contracts(
            history.epochs()[static_cast<std::size_t>(k)],
            smoothed.epochs[static_cast<std::size_t>(k)]);
        ASSERT_TRUE(contracted.has_value());
        EXPECT_TRUE(*contracted);
    }
}

TEST(RtsSmootherTest, HistoryRejectsCloneAndIncompleteEpochs) {
    LooselyCoupledEskf eskf;
    NavState state{};
    state.position_ecef_m = Eigen::Vector3d(6378137.0, 0.0, 0.0);
    EskfInitialUncertainty uncertainty{};
    ASSERT_TRUE(eskf.initialize(GnssTime::from_gpst_ns(0), state, uncertainty));

    MnemosyneFilterHistory history;
    ASSERT_TRUE(history.record_initialized_filter(eskf));
    EXPECT_EQ(history.size(), 1u);
    EXPECT_EQ(history.state_dimension(), 15);

    ASSERT_TRUE(eskf.clone_tdcp_anchor());
    EXPECT_FALSE(history.record_filtered_update(eskf));

    const Eigen::Vector3d gyro = Eigen::Vector3d::Zero();
    const auto gravity = ins::wgs84_gravity_ecef(state.position_ecef_m);
    ASSERT_TRUE(gravity.has_value());
    const Eigen::Vector3d accel = -gravity->gravity_ecef_mps2;
    constexpr std::int64_t kDtNs = 10000000LL;
    const std::vector<ins::ImuRateSample> imu{
        make_imu_sample(0, gyro, accel),
        make_imu_sample(kDtNs, gyro, accel)};
    const auto propagation = eskf.propagate_to(GnssTime::from_gpst_ns(kDtNs), imu);
    ASSERT_EQ(propagation.status, EskfPropagationStatus::Success);
    ASSERT_TRUE(eskf.has_tdcp_clone());
    EXPECT_TRUE(history.record_prediction(eskf, propagation));
    EXPECT_EQ(history.epochs().back().predicted_covariance.rows(), 15);
    EXPECT_FALSE(history.record_filtered_update(eskf));
    eskf.marginalize_tdcp_clone();
    EXPECT_TRUE(history.record_filtered_update(eskf));

    PenelopeRtsSmoother smoother;
    MnemosyneFilterHistory empty;
    EXPECT_EQ(smoother.smooth(empty).status, RtsSmootherStatus::EmptyHistory);
}

TEST(RtsSmootherTest, LeverArmHistoryRecordsAndSmoothsEighteenStateEpochs) {
    LooselyCoupledEskfPolicy policy{};
    policy.estimate_lever_arm = true;
    policy.position_robust.kernel = EskfRobustKernel::None;
    LooselyCoupledEskf eskf(policy);

    NavState state{};
    state.position_ecef_m = Eigen::Vector3d(6378137.0, 0.0, 0.0);
    EskfInitialUncertainty uncertainty{};
    uncertainty.lever_arm_body_m = Eigen::Vector3d(0.30, -0.10, -0.20);
    ASSERT_TRUE(eskf.initialize(GnssTime::from_gpst_ns(0), state, uncertainty));

    MnemosyneFilterHistory history;
    ASSERT_TRUE(history.record_initialized_filter(eskf));
    EXPECT_EQ(history.state_dimension(), 18);

    const auto gravity = ins::wgs84_gravity_ecef(state.position_ecef_m);
    ASSERT_TRUE(gravity.has_value());
    constexpr std::int64_t kDtNs = 10000000LL;
    const std::vector<ins::ImuRateSample> imu{
        make_imu_sample(0, Eigen::Vector3d::Zero(), -gravity->gravity_ecef_mps2),
        make_imu_sample(kDtNs, Eigen::Vector3d::Zero(), -gravity->gravity_ecef_mps2)};
    const auto propagation = eskf.propagate_to(GnssTime::from_gpst_ns(kDtNs), imu);
    ASSERT_EQ(propagation.status, EskfPropagationStatus::Success);
    ASSERT_TRUE(history.record_prediction(eskf, propagation));

    const GnssPositionMeasurement position{
        GnssTime::from_gpst_ns(kDtNs),
        eskf.state().position_ecef_m + eskf.state().attitude_body_to_ecef * eskf.lever_arm_body_m(),
        0.25 * Eigen::Matrix3d::Identity()};
    ASSERT_EQ(eskf.update_gnss_position(position).status, EskfUpdateStatus::Success);
    ASSERT_TRUE(history.record_filtered_update(eskf));
    EXPECT_EQ(history.epochs().back().filtered_covariance.rows(), 18);
    EXPECT_EQ(history.epochs().back().transition.rows(), 18);

    const PenelopeRtsSmoother smoother;
    const RtsSmootherResult smoothed = smoother.smooth(history);
    ASSERT_EQ(smoothed.status, RtsSmootherStatus::Success);
    ASSERT_EQ(smoothed.epochs.size(), 2u);
    EXPECT_EQ(smoothed.epochs.front().covariance.rows(), 18);
    const auto contracted = smoothed_covariance_contracts(
        history.epochs().front(), smoothed.epochs.front(), 1e-6);
    ASSERT_TRUE(contracted.has_value());
    EXPECT_TRUE(*contracted);
}

TEST(RtsSmootherTest, SyntheticSixtySecondOutageReducesPeakPositionError) {
    const atlas::GeodeticPosition origin{0.55, 2.09, 40.0};
    const Eigen::Vector3d gyro_bias(0.0015, -0.0011, 0.0018);
    const Eigen::Vector3d accel_bias(-0.04, 0.05, -0.03);
    constexpr double kDt = 0.01;
    constexpr double kDurationS = 90.0;
    const auto truth =
        generate_cruise_trajectory(kDurationS, kDt, origin, gyro_bias, accel_bias);

    auto randn = make_normal_rng(20261218u);
    LooselyCoupledEskfPolicy policy{};
    policy.noise_policy.accel_noise_mps2_per_sqrt_hz = 0.03;
    policy.noise_policy.gyro_noise_radps_per_sqrt_hz = 0.003;
    policy.noise_policy.gyro_bias_rw_radps_per_sqrt_s = 2e-5;
    policy.noise_policy.accel_bias_rw_mps2_per_sqrt_s = 8e-4;
    policy.position_robust.kernel = EskfRobustKernel::None;
    policy.velocity_robust.kernel = EskfRobustKernel::None;
    policy.zupt_robust.kernel = EskfRobustKernel::None;
    policy.zaru_robust.kernel = EskfRobustKernel::None;

    const double sigma_gyro =
        policy.noise_policy.gyro_noise_radps_per_sqrt_hz / std::sqrt(kDt);
    const double sigma_accel =
        policy.noise_policy.accel_noise_mps2_per_sqrt_hz / std::sqrt(kDt);
    std::vector<ins::ImuRateSample> imu_samples;
    imu_samples.reserve(truth.size());
    for (const auto& step : truth) {
        imu_samples.push_back(make_imu_sample(
            step.t_ns,
            step.true_omega_b + gyro_bias +
                sigma_gyro * Eigen::Vector3d(randn(), randn(), randn()),
            step.true_f_b + accel_bias +
                sigma_accel * Eigen::Vector3d(randn(), randn(), randn())));
    }

    EskfInitialUncertainty init_unc{};
    init_unc.position_sigma_m = 2.0;
    init_unc.velocity_sigma_mps = 0.3;
    init_unc.tilt_sigma_rad = 0.05;
    init_unc.yaw_sigma_rad = 0.35;
    init_unc.gyro_bias_sigma_radps = 0.006;
    init_unc.accel_bias_sigma_mps2 = 0.12;

    NavState init_state = truth.front().state;
    init_state.position_ecef_m += Eigen::Vector3d(1.4, -1.1, 0.8);
    init_state.velocity_ecef_mps += Eigen::Vector3d(-0.12, 0.09, -0.04);
    init_state.attitude_body_to_ecef =
        so3::boxplus(init_state.attitude_body_to_ecef, Eigen::Vector3d(0.03, -0.02, 0.28));
    init_state.gyroscope_bias_radps.setZero();
    init_state.accelerometer_bias_mps2.setZero();

    LooselyCoupledEskf eskf(policy);
    ASSERT_TRUE(eskf.initialize(GnssTime::from_gpst_ns(truth.front().t_ns), init_state, init_unc));

    MnemosyneFilterHistory history;
    ASSERT_TRUE(history.record_initialized_filter(eskf));

    constexpr double kPosSigmaM = 0.70;
    constexpr double kVelSigmaMps = 0.05;
    std::vector<NavState> filtered_states;
    std::vector<double> filtered_position_error_m;
    filtered_states.push_back(eskf.state());
    filtered_position_error_m.push_back(
        (eskf.state().position_ecef_m - truth.front().state.position_ecef_m).norm());

    const int duration_s = static_cast<int>(kDurationS);
    for (int sec = 1; sec <= duration_s; ++sec) {
        const std::size_t idx = static_cast<std::size_t>(sec) * 100u;
        const auto& sample = truth[idx];
        const auto propagation =
            eskf.propagate_to(GnssTime::from_gpst_ns(sample.t_ns), imu_samples);
        ASSERT_EQ(propagation.status, EskfPropagationStatus::Success);
        ASSERT_TRUE(history.record_prediction(eskf, propagation));

        const bool gnss_available = sec <= 15 || sec >= 75;
        if (gnss_available) {
            const Eigen::Vector3d noisy_position =
                sample.state.position_ecef_m +
                kPosSigmaM * Eigen::Vector3d(randn(), randn(), randn());
            const GnssPositionMeasurement position{
                GnssTime::from_gpst_ns(sample.t_ns),
                noisy_position,
                (kPosSigmaM * kPosSigmaM) * Eigen::Matrix3d::Identity()};
            ASSERT_EQ(eskf.update_gnss_position(position).status, EskfUpdateStatus::Success);

            const GnssVelocityMeasurement velocity{
                GnssTime::from_gpst_ns(sample.t_ns),
                sample.state.velocity_ecef_mps +
                    kVelSigmaMps * Eigen::Vector3d(randn(), randn(), randn()),
                (kVelSigmaMps * kVelSigmaMps) * Eigen::Matrix3d::Identity(),
                imu_samples[idx].gyro_radps};
            ASSERT_EQ(eskf.update_gnss_velocity(velocity).status, EskfUpdateStatus::Success);
        }
        if (sec <= 4) {
            ASSERT_EQ(
                eskf.update_zupt(ZuptMeasurement{GnssTime::from_gpst_ns(sample.t_ns), 0.02})
                    .status,
                EskfUpdateStatus::Success);
            ASSERT_EQ(
                eskf.update_zaru(ZaruMeasurement{
                                    GnssTime::from_gpst_ns(sample.t_ns),
                                    imu_samples[idx].gyro_radps,
                                    0.01})
                    .status,
                EskfUpdateStatus::Success);
        }

        ASSERT_TRUE(history.record_filtered_update(eskf));
        filtered_states.push_back(eskf.state());
        filtered_position_error_m.push_back(
            (eskf.state().position_ecef_m - sample.state.position_ecef_m).norm());
    }

    const PenelopeRtsSmoother smoother;
    const RtsSmootherResult smoothed = smoother.smooth(history);
    ASSERT_EQ(smoothed.status, RtsSmootherStatus::Success);
    ASSERT_EQ(smoothed.epochs.size(), history.size());

    double peak_filtered_outage_m = 0.0;
    double peak_smoothed_outage_m = 0.0;
    for (int sec = 16; sec <= 74; ++sec) {
        const auto& sample = truth[static_cast<std::size_t>(sec) * 100u];
        peak_filtered_outage_m = std::max(
            peak_filtered_outage_m, filtered_position_error_m[static_cast<std::size_t>(sec)]);
        const double smoothed_error =
            (smoothed.epochs[static_cast<std::size_t>(sec)].state.position_ecef_m -
             sample.state.position_ecef_m)
                .norm();
        peak_smoothed_outage_m = std::max(peak_smoothed_outage_m, smoothed_error);

        const auto contracted = smoothed_covariance_contracts(
            history.epochs()[static_cast<std::size_t>(sec)],
            smoothed.epochs[static_cast<std::size_t>(sec)],
            1e-6);
        ASSERT_TRUE(contracted.has_value());
        EXPECT_TRUE(*contracted);
    }

    EXPECT_GT(peak_filtered_outage_m, 5.0);
    EXPECT_GT(peak_smoothed_outage_m, 0.0);
    EXPECT_GT(peak_filtered_outage_m / peak_smoothed_outage_m, 5.0);

    const double initial_filtered_yaw =
        so3::log(
            truth.front().state.attitude_body_to_ecef.conjugate() *
            filtered_states.front().attitude_body_to_ecef)
            .norm();
    const double initial_smoothed_yaw =
        so3::log(
            truth.front().state.attitude_body_to_ecef.conjugate() *
            smoothed.epochs.front().state.attitude_body_to_ecef)
            .norm();
    EXPECT_LT(initial_smoothed_yaw, initial_filtered_yaw);
}

}
