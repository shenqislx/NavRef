#include "navref/ins/error_model.hpp"
#include "navref/ins/mechanization.hpp"

#include "navref/math/atlas.hpp"
#include "navref/math/numerical.hpp"
#include "navref/math/physical_constants.hpp"
#include "navref/math/so3.hpp"

#include <gtest/gtest.h>

#include <cmath>

namespace navref::ins {
namespace {

/**
 * @brief Build a realistic dynamic ECEF nominal NavState for error-model verification.
 * @return Nominal ECEF state at mid-latitude with nonzero velocity, tilt and biases.
 */
NavState make_dynamic_state() {
    const atlas::GeodeticPosition origin{
        31.1605 * kPi / 180.0, 121.5458 * kPi / 180.0, 25.0};
    NavState s{};
    s.position_ecef_m = atlas::geodetic_to_ecef(origin);
    s.velocity_ecef_mps = Eigen::Vector3d(-8.5, 11.2, 4.3);
    s.attitude_body_to_ecef = so3::exp(Eigen::Vector3d(0.65, -0.45, 1.25)).normalized();
    s.gyroscope_bias_radps = Eigen::Vector3d(0.003, -0.002, 0.0015);
    s.accelerometer_bias_mps2 = Eigen::Vector3d(-0.12, 0.09, 0.07);
    return s;
}

/**
 * @brief Verify 15x15 discrete error transition Phi matches central finite differences of strapdown propagation.
 */
TEST(InsErrorModel, TransitionMatrixMatchesFiniteDifferenceOfMechanization) {
    const NavState x0 = make_dynamic_state();
    const Eigen::Vector3d w_meas(0.32, -0.21, 0.45);
    const Eigen::Vector3d f_meas(2.5, -1.8, -9.4);
    constexpr double dt = 0.01; /* 100 Hz step. */

    ImuRateSample s0{};
    s0.physical_time = GnssTime::from_gpst_ns(1480000000000000000LL);
    s0.sync_status = ClockSyncStatus::PhysicalOffsetCalibrated;
    s0.gyro_radps = w_meas;
    s0.accel_mps2 = f_meas;
    ImuRateSample s1 = s0;
    s1.physical_time = s0.physical_time.add_ns(static_cast<std::int64_t>(std::llround(dt * 1e9)));

    const auto nom = propagate_ins_step(x0, s0, s1);
    ASSERT_EQ(nom.status, InsMechanizationStatus::Success);
    ASSERT_TRUE(nom.state && nom.increment);

    const InsNoisePolicy noise{};
    const auto disc_vl = build_ins_discrete_error_model(
        x0, *nom.state, *nom.increment, noise, ErrorDiscretizationMethod::VanLoanExact);
    const auto disc_fast = build_ins_discrete_error_model(
        x0, *nom.state, *nom.increment, noise, ErrorDiscretizationMethod::FastSecondOrder);
    ASSERT_TRUE(disc_vl && disc_fast);

    /* Compute central finite-difference Jacobian d(propagate(x0 boxplus dx) boxminus x1) / d(dx).
     * Choose step sizes large enough to stay well above IEEE-754 double ULP at 6.37e6 m ECEF radius. */
    InsErrorState steps = InsErrorState::Zero();
    steps.segment<3>(0).setConstant(1.0);    /* 1 m ECEF position perturbation */
    steps.segment<3>(3).setConstant(1e-3);   /* velocity m/s */
    steps.segment<3>(6).setConstant(1e-4);   /* attitude rad */
    steps.segment<3>(9).setConstant(1e-4);   /* gyro bias rad/s */
    steps.segment<3>(12).setConstant(1e-3);  /* accel bias m/s^2 */

    InsErrorCovariance phi_fd = InsErrorCovariance::Zero();
    for (int j = 0; j < kInsErrorStateDimension; ++j) {
        InsErrorState dp = InsErrorState::Zero();
        dp[j] = steps[j];
        const auto xp = propagate_ins_step(boxplus(x0, dp), s0, s1);
        const auto xm = propagate_ins_step(boxplus(x0, -dp), s0, s1);
        ASSERT_EQ(xp.status, InsMechanizationStatus::Success);
        ASSERT_EQ(xm.status, InsMechanizationStatus::Success);
        const InsErrorState ep = boxminus(*xp.state, *nom.state);
        const InsErrorState em = boxminus(*xm.state, *nom.state);
        phi_fd.col(j) = (ep - em) / (2.0 * steps[j]);
    }

    EXPECT_LE((disc_vl->phi - phi_fd).cwiseAbs().maxCoeff(), 2e-5);
    EXPECT_LE((disc_fast->phi - phi_fd).cwiseAbs().maxCoeff(), 2e-5);
    EXPECT_LE((disc_vl->phi - disc_fast->phi).cwiseAbs().maxCoeff(), 1e-8);
}

/**
 * @brief Verify Van Loan and FastSecondOrder agree closely on Q_d and preserve symmetry and PSD covariance.
 */
TEST(InsErrorModel, VanLoanAndFastDiscretizationAgreementAndPsdCovariance) {
    const NavState x0 = make_dynamic_state();
    const Eigen::Vector3d w(0.25, -0.18, 0.35);
    const Eigen::Vector3d f(1.5, -2.0, -9.6);
    InsNoisePolicy noise{};
    noise.accel_noise_mps2_per_sqrt_hz = 0.05;
    noise.gyro_noise_radps_per_sqrt_hz = 0.005;
    noise.gyro_bias_rw_radps_per_sqrt_s = 1e-4;
    noise.accel_bias_rw_mps2_per_sqrt_s = 2e-3;

    const auto cont = build_ins_continuous_error_model(x0, w, f, noise);
    ASSERT_TRUE(cont.has_value());

    constexpr double dt = 0.01;
    const auto vl = discretize_ins_error_model(*cont, dt, ErrorDiscretizationMethod::VanLoanExact);
    const auto fast = discretize_ins_error_model(*cont, dt, ErrorDiscretizationMethod::FastSecondOrder);
    ASSERT_TRUE(vl && fast);

    /* Compare Phi and Q_d against Van Loan exact reference at 100 Hz. */
    EXPECT_LE((vl->phi - fast->phi).cwiseAbs().maxCoeff(), 1e-8);
    EXPECT_LE((vl->q_d - fast->q_d).cwiseAbs().maxCoeff(), 1e-7);

    const auto diag_vl = inspect_covariance(vl->q_d, 1e-15, 1e-12);
    const auto diag_fast = inspect_covariance(fast->q_d, 1e-15, 1e-12);
    EXPECT_TRUE(diag_vl.symmetric);
    EXPECT_TRUE(diag_vl.positive_semidefinite);
    EXPECT_TRUE(diag_fast.symmetric);
    EXPECT_TRUE(diag_fast.positive_semidefinite);

    /* Propagate covariance for 1000 steps and verify PSD retention. */
    InsErrorCovariance P = InsErrorCovariance::Identity() * 1e-2;
    for (int k = 0; k < 1000; ++k) {
        P = propagate_ins_covariance(P, *fast);
    }
    const auto diag_p = inspect_covariance(P, 1e-12, 1e-12);
    EXPECT_TRUE(diag_p.symmetric);
    EXPECT_TRUE(diag_p.positive_semidefinite);
}

/**
 * @brief Verify optional first-order Gauss-Markov bias correlation times yield exact exponential decay.
 */
TEST(InsErrorModel, GaussMarkovBiasDecayAndInvalidInputRejection) {
    const NavState x0 = make_dynamic_state();
    InsNoisePolicy noise{};
    noise.gyro_bias_correlation_time_s = 100.0;
    noise.accel_bias_correlation_time_s = 200.0;

    const auto cont = build_ins_continuous_error_model(
        x0, Eigen::Vector3d::Zero(), Eigen::Vector3d(0, 0, -9.8), noise);
    ASSERT_TRUE(cont.has_value());

    constexpr double dt = 1.0;
    const auto vl = discretize_ins_error_model(
        *cont, dt, ErrorDiscretizationMethod::VanLoanExact);
    ASSERT_TRUE(vl.has_value());

    EXPECT_NEAR(vl->phi(9, 9), std::exp(-dt / 100.0), 1e-13);
    EXPECT_NEAR(vl->phi(12, 12), std::exp(-dt / 200.0), 1e-13);

    /* Invalid policies, non-skew attitude block, mismatched increment dt, and nonpositive dt must return nullopt. */
    InsNoisePolicy bad = noise;
    bad.accel_noise_mps2_per_sqrt_hz = -0.01;
    EXPECT_FALSE(valid_ins_noise_policy(bad));
    EXPECT_FALSE(build_ins_continuous_error_model(
        x0, Eigen::Vector3d::Zero(), Eigen::Vector3d(0, 0, -9.8), bad).has_value());
    EXPECT_FALSE(discretize_ins_error_model(
        *cont, 0.0, ErrorDiscretizationMethod::VanLoanExact).has_value());
    auto non_skew = *cont;
    non_skew.F(6, 6) = 1.0;
    EXPECT_FALSE(discretize_ins_error_model(
        non_skew, 0.01, ErrorDiscretizationMethod::FastSecondOrder).has_value());
    ImuIncrement bad_inc{};
    bad_inc.start_time = GnssTime::from_gpst_ns(0);
    bad_inc.end_time = GnssTime::from_gpst_ns(10000000LL);
    bad_inc.dt_s = 0.5;
    EXPECT_FALSE(build_ins_discrete_error_model(x0, x0, bad_inc, noise).has_value());
}

}
}
