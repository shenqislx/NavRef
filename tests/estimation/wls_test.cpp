#include "navref/estimation/wls.hpp"

#include <gtest/gtest.h>
#include <cmath>

namespace navref::estimation {

/** @brief Independent unequal variances produce the analytic weighted mean and covariance. */
TEST(Wls, WeightedMean) {
    Eigen::MatrixXd H=Eigen::MatrixXd::Ones(2,1);
    Eigen::VectorXd y(2),sigma(2);
    y<<2,7;sigma<<1,2;
    const auto r=solve_wls(H,y,sigma);
    ASSERT_EQ(r.status,WlsStatus::Success);
    ASSERT_TRUE(r.increment && r.covariance);
    EXPECT_NEAR((*r.increment)(0),3,1e-12);
    EXPECT_NEAR((*r.covariance)(0,0),0.8,1e-12);
}

/** @brief Reject exact rank deficiency and near-singular but full-rank systems. */
TEST(Wls, RankAndCondition) {
    Eigen::MatrixXd H(2,2);H<<1,1,1,1;
    Eigen::VectorXd y=Eigen::VectorXd::Ones(2);
    EXPECT_EQ(solve_wls(H,y,y).status,WlsStatus::RankDeficient);
    H<<1,0,0,1e-9;
    const auto r=solve_wls(H,y,y);
    EXPECT_EQ(r.status,WlsStatus::IllConditioned);
    EXPECT_EQ(r.rank,2);
    EXPECT_FALSE(r.increment || r.covariance);
    y(0)=0;
    EXPECT_EQ(solve_wls(H,y,y).status,WlsStatus::InvalidInput);
}

/** @brief A common sigma scaling preserves the estimate and scales covariance quadratically. */
TEST(Wls, WeightScalingAndPermutation) {
    Eigen::MatrixXd H(3,2);H<<1,0,0,1,1,1;
    Eigen::VectorXd y(3),sigma(3);y<<2,4,7;sigma<<1,2,3;
    const auto a=solve_wls(H,y,sigma);
    const Eigen::VectorXd doubled=2*sigma;
    const auto b=solve_wls(H,y,doubled);
    ASSERT_TRUE(a.increment && a.covariance && b.increment && b.covariance);
    EXPECT_TRUE(a.increment->isApprox(*b.increment,1e-12));
    EXPECT_TRUE(b.covariance->isApprox(4* *a.covariance,1e-12));
    ASSERT_TRUE(a.covariance_factor);
    EXPECT_TRUE(a.covariance->isApprox(*a.covariance_factor*a.covariance_factor->transpose(),1e-12));
    const Eigen::MatrixXd reversed=H.colwise().reverse();
    const Eigen::VectorXd yr=y.reverse(),sr=sigma.reverse();
    const auto c=solve_wls(reversed,yr,sr);
    ASSERT_TRUE(c.increment && c.covariance);
    EXPECT_TRUE(c.increment->isApprox(*a.increment,1e-12));
    EXPECT_TRUE(c.covariance->isApprox(*a.covariance,1e-12));
}

/** @brief Underdetermined problems never emit a full state covariance. */
TEST(Wls, UnderdeterminedSystem) {
    Eigen::MatrixXd H(1,2);H<<1,2;
    Eigen::VectorXd y=Eigen::VectorXd::Ones(1);
    const auto r=solve_wls(H,y,y);
    EXPECT_EQ(r.status,WlsStatus::RankDeficient);
    EXPECT_FALSE(r.increment || r.covariance);
}

/** @brief Correlated repeated measurement has the analytic variance of its mean. */
TEST(Wls, CorrelatedMean) {
    Eigen::MatrixXd H=Eigen::MatrixXd::Ones(2,1);
    Eigen::VectorXd y(2);y<<2,6;
    Eigen::MatrixXd R(2,2);R<<4,3.2,3.2,4;
    const auto r=solve_wls_covariance(H,y,R);
    ASSERT_EQ(r.status,WlsStatus::Success);
    ASSERT_TRUE(r.increment && r.covariance);
    EXPECT_NEAR((*r.increment)(0),4.0,1e-12);
    EXPECT_NEAR((*r.covariance)(0,0),3.6,1e-12);
    R(1,0)=0;
    EXPECT_EQ(solve_wls_covariance(H,y,R).status,WlsStatus::InvalidCovariance);
    R<<4,4,4,4;
    EXPECT_EQ(solve_wls_covariance(H,y,R).status,WlsStatus::InvalidCovariance);
    R<<4,5,5,4;
    EXPECT_EQ(solve_wls_covariance(H,y,R).status,WlsStatus::InvalidCovariance);
}

/** @brief Diagonal full covariance reproduces sigma-based WLS. */
TEST(Wls, DiagonalCovarianceEquivalence) {
    Eigen::MatrixXd H(3,2);H<<1,0,0,1,1,1;
    Eigen::VectorXd y(3),sigma(3);y<<2,4,7;sigma<<1,2,3;
    const Eigen::MatrixXd R=sigma.array().square().matrix().asDiagonal();
    const auto a=solve_wls(H,y,sigma);
    const auto b=solve_wls_covariance(H,y,R);
    ASSERT_TRUE(a.increment && b.increment && a.covariance && b.covariance);
    EXPECT_TRUE(a.increment->isApprox(*b.increment,1e-12));
    EXPECT_TRUE(a.covariance->isApprox(*b.covariance,1e-12));
}
/** @brief Scaling must not turn exact singularity into a valid covariance. */
TEST(Wls, ScaledSingularCovariance) {
    Eigen::MatrixXd R(2,2);R<<2,30,30,450;
    EXPECT_FALSE(make_measurement_whitening(R));
    R<<1,1-1e-14,1-1e-14,1;
    EXPECT_FALSE(make_measurement_whitening(R));
    R<<1,1-1e-8,1-1e-8,1;
    EXPECT_TRUE(make_measurement_whitening(R));
    CovariancePolicy p;p.max_condition_number=1e6;
    EXPECT_FALSE(make_measurement_whitening(R,p));
}

/** @brief Unequal variance correlation changes both estimate and covariance. */
TEST(Wls, CorrelatedUnequalVariance) {
    Eigen::MatrixXd H=Eigen::MatrixXd::Ones(2,1);
    Eigen::VectorXd y(2);y<<2,6;
    Eigen::MatrixXd R(2,2);R<<4,3,3,9;
    const auto r=solve_wls_covariance(H,y,R);
    ASSERT_TRUE(r.increment && r.covariance);
    EXPECT_NEAR((*r.increment)(0),18.0/7.0,1e-12);
    EXPECT_NEAR((*r.covariance)(0,0),27.0/7.0,1e-12);
    const Eigen::VectorXd sig=R.diagonal().cwiseSqrt();
    const auto diag=solve_wls(H,y,sig);
    ASSERT_TRUE(diag.increment);
    EXPECT_NEAR((*diag.increment)(0),42.0/13.0,1e-12);
}

/** @brief Interleaved correlated blocks and singletons preserve row order and metric. */
TEST(Wls, CorrelatedPermutationAndBlocks) {
    Eigen::MatrixXd R=Eigen::MatrixXd::Zero(5,5);
    R.diagonal()<<4,9,16,25,36;
    R(0,3)=R(3,0)=2;R(1,4)=R(4,1)=-3;
    const auto w=make_measurement_whitening(R);
    ASSERT_TRUE(w);EXPECT_EQ(w->block_count(),3u);
    const auto L=w->dense_factor();
    EXPECT_TRUE((L*L.transpose()).isApprox(R,1e-12));
    Eigen::MatrixXd H(5,2);H<<1,0,0,1,1,1,2,1,1,2;
    Eigen::VectorXd y(5);y<<2,6,3,-1,7;
    const auto a=solve_wls_covariance(H,y,R);
    const Eigen::MatrixXd Hr=H.colwise().reverse();
    const Eigen::VectorXd yr=y.reverse();
    const Eigen::MatrixXd Rr=R.colwise().reverse().rowwise().reverse();
    const auto b=solve_wls_covariance(Hr,yr,Rr);
    ASSERT_TRUE(a.increment && b.increment && a.covariance && b.covariance);
    EXPECT_TRUE(a.increment->isApprox(*b.increment,1e-12));
    EXPECT_TRUE(a.covariance->isApprox(*b.covariance,1e-12));
    const Eigen::MatrixXd I=Eigen::MatrixXd::Identity(5,5);
    const auto W=w->apply_matrix(I);ASSERT_TRUE(W);
    EXPECT_TRUE((*W*R*W->transpose()).isApprox(I,1e-12));
}
}
