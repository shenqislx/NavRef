#include "navref/estimation/wls.hpp"

#include <gtest/gtest.h>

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

}
