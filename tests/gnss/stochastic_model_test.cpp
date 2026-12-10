#include "navref/gnss/stochastic_model.hpp"

#include <gtest/gtest.h>
#include <cmath>

namespace navref::gnss {
namespace {

/** @brief Create a valid GPS code with raw tracking metrics.
 * @param signal GPS tracking code. @return Synthetic observation. */
GnssObservation sample(SignalId signal=SignalId::GpsL1Ca) {
    GnssObservation o;
    o.satellite={Constellation::Gps,12};o.signal=signal;
    o.pseudorange_m={22000000.0,MeasurementStatus::Valid,0.7};
    o.cn0_dbhz={45.0,MeasurementStatus::Valid,{}};
    return o;
}

/** @brief Hybrid does not count CN0 and RAWX thermal noise twice. */
TEST(StochasticModel, HybridAndElevation) {
    CodeNoisePolicy p;
    auto o=sample();
    const auto a=evaluate_code_noise(o,1.0,ProductMode::Broadcast,p);
    ASSERT_TRUE(a.terms);EXPECT_NEAR(a.terms->tracking_sigma_m,0.7,1e-12);
    EXPECT_TRUE(a.used_receiver_sigma && a.used_cn0);
    o.cn0_dbhz.value=35.0;
    const auto b=evaluate_code_noise(o,0.3,ProductMode::Broadcast,p);
    ASSERT_TRUE(b.terms);
    EXPECT_NEAR(b.terms->tracking_sigma_m,0.5*std::sqrt(10.0),1e-12);
    EXPECT_GT(b.terms->multipath_sigma_m,a.terms->multipath_sigma_m);
    EXPECT_GT(b.terms->iono_loading_m,a.terms->iono_loading_m);
    EXPECT_EQ(evaluate_code_noise(o,0.01,ProductMode::Broadcast,p).status,CodeNoiseStatus::BelowElevationMask);
    o.cn0_dbhz.status=MeasurementStatus::Missing;
    EXPECT_TRUE(evaluate_code_noise(o,1,ProductMode::Precise,p).terms);
    p.tracking.allow_single_source_hybrid=false;
    EXPECT_EQ(evaluate_code_noise(o,1,ProductMode::Precise,p).status,CodeNoiseStatus::MissingTrackingNoise);
}

/** @brief Same-satellite common error gives explicit L1/L5 covariance; others independent. */
TEST(StochasticModel, CommonSources) {
    CodeNoisePolicy p;
    const auto a=evaluate_code_noise(sample(),0.5,ProductMode::Precise,p);
    const auto b=evaluate_code_noise(sample(SignalId::GpsL5Q),0.5,ProductMode::Precise,p);
    ASSERT_TRUE(a.terms && b.terms);
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    EXPECT_NEAR(b.terms->iono_loading_m,a.terms->iono_loading_m*gamma,1e-12);
    auto other=*a.terms;other.satellite.number=13;
    const auto R=assemble_code_covariance({*a.terms,*b.terms,other});
    ASSERT_TRUE(R);
    const auto& x=*a.terms;const auto& y=*b.terms;
    EXPECT_NEAR((*R)(0,1),x.orbit_clock_loading_m*y.orbit_clock_loading_m+
        x.tropo_loading_m*y.tropo_loading_m+x.iono_loading_m*y.iono_loading_m,1e-12);
    EXPECT_EQ((*R)(0,2),0.0);EXPECT_EQ((*R)(1,2),0.0);
    EXPECT_EQ((*R)(0,1),(*R)(1,0));
    EXPECT_FALSE(assemble_code_covariance({x,x}));
    other.tracking_sigma_m=0;other.multipath_sigma_m=0;other.independent_bias_sigma_m=0;
    EXPECT_FALSE(assemble_code_covariance({other}));
    other.external_independent_sigma_m=2;
    EXPECT_TRUE(assemble_code_covariance({other}));
}

}
}
