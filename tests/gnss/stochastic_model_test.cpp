#include "navref/gnss/stochastic_model.hpp"

#include <gtest/gtest.h>
#include <cmath>

namespace navref::gnss {
namespace {

const CodeCorrectionContext kIndependent{IonosphereCorrectionSource::ExternalIndependent,"gim-test","tropo-test"};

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
    const auto a=evaluate_code_noise(o,1.0,ProductMode::Broadcast,kIndependent,p);
    ASSERT_TRUE(a.terms);EXPECT_NEAR(a.terms->tracking_sigma_m,0.7,1e-12);
    EXPECT_TRUE(a.used_receiver_sigma && a.used_cn0);
    EXPECT_EQ(a.dominant_source,TrackingNoiseDominantSource::ReceiverReported);
    o.cn0_dbhz.value=35.0;
    const auto b=evaluate_code_noise(o,0.3,ProductMode::Broadcast,kIndependent,p);
    ASSERT_TRUE(b.terms);
    EXPECT_NEAR(b.terms->tracking_sigma_m,0.5*std::sqrt(10.0),1e-12);
    EXPECT_EQ(b.dominant_source,TrackingNoiseDominantSource::Cn0Based);
    EXPECT_GT(b.terms->multipath_sigma_m,a.terms->multipath_sigma_m);
    EXPECT_GT(b.terms->iono_loading_m,a.terms->iono_loading_m);
    EXPECT_EQ(evaluate_code_noise(o,0.01,ProductMode::Broadcast,kIndependent,p).status,CodeNoiseStatus::BelowElevationMask);
    o.cn0_dbhz.status=MeasurementStatus::Missing;
    EXPECT_TRUE(evaluate_code_noise(o,1,ProductMode::Precise,kIndependent,p).terms);
    p.tracking.allow_single_source_hybrid=false;
    EXPECT_EQ(evaluate_code_noise(o,1,ProductMode::Precise,kIndependent,p).status,CodeNoiseStatus::MissingTrackingNoise);
}

/** @brief L5 code sigma is much smaller than L1 at the same CN0 and elevation. */
TEST(StochasticModel, L5SigmaMuchSmallerThanL1) {
    CodeNoisePolicy p;
    p.tracking.mode=TrackingNoiseMode::Cn0Based;
    auto l1=sample();
    auto l5=sample(SignalId::GpsL5Q);
    l1.pseudorange_m.standard_deviation.reset();
    l5.pseudorange_m.standard_deviation.reset();
    const auto a=evaluate_code_noise(l1,0.7,ProductMode::Broadcast,kIndependent,p);
    const auto b=evaluate_code_noise(l5,0.7,ProductMode::Broadcast,kIndependent,p);
    ASSERT_TRUE(a.terms && b.terms);
    EXPECT_LT(b.terms->tracking_sigma_m,0.2*a.terms->tracking_sigma_m);
    EXPECT_LT(b.terms->multipath_sigma_m,0.2*a.terms->multipath_sigma_m);
    const double sigma_l1=std::hypot(a.terms->tracking_sigma_m,a.terms->multipath_sigma_m);
    const double sigma_l5=std::hypot(b.terms->tracking_sigma_m,b.terms->multipath_sigma_m);
    EXPECT_LT(sigma_l5,0.25*sigma_l1);
}

/** @brief Urban multipath weighting follows CN0 more strongly than elevation. */
TEST(StochasticModel, Cn0DominatesMultipathOverElevation) {
    CodeNoisePolicy p;
    auto high=sample();
    high.pseudorange_m.standard_deviation.reset();
    p.tracking.mode=TrackingNoiseMode::Cn0Based;
    const auto zenith=evaluate_code_noise(high,1.2,ProductMode::Broadcast,kIndependent,p);
    auto low_elev=high;
    const auto low=evaluate_code_noise(low_elev,0.26,ProductMode::Broadcast,kIndependent,p);
    auto weak=high;
    weak.cn0_dbhz.value=30.0;
    const auto cn0=evaluate_code_noise(weak,1.2,ProductMode::Broadcast,kIndependent,p);
    ASSERT_TRUE(zenith.terms && low.terms && cn0.terms);
    EXPECT_LT(low.terms->multipath_sigma_m/zenith.terms->multipath_sigma_m,2.5);
    EXPECT_GT(cn0.terms->multipath_sigma_m/zenith.terms->multipath_sigma_m,10.0);
}

/** @brief Same-satellite common error gives explicit L1/L5 covariance; others independent. */
TEST(StochasticModel, CommonSources) {
    CodeNoisePolicy p;
    const auto a=evaluate_code_noise(sample(),0.5,ProductMode::Precise,kIndependent,p);
    const auto b=evaluate_code_noise(sample(SignalId::GpsL5Q),0.5,ProductMode::Precise,kIndependent,p);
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

/** @brief Reject unsupported endogenous ionosphere corrections and verify source-specific overrides. */
TEST(StochasticModel, IonosphereProvenanceAndIndependentMappings) {
    auto c=kIndependent;
    auto p=CodeNoisePolicy{};
    const auto o=sample();
    constexpr double e=0.08726646259971647;
    auto a=evaluate_code_noise(o,e,ProductMode::Precise,c,p);
    ASSERT_TRUE(a.terms);
    const double thin=1/std::sqrt(1-std::pow(6371000.0/6821000.0*std::cos(e),2));
    EXPECT_NEAR(a.terms->iono_loading_m,0.5*thin,1e-12);
    EXPECT_NEAR(a.terms->tropo_loading_m,0.15/std::sin(e),1e-12);
    p.iono_mapping=ElevationMapping::Constant;
    a=evaluate_code_noise(o,e,ProductMode::Precise,c,p);
    ASSERT_TRUE(a.terms);EXPECT_NEAR(a.terms->iono_loading_m,0.5,1e-12);
    c.slant_iono_l1_sigma_m=0.8;c.slant_tropo_sigma_m=0.2;
    c.orbit_clock_sigma_m=0.4;c.satellite_bias_sigma_m=0.05;
    a=evaluate_code_noise(o,e,ProductMode::Broadcast,c,p);
    ASSERT_TRUE(a.terms);EXPECT_NEAR(a.terms->iono_loading_m,0.8,1e-12);
    EXPECT_NEAR(a.terms->tropo_loading_m,0.2,1e-12);
    EXPECT_NEAR(a.terms->orbit_clock_loading_m,0.4,1e-12);
    EXPECT_NEAR(a.terms->independent_bias_sigma_m,0.05,1e-12);
    c.ionosphere_source=IonosphereCorrectionSource::ExplicitlyNeglected;
    c.slant_iono_l1_sigma_m.reset();
    EXPECT_EQ(evaluate_code_noise(o,e,ProductMode::Precise,c,p).status,
        CodeNoiseStatus::UnsupportedCorrectionProvenance);
    c.slant_iono_l1_sigma_m=10;
    EXPECT_TRUE(evaluate_code_noise(o,e,ProductMode::Precise,c,p).terms);
    for(auto source:{IonosphereCorrectionSource::SameEpochCodeDerived,IonosphereCorrectionSource::JointlyEstimated,
                     IonosphereCorrectionSource::FilteredDualFrequency}) {
        c.ionosphere_source=source;
        EXPECT_EQ(evaluate_code_noise(o,e,ProductMode::Precise,c,p).status,
            CodeNoiseStatus::UnsupportedCorrectionProvenance);
    }
    c={};
    EXPECT_EQ(evaluate_code_noise(o,e,ProductMode::Precise,c,p).status,CodeNoiseStatus::Success);
}

/** @brief Receiver calibration residual is shared across satellites, not independent row noise. */
TEST(StochasticModel, ReceiverBiasCommonSource) {
    CodeNoiseTerms a{{Constellation::Gps,1},SignalId::GpsL5Q,1,0,0,0,0,0,0,0.5};
    auto b=a;b.satellite.number=2;
    auto c=b;c.signal=SignalId::GpsL1Ca;c.receiver_bias_loading_m=0;
    const auto R=assemble_code_covariance({a,b,c});
    ASSERT_TRUE(R);EXPECT_NEAR((*R)(0,1),0.25,1e-12);
    EXPECT_NEAR((*R)(0,0),1.25,1e-12);EXPECT_EQ((*R)(0,2),0.0);
}

/** @brief GF current-code noise is propagated, not counted as independent twice. */
TEST(StochasticModel, FilteredIonosphereMatchedPair) {
    const double k=kGpsL1L5Kappa,g=0.1/k;
    const double P=0.2+g*g*5;
    const FilteredIonosphereCoupling coupling{"rover",{Constellation::Gps,1},SignalId::GpsL5Q,
        GnssTime::from_week_tow(2400,0),1,5,P,g,false,5.0};
    CodeNoiseTerms a{coupling.satellite,SignalId::GpsL1Ca,1,0,0,2,0,0};
    CodeNoiseTerms b{coupling.satellite,SignalId::GpsL5Q,2,0,0,2,0,0};
    a.filtered_ionosphere=coupling;b.filtered_ionosphere=coupling;
    std::vector<IonosphereCovarianceDiagnostic> diagnostics;
    const auto R=assemble_code_covariance({a,b},&diagnostics);
    ASSERT_TRUE(R);ASSERT_EQ(diagnostics.size(),1u);
    EXPECT_EQ(diagnostics[0].method,IonosphereCovarianceMethod::MatchedPairPropagation);
    Eigen::Matrix2d raw;raw<<5,4,4,8;
    const Eigen::Vector2d gamma(1,kGpsL1L5Gamma),d(-1,1);
    const Eigen::Matrix2d T=Eigen::Matrix2d::Identity()-gamma*g*d.transpose();
    const Eigen::Matrix2d expected=T*raw*T.transpose()+0.2*gamma*gamma.transpose();
    EXPECT_TRUE(R->isApprox(expected,1e-12));
    const auto one=assemble_code_covariance({a},&diagnostics);
    ASSERT_TRUE(one);EXPECT_EQ(diagnostics[0].method,IonosphereCovarianceMethod::MissingPairBound);
    EXPECT_GE((*one)(0,0),expected(0,0));
    // Re-anchor with GF code alone: two corrected observations contain one code combination.
    a.filtered_ionosphere->current_code_sensitivity=1/k;
    a.filtered_ionosphere->posterior_variance_m2=5/(k*k);
    a.filtered_ionosphere->initialized_this_epoch=true;
    b.filtered_ionosphere=a.filtered_ionosphere;
    const auto singular=assemble_code_covariance({a,b});
    ASSERT_TRUE(singular);
    EXPECT_NEAR((*singular)(0,0),(*singular)(1,1),1e-10);
    EXPECT_NEAR((*singular)(0,0),(*singular)(0,1),1e-10);
    b.filtered_ionosphere->arc_id=2;
    EXPECT_FALSE(assemble_code_covariance({a,b}));
}

}
}
