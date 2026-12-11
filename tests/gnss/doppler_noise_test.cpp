#include "navref/gnss/doppler_noise.hpp"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>

namespace navref::gnss {
namespace {

/** @brief Build a usable Doppler observation with independent quality metrics.
 * @param signal Exact signal. @return Observation. */
GnssObservation sample(SignalId signal=SignalId::GpsL1Ca) {
    GnssObservation o;
    o.satellite={Constellation::Gps,12};o.signal=signal;
    o.doppler_hz={1200.0,MeasurementStatus::Valid,0.5};
    o.cn0_dbhz={45.0,MeasurementStatus::Valid,{}};
    return o;
}

/** @brief Verify Hz conversion, C/N0 scaling, floor, and missing-metric policy. */
TEST(DopplerNoise, TrackingModes) {
    DopplerNoisePolicy p;
    auto o=sample();
    auto a=evaluate_doppler_noise(o,1.0,ProductMode::Broadcast,{},p);
    ASSERT_TRUE(a.terms);
    EXPECT_NEAR(a.terms->tracking_sigma_mps,0.5*kSpeedOfLightMps/1575420000.0,1e-12);
    EXPECT_TRUE(a.used_receiver_sigma && a.used_cn0);
    EXPECT_EQ(a.dominant_source,TrackingNoiseDominantSource::ReceiverReported);
    o.cn0_dbhz.value=35.0;
    auto b=evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p);
    ASSERT_TRUE(b.terms);
    EXPECT_NEAR(b.terms->tracking_sigma_mps,0.05*std::sqrt(10.0),1e-12);
    EXPECT_EQ(b.dominant_source,TrackingNoiseDominantSource::Cn0Based);
    p.tracking.mode=TrackingNoiseMode::ReceiverReported;
    o.doppler_hz.standard_deviation=0.001;
    b=evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p);
    ASSERT_TRUE(b.terms);EXPECT_EQ(b.terms->tracking_sigma_mps,p.tracking.floor_mps);
    EXPECT_EQ(b.dominant_source,TrackingNoiseDominantSource::Floor);
    EXPECT_FALSE(b.used_cn0);
    o.doppler_hz.standard_deviation.reset();
    EXPECT_EQ(evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p).status,DopplerNoiseStatus::MissingTrackingNoise);
    p.tracking.mode=TrackingNoiseMode::Cn0Based;
    EXPECT_TRUE(evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p).terms);
    p.tracking.mode=TrackingNoiseMode::Hybrid;
    p.tracking.allow_single_source_hybrid=false;
    EXPECT_EQ(evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p).status,DopplerNoiseStatus::MissingTrackingNoise);
    p.tracking.allow_single_source_hybrid=true;
    EXPECT_TRUE(evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p).terms);
    o.cn0_dbhz.status=MeasurementStatus::Missing;
    EXPECT_EQ(evaluate_doppler_noise(o,1.0,ProductMode::Precise,{},p).status,DopplerNoiseStatus::MissingTrackingNoise);
}

/** @brief Verify mapping, exact L5 scaling, signal override and product-specific budgets. */
TEST(DopplerNoise, ElevationAndResidualOverrides) {
    DopplerNoisePolicy p;
    const double e=0.3;
    const auto a=evaluate_doppler_noise(sample(),e,ProductMode::Broadcast,{},p);
    const auto b=evaluate_doppler_noise(sample(SignalId::GpsL5Q),e,ProductMode::Precise,{},p);
    ASSERT_TRUE(a.terms && b.terms);
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    const double thin=1/std::sqrt(1-std::pow(6371000.0/6821000.0*std::cos(e),2));
    EXPECT_NEAR(a.terms->multipath_sigma_mps,0.03/std::sin(e),1e-12);
    EXPECT_NEAR(a.terms->tropo_rate_sigma_mps,0.003/std::sin(e),1e-12);
    EXPECT_NEAR(a.terms->iono_rate_sigma_mps,0.005*thin,1e-12);
    EXPECT_NEAR(b.terms->iono_rate_sigma_mps,gamma*a.terms->iono_rate_sigma_mps,1e-12);
    EXPECT_NEAR(b.terms->tracking_sigma_mps,0.5*kSpeedOfLightMps/1176450000.0,1e-12);
    EXPECT_LT(b.terms->orbit_rate_sigma_mps,a.terms->orbit_rate_sigma_mps);
    EXPECT_LT(b.terms->clock_rate_sigma_mps,a.terms->clock_rate_sigma_mps);
    EXPECT_EQ(evaluate_doppler_noise(sample(),0.01,ProductMode::Broadcast,{},p).status,DopplerNoiseStatus::BelowElevationMask);
    p.signal_tracking[SignalId::GpsL5I].floor_mps=0.4;
    p.multipath_mapping=ElevationMapping::Constant;
    DopplerCorrectionContext c;
    c.slant_tropo_rate_sigma_mps=0.02;c.slant_iono_l1_rate_sigma_mps=0.04;
    c.orbit_rate_sigma_mps=0.03;c.clock_rate_sigma_mps=0.0;
    c.other_independent_rate_sigma_mps=0.07;
    const auto r=evaluate_doppler_noise(sample(SignalId::GpsL5I),e,ProductMode::Precise,c,p);
    ASSERT_TRUE(r.terms);
    EXPECT_EQ(r.terms->tracking_sigma_mps,0.4);
    EXPECT_EQ(r.terms->multipath_sigma_mps,0.03);
    EXPECT_EQ(r.terms->tropo_rate_sigma_mps,0.02);
    EXPECT_NEAR(r.terms->iono_rate_sigma_mps,0.04*gamma,1e-12);
    EXPECT_EQ(r.terms->orbit_rate_sigma_mps,0.03);
    EXPECT_EQ(r.terms->clock_rate_sigma_mps,0.0);
    EXPECT_EQ(r.terms->other_independent_rate_sigma_mps,0.07);
}

/** @brief Verify total sigma limits and invalid budgets. */
TEST(DopplerNoise, SigmaBounds) {
    DopplerNoisePolicy p;
    DopplerNoiseTerms a{{Constellation::Gps,1},SignalId::GpsL1Ca,0.03,0.04};
    auto r=bound_doppler_noise(a,p);
    ASSERT_TRUE(r.sigma_mps);EXPECT_NEAR(*r.sigma_mps,0.05,1e-12);
    a.tracking_sigma_mps=0.001;a.multipath_sigma_mps=0;
    r=bound_doppler_noise(a,p);
    EXPECT_EQ(r.raw_sigma_mps,0.001);EXPECT_EQ(r.sigma_mps,0.02);
    a.tracking_sigma_mps=1;
    EXPECT_EQ(bound_doppler_noise(a,p).sigma_mps,1.0);
    a.tracking_sigma_mps=1.01;
    EXPECT_EQ(bound_doppler_noise(a,p).status,DopplerNoiseStatus::AboveSigmaLimit);
    a.tracking_sigma_mps=1e155;
    EXPECT_EQ(bound_doppler_noise(a,p).status,DopplerNoiseStatus::AboveSigmaLimit);
    a.tracking_sigma_mps=std::numeric_limits<double>::infinity();
    EXPECT_FALSE(bound_doppler_noise(a,p).sigma_mps);
    a.tracking_sigma_mps=0;
    EXPECT_FALSE(bound_doppler_noise(a,p).sigma_mps);
    p.signal_tracking[SignalId::GpsL5Q].floor_mps=-1;
    EXPECT_FALSE(valid_doppler_noise_policy(p));
    DopplerCorrectionContext invalid;invalid.slant_iono_l1_rate_sigma_mps=-1;
    EXPECT_EQ(evaluate_doppler_noise(sample(),1.0,ProductMode::Precise,invalid).status,DopplerNoiseStatus::InvalidInput);
}

}
}
