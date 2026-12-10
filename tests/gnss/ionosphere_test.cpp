#include "navref/gnss/ionosphere.hpp"
#include "navref/math/numerical.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace navref::gnss {
namespace {

constexpr SatelliteId kSatellite{Constellation::Gps, 12};

/** @brief Construct a simultaneous synthetic GPS L1/L5 pair.
 * @param second Seconds since fixture epoch. @param delay L1 ionosphere in meters.
 * @param offset GF phase offset in meters. @return Raw receiver epoch. */
GnssEpoch epoch(int second, double delay = 5.0, double offset = 3.0) {
    GnssEpoch e;
    e.receiver_id = "rover";
    e.measurement_time.gpst = GnssTime::from_week_tow(2400,
        static_cast<std::int64_t>(second) * kNanosecondsPerSecond);
    e.measurement_time.quality = SyncQuality::Calibrated;
    e.measurement_time.clock_domain = "rover-clock";
    e.measurement_time.clock_segment = 1;
    e.source.source_id = "fixture";
    GnssObservation l1;
    l1.satellite = kSatellite;
    l1.signal = SignalId::GpsL1Ca;
    l1.pseudorange_m = {22000000.0, MeasurementStatus::Valid, std::nullopt};
    l1.carrier_phase_cycles = {21000000.0 / *wavelength_m(l1.signal),
        MeasurementStatus::Valid, std::nullopt};
    l1.tracking.half_cycle_resolved = true;
    l1.tracking.half_cycle_subtracted = false;
    l1.tracking.lock_time_s = 10.0 + second;
    l1.source.source_id = "l1";
    auto l5 = l1;
    l5.signal = SignalId::GpsL5Q;
    l5.pseudorange_m.value = 22000000.0 + kGpsL1L5Kappa*delay + 2.0;
    l5.carrier_phase_cycles.value =
        (21000000.0 - kGpsL1L5Kappa*delay - offset) / *wavelength_m(l5.signal);
    l5.source.source_id = "l5q";
    e.observations = {l1, l5};
    return e;
}

/** @brief Form the exact supported GF pair. @param e Raw epoch.
 * @return Pair with explicit health. */
GeometryFreeEpoch gf(const GnssEpoch& e) {
    return make_geometry_free_epoch(e, kSatellite, SignalId::GpsL5Q, SignalHealth::Healthy);
}

/** @brief Construct explicit fixture noise/dynamics. @return Filter policy. */
IonospherePolicy policy() {
    return {1.0, 1e-6, 0.04, 1e-8, 5.0, 5.0};
}

/** @brief Construct a same-epoch external slant prior.
 * @param second Epoch seconds. @param delay L1 delay. @param variance Delay variance.
 * @param source Source identity. @return Bound prior. */
SlantIonospherePrior prior_at(int second, double delay = 5, double variance = 4,
                              const std::string& source = "gim") {
    return {"rover", kSatellite, *epoch(second).measurement_time.gpst,
            delay, variance, source};
}

/** @brief Construct a complete fixture GF code calibration.
 * @param satellite_bias Satellite P5-P1 bias. @param receiver_bias Receiver P5-P1 bias.
 * @param source Source identity. @return Pair-bound calibration. */
GfCodeCalibration calibration(double satellite_bias = 1.5, double receiver_bias = 0.5,
                               const std::string& source = "calibration") {
    return {"rover", kSatellite, SignalId::GpsL5Q, *epoch(0).measurement_time.gpst,
            *epoch(100).measurement_time.gpst, GfCodeBiasConvention::RawP5MinusP1,
            satellite_bias, receiver_bias, source};
}

/** @brief Create the fixture filter. @return Owning independent filter. */
IonosphereFilter filter() {
    return IonosphereFilter("rover", kSatellite, SignalId::GpsL5Q, policy());
}

/** @brief Verify GF signs, frequency scaling and observation provenance. */
TEST(GeometryFree, PairAndSigns) {
    const auto g = gf(epoch(0));
    ASSERT_TRUE(g.code_51_m && g.phase_15_m);
    EXPECT_NEAR(*g.code_51_m, kGpsL1L5Kappa*5+2, 1e-8);
    EXPECT_NEAR(*g.phase_15_m, kGpsL1L5Kappa*5+3, 1e-8);
    EXPECT_EQ(g.status, GfStatus::Ready);
    EXPECT_EQ(g.receiver_id, "rover");
    EXPECT_EQ(g.satellite, kSatellite);
    ASSERT_TRUE(g.l1_source && g.l5_source);
    EXPECT_EQ(g.l1_source->source_id, "l1");
    EXPECT_EQ(g.l5_source->source_id, "l5q");
    auto e = epoch(1);
    e.observations[1].signal = SignalId::GpsL5I;
    EXPECT_EQ(gf(e).status, GfStatus::MissingPair);
    EXPECT_EQ(make_geometry_free_epoch(e,kSatellite,SignalId::GpsL5Q,
        SignalHealth::Unknown).status, GfStatus::UnknownHealth);
}

/** @brief Verify independent code/phase validity, strict time and duplicate pairing. */
TEST(GeometryFree, ValidityAndTime) {
    auto e = epoch(0);
    e.observations[0].pseudorange_m.status = MeasurementStatus::Invalid;
    EXPECT_FALSE(gf(e).code_51_m);
    EXPECT_TRUE(gf(e).phase_15_m);
    e = epoch(0);
    e.observations[1].tracking.half_cycle_resolved = false;
    EXPECT_TRUE(gf(e).code_51_m);
    EXPECT_FALSE(gf(e).phase_15_m);
    e = epoch(0);
    e.observations[1].tracking.cycle_slip = true;
    EXPECT_FALSE(gf(e).phase_15_m);
    e = epoch(0);
    e.measurement_time.quality = SyncQuality::Approximate;
    EXPECT_THROW(static_cast<void>(gf(e)), std::invalid_argument);
    EXPECT_TRUE(make_geometry_free_epoch(e,kSatellite,SignalId::GpsL5Q,
        SignalHealth::Healthy,true).phase_15_m);
    e = epoch(0);
    e.observations.push_back(e.observations[0]);
    EXPECT_THROW(static_cast<void>(gf(e)), std::invalid_argument);
}

/** @brief Verify absence of an absolute anchor and correlated initialization. */
TEST(IonosphereFilter, AnchorAndCovariance) {
    auto f = filter();
    const auto missing = f.process_epoch(gf(epoch(0)));
    EXPECT_EQ(missing.status,IonosphereStatus::AwaitingAnchor);
    EXPECT_FALSE(missing.estimate);
    const auto r = f.process_epoch(gf(epoch(1)),calibration(1.5,0.5,"cal"),
                                   prior_at(1,5,4,"final-gim"));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,missing.arc_id);
    EXPECT_EQ(r.estimate->anchor,IonosphereAnchor::ExternalPrior);
    EXPECT_EQ(r.estimate->anchor_source,"final-gim");
    EXPECT_FALSE(r.estimate->code_source);
    EXPECT_DOUBLE_EQ(r.estimate->delay_l1_m,5);
    EXPECT_NEAR(r.estimate->phase_offset_m,3,1e-8);
    EXPECT_DOUBLE_EQ(r.estimate->covariance(0,0),4);
    EXPECT_NEAR(r.estimate->covariance(0,2),-4*kGpsL1L5Kappa,1e-14);
    EXPECT_NEAR(r.estimate->covariance(2,2),1e-6+4*kGpsL1L5Kappa*kGpsL1L5Kappa,1e-14);
    EXPECT_DOUBLE_EQ(r.estimate->covariance(0,2),r.estimate->covariance(2,0));
}

/** @brief Track delay and rate from phase while preserving the anchor's absolute uncertainty. */
TEST(IonosphereFilter, PhaseOnlyForward) {
    auto f = filter();
    const auto initial = f.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0));
    ASSERT_TRUE(initial.estimate);
    for (int i=1;i<=20;++i) {
        auto e = epoch(i,5+0.02*i);
        e.observations[1].pseudorange_m.status = MeasurementStatus::Invalid;
        const auto r = f.process_epoch(gf(e),std::nullopt,prior_at(i,50,0.01,"ignored"));
        ASSERT_TRUE(r.estimate);
        EXPECT_EQ(r.arc_id,initial.arc_id);
        EXPECT_EQ(r.estimate->anchor_source,"gim");
        EXPECT_FALSE(r.estimate->code_source);
        EXPECT_NEAR(r.estimate->delay_l1_m,5+0.02*i,0.002);
        EXPECT_NEAR(r.estimate->rate_l1_mps,0.02,0.001);
        EXPECT_GE(r.estimate->covariance(0,0),4-1e-10);
        EXPECT_TRUE(r.estimate->covariance.isApprox(r.estimate->covariance.transpose(),1e-12));
    }
}

/** @brief Use calibrated code without GIM; uncalibrated code cannot shift the solution. */
TEST(IonosphereFilter, CalibratedCode) {
    auto f = filter();
    const auto cal = calibration();
    const auto a = f.process_epoch(gf(epoch(0)),cal);
    ASSERT_TRUE(a.estimate);
    EXPECT_EQ(a.estimate->anchor,IonosphereAnchor::CalibratedCode);
    EXPECT_EQ(a.estimate->code_source,"calibration");
    EXPECT_NEAR(a.estimate->delay_l1_m,5,1e-8);
    EXPECT_NEAR(a.estimate->covariance(0,0),1/(kGpsL1L5Kappa*kGpsL1L5Kappa),1e-12);
    auto e = epoch(1);
    *e.observations[1].pseudorange_m.value += 1000;
    const auto b = f.process_epoch(gf(e));
    ASSERT_TRUE(b.estimate);
    EXPECT_NEAR(b.estimate->delay_l1_m,5,1e-7);
    EXPECT_FALSE(b.estimate->code_source);
    const auto c = f.process_epoch(gf(epoch(2)),cal);
    ASSERT_TRUE(c.estimate);
    EXPECT_EQ(c.estimate->code_source,"calibration");
    EXPECT_LT(c.estimate->covariance(0,0),a.estimate->covariance(0,0));
}

/** @brief Reanchor on explicit metadata boundaries and unhealthy signals. */
TEST(IonosphereFilter, ArcBoundaries) {
    auto f = filter();
    auto r = f.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0));
    ASSERT_TRUE(r.estimate);
    auto e = epoch(1);
    e.observations[0].tracking.lock_time_s=0;
    r = f.process_epoch(gf(e));
    EXPECT_EQ(r.arc_id,2u);
    EXPECT_EQ(r.status,IonosphereStatus::AwaitingAnchor);
    r = f.process_epoch(gf(epoch(2)),std::nullopt,prior_at(2));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,2u);
    e=epoch(3);
    e.observations[1].tracking.cycle_slip=true;
    EXPECT_EQ(f.process_epoch(gf(e)).status,IonosphereStatus::NoPhasePair);
    r=f.process_epoch(gf(epoch(4)),std::nullopt,prior_at(4));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,3u);
    e=epoch(5);
    e.receiver_clock_reset=true;
    r=f.process_epoch(gf(e),std::nullopt,prior_at(5));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,4u);
    e=epoch(6);
    e.measurement_time.clock_segment=2;
    r=f.process_epoch(gf(e),std::nullopt,prior_at(6));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,5u);
    e=epoch(12);
    e.measurement_time.clock_segment=2;
    r=f.process_epoch(gf(e),std::nullopt,prior_at(12));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,6u);
    const auto unhealthy=make_geometry_free_epoch(epoch(13),kSatellite,SignalId::GpsL5Q,
        SignalHealth::Unhealthy);
    EXPECT_EQ(f.process_epoch(unhealthy).status,IonosphereStatus::NoPhasePair);
}

/** @brief Validate identity, ordering, policy and numerical-failure recovery. */
TEST(IonosphereFilter, InvalidInputs) {
    auto f=filter();
    EXPECT_EQ(f.process_epoch(gf(epoch(0))).status,IonosphereStatus::AwaitingAnchor);
    EXPECT_THROW(static_cast<void>(f.process_epoch(gf(epoch(0)))),std::invalid_argument);
    auto sample=gf(epoch(1));
    sample.receiver_id="other";
    EXPECT_THROW(static_cast<void>(f.process_epoch(sample)),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(f.process_epoch(gf(epoch(1)),std::nullopt,
        prior_at(1,5,0))),std::invalid_argument);
    const auto huge=std::numeric_limits<double>::max();
    EXPECT_EQ(f.process_epoch(gf(epoch(1)),calibration(-huge,-huge,"overflow")).status,
        IonosphereStatus::NumericalFailure);
    EXPECT_THROW(static_cast<void>(f.process_epoch(gf(epoch(1)))),std::invalid_argument);
    const auto next=f.process_epoch(gf(epoch(2)),std::nullopt,prior_at(2));
    ASSERT_TRUE(next.estimate);
    EXPECT_EQ(next.arc_id,2u);
    auto bad=policy();
    bad.phase_variance_m2=0;
    EXPECT_THROW(static_cast<void>(IonosphereFilter("rover",kSatellite,SignalId::GpsL5Q,bad)),
        std::invalid_argument);
}

/** @brief Detect insufficient lock growth, tolerate saturation and configured quantization. */
TEST(IonosphereFilter, LockTimeGrowthAndSaturation) {
    auto f = filter();
    auto a = gf(epoch(0));
    a.l1_tracking.lock_time_s = 0.2;
    ASSERT_TRUE(f.process_epoch(a,std::nullopt,prior_at(0)).estimate);
    auto b = gf(epoch(1));
    b.l1_tracking.lock_time_s = 0.3;
    const auto lost = f.process_epoch(b);
    EXPECT_EQ(lost.status,IonosphereStatus::AwaitingAnchor);
    EXPECT_EQ(lost.arc_id,2u);
    auto g = filter();
    a = gf(epoch(0));
    a.l1_tracking.lock_time_s = 64.0;
    a.l5_tracking.lock_time_s = 64.5;
    ASSERT_TRUE(g.process_epoch(a,std::nullopt,prior_at(0)).estimate);
    b = gf(epoch(1));
    b.l1_tracking.lock_time_s = 64.5;
    b.l5_tracking.lock_time_s = 64.5;
    const auto saturated = g.process_epoch(b);
    ASSERT_TRUE(saturated.estimate);
    EXPECT_EQ(saturated.arc_id,1u);
    auto c = gf(epoch(2));
    c.l1_tracking.lock_time_s = 64.5;
    c.l5_tracking.lock_time_s = 64.5;
    EXPECT_EQ(g.process_epoch(c).arc_id,1u);
    auto q = filter();
    ASSERT_TRUE(q.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0)).estimate);
    b = gf(epoch(1));
    b.l1_tracking.lock_time_s = 10.999;
    EXPECT_EQ(q.process_epoch(b).arc_id,1u);
    c = gf(epoch(2));
    c.l1_tracking.lock_time_s = -1;
    EXPECT_THROW(static_cast<void>(q.process_epoch(c)),std::invalid_argument);
}

/** @brief Reject code outliers without changing the arc; retire a phase-rejected arc. */
TEST(IonosphereFilter, InnovationGating) {
    auto f = filter();
    const auto cal = calibration();
    ASSERT_TRUE(f.process_epoch(gf(epoch(0)),cal).estimate);
    auto b = gf(epoch(1));
    *b.code_51_m += 100;
    const auto r = f.process_epoch(b,cal);
    ASSERT_TRUE(r.estimate && r.code_innovation && r.phase_innovation);
    EXPECT_EQ(r.code_innovation->status,MeasurementUpdateStatus::Rejected);
    EXPECT_NEAR(r.code_innovation->innovation_m,100,1e-7);
    EXPECT_GT(r.code_innovation->nis,25);
    EXPECT_EQ(r.phase_innovation->status,MeasurementUpdateStatus::Accepted);
    EXPECT_FALSE(r.estimate->code_source);
    EXPECT_NEAR(r.estimate->delay_l1_m,5,1e-7);
    auto c = gf(epoch(2));
    *c.phase_15_m += 1;
    const auto rejected = f.process_epoch(c);
    EXPECT_EQ(rejected.status,IonosphereStatus::PhaseInnovationRejected);
    EXPECT_FALSE(rejected.estimate);
    ASSERT_TRUE(rejected.phase_innovation);
    EXPECT_EQ(rejected.phase_innovation->status,MeasurementUpdateStatus::Rejected);
    EXPECT_GT(rejected.phase_innovation->nis,25);
    EXPECT_EQ(f.process_epoch(gf(epoch(3))).status,IonosphereStatus::AwaitingAnchor);
    const auto resumed = f.process_epoch(gf(epoch(4)),cal);
    ASSERT_TRUE(resumed.estimate);
    EXPECT_EQ(resumed.arc_id,2u);
    EXPECT_NEAR(resumed.estimate->delay_l1_m,5,1e-7);
    auto ungated = policy();
    ungated.code_nis_limit.reset();
    ungated.phase_nis_limit.reset();
    IonosphereFilter u("rover",kSatellite,SignalId::GpsL5Q,ungated);
    ASSERT_TRUE(u.process_epoch(gf(epoch(0)),cal).estimate);
    const auto accepted = u.process_epoch(b,cal);
    ASSERT_TRUE(accepted.estimate && accepted.code_innovation);
    EXPECT_EQ(accepted.code_innovation->status,MeasurementUpdateStatus::Accepted);
}

/** @brief Enforce receiver, satellite, exact code, time interval and raw GF datum. */
TEST(IonosphereFilter, CalibrationAndPriorIdentity) {
    auto f = filter();
    const auto a = gf(epoch(0));
    auto cal = calibration();
    cal.receiver_id = "base";
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    cal = calibration();
    cal.satellite.number = 11;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    cal = calibration();
    cal.l5_signal = SignalId::GpsL5I;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    cal = calibration();
    cal.convention = GfCodeBiasConvention::Unknown;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    cal = calibration();
    cal.valid_from = *epoch(1).measurement_time.gpst;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    cal = calibration();
    cal.valid_until = a.time;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,cal)),std::invalid_argument);
    auto prior = prior_at(0);
    prior.receiver_id = "base";
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,std::nullopt,prior)),std::invalid_argument);
    prior = prior_at(0);
    prior.satellite.number = 11;
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,std::nullopt,prior)),std::invalid_argument);
    EXPECT_THROW(static_cast<void>(f.process_epoch(a,std::nullopt,prior_at(1))),
                 std::invalid_argument);
    EXPECT_TRUE(f.process_epoch(a,calibration()).estimate);
    cal = calibration();
    cal.valid_until = *epoch(1).measurement_time.gpst;
    EXPECT_THROW(static_cast<void>(f.process_epoch(gf(epoch(1)),cal)),std::invalid_argument);
}

/** @brief Apply approximate-time opt-in at both the pairing and filter boundaries. */
TEST(IonosphereFilter, ApproximateTimePolicy) {
    auto f = filter();
    auto sample = gf(epoch(0));
    sample.time_quality = SyncQuality::Approximate;
    EXPECT_THROW(static_cast<void>(f.process_epoch(sample,std::nullopt,prior_at(0))),
                 std::invalid_argument);
    auto p = policy();
    p.allow_approximate_time = true;
    IonosphereFilter allowed("rover",kSatellite,SignalId::GpsL5Q,p);
    EXPECT_TRUE(allowed.process_epoch(sample,std::nullopt,prior_at(0)).estimate);
    const auto later = allowed.process_epoch(gf(epoch(1)),std::nullopt,prior_at(1));
    ASSERT_TRUE(later.estimate);
    EXPECT_EQ(later.arc_id,2u);
}

/** @brief Inspect scaled PSD under strong delay/offset correlation over a complete arc. */
TEST(IonosphereFilter, CovariancePositiveSemidefinite) {
    auto p = policy();
    p.phase_variance_m2 = 1e-10;
    IonosphereFilter f("rover",kSatellite,SignalId::GpsL5Q,p);
    for (int i=0;i<40;++i) {
        const auto r = f.process_epoch(gf(epoch(i)),std::nullopt,
                                       i==0?std::optional<SlantIonospherePrior>(
                                           prior_at(0,5,1e4)):std::nullopt);
        ASSERT_TRUE(r.estimate);
        const Eigen::Matrix3d& covariance = r.estimate->covariance;
        const Eigen::Vector3d sigma = covariance.diagonal().cwiseSqrt();
        ASSERT_TRUE((sigma.array()>0).all());
        const Eigen::MatrixXd normalized =
            sigma.cwiseInverse().asDiagonal()*covariance*sigma.cwiseInverse().asDiagonal();
        const auto diag = inspect_covariance(normalized,1e-12,1e-12);
        EXPECT_TRUE(diag.symmetric);
        EXPECT_TRUE(diag.positive_semidefinite);
        EXPECT_GE(covariance(0,0),1e4-1e-6);
    }
}


/** @brief Compare a skipped packet sequence to explicitly supplied empty epochs. */
TEST(IonosphereFilter, PacketLossEquivalentTimeUpdates) {
    auto direct = filter();
    auto explicit_gaps = filter();
    const auto a = gf(epoch(0));
    const auto first = direct.process_epoch(a,std::nullopt,prior_at(0));
    ASSERT_TRUE(first.estimate);
    ASSERT_TRUE(explicit_gaps.process_epoch(a,std::nullopt,prior_at(0)).estimate);
    for (int i=1;i<=2;++i) {
        auto e = epoch(i);
        e.observations.clear();
        const auto r = explicit_gaps.process_epoch(gf(e),calibration());
        ASSERT_TRUE(r.estimate);
        EXPECT_EQ(r.status,IonosphereStatus::PredictionOnly);
        EXPECT_EQ(r.continuity,TrackingContinuity::Unknown);
        EXPECT_EQ(r.arc_id,1u);
        EXPECT_FALSE(r.code_innovation || r.phase_innovation);
        EXPECT_FALSE(r.estimate->code_source);
        EXPECT_DOUBLE_EQ(r.estimate->phase_offset_m,first.estimate->phase_offset_m);
        const double dt = i;
        Eigen::Matrix3d transition = Eigen::Matrix3d::Identity();
        transition(0,1)=dt;
        Eigen::Matrix3d q = Eigen::Matrix3d::Zero();
        q(0,0)=1e-8*dt*dt*dt/3;
        q(0,1)=q(1,0)=1e-8*dt*dt/2;
        q(1,1)=1e-8*dt;
        const Eigen::Matrix3d expected =
            transition*first.estimate->covariance*transition.transpose()+q;
        EXPECT_TRUE(r.estimate->covariance.isApprox(expected,1e-12));
        EXPECT_EQ(r.estimate->time,*e.measurement_time.gpst);
    }
    const auto b = gf(epoch(3,5.06));
    const auto x = direct.process_epoch(b);
    const auto y = explicit_gaps.process_epoch(b);
    ASSERT_TRUE(x.estimate && y.estimate);
    EXPECT_EQ(x.arc_id,1u);
    EXPECT_EQ(y.arc_id,1u);
    EXPECT_EQ(y.continuity,TrackingContinuity::Continuous);
    EXPECT_EQ(y.arc_break_reason,ArcBreakReason::None);
    EXPECT_NEAR(x.estimate->delay_l1_m,y.estimate->delay_l1_m,1e-10);
    EXPECT_NEAR(x.estimate->rate_l1_mps,y.estimate->rate_l1_mps,1e-10);
    EXPECT_NEAR(x.estimate->phase_offset_m,y.estimate->phase_offset_m,1e-10);
    EXPECT_TRUE(x.estimate->covariance.isApprox(y.estimate->covariance,1e-11));
}

/** @brief Preserve a partially missing pair, and do not update even with usable code only. */
TEST(IonosphereFilter, MissingSatelliteOrPhase) {
    auto f = filter();
    ASSERT_TRUE(f.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0)).estimate);
    auto e = epoch(1);
    e.observations.pop_back();
    const auto partial = gf(e);
    EXPECT_EQ(partial.status,GfStatus::MissingPair);
    EXPECT_TRUE(partial.l1_source);
    EXPECT_FALSE(partial.l5_source);
    auto r = f.process_epoch(partial);
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.status,IonosphereStatus::PredictionOnly);
    e = epoch(2);
    e.observations[1].carrier_phase_cycles.status=MeasurementStatus::Invalid;
    *e.observations[1].pseudorange_m.value+=1000;
    const auto code_only = gf(e);
    ASSERT_TRUE(code_only.code_51_m);
    ASSERT_FALSE(code_only.phase_15_m);
    r = f.process_epoch(code_only,calibration());
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.status,IonosphereStatus::PredictionOnly);
    EXPECT_FALSE(r.code_innovation || r.phase_innovation);
    EXPECT_NEAR(r.estimate->delay_l1_m,5,1e-10);
    e=epoch(3);
    const auto unknown=make_geometry_free_epoch(e,kSatellite,SignalId::GpsL5Q,
        SignalHealth::Unknown);
    r=f.process_epoch(unknown);
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.status,IonosphereStatus::PredictionOnly);
    r=f.process_epoch(gf(epoch(4)));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,1u);
}

/** @brief Recover saturated lock counters across a gap but reject actual reacquisition. */
TEST(IonosphereFilter, SaturatedGapAndReacquisition) {
    auto f = filter();
    auto a=gf(epoch(0));
    a.l1_tracking.lock_time_s=63;
    a.l5_tracking.lock_time_s=64.5;
    ASSERT_TRUE(f.process_epoch(a,std::nullopt,prior_at(0)).estimate);
    auto e=epoch(1);
    e.observations.clear();
    ASSERT_EQ(f.process_epoch(gf(e)).status,IonosphereStatus::PredictionOnly);
    auto b=gf(epoch(3));
    b.l1_tracking.lock_time_s=64.5;
    b.l5_tracking.lock_time_s=64.5;
    const auto recovered=f.process_epoch(b);
    ASSERT_TRUE(recovered.estimate);
    EXPECT_EQ(recovered.arc_id,1u);
    e=epoch(4);
    e.observations.clear();
    ASSERT_EQ(f.process_epoch(gf(e)).status,IonosphereStatus::PredictionOnly);
    auto c=gf(epoch(6));
    c.l1_tracking.lock_time_s=1;
    c.l5_tracking.lock_time_s=64.5;
    const auto lost=f.process_epoch(c);
    EXPECT_EQ(lost.status,IonosphereStatus::AwaitingAnchor);
    EXPECT_EQ(lost.arc_id,2u);
    EXPECT_EQ(lost.continuity,TrackingContinuity::Discontinuous);
    EXPECT_EQ(lost.arc_break_reason,ArcBreakReason::TrackingMetadata);
}

/** @brief Retire immediately on a partial-pair slip or clock reset, even without phase. */
TEST(IonosphereFilter, DiscontinuityDuringGap) {
    auto f=filter();
    ASSERT_TRUE(f.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0)).estimate);
    auto e=epoch(1);
    e.observations[0].tracking.cycle_slip=true;
    e.observations.pop_back();
    auto r=f.process_epoch(gf(e));
    EXPECT_EQ(r.status,IonosphereStatus::NoPhasePair);
    EXPECT_FALSE(r.estimate || r.arc_id);
    EXPECT_EQ(r.arc_break_reason,ArcBreakReason::TrackingMetadata);
    EXPECT_EQ(r.continuity,TrackingContinuity::Discontinuous);
    r=f.process_epoch(gf(epoch(2)),std::nullopt,prior_at(2));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,2u);
    e=epoch(3);
    e.observations.clear();
    e.receiver_clock_reset=true;
    r=f.process_epoch(gf(e));
    EXPECT_FALSE(r.estimate || r.arc_id);
    EXPECT_EQ(r.arc_break_reason,ArcBreakReason::ClockDiscontinuity);
    r=f.process_epoch(gf(epoch(4)),std::nullopt,prior_at(4));
    ASSERT_TRUE(r.estimate);
    EXPECT_EQ(r.arc_id,3u);
    e=epoch(5);
    e.observations[0].tracking.half_cycle_resolved=false;
    r=f.process_epoch(gf(e));
    EXPECT_FALSE(r.estimate);
    EXPECT_EQ(r.arc_break_reason,ArcBreakReason::TrackingMetadata);
}

/** @brief Bound prediction output and arc reuse independently using total phase age. */
TEST(IonosphereFilter, IndependentPredictionAndArcHorizons) {
    auto p=policy();
    p.max_prediction_gap_s=1;
    p.max_phase_gap_s=4;
    IonosphereFilter f("rover",kSatellite,SignalId::GpsL5Q,p);
    auto direct=IonosphereFilter("rover",kSatellite,SignalId::GpsL5Q,p);
    ASSERT_TRUE(f.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0)).estimate);
    ASSERT_TRUE(direct.process_epoch(gf(epoch(0)),std::nullopt,prior_at(0)).estimate);
    for (int i=1;i<=3;++i) {
        auto e=epoch(i);
        e.observations.clear();
        const auto r=f.process_epoch(gf(e));
        EXPECT_EQ(r.status,i==1?IonosphereStatus::PredictionOnly:
            IonosphereStatus::PredictionHorizonExceeded);
        EXPECT_EQ(r.estimate.has_value(),i==1);
        EXPECT_EQ(r.arc_id,1u);
    }
    const auto x=f.process_epoch(gf(epoch(4)));
    const auto y=direct.process_epoch(gf(epoch(4)));
    ASSERT_TRUE(x.estimate && y.estimate);
    EXPECT_EQ(x.arc_id,1u);
    EXPECT_TRUE(x.estimate->covariance.isApprox(y.estimate->covariance,1e-11));
    for (int i=5;i<=9;++i) {
        auto e=epoch(i);
        e.observations.clear();
        const auto r=f.process_epoch(gf(e));
        if (i==9) {
            EXPECT_EQ(r.status,IonosphereStatus::NoPhasePair);
            EXPECT_EQ(r.arc_break_reason,ArcBreakReason::PhaseGapExceeded);
            EXPECT_FALSE(r.arc_id || r.estimate);
        }
    }
    const auto expired=f.process_epoch(gf(epoch(10)));
    EXPECT_EQ(expired.status,IonosphereStatus::AwaitingAnchor);
    EXPECT_EQ(expired.arc_id,2u);
    const auto direct_expired=direct.process_epoch(gf(epoch(10)));
    EXPECT_EQ(direct_expired.status,IonosphereStatus::AwaitingAnchor);
    EXPECT_EQ(direct_expired.arc_break_reason,ArcBreakReason::PhaseGapExceeded);
    EXPECT_EQ(direct_expired.arc_id,2u);
    p.max_prediction_gap_s=0;
    EXPECT_THROW(static_cast<void>(IonosphereFilter("rover",kSatellite,SignalId::GpsL5Q,p)),
        std::invalid_argument);
    p=policy();
    p.max_phase_gap_s=0;
    EXPECT_THROW(static_cast<void>(IonosphereFilter("rover",kSatellite,SignalId::GpsL5Q,p)),
        std::invalid_argument);
}

/** @brief Never invent an initial state during missing data or bypass phase gating on recovery. */
TEST(IonosphereFilter, MissingBeforeAnchorAndRecoveryGate) {
    auto f=filter();
    auto e=epoch(0);
    e.observations.clear();
    auto r=f.process_epoch(gf(e),std::nullopt,prior_at(0));
    EXPECT_EQ(r.status,IonosphereStatus::NoPhasePair);
    EXPECT_FALSE(r.arc_id || r.estimate);
    r=f.process_epoch(gf(epoch(1)),std::nullopt,prior_at(1));
    ASSERT_TRUE(r.estimate);
    ASSERT_TRUE(f.process_epoch(gf(epoch(2))).estimate);
    e=epoch(3);
    e.observations.clear();
    ASSERT_EQ(f.process_epoch(gf(e)).status,IonosphereStatus::PredictionOnly);
    auto b=gf(epoch(4));
    *b.phase_15_m+=100;
    r=f.process_epoch(b);
    EXPECT_EQ(r.status,IonosphereStatus::PhaseInnovationRejected);
    EXPECT_EQ(r.arc_break_reason,ArcBreakReason::PhaseInnovationRejected);
    EXPECT_FALSE(r.estimate);
    ASSERT_TRUE(r.phase_innovation);
    EXPECT_EQ(r.phase_innovation->status,MeasurementUpdateStatus::Rejected);
    EXPECT_EQ(f.process_epoch(gf(epoch(5))).status,IonosphereStatus::AwaitingAnchor);
}


/** @brief Report the actual conditional derivative after both KF updates. */
TEST(IonosphereFilter, CurrentCodeSensitivity) {
    auto f=filter(),perturbed=filter();
    const auto cal=calibration();
    const auto a=f.process_epoch(gf(epoch(0)),cal);
    ASSERT_TRUE(a.estimate);
    EXPECT_TRUE(a.estimate->initialized_this_epoch);
    EXPECT_NEAR(a.estimate->current_code_sensitivity,1/kGpsL1L5Kappa,1e-12);
    ASSERT_TRUE(a.estimate->current_gf_code_variance_m2);
    EXPECT_EQ(a.estimate->receiver_id,"rover");
    ASSERT_TRUE(perturbed.process_epoch(gf(epoch(0)),cal).estimate);
    auto sample=gf(epoch(1,5.01));
    const auto b=f.process_epoch(sample,cal);
    *sample.code_51_m+=0.001;
    const auto c=perturbed.process_epoch(sample,cal);
    ASSERT_TRUE(b.estimate && c.estimate);
    EXPECT_FALSE(b.estimate->initialized_this_epoch);
    EXPECT_NEAR((c.estimate->delay_l1_m-b.estimate->delay_l1_m)/0.001,
        b.estimate->current_code_sensitivity,1e-8);
    const auto p=f.process_epoch(gf(epoch(2,5.02)));
    ASSERT_TRUE(p.estimate);
    EXPECT_EQ(p.estimate->current_code_sensitivity,0);
    EXPECT_FALSE(p.estimate->current_gf_code_variance_m2);
    auto external=filter();
    const auto e=external.process_epoch(gf(epoch(0)),cal,prior_at(0));
    ASSERT_TRUE(e.estimate);
    EXPECT_TRUE(e.estimate->initialized_this_epoch);
    EXPECT_EQ(e.estimate->current_code_sensitivity,0);
}

}
}
