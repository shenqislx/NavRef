#include "navref/gnss/precise_observation_model.hpp"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace navref::gnss {
namespace {

constexpr SatelliteId kSat{Constellation::Gps,12};

/** @brief Build GPST time in the test week. @param seconds Whole seconds.
 * @return Exact epoch. */
GnssTime at(int seconds) {
    return GnssTime::from_week_tow(2087,
        static_cast<std::int64_t>(seconds)*kNanosecondsPerSecond);
}

/** @brief Build the common precise clock datum. @return Datum identity. */
ClockDatum datum() {return {"test-if","C1W","C2W","COD-test"};}

/** @brief Generate an analytic native CoM position. @param t Seconds.
 * @return ECEF position. */
Eigen::Vector3d position(double t) {
    return {21000000+100*t+0.01*t*t,12000000-50*t+0.02*t*t,
        18000000+30*t-0.005*t*t};
}

/** @brief Generate the corresponding coordinate velocity. @param t Seconds.
 * @return ECEF velocity. */
Eigen::Vector3d velocity(double t) {
    return {100+0.02*t,-50+0.04*t,30-0.01*t};
}

/** @brief Construct homogeneous synthetic precise products.
 * @param isolated_clock Keep only the exact CLK sample at 150 s.
 * @return Native provider. */
PreciseProducts products(bool isolated_clock=false) {
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{},"FIT",{}};
    ClockData clock{"clk",false,{},{}};
    for(int i=0;i<=12;++i) {
        const int t=i*30;
        orbit.satellites[kSat].push_back({at(t),position(t),false,false,false,"sp3"});
        if(!isolated_clock || t==150)
            clock.satellites[kSat].push_back({at(t),2e-4+3e-12*t,{},"clk"});
    }
    PreciseInterpolationPolicy p;
    p.orbit_nodes=9;
    p.rotate_orbit_nodes=false;
    return PreciseProducts({orbit},{clock},p,{"test",false,datum()});
}

/** @brief Construct an OSB record. @param code Exact code. @param value Bias ns.
 * @param rate Optional ns/s slope. @param line Source line. @return Record. */
BiasRecord osb(const std::string& code,double value,std::optional<double> rate,
               std::uint64_t line) {
    return {BiasKind::Osb,kSat,"G063",code,"",at(0),at(360),
        BiasUnit::Nanoseconds,value,0.01,rate,{},line,BiasScope::Satellite};
}

/** @brief Build a bound OSB store with optional L5 coverage.
 * @param with_l5 Include exact C5Q record. @return Store. */
PreciseBiasStore biases(bool with_l5=true) {
    BiasSinexData p{};
    p.source_id="bia";p.agency="COD";p.mode=BiasMode::Absolute;p.time_system="G";
    p.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    p.records={osb("C1W",0,{},1),osb("C2W",0,{},2),osb("C1C",1.25,{},3)};
    if(with_l5) p.records.push_back(osb("C5Q",3,0.01,4));
    return PreciseBiasStore(std::move(p),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"});
}

/** @brief Model binding for native CoM and excluded periodic relativity.
 * @return Explicit model convention. */
PreciseModelBinding binding() {
    return {"test-model","IGS20",{"sp3"},{"clk"},datum(),OrbitReference::CenterOfMass,
        PeriodicRelativity::Excluded,std::nullopt,"antenna"};
}

/** @brief Receiver antenna kinematics. @return ECEF state. */
AntennaKinematics receiver() {
    return {Eigen::Vector3d(4789028,1473800,3938424),Eigen::Vector3d(12,-7,3)};
}

/** @brief Evaluate a linear synthetic signal APC correction. @param satellite Satellite.
 * @param signal Exact signal. @param t Query time. @return Bound offset and rate. */
std::optional<SatelliteAntennaOffset> offset(SatelliteId satellite,SignalId signal,GnssTime t) {
    const Eigen::Vector3d rate(0.001,-0.002,0.003);
    const Eigen::Vector3d p=Eigen::Vector3d(0.2,0.3,1.2)+rate*t.difference_seconds(at(0));
    return SatelliteAntennaOffset{satellite,signal,t,"IGS20","antenna",p,rate};
}

/** @brief Create usable GPS observations. @param signal Exact signal. @return Observation. */
GnssObservation observation(SignalId signal=SignalId::GpsL5Q) {
    GnssObservation o;
    o.satellite=kSat;o.signal=signal;
    o.pseudorange_m={22000000.0,MeasurementStatus::Valid,{}};
    o.carrier_phase_cycles={110000000.0,MeasurementStatus::Valid,{}};
    o.doppler_hz={1250.0,MeasurementStatus::Valid,{}};
    o.tracking.half_cycle_resolved=true;
    return o;
}

/** @brief Provide explicit atmosphere and remaining path terms. @return Corrections. */
PathCorrections corrections() {return {5.0,2.4,0.004,0.001,0.3,-0.2,0.003,
    CorrectionAvailability::Applied,CorrectionAvailability::Applied,CorrectionAvailability::Applied};}

/** @brief Verify common geometry, CoM relativity and exact-signal APC derivative. */
TEST(PreciseObservation, ComRelativityAndApc) {
    const auto p=products();const auto b=biases();
    const auto result=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_EQ(result.status,PreciseModelStatus::Success);
    ASSERT_TRUE(result.geometry);
    const auto& g=*result.geometry;
    ASSERT_TRUE(g.antenna_offset && g.code_bias.bias && g.link.satellite.clock_drift_sps);
    const auto& r=g.native_orbit.position_ecef_m;
    const auto& v=g.native_orbit.velocity_ecef_mps;
    const auto& a=g.native_orbit.acceleration_ecef_mps2;
    const double factor=-2.0/(kSpeedOfLightMps*kSpeedOfLightMps);
    EXPECT_NEAR(g.applied_relativity_s,factor*r.dot(v),1e-17);
    EXPECT_NEAR(g.applied_relativity_rate_sps,factor*(v.squaredNorm()+r.dot(a)),1e-17);
    EXPECT_TRUE(g.link.satellite.position_ecef_m.isApprox(r+g.antenna_offset->offset_ecef_m,1e-13));
    EXPECT_TRUE(g.link.satellite.velocity_ecef_mps.isApprox(v+g.antenna_offset->offset_rate_ecef_mps,1e-13));
    ASSERT_TRUE(g.link.satellite.clock_bias_s);
    EXPECT_NEAR(*g.link.satellite.clock_bias_s,g.native_clock.bias_s+g.applied_relativity_s,1e-18);
    ASSERT_TRUE(g.native_clock.drift_sps);
    EXPECT_NEAR(*g.link.satellite.clock_drift_sps,*g.native_clock.drift_sps+
        g.applied_relativity_rate_sps,1e-18);
    EXPECT_LT(std::abs(g.link.range_m-kSpeedOfLightMps*g.link.transit_time_s),3.1e-5);
    EXPECT_GE(g.link.transmit_fraction_s,-1e-16);
    EXPECT_LT(g.link.transmit_fraction_s,1.000001e-9);
    EXPECT_EQ(g.code_bias.bias->query_time,g.link.satellite.time);
}

/** @brief Verify precise code-only bias sign, phase/rate equations and bias identity checks. */
TEST(PreciseObservation, SharedEquationsAndBiasIdentity) {
    const auto p=products();const auto b=biases();
    auto result=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_TRUE(result.geometry);
    auto& g=*result.geometry;
    ASSERT_TRUE(g.code_bias.bias && g.link.satellite.clock_drift_sps);
    const ReceiverClock clock{42,-0.2};const auto c=corrections();
    const auto obs=observation();
    const auto pred=predict_precise_gps_observation(g,obs,clock,c,SignalHealth::Healthy,10);
    ASSERT_TRUE(pred.pseudorange.value && pred.carrier_phase.value && pred.range_rate.value);
    const double frac=g.link.transmit_fraction_s;
    const double drift=*g.link.satellite.clock_drift_sps;
    const double common=g.link.range_m+clock.bias_m-kSpeedOfLightMps*
        (*g.link.satellite.clock_bias_s+drift*frac);
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    const double lambda=kSpeedOfLightMps/1176450000.0;
    const auto& bias=*g.code_bias.bias;
    EXPECT_NEAR(pred.pseudorange.value->predicted,common+2.4+gamma*5+0.3+
        bias.predicted_range_bias_m+bias.rate_mps*frac,1e-8);
    EXPECT_NEAR(pred.carrier_phase.value->predicted,common+2.4-gamma*5+lambda*10-0.2,1e-8);
    EXPECT_NEAR(pred.range_rate.value->predicted,g.link.range_rate_mps-0.2-
        kSpeedOfLightMps*drift*g.link.transmission_time_rate+0.001-gamma*0.004+0.003,1e-10);
    EXPECT_FALSE(pred.clock_bias_held_fixed);
    EXPECT_EQ(predict_precise_gps_observation(g,observation(SignalId::GpsL5I),clock,c,
        SignalHealth::Healthy,10).pseudorange.status,ObservationStatus::UnsupportedSignal);
    g.code_bias.bias->clock_datum.datum_id="wrong";
    const auto wrong=predict_precise_gps_observation(g,obs,clock,c,SignalHealth::Healthy,10);
    EXPECT_EQ(wrong.pseudorange.status,ObservationStatus::MissingCodeBias);
    EXPECT_TRUE(wrong.carrier_phase.value && wrong.range_rate.value);
}

/** @brief Check the conditional position Jacobian against local recomputed links. */
TEST(PreciseObservation, ConditionalPositionJacobian) {
    const auto p=products();const auto b=biases();
    auto predict=[&](const AntennaKinematics& r) {
        const auto x=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
            at(150),r,offset);
        if(!x.geometry) throw std::runtime_error("fixture geometry");
        return predict_precise_gps_observation(*x.geometry,observation(),{42,-0.2},
            corrections(),SignalHealth::Healthy,10);
    };
    const auto center=predict(receiver());
    ASSERT_TRUE(center.pseudorange.value && center.pseudorange.value->jacobian.position);
    for(int j=0;j<3;++j) {
        auto plus=receiver(),minus=receiver();
        plus.position_ecef_m[j]+=2;minus.position_ecef_m[j]-=2;
        const auto a=predict(plus),c=predict(minus);
        ASSERT_TRUE(a.pseudorange.value && c.pseudorange.value);
        EXPECT_NEAR((*center.pseudorange.value->jacobian.position)[j],
            (a.pseudorange.value->predicted-c.pseudorange.value->predicted)/4,2e-6);
    }
}

/** @brief Reject mismatched frame, source and antenna identity; no implicit zero offset. */
TEST(PreciseObservation, BindingAndCalibrationRejection) {
    const auto p=products();const auto b=biases();
    auto model=binding();
    const auto solve=[&](const SatelliteAntennaEvaluator& evaluator) {
        return solve_precise_gps_geometry(p,b,model,kSat,SignalId::GpsL5Q,
            at(150),receiver(),evaluator);
    };
    EXPECT_EQ(solve({}).status,PreciseModelStatus::MissingAntennaOffset);
    EXPECT_EQ(solve([](SatelliteId sat,SignalId signal,GnssTime t) {
        auto o=offset(sat,signal,t);o->signal=SignalId::GpsL5I;return o;
    }).status,PreciseModelStatus::InvalidAntennaOffset);
    model.frame="IGS14";
    EXPECT_EQ(solve(offset).status,PreciseModelStatus::IncompatibleProducts);
    model=binding();model.orbit_source_ids={"unrelated"};
    EXPECT_EQ(solve(offset).status,PreciseModelStatus::IncompatibleProducts);
    model=binding();model.clock_datum.datum_id="unrelated";
    EXPECT_EQ(solve(offset).status,PreciseModelStatus::IncompatibleProducts);
    model=binding();model.antenna_model_id.clear();
    EXPECT_EQ(solve(offset).status,PreciseModelStatus::InvalidBinding);
}

/** @brief Explicitly avoid double relativity; native APC requires exact signal and convention. */
TEST(PreciseObservation, AlreadyCorrectedClockAndNativeApc) {
    const auto p=products();const auto b=biases();
    auto model=binding();model.periodic_relativity=PeriodicRelativity::Included;
    auto x=solve_precise_gps_geometry(p,b,model,kSat,SignalId::GpsL5Q,at(150),receiver(),offset);
    ASSERT_TRUE(x.geometry);
    EXPECT_DOUBLE_EQ(x.geometry->applied_relativity_s,0);
    ASSERT_TRUE(x.geometry->link.satellite.clock_bias_s);
    EXPECT_DOUBLE_EQ(*x.geometry->link.satellite.clock_bias_s,x.geometry->native_clock.bias_s);
    model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL5Q;
    model.antenna_model_id.clear();
    x=solve_precise_gps_geometry(p,b,model,kSat,SignalId::GpsL5Q,at(150),receiver());
    ASSERT_TRUE(x.geometry);
    EXPECT_FALSE(x.geometry->antenna_offset);
    EXPECT_TRUE(x.geometry->link.satellite.position_ecef_m.isApprox(
        x.geometry->native_orbit.position_ecef_m,1e-14));
    EXPECT_EQ(solve_precise_gps_geometry(p,b,model,kSat,SignalId::GpsL5I,
        at(150),receiver()).status,PreciseModelStatus::InvalidBinding);
    model.periodic_relativity=PeriodicRelativity::Excluded;
    EXPECT_EQ(solve_precise_gps_geometry(p,b,model,kSat,SignalId::GpsL5Q,
        at(150),receiver()).status,PreciseModelStatus::InvalidBinding);
}

/** @brief Missing exact OSB does not create a broadcast bias or invalidate other rows. */
TEST(PreciseObservation, IndependentBiasAndHealth) {
    const auto p=products();const auto b=biases(false);
    const auto x=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_TRUE(x.geometry);
    EXPECT_EQ(x.geometry->code_bias.status,PreciseBiasStatus::MissingBias);
    const auto r=predict_precise_gps_observation(*x.geometry,observation(),{0,0},
        corrections(),SignalHealth::Healthy,10);
    EXPECT_EQ(r.pseudorange.status,ObservationStatus::MissingCodeBias);
    EXPECT_TRUE(r.carrier_phase.value && r.range_rate.value);
    const auto h=predict_precise_gps_observation(*x.geometry,observation(),{0,0},
        corrections(),SignalHealth::Unknown,10);
    EXPECT_EQ(h.carrier_phase.status,ObservationStatus::UnknownHealth);
    EXPECT_EQ(h.range_rate.status,ObservationStatus::UnknownHealth);
}

/** @brief Missing drift permits flagged fixed-clock code/phase but never fake Doppler. */
TEST(CommonGpsLink, IndependentClockDrift) {
    auto g=solve_gps_link_geometry(kSat,at(150),receiver(),
        [](GnssTime t)->std::optional<LinkSatelliteState> {
            const auto dt=t.difference_seconds(at(0));
            return LinkSatelliteState{kSat,t,position(dt),velocity(dt),2e-4,std::nullopt};
        });
    ASSERT_TRUE(g.geometry);
    g.geometry->context=ObservationModelContext{ProductMode::Precise,kSat,SignalId::GpsL5Q,
        g.geometry->satellite.time,"test-model","test-if",AntennaReference::SignalSpecificApc,
        {"sp3"},{"clk"}};
    const auto r=predict_gps_link_observation(*g.geometry,observation(),{0,0},
        corrections(),SignalHealth::Healthy,LinkCodeBias{1,0,g.geometry->context},10);
    EXPECT_TRUE(r.pseudorange.value && r.carrier_phase.value);
    EXPECT_TRUE(r.clock_bias_held_fixed);
    EXPECT_EQ(r.range_rate.status,ObservationStatus::MissingClockDrift);
    EXPECT_FALSE(r.range_rate.value);
}

/** @brief Fail a state evaluator with wrong satellite/time instead of accepting mixed geometry. */
TEST(CommonGpsLink, ProviderIdentity) {
    const auto g=solve_gps_link_geometry(kSat,at(150),receiver(),
        [](GnssTime t)->std::optional<LinkSatelliteState> {
            return LinkSatelliteState{{Constellation::Gps,11},t,position(150),
                velocity(150),0,0};
        });
    EXPECT_EQ(g.status,GeometryStatus::InvalidInput);
    EXPECT_FALSE(g.geometry);
    const auto wrong=solve_gps_link_geometry(kSat,at(150),receiver(),
        [](GnssTime t)->std::optional<LinkSatelliteState> {
            return LinkSatelliteState{kSat,t.add_ns(1),position(150),velocity(150),0,0};
        });
    EXPECT_EQ(wrong.status,GeometryStatus::InvalidInput);
}

/** @brief A normal CLK boundary may lie between initial and converged queries. */
TEST(PreciseObservation, ClockSegmentBoundary) {
    const auto p=products();const auto b=biases();
    const auto reception=at(150).add_ns(77000000);
    const auto initial=reception.add_ns(-75000000);
    const auto c=p.evaluate_clock(kSat,initial);
    ASSERT_TRUE(c.clock);
    EXPECT_EQ(c.clock->first_epoch,at(150));
    const auto r=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        reception,receiver(),offset);
    ASSERT_TRUE(r.geometry);
    EXPECT_LT(r.geometry->link.satellite.time,at(150));
    EXPECT_EQ(r.geometry->native_clock.first_epoch,at(120));
    EXPECT_EQ(r.geometry->native_clock.last_epoch,at(150));
}

/** @brief Construct a receiver whose vacuum transmit epoch is exactly 150 s.
 * @param transit Desired light time. @return Synthetic antenna at reception. */
AntennaKinematics exact_receiver(double transit) {
    const auto d=offset(kSat,SignalId::GpsL5Q,at(150));
    const Eigen::Vector3d r=position(150)+d->offset_ecef_m;
    const double angle=kGpsEarthRotationRadps*transit;
    const Eigen::Vector3d q(std::cos(angle)*r.x()+std::sin(angle)*r.y(),
        -std::sin(angle)*r.x()+std::cos(angle)*r.y(),r.z());
    return {q-Eigen::Vector3d(kSpeedOfLightMps*transit,0,0),Eigen::Vector3d::Zero()};
}

/** @brief Missing trial CLK must not stop vacuum iteration to a lone exact sample.
 * The final exact sample supplies code/phase only; no fake Doppler. */
TEST(PreciseObservation, OrbitOnlyLightTimeAndExactClockWithoutDrift) {
    const auto p=products(true);const auto b=biases();
    const auto t=at(150).add_ns(80000000);
    EXPECT_FALSE(p.evaluate_clock(kSat,t.add_ns(-75000000)).clock);
    const auto r=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        t,exact_receiver(0.08),offset);
    ASSERT_TRUE(r.geometry);
    EXPECT_EQ(r.geometry->link.satellite.time,at(150));
    EXPECT_LE(std::abs(r.geometry->link.transmit_fraction_s),1e-13);
    EXPECT_EQ(r.clock_drift_status,PreciseStatus::InsufficientNodes);
    const auto pred=predict_precise_gps_observation(*r.geometry,observation(),{0,0},
        corrections(),SignalHealth::Healthy,10);
    EXPECT_TRUE(pred.pseudorange.value && pred.carrier_phase.value);
    EXPECT_TRUE(pred.clock_bias_held_fixed);
    EXPECT_EQ(pred.range_rate.status,ObservationStatus::MissingClockDrift);
    /* Shift the receiver by a tenth of a meter along the line, so the
     * continuous transmit time lies after the only valid integer sample. */
    auto antenna=exact_receiver(0.08);
    antenna.position_ecef_m.x()+=0.1;
    const auto off=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        t,antenna,offset);
    EXPECT_FALSE(off.geometry);
}

/** @brief Lock exact orbit nodes across a natural stencil boundary. */
TEST(PreciseObservation, OrbitStencilConsistency) {
    const auto p=products();const auto b=biases();
    const auto early=p.evaluate_orbit(kSat,at(150).add_ns(-1000000));
    const auto late=p.evaluate_orbit(kSat,at(150).add_ns(1000000));
    ASSERT_TRUE(early.orbit && late.orbit);
    ASSERT_TRUE(early.orbit->interpolation_context && late.orbit->interpolation_context);
    const auto lock=early.orbit->interpolation_context;
    EXPECT_NE(lock->nodes,late.orbit->interpolation_context->nodes);
    const auto fixed=p.evaluate_orbit(kSat,at(150).add_ns(1000000),lock);
    ASSERT_TRUE(fixed.orbit && fixed.orbit->interpolation_context);
    EXPECT_EQ(fixed.orbit->interpolation_context->nodes,lock->nodes);
    const auto link=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150).add_ns(81000000),receiver(),offset,lock);
    ASSERT_TRUE(link.geometry);
    EXPECT_EQ(link.geometry->native_orbit.interpolation_context->nodes,lock->nodes);
    auto wrong=*lock;wrong.nodes.front().second="wrong";
    EXPECT_FALSE(p.evaluate_orbit(kSat,at(150),wrong).orbit);
    EXPECT_FALSE(p.evaluate_orbit(kSat,at(360),lock).orbit);
}

/** @brief Independently gate receiver clock estimates and explicit path correction policy. */
TEST(PreciseObservation, IndependentReceiverClockAndCorrections) {
    const auto p=products();const auto b=biases();
    const auto x=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_TRUE(x.geometry);
    auto c=corrections();
    const double missing=std::numeric_limits<double>::quiet_NaN();
    auto predict=[&](ReceiverClock clock) {
        return predict_precise_gps_observation(*x.geometry,observation(),clock,c,
            SignalHealth::Healthy,10);
    };
    auto r=predict({0,missing});
    EXPECT_TRUE(r.pseudorange.value && r.carrier_phase.value);
    EXPECT_EQ(r.range_rate.status,ObservationStatus::MissingReceiverClockDrift);
    r=predict({missing,0});
    EXPECT_EQ(r.pseudorange.status,ObservationStatus::MissingReceiverClockBias);
    EXPECT_EQ(r.carrier_phase.status,ObservationStatus::MissingReceiverClockBias);
    EXPECT_TRUE(r.range_rate.value);
    c.code_availability=CorrectionAvailability::Unavailable;
    c.phase_availability=CorrectionAvailability::Unspecified;
    r=predict({0,0});
    EXPECT_EQ(r.pseudorange.status,ObservationStatus::MissingPathCorrection);
    EXPECT_EQ(r.carrier_phase.status,ObservationStatus::MissingPathCorrection);
    EXPECT_TRUE(r.range_rate.value);
    EXPECT_TRUE(r.unspecified_path_corrections);
    c.code_availability=CorrectionAvailability::ExplicitlyNeglected;c.other_code_m=0;
    c.phase_availability=CorrectionAvailability::NotRequired;c.other_phase_m=0;
    r=predict({0,0});
    EXPECT_TRUE(r.pseudorange.value && r.carrier_phase.value && r.range_rate.value);
    EXPECT_FALSE(r.unspecified_path_corrections);
}

/** @brief Reject unbound common link and cross-mode or cross-signal bias identities. */
TEST(PreciseObservation, ModelContextMismatch) {
    const auto p=products();const auto b=biases();
    auto x=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_TRUE(x.geometry && x.geometry->link.context);
    const auto& g=x.geometry->link;
    auto wrong=*g.context;wrong.mode=ProductMode::Broadcast;
    auto r=predict_gps_link_observation(g,observation(),{0,0},corrections(),
        SignalHealth::Healthy,LinkCodeBias{1,0,wrong},10);
    EXPECT_EQ(r.pseudorange.status,ObservationStatus::ModelContextMismatch);
    EXPECT_TRUE(r.carrier_phase.value);
    wrong=*g.context;wrong.satellite.number=11;
    r=predict_gps_link_observation(g,observation(),{0,0},corrections(),
        SignalHealth::Healthy,LinkCodeBias{1,0,wrong},10);
    EXPECT_EQ(r.pseudorange.status,ObservationStatus::ModelContextMismatch);
    r=predict_gps_link_observation(g,observation(SignalId::GpsL1Ca),{0,0},corrections(),
        SignalHealth::Healthy,LinkCodeBias{1,0,g.context},10);
    EXPECT_EQ(r.carrier_phase.status,ObservationStatus::ModelContextMismatch);
    auto unbound=g;unbound.context.reset();
    r=predict_gps_link_observation(unbound,observation(),{0,0},corrections(),
        SignalHealth::Healthy,std::nullopt,10);
    EXPECT_EQ(r.range_rate.status,ObservationStatus::ModelContextMismatch);
    x.geometry->link.context->clock_datum_id="wrong";
    EXPECT_EQ(predict_precise_gps_observation(*x.geometry,observation(),{0,0},corrections(),
        SignalHealth::Healthy,10).range_rate.status,ObservationStatus::ModelContextMismatch);
}

/** @brief Compare carrier range rate to the derivative of full phase predictions. */
TEST(PreciseObservation, PhaseDopplerConsistency) {
    const auto p=products();const auto b=biases();
    const auto center=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
        at(150),receiver(),offset);
    ASSERT_TRUE(center.geometry);
    const auto lock=center.geometry->native_orbit.interpolation_context;
    auto predict=[&](double dt) {
        auto antenna=receiver();antenna.position_ecef_m+=dt*antenna.velocity_ecef_mps;
        const auto r=solve_precise_gps_geometry(p,b,binding(),kSat,SignalId::GpsL5Q,
            at(150).add_ns(std::llround(dt*kNanosecondsPerSecond)),antenna,offset,lock);
        if(!r.geometry) throw std::runtime_error("phase-rate fixture");
        auto c=corrections();
        *c.ionosphere_l1_m+=dt* *c.ionosphere_l1_rate_mps;
        *c.troposphere_m+=dt* *c.troposphere_rate_mps;
        c.other_phase_m+=dt*c.other_phase_rate_mps;
        return predict_precise_gps_observation(*r.geometry,observation(),{42-0.2*dt,-0.2},
            c,SignalHealth::Healthy,10);
    };
    const auto x=predict(0),a=predict(0.01),b0=predict(-0.01);
    ASSERT_TRUE(x.range_rate.value && a.carrier_phase.value && b0.carrier_phase.value);
    EXPECT_NEAR(x.range_rate.value->predicted,
        (a.carrier_phase.value->predicted-b0.carrier_phase.value->predicted)/0.02,2e-4);
}

}
}
