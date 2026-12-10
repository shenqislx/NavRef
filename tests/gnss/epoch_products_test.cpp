#include "navref/gnss/epoch_products.hpp"
#include "navref/fusion/spp.hpp"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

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


/**
 * @brief Construct a synthetic broadcast orbit with nonzero eccentricity and clock drift.
 * @return GPS LNAV fixture.
 */
GpsLnavEphemeris broadcast_record() {
    const auto toe = at(150);
    GpsLnavEphemeris e{{Constellation::Gps, 12}, toe, toe};
    e.gps_week = 2087;
    e.toe_s = 150;
    e.sqrt_a_sqrt_m = 5153.795;
    e.eccentricity = 0.01;
    e.m0_rad = -0.75;
    e.delta_n_radps = 4e-9;
    e.omega0_rad = 1.1;
    e.omega_dot_radps = -8e-9;
    e.i0_rad = 0.94;
    e.idot_radps = 2e-10;
    e.argument_of_perigee_rad = -1.2;
    e.cuc_rad = 1.2e-6;
    e.cus_rad = -2.3e-6;
    e.crc_m = 225;
    e.crs_m = -32;
    e.cic_rad = -4e-8;
    e.cis_rad = 5e-8;
    e.af0_s = -2.5e-4;
    e.af1_sps = 3e-12;
    e.af2_sps2 = -1e-18;
    e.iode = 42;
    e.iodc = 298;
    e.tgd_s = -7e-9;
    e.source_id = "broadcast";
    e.transmission_time=at(0);
    return e;
}


/** @brief Build a compatible precise bundle. @param with_l5 Include L5 bias.
 * @param isolated_clock Only a single valid CLK sample. @return Bundle. */
PreciseProductBundle bundle(bool with_l5=true,bool isolated_clock=false) {
    return {products(isolated_clock),biases(with_l5),binding(),offset};
}

/** @brief Build a mode-specific receiver state with explicit frame declaration.
 * @return Antenna coordinates for both fixture frames. */
EpochAntennaKinematics antenna_states() {return {receiver(),receiver(),"IGS20"};}

/** @brief Build a code-only request. @param signal Requested signal. @return Request. */
EpochLinkRequest code(SignalId signal=SignalId::GpsL1Ca) {
    return {observation(signal),SignalHealth::Healthy,{true,false,false}};
}

/** @brief Build a product selector with no CNAV ISC, optional precise products.
 * @param mode Fixed session mode.
 * @param precise Precise bundle. @param broadcast Include broadcast orbit.
 * @return Owning selector via C++17 guaranteed copy elision. */
EpochProductSelector selector(ProductMode mode,
    std::optional<PreciseProductBundle> precise,bool broadcast=true) {
    EpochProductPolicy policy;policy.requested_mode=mode;
    std::vector<GpsLnavEphemeris> records;
    if(broadcast) records.push_back(broadcast_record());
    return EpochProductSelector(Oracle(std::move(records),{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        policy,std::move(precise));
}

/** @brief Accept all requested precise rows and keep requested mode across local updates. */
TEST(EpochProducts, PreciseCompleteSetAndLockedUpdate) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),
        {code(),code(SignalId::GpsL5Q)});
    ASSERT_TRUE(r.plan);
    EXPECT_EQ(r.actual_mode,ProductMode::Precise);
    ASSERT_EQ(r.attempts.size(),1u);
    EXPECT_EQ(r.attempts.front().ready_links,2u);
    EXPECT_EQ(r.plan->transition().kind,ProductTransition::Initial);
    auto a=antenna_states();a.precise->position_ecef_m.x()+=2;
    const auto locked=s.relinearize(*r.plan,a);
    ASSERT_TRUE(locked.plan);
    EXPECT_EQ(locked.plan->mode(),ProductMode::Precise);
    ASSERT_EQ(locked.plan->links().size(),2u);
    for(const auto& link:locked.plan->links()) {
        ASSERT_TRUE(std::holds_alternative<PreciseLinkGeometry>(link.geometry));
        const auto pred=predict_epoch_link(link,{0},corrections(),std::nullopt);
        EXPECT_TRUE(pred.pseudorange.value);
        EXPECT_FALSE(pred.carrier_phase.value || pred.range_rate.value);
    }
}

/** @brief Precise gaps never select Broadcast, even when all broadcast records exist. */
TEST(EpochProducts, PreciseModeLockedAcrossCoverageGap) {
    auto e=broadcast_record();auto e2=e;e2.satellite.number=13;e2.source_line=2;
    EpochProductPolicy policy;policy.requested_mode=ProductMode::Precise;
    EpochProductSelector s(Oracle({e,e2},{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),policy,bundle());
    auto antenna=antenna_states();antenna.broadcast.reset();
    const auto first=s.begin_epoch(at(150),at(150),antenna,{code()});
    ASSERT_TRUE(first.plan);
    EXPECT_EQ(first.actual_mode,ProductMode::Precise);
    auto other=code();other.observation.satellite.number=13;
    const auto gap=s.begin_epoch(at(151),at(151),antenna,{code(),other});
    ASSERT_TRUE(gap.plan);
    EXPECT_EQ(gap.status,EpochProductStatus::Success);
    EXPECT_EQ(gap.actual_mode,ProductMode::Precise);
    ASSERT_EQ(gap.attempts.size(),1u);
    EXPECT_EQ(gap.attempts[0].mode,ProductMode::Precise);
    EXPECT_EQ(gap.attempts[0].ready_links,1u);
    EXPECT_EQ(gap.attempts[0].eligible_satellites,2u);
    EXPECT_EQ(gap.attempts[0].ready_satellites,1u);
    EXPECT_EQ(gap.attempts[0].eligible_rows,2u);
    EXPECT_EQ(gap.attempts[0].ready_rows,1u);
    ASSERT_EQ(gap.plan->links().size(),1u);
    EXPECT_EQ(gap.plan->transition().kind,ProductTransition::Unchanged);
    ASSERT_TRUE(s.relinearize(*gap.plan,antenna).plan);
    EXPECT_EQ(s.relinearize(*first.plan,antenna).status,EpochProductStatus::StalePlan);
    const auto empty=s.begin_epoch(at(152),at(152),antenna,{other});
    EXPECT_EQ(empty.status,EpochProductStatus::ProductsUnavailable);
    EXPECT_FALSE(empty.plan || empty.actual_mode);
    const auto next=s.begin_epoch(at(153),at(153),antenna,{code()});
    ASSERT_TRUE(next.plan);
    EXPECT_EQ(next.actual_mode,ProductMode::Precise);
    EXPECT_EQ(next.plan->transition().kind,ProductTransition::AfterOutage);
    EXPECT_EQ(next.plan->transition().previous_datum,first.plan->transition().current_datum);
    EXPECT_EQ(next.plan->transition().current_datum,first.plan->transition().current_datum);
    const auto steady=s.begin_epoch(at(154),at(154),antenna,{code()});
    ASSERT_TRUE(steady.plan);
    EXPECT_EQ(steady.plan->transition().kind,ProductTransition::Unchanged);
    EXPECT_FALSE(steady.plan->transition().requires_state_reinitialization);
}

/** @brief Missing L5 bias excludes only its code, never substitutes Broadcast. */
TEST(EpochProducts, MissingPreciseBiasNoSubstitution) {
    auto s=selector(ProductMode::Precise,bundle(false));
    auto l5=code(SignalId::GpsL5Q);l5.required={true,true,true};
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{code(),l5});
    ASSERT_TRUE(r.plan);
    EXPECT_EQ(r.status,EpochProductStatus::Success);
    EXPECT_EQ(r.actual_mode,ProductMode::Precise);
    ASSERT_EQ(r.attempts.size(),1u);
    const auto& d=r.attempts[0].links[1];
    EXPECT_EQ(d.status,EpochLinkStatus::PartialReady);
    EXPECT_EQ(d.code_rejection,EpochLinkStatus::MissingPreciseBias);
    EXPECT_FALSE(d.ready.code);EXPECT_TRUE(d.ready.phase && d.ready.doppler);
    EXPECT_EQ(r.attempts[0].ready_links,2u);
    EXPECT_EQ(r.attempts[0].eligible_rows,4u);
    EXPECT_EQ(r.attempts[0].ready_rows,3u);
    ASSERT_EQ(r.plan->links().size(),2u);
    const auto pred=predict_epoch_link(r.plan->links()[1],{0,0},corrections(),10);
    EXPECT_FALSE(pred.pseudorange.value);
    EXPECT_TRUE(pred.carrier_phase.value && pred.range_rate.value);
    const auto locked=s.relinearize(*r.plan,antenna_states());
    ASSERT_TRUE(locked.plan);
    EXPECT_FALSE(locked.plan->links()[1].request.required.code);
    const auto no_code=s.begin_epoch(at(151),at(151),antenna_states(),{code(SignalId::GpsL5Q)});
    EXPECT_EQ(no_code.status,EpochProductStatus::ProductsUnavailable);
    EXPECT_FALSE(no_code.plan);
}

/** @brief Exact clock sample can support code/phase even without Doppler drift. */
TEST(EpochProducts, PreciseMissingDriftRetainsCodeAndPhase) {
    auto s=selector(ProductMode::Precise,bundle(true,true));
    constexpr double transit=0.08;
    const auto d=offset(kSat,SignalId::GpsL5Q,at(150));
    ASSERT_TRUE(d);
    const Eigen::Vector3d native=position(150)+d->offset_ecef_m;
    const double angle=kGpsEarthRotationRadps*transit;
    const Eigen::Vector3d q(std::cos(angle)*native.x()+std::sin(angle)*native.y(),
        -std::sin(angle)*native.x()+std::cos(angle)*native.y(),native.z());
    auto a=antenna_states();
    a.precise=AntennaKinematics{q-Eigen::Vector3d(kSpeedOfLightMps*transit,0,0),Eigen::Vector3d::Zero()};
    const auto t=at(150).add_ns(80000000);
    auto l5=code(SignalId::GpsL5Q);l5.required={true,true,true};
    const auto r=s.begin_epoch(t,t,a,{l5});
    ASSERT_TRUE(r.plan);
    const auto& diag=r.attempts[0].links[0];
    EXPECT_EQ(diag.status,EpochLinkStatus::PartialReady);
    EXPECT_EQ(diag.doppler_rejection,EpochLinkStatus::MissingClockDrift);
    EXPECT_TRUE(diag.ready.code && diag.ready.phase);
    EXPECT_FALSE(diag.ready.doppler);
    const auto pred=predict_epoch_link(r.plan->links()[0],{0,0},corrections(),10);
    EXPECT_TRUE(pred.pseudorange.value && pred.carrier_phase.value);
    EXPECT_FALSE(pred.range_rate.value);
}

/** @brief Broadcast missing code correction leaves phase and Doppler usable. */
TEST(EpochProducts, BroadcastPartialRows) {
    auto s=selector(ProductMode::Broadcast,bundle());
    auto l5=code(SignalId::GpsL5Q);l5.required={true,true,true};
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{code(),l5});
    ASSERT_TRUE(r.plan);
    ASSERT_EQ(r.attempts[0].links.size(),2u);
    const auto& d=r.attempts[0].links[1];
    EXPECT_EQ(d.status,EpochLinkStatus::PartialReady);
    EXPECT_EQ(d.code_rejection,EpochLinkStatus::MissingBroadcastBias);
    EXPECT_FALSE(d.ready.code);EXPECT_TRUE(d.ready.phase && d.ready.doppler);
    const auto locked=s.relinearize(*r.plan,antenna_states());
    ASSERT_TRUE(locked.plan);
    EXPECT_FALSE(locked.plan->links()[1].request.required.code);
}

/** @brief Returning links and rows are distinct from first-seen links and global outage. */
TEST(EpochProducts, PartialGapResumption) {
    auto s=selector(ProductMode::Precise,bundle());
    auto l5=code(SignalId::GpsL5Q);l5.required={true,true,true};
    ASSERT_TRUE(s.begin_epoch(at(150),at(150),antenna_states(),{code(),l5}).plan);
    ASSERT_TRUE(s.begin_epoch(at(151),at(151),antenna_states(),{code()}).plan);
    const auto r=s.begin_epoch(at(152),at(152),antenna_states(),{code(),l5});
    ASSERT_TRUE(r.plan);
    const auto& tr=r.plan->transition();
    EXPECT_EQ(tr.kind,ProductTransition::Unchanged);
    EXPECT_FALSE(tr.requires_state_reinitialization);
    ASSERT_EQ(tr.link_changes.size(),3u);
    EXPECT_EQ(tr.link_changes[0].reason,LinkTransitionReason::LinkResumed);
    EXPECT_EQ(tr.link_changes[1].reason,LinkTransitionReason::PhaseRowResumed);
    EXPECT_EQ(tr.link_changes[2].reason,LinkTransitionReason::CodeRowResumed);
    auto code_only=l5;code_only.required={true,false,true};
    ASSERT_TRUE(s.begin_epoch(at(153),at(153),antenna_states(),{code(),code_only}).plan);
    const auto row=s.begin_epoch(at(154),at(154),antenna_states(),{code(),l5});
    ASSERT_TRUE(row.plan);
    ASSERT_EQ(row.plan->transition().link_changes.size(),1u);
    EXPECT_EQ(row.plan->transition().link_changes[0].reason,LinkTransitionReason::PhaseRowResumed);
}

/** @brief Do not require unused code biases, missing raw rows or excluded health. */
TEST(EpochProducts, OnlyEligibleRequiredRows) {
    auto s=selector(ProductMode::Precise,bundle(false));
    auto phase=code(SignalId::GpsL5Q);phase.required={false,true,true};
    auto unhealthy=code(SignalId::GpsL5I);unhealthy.health=SignalHealth::Unhealthy;
    auto invalid=code();invalid.observation.pseudorange_m.status=MeasurementStatus::Invalid;
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{phase,unhealthy,invalid});
    ASSERT_TRUE(r.plan);
    EXPECT_EQ(r.actual_mode,ProductMode::Precise);
    EXPECT_EQ(r.attempts.size(),1u);
    EXPECT_EQ(r.exclusions.size(),2u);
    ASSERT_EQ(r.plan->links().size(),1u);
    const auto p=predict_epoch_link(r.plan->links().front(),{0,0},corrections(),10);
    EXPECT_FALSE(p.pseudorange.value);
    EXPECT_TRUE(p.carrier_phase.value && p.range_rate.value);
    const auto unavailable=predict_epoch_link(r.plan->links().front(),{},PathCorrections{},std::nullopt);
    EXPECT_FALSE(unavailable.carrier_phase.value || unavailable.range_rate.value);
}

/** @brief Missing bundle never changes mode; Broadcast never auto-upgrades. */
TEST(EpochProducts, PolicyAndMissingBundle) {
    auto no=selector(ProductMode::Precise,std::nullopt);
    auto antenna=antenna_states();antenna.broadcast.reset();
    const auto r=no.begin_epoch(at(150),at(150),antenna,{code()});
    EXPECT_EQ(r.status,EpochProductStatus::ProductsUnavailable);
    EXPECT_FALSE(r.plan || r.actual_mode);
    ASSERT_EQ(r.attempts.size(),1u);
    EXPECT_EQ(r.attempts.front().mode,ProductMode::Precise);
    EXPECT_EQ(r.attempts.front().links.front().status,EpochLinkStatus::MissingPreciseBundle);
    auto b=selector(ProductMode::Broadcast,bundle(),false);
    antenna=antenna_states();antenna.precise.reset();
    const auto x=b.begin_epoch(at(150),at(150),antenna,{code()});
    EXPECT_EQ(x.status,EpochProductStatus::ProductsUnavailable);
    EXPECT_FALSE(x.plan || x.actual_mode);ASSERT_EQ(x.attempts.size(),1u);
    EXPECT_EQ(x.attempts.front().mode,ProductMode::Broadcast);
    auto valid=selector(ProductMode::Broadcast,bundle());
    const auto first=valid.begin_epoch(at(150),at(150),antenna,{code()});
    ASSERT_TRUE(first.plan);EXPECT_EQ(first.actual_mode,ProductMode::Broadcast);
    const auto gap=valid.begin_epoch(at(151),at(151),antenna,{code(SignalId::GpsL5Q)});
    EXPECT_EQ(gap.status,EpochProductStatus::ProductsUnavailable);
    EXPECT_FALSE(gap.plan || gap.actual_mode);ASSERT_EQ(gap.attempts.size(),1u);
    EXPECT_EQ(gap.attempts.front().mode,ProductMode::Broadcast);
    const auto next=valid.begin_epoch(at(152),at(152),antenna,{code()});
    ASSERT_TRUE(next.plan);EXPECT_EQ(next.actual_mode,ProductMode::Broadcast);
    EXPECT_EQ(next.plan->transition().kind,ProductTransition::AfterOutage);
}

/** @brief Empty epochs, repeated epochs and foreign plans are explicitly rejected. */
TEST(EpochProducts, EpochLifecycle) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{code()});
    ASSERT_TRUE(r.plan);
    auto foreign=selector(ProductMode::Precise,bundle());
    ASSERT_TRUE(foreign.begin_epoch(at(150),at(150),antenna_states(),{code()}).plan);
    EXPECT_EQ(foreign.relinearize(*r.plan,antenna_states()).status,EpochProductStatus::StalePlan);
    EXPECT_EQ(s.begin_epoch(at(150),at(150),antenna_states(),{code()}).status,
        EpochProductStatus::InvalidInput);
    EXPECT_EQ(s.begin_epoch(at(151),at(151),antenna_states(),{}).status,
        EpochProductStatus::NoEligibleObservations);
    EXPECT_EQ(s.relinearize(*r.plan,antenna_states()).status,EpochProductStatus::StalePlan);
    const auto next=s.begin_epoch(at(152),at(152),antenna_states(),{code()});
    ASSERT_TRUE(next.plan);EXPECT_EQ(next.plan->transition().kind,ProductTransition::AfterOutage);
    EXPECT_TRUE(next.plan->transition().requires_state_reinitialization);
}

/** @brief A local CLK bracket change invalidates relinearization without changing mode. */
TEST(EpochProducts, LocalClockContextChange) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto t=at(150).add_ns(77000000);
    const auto r=s.begin_epoch(t,t,antenna_states(),{code()});
    ASSERT_TRUE(r.plan);
    const auto& g=std::get<PreciseLinkGeometry>(r.plan->links().front().geometry);
    ASSERT_LT(g.link.satellite.time,at(150));
    auto a=antenna_states();
    a.precise->position_ecef_m+=1500000*g.link.line_of_sight_ecef;
    const auto x=s.relinearize(*r.plan,a);
    EXPECT_EQ(x.status,EpochProductStatus::LocalContextChanged);
    EXPECT_FALSE(x.plan);
    const auto retry=s.relinearize(*r.plan,antenna_states());
    ASSERT_TRUE(retry.plan);EXPECT_EQ(retry.plan->mode(),ProductMode::Precise);
}

/** @brief Invalid frame/kinematics are not interpreted as product coverage failures. */
TEST(EpochProducts, InvalidInputDoesNotChangeMode) {
    auto s=selector(ProductMode::Precise,bundle());
    auto a=antenna_states();a.precise_frame="wrong";
    auto r=s.begin_epoch(at(150),at(150),a,{code()});
    EXPECT_EQ(r.status,EpochProductStatus::InvalidInput);
    EXPECT_TRUE(r.attempts.empty());
    a=antenna_states();a.precise->position_ecef_m.x()=std::numeric_limits<double>::quiet_NaN();
    r=s.begin_epoch(at(150),at(150),a,{code()});
    EXPECT_EQ(r.status,EpochProductStatus::InvalidInput);
    EXPECT_TRUE(r.attempts.empty());
    r=s.begin_epoch(at(150),at(150),antenna_states(),{code(),code()});
    EXPECT_EQ(r.status,EpochProductStatus::InvalidInput);
    EXPECT_TRUE(r.attempts.empty());
}

/** @brief Build L5 CNAV health and ISC metadata without using its orbit.
 * @return Same-satellite modern record. */
GpsCnavEphemeris modern_bias() {
    GpsCnavEphemeris e{kSat,GpsCnavMessage::Cnav,at(0),at(0),at(0)};
    e.transmission_time=at(0);e.sv_health=0;
    e.code_biases.tgd_s=-5e-9;e.code_biases.isc_l5q5_s=2e-9;
    e.source_id="cnav";e.source_line=1;
    return e;
}

/** @brief Use broadcast TGD/ISC only in a locked Broadcast session. */
TEST(EpochProducts, BroadcastBiasConvention) {
    EpochProductPolicy policy;policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector s(Oracle({broadcast_record()},{}),SignalBiasStore({modern_bias()}),
        policy,bundle(false));
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{code(),code(SignalId::GpsL5Q)});
    ASSERT_TRUE(r.plan);EXPECT_EQ(r.actual_mode,ProductMode::Broadcast);
    const auto& l5=r.plan->links()[1];
    ASSERT_TRUE(l5.broadcast_l5_bias);
    EXPECT_EQ(l5.broadcast_l5_bias->source_id,"cnav");
    const auto p=predict_epoch_link(l5,{0},corrections(),{});
    ASSERT_TRUE(p.pseudorange.value);
    const auto& g=std::get<GpsSignalGeometry>(l5.geometry);
    const double fraction=g.reception_time.difference_seconds(g.satellite.time)-g.transit_time_s;
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    const double expected=g.range_m-kSpeedOfLightMps*(g.satellite.clock_bias_s+
        g.satellite.clock_drift_sps*fraction)+2.4+gamma*5+0.3-9e-9*kSpeedOfLightMps;
    EXPECT_NEAR(p.pseudorange.value->predicted,expected,1e-8);
}

/** @brief Verify a healthy sampling boundary does not imply a datum reset.
 * Also reject actual crossed clock jumps, even if both endpoint samples exist. */
TEST(EpochProducts, ClockContinuityAcrossEpochs) {
    const auto p=products();
    EXPECT_EQ(p.clock_continuity(kSat,at(149),at(151)),PreciseStatus::Success);
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{},"FIT",{}};
    ClockData clock{"clk",false,{},{}};
    for(int i=0;i<=12;++i) {
        const int t=i*30;
        orbit.satellites[kSat].push_back({at(t),position(t),false,false,false,"sp3"});
        clock.satellites[kSat].push_back({at(t),2e-4+3e-12*t+(t>=150?2e-7:0),{},"clk"});
    }
    PreciseInterpolationPolicy policy;policy.orbit_nodes=9;policy.rotate_orbit_nodes=false;
    PreciseProducts jump({orbit},{clock},policy,{"test",false,datum()});
    EXPECT_EQ(jump.clock_continuity(kSat,at(119),at(151)),PreciseStatus::ClockJump);
    auto b=PreciseProductBundle{std::move(jump),biases(),binding(),offset};
    auto s=selector(ProductMode::Precise,std::move(b));
    const auto first=s.begin_epoch(at(119),at(119),antenna_states(),{code()});
    ASSERT_TRUE(first.plan);
    // L1 is absent for one successful epoch; its prior clock context must survive.
    ASSERT_TRUE(s.begin_epoch(at(120),at(120),antenna_states(),{code(SignalId::GpsL5Q)}).plan);
    const auto second=s.begin_epoch(at(151),at(151),antenna_states(),{code()});
    ASSERT_TRUE(second.plan);
    EXPECT_EQ(second.actual_mode,ProductMode::Precise);
    EXPECT_EQ(second.plan->transition().kind,ProductTransition::DatumChanged);
    ASSERT_EQ(second.plan->transition().link_changes.size(),3u);
    EXPECT_EQ(second.plan->transition().link_changes[0].reason,LinkTransitionReason::LinkResumed);
    EXPECT_EQ(second.plan->transition().link_changes[1].reason,LinkTransitionReason::CodeRowResumed);
    EXPECT_EQ(second.plan->transition().link_changes[2].reason,
        LinkTransitionReason::PreciseClockDiscontinuity);
    EXPECT_TRUE(second.plan->transition().requires_state_reinitialization);
}


/** @brief A restricted plan retains chosen contexts and rejects invalid/stale indices. */
TEST(EpochProducts, RestrictSelectedLinks) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto r=s.begin_epoch(at(150),at(150),antenna_states(),{code(),code(SignalId::GpsL5Q)});
    ASSERT_TRUE(r.plan);
    EXPECT_FALSE(s.restrict_links(*r.plan,{}));
    EXPECT_FALSE(s.restrict_links(*r.plan,{0,0}));
    EXPECT_FALSE(s.restrict_links(*r.plan,{1,0}));
    EXPECT_FALSE(s.restrict_links(*r.plan,{2}));
    const auto subset=s.restrict_links(*r.plan,{1});
    ASSERT_TRUE(subset);
    ASSERT_EQ(subset->links().size(),1u);
    EXPECT_EQ(subset->links()[0].request.observation.signal,SignalId::GpsL5Q);
    const auto locked=s.relinearize(*subset,antenna_states());
    ASSERT_TRUE(locked.plan);
    EXPECT_EQ(locked.plan->links().size(),1u);
    ASSERT_TRUE(s.begin_epoch(at(151),at(151),antenna_states(),{code()}).plan);
    EXPECT_FALSE(s.restrict_links(*r.plan,{0}));
}

/** @brief Use a known broadcast receiver and clock to synthesize code, then solve from a seed. */
TEST(Spp, BroadcastPositionClockAndPartialProducts) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=12345.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<7;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        auto terms=corrections();
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},terms,SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        records.push_back(e);requests.push_back(r);
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto evaluate=[](const EpochProductLink& link)->std::optional<fusion::SppCodeTerms> {
        if(link.request.observation.satellite.number==7) return std::nullopt;
        return fusion::SppCodeTerms{corrections(),2.0};
    };
    const auto r=fusion::solve_spp_epoch(selector,t,t,seed,0,requests,evaluate);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,clock,1e-3);
    EXPECT_EQ(r.solution->mode,ProductMode::Broadcast);
    EXPECT_EQ(r.solution->rows.size(),6u);
    EXPECT_EQ(r.solution->degrees_of_freedom,2);
    ASSERT_EQ(r.exclusions.size(),1u);
    EXPECT_EQ(r.exclusions[0].satellite.number,7);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,8u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,7u);
    EXPECT_TRUE(r.solution->covariance.allFinite());
    EXPECT_GT(r.solution->covariance.diagonal().minCoeff(),0.0);
}

/** @brief A product-available code link does not imply an observable SPP solution. */
TEST(Spp, RejectInsufficientCode) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppCodeTerms> {
        return fusion::SppCodeTerms{corrections(),1.0};
    };
    const auto r=fusion::solve_spp_epoch(s,at(150),at(150),antenna_states(),0,{code()},evaluate);
    EXPECT_EQ(r.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(r.solution);
    ASSERT_TRUE(r.selection && r.selection->plan);
}


}
}
