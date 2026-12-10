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
    const auto evaluate=[](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        if(link.request.observation.satellite.number==7) return std::nullopt;
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero()};
    };
    const auto r=fusion::solve_spp_epoch(selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;});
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
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero()};
    };
    const auto r=fusion::solve_spp_epoch(s,at(150),at(150),antenna_states(),0,{code()},evaluate,[](const EpochProductLink&){return 1.0;});
    EXPECT_EQ(r.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(r.solution);
    ASSERT_TRUE(r.selection && r.selection->plan);
}


}
}
