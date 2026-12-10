#include "navref/fusion/spp.hpp"
#include "navref/fusion/doppler.hpp"

#include <gtest/gtest.h>
#include <cmath>
#include <array>
#include <algorithm>
#include <map>
#include <Eigen/Cholesky>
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
const CodeCorrectionContext kIndependent{IonosphereCorrectionSource::ExternalIndependent,"synthetic-iono","synthetic-tropo"};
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
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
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
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto r=fusion::solve_spp_epoch(s,at(150),at(150),antenna_states(),0,{code()},evaluate,[](const EpochProductLink&){return 1.0;});
    EXPECT_EQ(r.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(r.solution);
    ASSERT_TRUE(r.selection && r.selection->plan);
}



/** @brief Independent vacuum light-time reference for a static native APC satellite.
 * @param sat ECEF satellite position. @param receiver ECEF receiver position.
 * @return Range in metres, including Earth rotation during transit. */
double static_range(const Eigen::Vector3d& sat,const Eigen::Vector3d& receiver) {
    double tau=(sat-receiver).norm()/kSpeedOfLightMps;
    for(int i=0;i<12;++i) {
        const double a=kGpsEarthRotationRadps*tau;
        const Eigen::Vector3d rotated(std::cos(a)*sat.x()+std::sin(a)*sat.y(),
            -std::sin(a)*sat.x()+std::cos(a)*sat.y(),sat.z());
        tau=(rotated-receiver).norm()/kSpeedOfLightMps;
    }
    return kSpeedOfLightMps*tau;
}

/** @brief Independent static APC/CLK/OSB reference, varying additive path gradient
 * and partial precise coverage. */
TEST(Spp, PreciseIndependentReference) {
    const auto truth=receiver().position_ecef_m;
    constexpr double rx_clock=4321.0;
    constexpr double sv_clock=2e-4;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{}, "FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::map<SatelliteId,Eigen::Vector3d> positions,gradients;
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth+directions[i]*22000000.0;
        const Eigen::Vector3d grad=0.02*directions[(i+1)%directions.size()];
        positions.emplace(sat,pos);gradients.emplace(sat,grad);
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25+i*0.1,{},3*i+3)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        r.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+5.0+2.4+0.3+(1.25+i*0.1)*1e-9*kSpeedOfLightMps;
        requests.push_back(r);
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL1Ca;
    model.periodic_relativity=PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,{}};
    auto s=selector(ProductMode::Precise,std::move(b));
    auto seed=antenna_states();seed.broadcast.reset();
    seed.precise->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto path=[&](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const auto grad=gradients.at(link.request.observation.satellite);
        auto c=corrections();
        c.other_code_m+=grad.dot(g.link.antenna.position_ecef_m-truth);
        return fusion::SppPathTerms{c,grad,kIndependent};
    };
    std::size_t weight_calls=0;
    const auto noise=[&](const EpochProductLink&)->std::optional<double>{++weight_calls;return 2.0;};
    const auto t=at(150).add_ns(73384000);
    const auto r=fusion::solve_spp_epoch(s,t,t,seed,0,requests,path,noise);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection && r.linear_diagnostics);
    EXPECT_EQ(r.solution->mode,ProductMode::Precise);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    EXPECT_LT((r.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,rx_clock,1e-3);
    EXPECT_EQ(r.solution->rows.size(),6u);
    EXPECT_EQ(r.solution->distinct_satellites,6u);
    EXPECT_EQ(weight_calls,12u);
    EXPECT_FALSE(r.solution->frozen_path_jacobian);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,7u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,6u);
    Eigen::MatrixXd H(6,4);
    for(std::size_t i=0;i<r.solution->rows.size();++i) {
        const auto sat=r.solution->rows[i].satellite;
        const auto pos=positions.at(sat);
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(static_range(pos,truth+dx)-static_range(pos,truth-dx))+
                gradients.at(sat)(j);
        }
        H(i,3)=1;
    }
    const Eigen::Matrix4d expected=4.0*(H.transpose()*H).ldlt().solve(Eigen::Matrix4d::Identity());
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
}

/** @brief Independent static APC/CLK/OSB reference, varying additive path gradient
 * and partial precise coverage. */
TEST(Spp, PreciseCorrelatedMulticode) {
    const auto truth=receiver().position_ecef_m;
    constexpr double rx_clock=4321.0;
    constexpr double sv_clock=2e-4;
    constexpr double ifb_q=2.75,ifb_i=-1.0,ifb_sigma=0.4;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{}, "FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::map<SatelliteId,Eigen::Vector3d> positions,gradients;
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        r.observation.pseudorange_m.standard_deviation=1.0;
        r.observation.cn0_dbhz={45.0,MeasurementStatus::Valid,{}};
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth+directions[i]*22000000.0;
        const Eigen::Vector3d grad=0.02*directions[(i+1)%directions.size()];
        positions.emplace(sat,pos);gradients.emplace(sat,grad);
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25+i*0.1,{},3*i+3)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        r.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+5.0+2.4+0.3+(1.25+i*0.1)*1e-9*kSpeedOfLightMps;
        requests.push_back(r);
        auto l5=r;l5.observation.signal=SignalId::GpsL5Q;
        auto bias=osb("C5Q",3.0,{},100+i);
        bias.satellite=sat;bias.svn="G"+std::to_string(100+i);
        bia.records.push_back(bias);
        const double gamma=std::pow(1575420000.0/1176450000.0,2);
        l5.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+gamma*5.0+2.4+0.3+3.0e-9*kSpeedOfLightMps+ifb_q;
        requests.push_back(l5);
        if(i==0) {
            auto l5i=l5;l5i.observation.signal=SignalId::GpsL5I;
            auto ib=osb("C5I",3.0,{},200+i);
            ib.satellite=sat;ib.svn="G"+std::to_string(100+i);
            bia.records.push_back(ib);
            *l5i.observation.pseudorange_m.value+=ifb_i-ifb_q;
            requests.push_back(l5i);
        }
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.periodic_relativity=PeriodicRelativity::Included;
    const auto zero_offset=[](SatelliteId sat,SignalId sig,GnssTime t)->std::optional<SatelliteAntennaOffset>{
        return SatelliteAntennaOffset{sat,sig,t,"IGS20","antenna",Eigen::Vector3d::Zero(),Eigen::Vector3d::Zero()};
    };
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,zero_offset};
    auto s=selector(ProductMode::Precise,b);
    auto seed=antenna_states();seed.broadcast.reset();
    seed.precise->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto path=[&](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const auto grad=gradients.at(link.request.observation.satellite);
        auto c=corrections();
        c.other_code_m+=grad.dot(g.link.antenna.position_ecef_m-truth);
        return fusion::SppPathTerms{c,grad,kIndependent};
    };
    std::size_t weight_calls=0;
    CodeNoisePolicy noise_policy;
    noise_policy.multipath_zenith_sigma_m=0;
    noise_policy.precise={1.5,0};
    noise_policy.zenith_tropo_sigma_m=0.5;
    noise_policy.zenith_iono_l1_sigma_m=0.3;
    noise_policy.iono_mapping=ElevationMapping::Cosecant;
    /* This synthetic geometry includes below-horizon directions by construction.
     * Inject a common external elevation to isolate the stochastic model math. */
    constexpr double elevation=0.523598775598298873;
    const auto noise=[&](const EpochProductLink& link,const CodeCorrectionContext& context){
        ++weight_calls;
        return evaluate_code_noise(link.request.observation,elevation,ProductMode::Precise,context,noise_policy);
    };
    const auto t=at(150).add_ns(73384000);
    fusion::SppPolicy spp_policy;spp_policy.receiver_id="synthetic";
    spp_policy.receiver_bias_calibration.emplace(SignalId::GpsL5Q,
        fusion::SppReceiverBiasCalibration{"synthetic-q",at(0),at(360),ifb_q,ifb_sigma});
    spp_policy.receiver_bias_calibration.emplace(SignalId::GpsL5I,
        fusion::SppReceiverBiasCalibration{"synthetic-i",at(0),at(360),ifb_i,0.2});
    const auto r=fusion::solve_spp_epoch_correlated(s,t,t,seed,0,requests,path,noise,spp_policy);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection && r.linear_diagnostics);
    EXPECT_EQ(r.solution->mode,ProductMode::Precise);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    EXPECT_LT((r.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,rx_clock,1e-3);
    EXPECT_EQ(r.solution->rows.size(),12u);
    EXPECT_EQ(r.solution->distinct_satellites,6u);
    EXPECT_EQ(weight_calls,26u);
    EXPECT_FALSE(r.solution->frozen_path_jacobian);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,7u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,6u);
    Eigen::MatrixXd H(12,4);
    for(std::size_t i=0;i<r.solution->rows.size();++i) {
        const auto sat=r.solution->rows[i].satellite;
        const auto pos=positions.at(sat);
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(static_range(pos,truth+dx)-static_range(pos,truth-dx))+
                gradients.at(sat)(j);
        }
        H(i,3)=1;
    }
    const auto& R=r.solution->measurement_covariance_m2;
    ASSERT_EQ(R.rows(),12);
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    EXPECT_NEAR(R(0,1),1.5*1.5+1.0*1.0+0.6*0.6*gamma,1e-12);
    ASSERT_EQ(r.noise_diagnostics.size(),13u);
    EXPECT_TRUE(r.noise_diagnostics[0].result.used_receiver_sigma);
    EXPECT_TRUE(r.noise_diagnostics[0].result.used_cn0);
    EXPECT_EQ(R(0,2),0.0);
    EXPECT_NEAR(R(1,3),ifb_sigma*ifb_sigma,1e-12);
    EXPECT_EQ(r.solution->clock_reference_signal,SignalId::GpsL1Ca);
    EXPECT_EQ(r.solution->applied_receiver_bias_calibration.size(),1u);
    ASSERT_EQ(r.exclusions.size(),1u);
    EXPECT_EQ(r.exclusions[0].reason,fusion::SppExclusionReason::DuplicateFrequency);
    ASSERT_TRUE(r.final_weight_consistent);EXPECT_TRUE(*r.final_weight_consistent);
    const Eigen::Matrix4d expected=(H.transpose()*R.ldlt().solve(H)).ldlt().solve(Eigen::Matrix4d::Identity());
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
    EXPECT_EQ(r.solution->degrees_of_freedom,8);

    // The exact reference code is safe without any non-reference calibration.
    // All L5 rows (including I/Q) must be explicitly excluded.
    auto uncalibrated=selector(ProductMode::Precise,b);
    const auto single=fusion::solve_spp_epoch_correlated(uncalibrated,t,t,seed,0,requests,path,noise);
    ASSERT_EQ(single.status,fusion::SppStatus::Success);
    ASSERT_TRUE(single.solution);
    EXPECT_EQ(single.solution->rows.size(),6u);
    ASSERT_EQ(single.exclusions.size(),7u);
    for(const auto& e:single.exclusions)
        EXPECT_EQ(e.reason,fusion::SppExclusionReason::UncalibratedReceiverBias);

    // Expired calibration is equally inadmissible; I is deliberately removed.
    auto expired_policy=spp_policy;
    expired_policy.receiver_bias_calibration.at(SignalId::GpsL5Q).valid_until=at(100);
    expired_policy.receiver_bias_calibration.erase(SignalId::GpsL5I);
    auto expired=selector(ProductMode::Precise,b);
    const auto stale=fusion::solve_spp_epoch_correlated(expired,t,t,seed,0,requests,path,noise,expired_policy);
    ASSERT_EQ(stale.status,fusion::SppStatus::Success);
    ASSERT_TRUE(stale.solution);EXPECT_EQ(stale.solution->rows.size(),6u);

    // Same-epoch code-derived ionosphere is not admissible under independent-noise WLS.
    auto endogenous=selector(ProductMode::Precise,b);
    const auto bad_path=[&](const EpochProductLink& link) {
        auto p=path(link);
        p->correction_context.ionosphere_source=IonosphereCorrectionSource::SameEpochCodeDerived;
        return p;
    };
    const auto rejected=fusion::solve_spp_epoch_correlated(endogenous,t,t,seed,0,requests,bad_path,noise,spp_policy);
    EXPECT_EQ(rejected.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(rejected.solution);
    ASSERT_EQ(rejected.exclusions.size(),13u);
    for(const auto& e:rejected.exclusions)
        EXPECT_EQ(e.reason,fusion::SppExclusionReason::UnsupportedCorrectionProvenance);

    // The actual filter estimates can be shared by L1/L5 code at the same epoch.
    const auto filtered_path=[&](const EpochProductLink& link) {
        auto p=path(link);
        const auto sat=link.request.observation.satellite;
        const double g=0.02/kGpsL1L5Kappa;
        IonosphereEstimate e{t,1,5.0,0,0,Eigen::Matrix3d::Zero(),
            IonosphereAnchor::ExternalPrior,"synthetic-gim","synthetic-gf",g,false,2.0,
            "synthetic",sat,SignalId::GpsL5Q};
        e.covariance(0,0)=0.36+g*g*2.0;
        p->correction_context=filtered_ionosphere_context(e,"synthetic-kf","synthetic-tropo");
        return p;
    };
    auto filtered_selector=selector(ProductMode::Precise,b);
    const auto filtered=fusion::solve_spp_epoch_correlated(filtered_selector,t,t,seed,0,requests,
        filtered_path,noise,spp_policy);
    ASSERT_EQ(filtered.status,fusion::SppStatus::Success);
    ASSERT_TRUE(filtered.solution);
    EXPECT_EQ(filtered.solution->rows.size(),12u);
    EXPECT_LT((filtered.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_EQ(filtered.ionosphere_covariance_diagnostics.size(),6u);
    for(const auto& d:filtered.ionosphere_covariance_diagnostics)
        EXPECT_EQ(d.method,IonosphereCovarianceMethod::MatchedPairPropagation);
    EXPECT_FALSE(filtered.solution->measurement_covariance_m2.isApprox(R,1e-6));

    const auto initialized_path=[&](const EpochProductLink& link) {
        auto p=filtered_path(link);
        auto& c=*p->correction_context.filtered;
        c.current_code_sensitivity=1/kGpsL1L5Kappa;
        c.posterior_variance_m2=2/(kGpsL1L5Kappa*kGpsL1L5Kappa);
        c.initialized_this_epoch=true;
        return p;
    };
    auto init_selector=selector(ProductMode::Precise,b);
    const auto init=fusion::solve_spp_epoch_correlated(init_selector,t,t,seed,0,requests,
        initialized_path,noise,spp_policy);
    ASSERT_EQ(init.status,fusion::SppStatus::Success);
    ASSERT_TRUE(init.solution);
    EXPECT_EQ(init.solution->rows.size(),6u);
    EXPECT_LT((init.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_EQ(std::count_if(init.exclusions.begin(),init.exclusions.end(),[](const auto& e){
        return e.reason==fusion::SppExclusionReason::RedundantIonosphereFreeCode;
    }),6);
    // Unknown provenance alone is not a hard rejection.
    auto unknown_selector=selector(ProductMode::Precise,b);
    const auto unknown_path=[&](const EpochProductLink& link) {
        auto p=path(link);p->correction_context={};return p;
    };
    const auto unknown=fusion::solve_spp_epoch_correlated(unknown_selector,t,t,seed,0,requests,
        unknown_path,noise,spp_policy);
    ASSERT_EQ(unknown.status,fusion::SppStatus::Success);
    ASSERT_TRUE(unknown.solution);
    EXPECT_EQ(unknown.solution->rows.size(),12u);
    EXPECT_EQ(unknown.accepted_correction_contexts[0].ionosphere_source,IonosphereCorrectionSource::Unknown);

    // A masked link may re-enter ONLY at an outer boundary, and weights may change.
    auto reweighted=selector(ProductMode::Precise,b);
    const auto moving_noise=[&](const EpochProductLink& link,const CodeCorrectionContext& context) {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const bool far=(g.link.antenna.position_ecef_m-truth).norm()>100;
        auto report=evaluate_code_noise(link.request.observation,elevation,ProductMode::Precise,context,noise_policy);
        if(far && link.request.observation.satellite.number==6 &&
           link.request.observation.signal==SignalId::GpsL5Q) {
            report.status=CodeNoiseStatus::BelowElevationMask;report.terms.reset();
        } else if(far && report.terms) report.terms->tracking_sigma_m*=2;
        return report;
    };
    const auto rw=fusion::solve_spp_epoch_correlated(reweighted,t,t,seed,0,requests,path,moving_noise,spp_policy);
    ASSERT_EQ(rw.status,fusion::SppStatus::Success);
    ASSERT_TRUE(rw.solution && rw.final_weight_consistent);
    EXPECT_TRUE(*rw.final_weight_consistent);
    EXPECT_EQ(rw.outer_reweights,1u);
    EXPECT_EQ(rw.solution->rows.size(),12u);
    EXPECT_TRUE(rw.solution->measurement_covariance_m2.isApprox(R,1e-12));

    auto frozen=selector(ProductMode::Precise,b);
    auto frozen_policy=spp_policy;frozen_policy.max_outer_reweights=0;
    const auto fr=fusion::solve_spp_epoch_correlated(frozen,t,t,seed,0,requests,path,moving_noise,frozen_policy);
    ASSERT_EQ(fr.status,fusion::SppStatus::Success);
    ASSERT_TRUE(fr.solution && fr.final_weight_consistent);
    EXPECT_FALSE(*fr.final_weight_consistent);
    EXPECT_EQ(fr.solution->rows.size(),11u);
    EXPECT_EQ(fr.outer_reweights,0u);

    // Nonzero deterministic perturbations: compare both state and objective to
    // an independent finite-difference nonlinear GLS reference.
    auto perturbed=requests;
    for(auto& req:perturbed) {
        const int sat=req.observation.satellite.number;
        const double error=(sat%2?1.0:-1.0)*(0.4*sat+
            (req.observation.signal==SignalId::GpsL1Ca?0.3:1.1));
        if(req.observation.pseudorange_m.value) *req.observation.pseudorange_m.value+=error;
    }
    auto nonzero=selector(ProductMode::Precise,b);
    const auto nz=fusion::solve_spp_epoch_correlated(nonzero,t,t,seed,0,perturbed,path,noise,spp_policy);
    ASSERT_EQ(nz.status,fusion::SppStatus::Success);
    ASSERT_TRUE(nz.solution);
    const auto& rows=nz.solution->rows;
    ASSERT_EQ(rows.size(),12u);
    Eigen::MatrixXd Rref=Eigen::MatrixXd::Zero(12,12);
    Eigen::VectorXd observations(12);
    for(Eigen::Index i=0;i<12;++i) {
        const auto& row=rows[static_cast<std::size_t>(i)];
        const auto it=std::find_if(perturbed.begin(),perturbed.end(),[&](const auto& req){
            return req.observation.satellite==row.satellite && req.observation.signal==row.signal;
        });
        ASSERT_TRUE(it!=perturbed.end() && it->observation.pseudorange_m.value);
        observations(i)=*it->observation.pseudorange_m.value;
        const double gi=row.signal==SignalId::GpsL1Ca?1.0:gamma;
        for(Eigen::Index j=0;j<12;++j) {
            const auto& other=rows[static_cast<std::size_t>(j)];
            const double gj=other.signal==SignalId::GpsL1Ca?1.0:gamma;
            Rref(i,j)=(i==j?1.0:0.0)+(row.satellite==other.satellite?3.25+0.36*gi*gj:0.0)+
                (row.signal==SignalId::GpsL5Q && other.signal==SignalId::GpsL5Q?ifb_sigma*ifb_sigma:0.0);
        }
    }
    EXPECT_TRUE(nz.solution->measurement_covariance_m2.isApprox(Rref,1e-12));
    const auto predict=[&](const Eigen::Vector4d& x) {
        Eigen::VectorXd y(12);
        for(Eigen::Index i=0;i<12;++i) {
            const auto& row=rows[static_cast<std::size_t>(i)];
            const bool l1=row.signal==SignalId::GpsL1Ca;
            const double osb_ns=l1?1.25+0.1*(row.satellite.number-1):3.0;
            y(i)=static_range(positions.at(row.satellite),x.head<3>())+x(3)-
                kSpeedOfLightMps*sv_clock+5.0*(l1?1.0:gamma)+2.4+0.3+
                osb_ns*1e-9*kSpeedOfLightMps+(l1?0.0:ifb_q)+
                gradients.at(row.satellite).dot(x.head<3>()-truth);
        }
        return y;
    };
    const auto jacobian=[&](const Eigen::Vector4d& x) {
        Eigen::MatrixXd J(12,4);
        for(int j=0;j<4;++j) {
            const Eigen::Vector4d dx=0.5*Eigen::Vector4d::Unit(j);
            J.col(j)=predict(x+dx)-predict(x-dx);
        }
        return J;
    };
    Eigen::Vector4d xref;xref<<truth,rx_clock;
    const Eigen::LDLT<Eigen::MatrixXd> rfactor(Rref);
    for(int i=0;i<8;++i) {
        const Eigen::MatrixXd J=jacobian(xref);
        const Eigen::VectorXd v=observations-predict(xref);
        const Eigen::Matrix4d info=J.transpose()*rfactor.solve(J);
        const Eigen::Vector4d increment=info.ldlt().solve(J.transpose()*rfactor.solve(v));
        xref+=increment;
    }
    const Eigen::VectorXd vref=observations-predict(xref);
    EXPECT_LT((nz.solution->position_ecef_m-xref.head<3>()).norm(),1e-3);
    EXPECT_NEAR(nz.solution->clock_bias_m,xref(3),1e-3);
    EXPECT_GT(nz.solution->weighted_residual_sum_squares,0.01);
    EXPECT_NEAR(nz.solution->weighted_residual_sum_squares,vref.dot(rfactor.solve(vref)),1e-5);
    const Eigen::MatrixXd Jref=jacobian(xref);
    const Eigen::Matrix4d info=Jref.transpose()*rfactor.solve(Jref);
    EXPECT_TRUE(nz.solution->covariance.isApprox(info.ldlt().solve(Eigen::Matrix4d::Identity()),1e-6));
}

}
}

namespace navref::gnss {
namespace {

/** @brief Verify nonzero velocity/drift, raw Hz conversion, partial coverage,
 * duplicate fallback and fixed-position affine model at a nonzero seed. */
TEST(Doppler, BroadcastVelocityAndClockDrift) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double drift=13.75;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<8;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.required={false,false,true};
        r.observation.satellite=e.satellite;
        const auto terms=corrections();
        const auto& g=*geometry.geometry;
        const double rate=g.range_rate_mps+drift-kSpeedOfLightMps*g.satellite.clock_drift_sps*
            g.transmission_time_rate+*terms.troposphere_rate_mps-*terms.ionosphere_l1_rate_mps+
            terms.other_phase_rate_mps;
        const auto lambda=wavelength_m(r.observation.signal);
        ASSERT_TRUE(lambda);
        r.observation.doppler_hz.value=-rate/ *lambda;
        r.observation.doppler_hz.standard_deviation=0.25+0.1*i;
        if(i==0) {
            auto bad=r;bad.observation.signal=SignalId::GpsL5Q;
            bad.observation.doppler_hz.standard_deviation.reset();
            requests.push_back(bad);
        }
        records.push_back(e);requests.push_back(r);
        if(i==1) {auto duplicate=r;duplicate.observation.signal=SignalId::GpsL5I;
            requests.push_back(duplicate);}
    }
    auto missing=requests.back();missing.observation.satellite.number=30;requests.push_back(missing);
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{},std::nullopt);
    auto seed=antenna_states();seed.broadcast->velocity_ecef_mps=Eigen::Vector3d(-20,10,0);
    auto path=[](const EpochProductLink& link)->std::optional<PathCorrections> {
        if(link.request.observation.satellite.number==8) return std::nullopt;
        return corrections();
    };
    const auto result=fusion::solve_doppler_epoch(s,t,t,seed,requests,path,fusion::raw_doppler_sigma);
    ASSERT_EQ(result.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(result.solution && result.selection && result.selection->plan);
    const auto& v=*result.solution;
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-7);
    EXPECT_NEAR(v.clock_drift_mps,drift,1e-7);
    EXPECT_EQ(v.rows.size(),7u);
    EXPECT_EQ(v.degrees_of_freedom,3);
    EXPECT_LT(v.weighted_residual_sum_squares,1e-10);
    EXPECT_TRUE(v.covariance.allFinite());
    EXPECT_GT(v.covariance.diagonal().minCoeff(),0.0);
    EXPECT_EQ(v.mode,ProductMode::Broadcast);
    const auto again=fusion::solve_doppler_plan(*result.selection->plan,path,fusion::raw_doppler_sigma);
    ASSERT_TRUE(again.solution);
    EXPECT_LT((again.solution->velocity_ecef_mps-v.velocity_ecef_mps).norm(),1e-12);
}

/** @brief A single precise link cannot determine the four velocity states. */
TEST(Doppler, InsufficientAndExplicitPathRate) {
    auto s=selector(ProductMode::Precise,bundle());
    auto r=code();r.required={false,false,true};
    r.observation.doppler_hz.standard_deviation=0.5;
    const auto result=fusion::solve_doppler_epoch(s,at(150),at(150),antenna_states(),{r},
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());},
        fusion::raw_doppler_sigma);
    ASSERT_TRUE(result.selection && result.selection->plan);
    EXPECT_EQ(result.status,fusion::DopplerStatus::InsufficientDoppler);
    const auto missing=fusion::solve_doppler_plan(*result.selection->plan,
        [](const EpochProductLink&){auto p=corrections();p.phase_rate_availability=CorrectionAvailability::Unspecified;
            return std::optional<PathCorrections>(p);},fusion::raw_doppler_sigma);
    EXPECT_EQ(missing.status,fusion::DopplerStatus::InsufficientDoppler);
    ASSERT_EQ(missing.exclusions.size(),1u);
    EXPECT_EQ(missing.exclusions.front().reason,fusion::DopplerExclusionReason::MissingPath);
}


/** @brief Verify precise APC/CLK velocity with independent finite-difference
 * light-time reference and unequal absolute Doppler sigmas. */
TEST(Doppler, PreciseIndependentReference) {
    const auto truth=receiver();
    const double drift=4.5,sv_drift=3e-10,dt=0.25;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{},"FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::vector<EpochLinkRequest> requests;
    Eigen::MatrixXd H(6,4);
    Eigen::VectorXd sigmas(6);
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();r.required={false,false,true};
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth.position_ecef_m+directions[i]*22000000.0;
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),2e-4+sv_drift*j*30,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25,{},3*i+3)}) {
            record.satellite=sat;record.svn="G"+std::to_string(100+i);bia.records.push_back(record);
        }
        const double rate=(static_range(pos,truth.position_ecef_m+truth.velocity_ecef_mps*dt)-
            static_range(pos,truth.position_ecef_m-truth.velocity_ecef_mps*dt))/(2*dt);
        const auto p=corrections();
        const double z=(1+sv_drift)*rate+drift-kSpeedOfLightMps*sv_drift+
            *p.troposphere_rate_mps-*p.ionosphere_l1_rate_mps+p.other_phase_rate_mps;
        const double lambda=*wavelength_m(r.observation.signal);
        r.observation.doppler_hz.value=-z/lambda;
        r.observation.doppler_hz.standard_deviation=0.2+0.05*i;
        sigmas(i)=lambda* *r.observation.doppler_hz.standard_deviation;
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(1+sv_drift)*(static_range(pos,truth.position_ecef_m+dx)-
                static_range(pos,truth.position_ecef_m-dx));
        }
        H(i,3)=1;
        requests.push_back(r);
    }
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL1Ca;model.periodic_relativity=PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,{}};
    auto s=selector(ProductMode::Precise,std::move(b));
    auto seed=antenna_states();seed.precise->velocity_ecef_mps.setZero();
    const auto t=at(150).add_ns(73384000);
    const auto r=fusion::solve_doppler_epoch(s,t,t,seed,requests,
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());},
        fusion::raw_doppler_sigma);
    ASSERT_EQ(r.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    EXPECT_LT((r.solution->velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-5);
    EXPECT_NEAR(r.solution->clock_drift_mps,drift,1e-5);
    const Eigen::MatrixXd A=(H.array().colwise()/sigmas.array()).matrix();
    const Eigen::Matrix4d expected=(A.transpose()*A).ldlt().solve(Eigen::Matrix4d::Identity());
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
}

}
}
