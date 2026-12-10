#include "navref/gnss/precise_products.hpp"
#include "navref/io/precise_products_reader.hpp"
#include "navref/math/physical_constants.hpp"
#include <Eigen/Geometry>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

constexpr SatelliteId kSatellite{Constellation::Gps,12};

/** @brief Construct a GPST fixture epoch. @param second Seconds after week start.
 * @return Exact time. */
GnssTime time_at(int second) {
    return GnssTime::from_week_tow(2087,
        static_cast<std::int64_t>(second)*kNanosecondsPerSecond);
}

/** @brief Construct a polynomial ECEF trajectory. @param t Seconds.
 * @return Position in meters. */
Eigen::Vector3d position(double t) {
    return {21000000+100*t+0.01*t*t,
            12000000-50*t+0.02*t*t,
            18000000+30*t-0.005*t*t+0.00001*t*t*t};
}

/** @brief Construct one nine-node SP3 product. @return Orbit product. */
Sp3Data orbit_product() {
    Sp3Data out{"orbit","IGS20","COD",30,{},{}};
    for(int i=0;i<9;++i) {
        out.satellites[kSatellite].push_back(
            {time_at(30*i),position(30*i),false,false,false,"orbit"});
    }
    return out;
}

/** @brief Construct a linear clock series. @return Native CLK product. */
ClockData clock_product() {
    ClockData out{"clock",false,{},{}};
    for(int i=0;i<=8;++i) {
        out.satellites[kSatellite].push_back(
            {time_at(30*i),2e-4+2e-12*30*i,1e-11,"clock"});
    }
    return out;
}

/** @brief Format a clock header line. @param body Field content.
 * @param tag Header label. @param width Label offset. @return Formatted line. */
std::string header(std::string body,const std::string& tag,std::size_t width=60) {
    body.resize(width,' ');
    return body+tag+"\n";
}

/** @brief Build a compact SP3-d fixture with one optional missing/predicted sample.
 * @param missing Whether first X coordinate is missing.
 * @param flagged Whether first node is flagged.
 * @return Native ASCII fixture. */
std::string sp3_text(bool missing=false,bool flagged=false) {
    std::ostringstream first;
    first<<"#dP2020  1  5  0  0  0.00000000"<<std::setw(8)<<3
         <<" ORBIT IGS20 FIT  COD";
    std::string line=first.str();
    std::string out=line+"\n";
    std::ostringstream second;
    second<<"## "<<std::setw(4)<<2087<<" "<<std::fixed<<std::setprecision(8)
          <<std::setw(15)<<0.0<<" "<<std::setw(14)<<30.0
          <<" 58853 0.0000000000000\n";
    out+=second.str();
    out+="+    1   G12\n";
    out+="%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n";
    out+="%f  1.2500000  1.025000000  0.00000000000 0.000000000000000\n";
    for(int i=0;i<3;++i) {
        std::ostringstream epoch;
        epoch<<"*  2020  1  5  0 "<<std::setw(2)<<(i/2)<<" "
             <<std::fixed<<std::setprecision(8)<<std::setw(11)<<((i%2)*30.0)<<"\n";
        out+=epoch.str();
        std::ostringstream record;
        const Eigen::Vector3d p=position(30*i)/1000;
        record<<"PG12"<<std::fixed<<std::setprecision(6)
              <<std::setw(14)<<(i==0&&missing?0:p.x())
              <<std::setw(14)<<p.y()<<std::setw(14)<<p.z()
              <<std::setw(14)<<999999.999999;
        auto row=record.str();
        row.resize(80,' ');
        row.replace(61,2," 2"); row.replace(64,2," 3"); row.replace(67,2,"99");
        if(i==0&&flagged) {
            row.resize(80,' ');
            row[74]='E';
            row[78]='M';
            row[79]='P';
        }
        out+=row+"\n";
    }
    return out+"EOF\n";
}

/** @brief Build a mixed RINEX clock fixture. @param with_time Include GPS time label.
 * @param version RINEX version. @return ASCII fixture. */
std::string clk_text(bool with_time=true,const std::string& version="3.04") {
    std::string first="     "+version;
    first.resize(version=="3.04"?21:20,' ');
    first+="C";
    std::string out=header(first,"RINEX VERSION / TYPE",version=="3.04"?65:60);
    if(with_time) out+=header("   GPS","TIME SYSTEM ID",version=="3.04"?65:60);
    out+=header("","END OF HEADER",version=="3.04"?65:60);
    out+="AS G12 2020 01 05 00 00 00.000000  2  2.000000000000D-04  1.0E-11\n";
    out+="AR STATION 2020 01 05 00 00 00.000000  4  0.0  1.0\n";
    out+="   0.0  1.0\n";
    out+="AS E12 2020 01 05 00 00 00.000000  1  0.0\n";
    out+="AS G12 2020 01 05 00 00 30.000000  1  2.000000600000E-04\n";
    return out;
}

/** @brief Verify SP3 native units, epoch, frame, missing fields and flags. */
TEST(PreciseReader, Sp3UnitsAndFlags) {
    std::istringstream in(sp3_text(true,true));
    const auto p=io::read_sp3(in,"fixture");
    EXPECT_EQ(p.frame,"IGS20");
    EXPECT_EQ(p.agency,"COD");
    EXPECT_DOUBLE_EQ(p.interval_s,30);
    const auto& s=p.satellites.at(kSatellite);
    ASSERT_EQ(s.size(),3u);
    EXPECT_EQ(s[0].time,time_at(0));
    EXPECT_EQ(s[2].time,time_at(60));
    EXPECT_FALSE(s[0].position_ecef_m);
    EXPECT_TRUE(s[0].maneuver && s[0].predicted && s[0].clock_event);
    ASSERT_TRUE(s[1].position_ecef_m);
    EXPECT_LT((*s[1].position_ecef_m-position(30)).norm(),0.002);
    EXPECT_FALSE(s[1].maneuver || s[1].predicted || s[1].clock_event);
    ASSERT_TRUE(s[1].position_sigma_m[0] && s[1].position_sigma_m[1]);
    EXPECT_NEAR(*s[1].position_sigma_m[0],0.0015625,1e-14);
    EXPECT_NEAR(*s[1].position_sigma_m[1],0.001953125,1e-14);
    EXPECT_FALSE(s[1].position_sigma_m[2]);
}

/** @brief Verify CLK time policy, D exponents, continuation and exact satellite selection. */
TEST(PreciseReader, ClockRecordsAndTime) {
    for(const std::string version:{"3.04","3.00","2.00"}) {
        std::istringstream in(clk_text(true,version));
        const auto p=io::read_clk(in,"fixture");
        EXPECT_FALSE(p.assumed_gps_time);
        ASSERT_EQ(p.satellites.size(),1u);
        const auto& s=p.satellites.at(kSatellite);
        ASSERT_EQ(s.size(),2u);
        EXPECT_EQ(s[0].time,time_at(0));
        EXPECT_EQ(s[1].time,time_at(30));
        EXPECT_DOUBLE_EQ(s[0].bias_s,2e-4);
        ASSERT_TRUE(s[0].sigma_s);
        EXPECT_DOUBLE_EQ(*s[0].sigma_s,1e-11);
        EXPECT_FALSE(s[1].sigma_s);
    }
    std::istringstream missing(clk_text(false,"3.00"));
    EXPECT_THROW(static_cast<void>(io::read_clk(missing,"fixture")),std::runtime_error);
    std::istringstream allowed(clk_text(false,"3.00"));
    EXPECT_TRUE(io::read_clk(allowed,"fixture",true).assumed_gps_time);
    std::istringstream mandatory(clk_text(false,"3.04"));
    EXPECT_THROW(static_cast<void>(io::read_clk(mandatory,"fixture",true)),std::runtime_error);
    auto invalid=clk_text();
    invalid.replace(invalid.find("GPS"),3,"UTC");
    std::istringstream utc(invalid);
    EXPECT_THROW(static_cast<void>(io::read_clk(utc,"fixture",true)),std::runtime_error);
}

/** @brief Verify strict malformed/truncated inputs fail rather than produce partial products. */
TEST(PreciseReader, RejectMalformedProducts) {
    auto text=sp3_text();
    text.erase(text.find("EOF"));
    std::istringstream truncated(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(truncated,"fixture")),std::runtime_error);
    text=sp3_text();
    text[2]='V';
    std::istringstream velocity(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(velocity,"fixture")),std::runtime_error);
    text=clk_text();
    text+="AS G12 2020 01 05 00 01 00.000000  3  1.0\n";
    std::istringstream clk(text);
    EXPECT_THROW(static_cast<void>(io::read_clk(clk,"fixture")),std::runtime_error);
}

/** @brief Explicit legacy interpolation for the algebraic polynomial fixture.
 * @return Nine nodes, direct ECEF, no rotation. */
PreciseInterpolationPolicy polynomial_policy() {
    PreciseInterpolationPolicy p;
    p.orbit_nodes=9;
    p.rotate_orbit_nodes=false;
    return p;
}

/** @brief Compare polynomial orbit and both analytic derivatives with closed form. */
TEST(PreciseProducts, AnalyticOrbitAndClock) {
    const PreciseProducts products({orbit_product()},{clock_product()},polynomial_policy());
    for(int second:{0,15,75,120,225,240}) {
        const auto r=products.evaluate(kSatellite,time_at(second));
        ASSERT_TRUE(r.orbit && r.clock);
        const double t=second;
        const Eigen::Vector3d v(100+0.02*t,-50+0.04*t,30-0.01*t+0.00003*t*t);
        const Eigen::Vector3d a(0.02,0.04,-0.01+0.00006*t);
        EXPECT_LT((r.orbit->position_ecef_m-position(t)).norm(),1e-7);
        EXPECT_LT((r.orbit->velocity_ecef_mps-v).norm(),1e-7);
        EXPECT_LT((r.orbit->acceleration_ecef_mps2-a).norm(),1e-8);
        EXPECT_NEAR(r.clock->bias_s,2e-4+2e-12*t,1e-18);
        ASSERT_TRUE(r.clock->drift_sps);
        EXPECT_NEAR(*r.clock->drift_sps,2e-12,1e-20);
        EXPECT_EQ(r.orbit->source_id,"orbit");
        EXPECT_EQ(r.clock->source_id,"clock");
        ASSERT_TRUE(r.clock->sigma_indicator_s);
        EXPECT_NEAR(*r.clock->sigma_indicator_s,1e-11,1e-25);
    }
}

/** @brief Verify coverage, stencil gaps, maneuver/prediction flags and no fallback. */
TEST(PreciseProducts, OrbitAvailabilityAndPrecedence) {
    auto p=orbit_product();
    const auto c=clock_product();
    const PreciseProducts provider({p},{c},polynomial_policy());
    EXPECT_EQ(provider.evaluate(kSatellite,time_at(241)).orbit_status,PreciseStatus::OutsideCoverage);
    EXPECT_EQ(provider.evaluate({Constellation::Gps,11},time_at(100)).clock_status,
              PreciseStatus::MissingSatellite);
    p.satellites[kSatellite][4].position_ecef_m.reset();
    auto r=PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(120));
    EXPECT_EQ(r.orbit_status,PreciseStatus::InvalidOrbit);
    EXPECT_FALSE(r.orbit);
    p=orbit_product();
    p.satellites[kSatellite][4].maneuver=true;
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::Maneuver);
    p=orbit_product();
    p.satellites[kSatellite][4].predicted=true;
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::PredictedOrbit);
    p=orbit_product();
    p.satellites[kSatellite].pop_back();
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::InsufficientNodes);
    p=orbit_product();
    p.satellites[kSatellite][4].time=time_at(121);
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::Gap);
}

/** @brief Verify clock gap, jump, coarse SP3 events and missing sigma. */
TEST(PreciseProducts, ClockAvailabilityAndEvents) {
    auto p=orbit_product();
    auto c=clock_product();
    c.satellites[kSatellite][1].sigma_s.reset();
    auto r=PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(15));
    ASSERT_TRUE(r.clock);
    EXPECT_FALSE(r.clock->sigma_indicator_s);
    c.satellites[kSatellite].erase(c.satellites[kSatellite].begin()+1);
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(15)).clock_status,
              PreciseStatus::Gap);
    c=clock_product();
    c.satellites[kSatellite][1].bias_s+=1e-6;
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(15)).clock_status,
              PreciseStatus::ClockJump);
    c=clock_product();
    p.satellites[kSatellite][1].clock_event=true;
    r=PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,time_at(15));
    EXPECT_EQ(r.clock_status,PreciseStatus::ClockEvent);
    EXPECT_TRUE(r.orbit);
    EXPECT_FALSE(r.clock);
}

/** @brief Reject invalid policies or malformed externally constructed series. */
TEST(PreciseProducts, InvalidConfiguration) {
    PreciseInterpolationPolicy policy;
    policy.orbit_nodes=4;
    EXPECT_THROW(static_cast<void>(PreciseProducts({orbit_product()},{clock_product()},policy)),
                 std::invalid_argument);
    auto p=orbit_product();
    p.satellites[kSatellite][1].time=p.satellites[kSatellite][0].time;
    EXPECT_THROW(static_cast<void>(PreciseProducts({p},{clock_product()})),
                 std::invalid_argument);
}

/** @brief Evaluate an ideal inclined circular orbit in ECEF coordinates.
 * @param t Seconds from fixture epoch. @return ECEF position. */
Eigen::Vector3d circular_position(double t) {
    const double n=2*kPi/43182.0,u=n*t+0.8;
    const double radius=26560000,inc=55*kPi/180;
    const Eigen::Vector3d inertial(radius*std::cos(u),
        radius*std::sin(u)*std::cos(inc),radius*std::sin(u)*std::sin(inc));
    return Eigen::AngleAxisd(-kWgs84EarthRotationRadps*t,Eigen::Vector3d::UnitZ())*inertial;
}

/** @brief Evaluate analytic ECEF orbit velocity. @param t Seconds.
 * @return ECEF coordinate derivative. */
Eigen::Vector3d circular_velocity(double t) {
    const double n=2*kPi/43182.0,u=n*t+0.8,inc=55*kPi/180,r=26560000;
    const Eigen::Vector3d v(-r*n*std::sin(u),r*n*std::cos(u)*std::cos(inc),
                           r*n*std::cos(u)*std::sin(inc));
    return Eigen::AngleAxisd(-kWgs84EarthRotationRadps*t,Eigen::Vector3d::UnitZ())*v-
        Eigen::Vector3d(0,0,kWgs84EarthRotationRadps).cross(circular_position(t));
}

/** @brief Build one source of sampled circular orbit. @param source Source ID.
 * @param start First sample index. @param count Sample count. @param interval Cadence.
 * @return Orbit product. */
Sp3Data circular_product(const std::string& source,int start,int count,int interval) {
    Sp3Data out{source,"IGS20","COD",static_cast<double>(interval),{},{},"FIT",{}};
    for(int i=start;i<start+count;++i) {
        const auto t=i*interval;
        out.satellites[kSatellite].push_back({time_at(t),circular_position(t),
            false,false,false,source,{0.003,0.004,0.005}});
    }
    return out;
}

/** @brief Compare default rotated eleven-node interpolation with analytic GPS orbit.
 * Includes one-sided edges, 300/900 s cadence, velocity and acceleration. */
TEST(PreciseProducts, CircularOrbitInterpolation) {
    for(int interval:{300,900}) {
        const auto p=circular_product("orbit",0,20,interval);
        const PreciseProducts provider({p},{clock_product()});
        for(double f:{0.0,0.5,4.5,9.5,18.5,19.0}) {
            const int t=static_cast<int>(f*interval);
            const auto result=provider.evaluate(kSatellite,time_at(t));
            ASSERT_TRUE(result.orbit);
            EXPECT_LT((result.orbit->position_ecef_m-circular_position(t)).norm(),0.01);
            EXPECT_LT((result.orbit->velocity_ecef_mps-circular_velocity(t)).norm(),0.0001);
            const Eigen::Vector3d a=(circular_velocity(t+0.1)-circular_velocity(t-0.1))/0.2;
            EXPECT_LT((result.orbit->acceleration_ecef_mps2-a).norm(),1e-6);
            ASSERT_TRUE(result.orbit->node_sigma_max_m[0]);
            EXPECT_DOUBLE_EQ(*result.orbit->node_sigma_max_m[0],0.003);
        }
    }
}

/** @brief Stitch two homogeneous products across a full-cadence daily seam. */
TEST(PreciseProducts, CrossDayOrbitAndCompatibility) {
    auto a=circular_product("day-a",80,16,900);
    auto b=circular_product("day-b",96,16,900);
    const auto t=time_at(95*900+450);
    const PreciseProducts provider({a,b},{clock_product()}, {},{"verified-final",false});
    const auto r=provider.evaluate(kSatellite,t);
    ASSERT_TRUE(r.orbit);
    EXPECT_EQ(r.orbit->source_ids.size(),2u);
    EXPECT_LT((r.orbit->position_ecef_m-circular_position(95*900+450)).norm(),0.01);
    EXPECT_THROW(static_cast<void>(PreciseProducts({a,b},{clock_product()})),std::invalid_argument);
    auto incompatible=b;
    incompatible.frame="IGS14";
    EXPECT_THROW(static_cast<void>(PreciseProducts({a,incompatible},{clock_product()},
        {},{"verified-final",false})),std::invalid_argument);
    auto shifted=b;
    for(auto& sample:shifted.satellites[kSatellite]) sample.position_ecef_m->x()+=10;
    EXPECT_EQ(PreciseProducts({a,shifted},{clock_product()}, {},{"verified-final",false})
        .evaluate(kSatellite,t).orbit_status,PreciseStatus::IncompatibleProducts);
}

/** @brief Fill a missing node only from an explicitly compatible overlapping source. */
TEST(PreciseProducts, CompatibleOverlap) {
    auto a=circular_product("a",0,16,300);
    auto b=circular_product("b",0,16,300);
    a.satellites[kSatellite][7].position_ecef_m.reset();
    const auto r=PreciseProducts({a,b},{clock_product()}, {},{"final",false})
        .evaluate(kSatellite,time_at(2100));
    ASSERT_TRUE(r.orbit);
    EXPECT_EQ(r.orbit->source_ids.size(),2u);
    b.satellites[kSatellite][6].position_ecef_m->x()+=1;
    EXPECT_THROW(static_cast<void>(PreciseProducts({a,b},{clock_product()}, {},
        {"final",false})),std::invalid_argument);
}

/** @brief Check CLK cross-file segments, drift-aware jumps and exact-node bias. */
TEST(PreciseProducts, ClockSeamAndIndependentAvailability) {
    auto a=clock_product(),b=clock_product();
    a.source_id="clock-a"; b.source_id="clock-b";
    auto& as=a.satellites[kSatellite];auto& bs=b.satellites[kSatellite];
    as.erase(as.begin()+4,as.end());bs.erase(bs.begin(),bs.begin()+4);
    for(auto& s:as) s.source_id=a.source_id;
    for(auto& s:bs) s.source_id=b.source_id;
    const auto p=orbit_product();
    const auto t=time_at(105);
    const auto enabled=PreciseProducts({p},{a,b},polynomial_policy(),{"final",true});
    const auto r=enabled.evaluate(kSatellite,t);
    ASSERT_TRUE(r.clock && r.clock->drift_sps);
    EXPECT_EQ(r.clock->source_ids.size(),2u);
    EXPECT_NEAR(*r.clock->drift_sps,2e-12,1e-20);
    EXPECT_EQ(PreciseProducts({p},{a,b},polynomial_policy(),{"final",false})
        .evaluate(kSatellite,t).clock_status,PreciseStatus::IncompatibleProducts);
    for(auto& s:bs) s.bias_s+=20e-9;
    const auto jump=PreciseProducts({p},{a,b},polynomial_policy(),{"final",true})
        .evaluate(kSatellite,t);
    EXPECT_EQ(jump.clock_status,PreciseStatus::ClockJump);
    auto single=clock_product();single.satellites[kSatellite].erase(single.satellites[kSatellite].begin()+1,
        single.satellites[kSatellite].end());
    const auto exact=PreciseProducts({p},{single},polynomial_policy()).evaluate(kSatellite,time_at(0));
    ASSERT_TRUE(exact.clock);
    EXPECT_EQ(exact.clock_status,PreciseStatus::Success);
    EXPECT_EQ(exact.clock_drift_status,PreciseStatus::InsufficientNodes);
    EXPECT_FALSE(exact.clock->drift_sps);
    auto c=clock_product();
    for(std::size_t i=4;i<c.satellites[kSatellite].size();++i)
        c.satellites[kSatellite][i].bias_s+=20e-9;
    EXPECT_EQ(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,t).clock_status,
              PreciseStatus::ClockJump);
    c=clock_product();
    for(std::size_t i=0;i<c.satellites[kSatellite].size();++i)
        c.satellites[kSatellite][i].bias_s=2e-4+2e-9*30*i;
    EXPECT_TRUE(PreciseProducts({p},{c},polynomial_policy()).evaluate(kSatellite,t).clock);
}

/** @brief Detect declared clock reference changes within one source. */
TEST(PreciseProducts, ClockReferenceBoundary) {
    auto c=clock_product();
    c.metadata.reference_groups={{time_at(0),time_at(90),{"A"}},
        {time_at(120),time_at(240),{"B"}}};
    const auto p=orbit_product();
    const PreciseProducts provider({p},{c},polynomial_policy());
    EXPECT_EQ(provider.evaluate(kSatellite,time_at(105)).clock_status,
              PreciseStatus::ClockReferenceBoundary);
    const auto exact=provider.evaluate(kSatellite,time_at(90));
    ASSERT_TRUE(exact.clock);
    EXPECT_TRUE(exact.clock->drift_sps);
}

/** @brief Reject SP3 satellite roster omissions, invalid flags and time mismatch. */
TEST(PreciseReader, SatelliteListIntegrity) {
    auto text=sp3_text();
    text.replace(text.find("G12"),3,"G11");
    std::istringstream wrong_id(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(wrong_id,"fixture")),std::runtime_error);
    text=sp3_text();
    const auto record=text.find("PG12");
    text.erase(record,text.find('\n',record)-record+1);
    std::istringstream missing(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(missing,"fixture")),std::runtime_error);
    text=sp3_text();
    text.replace(text.find("2087"),4,"2086");
    std::istringstream wrong_week(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(wrong_week,"fixture")),std::runtime_error);
    text=sp3_text();
    text[text.find("PG12")+74]='X';
    std::istringstream bad_flag(text);
    EXPECT_THROW(static_cast<void>(io::read_sp3(bad_flag,"fixture")),std::runtime_error);
}

/** @brief Retain structured CLK compatibility and dated reference-group metadata. */
TEST(PreciseReader, ClockMetadata) {
    auto text=clk_text();
    const auto pos=text.find("END OF HEADER")-65;
    text.insert(pos,header("COD  CODE","ANALYSIS CENTER",65)+
        header("G    2 C1W C2W","SYS / # / OBS TYPES",65)+
        header("G tool bias.bia","SYS / DCBS APPLIED",65)+
        header("G tool igs.atx","SYS / PCVS APPLIED",65)+
        header("     1 2020 1 5 0 0 0.0 2020 1 5 0 0 30.0","# OF CLK REF",65)+
        header("REF1","ANALYSIS CLK REF",65));
    std::istringstream in(text);
    const auto p=io::read_clk(in,"fixture");
    EXPECT_EQ(p.metadata.analysis_center,"COD");
    EXPECT_EQ(p.metadata.observation_types.size(),1u);
    EXPECT_EQ(p.metadata.dcbs_applied.size(),1u);
    EXPECT_EQ(p.metadata.pcvs_applied.size(),1u);
    ASSERT_EQ(p.metadata.reference_groups.size(),1u);
    EXPECT_EQ(p.metadata.reference_groups[0].first,time_at(0));
    EXPECT_EQ(p.metadata.reference_groups[0].last,time_at(30));
    EXPECT_EQ(p.metadata.reference_groups[0].references[0],"REF1");
}

/** @brief Parse real IGS Final numerical records and compare with independently
 * evaluated Lagrange interpolation at an off-grid epoch. */
TEST(PreciseProducts, RealIgsFinalRegression) {
    /* RTKLIB test/data/sp3/igs15904.sp3 (blob 7ab532493ba763351e1f75b76300270b0b6afc89)
     * and igs15904.clk (blob 0937f5b87841a896fd75de705a9687cd2304cbbf).
     * Reduced to G12 and 16 SP3 epochs; numerical records unchanged.
     * CLK is the published test excerpt, legacy GPST explicitly assumed.
     * See docs/precise-product-validation.md for provenance. */
    std::istringstream sp3(R"SP3(#cP2010  7  1  0  0  0.00000000      16 ORBIT IGS05 HLM  IGS
## 1590 345600.00000000   900.00000000 55378 0.0000000000000
+    1   G12
%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc
%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc
%f  1.2500000  1.025000000  0.00000000000  0.000000000000000
%f  0.0000000  0.000000000  0.00000000000  0.000000000000000
%i    0    0    0    0      0      0      0      0         0
%i    0    0    0    0      0      0      0      0         0
/* FINAL ORBIT COMBINATION FROM WEIGHTED AVERAGE OF:        
/* cod emr esa gfz grg jpl mit ngs sio                      
/* REFERENCED TO IGS TIME (IGST) AND TO WEIGHTED MEAN POLE: 
/* PCV:IGS05_1585 OL/AL:FES2004  NONE     Y  ORB:CMB CLK:CMB
*  2010  7  1  0  0  0.00000000
PG12 -22010.104346  12052.674963  -8418.142318    -98.434635 10  6  9  90       
*  2010  7  1  0 15  0.00000000
PG12 -22854.685694  12080.879697  -5686.414398    -98.430797 10  7  9  84       
*  2010  7  1  0 30  0.00000000
PG12 -23400.374669  12042.094444  -2855.802005    -98.427150  9  7  9  97       
*  2010  7  1  0 45  0.00000000
PG12 -23651.454223  11897.872488     24.461981    -98.423490  9  8  9 111       
*  2010  7  1  1  0  0.00000000
PG12 -23621.031540  11612.328652   2904.306516    -98.419755  9  8  9 117       
*  2010  7  1  1 15  0.00000000
PG12 -23330.418337  11153.722774   5733.720001    -98.416297  9  8  9 103       
*  2010  7  1  1 30  0.00000000
PG12 -22808.200140  10495.882639   8463.643163    -98.413011  8  8  9  93       
*  2010  7  1  1 45  0.00000000
PG12 -22089.033227   9619.409169  11046.839487    -98.409241  8  9  9 163       
*  2010  7  1  2  0  0.00000000
PG12 -21212.218792   8512.615991  13438.726280    -98.405550  8  9  8 100       
*  2010  7  1  2 15  0.00000000
PG12 -20220.112475   7172.166586  15598.150764    -98.401914  8  9  8 118       
*  2010  7  1  2 30  0.00000000
PG12 -19156.433481   5603.384842  17488.097259    -98.398423  8  9  8 122       
*  2010  7  1  2 45  0.00000000
PG12 -18064.540758   3820.228135  19076.313422    -98.394528  8  9  8  98       
*  2010  7  1  3  0  0.00000000
PG12 -16985.744171   1844.925595  20335.845659    -98.390842  8  9  7  95       
*  2010  7  1  3 15  0.00000000
PG12 -15957.716301   -292.702660  21245.476007    -98.387205  7 10  6 103       
*  2010  7  1  3 30  0.00000000
PG12 -15013.065630  -2556.217304  21790.054986    -98.383305  7 10  6 103       
*  2010  7  1  3 45  0.00000000
PG12 -14178.124763  -4903.783716  21960.727072    -98.379598  6 10  5  93       
EOF
)SP3");
    std::istringstream clk(R"CLK(     3.00           C                                       RINEX VERSION / TYPE
CCLOCK              IGSACC @ NOAA NGS                       PGM / RUN BY / DATE 
GPS week: 1590   Day: 4   MJD: 55378                        COMMENT             
THE COMBINED CLOCKS ARE A WEIGHTED AVERAGE OF:              COMMENT             
  cod emr esa mit gfz jpl                                   COMMENT             
THE FOLLOWING REFERENCE CLOCKS WERE USED BY ACs:            COMMENT             
  ONSA AMC2 BRUS WSRT USN3                                  COMMENT             
THE COMBINED CLOCKS ARE ALIGNED TO GPS TIME                 COMMENT             
USING THE SATELLITE BROADCAST EPHEMERIDES                   COMMENT             
All clocks have been re-aligned to the IGS time scale: IGST COMMENT             
    15                                                      LEAP SECONDS        
     2    AR    AS                                          # / TYPES OF DATA   
IGS  IGSACC @ NOAA NGS                                      ANALYSIS CENTER     
G                   igs05_1585.atx                          SYS / PCVS APPLIED  
                                                            END OF HEADER       
AS G12  2010 07 01 00 00  0.000000  2   -9.843463482185e-05  9.239125447250e-12
AS G12  2010 07 01 00 05  0.000000  2   -9.843317422925e-05  1.096332285990e-11
AS G12  2010 07 01 00 10  0.000000  2   -9.843179547542e-05  6.782483356510e-12
AS G12  2010 07 01 00 15  0.000000  2   -9.843079688622e-05  7.997493993770e-12
AS G12  2010 07 01 00 20  0.000000  2   -9.842966131505e-05  7.861656457430e-12
AS G12  2010 07 01 00 25  0.000000  2   -9.842834915389e-05  1.182883921600e-11
AS G12  2010 07 01 00 30  0.000000  2   -9.842714990979e-05  1.087107825670e-11
AS G12  2010 07 01 00 35  0.000000  2   -9.842601727651e-05  1.146341373790e-11
AS G12  2010 07 01 00 40  0.000000  2   -9.842476863772e-05  1.393786804540e-11
AS G12  2010 07 01 00 45  0.000000  2   -9.842348955307e-05  1.550426226360e-11
AS G12  2010 07 01 00 50  0.000000  2   -9.842253866468e-05  1.725528779750e-11
AS G12  2010 07 01 00 55  0.000000  2   -9.842105253096e-05  1.541000026950e-11
)CLK");
    auto orbit=io::read_sp3(sp3,"igs15904-sp3-excerpt");
    auto clock=io::read_clk(clk,"igs15904-clk-excerpt",true);
    ASSERT_EQ(orbit.satellites.at(kSatellite).size(),16u);
    ASSERT_GE(clock.satellites.at(kSatellite).size(),2u);
    EXPECT_EQ(orbit.frame,"IGS05");
    EXPECT_EQ(clock.metadata.analysis_center,"IGS");
    PreciseInterpolationPolicy policy;
    policy.max_clock_gap_s=300;
    const PreciseProducts products({orbit},{clock},policy);
    const auto start=GnssTime::from_week_tow(1590,345600LL*kNanosecondsPerSecond);
    const auto r=products.evaluate(kSatellite,start.add_ns(6750LL*kNanosecondsPerSecond));
    ASSERT_TRUE(r.orbit);
    const Eigen::Vector3d expected(-21667736.823383447,9095212.050674127,12269357.667506376);
    EXPECT_LT((r.orbit->position_ecef_m-expected).norm(),1e-5);
    const auto c=products.evaluate(kSatellite,start.add_ns(150LL*kNanosecondsPerSecond));
    ASSERT_TRUE(c.clock && c.clock->drift_sps);
    EXPECT_NEAR(c.clock->bias_s,-0.00009843390452555,1e-16);
    EXPECT_NEAR(*c.clock->drift_sps,4.868641999972167e-12,1e-18);
}

}
}
