#include "navref/gnss/precise_products.hpp"
#include "navref/io/precise_products_reader.hpp"

#include <gtest/gtest.h>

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
    out+="%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n";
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

/** @brief Compare polynomial orbit and both analytic derivatives with closed form. */
TEST(PreciseProducts, AnalyticOrbitAndClock) {
    const PreciseProducts products({orbit_product()},{clock_product()});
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
        EXPECT_NEAR(r.clock->drift_sps,2e-12,1e-20);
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
    const PreciseProducts provider({p},{c});
    EXPECT_EQ(provider.evaluate(kSatellite,time_at(241)).orbit_status,PreciseStatus::OutsideCoverage);
    EXPECT_EQ(provider.evaluate({Constellation::Gps,11},time_at(100)).clock_status,
              PreciseStatus::MissingSatellite);
    p.satellites[kSatellite][4].position_ecef_m.reset();
    auto r=PreciseProducts({p,orbit_product()},{c}).evaluate(kSatellite,time_at(120));
    EXPECT_EQ(r.orbit_status,PreciseStatus::InvalidOrbit);
    EXPECT_FALSE(r.orbit);
    p=orbit_product();
    p.satellites[kSatellite][4].maneuver=true;
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::Maneuver);
    p=orbit_product();
    p.satellites[kSatellite][4].predicted=true;
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::PredictedOrbit);
    p=orbit_product();
    p.satellites[kSatellite].pop_back();
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::InsufficientNodes);
    p=orbit_product();
    p.satellites[kSatellite][4].time=time_at(121);
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(120)).orbit_status,
              PreciseStatus::Gap);
}

/** @brief Verify clock gap, jump, coarse SP3 events and missing sigma. */
TEST(PreciseProducts, ClockAvailabilityAndEvents) {
    auto p=orbit_product();
    auto c=clock_product();
    c.satellites[kSatellite][1].sigma_s.reset();
    auto r=PreciseProducts({p},{c}).evaluate(kSatellite,time_at(15));
    ASSERT_TRUE(r.clock);
    EXPECT_FALSE(r.clock->sigma_indicator_s);
    c.satellites[kSatellite].erase(c.satellites[kSatellite].begin()+1);
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(15)).clock_status,
              PreciseStatus::Gap);
    c=clock_product();
    c.satellites[kSatellite][1].bias_s+=1e-6;
    EXPECT_EQ(PreciseProducts({p},{c}).evaluate(kSatellite,time_at(15)).clock_status,
              PreciseStatus::ClockJump);
    c=clock_product();
    p.satellites[kSatellite][1].clock_event=true;
    r=PreciseProducts({p},{c}).evaluate(kSatellite,time_at(15));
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

}
}
