#include "navref/gnss/precise_bias.hpp"
#include "navref/io/bias_sinex_reader.hpp"

#include <gtest/gtest.h>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

constexpr SatelliteId kSat{Constellation::Gps,12};
constexpr double kScale=kSpeedOfLightMps*1e-9;
constexpr double kAlpha=1575420000.0*1575420000.0/
    (1575420000.0*1575420000.0-1227600000.0*1227600000.0);
constexpr double kBeta=1-kAlpha;

/** @brief GPST fixture epoch. @param seconds Seconds after 2020-01-05 midnight.
 * @return Exact query time. */
GnssTime at(int seconds) {
    return GnssTime::from_week_tow(2087,
        static_cast<std::int64_t>(seconds)*kNanosecondsPerSecond);
}

/** @brief Construct a fixed-width native record. @param kind Bias type.
 * @param a First observable. @param b Second observable or blank.
 * @param value Estimate in native units. @param slope Optional slope.
 * @param svn Vehicle identity. @param unit Native unit. @param station Station scope.
 * @return Formatted solution record. */
std::string row(const std::string& kind,const std::string& a,const std::string& b,
    double value,std::optional<double> slope={},const std::string& svn="G063",
    const std::string& unit="ns",const std::string& station="") {
    std::ostringstream out;
    out<<" "<<std::left<<std::setw(4)<<kind<<" "<<std::setw(4)<<svn
       <<" G12 "<<std::setw(9)<<station<<" "<<std::setw(4)<<a<<" "<<std::setw(4)<<b
       <<" 2020:005:00000 2020:005:00100 "<<std::setw(4)<<unit<<" "
       <<std::right<<std::scientific<<std::setprecision(14)<<std::setw(21)<<value
       <<" "<<std::setprecision(5)<<std::setw(11)<<0.01;
    if(slope) out<<" "<<std::setprecision(14)<<std::setw(21)<<*slope
                  <<" "<<std::setprecision(5)<<std::setw(11)<<0.001;
    return out.str()+"\n";
}

/** @brief Construct a complete small BIA file. @param mode Absolute or relative.
 * @param rows Solution records. @param reference Include declared IF reference.
 * @return ASCII product. */
std::string fixture(char mode,const std::vector<std::string>& rows,bool reference=true) {
    std::ostringstream out;
    out<<"%=BIA 1.00 COD 2020:005:00200 COD 2020:005:00000 2020:005:00100 "
       <<mode<<" "<<std::setfill('0')<<std::setw(8)<<rows.size()<<"\n"
       <<"+FILE/REFERENCE\n DESCRIPTION         Fixture\n-FILE/REFERENCE\n"
       <<"+BIAS/DESCRIPTION\n BIAS_MODE "<<(mode=='A'?"ABSOLUTE":"RELATIVE")
       <<"\n TIME_SYSTEM G\n";
    if(reference) out<<" SATELLITE_CLOCK_REFERENCE_OBSERVABLES G C1W C2W\n";
    out<<"-BIAS/DESCRIPTION\n+BIAS/SOLUTION\n";
    for(const auto& r:rows) out<<r;
    out<<"-BIAS/SOLUTION\n%=ENDBIA\n";
    return out.str();
}

/** @brief Parse a complete fixture. @param text Native ASCII. @return Product. */
BiasSinexData parse(const std::string& text) {
    std::istringstream in(text);
    return io::read_bias_sinex(in,"bia");
}

/** @brief Construct explicit compatible clock datum. @return Binding. */
ClockBiasBinding binding() {
    return {"cod-final",{"clk","clk-next"},"C1W","C2W",0.2};
}

/** @brief Construct native clock with exact query identity. @param t Query time.
 * @return Clock with provenance and epoch binding. */
PreciseClock clock_at(GnssTime t) {
    return {1e-4,std::nullopt,std::nullopt,t,t,"clk",{"clk"},kSat,t};
}

/** @brief Construct reference OSBs satisfying IF zero datum.
 * @return Native solution lines with C5Q offset and rate. */
std::vector<std::string> osbs() {
    return {row("OSB","C1W","",2*kBeta),row("OSB","C2W","",-2*kAlpha),
        row("OSB","C5Q","",3,0.01),row("OSB","L5Q","",0.25,{}, "G063","cyc"),
        row("OSB","C1C","",1,{},"G063","ns","STATION")};
}

/** @brief Verify fixed fields, phase units, slope and skipped receiver records. */
TEST(BiasSinexReader, NativeRecords) {
    const auto p=parse(fixture('A',osbs()));
    EXPECT_EQ(p.mode,BiasMode::Absolute);
    EXPECT_EQ(p.agency,"COD");
    EXPECT_EQ(p.time_system,"G");
    ASSERT_TRUE(p.gps_clock_reference);
    EXPECT_EQ(p.gps_clock_reference->first,"C1W");
    EXPECT_EQ(p.gps_clock_reference->second,"C2W");
    ASSERT_EQ(p.records.size(),4u);
    EXPECT_EQ(p.skipped_records,1u);
    const auto& r=p.records[2];
    EXPECT_EQ(r.satellite,kSat);
    EXPECT_EQ(r.svn,"G063");
    EXPECT_EQ(r.obs1,"C5Q");
    EXPECT_EQ(r.valid_from,at(0));
    EXPECT_EQ(r.valid_until,at(100));
    ASSERT_TRUE(r.slope && r.slope_sigma);
    EXPECT_DOUBLE_EQ(*r.slope,0.01);
    EXPECT_EQ(p.records[3].unit,BiasUnit::Cycles);
}

/** @brief Verify native OSB sign, midpoint slope, strict signal and interval. */
TEST(PreciseBias, AbsoluteOsb) {
    const PreciseBiasStore store(parse(fixture('A',osbs())),binding());
    for(int t:{0,50,99}) {
        const auto r=store.code_bias(kSat,SignalId::GpsL5Q,at(t),clock_at(at(t)));
        ASSERT_TRUE(r.bias);
        EXPECT_EQ(r.status,PreciseBiasStatus::Success);
        EXPECT_NEAR(r.bias->predicted_range_bias_m,kScale*(3+0.01*(t-50)),1e-12);
        EXPECT_NEAR(r.bias->rate_mps,kScale*0.01,1e-14);
        EXPECT_EQ(r.bias->valid_from,at(0));
        EXPECT_EQ(r.bias->valid_until,at(100));
        EXPECT_EQ(r.bias->source_lines.size(),3u);
        EXPECT_EQ(r.bias->datum_id,"cod-final");
    }
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5I,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::MissingBias);
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL1Ca,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::MissingBias);
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(100),clock_at(at(100))).status,
        PreciseBiasStatus::MissingBias);
}

/** @brief Validate DSB chain conversion, reversed edge and redundant closure. */
TEST(PreciseBias, DifferentialGraphAndIfDatum) {
    const std::vector<std::string> records{
        row("DSB","C1W","C2W",2),row("DSB","C1C","C1W",1),
        row("DSB","C5Q","C1C",3,0.02),row("DSB","C5Q","C2W",6,0.02),
        row("DSB","C5I","C5X",9)};
    const PreciseBiasStore store(parse(fixture('R',records,false)),binding());
    const auto r=store.code_bias(kSat,SignalId::GpsL5Q,at(25),clock_at(at(25)));
    ASSERT_TRUE(r.bias);
    EXPECT_NEAR(r.bias->predicted_range_bias_m,kScale*(3.5+2*kBeta),1e-12);
    EXPECT_NEAR(r.bias->rate_mps,0.02*kScale,1e-14);
    EXPECT_EQ(r.bias->source_lines.size(),4u);
    const auto c=store.code_bias(kSat,SignalId::GpsL1Ca,at(50),clock_at(at(50)));
    ASSERT_TRUE(c.bias);
    EXPECT_NEAR(c.bias->predicted_range_bias_m,kScale*(1+2*kBeta),1e-12);
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5I,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::MissingBias);
}

/** @brief Refuse disconnected datum, inconsistent cycles and conflicting SVN. */
TEST(PreciseBias, UnobservableOrConflictingGraph) {
    auto records=std::vector<std::string>{row("DSB","C5Q","C1W",2)};
    auto query=[&](const auto& rs) {
        const PreciseBiasStore store(parse(fixture('R',rs)),binding());
        return store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status;
    };
    EXPECT_EQ(query(records),PreciseBiasStatus::MissingReference);
    records.push_back(row("DSB","C1W","C2W",1));
    records.push_back(row("DSB","C5Q","C2W",9));
    EXPECT_EQ(query(records),PreciseBiasStatus::ConflictingBias);
    records.back()=row("DSB","C5Q","C2W",3,0.1);
    EXPECT_EQ(query(records),PreciseBiasStatus::ConflictingBias);
    records.back()=row("DSB","C5Q","C2W",3,{},"G064");
    EXPECT_EQ(query(records),PreciseBiasStatus::ConflictingBias);
}

/** @brief Reject absolute products with missing or contradictory reference biases. */
TEST(PreciseBias, AbsoluteReferenceChecks) {
    auto records=osbs();
    records.erase(records.begin());
    const PreciseBiasStore missing(parse(fixture('A',records)),binding());
    EXPECT_EQ(missing.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::MissingReference);
    records=osbs();
    records[0]=row("OSB","C1W","",0);
    const PreciseBiasStore conflict(parse(fixture('A',records)),binding());
    EXPECT_EQ(conflict.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::ConflictingBias);
    records=osbs();
    records.push_back(records[2]);
    const PreciseBiasStore duplicate(parse(fixture('A',records)),binding());
    EXPECT_EQ(duplicate.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::ConflictingBias);
    EXPECT_THROW(static_cast<void>(PreciseBiasStore(parse(fixture('A',osbs(),false)),binding())),
        std::invalid_argument);
}

/** @brief Verify binding against actual native clock source, satellite and epoch. */
TEST(PreciseBias, ClockIdentityAndDatum) {
    const PreciseBiasStore store(parse(fixture('A',osbs())),binding());
    auto c=clock_at(at(50));
    c.source_ids.push_back("unrelated");
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    c=clock_at(at(50)); c.satellite.number=11;
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    c=clock_at(at(49));
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    auto b=binding(); b.reference1="C1C";
    EXPECT_THROW(static_cast<void>(PreciseBiasStore(parse(fixture('A',osbs())),b)),
        std::invalid_argument);
    b=binding();b.reference2="C1C";
    EXPECT_THROW(static_cast<void>(PreciseBiasStore(parse(fixture('R',{row("DSB","C1W","C1C",1)},false)),b)),
        std::invalid_argument);
}

/** @brief Verify clock provider fills the actual identity required for bias lookup. */
TEST(PreciseBias, NativeClockProviderBinding) {
    Sp3Data orbit{"orbit","IGS20","COD",30,{},{},"FIT",{}};
    orbit.satellites[kSat].push_back({at(0),Eigen::Vector3d(1,2,3),false,false,false,"orbit"});
    ClockData clock{"clk",false,{},{}};
    clock.satellites[kSat]={{at(0),1e-4,{}, "clk"},{at(100),1e-4,{}, "clk"}};
    PreciseInterpolationPolicy policy;policy.max_clock_gap_s=100;
    const PreciseProducts products({orbit},{clock},policy);
    const auto result=products.evaluate(kSat,at(50));
    ASSERT_TRUE(result.clock);
    EXPECT_EQ(result.clock->satellite,kSat);
    EXPECT_EQ(result.clock->query_time,at(50));
    const PreciseBiasStore store(parse(fixture('A',osbs())),binding());
    EXPECT_TRUE(store.code_bias(kSat,SignalId::GpsL5Q,at(50),*result.clock).bias);
}

/** @brief Reject invalid native time, mode, record count, unit and truncated files. */
TEST(BiasSinexReader, InvalidProducts) {
    auto s=fixture('A',osbs());s.replace(s.find("TIME_SYSTEM G"),13,"TIME_SYSTEM UTC");
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
    s=fixture('A',osbs());s.erase(s.find("%=ENDBIA"));
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
    s=fixture('A',osbs());s.replace(s.find("00000005"),8,"00000004");
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(fixture('A',{row("OSB","C5Q","",1,{},"G063","cyc")}))),
        std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(fixture('A',{row("DSB","C1W","C2W",1)}))),
        std::runtime_error);
    s=fixture('A',osbs());const auto pos=s.find("2020:005:00100",s.find("+BIAS/SOLUTION"));
    s.replace(pos,14,"0000:000:00000");
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
}

}
}
