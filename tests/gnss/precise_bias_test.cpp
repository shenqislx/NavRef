#include "navref/gnss/precise_bias.hpp"
#include "navref/io/bias_sinex_reader.hpp"

#include <gtest/gtest.h>
#include <algorithm>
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
    return {"cod-final",{"clk","clk-next"},"C1W","C2W",0.2,"COD-test"};
}

/** @brief Construct native clock with exact query identity. @param t Query time.
 * @return Clock with provenance and epoch binding. */
PreciseClock clock_at(GnssTime t) {
    return {1e-4,std::nullopt,std::nullopt,t,t,"clk",{"clk"},kSat,t,
        ClockDatum{"cod-final","C1W","C2W","COD-test"}};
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
    const PreciseProducts products({orbit},{clock},policy,
        {"",false,ClockDatum{"cod-final","C1W","C2W","COD-test"}});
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
    s.replace(pos,14,"2020:005:00000");
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
}

/** @brief Recognize generic GPS ISB without treating it as a satellite bias. */
TEST(BiasSinexReader, SystemBiasScope) {
    auto sys=row("ISB","C1W","C2W",0);
    sys.replace(6,4,"G   ");sys.replace(11,3,"G  ");
    const auto p=parse(fixture('R',{sys,row("DSB","C1W","C2W",2),
        row("DSB","C5Q","C1W",4)}));
    ASSERT_EQ(p.records.size(),3u);
    EXPECT_EQ(p.records.front().scope,BiasScope::System);
    const PreciseBiasStore store(p,binding());
    const auto r=store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(r.bias);
    EXPECT_TRUE(r.bias->reference_verified);
    EXPECT_NEAR(r.bias->predicted_range_bias_m,kScale*(4+2*kBeta),1e-12);
}

/** @brief Refuse nonzero reference ISB in a clock datum defined by zero IF bias. */
TEST(PreciseBias, NonzeroIsbDatum) {
    auto sys=row("ISB","C1W","C2W",3);
    sys.replace(6,4,"G   ");sys.replace(11,3,"G  ");
    for(const auto& isb:{sys,row("ISB","C2W","C1W",3)}) {
        const PreciseBiasStore store(parse(fixture('R',{isb,row("DSB","C1W","C2W",2),
            row("DSB","C5Q","C1W",4)})),binding());
        EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
            PreciseBiasStatus::ConflictingBias);
    }
}

/** @brief Compare equal-weight loop fit and verify invariance to input ordering. */
TEST(PreciseBias, GraphOrderInvariance) {
    auto rows=std::vector<std::string>{row("DSB","C1W","C2W",2),
        row("DSB","C5Q","C1W",4),row("DSB","C5Q","C2W",6.15)};
    const PreciseBiasStore a(parse(fixture('R',rows)),binding());
    std::reverse(rows.begin(),rows.end());
    const PreciseBiasStore b(parse(fixture('R',rows)),binding());
    const auto x=a.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    const auto y=b.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(x.bias && y.bias);
    EXPECT_NEAR(x.bias->predicted_range_bias_m,kScale*(4.05+2.05*kBeta),1e-12);
    EXPECT_NEAR(x.bias->predicted_range_bias_m,y.bias->predicted_range_bias_m,1e-14);
}

/** @brief Downweight an imprecise redundant edge without treating its sigma as covariance. */
TEST(PreciseBias, WeightedBiasResolution) {
    auto weak=row("DSB","C5Q","C2W",6.15);
    weak.replace(92,11," 1.0000E+00");
    const PreciseBiasStore store(parse(fixture('R',{row("DSB","C1W","C2W",2),
        row("DSB","C5Q","C1W",4),weak})),binding());
    const auto r=store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(r.bias);
    const double shift=0.15/(10000+2);
    EXPECT_NEAR(r.bias->predicted_range_bias_m,kScale*(4+shift+(2+shift)*kBeta),1e-12);
}

/** @brief Stop cache validity when another record starts or ends. */
TEST(PreciseBias, ActiveIntervalBoundary) {
    auto records=osbs();
    auto duplicate=records[2];
    duplicate.replace(35,14,"2020:005:00050");
    duplicate.replace(50,14,"2020:005:00075");
    records.push_back(duplicate);
    const PreciseBiasStore store(parse(fixture('A',records)),binding());
    const auto early=store.code_bias(kSat,SignalId::GpsL5Q,at(25),clock_at(at(25)));
    ASSERT_TRUE(early.bias);
    EXPECT_EQ(early.bias->valid_until,at(50));
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::ConflictingBias);
    const auto late=store.code_bias(kSat,SignalId::GpsL5Q,at(75),clock_at(at(75)));
    ASSERT_TRUE(late.bias);
    EXPECT_EQ(late.bias->valid_from,at(75));
    EXPECT_NEAR(late.bias->predicted_range_bias_m,kScale*3.25,1e-12);
}

/** @brief Support one-sided and fully open intervals with defined slope reference. */
TEST(PreciseBias, OpenEndedValidity) {
    auto records=osbs();
    records.erase(records.begin()+3,records.end());
    for(auto& r:records) r.replace(50,14,"0000:000:00000");
    const PreciseBiasStore future(parse(fixture('A',records)),binding());
    const auto x=future.code_bias(kSat,SignalId::GpsL5Q,at(200),clock_at(at(200)));
    ASSERT_TRUE(x.bias);
    EXPECT_FALSE(x.bias->valid_until);
    EXPECT_NEAR(x.bias->predicted_range_bias_m,kScale*5,1e-12);
    records=osbs();records.erase(records.begin()+3,records.end());
    for(auto& r:records) r.replace(35,14,"0000:000:00000");
    const PreciseBiasStore past(parse(fixture('A',records)),binding());
    const auto y=past.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(y.bias);
    EXPECT_FALSE(y.bias->valid_from);
    EXPECT_NEAR(y.bias->predicted_range_bias_m,kScale*2.5,1e-12);
    auto invalid=records[2];invalid.replace(50,14,"0000:000:00000");
    EXPECT_THROW(static_cast<void>(parse(fixture('A',{invalid}))),std::runtime_error);
    auto constant=row("OSB","C5Q","",3);
    constant.replace(35,14,"0000:000:00000");
    constant.replace(50,14,"0000:000:00000");
    EXPECT_FALSE(parse(fixture('A',{constant})).records.front().valid_from);
}

/** @brief Require a matching propagated datum, not merely an allowed CLK source ID. */
TEST(PreciseBias, ClockDatumMismatch) {
    const PreciseBiasStore store(parse(fixture('A',osbs())),binding());
    auto c=clock_at(at(50));c.datum->datum_id="other";
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    c=clock_at(at(50));c.datum.reset();
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    c=clock_at(at(50));c.datum->reference1="C1C";
    EXPECT_EQ(store.code_bias(kSat,SignalId::GpsL5Q,at(50),c).status,
        PreciseBiasStatus::IncompatibleClock);
    const auto r=store.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(r.bias);
    EXPECT_EQ(r.bias->satellite,kSat);
    EXPECT_EQ(r.bias->query_time,at(50));
    EXPECT_EQ(r.bias->clock_datum.product_family,"COD-test");
    EXPECT_EQ(r.bias->clock_source_ids,std::vector<std::string>{"clk"});
}

/** @brief Allow explicitly attested target OSB while never overlooking a contradiction. */
TEST(PreciseBias, OsbValidationPolicy) {
    auto b=binding();b.osb_validation=OsbValidation::AttestedDatum;
    const PreciseBiasStore accepted(parse(fixture('A',{row("OSB","C5Q","",3)},false)),b);
    const auto r=accepted.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50)));
    ASSERT_TRUE(r.bias);
    EXPECT_FALSE(r.bias->reference_verified);
    auto rows=osbs();rows[0]=row("OSB","C1W","",99);
    const PreciseBiasStore conflict(parse(fixture('A',rows)),b);
    EXPECT_EQ(conflict.code_bias(kSat,SignalId::GpsL5Q,at(50),clock_at(at(50))).status,
        PreciseBiasStatus::ConflictingBias);
}

/** @brief Check mandatory blocks and record separators. */
TEST(BiasSinexReader, FileIntegrity) {
    auto s=fixture('A',osbs());
    s.erase(s.find("+FILE/REFERENCE"),s.find("-FILE/REFERENCE")+16-s.find("+FILE/REFERENCE"));
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
    s=fixture('A',osbs());
    s.insert(s.find("+BIAS/DESCRIPTION"),"+UNKNOWN\n-UNKNOWN\n");
    EXPECT_THROW(static_cast<void>(parse(s)),std::runtime_error);
    auto r=row("OSB","C5Q","",3);r[34]='X';
    EXPECT_THROW(static_cast<void>(parse(fixture('A',{r}))),std::runtime_error);
}

/** @brief Validate actual CODE 30-day OSB and DLR daily DCB numerical records.
 * Reduced public Orekit fixtures, unchanged solution rows; see validation doc.
 * Clock binding in this test is synthetic, not a matched external CLK. */
TEST(PreciseBias, RealBiasSinexRegression) {
    const auto code=parse(R"BIA(%=BIA 1.00 COD 2024:267:32885 IGS 2024:237:00000 2024:267:00000 A 00000005
*-------------------------------------------------------------------------------
* Bias Solution INdependent EXchange Format (Bias-SINEX)
*-------------------------------------------------------------------------------
* CODE'S 30-DAY BIAS SOLUTION (OBSERVED UNTIL 2024:267:00000)    23-SEP-24 09:07
*-------------------------------------------------------------------------------
+FILE/REFERENCE                                                                 
*INFO_TYPE_________ INFO________________________________________________________
 DESCRIPTION        CODE, Astronomical Institute, University of Bern            
 OUTPUT             CODE IGS 30-day bias solution for G/R/E satellites          
 CONTACT            code@aiub.unibe.ch                                          
 SOFTWARE           Bernese GNSS Software Version 5.5                           
 HARDWARE           UBELIX: Linux, x86_64                                       
 INPUT              CODE IGS 1-day final G/R/E and rapid G/R/E bias solutions   
-FILE/REFERENCE                                                                 
*-------------------------------------------------------------------------------
+FILE/COMMENT                                                                   
*PRODUCT_REFERENCE______________________________________________________________
 CODE final product series for the IGS.                                         
 Published by Astronomical Institute, University of Bern.                       
 URL: http://www.aiub.unibe.ch/download/CODE                                    
 DOI: 10.7892/boris.75876.3                                                     
*                                                                               
 CODE rapid product series for the IGS.                                         
 Published by Astronomical Institute, University of Bern.                       
 URL: http://www.aiub.unibe.ch/download/CODE                                    
 DOI: 10.7892/boris.75854.3                                                     
*                                                                               
 Villiger, A., S. Schaer, R. Dach, L. Prange, A. Susnik, A. Jäggi, 2019:        
 Determination of GNSS pseudo-absolute code biases and their long-term          
 combination. Journal of Geodesy (2019), Springer Berlin Heidelberg, first      
 online 10 May 2019.                                                            
 DOI: 10.1007/s00190-019-01262-w                                                
*                                                                               
 GPS C1C observations have to be corrected according to                         
   Obs_C1C - Bias_C1C + Bias_C1W                                                
 to make them consistent to C1W. This corresponds to the cc2noncc correction:   
   Obs_C1C + DCB                                                                
 with the classical GPS P1-C1 DCB = Bias_C1W - Bias_C1C.                        
 The correction is similar for old-fashioned GPS cross-correlation (cc)         
 observations C2D = C1C + (C2W - C1W) to make them consistent to C2W:           
   Obs_C2D + DCB = Obs_C2D + (Bias-C1W - Bias_C1C).                             
*                                                                               
 This bias file is made available at:                                           
   ftp://ftp.aiub.unibe.ch/CODE/CODE.BIA                                        
   ftp://cddis.gsfc.nasa.gov/pub/gnss/products/bias/code.bia                    
-FILE/COMMENT                                                                   
*-------------------------------------------------------------------------------
+INPUT/ACKNOWLEDGMENTS                                                          
*AGY DESCRIPTION________________________________________________________________
 COD Center for Orbit Determination in Europe, AIUB, Switzerland                
 IGS International GNSS Service                                                 
-INPUT/ACKNOWLEDGMENTS                                                          
*-------------------------------------------------------------------------------
+BIAS/DESCRIPTION
*KEYWORD________________________________ VALUE(S)_______________________________
 OBSERVATION_SAMPLING                             300
 PARAMETER_SPACING                              86400
 DETERMINATION_METHOD                    COMBINED_ANALYSIS
 BIAS_MODE                               ABSOLUTE
 APC_MODEL                               IGS20
 TIME_SYSTEM                             G  
 SATELLITE_CLOCK_REFERENCE_OBSERVABLES   G  C1W  C2W 
 SATELLITE_CLOCK_REFERENCE_OBSERVABLES   R  C1P  C2P 
 SATELLITE_CLOCK_REFERENCE_OBSERVABLES   E  C1C  C5Q 
*SATELLITE_ANTENNA_PCC_APPLIED_TO_GF_LC  YES
-BIAS/DESCRIPTION
*-------------------------------------------------------------------------------
+BIAS/SOLUTION
 OSB  G058 G12           C1C       2024:237:00000 2024:267:00000 ns                 -6.8687      0.0075
 OSB  G058 G12           C1W       2024:237:00000 2024:267:00000 ns                 -5.9642      0.0062
 OSB  G058 G12           C2L       2024:237:00000 2024:267:00000 ns                -12.8148      0.1286
 OSB  G058 G12           C2W       2024:237:00000 2024:267:00000 ns                 -9.8226      0.0079
 OSB  G058 G12           C2X       2024:237:00000 2024:267:00000 ns                -11.5435      0.0263
-BIAS/SOLUTION
%=ENDBIA
)BIA");
    ASSERT_EQ(code.records.size(),5u);
    EXPECT_EQ(code.creator,"COD");
    const auto tc=*code.records.front().valid_from;
    const PreciseBiasStore osb(code,binding());
    const auto x=osb.code_bias(kSat,SignalId::GpsL1Ca,tc,clock_at(tc));
    ASSERT_TRUE(x.bias);
    EXPECT_NEAR(x.bias->predicted_range_bias_m,-6.8687*kScale,1e-12);
    const auto dcb=parse(R"BIA(%=BIA 1.00 DLR 2022:011:58414 DLR 2021:274:00000 2022:001:00000 R 00000004
*-------------------------------------------------------------------------------
+FILE/REFERENCE
*INFO_TYPE_________ INFO________________________________________________________
 DESCRIPTION        German Space Operations Center (DLR/GSOC)
 INPUT              Daily DCB solutions in bias SINEX format
 OUTPUT             Daily IGS MGEX DCB solution for satelites and receivers
 HARDWARE           localhost.localdomain Linux x86_64 5.3.18-59.37-preempt
 SOFTWARE           IONDCB/BSXmerge
-FILE/REFERENCE
*-------------------------------------------------------------------------------
+FILE/COMMENT
- Multi-GNSS differential code biases (DCBs) in this product have been derived
  from observations of the IGS MGEX network. Details of the DCB estimation
  process are described in
    Montenbruck O., Hauschild A., Steigenberger P., "Differential Code Bias
    Estimation using Multi-GNSS Observations and Global Ionosphere Maps";
    Navigation - Journal of the ION 61(3):191-201 (2014).
    DOI 10.1002/navi.64
- A zero-mean constellation condition is applied to separate satellite and
  receiver biases on a daily basis.
- Standard deviations reflect the uncertainty of individual satellite and
  station biases adjusted from the observed set of satellite+station biases.
- This file provides the following DCBs
    GPS     C1C-C1W,C1C-C2W,C2W-C2S,C2W-C2L,C2W-C2X,C1C-C5Q,C1C-C5X,C1C-C1L,
            C1C-C1X
    GLONASS C1C-C1P,C1C-C2C,C1C-C2P
    GALILEO C1C-C5Q,C1X-C5X,C1C-C7Q,C1X-C7X,C1C-C8Q,C1X-C8X,C1C-C6C
    BEIDOU  C2I-C7I,C2I-C6I,C2I-C1X,C2I-C2P,C2I-C5X,C2I-C5P,C2I-C7D,C2I-C7Z,
            C2I-C8X
    QZSS    C1C-C1X,C1C-C2L,C1C-C5Q,C1X-C2X,C1X-C5X
-FILE/COMMENT
*-------------------------------------------------------------------------------
+INPUT/ACKNOWLEDGMENTS
*AGY DESCRIPTION________________________________________________________________
 DLR Deutsches Zentrum fuer Luft- und Raumfahrt, Oberpfaffenhofen, Germany
 IGS International GNSS Service
-INPUT/ACKNOWLEDGMENTS
*-------------------------------------------------------------------------------
+BIAS/DESCRIPTION
*KEYWORD________________________________ VALUE (S) _____________________________
 OBSERVATION_SAMPLING                              30
 PARAMETER_SPACING                              86400
 DETERMINATION_METHOD                    INTER-FREQUENCY_BIAS_ESTIMATION
 BIAS_MODE                               RELATIVE
 TIME_SYSTEM                             G
 test test
-BIAS/DESCRIPTION
*
*------------------------------------------------------------------------------------------------------
+BIAS/SOLUTION
 DSB  G063 G01           C1C  C1W  2021:274:00000 2021:275:00000 ns                 -1.0454      0.0117
 DSB  G063 G01           C1C  C2W  2021:274:00000 2021:275:00000 ns                 -7.9863      0.0457
 DSB  G063 G01           C1C  C5Q  2021:274:00000 2021:275:00000 ns                  2.9398      0.0567
 DSB  G063 G01           C2W  C2L  2021:274:00000 2021:275:00000 ns                  1.2955      0.0325
-BIAS/SOLUTION
%=ENDBIA
)BIA");
    ASSERT_EQ(dcb.records.size(),4u);
    const auto td=*dcb.records.front().valid_from;
    auto dc=clock_at(td);dc.satellite.number=1;
    const PreciseBiasStore dsb(dcb,binding());
    const auto y=dsb.code_bias(dc.satellite,SignalId::GpsL5Q,td,dc);
    ASSERT_TRUE(y.bias);
    EXPECT_NEAR(y.bias->predicted_range_bias_m,
        kScale*(kAlpha*(-1.0454)+kBeta*(-7.9863)-2.9398),1e-11);
}

}
}
