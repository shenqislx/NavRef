#include "navref/gnss/gim.hpp"
#include "navref/io/ionex_reader.hpp"
#include "navref/math/physical_constants.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <iomanip>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

/** @brief Format one IONEX record. @param body Fixed-width content.
 * @param label Record identifier. @return Record with newline. */
std::string line(std::string body,const std::string& label) {
    body.resize(60,' ');
    return body+label+"\n";
}

/** @brief Format a regular axis or row. @param values Values in native units.
 * @return Two spaces plus six-column decimal fields. */
std::string fields(std::initializer_list<double> values) {
    std::ostringstream out;
    out<<"  "<<std::fixed<<std::setprecision(1);
    for (double v:values) {
        out<<std::setw(6)<<v;
    }
    return out.str();
}

/** @brief Construct a UTC epoch record. @param day January day.
 * @param hour UTC hour. @return Fixed-width calendar. */
std::string utc(int day,int hour) {
    std::ostringstream out;
    for (int v:{2020,1,day,hour,0,0}) {
        out<<std::setw(6)<<v;
    }
    return out.str();
}

/** @brief Construct a complete map with two latitude rows and four unique longitudes.
 * @param rms RMS block flag. @param day UTC day. @param hour UTC hour.
 * @param missing Whether to mark one TEC cell unavailable. @return Map text. */
std::string map_text(bool rms,int day,int hour,bool missing=false) {
    const std::string type=rms?"RMS":"TEC";
    std::string result=line("     1","START OF "+type+" MAP");
    if (!rms) {
        result+=line(utc(day,hour),"EPOCH OF CURRENT MAP");
    }
    for (double lat:{10.0,-10.0}) {
        result+=line(fields({lat,-180,90,90,450}),"LAT/LON1/LON2/DLON/H");
        std::ostringstream data;
        for (int j=0;j<4;++j) {
            const int v=rms?20:(missing && lat==10 && j==2?9999:100+20*j+(lat==10?20:0));
            data<<std::setw(5)<<v;
        }
        result+=data.str()+"\n";
    }
    return result+line("     1","END OF "+type+" MAP");
}

/** @brief Build a synthetic IONEX product. @param day January day.
 * @param hour UTC hour. @param missing Missing TEC cell flag. @return File text. */
std::string fixture(int day=5,int hour=0,bool missing=false) {
    std::string version="     1.0";
    version.resize(20,' ');
    version+="I";
    return line(version,"IONEX VERSION / TYPE")+
        line(utc(day,hour),"EPOCH OF FIRST MAP")+line(utc(day,hour),"EPOCH OF LAST MAP")+
        line("     1","# OF MAPS IN FILE")+line("  COSZ","MAPPING FUNCTION")+
        line("  6371.0","BASE RADIUS")+line("     2","MAP DIMENSION")+
        line(fields({450,450,0}),"HGT1 / HGT2 / DHGT")+
        line(fields({10,-10,-20}),"LAT1 / LAT2 / DLAT")+
        line(fields({-180,90,90}),"LON1 / LON2 / DLON")+
        line("    -1","EXPONENT")+line("","END OF HEADER")+
        map_text(false,day,hour,missing)+map_text(true,day,hour)+line("","END OF FILE");
}

/** @brief Parse fixture with explicit UTC offset. @param text File text.
 * @param source Product identity. @return Parsed product. */
IonexData parse(const std::string& text,const std::string& source="fixture") {
    std::istringstream in(text);
    return io::read_ionex(in,source,18);
}

/** @brief Verify fixed-width IONEX values, signed grid, time conversion and RMS association. */
TEST(Ionex, ParseTecAndRms) {
    const auto p=parse(fixture());
    ASSERT_EQ(p.maps.size(),1u);
    EXPECT_EQ(p.maps[0].time,GnssTime::from_week_tow(2087,18000000000LL));
    EXPECT_DOUBLE_EQ(p.base_radius_m,6371000);
    EXPECT_DOUBLE_EQ(p.shell_height_m,450000);
    EXPECT_EQ(p.latitude.count,2u);
    EXPECT_DOUBLE_EQ(p.latitude.step_deg,-20);
    EXPECT_EQ(p.longitude.count,4u);
    ASSERT_EQ(p.maps[0].tec.size(),8u);
    EXPECT_EQ(p.maps[0].tec[0],12.0);
    EXPECT_EQ(p.maps[0].tec[6],14.0);
    ASSERT_EQ(p.maps[0].rms.size(),8u);
    EXPECT_EQ(p.maps[0].rms[6],2.0);
    EXPECT_FALSE(parse(fixture(5,0,true)).maps[0].tec[2]);
}

/** @brief Check zenith interpolation, longitude seam, L1 scale and missing RMS. */
TEST(Gim, SpatialAndSeam) {
    auto p=parse(fixture());
    const auto t=p.maps[0].time;
    const GimProvider provider({p});
    const double scale=40.3e16/(1575420000.0*1575420000.0);
    const auto r=provider.evaluate(t,{0,0,0},{0,kPi/2});
    ASSERT_TRUE(r.estimate);
    EXPECT_NEAR(r.estimate->vtec_tecu,15,1e-12);
    EXPECT_NEAR(r.estimate->delay_l1_m,15*scale,1e-12);
    ASSERT_TRUE(r.estimate->rms_l1_m);
    EXPECT_NEAR(*r.estimate->rms_l1_m,2*scale,1e-12);
    const auto seam=provider.evaluate(t,{0,135*kPi/180,0},{0,kPi/2});
    ASSERT_TRUE(seam.estimate);
    EXPECT_NEAR(seam.estimate->vtec_tecu,14,1e-12);
    p.maps[0].rms.clear();
    const auto no_rms=GimProvider({p}).evaluate(t,{0,0,0},{0,kPi/2});
    ASSERT_TRUE(no_rms.estimate);
    EXPECT_FALSE(no_rms.estimate->rms_l1_m);
}

/** @brief Verify duplicate endpoint, signed longitude order and exact-node missing neighbor policy. */
TEST(Gim, DuplicateEndpointAndMissingCells) {
    auto p=parse(fixture(5,0,true));
    const auto t=p.maps[0].time;
    const GimProvider missing({p});
    EXPECT_EQ(missing.evaluate(t,{0,0,0},{0,kPi/2}).status,GimStatus::MissingCell);
    const auto node=missing.evaluate(t,{-10*kPi/180,0,0},{0,kPi/2});
    ASSERT_TRUE(node.estimate);
    EXPECT_NEAR(node.estimate->vtec_tecu,14,1e-12);
    p.longitude={180,-90,5};
    p.maps[0].tec={12,18,16,14,99,10,16,14,12,99};
    p.maps[0].rms.clear();
    const GimProvider reversed({p});
    const auto a=reversed.evaluate(t,{0,kPi,0},{0,kPi/2});
    const auto b=reversed.evaluate(t,{0,-kPi,0},{0,kPi/2});
    ASSERT_TRUE(a.estimate && b.estimate);
    EXPECT_NEAR(a.estimate->vtec_tecu,11,1e-12);
    EXPECT_NEAR(b.estimate->vtec_tecu,11,1e-12);
}

/** @brief Verify cross-day bracket interpolation, time gap, sun-fixed rotation and source precedence. */
TEST(Gim, TemporalAndAvailability) {
    auto a=parse(fixture(4,23),"first");
    auto b=parse(fixture(5,1),"second");
    for (auto& value:b.maps[0].tec) {
        *value+=4;
    }
    const auto t=a.maps[0].time.add_ns(3600000000000LL);
    const GimProvider provider({a,b});
    GimPolicy policy;
    policy.interpolation=GimInterpolation::EarthFixed;
    const auto fixed=provider.evaluate(t,{0,0,0},{0,kPi/2},policy);
    ASSERT_TRUE(fixed.estimate);
    EXPECT_NEAR(fixed.estimate->vtec_tecu,17,1e-12);
    EXPECT_EQ(fixed.estimate->first_source,"first");
    EXPECT_EQ(fixed.estimate->second_source,"second");
    const auto sun=provider.evaluate(t,{0,90*kPi/180,0},{0,kPi/2});
    ASSERT_TRUE(sun.estimate);
    EXPECT_NEAR(sun.estimate->vtec_tecu,18+1.0/3.0,1e-10);
    policy.max_gap_s=7199;
    EXPECT_EQ(provider.evaluate(t,{0,0,0},{0,kPi/2},policy).status,GimStatus::Gap);
    EXPECT_EQ(provider.evaluate(a.maps[0].time.add_ns(-1),{0,0,0},{0,kPi/2}).status,
              GimStatus::OutsideTimeCoverage);
    auto duplicate=a;
    duplicate.source_id="later";
    *duplicate.maps[0].tec[0]=999;
    const auto chosen=GimProvider({a,duplicate}).evaluate(a.maps[0].time,{0,0,0},{0,kPi/2});
    ASSERT_TRUE(chosen.estimate);
    EXPECT_EQ(chosen.estimate->first_source,"first");
}

/** @brief Verify below-horizon/grid coverage and known non-zenith shell mapping. */
TEST(Gim, MappingAndCoverage) {
    const auto p=parse(fixture());
    const auto t=p.maps[0].time;
    const GimProvider provider({p});
    const auto r=provider.evaluate(t,{0,0,0},{kPi/2,kPi/6});
    ASSERT_TRUE(r.estimate);
    const double z=std::asin(6371.0/6821.0*std::cos(kPi/6));
    EXPECT_NEAR(r.estimate->mapping_factor,1/std::cos(z),1e-14);
    EXPECT_NEAR(r.estimate->ipp_longitude_rad,kPi/2-kPi/6-z,1e-14);
    EXPECT_EQ(provider.evaluate(t,{0,0,0},{0,0}).status,GimStatus::InvalidInput);
    EXPECT_EQ(provider.evaluate(t,{kPi/4,0,0},{0,kPi/2}).status,GimStatus::OutsideGrid);
}

/** @brief Reject malformed or unsupported IONEX records. */
TEST(Ionex, InvalidInput) {
    auto text=fixture();
    auto changed=text;
    changed.replace(changed.find("     2")+5,1,"3");
    EXPECT_THROW(static_cast<void>(parse(changed)),std::runtime_error);
    changed=text;
    changed.replace(changed.find("COSZ"),4,"QFAC");
    EXPECT_THROW(static_cast<void>(parse(changed)),std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(text.substr(0,text.find("END OF TEC MAP")))),
                 std::runtime_error);
    auto p=parse(text);
    p.maps[0].tec.pop_back();
    EXPECT_THROW(static_cast<void>(GimProvider({p})),std::invalid_argument);
}

/** @brief Check local azimuth/elevation and explicit weather neutral delay. */
TEST(Atmosphere, LookAnglesAndNeutralDelay) {
    const atlas::GeodeticPosition receiver{0,0,0};
    const auto east=look_angles(receiver,Eigen::Vector3d(0,1,0));
    EXPECT_NEAR(east.azimuth_rad,kPi/2,1e-14);
    EXPECT_NEAR(east.elevation_rad,0,1e-14);
    const auto up=look_angles(receiver,Eigen::Vector3d(1,0,0));
    EXPECT_NEAR(up.elevation_rad,kPi/2,1e-14);
    const SurfaceWeather weather{1013.25,293.15,0};
    const auto zenith=saastamoinen_delay_m(receiver,kPi/2,weather);
    const auto slant=saastamoinen_delay_m(receiver,kPi/6,weather);
    ASSERT_TRUE(zenith && slant);
    EXPECT_NEAR(*zenith,0.0022768*1013.25/(1-0.00266),1e-12);
    EXPECT_NEAR(*slant,2* *zenith,1e-12);
    EXPECT_FALSE(saastamoinen_delay_m(receiver,0,weather));
    EXPECT_FALSE(saastamoinen_delay_m(receiver,kPi/2,{1013.25,293.15,2}));
}

}
}
