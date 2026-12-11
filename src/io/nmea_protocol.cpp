#include "navref/io/nmea_protocol.hpp"

#include <cmath>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace navref::io {
namespace {

/**
 * @brief Parse an optional decimal NMEA field using the classic locale.
 * @param s Field.
 * @return Finite value, or absence for an empty field.
 */
std::optional<double> number(const std::string& s) {
    if(s.empty())return std::nullopt;
    std::size_t digits=0,dots=0;
    for(std::size_t i=0;i<s.size();++i) {
        const auto c=s[i];
        if(c>='0'&&c<='9')++digits;
        else if(c=='.')++dots;
        else if(i!=0||(c!='-'&&c!='+'))throw std::invalid_argument("Invalid NMEA decimal");
    }
    if(!digits||dots>1)throw std::invalid_argument("Invalid NMEA decimal");
    std::istringstream in(s);in.imbue(std::locale::classic());double v;
    if(!(in>>v)||in.peek()!=std::char_traits<char>::eof()||!std::isfinite(v))
        throw std::invalid_argument("Invalid NMEA number");
    return v;
}

/**
 * @brief Parse optional nonnegative integer.
 * @param s Field.
 * @return Integer or absence.
 */
std::optional<unsigned> integer(const std::string& s) {
    if(s.empty())return std::nullopt;
    unsigned v=0;
    for(char c:s) {
        if(c<'0'||c>'9'||v>1000000)throw std::invalid_argument("Invalid NMEA integer");
        v=v*10+unsigned(c-'0');
    }
    return v;
}

/**
 * @brief Convert hhmmss.s to native UTC seconds of day.
 * @param s Field.
 * @return Time without a date or GPST claim.
 */
std::optional<double> utc(const std::string& s) {
    if(s.empty())return std::nullopt;
    if(s.size()<6||(s.size()>6&&s[6]!='.'))throw std::invalid_argument("Invalid NMEA UTC");
    for(std::size_t i=0;i<6;++i)if(s[i]<'0'||s[i]>'9')throw std::invalid_argument("Invalid NMEA UTC");
    const auto h=*integer(s.substr(0,2)),m=*integer(s.substr(2,2));const auto sec=*number(s.substr(4));
    if(h>23||m>59||sec<0||sec>=61||(sec>=60&&(h!=23||m!=59)))throw std::invalid_argument("Invalid NMEA UTC range");
    return h*3600+m*60+sec;
}

/**
 * @brief Convert degrees/minutes and hemisphere into signed decimal degrees.
 * @param s Numeric field.
 * @param hemi Hemisphere field.
 * @param lat Latitude selector.
 * @return Coordinate or absence.
 */
std::optional<double> coordinate(const std::string& s,const std::string& hemi,bool lat) {
    if(s.empty())return std::nullopt;
    const auto dot=s.find('.');const auto prefix=dot==std::string::npos?s.size():dot;
    if(prefix!=(lat?4u:5u))throw std::invalid_argument("Invalid NMEA coordinate format");
    for(std::size_t i=0;i<prefix;++i)if(s[i]<'0'||s[i]>'9')throw std::invalid_argument("Invalid NMEA coordinate");
    const auto x=*number(s);
    if(hemi!=(lat?"N":"E")&&hemi!=(lat?"S":"W"))throw std::invalid_argument("Invalid NMEA hemisphere");
    const auto d=std::floor(x/100),m=x-d*100;
    if(m<0||m>=60||d+m/60>(lat?90:180))throw std::invalid_argument("Invalid NMEA coordinate range");
    return (hemi=="S"||hemi=="W"?-1:1)*(d+m/60);
}

/**
 * @brief Check native date syntax without assigning a century.
 * @param s ddmmyy.
 */
void date(const std::string& s) {
    if(s.empty())return;
    if(s.size()!=6)throw std::invalid_argument("Invalid RMC date");
    const auto d=*integer(s.substr(0,2)),m=*integer(s.substr(2,2)),y=*integer(s.substr(4,2));
    constexpr unsigned days[]={31,28,31,30,31,30,31,31,30,31,30,31};
    if(m<1||m>12||d<1||d>days[m-1]+(m==2&&y%4==0?1u:0u))throw std::invalid_argument("Invalid RMC date");
}
}

/**
 * @brief Identify supported talker-independent fix sentences.
 * @param s Sentence.
 * @return Match.
 */
bool is_nmea_fix(const NmeaSentence& s) noexcept {
    const auto& t=s.text;
    return t.size()>=7&&t[0]=='$'&&t[1]>='A'&&t[1]<='Z'&&t[2]>='A'&&t[2]<='Z'&&t[6]==','&&
        (t.compare(3,3,"GGA")==0||t.compare(3,3,"RMC")==0);
}

/**
 * @brief Decode the standard RMC/GGA fields.
 * @param s Validated sentence.
 * @param source_id Log identity.
 * @return Decoded native fix record.
 */
NmeaFixResult decode_nmea_fix(const NmeaSentence& s,const std::string& source_id) {
    if(!is_nmea_fix(s)||source_id.empty())throw std::invalid_argument("Unsupported NMEA fix");
    const auto star=s.text.find('*');
    if(star==std::string::npos)throw std::invalid_argument("Missing NMEA checksum");
    std::vector<std::string> f;
    std::size_t i=1;
    while(i<=star) {
        auto j=s.text.find(',',i);if(j==std::string::npos||j>star)j=star;
        f.push_back(s.text.substr(i,j-i));i=j+1;
    }
    NmeaFixResult r;r.source={source_id,s.byte_offset,std::nullopt};r.raw_sentence=s.text;
    r.talker=f[0].substr(0,2);r.kind=f[0].substr(2);
    if(r.kind=="RMC") {
        if(f.size()<12||f.size()>14)throw std::invalid_argument("Invalid RMC field count");
        r.utc_seconds_of_day=utc(f[1]);r.rmc_status=f[2];
        r.latitude_deg=coordinate(f[3],f[4],true);r.longitude_deg=coordinate(f[5],f[6],false);
        if(const auto speed=number(f[7]))r.speed_mps=*speed*(1852.0/3600.0);
        r.course_deg=number(f[8]);date(f[9]);r.utc_date_ddmmyy=f[9];
        r.magnetic_variation_deg=number(f[10]);
        if(r.magnetic_variation_deg) {
            if(f[11]!="E"&&f[11]!="W")throw std::invalid_argument("Invalid RMC magnetic direction");
            if(f[11]=="W")*r.magnetic_variation_deg*=-1;
        }
        if(f.size()>12)r.position_mode=f[12];
        if(f.size()>13)r.navigation_status=f[13];
        if(r.rmc_status=="V"||r.position_mode=="N")r.position_validity=NmeaPositionValidity::Invalid;
        else if(r.rmc_status=="A"&&r.latitude_deg&&r.longitude_deg)
            r.position_validity=NmeaPositionValidity::ReportedValid;
        else if(r.rmc_status!="A"&&!r.rmc_status.empty())r.invalid_auxiliary_fields.push_back("rmc_status");
        r.position_reported_valid=r.position_validity==NmeaPositionValidity::ReportedValid;
    } else {
        if(f.size()!=15)throw std::invalid_argument("Invalid GGA field count");
        r.utc_seconds_of_day=utc(f[1]);r.latitude_deg=coordinate(f[2],f[3],true);r.longitude_deg=coordinate(f[4],f[5],false);
        r.fix_quality=integer(f[6]);r.num_sv=integer(f[7]);r.hdop=number(f[8]);r.msl_height_m=number(f[9]);
        r.geoid_separation_m=number(f[11]);r.differential_age_s=number(f[13]);r.differential_station=f[14];
        if((r.msl_height_m&&f[10]!="M")||(r.geoid_separation_m&&f[12]!="M"))
            throw std::invalid_argument("Unsupported GGA height unit");
        if(r.msl_height_m&&r.geoid_separation_m)r.ellipsoidal_height_m=*r.msl_height_m+*r.geoid_separation_m;
        // GGA quality alone cannot establish fix validity (notably DR quality 6).
        if(r.fix_quality&&*r.fix_quality==0)r.position_validity=NmeaPositionValidity::Invalid;
        if(r.fix_quality&&*r.fix_quality>8)r.invalid_auxiliary_fields.push_back("fix_quality");
    }
    r.utc_leap_second_candidate=r.utc_seconds_of_day&&*r.utc_seconds_of_day>=86400;
    // Preserve reported numbers, but annotate physically invalid auxiliary values.
    if(r.speed_mps&&*r.speed_mps<0)r.invalid_auxiliary_fields.push_back("speed_mps");
    if(r.course_deg&&(*r.course_deg<0||*r.course_deg>360))r.invalid_auxiliary_fields.push_back("course_deg");
    if(r.hdop&&*r.hdop<0)r.invalid_auxiliary_fields.push_back("hdop");
    if(r.differential_age_s&&*r.differential_age_s<0)r.invalid_auxiliary_fields.push_back("differential_age_s");
    return r;
}

}
