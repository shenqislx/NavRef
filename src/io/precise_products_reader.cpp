#include "navref/io/precise_products_reader.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>

namespace navref::io {
namespace {

/** @brief Trim a fixed-width field. @param value Field. @return Trimmed string. */
std::string trim(std::string value) {
    const auto p=value.find_first_not_of(" \t\r");
    return p==std::string::npos?std::string{}:
        value.substr(p,value.find_last_not_of(" \t\r")-p+1);
}

/** @brief Parse a complete finite decimal token. @param value Field. @return Number. */
double real(std::string value) {
    value=trim(value);
    std::replace(value.begin(),value.end(),'D','E');
    std::replace(value.begin(),value.end(),'d','e');
    std::istringstream in(value);
    in.imbue(std::locale::classic());
    double x;
    if (!(in>>x) || !in.eof() || !std::isfinite(x)) {
        throw std::invalid_argument("Invalid numeric field");
    }
    return x;
}

/** @brief Parse bounded integer field. @param value Field. @param lo Minimum.
 * @param hi Maximum. @return Integer. */
int integer(const std::string& value,int lo,int hi) {
    const auto x=real(value);
    if (x<lo || x>hi || x!=std::trunc(x)) {
        throw std::invalid_argument("Invalid integer field");
    }
    return static_cast<int>(x);
}

/** @brief Convert a GPST calendar epoch without UTC leap seconds.
 * @param in Stream of year, month, day, hour, minute and seconds.
 * @return Integer nanosecond GPST epoch. */
GnssTime calendar(std::istream& in) {
    int y,m,d,h,minute;
    std::string seconds;
    if (!(in>>y>>m>>d>>h>>minute>>seconds) || y<1980 || y>2272 ||
        m<1 || m>12 || h<0 || h>23 || minute<0 || minute>59) {
        throw std::invalid_argument("Invalid GPST calendar");
    }
    const auto leap=[](int year){return year%4==0 && (year%100!=0 || year%400==0);};
    const std::array<int,12> days{31,leap(y)?29:28,31,30,31,30,31,31,30,31,30,31};
    const double sec=real(seconds);
    if (d<1 || d>days[m-1] || sec<0 || sec>=60) {
        throw std::invalid_argument("Invalid GPST day or seconds");
    }
    std::int64_t n=-5;
    for(int i=1980;i<y;++i) n+=leap(i)?366:365;
    for(int i=1;i<m;++i) n+=days[i-1];
    const auto whole=(n+d-1)*86400+h*3600+minute*60;
    if (whole<0) throw std::invalid_argument("Epoch before GPS origin");
    return GnssTime::from_week_tow(whole/604800,
        (whole%604800)*kNanosecondsPerSecond+std::llround(sec*kNanosecondsPerSecond));
}

/** @brief Decode GPS satellite identifier, ignoring other constellations.
 * @param id Three-character identifier. @return GPS PRN or absence. */
std::optional<SatelliteId> gps(const std::string& id) {
    if (id.size()!=3) throw std::invalid_argument("Invalid satellite identifier");
    if (id[0]!='G') return std::nullopt;
    return SatelliteId{Constellation::Gps,static_cast<std::uint16_t>(integer(id.substr(1),1,32))};
}

/** @brief Read a line and normalize CRLF. @param in Source stream.
 * @param line Destination. @param n Line count. @return True on successful read. */
bool next(std::istream& in,std::string& line,std::size_t& n) {
    if (!std::getline(in,line)) {
        if (in.bad() || !in.eof()) throw std::runtime_error("Read error");
        return false;
    }
    ++n;
    if (!line.empty() && line.back()=='\r') line.pop_back();
    return true;
}

/** @brief Construct locale-independent token stream. @param line Text.
 * @return Classic-locale input stream. */
std::istringstream tokens(const std::string& line) {
    std::istringstream in(line);
    in.imbue(std::locale::classic());
    return in;
}

/** @brief Recognize a clock header label at either supported column.
 * @param line Header line. @param name Label. @return Match. */
bool label(const std::string& line,const std::string& name) {
    return (line.size()>=60 && trim(line.substr(60))==name) ||
        (line.size()>=65 && trim(line.substr(65))==name);
}

/** @brief Extract a possibly absent fixed-width field. @param line Record.
 * @param offset Zero-based start. @param width Field width. @return Field. */
std::string field(const std::string& line,std::size_t offset,std::size_t width) {
    return offset<line.size()?line.substr(offset,width):std::string{};
}

/** @brief Validate a native SP3 flag. @param line Record. @param offset Column.
 * @param expected Permitted nonblank flag. @return Flag state. */
bool read_flag(const std::string& line,std::size_t offset,char expected) {
    if(offset>=line.size() || line[offset]==' ') return false;
    if(line[offset]!=expected) throw std::invalid_argument("Invalid SP3 flag");
    return true;
}

/** @brief Decode one position sigma exponent. @param line Position record.
 * @param offset Field start. @param base Position exponent base.
 * @return Reported component sigma in meters, or absence. */
std::optional<double> position_sigma(const std::string& line,std::size_t offset,
                                     std::optional<double> base) {
    const auto value=trim(field(line,offset,2));
    if(value.empty()) return std::nullopt;
    const int exponent=integer(value,0,99);
    if(exponent==99 || !base) return std::nullopt;
    return 0.001*std::pow(*base,exponent);
}

}

/**
 * @brief Parse SP3-c/d position-mode GPS records in GPST; keep native frame metadata.
 * @param stream Decompressed ASCII product. @param source_id Product identity.
 * @return Orbit samples with missing positions, prediction and discontinuity flags.
 * @note SP3 clocks are deliberately not used as CLK substitutes. Optional EP records
 * and accuracy fields are retained only in the header or skipped.
 * @throws std::runtime_error For malformed or unsupported input.
 */
gnss::Sp3Data read_sp3(std::istream& stream,const std::string& source_id) {
    std::size_t n=0;
    try {
        std::string line;
        if (source_id.empty() || !next(stream,line,n) || line.size()<60 ||
            (line.substr(0,3)!="#cP" && line.substr(0,3)!="#dP")) {
            throw std::invalid_argument("Expected SP3-c/d position-mode product");
        }
        gnss::Sp3Data out{source_id,trim(line.substr(46,5)),trim(line.substr(56,4)),0,{}, {line}};
        if (out.frame.empty() || out.agency.empty()) throw std::invalid_argument("Missing frame or agency");
        auto first_tokens=tokens(line.substr(3,28));
        const auto first=calendar(first_tokens);
        const int count=integer(line.substr(32,7),1,1000000);
        out.orbit_type=trim(line.substr(52,3));
        bool gps_time=false, interval_seen=false, eof=false;
        std::optional<int> satellite_count;
        std::optional<double> sigma_base;
        bool base_seen=false;
        std::optional<GnssTime> time;
        int epochs=0;
        std::set<std::string> seen;
        while(next(stream,line,n)) {
            if (trim(line)=="EOF") {
                if(!time || seen.size()!=out.declared_satellites.size())
                    throw std::invalid_argument("Incomplete final SP3 epoch");
                eof=true;break;
            }
            if (trim(line).empty()) {
                if(!time) continue;
                throw std::invalid_argument("Unexpected empty SP3 record");
            }
            if (line[0]=='*') {
                auto in=tokens(line.substr(1));
                const auto t=calendar(in);
                if (!gps_time || !interval_seen || !satellite_count ||
                    out.declared_satellites.size()!=static_cast<std::size_t>(*satellite_count) ||
                    (time && seen.size()!=out.declared_satellites.size()) || (time && t<=*time) ||
                    (!time && t!=first)) throw std::invalid_argument("Invalid SP3 epoch or time system");
                time=t;
                ++epochs;
                seen.clear();
                continue;
            }
            if (!time) {
                out.header.push_back(line);
                if (line.rfind("##",0)==0) {
                    if(interval_seen || line.size()<38) throw std::invalid_argument("Invalid SP3 interval");
                    out.interval_s=real(line.substr(24,14));
                    if(out.interval_s<=0) throw std::invalid_argument("Invalid SP3 interval");
                    const int week=integer(line.substr(3,4),0,15250);
                    const double tow=real(line.substr(8,15));
                    if(tow<0 || tow>=604800 ||
                       GnssTime::from_week_tow(week,std::llround(tow*kNanosecondsPerSecond))!=first)
                        throw std::invalid_argument("SP3 week/TOW mismatch");
                    interval_seen=true;
                } else if(line.rfind("+ ",0)==0) {
                    if(!satellite_count) satellite_count=integer(field(line,3,3),1,999);
                    for(std::size_t j=9;j<line.size() && j<60;j+=3) {
                        const auto id=trim(field(line,j,3));
                        if(id.empty() || id=="0") continue;
                        if(id.size()!=3 || !std::isalpha(static_cast<unsigned char>(id[0])) ||
                           !std::isdigit(static_cast<unsigned char>(id[1])) ||
                           !std::isdigit(static_cast<unsigned char>(id[2])) ||
                           std::find(out.declared_satellites.begin(),out.declared_satellites.end(),id)
                               !=out.declared_satellites.end())
                            throw std::invalid_argument("Invalid SP3 satellite list");
                        out.declared_satellites.push_back(id);
                    }
                } else if(line.rfind("%f",0)==0 && !base_seen) {
                    base_seen=true;
                    const double base=real(field(line,3,10));
                    if(base>1 && base<=10) sigma_base=base;
                    else if(base!=0) throw std::invalid_argument("Invalid SP3 sigma base");
                } else if (line.rfind("%c",0)==0 && line.size()>=12) {
                    const auto system=trim(line.substr(9,3));
                    if(system=="GPS") gps_time=true;
                    else if(system!="ccc") throw std::invalid_argument("Unsupported SP3 time system");
                }
                continue;
            }
            if(line.rfind("EP",0)==0) continue;
            if(line[0]!='P' || line.size()<60) throw std::invalid_argument("Unsupported SP3 data record");
            const auto id=line.substr(1,3);
            if(seen.size()>=out.declared_satellites.size() ||
               id!=out.declared_satellites[seen.size()] || !seen.insert(id).second)
                throw std::invalid_argument("SP3 satellite order/list mismatch");
            const bool event=read_flag(line,74,'E');
            static_cast<void>(read_flag(line,75,'P'));
            const bool maneuver=read_flag(line,78,'M');
            const bool predicted=read_flag(line,79,'P');
            const auto sat=gps(id);
            const Eigen::Vector3d km(real(line.substr(4,14)),real(line.substr(18,14)),real(line.substr(32,14)));
            static_cast<void>(real(line.substr(46,14)));
            if(!sat) continue;
            std::optional<Eigen::Vector3d> pos;
            if((km.array()!=0.0).all()) pos=1000.0*km;
            out.satellites[*sat].push_back({*time,pos,maneuver,predicted,event,source_id,
                {position_sigma(line,61,sigma_base),position_sigma(line,64,sigma_base),
                 position_sigma(line,67,sigma_base)}});
        }
        while(eof && next(stream,line,n)) {
            if(!trim(line).empty()) throw std::invalid_argument("Data after SP3 EOF");
        }
        if (!eof || epochs!=count || out.satellites.empty()) {
            throw std::invalid_argument("Incomplete SP3 product or no GPS records");
        }
        return out;
    } catch(const std::exception& e) {
        throw std::runtime_error(source_id+":"+std::to_string(n)+": "+e.what());
    }
}

/**
 * @brief Parse GPS AS records from RINEX Clock 2.00/3.00–3.04.
 * @param stream Decompressed ASCII CLK product. @param source_id Product identity.
 * @param assume_gps_if_unspecified Explicit permission for omitted legacy time-system header.
 * @return Native clock bias and optional reported standard deviation.
 * @note Other record types and constellations are consumed but not retained.
 * Published rate/acceleration are not used; interpolation defines the derivative.
 * @throws std::runtime_error For malformed or unsupported input.
 */
gnss::ClockData read_clk(std::istream& stream,const std::string& source_id,
                          bool assume_gps_if_unspecified) {
    std::size_t n=0;
    try {
        std::string line;
        if(source_id.empty() || !next(stream,line,n) || line.size()<22 ||
            !label(line,"RINEX VERSION / TYPE")) {
            throw std::invalid_argument("Expected RINEX clock product");
        }
        const auto version=trim(line.substr(0,9));
        if(version!="2.00" && version!="3.00" && version!="3.01" &&
           version!="3.02" && version!="3.03" && version!="3.04") {
            throw std::invalid_argument("Unsupported CLK version");
        }
        const std::size_t type_column=version=="3.04"?21:20;
        if(line[type_column]!='C') throw std::invalid_argument("Expected clock file type C");
        gnss::ClockData out{source_id,false,{line},{}};
        bool gps_time=false, header_end=false;
        int remaining_refs=0;
        const auto header_width=version=="3.04"?65u:60u;
        while(next(stream,line,n)) {
            out.header.push_back(line);
            if(label(line,"TIME SYSTEM ID")) {
                if(trim(line.substr(0,60))!="GPS") {
                    throw std::invalid_argument("Unsupported CLK time system");
                }
                gps_time=true;
            }
            const auto body=trim(field(line,0,header_width));
            if(label(line,"ANALYSIS CENTER")) {
                out.metadata.analysis_center=trim(field(line,0,3));
            } else if(label(line,"SYS / # / OBS TYPES")) {
                out.metadata.observation_types.push_back(body);
            } else if(label(line,"SYS / DCBS APPLIED")) {
                out.metadata.dcbs_applied.push_back(body);
            } else if(label(line,"SYS / PCVS APPLIED")) {
                out.metadata.pcvs_applied.push_back(body);
            } else if(label(line,"# OF CLK REF")) {
                if(remaining_refs!=0) throw std::invalid_argument("Incomplete CLK reference group");
                remaining_refs=integer(field(line,0,6),0,999999);
                gnss::ClockReferenceGroup group{};
                const auto interval=trim(field(line,6,header_width-6));
                if(!interval.empty()) {
                    auto epochs=tokens(interval);
                    group.first=calendar(epochs);
                    group.last=calendar(epochs);
                    if(*group.last<*group.first) throw std::invalid_argument("Invalid CLK reference interval");
                }
                out.metadata.reference_groups.push_back(std::move(group));
            } else if(label(line,"ANALYSIS CLK REF")) {
                if(remaining_refs<=0 || body.empty()) throw std::invalid_argument("Unbound CLK reference");
                out.metadata.reference_groups.back().references.push_back(body);
                --remaining_refs;
            }
            if(label(line,"END OF HEADER")) {
                if(remaining_refs!=0) throw std::invalid_argument("Incomplete CLK reference group");
                header_end=true;break;
            }
        }
        if(!header_end || (!gps_time &&
            (version=="3.04" || !assume_gps_if_unspecified))) {
            throw std::invalid_argument("Missing CLK header or explicit GPS time");
        }
        out.assumed_gps_time=!gps_time;
        while(next(stream,line,n)) {
            if(trim(line).empty()) continue;
            auto in=tokens(line);
            std::string type,id,count;
            if(!(in>>type>>id) || (type!="AS" && type!="AR" && type!="CR" &&
                type!="DR" && type!="MS")) throw std::invalid_argument("Invalid CLK record");
            const auto time=calendar(in);
            if(!(in>>count)) throw std::invalid_argument("Missing CLK value count");
            const int size=integer(count,1,6);
            std::vector<double> values;
            std::string token;
            while(in>>token) values.push_back(real(token));
            while(static_cast<int>(values.size())<size) {
                if(!next(stream,line,n)) throw std::invalid_argument("Truncated CLK values");
                auto continuation=tokens(line);
                const auto before=values.size();
                while(continuation>>token) values.push_back(real(token));
                if(values.size()==before) throw std::invalid_argument("Empty CLK continuation");
            }
            if(static_cast<int>(values.size())!=size) throw std::invalid_argument("CLK value count mismatch");
            if(type!="AS") continue;
            const auto sat=gps(id);
            if(!sat) continue;
            auto& series=out.satellites[*sat];
            if((!series.empty() && time<=series.back().time) ||
               (size>=2 && values[1]<0)) throw std::invalid_argument("Invalid CLK order or sigma");
            series.push_back({time,values[0],size>=2?std::optional<double>(values[1]):std::nullopt,source_id});
        }
        if(out.satellites.empty()) throw std::invalid_argument("No GPS clock records");
        return out;
    } catch(const std::exception& e) {
        throw std::runtime_error(source_id+":"+std::to_string(n)+": "+e.what());
    }
}

}
