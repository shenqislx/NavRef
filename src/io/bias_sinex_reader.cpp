#include "navref/io/bias_sinex_reader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <locale>
#include <sstream>
#include <set>
#include <stdexcept>
#include <utility>

namespace navref::io {
namespace {

/** @brief Trim ASCII record fields. @param s Text. @return Trimmed text. */
std::string trim(std::string s) {
    const auto first=s.find_first_not_of(" \t\r");
    return first==std::string::npos?std::string{}:
        s.substr(first,s.find_last_not_of(" \t\r")-first+1);
}

/** @brief Extract a fixed-width field. @param s Record. @param i Offset.
 * @param n Width. @return Trimmed field or absence. */
std::string field(const std::string& s,std::size_t i,std::size_t n) {
    return i<s.size()?trim(s.substr(i,n)):std::string{};
}

/** @brief Parse a finite decimal including Fortran exponents. @param s Field.
 * @return Numeric value. */
double real(std::string s) {
    std::replace(s.begin(),s.end(),'D','E');
    std::replace(s.begin(),s.end(),'d','e');
    std::istringstream in(s);
    in.imbue(std::locale::classic());
    double v;
    if(!(in>>v) || !in.eof() || !std::isfinite(v))
        throw std::invalid_argument("Invalid Bias-SINEX number");
    return v;
}

/** @brief Parse a decimal integer in a bounded domain. @param s Field.
 * @param lo Minimum. @param hi Maximum. @return Integer. */
int integer(const std::string& s,int lo,int hi) {
    if(s.empty() || !std::all_of(s.begin(),s.end(),[](unsigned char c){return std::isdigit(c);}))
        throw std::invalid_argument("Invalid Bias-SINEX integer");
    const double x=real(s);
    if(x<lo || x>hi) throw std::invalid_argument("Bias-SINEX integer out of range");
    return static_cast<int>(x);
}

/** @brief Gregorian leap year. @param y Year. @return True for leap year. */
bool leap(int y) {return y%4==0 && (y%100!=0 || y%400==0);}

/** @brief Parse finite four-digit-year GPST year/day/seconds tag.
 * @param s Timestamp. @return Exact integer GPST.
 * @note Undefined tags are handled by the interval parser. */
GnssTime epoch(const std::string& s) {
    if(s.size()!=14 || s[4]!=':' || s[8]!=':')
        throw std::invalid_argument("Invalid Bias-SINEX epoch");
    const int y=integer(s.substr(0,4),1980,2272);
    const int doy=integer(s.substr(5,3),1,leap(y)?366:365);
    const int sod=integer(s.substr(9,5),0,86399);
    std::int64_t days=doy-6;
    for(int i=1980;i<y;++i) days+=leap(i)?366:365;
    const std::int64_t seconds=days*86400+sod;
    if(seconds<0) throw std::invalid_argument("Epoch before GPS origin");
    return GnssTime::from_week_tow(seconds/604800,
        (seconds%604800)*kNanosecondsPerSecond);
}

/** @brief Parse an optional time bound. @param s Native time tag.
 * @return Absent for the all-zero undefined tag. */
std::optional<GnssTime> bound(const std::string& s) {
    if(s=="0000:000:00000") return std::nullopt;
    return epoch(s);
}

/** @brief Check a RINEX code/phase observation identifier.
 * @param s Observable. @return True for supported structural syntax. */
bool observable(const std::string& s) {
    return s.size()==3 && (s[0]=='C' || s[0]=='L') &&
        std::isdigit(static_cast<unsigned char>(s[1])) &&
        std::isupper(static_cast<unsigned char>(s[2]));
}

/** @brief Decode a GPS satellite-only solution line.
 * @param line Fixed-width solution record. @param n Physical source line.
 * @param mode Header bias mode. @return Record or absence for unsupported scope. */
std::optional<gnss::BiasRecord> record(const std::string& line,std::uint64_t n,
                                     gnss::BiasMode mode) {
    const auto type=field(line,1,4);
    gnss::BiasKind kind;
    if(type=="OSB") kind=gnss::BiasKind::Osb;
    else if(type=="DSB") kind=gnss::BiasKind::Dsb;
    else if(type=="ISB") kind=gnss::BiasKind::Isb;
    else throw std::invalid_argument("Unsupported bias type");
    if(line.size()<103) throw std::invalid_argument("Short bias record");
    for(const auto i:{0u,5u,10u,14u,24u,29u,34u,49u,64u,69u,91u,103u,125u})
        if(i<line.size() && line[i]!=' ') throw std::invalid_argument("Invalid bias field separator");
    const auto svn=field(line,6,4),prn=field(line,11,3),station=field(line,15,9);
    if(prn.empty() || prn[0]!='G') return std::nullopt;
    const bool generic=svn=="G" && prn=="G";
    const auto scope=generic?(station.empty()?gnss::BiasScope::System:gnss::BiasScope::Receiver):
        (station.empty()?gnss::BiasScope::Satellite:gnss::BiasScope::SatelliteReceiver);
    if(!generic && (prn.size()!=3 || svn.size()!=4 || svn[0]!='G'))
        throw std::invalid_argument("Missing GPS SVN/PRN identity");
    if(!generic) static_cast<void>(integer(svn.substr(1),1,999));
    const SatelliteId satellite{Constellation::Gps,generic?std::uint16_t{0}:
        static_cast<std::uint16_t>(integer(prn.substr(1),1,32))};
    if(scope==gnss::BiasScope::Receiver || scope==gnss::BiasScope::SatelliteReceiver)
        return std::nullopt;
    if(scope==gnss::BiasScope::System && kind!=gnss::BiasKind::Isb)
        return std::nullopt;
    const auto obs1=field(line,25,4),obs2=field(line,30,4);
    if(!observable(obs1) || (kind==gnss::BiasKind::Osb?!obs2.empty():
        (!observable(obs2) || obs1==obs2 || obs1[0]!=obs2[0])))
        throw std::invalid_argument("Invalid bias observable pair");
    if((mode==gnss::BiasMode::Absolute)!=(kind==gnss::BiasKind::Osb))
        throw std::invalid_argument("Bias mode/type mismatch");
    const auto from=bound(field(line,35,14)),until=bound(field(line,50,14));
    if(from && until && *until<=*from) throw std::invalid_argument("Invalid bias interval");
    const auto unit=field(line,65,4);
    gnss::BiasUnit u;
    if(unit=="ns") u=gnss::BiasUnit::Nanoseconds;
    else if(unit=="cyc" && obs1[0]=='L') u=gnss::BiasUnit::Cycles;
    else throw std::invalid_argument("Unsupported bias unit");
    const double value=real(field(line,70,21)),sigma=real(field(line,92,11));
    std::optional<double> slope,slope_sigma;
    const auto a=field(line,104,21),b=field(line,126,11);
    if(!a.empty()) slope=real(a);
    if(!b.empty()) slope_sigma=real(b);
    if((slope && !from && !until) || sigma<0 || (slope_sigma && (!slope || *slope_sigma<0)) ||
       (line.size()>137 && !trim(line.substr(137)).empty()))
        throw std::invalid_argument("Invalid bias uncertainty or trailing data");
    return gnss::BiasRecord{kind,satellite,svn,obs1,obs2,from,until,u,
                            value,sigma,slope,slope_sigma,n,scope};
}

}

/**
 * @brief Read decompressed Bias-SINEX 1.00, GPS satellite-only bias records.
 * @param stream ASCII input. @param source_id Stable source identity.
 * @return Native product with code/phase records and reference metadata.
 * @throws std::runtime_error For malformed or unsupported input.
 * @note Require explicit G/GPS time; allow undefined validity bounds. Skip receiver,
 * receiver-group and non-GPS records. Retain system ISBs for validation only.
 */
gnss::BiasSinexData read_bias_sinex(std::istream& stream,const std::string& source_id) {
    std::uint64_t n=0;
    try {
        std::string line;
        if(source_id.empty() || !std::getline(stream,line))
            throw std::invalid_argument("Empty Bias-SINEX input");
        ++n;
        std::istringstream header(line);
        std::string magic,version,creator,created,agency,start,end,mode,count;
        if(!(header>>magic>>version>>creator>>created>>agency>>start>>end>>mode>>count) ||
           magic!="%=BIA" || version!="1.00" || (mode!="A" && mode!="R") ||
           agency.size()!=3 || creator.size()!=3 || count.size()!=8)
            throw std::invalid_argument("Unsupported Bias-SINEX header");
        const auto expected=integer(count,0,100000000);
        gnss::BiasSinexData out{};
        out.source_id=source_id;out.agency=agency;
        out.mode=mode=="A"?gnss::BiasMode::Absolute:gnss::BiasMode::Relative;
        out.creation_tag=created;
        out.creator=creator;
        if(!bound(created)) throw std::invalid_argument("Undefined creation time");
        out.solution_start=bound(start);
        out.solution_end=bound(end);
        if(out.solution_start && out.solution_end && *out.solution_end<*out.solution_start)
            throw std::invalid_argument("Invalid header solution bounds");
        std::string trailing;
        if(header>>trailing) throw std::invalid_argument("Trailing header data");
        std::string block;
        std::set<std::string> blocks;
        const std::set<std::string> allowed{"FILE/REFERENCE","FILE/COMMENT","INPUT/ACKNOWLEDGMENTS",
            "BIAS/DESCRIPTION","BIAS/RECEIVER_INFORMATION","BIAS/SOLUTION"};
        bool description=false,solution=false,footer=false,mode_seen=false;
        std::size_t rows=0;
        while(std::getline(stream,line)) {
            ++n;
            if(!line.empty() && line.back()=='\r') line.pop_back();
            const auto body=trim(line);
            if(body.empty()) continue;
            if(footer) throw std::invalid_argument("Data after Bias-SINEX footer");
            if(line[0]=='*') continue;
            if(body=="%=ENDBIA") {
                if(!block.empty()) throw std::invalid_argument("Unclosed Bias-SINEX block");
                footer=true;continue;
            }
            if(line[0]=='+') {
                if(block=="FILE/COMMENT" && !allowed.count(body.substr(1))) continue;
                if(!block.empty()) throw std::invalid_argument("Nested Bias-SINEX block");
                block=body.substr(1);
                if(!allowed.count(block) || !blocks.insert(block).second)
                    throw std::invalid_argument("Unknown or duplicate Bias-SINEX block");
                if(block=="BIAS/DESCRIPTION") {
                    if(description) throw std::invalid_argument("Duplicate description");
                    description=true;
                } else if(block=="BIAS/SOLUTION") {
                    if(solution || !description || !mode_seen ||
                       (out.time_system!="G" && out.time_system!="GPS"))
                        throw std::invalid_argument("Missing or unsupported bias time/mode");
                    solution=true;
                }
                continue;
            }
            if(line[0]=='-') {
                if(block==body.substr(1) && !block.empty()) {
                    block.clear();continue;
                }
                /* Published DLR products contain hyphen-led prose in FILE/COMMENT. */
                if(block!="FILE/COMMENT" || allowed.count(body.substr(1)))
                    throw std::invalid_argument("Mismatched Bias-SINEX block");
                continue;
            }
            if(block=="BIAS/DESCRIPTION") {
                out.description.push_back(line);
                std::istringstream in(body);
                std::string key,value;
                in>>key>>value;
                if(key=="TIME_SYSTEM") {
                    if(!out.time_system.empty() && out.time_system!=value)
                        throw std::invalid_argument("Conflicting bias time systems");
                    out.time_system=value;
                } else if(key=="BIAS_MODE") {
                    if(value!=(mode=="A"?"ABSOLUTE":"RELATIVE"))
                        throw std::invalid_argument("Conflicting bias modes");
                    mode_seen=true;
                } else if(key=="SATELLITE_CLOCK_REFERENCE_OBSERVABLES" && value=="G") {
                    std::string a,b;
                    if(!(in>>a)) continue;
                    if(!(in>>b) || !observable(a) || !observable(b) ||
                       a[0]!='C' || b[0]!='C' || a==b)
                        throw std::invalid_argument("Invalid GPS clock reference");
                    const auto pair=std::make_pair(a,b);
                    if(out.gps_clock_reference && *out.gps_clock_reference!=pair)
                        throw std::invalid_argument("Conflicting GPS clock references");
                    out.gps_clock_reference=pair;
                }
            } else if(block=="BIAS/SOLUTION") {
                ++rows;
                auto item=record(line,n,out.mode);
                if(item) out.records.push_back(std::move(*item));
                else ++out.skipped_records;
            } else if(block.empty()) {
                throw std::invalid_argument("Unexpected Bias-SINEX record");
            }
        }
        if(stream.bad() || !footer || !solution || !blocks.count("FILE/REFERENCE") || rows!=static_cast<std::size_t>(expected))
            throw std::invalid_argument("Incomplete Bias-SINEX product or count mismatch");
        return out;
    } catch(const std::exception& e) {
        throw std::runtime_error(source_id+":"+std::to_string(n)+": "+e.what());
    }
}

}
