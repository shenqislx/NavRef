#include "navref/io/ionex_reader.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace navref::io {
namespace {

/** @brief Trim ASCII whitespace. @param s Field. @return Trimmed field. */
std::string_view trim(std::string_view s) {
    const auto first = s.find_first_not_of(" \t\r");
    return first == std::string_view::npos ? std::string_view{} :
        s.substr(first, s.find_last_not_of(" \t\r") - first + 1);
}

/** @brief Extract a bounded fixed-width field. @param s Line. @param p Offset.
 * @param n Width. @return Available field characters. */
std::string_view field(std::string_view s, std::size_t p, std::size_t n) {
    return p < s.size() ? s.substr(p, n) : std::string_view{};
}

/** @brief Extract IONEX record label. @param s Line. @return Trimmed label. */
std::string_view label(std::string_view s) {
    return trim(field(s, 60, 20));
}

/** @brief Parse a finite real in the classic locale. @param s Field. @return Value. */
double real(std::string_view s) {
    std::istringstream in{std::string(trim(s))};
    in.imbue(std::locale::classic());
    double v;
    if (!(in >> v) || !in.eof() || !std::isfinite(v)) {
        throw std::invalid_argument("Invalid IONEX numeric field");
    }
    return v;
}

/** @brief Parse a bounded integer. @param s Field. @param lo Minimum.
 * @param hi Maximum. @return Integer value. */
int integer(std::string_view s, int lo, int hi) {
    const double v = real(s);
    if (v != std::trunc(v) || v < lo || v > hi) {
        throw std::invalid_argument("IONEX integer outside range");
    }
    return static_cast<int>(v);
}

/** @brief Test Gregorian leap year. @param y Year. @return Leap-year flag. */
bool leap(int y) {
    return y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
}

/** @brief Convert IONEX UTC calendar to GPST using a caller-verified fixed offset.
 * @param s Epoch record. @param offset GPS minus UTC in seconds.
 * @return GPST instant. @note Leap-second-spanning products require separate handling. */
GnssTime epoch(std::string_view s, int offset) {
    const int y = integer(field(s, 0, 6), 1980, 2272);
    const int m = integer(field(s, 6, 6), 1, 12);
    const int d = integer(field(s, 12, 6), 1, 31);
    const int h = integer(field(s, 18, 6), 0, 23);
    const int min = integer(field(s, 24, 6), 0, 59);
    const int sec = integer(field(s, 30, 6), 0, 59);
    const std::array<int,12> days{31, leap(y)?29:28,31,30,31,30,31,31,30,31,30,31};
    if (d > days[m-1]) {
        throw std::invalid_argument("Invalid IONEX calendar date");
    }
    std::int64_t n = -5;
    for (int i=1980; i<y; ++i) {
        n += leap(i)?366:365;
    }
    for (int i=1; i<m; ++i) {
        n += days[i-1];
    }
    const auto seconds = (n+d-1)*86400 + h*3600 + min*60 + sec + offset;
    if (seconds < 0) {
        throw std::invalid_argument("IONEX epoch precedes GPST origin");
    }
    return GnssTime::from_week_tow(seconds/604800,
        (seconds%604800)*kNanosecondsPerSecond);
}

/** @brief Parse a regular signed axis. @param s Header record. @return Axis. */
gnss::GridAxis axis(std::string_view s) {
    const double a=real(field(s,2,6)), b=real(field(s,8,6)), step=real(field(s,14,6));
    if (step == 0 || std::abs(a)>360 || std::abs(b)>360) {
        throw std::invalid_argument("Unsupported IONEX axis");
    }
    const double n=(b-a)/step;
    if (n<1 || n>10000 || std::abs(n-std::round(n))>1e-7) {
        throw std::invalid_argument("Invalid IONEX grid count");
    }
    return {a,step,static_cast<std::size_t>(std::llround(n))+1};
}

/** @brief Read one required line. @param in Stream. @param n Source line counter.
 * @return Line without CR. */
std::string next(std::istream& in, std::size_t& n) {
    std::string s;
    if (!std::getline(in,s)) {
        throw std::runtime_error("Unexpected IONEX EOF or read failure");
    }
    ++n;
    if (!s.empty() && s.back()=='\r') {
        s.pop_back();
    }
    return s;
}

/** @brief Compare grid metadata at file precision. @param a First value.
 * @param b Second value. @return True if equal within tolerance. */
bool same(double a,double b) {
    return std::abs(a-b)<1e-6;
}

struct Block {
    int number;
    std::optional<GnssTime> time;
    std::vector<std::optional<double>> values;
};

/** @brief Read a rectangular TEC/RMS block in native row order.
 * @param in Stream. @param n Line counter. @param data Grid metadata.
 * @param number Map ID. @param exponent Decimal scaling. @param rms RMS block flag.
 * @return Map with optional epoch and missing cells. */
Block block(std::istream& in,std::size_t& n,const gnss::IonexData& data,
            int number,int exponent,bool rms) {
    const auto rows=data.latitude.count, cols=data.longitude.count;
    Block b{number,std::nullopt,std::vector<std::optional<double>>(rows*cols)};
    std::vector<bool> seen(rows,false);
    std::size_t count=0;
    const double scale=std::pow(10.0,exponent);
    for (;;) {
        const auto s=next(in,n);
        const auto tag=label(s);
        if (tag=="EPOCH OF CURRENT MAP") {
            if (b.time || count!=0) {
                throw std::invalid_argument("Duplicate or misplaced map epoch");
            }
            b.time=epoch(s,data.gps_minus_utc_s);
        } else if (tag=="LAT/LON1/LON2/DLON/H") {
            const double lat=real(field(s,2,6));
            const double index=(lat-data.latitude.first_deg)/data.latitude.step_deg;
            if (index< -1e-7 || index>static_cast<double>(rows-1)+1e-7 ||
                std::abs(index-std::round(index))>1e-7) {
                throw std::invalid_argument("IONEX latitude row outside grid");
            }
            const auto row=static_cast<std::size_t>(std::llround(index));
            if (seen[row] || !same(real(field(s,8,6)),data.longitude.first_deg) ||
                !same(real(field(s,14,6)),data.longitude.first_deg+
                    data.longitude.step_deg*(cols-1)) ||
                !same(real(field(s,20,6)),data.longitude.step_deg) ||
                !same(real(field(s,26,6))*1000,data.shell_height_m)) {
                throw std::invalid_argument("IONEX row inconsistent with header");
            }
            seen[row]=true;
            ++count;
            for (std::size_t j=0;j<cols;) {
                const auto values=next(in,n);
                const auto take=std::min<std::size_t>(16,cols-j);
                if (values.size()<5*take || !trim(field(values,5*take,values.size())).empty()) {
                    throw std::invalid_argument("Invalid IONEX row length");
                }
                for (std::size_t k=0;k<take;++k,++j) {
                    const int v=integer(field(values,5*k,5),-9999,99999);
                    if (v!=9999) {
                        if (rms && v<0) {
                            throw std::invalid_argument("Negative RMS");
                        }
                        b.values[row*cols+j]=v*scale;
                    }
                }
            }
        } else if (tag==(rms?"END OF RMS MAP":"END OF TEC MAP")) {
            if (integer(field(s,0,6),1,1000000)!=number || count!=rows || (!rms && !b.time)) {
                throw std::invalid_argument("Incomplete or mismatched IONEX map");
            }
            return b;
        } else {
            throw std::invalid_argument("Unexpected IONEX map record");
        }
    }
}

}

/**
 * @brief Read IONEX 1.0 single-layer global TEC maps with optional RMS.
 * @param stream ASCII file stream; decompress externally.
 * @param source_id Nonempty product identity.
 * @param gps_minus_utc_s Caller-verified constant GPST-UTC over the file.
 * @return Parsed maps with missing values and native grid metadata.
 * @throws std::runtime_error On malformed or unsupported data, with line context.
 */
gnss::IonexData read_ionex(std::istream& stream,const std::string& source_id,
                          int gps_minus_utc_s) {
    std::size_t n=0;
    try {
        if (source_id.empty() || gps_minus_utc_s<0 || gps_minus_utc_s>60) {
            throw std::invalid_argument("Invalid IONEX provenance or time offset");
        }
        auto s=next(stream,n);
        if (label(s)!="IONEX VERSION / TYPE" || real(field(s,0,8))!=1.0 ||
            field(s,20,1)!="I") {
            throw std::invalid_argument("Expected IONEX 1.0 ionosphere file");
        }
        gnss::IonexData result{source_id,"",0,0,{0,0,0},{0,0,0},gps_minus_utc_s,{}};
        int exponent=-1, dimension=0;
        std::optional<GnssTime> first,last;
        std::optional<int> expected;
        bool height_seen=false;
        std::vector<Block> rms_blocks;
        for (;;) {
            s=next(stream,n);
            const auto tag=label(s);
            if (tag=="END OF HEADER") {
                break;
            }
            if (tag=="BASE RADIUS") {
                result.base_radius_m=real(field(s,0,8))*1000;
            } else if (tag=="MAP DIMENSION") {
                dimension=integer(field(s,0,6),2,3);
            } else if (tag=="HGT1 / HGT2 / DHGT") {
                const double h=real(field(s,2,6));
                if (!same(h,real(field(s,8,6))) || real(field(s,14,6))!=0) {
                    throw std::invalid_argument("Only fixed single-layer IONEX supported");
                }
                result.shell_height_m=h*1000;
                height_seen=true;
            } else if (tag=="LAT1 / LAT2 / DLAT") {
                result.latitude=axis(s);
            } else if (tag=="LON1 / LON2 / DLON") {
                result.longitude=axis(s);
            } else if (tag=="EXPONENT") {
                exponent=integer(field(s,0,6),-9,9);
            } else if (tag=="MAPPING FUNCTION") {
                result.mapping_function=std::string(trim(field(s,0,60)));
            } else if (tag=="EPOCH OF FIRST MAP") {
                first=epoch(s,gps_minus_utc_s);
            } else if (tag=="EPOCH OF LAST MAP") {
                last=epoch(s,gps_minus_utc_s);
            } else if (tag=="# OF MAPS IN FILE") {
                expected=integer(field(s,0,6),1,1000000);
            }
        }
        const auto& lat=result.latitude;
        const auto& lon=result.longitude;
        if (dimension!=2 || !height_seen || result.base_radius_m<=0 ||
            result.shell_height_m<=0 || lat.count<2 || lon.count<2 ||
            lat.count*lon.count>2000000 ||
            std::abs(lat.first_deg)>90 ||
            std::abs(lat.first_deg+lat.step_deg*(lat.count-1))>90+1e-7 ||
            (!same(std::abs(lon.step_deg)*(lon.count-1),360) &&
             !same(std::abs(lon.step_deg)*lon.count,360)) ||
            (result.mapping_function!="COSZ" && result.mapping_function!="NONE")) {
            throw std::invalid_argument("Unsupported IONEX grid or mapping metadata");
        }
        for (;;) {
            if (!std::getline(stream,s)) {
                if (stream.bad() || !stream.eof()) {
                    throw std::runtime_error("IONEX read failure");
                }
                break;
            }
            ++n;
            if (!s.empty() && s.back()=='\r') {
                s.pop_back();
            }
            const auto tag=label(s);
            if (tag=="END OF FILE") {
                break;
            }
            if (tag=="START OF TEC MAP" || tag=="START OF RMS MAP") {
                const bool rms=tag=="START OF RMS MAP";
                auto b=block(stream,n,result,integer(field(s,0,6),1,1000000),exponent,rms);
                if (rms) {
                    rms_blocks.push_back(std::move(b));
                } else {
                    if (!result.maps.empty() && *b.time<=result.maps.back().time) {
                        throw std::invalid_argument("Unordered TEC epochs");
                    }
                    if (std::any_of(result.maps.begin(),result.maps.end(),
                        [&b](const auto& m){return m.map_number==b.number;})) {
                        throw std::invalid_argument("Duplicate TEC map ID");
                    }
                    result.maps.push_back({*b.time,b.number,std::move(b.values),{}});
                }
            } else if (!trim(s).empty() && tag!="COMMENT") {
                throw std::invalid_argument("Unsupported IONEX data record");
            }
        }
        if (result.maps.empty() || (first && *first!=result.maps.front().time) ||
            (last && *last!=result.maps.back().time) ||
            (expected && static_cast<std::size_t>(*expected)!=result.maps.size() &&
             static_cast<std::size_t>(*expected)!=result.maps.size()+rms_blocks.size())) {
            throw std::invalid_argument("IONEX map count or coverage mismatch");
        }
        for (auto& b:rms_blocks) {
            auto it=std::find_if(result.maps.begin(),result.maps.end(),
                [&b](const auto& m){return m.map_number==b.number;});
            if (it==result.maps.end() || !it->rms.empty() || (b.time && *b.time!=it->time)) {
                throw std::invalid_argument("Unmatched or duplicate RMS map");
            }
            it->rms=std::move(b.values);
        }
        return result;
    } catch (const std::exception& e) {
        throw std::runtime_error(source_id+":"+std::to_string(n)+": "+e.what());
    }
}

}
