#include "navref/gnss/gim.hpp"
#include "navref/math/physical_constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

constexpr double kDeg = kPi / 180.0;
constexpr double kL1DelayPerTecu = 40.3e16 / (1575420000.0 * 1575420000.0);

/** @brief Validate receiver geodetic coordinates. @param p Receiver position.
 * @return True for finite canonical coordinates. */
bool valid_receiver(const atlas::GeodeticPosition& p) {
    return std::isfinite(p.latitude_rad) && std::abs(p.latitude_rad)<=kPi/2 &&
        std::isfinite(p.longitude_rad) && std::abs(p.longitude_rad)<=kPi &&
        std::isfinite(p.ellipsoidal_height_m);
}

/** @brief Test axis structural bounds. @param a Native regular axis.
 * @return True for a finite nondegenerate axis with bounded size. */
bool valid_axis(const GridAxis& a) {
    return a.count>=2 && a.count<=10001 && std::isfinite(a.first_deg) &&
           std::isfinite(a.step_deg) && a.step_deg!=0;
}

/** @brief Determine unique periodic longitude count. @param a Longitude axis.
 * @return Count excluding an optional duplicate endpoint, or zero if not global. */
std::size_t periodic_count(const GridAxis& a) {
    if (!valid_axis(a)) {
        return 0;
    }
    const auto step=std::abs(a.step_deg);
    if (std::abs(step*(a.count-1)-360)<1e-6) {
        return a.count-1;
    }
    return std::abs(step*a.count-360)<1e-6 ? a.count : 0;
}

struct Sample {
    GimStatus status;
    double tec;
    std::optional<double> rms;
};

/** @brief Bilinearly interpolate one map at a pierce point.
 * @param data Native grid metadata. @param map TEC/RMS cells.
 * @param lat Latitude degrees. @param lon Longitude degrees.
 * @return TEC and optional RMS; no nearest-cell or missing-cell fallback. */
Sample interpolate(const IonexData& data,const TecMap& map,double lat,double lon) {
    const auto& a=data.latitude;
    const auto& b=data.longitude;
    const auto count=periodic_count(b);
    double y=(lat-a.first_deg)/a.step_deg;
    if (!std::isfinite(y) || y< -1e-10 || y>static_cast<double>(a.count-1)+1e-10) {
        return {GimStatus::OutsideGrid,0,std::nullopt};
    }
    y=std::clamp(y,0.0,static_cast<double>(a.count-1));
    if (std::abs(y-std::round(y))<=1e-12) {
        y=std::round(y);
    }
    double x=std::fmod((lon-b.first_deg)/b.step_deg,static_cast<double>(count));
    if (x<0) {
        x+=count;
    }
    if (std::abs(x-std::round(x))<=1e-12) {
        x=std::round(x);
    }
    if (x>=static_cast<double>(count)) {
        x=0;
    }
    const auto i=static_cast<std::size_t>(std::floor(y));
    const auto j=static_cast<std::size_t>(std::floor(x));
    const auto i1=std::min(i+1,a.count-1);
    const auto j1=(j+1)%count;
    const double fy=y-i,fx=x-j;
    const std::array<std::size_t,4> indices{
        i*b.count+j,i*b.count+j1,i1*b.count+j,i1*b.count+j1};
    const std::array<double,4> weights{
        (1-fy)*(1-fx),(1-fy)*fx,fy*(1-fx),fy*fx};
    double tec=0,rms=0;
    bool rms_valid=!map.rms.empty();
    for (std::size_t k=0;k<4;++k) {
        if (weights[k]==0) {
            continue;
        }
        const auto v=map.tec[indices[k]];
        if (!v || !std::isfinite(*v) || *v<0) {
            return {GimStatus::MissingCell,0,std::nullopt};
        }
        tec+=weights[k]* *v;
        if (rms_valid) {
            const auto r=map.rms[indices[k]];
            if (!r || !std::isfinite(*r) || *r<0) {
                rms_valid=false;
            } else {
                rms+=weights[k]* *r;
            }
        }
    }
    return {GimStatus::Success,tec,rms_valid?std::optional<double>(rms):std::nullopt};
}

/** @brief Create an unavailable GIM estimate. @param status Failure reason.
 * @return Explicit failure with no numeric correction. */
GimResult failure(GimStatus status) {
    return {status,std::nullopt};
}

}

/**
 * @brief Compute local azimuth clockwise from north and elevation above the horizon.
 * @param receiver WGS84 geodetic receiver position.
 * @param line_of_sight_ecef Receiver-to-satellite ECEF direction, reception axes.
 * @return Angles in radians; azimuth zero at exact zenith/nadir.
 * @throws std::invalid_argument For invalid position or direction.
 */
LookAngles look_angles(const atlas::GeodeticPosition& receiver,
                       const Eigen::Vector3d& line_of_sight_ecef) {
    const double norm=line_of_sight_ecef.stableNorm();
    if (!valid_receiver(receiver) || !line_of_sight_ecef.allFinite() ||
        !std::isfinite(norm) || norm<=0) {
        throw std::invalid_argument("Invalid look-angle input");
    }
    const Eigen::Vector3d enu=atlas::rotation_ecef_to_enu(receiver)*
        (line_of_sight_ecef/norm);
    const double horizontal=std::hypot(enu.x(),enu.y());
    double azimuth=horizontal<1e-14?0:std::atan2(enu.x(),enu.y());
    if (azimuth<0) {
        azimuth+=2*kPi;
    }
    return {azimuth,std::atan2(enu.z(),horizontal)};
}

/**
 * @brief Build an owning index of compatible global single-layer TEC products.
 * @param products Products ordered by explicit precedence; first wins at duplicate epochs.
 * @throws std::invalid_argument For empty or incompatible product metadata or map sizes.
 * @note Different grid resolutions are allowed, but shell radius/height and
 * mapping convention must match. Duplicate epochs within one product are rejected.
 */
GimProvider::GimProvider(std::vector<IonexData> products):products_(std::move(products)) {
    if (products_.empty()) {
        throw std::invalid_argument("No IONEX products");
    }
    const auto& first=products_.front();
    for (std::size_t i=0;i<products_.size();++i) {
        const auto& p=products_[i];
        if (p.source_id.empty() || p.maps.empty() || !valid_axis(p.latitude) ||
            periodic_count(p.longitude)<2 || p.latitude.count*p.longitude.count>2000000 ||
            std::abs(p.latitude.first_deg)>90 ||
            std::abs(p.latitude.first_deg+p.latitude.step_deg*(p.latitude.count-1))>90+1e-7 ||
            !std::isfinite(p.base_radius_m) || !std::isfinite(p.shell_height_m) ||
            p.base_radius_m<=0 || p.shell_height_m<=0 ||
            !std::isfinite(p.base_radius_m+p.shell_height_m) ||
            p.base_radius_m!=first.base_radius_m || p.shell_height_m!=first.shell_height_m ||
            p.mapping_function!=first.mapping_function ||
            (p.mapping_function!="COSZ" && p.mapping_function!="NONE")) {
            throw std::invalid_argument("Incompatible or invalid IONEX product");
        }
        const auto size=p.latitude.count*p.longitude.count;
        for (std::size_t j=0;j<p.maps.size();++j) {
            const auto& m=p.maps[j];
            if (m.tec.size()!=size || (!m.rms.empty() && m.rms.size()!=size) ||
                (j>0 && m.time<=p.maps[j-1].time)) {
                throw std::invalid_argument("Invalid IONEX map dimensions or epoch order");
            }
            epochs_.emplace(m.time,std::make_pair(i,j));
        }
    }
}

/**
 * @brief Evaluate slant L1 ionosphere using bracketed global TEC maps.
 * @param time Physical reception GPST.
 * @param receiver WGS84 geodetic position; spherical model neglects receiver height.
 * @param angles Reception-epoch azimuth/elevation in radians.
 * @param policy Time gap limit and Earth-fixed or sun-fixed interpolation.
 * @return Delay, mapped RMS indicator and source/epoch provenance, or explicit failure.
 * @note Standard spherical single-layer mapping, including explicit use for NONE
 * producer metadata. No extrapolation or fallback; rates are not inferred here.
 */
GimResult GimProvider::evaluate(GnssTime time,const atlas::GeodeticPosition& receiver,
                                LookAngles angles,const GimPolicy& policy) const {
    if (!valid_receiver(receiver) || !std::isfinite(angles.azimuth_rad) ||
        !std::isfinite(angles.elevation_rad) || angles.elevation_rad<=0 ||
        angles.elevation_rad>kPi/2 || !std::isfinite(policy.max_gap_s) ||
        policy.max_gap_s<=0 || (policy.interpolation!=GimInterpolation::EarthFixed &&
        policy.interpolation!=GimInterpolation::SunFixed)) {
        return failure(GimStatus::InvalidInput);
    }
    auto upper=epochs_.lower_bound(time);
    if (upper==epochs_.end() || (upper==epochs_.begin() && upper->first!=time)) {
        return failure(GimStatus::OutsideTimeCoverage);
    }
    const auto lower=upper->first==time?upper:std::prev(upper);
    double gap=0,dt=0;
    try {
        gap=upper->first.difference_seconds(lower->first);
        dt=time.difference_seconds(lower->first);
    } catch (const std::overflow_error&) {
        return failure(GimStatus::Gap);
    }
    if (gap>policy.max_gap_s) {
        return failure(GimStatus::Gap);
    }
    const double f=gap==0?0:dt/gap;
    const auto& p=products_[lower->second.first];
    const auto& p2=products_[upper->second.first];
    const double z=std::asin(p.base_radius_m/(p.base_radius_m+p.shell_height_m)*
                              std::cos(angles.elevation_rad));
    const double psi=kPi/2-angles.elevation_rad-z;
    const double lat=std::asin(std::clamp(std::sin(receiver.latitude_rad)*std::cos(psi)+
        std::cos(receiver.latitude_rad)*std::sin(psi)*std::cos(angles.azimuth_rad),-1.0,1.0));
    const double lon=std::remainder(receiver.longitude_rad+
        std::atan2(std::sin(psi)*std::sin(angles.azimuth_rad)*std::cos(receiver.latitude_rad),
            std::cos(psi)-std::sin(receiver.latitude_rad)*std::sin(lat)),2*kPi);
    const double shift=policy.interpolation==GimInterpolation::SunFixed?360.0/86400:0;
    const auto a=interpolate(p,p.maps[lower->second.second],lat/kDeg,lon/kDeg+shift*dt);
    if (a.status!=GimStatus::Success) {
        return failure(a.status);
    }
    const auto b=gap==0?a:interpolate(p2,p2.maps[upper->second.second],
        lat/kDeg,lon/kDeg+shift*(dt-gap));
    if (b.status!=GimStatus::Success) {
        return failure(b.status);
    }
    const double vtec=(1-f)*a.tec+f*b.tec;
    const double mapping=1/std::cos(z);
    const double scale=kL1DelayPerTecu*mapping;
    std::optional<double> rms;
    if (a.rms && b.rms) {
        rms=scale*((1-f)* *a.rms+f* *b.rms);
    }
    return {GimStatus::Success,GimEstimate{scale*vtec,rms,vtec,mapping,lat,lon,
        lower->first,upper->first,p.source_id,p2.source_id}};
}

/**
 * @brief Compute a baseline Saastamoinen zenith delay with simple sine mapping.
 * @param receiver WGS84 geodetic position; ellipsoidal height approximates orthometric height.
 * @param elevation_rad Elevation in radians, at least five degrees.
 * @param weather Surface pressure in hPa, temperature K, relative humidity fraction [0,1].
 * @return Slant neutral-atmosphere delay in meters, or absence outside the domain.
 * @note No hidden standard meteorology, gradients or precision mapping function.
 */
std::optional<double> saastamoinen_delay_m(const atlas::GeodeticPosition& receiver,
    double elevation_rad,const SurfaceWeather& weather) {
    if (!valid_receiver(receiver) || receiver.ellipsoidal_height_m< -500 ||
        receiver.ellipsoidal_height_m>10000 || !std::isfinite(elevation_rad) ||
        elevation_rad<5*kDeg || elevation_rad>kPi/2 ||
        !std::isfinite(weather.pressure_hpa) || weather.pressure_hpa<=0 ||
        weather.pressure_hpa>1200 || !std::isfinite(weather.temperature_k) ||
        weather.temperature_k<180 || weather.temperature_k>330 ||
        !std::isfinite(weather.relative_humidity) || weather.relative_humidity<0 ||
        weather.relative_humidity>1) {
        return std::nullopt;
    }
    const double t=weather.temperature_k-273.15;
    const double vapor=weather.relative_humidity*6.112*std::exp(17.62*t/(243.12+t));
    const double hydro=0.0022768*weather.pressure_hpa/
        (1-0.00266*std::cos(2*receiver.latitude_rad)-2.8e-7*receiver.ellipsoidal_height_m);
    const double wet=0.002277*(1255/weather.temperature_k+0.05)*vapor;
    return (hydro+wet)/std::sin(elevation_rad);
}

}
