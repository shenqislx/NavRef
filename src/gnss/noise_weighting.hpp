#pragma once

#include "navref/gnss/stochastic_model.hpp"
#include <cmath>
#include <optional>

namespace navref::gnss::noise_detail {

/** @brief Check finite nonnegative standard deviation. @param x Sigma. @return Validity. */
inline bool nonnegative(double x) {return std::isfinite(x) && x>=0.0;}

/** @brief Check finite positive scalar. @param x Value. @return Validity. */
inline bool positive(double x) {return std::isfinite(x) && x>0.0;}

/** @brief Convert CN0 difference to sigma in the reference units.
 * @param reference_sigma Reference sigma. @param reference_cn0 Reference dB-Hz.
 * @param cn0 Measured dB-Hz. @return Empirical sigma. */
inline double cn0_sigma(double reference_sigma,double reference_cn0,double cn0) {
    return reference_sigma*std::pow(10.0,(reference_cn0-cn0)/20.0);
}

/** @brief Validate an elevation mapping selection. @param kind Mapping. @return Validity. */
inline bool valid_mapping(ElevationMapping kind) {
    return kind==ElevationMapping::Constant || kind==ElevationMapping::Cosecant ||
        kind==ElevationMapping::ThinShell;
}

/** @brief Map a zenith residual sigma to a slant sigma.
 * @param kind Mapping. @param elevation Positive elevation radians.
 * @param radius Earth radius. @param height Shell height. @return Mapping or absence. */
inline std::optional<double> elevation_mapping(ElevationMapping kind,double elevation,double radius,double height) {
    switch(kind) {
    case ElevationMapping::Constant: return 1.0;
    case ElevationMapping::Cosecant: return 1.0/std::sin(elevation);
    case ElevationMapping::ThinShell: {
        if(!positive(radius) || !positive(height)) return std::nullopt;
        const double ratio=1.0/(1.0+height/radius);
        const double x=ratio*std::cos(elevation);
        const double d=1.0-x*x;
        if(!(d>0)) return std::nullopt;
        return 1.0/std::sqrt(d);
    }
    }
    return std::nullopt;
}

}
