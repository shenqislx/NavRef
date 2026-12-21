#pragma once

#include <Eigen/Core>

#include <optional>

namespace navref::ins {

/* WGS-84 defining dynamical form factor J2 (NGA.STND.0036_1.0.0_WGS84). */
inline constexpr double kWgs84J2 = 1.08262982131292e-3;

struct GravityEvaluation {
    /* Effective ECEF gravity g^e = gamma^e(r) - Omega^2 r, in m/s^2. */
    Eigen::Vector3d gravity_ecef_mps2{Eigen::Vector3d::Zero()};
    /* Exact symmetric analytic gradient Gamma = dg^e / dr^e, in s^-2. */
    Eigen::Matrix3d gradient_ecef_s2{Eigen::Matrix3d::Zero()};
};

/**
 * @brief Evaluate closed-form WGS-84 J2 effective ECEF gravity and its exact analytic gradient.
 * @param position_ecef_m Position in ECEF metres; radius must be finite and at least a/2.
 * @return Effective gravity vector (including centrifugal acceleration once) and symmetric gradient,
 *         or nullopt for nonfinite or deep-interior coordinates.
 * @see Mathematical Reference Section 3.
 */
[[nodiscard]] std::optional<GravityEvaluation> wgs84_gravity_ecef(
    const Eigen::Vector3d& position_ecef_m) noexcept;

/**
 * @brief Evaluate WGS-84 Somigliana normal gravity magnitude with free-air altitude correction.
 * @param latitude_rad Finite geodetic latitude in radians.
 * @param ellipsoidal_height_m Finite ellipsoidal height in metres.
 * @return Normal gravity magnitude in m/s^2, or nullopt for nonfinite inputs.
 */
[[nodiscard]] std::optional<double> wgs84_somigliana_gravity_mps2(
    double latitude_rad, double ellipsoidal_height_m = 0.0) noexcept;

}
