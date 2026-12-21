#include "navref/ins/gravity.hpp"

#include "navref/math/physical_constants.hpp"

#include <cmath>

namespace navref::ins {

/**
 * @brief Evaluate closed-form WGS-84 J2 effective ECEF gravity and its exact analytic gradient.
 * @param position_ecef_m Position in ECEF metres; radius must be finite and at least a/2.
 * @return Effective gravity vector (including centrifugal acceleration once) and symmetric gradient,
 *         or nullopt for nonfinite or deep-interior coordinates.
 * @see Mathematical Reference Section 3.
 */
std::optional<GravityEvaluation> wgs84_gravity_ecef(
    const Eigen::Vector3d& position_ecef_m) noexcept {
    if (!position_ecef_m.allFinite()) {
        return std::nullopt;
    }
    const double r2 = position_ecef_m.squaredNorm();
    if (!std::isfinite(r2) || r2 <= 0.0) {
        return std::nullopt;
    }
    const double r = std::sqrt(r2);
    if (!std::isfinite(r) || r < 0.5 * kWgs84SemiMajorAxisM) {
        return std::nullopt;
    }

    const double inv_r = 1.0 / r;
    const double inv_r2 = inv_r * inv_r;
    const double inv_r3 = inv_r2 * inv_r;
    const double inv_r5 = inv_r3 * inv_r2;
    const double inv_r7 = inv_r5 * inv_r2;

    const double mu = kWgs84GravitationalParameterM3ps2;
    const double a2 = kWgs84SemiMajorAxisM * kWgs84SemiMajorAxisM;
    const double mu_j2_a2 = mu * kWgs84J2 * a2;
    const double z = position_ecef_m.z();
    const double s2 = (z * z) * inv_r2;

    /* Write gamma^e = A(r, z) * r^e + B(r) * z * e_z for exact symmetric Hessian derivation. */
    const double coeff_a =
        -mu * inv_r3 - 1.5 * mu_j2_a2 * inv_r5 + 7.5 * mu_j2_a2 * s2 * inv_r5;
    const double coeff_b = -3.0 * mu_j2_a2 * inv_r5;

    const double omega2 = kWgs84EarthRotationRadps * kWgs84EarthRotationRadps;
    GravityEvaluation out{};
    out.gravity_ecef_mps2 = coeff_a * position_ecef_m;
    out.gravity_ecef_mps2.z() += coeff_b * z;
    /* Add centrifugal acceleration -Omega^2 r = [omega^2 x, omega^2 y, 0]^T once. */
    out.gravity_ecef_mps2.x() += omega2 * position_ecef_m.x();
    out.gravity_ecef_mps2.y() += omega2 * position_ecef_m.y();

    const double da_dr_over_r =
        3.0 * mu * inv_r5 + 7.5 * mu_j2_a2 * (1.0 - 7.0 * s2) * inv_r7;
    const double da_dz = 15.0 * mu_j2_a2 * z * inv_r7;

    Eigen::Matrix3d gamma =
        coeff_a * Eigen::Matrix3d::Identity() +
        da_dr_over_r * (position_ecef_m * position_ecef_m.transpose());
    gamma.col(2) += da_dz * position_ecef_m;
    gamma.row(2) += da_dz * position_ecef_m.transpose();
    gamma(2, 2) += coeff_b;
    gamma(0, 0) += omega2;
    gamma(1, 1) += omega2;
    /* Enforce exact symmetry against floating-point rounding only. */
    out.gradient_ecef_s2 = 0.5 * (gamma + gamma.transpose());

    if (!out.gravity_ecef_mps2.allFinite() || !out.gradient_ecef_s2.allFinite()) {
        return std::nullopt;
    }
    return out;
}

/**
 * @brief Evaluate WGS-84 Somigliana normal gravity magnitude with free-air altitude correction.
 * @param latitude_rad Finite geodetic latitude in radians.
 * @param ellipsoidal_height_m Finite ellipsoidal height in metres.
 * @return Normal gravity magnitude in m/s^2, or nullopt for nonfinite inputs.
 */
std::optional<double> wgs84_somigliana_gravity_mps2(
    double latitude_rad, double ellipsoidal_height_m) noexcept {
    if (!std::isfinite(latitude_rad) || !std::isfinite(ellipsoidal_height_m)) {
        return std::nullopt;
    }
    constexpr double kGammaEquatorMps2 = 9.7803253359;
    constexpr double kSomiglianaK = 0.00193185265241;
    const double sin_lat = std::sin(latitude_rad);
    const double sin2 = sin_lat * sin_lat;
    const double denom = std::sqrt(1.0 - kWgs84EccentricitySquared * sin2);
    const double g0 = kGammaEquatorMps2 * (1.0 + kSomiglianaK * sin2) / denom;
    const double g = g0 - 3.086e-6 * ellipsoidal_height_m;
    if (!std::isfinite(g) || g <= 0.0) {
        return std::nullopt;
    }
    return g;
}

}
