#include "navref/ins/gravity.hpp"

#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <vector>

namespace navref::ins {
namespace {

/**
 * @brief Verify WGS-84 J2 effective gravity matches Somigliana normal gravity from equator to poles.
 */
TEST(InsGravity, MatchesSomiglianaAcrossLatitudesAndAltitudes) {
    struct Site {
        double lat_deg;
        double lon_deg;
        double height_m;
    };
    const std::vector<Site> sites{
        {0.0, 0.0, 0.0},
        {31.1605, 121.5458, 12.0},
        {-45.0, 170.0, 500.0},
        {89.999, 0.0, 0.0},
        {-89.999, 45.0, 100.0}
    };
    for (const auto& s : sites) {
        const double lat_rad = s.lat_deg * kPi / 180.0;
        const double lon_rad = s.lon_deg * kPi / 180.0;
        const atlas::GeodeticPosition geo{lat_rad, lon_rad, s.height_m};
        const Eigen::Vector3d r_e = atlas::geodetic_to_ecef(geo);
        const auto eval = wgs84_gravity_ecef(r_e);
        const auto som = wgs84_somigliana_gravity_mps2(lat_rad, s.height_m);
        ASSERT_TRUE(eval.has_value());
        ASSERT_TRUE(som.has_value());
        /* J2 + centrifugal potential agrees with exact Somigliana normal gravity to < 2e-4 m/s^2. */
        EXPECT_NEAR(eval->gravity_ecef_mps2.norm(), *som, 2e-4);
        /* Effective gravity points closely along local NED Down (+z in NED). */
        const Eigen::Vector3d g_ned = atlas::rotation_ecef_to_ned(geo) * eval->gravity_ecef_mps2;
        EXPECT_GT(g_ned.z(), 9.7);
        EXPECT_LT(std::hypot(g_ned.x(), g_ned.y()), 5e-4);
    }
}

/**
 * @brief Verify analytic J2 + centrifugal gradient matches central finite differences to < 1e-11 s^-2.
 */
TEST(InsGravity, AnalyticGradientMatchesCentralFiniteDifference) {
    const std::vector<atlas::GeodeticPosition> sites{
        {0.0, 0.5, 0.0},
        {31.1605 * kPi / 180.0, 121.5458 * kPi / 180.0, 50.0},
        {-63.2 * kPi / 180.0, -45.7 * kPi / 180.0, 2000.0},
        {0.5 * kPi, 0.0, 0.0}
    };
    constexpr double h = 1.0; /* 1 m central difference step gives ~1e-13 truncation and roundoff error. */
    for (const auto& geo : sites) {
        const Eigen::Vector3d r = atlas::geodetic_to_ecef(geo);
        const auto eval = wgs84_gravity_ecef(r);
        ASSERT_TRUE(eval.has_value());
        EXPECT_LE((eval->gradient_ecef_s2 - eval->gradient_ecef_s2.transpose()).cwiseAbs().maxCoeff(), 1e-20);

        Eigen::Matrix3d fd = Eigen::Matrix3d::Zero();
        for (int j = 0; j < 3; ++j) {
            Eigen::Vector3d dr = Eigen::Vector3d::Zero();
            dr[j] = h;
            const auto gp = wgs84_gravity_ecef(r + dr);
            const auto gm = wgs84_gravity_ecef(r - dr);
            ASSERT_TRUE(gp && gm);
            fd.col(j) = (gp->gravity_ecef_mps2 - gm->gravity_ecef_mps2) / (2.0 * h);
        }
        EXPECT_LE((eval->gradient_ecef_s2 - fd).cwiseAbs().maxCoeff(), 1e-11);
    }
}

/**
 * @brief Verify deep-interior radii and nonfinite coordinates are explicitly rejected.
 */
TEST(InsGravity, RejectsInvalidDomain) {
    EXPECT_FALSE(wgs84_gravity_ecef(Eigen::Vector3d::Zero()).has_value());
    EXPECT_FALSE(wgs84_gravity_ecef(Eigen::Vector3d(1e6, 0.0, 0.0)).has_value());
    EXPECT_FALSE(wgs84_gravity_ecef(
        Eigen::Vector3d(std::numeric_limits<double>::quiet_NaN(), 6.4e6, 0.0)).has_value());
    EXPECT_FALSE(wgs84_somigliana_gravity_mps2(std::numeric_limits<double>::infinity(), 0.0).has_value());
}

}
}
