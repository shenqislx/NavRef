#include "navref/gnss/klobuchar.hpp"

#include "navref/math/physical_constants.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace navref::gnss {
namespace {

/** @brief Standard GPS Klobuchar coefficients used by the independent fixtures. */
KlobucharCoefficients fixture_coefficients() {
    return {{1.118e-8, 2.235e-8, -5.960e-8, -1.192e-7},
            {1.024e5, 1.6384e5, -6.5536e4, -5.2429e5}};
}

}

/** @brief Match an independent IS-GPS-200 evaluation at Shanghai look angles. */
TEST(Klobuchar, MatchesIndependentShanghaiDaytimeDelays) {
    const atlas::GeodeticPosition receiver{31.16 * kPi / 180.0, 121.55 * kPi / 180.0, 12.0};
    const auto time = GnssTime::from_week_tow(2449, 459200LL * kNanosecondsPerSecond);
    const auto coefficients = fixture_coefficients();
    const auto mid = klobuchar_delay_l1_m(receiver, 45.0 * kPi / 180.0, 30.0 * kPi / 180.0,
                                          time, coefficients);
    const auto high = klobuchar_delay_l1_m(receiver, 180.0 * kPi / 180.0, 60.0 * kPi / 180.0,
                                           time, coefficients);
    const auto low = klobuchar_delay_l1_m(receiver, 0.0, 10.0 * kPi / 180.0, time, coefficients);
    ASSERT_TRUE(mid && high && low);
    EXPECT_NEAR(*mid, 9.00126363192529, 1e-9);
    EXPECT_NEAR(*high, 5.739908921310038, 1e-9);
    EXPECT_NEAR(*low, 13.890377392665826, 1e-9);
    EXPECT_GT(*low, *mid);
    EXPECT_GT(*mid, *high);
}

/** @brief Night-time zenith delay collapses to the mapped 5 ns floor. */
TEST(Klobuchar, NightZenithUsesFiveNanosecondFloor) {
    const atlas::GeodeticPosition receiver{0.0, 0.0, 0.0};
    const auto time = GnssTime::from_week_tow(2449, 0);
    const auto delay = klobuchar_delay_l1_m(receiver, 0.5 * kPi, 0.5 * kPi, time,
                                            fixture_coefficients());
    ASSERT_TRUE(delay);
    EXPECT_NEAR(*delay, 1.49960984170928, 1e-9);
}

/** @brief Parse GPSA/GPSB records and ignore unrelated ionosphere systems. */
TEST(Klobuchar, ParsesRinexGpsIonosphereHeader) {
    const std::vector<std::string> header{
        "GPSA   1.1180D-08  2.2350D-08 -5.9600D-08 -1.1920D-07       IONOSPHERIC CORR    ",
        "GPSB   1.0240D+05  1.6384D+05 -6.5536D+04 -5.2429D+05       IONOSPHERIC CORR    ",
        "GAL    1.0000D+02  0.0000D+00  0.0000D+00  0.0000D+00       IONOSPHERIC CORR    ",
        "                                                            END OF HEADER       "};
    const auto parsed = parse_rinex_gps_klobuchar(header);
    ASSERT_TRUE(parsed);
    EXPECT_NEAR(parsed->alpha_s[0], 1.118e-8, 1e-20);
    EXPECT_NEAR(parsed->beta_s[3], -5.2429e5, 1e-6);
    EXPECT_FALSE(parse_rinex_gps_klobuchar({"                                                            END OF HEADER       "}));
}

/** @brief Reject non-finite coefficients and non-positive elevation. */
TEST(Klobuchar, RejectsInvalidInputs) {
    auto coefficients = fixture_coefficients();
    coefficients.alpha_s[0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(valid_klobuchar_coefficients(coefficients));
    const atlas::GeodeticPosition receiver{0.0, 0.0, 0.0};
    EXPECT_FALSE(klobuchar_delay_l1_m(receiver, 0.0, 0.0, GnssTime::from_gpst_ns(0),
                                      fixture_coefficients()));
}

}
