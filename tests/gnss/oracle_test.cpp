#include "navref/gnss/oracle.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <variant>

namespace navref::gnss {
namespace {

/**
 * @brief Create a synthetic LNAV record with nonzero harmonics and independent clock epoch.
 * @return Broadcast fixture used by the numerical reference and selection tests.
 */
GpsLnavEphemeris lnav() {
    const auto toe = GnssTime::from_week_tow(2400, 345600000000000LL);
    GpsLnavEphemeris e{{Constellation::Gps, 12}, toe.add_ns(-60000000000LL), toe};
    e.gps_week = 2400;
    e.toe_s = 345600;
    e.sqrt_a_sqrt_m = 5153.795;
    e.eccentricity = 0.01;
    e.m0_rad = -0.75;
    e.delta_n_radps = 4e-9;
    e.omega0_rad = 1.1;
    e.omega_dot_radps = -8e-9;
    e.i0_rad = 0.94;
    e.idot_radps = 2e-10;
    e.argument_of_perigee_rad = -1.2;
    e.cuc_rad = 1.2e-6;
    e.cus_rad = -2.3e-6;
    e.crc_m = 225;
    e.crs_m = -32;
    e.cic_rad = -4e-8;
    e.cis_rad = 5e-8;
    e.af0_s = -2.5e-4;
    e.af1_sps = 3e-12;
    e.af2_sps2 = -1e-18;
    e.iode = 42;
    e.iodc = 298;
    e.tgd_s = -7e-9;
    e.sv_accuracy_m = 2.4;
    e.fit_interval_hours = 4;
    e.transmission_time = toe.add_ns(-3600000000000LL);
    e.transmission_time_s = 342000;
    e.source_id = "fixture";
    e.source_line = 3;
    return e;
}

/**
 * @brief Create the matching modern record with deliberately nonzero secular rates.
 * @param family CNAV or CNAV-2 message family.
 * @return Modern orbit fixture with independent TOP.
 */
GpsCnavEphemeris modern(GpsCnavMessage family = GpsCnavMessage::Cnav) {
    const auto l = lnav();
    GpsCnavEphemeris e{l.satellite, family, l.toe, l.toe, l.toe.add_ns(-7200000000000LL)};
    e.prediction_week = 2400;
    e.top_s = 338400;
    e.sqrt_a0_sqrt_m = l.sqrt_a_sqrt_m;
    e.a_dot_mps = 0.02;
    e.eccentricity = l.eccentricity;
    e.m0_rad = l.m0_rad;
    e.delta_n0_radps = l.delta_n_radps;
    e.delta_n0_dot_radps2 = 2.5e-12;
    e.omega0_rad = l.omega0_rad;
    e.omega_dot_radps = l.omega_dot_radps;
    e.i0_rad = l.i0_rad;
    e.idot_radps = l.idot_radps;
    e.argument_of_perigee_rad = l.argument_of_perigee_rad;
    e.cuc_rad = l.cuc_rad;
    e.cus_rad = l.cus_rad;
    e.crc_m = l.crc_m;
    e.crs_m = l.crs_m;
    e.cic_rad = l.cic_rad;
    e.cis_rad = l.cis_rad;
    e.af0_s = l.af0_s;
    e.af1_sps = l.af1_sps;
    e.af2_sps2 = l.af2_sps2;
    e.code_biases.tgd_s = l.tgd_s;
    e.code_biases.isc_l5q5_s = 2e-9;
    e.transmission_time = l.transmission_time;
    e.transmission_time_s = l.transmission_time_s;
    e.source_id = "fixture";
    e.source_line = 13;
    return e;
}

/** @brief Verify equatorial circular-orbit position, velocity and clock against closed form. */
TEST(OracleOrbit, CircularClosedForm) {
    auto e = lnav();
    e.toe = GnssTime::from_week_tow(2400, 0);
    e.toc = e.toe;
    e.toe_s = 0;
    e.sqrt_a_sqrt_m = 5154;
    e.eccentricity = e.m0_rad = e.delta_n_radps = e.omega0_rad = 0;
    e.omega_dot_radps = e.i0_rad = e.idot_radps = e.argument_of_perigee_rad = 0;
    e.cuc_rad = e.cus_rad = e.crc_m = e.crs_m = e.cic_rad = e.cis_rad = 0;
    const double a = 5154.0 * 5154.0;
    const double rate = std::sqrt(3.986005e14 / (a * a * a)) - 7.2921151467e-5;
    for (const std::int64_t dt : {-100LL, 0LL, 100LL}) {
        const auto result = propagate_gps(e, e.toe.add_ns(dt * kNanosecondsPerSecond));
        ASSERT_EQ(result.status, OrbitStatus::Success);
        ASSERT_TRUE(result.state);
        const double angle = rate * dt;
        const Eigen::Vector3d pos(a * std::cos(angle), a * std::sin(angle), 0);
        const Eigen::Vector3d vel(-a * rate * std::sin(angle), a * rate * std::cos(angle), 0);
        EXPECT_LT((result.state->position_ecef_m - pos).norm(), 1e-7);
        EXPECT_LT((result.state->velocity_ecef_mps - vel).norm(), 1e-9);
        EXPECT_DOUBLE_EQ(result.state->relativistic_bias_s, 0);
        EXPECT_DOUBLE_EQ(result.state->relativistic_drift_sps, 0);
        EXPECT_NEAR(result.state->clock_bias_s, e.af0_s + e.af1_sps * dt +
                    e.af2_sps2 * dt * dt, 1e-18);
        EXPECT_NEAR(result.state->clock_drift_sps, e.af1_sps + 2 * e.af2_sps2 * dt, 1e-24);
    }
}

/** @brief Compare both orbit families to high-precision independently evaluated synthetic equations. */
TEST(OracleOrbit, HighPrecisionReference) {
    const auto l = lnav();
    const auto t = l.toe.add_ns(1234500000000LL);
    const auto legacy = propagate_gps(l, t);
    const auto cnav = propagate_gps(modern(), t);
    const auto cnav2 = propagate_gps(modern(GpsCnavMessage::Cnav2), t);
    ASSERT_TRUE(legacy.state);
    ASSERT_TRUE(cnav.state);
    ASSERT_TRUE(cnav2.state);
    EXPECT_LT((legacy.state->position_ecef_m -
        Eigen::Vector3d(9045294.598147595, -13385204.973207986, -20802344.336895853)).norm(), 1e-5);
    EXPECT_LT((legacy.state->velocity_ecef_mps -
        Eigen::Vector3d(1654.6098129200054, 2156.2416516027392, -641.0279258707569)).norm(), 1e-8);
    EXPECT_NEAR(legacy.state->clock_bias_s, -0.00024998365827119055, 1e-17);
    EXPECT_NEAR(legacy.state->clock_drift_sps, 1.7191964905244054e-13, 1e-22);
    EXPECT_NEAR(legacy.state->relativistic_bias_s, 1.2459904539711608e-08, 1e-20);
    EXPECT_LT((cnav.state->position_ecef_m -
        Eigen::Vector3d(9045337.368145915, -13385180.635380102, -20802372.04632128)).norm(), 1e-5);
    EXPECT_LT((cnav.state->velocity_ecef_mps -
        Eigen::Vector3d(1654.6739362365286, 2156.2944721421472, -641.0518223537588)).norm(), 1e-8);
    EXPECT_NEAR(cnav.state->clock_bias_s, -0.00024998383815056475, 1e-17);
    EXPECT_NEAR(cnav.state->clock_drift_sps, 1.719796866303502e-13, 1e-22);
    EXPECT_NEAR(cnav.state->relativistic_drift_sps, -2.8255513133696497e-12, 1e-22);
    EXPECT_EQ(cnav.state->time, t);
    EXPECT_EQ(cnav.state->satellite, l.satellite);
    EXPECT_TRUE(cnav.state->position_ecef_m.isApprox(cnav2.state->position_ecef_m, 1e-15));
    EXPECT_DOUBLE_EQ(cnav.state->clock_bias_s, cnav2.state->clock_bias_s);
}

/** @brief Check analytic ECEF velocity and clock drift against local time central differences. */
TEST(OracleOrbit, AnalyticRates) {
    for (const GpsBroadcastEphemeris record :
         {GpsBroadcastEphemeris{lnav()}, GpsBroadcastEphemeris{modern()}}) {
        const auto toe = std::visit([](const auto& e) { return e.toe; }, record);
        for (const auto seconds : {-5100LL, -1500LL, 0LL, 2500LL, 5100LL}) {
            const auto t = toe.add_ns(seconds * kNanosecondsPerSecond);
            const auto center = propagate_gps(record, t);
            const auto plus = propagate_gps(record, t.add_ns(100000000));
            const auto minus = propagate_gps(record, t.add_ns(-100000000));
            ASSERT_TRUE(center.state && plus.state && minus.state);
            const Eigen::Vector3d numerical =
                (plus.state->position_ecef_m - minus.state->position_ecef_m) / 0.2;
            EXPECT_LT((center.state->velocity_ecef_mps - numerical).norm(), 2e-5);
            EXPECT_NEAR(center.state->clock_drift_sps,
                (plus.state->clock_bias_s - minus.state->clock_bias_s) / 0.2, 1e-18);
        }
    }
}

/** @brief Verify no group-delay correction is applied by pure orbit and clock propagation. */
TEST(OracleOrbit, CommonClockExcludesCodeBias) {
    auto a = modern();
    auto b = a;
    b.code_biases.tgd_s = 1e-7;
    b.code_biases.isc_l5q5_s = -1e-7;
    const auto x = propagate_gps(a, a.toe);
    const auto y = propagate_gps(b, b.toe);
    ASSERT_TRUE(x.state && y.state);
    EXPECT_DOUBLE_EQ(x.state->clock_bias_s, y.state->clock_bias_s);
    EXPECT_DOUBLE_EQ(x.state->clock_drift_sps, y.state->clock_drift_sps);
}

/** @brief Verify full-week stale data, inconsistent epochs and invalid numeric input fail explicitly. */
TEST(OracleOrbit, InvalidAndStaleRecords) {
    auto l = lnav();
    EXPECT_EQ(propagate_gps(l, l.toe.add_ns(kNanosecondsPerGpsWeek)).status,
              OrbitStatus::TimeOutsideDomain);
    EXPECT_EQ(propagate_gps(l, l.toe.add_ns(kNanosecondsPerGpsWeek / 2)).status,
              OrbitStatus::TimeOutsideDomain);
    l.eccentricity = 1;
    EXPECT_EQ(propagate_gps(l, l.toe).status, OrbitStatus::InvalidEphemeris);
    l = lnav();
    l.toe_s = 0;
    EXPECT_EQ(propagate_gps(l, l.toe).status, OrbitStatus::InvalidEphemeris);
    l = lnav();
    l.af0_s = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(propagate_gps(l, l.toe).state);
    auto c = modern();
    c.toc = c.toc.add_ns(1);
    EXPECT_EQ(propagate_gps(c, c.toe).status, OrbitStatus::InvalidEphemeris);
    c = modern();
    c.a_dot_mps = -1e8;
    EXPECT_FALSE(propagate_gps(c, c.toe.add_ns(kNanosecondsPerSecond)).state);
}

/** @brief Verify signal-specific health, IOD consistency and CNV2 selection restrictions. */
TEST(OracleSelection, SignalHealthAndFamily) {
    const auto l = lnav();
    auto c = modern();
    c.sv_health = 1;
    const Oracle store({l}, {c, modern(GpsCnavMessage::Cnav2)});
    const auto l1 = store.select(l.satellite, SignalId::GpsL1Ca, l.toe, l.toe);
    ASSERT_TRUE(l1);
    EXPECT_TRUE(std::holds_alternative<GpsCnavEphemeris>(*l1));
    EXPECT_FALSE(store.select(l.satellite, SignalId::GpsL5Q, l.toe, l.toe));
    EXPECT_TRUE(store.select(l.satellite, SignalId::GpsL2Cl, l.toe, l.toe));
    c.sv_health = 4;
    const Oracle other({l}, {c});
    const auto legacy = other.select(l.satellite, SignalId::GpsL1Ca, l.toe, l.toe);
    ASSERT_TRUE(legacy);
    EXPECT_TRUE(std::holds_alternative<GpsLnavEphemeris>(*legacy));
    EXPECT_TRUE(other.select(l.satellite, SignalId::GpsL5I, l.toe, l.toe));
    c.flags = 4;
    const Oracle alerted({}, {c});
    EXPECT_FALSE(alerted.select(l.satellite, SignalId::GpsL5I, l.toe, l.toe));
    auto inconsistent = l;
    inconsistent.iodc = 43;
    const Oracle mismatched({inconsistent}, {});
    EXPECT_FALSE(mismatched.select(l.satellite, SignalId::GpsL1Ca, l.toe, l.toe));
    EXPECT_FALSE(other.select(l.satellite, SignalId::GalileoE1C, l.toe, l.toe));
}

/** @brief Verify availability cutoff, explicit offline relaxation, age caps and fit interval. */
TEST(OracleSelection, AvailabilityAndAge) {
    auto l = lnav();
    const auto t = l.toe;
    l.transmission_time = t.add_ns(1000000000LL);
    const Oracle future({l}, {});
    EXPECT_FALSE(future.select(l.satellite, SignalId::GpsL1Ca, t, t));
    EXPECT_TRUE(future.select(l.satellite, SignalId::GpsL1Ca, t, *l.transmission_time));
    EphemerisSelectionPolicy policy;
    policy.availability = EphemerisAvailability::Offline;
    EXPECT_TRUE(future.select(l.satellite, SignalId::GpsL1Ca, t, t, policy));
    l.transmission_time.reset();
    l.fit_interval_hours = 1;
    const Oracle missing({l}, {modern()});
    EXPECT_FALSE(missing.select(l.satellite, SignalId::GpsL1Ca,
        t.add_ns(1801000000000LL), t.add_ns(-7200000000000LL)));
    const Oracle fit({l}, {});
    EXPECT_TRUE(fit.select(l.satellite, SignalId::GpsL1Ca,
        t.add_ns(1800000000000LL), t, policy));
    EXPECT_FALSE(fit.select(l.satellite, SignalId::GpsL1Ca,
        t.add_ns(1801000000000LL), t, policy));
    EXPECT_FALSE(missing.select(l.satellite, SignalId::GpsL5I,
        t.add_ns(5401000000000LL), t, policy));
    policy.max_clock_age_s = 10;
    EXPECT_FALSE(fit.select(l.satellite, SignalId::GpsL1Ca, t, t, policy));
    policy.modern_max_age_s = std::numeric_limits<double>::infinity();
    EXPECT_THROW(static_cast<void>(fit.select(l.satellite, SignalId::GpsL1Ca, t, t, policy)),
                 std::invalid_argument);
}

/** @brief Verify deterministic ranking and ownership of the selected record copy. */
TEST(OracleSelection, RankingAndOwnership) {
    auto a = lnav();
    auto b = a;
    b.source_line = 4;
    const auto t = a.toe;
    const Oracle store({b, a}, {});
    auto selected = store.select(a.satellite, SignalId::GpsL1Ca, t, t);
    ASSERT_TRUE(selected);
    EXPECT_EQ(std::get<GpsLnavEphemeris>(*selected).source_line, 3u);
    std::get<GpsLnavEphemeris>(*selected).source_line = 999;
    selected = store.select(a.satellite, SignalId::GpsL1Ca, t, t);
    ASSERT_TRUE(selected);
    EXPECT_EQ(std::get<GpsLnavEphemeris>(*selected).source_line, 3u);
    EXPECT_FALSE(store.select({Constellation::Gps, 11}, SignalId::GpsL1Ca, t, t));
}

}
}
