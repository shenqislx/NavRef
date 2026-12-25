#include "navref/gnss/oracle.hpp"
#include "navref/gnss/signal_bias_store.hpp"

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

/** @brief Select LNAV before CNAV regardless of their relative TOE/TOC ages. */
TEST(OracleSelection, LegacyPriorityAndOptInFallback) {
    const auto l = lnav();
    const auto c = modern();
    const auto t = l.toe;
    const Oracle both({l}, {c, modern(GpsCnavMessage::Cnav2)});
    EphemerisSelectionPolicy policy;
    policy.allow_cnav_fallback = true;
    const auto preferred = both.select(l.satellite, t, t, policy);
    ASSERT_TRUE(preferred);
    EXPECT_TRUE(std::holds_alternative<GpsLnavEphemeris>(*preferred));
    const Oracle modern_only({}, {c});
    EXPECT_FALSE(modern_only.select(l.satellite, t, t));
    const auto fallback = modern_only.select(l.satellite, t, t, policy);
    ASSERT_TRUE(fallback);
    EXPECT_TRUE(std::holds_alternative<GpsCnavEphemeris>(*fallback));
    auto stale = l;
    stale.fit_interval_hours = 1;
    const Oracle expired({stale}, {c});
    const auto later = t.add_ns(1801000000000LL);
    const auto replacement = expired.select(l.satellite, later, later, policy);
    ASSERT_TRUE(replacement);
    EXPECT_TRUE(std::holds_alternative<GpsCnavEphemeris>(*replacement));
    EXPECT_FALSE(expired.select(l.satellite, later, later));
}

/** @brief Reject bad legacy IOD/health and unsafe common-orbit fallback candidates. */
TEST(OracleSelection, HealthAndFamily) {
    auto l = lnav();
    auto c = modern();
    const auto t = l.toe;
    EphemerisSelectionPolicy policy;
    policy.allow_cnav_fallback = true;
    l.iodc = 43;
    EXPECT_FALSE(Oracle({l}, {}).select(l.satellite, t, t));
    l = lnav();
    l.sv_health = 1;
    EXPECT_FALSE(Oracle({l}, {}).select(l.satellite, t, t));
    for (const std::uint8_t health : {1, 2, 4}) {
        c.sv_health = health;
        EXPECT_FALSE(Oracle({}, {c}).select(l.satellite, t, t, policy));
    }
    c.sv_health = 0;
    c.flags = 4;
    EXPECT_FALSE(Oracle({}, {c}).select(l.satellite, t, t, policy));
    EXPECT_FALSE(Oracle({}, {modern(GpsCnavMessage::Cnav2)}).select(l.satellite, t, t, policy));
    EXPECT_FALSE(Oracle({lnav()}, {}).select({Constellation::Galileo, 12}, t, t));
}

/** @brief Use one selected common orbit with independent per-code L5 bias metadata. */
TEST(SignalBias, CommonOrbitAndIndependentL5Bias) {
    const auto l = lnav();
    auto c = modern();
    c.code_biases.tgd_s = -5e-9;
    c.code_biases.isc_l1ca_s = 5e-9;
    c.code_biases.isc_l5i5_s = -3e-9;
    c.code_biases.isc_l5q5_s = 2e-9;
    const auto t = l.toe;
    const Oracle oracle({l}, {c});
    const SignalBiasStore store({c});
    const auto orbit = oracle.select(l.satellite, t, t);
    ASSERT_TRUE(orbit);
    ASSERT_TRUE(std::holds_alternative<GpsLnavEphemeris>(*orbit));
    EXPECT_EQ(store.l5_health(l.satellite, t, t), SignalHealth::Healthy);
    const auto i = store.select_l5(l.satellite, SignalId::GpsL5I, t, t);
    const auto q = store.select_l5(l.satellite, SignalId::GpsL5Q, t, t);
    ASSERT_TRUE(i && q);
    const auto l1 = gps_code_bias(*orbit, SignalId::GpsL1Ca);
    const auto l5i = gps_code_bias(*orbit, SignalId::GpsL5I, i);
    const auto l5q = gps_code_bias(*orbit, SignalId::GpsL5Q, q);
    ASSERT_TRUE(l1 && l5i && l5q);
    EXPECT_EQ(l1->convention, CodeBiasConvention::L1TgdOnly);
    EXPECT_FALSE(l1->l5);
    EXPECT_NEAR(l1->predicted_range_bias_m, -7e-9 * kSpeedOfLightMps, 1e-12);
    EXPECT_EQ(l5i->convention, CodeBiasConvention::L5TgdAndIsc);
    EXPECT_NEAR(l5i->predicted_range_bias_m, -4e-9 * kSpeedOfLightMps, 1e-12);
    EXPECT_NEAR(l5q->predicted_range_bias_m, -9e-9 * kSpeedOfLightMps, 1e-12);
    ASSERT_TRUE(l5q->modern_minus_orbit_tgd_s);
    EXPECT_NEAR(*l5q->modern_minus_orbit_tgd_s, 2e-9, 1e-23);
    ASSERT_TRUE(l5q->l5);
    EXPECT_EQ(l5q->l5->source_line, c.source_line);
    EXPECT_FALSE(gps_code_bias(*orbit, SignalId::GpsL5I, q));
    EXPECT_FALSE(gps_code_bias(*orbit, SignalId::GpsL5Q));
    EXPECT_FALSE(gps_code_bias(*orbit, SignalId::GpsL2Cl, q));
    EXPECT_FALSE(store.select_l5(l.satellite, SignalId::GpsL1Ca, t, t));
    auto other = *q;
    other.satellite.number = 11;
    EXPECT_FALSE(gps_code_bias(*orbit, SignalId::GpsL5Q, other));
    auto updated = c;
    updated.code_biases.isc_l5q5_s = 4e-9;
    const SignalBiasStore newer_store({updated});
    const auto new_q = newer_store.select_l5(l.satellite, SignalId::GpsL5Q, t, t);
    const auto new_bias = gps_code_bias(*orbit, SignalId::GpsL5Q, new_q);
    ASSERT_TRUE(new_bias);
    EXPECT_NEAR(new_bias->predicted_range_bias_m, -11e-9 * kSpeedOfLightMps, 1e-12);
    const auto unchanged = oracle.select(l.satellite, t, t);
    ASSERT_TRUE(unchanged);
    EXPECT_EQ(std::get<GpsLnavEphemeris>(*unchanged).iode, l.iode);
}

/** @brief Separate slowly changing ISC availability from recent signal-health reports. */
TEST(SignalBias, IndependentAgeAndAvailability) {
    auto old = modern();
    const auto t = old.toe;
    old.transmission_time = t.add_ns(-36000000000000LL);
    const SignalBiasStore store({old});
    EXPECT_TRUE(store.select_l5(old.satellite, SignalId::GpsL5Q, t, t));
    EXPECT_EQ(store.l5_health(old.satellite, t, t), SignalHealth::Unknown);
    SignalBiasPolicy policy;
    policy.l5_bias_max_age_s = 3600;
    EXPECT_FALSE(store.select_l5(old.satellite, SignalId::GpsL5Q, t, t, policy));
    auto future = modern();
    future.transmission_time = t.add_ns(1000000000LL);
    const SignalBiasStore future_store({future});
    EXPECT_FALSE(future_store.select_l5(future.satellite, SignalId::GpsL5Q, t, t));
    EXPECT_EQ(future_store.l5_health(future.satellite, t, t), SignalHealth::Unknown);
    future.transmission_time.reset();
    const SignalBiasStore missing({future});
    EXPECT_FALSE(missing.select_l5(future.satellite, SignalId::GpsL5Q, t, t));
    policy.availability = EphemerisAvailability::Offline;
    EXPECT_TRUE(missing.select_l5(future.satellite, SignalId::GpsL5Q, t, t, policy));
    policy.l5_health_max_age_s = 0;
    EXPECT_THROW(static_cast<void>(missing.l5_health(future.satellite, t, t, policy)),
                 std::invalid_argument);
}

/** @brief Never replace a newer unhealthy CNAV health report with older healthy data. */
TEST(SignalBias, LatestHealthAndCnav2Limit) {
    const auto c = modern();
    const auto t = c.toe;
    auto unhealthy = c;
    unhealthy.transmission_time = t.add_ns(-1000000000LL);
    unhealthy.sv_health = 1;
    const SignalBiasStore store({c, unhealthy});
    SignalBiasPolicy strict;
    strict.bypass_gps_l5_health = false;
    EXPECT_EQ(store.l5_health(c.satellite, t, t), SignalHealth::Healthy);
    EXPECT_EQ(store.l5_health(c.satellite, t, t, strict), SignalHealth::Unhealthy);
    EXPECT_TRUE(store.select_l5(c.satellite, SignalId::GpsL5Q, t, t));
    unhealthy.transmission_time = c.transmission_time;
    EXPECT_EQ(SignalBiasStore({unhealthy, c}).l5_health(c.satellite, t, t, strict),
              SignalHealth::Unhealthy);
    unhealthy.sv_health = 0;
    unhealthy.flags = 4;
    EXPECT_EQ(SignalBiasStore({c, unhealthy}).l5_health(c.satellite, t, t),
              SignalHealth::Unhealthy);
    auto cnav2 = modern(GpsCnavMessage::Cnav2);
    cnav2.code_biases.isc_l5q5_s = 0;
    const SignalBiasStore only_cnav2({cnav2});
    EXPECT_EQ(only_cnav2.l5_health(c.satellite, t, t), SignalHealth::Unknown);
    const auto zero = only_cnav2.select_l5(c.satellite, SignalId::GpsL5Q, t, t);
    ASSERT_TRUE(zero);
    EXPECT_DOUBLE_EQ(zero->isc_s, 0);
    EXPECT_FALSE(only_cnav2.select_l5(c.satellite, SignalId::GpsL5I, t, t));
    EXPECT_EQ(SignalBiasStore({c, cnav2}).l5_health(c.satellite, t, t),
              SignalHealth::Healthy);
    auto only_unhealthy = c;
    only_unhealthy.sv_health = 1;
    const SignalBiasStore unhealthy_only({only_unhealthy});
    EXPECT_EQ(unhealthy_only.l5_health(c.satellite, t, t), SignalHealth::Healthy);
    EXPECT_EQ(unhealthy_only.l5_health(c.satellite, t, t, strict), SignalHealth::Unhealthy);
    EXPECT_TRUE(unhealthy_only.select_l5(c.satellite, SignalId::GpsL5Q, t, t));
    only_unhealthy.flags = 4;
    EXPECT_EQ(SignalBiasStore({only_unhealthy}).l5_health(c.satellite, t, t),
              SignalHealth::Unhealthy);
}

/** @brief Preserve valid zeros and reject invalid/missing TGD or ISC without changing orbit health. */
TEST(SignalBias, MissingBiasAndFallbackTgd) {
    auto c = modern();
    const auto t = c.toe;
    c.code_biases.isc_l5q5_s.reset();
    const SignalBiasStore missing({c});
    EXPECT_EQ(missing.l5_health(c.satellite, t, t), SignalHealth::Healthy);
    EXPECT_FALSE(missing.select_l5(c.satellite, SignalId::GpsL5Q, t, t));
    c.code_biases.isc_l5q5_s = 0;
    c.code_biases.tgd_s.reset();
    const SignalBiasStore store({c});
    const auto q = store.select_l5(c.satellite, SignalId::GpsL5Q, t, t);
    ASSERT_TRUE(q);
    const auto l = lnav();
    const auto bias = gps_code_bias(l, SignalId::GpsL5Q, q);
    ASSERT_TRUE(bias);
    EXPECT_FALSE(bias->modern_minus_orbit_tgd_s);
    EXPECT_FALSE(gps_code_bias(c, SignalId::GpsL5Q, q));
    c.code_biases.tgd_s = 0;
    const auto fallback = gps_code_bias(c, SignalId::GpsL5Q, q);
    ASSERT_TRUE(fallback);
    EXPECT_DOUBLE_EQ(fallback->predicted_range_bias_m, 0);
    auto invalid = *q;
    invalid.isc_s = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(gps_code_bias(l, SignalId::GpsL5Q, invalid));
}

/** @brief Verify availability cutoff, explicit offline relaxation, age caps and fit interval. */
TEST(OracleSelection, AvailabilityAndAge) {
    auto l = lnav();
    const auto t = l.toe;
    l.transmission_time = t.add_ns(1000000000LL);
    const Oracle future({l}, {});
    EXPECT_FALSE(future.select(l.satellite, t, t));
    EXPECT_TRUE(future.select(l.satellite, t, *l.transmission_time));
    EphemerisSelectionPolicy policy;
    policy.availability = EphemerisAvailability::Offline;
    EXPECT_TRUE(future.select(l.satellite, t, t, policy));
    l.transmission_time.reset();
    l.fit_interval_hours = 1;
    const Oracle missing({l}, {modern()});
    EXPECT_FALSE(missing.select(l.satellite,
        t.add_ns(1801000000000LL), t.add_ns(-7200000000000LL)));
    const Oracle fit({l}, {});
    EXPECT_TRUE(fit.select(l.satellite,
        t.add_ns(1800000000000LL), t, policy));
    EXPECT_FALSE(fit.select(l.satellite,
        t.add_ns(1801000000000LL), t, policy));
    policy.allow_cnav_fallback = true;
    EXPECT_TRUE(missing.select(l.satellite,
        t.add_ns(5400000000000LL), t, policy));
    EXPECT_FALSE(missing.select(l.satellite,
        t.add_ns(5401000000000LL), t, policy));
    policy.max_clock_age_s = 10;
    EXPECT_FALSE(fit.select(l.satellite, t, t, policy));
    policy.modern_max_age_s = std::numeric_limits<double>::infinity();
    EXPECT_THROW(static_cast<void>(fit.select(l.satellite, t, t, policy)),
                 std::invalid_argument);
}

/** @brief Verify deterministic ranking and ownership of the selected record copy. */
TEST(OracleSelection, RankingAndOwnership) {
    auto a = lnav();
    auto b = a;
    b.source_line = 4;
    const auto t = a.toe;
    const Oracle store({b, a}, {});
    auto selected = store.select(a.satellite, t, t);
    ASSERT_TRUE(selected);
    EXPECT_EQ(std::get<GpsLnavEphemeris>(*selected).source_line, 3u);
    std::get<GpsLnavEphemeris>(*selected).source_line = 999;
    selected = store.select(a.satellite, t, t);
    ASSERT_TRUE(selected);
    EXPECT_EQ(std::get<GpsLnavEphemeris>(*selected).source_line, 3u);
    EXPECT_FALSE(store.select({Constellation::Gps, 11}, t, t));
}

/**
 * @brief Verify Galileo propagation uses Galileo gravitational/relativity constants and exact analytic rates.
 */
TEST(OracleOrbit, GalileoPropagationAndConstants) {
    const auto t0 = GnssTime::from_week_tow(2449, 172800000000000LL);
    GalileoEphemeris e{{Constellation::Galileo, 2}, t0, t0, 2449, 172800.0,
        8.9e-5, 2.5e-12, 0.0, 34, 31.4, 3.4e-9, -1.26, 1.5e-6, 5.5e-4, 6.1e-6,
        5440.615, -9.3e-9, 2.35, -2.6e-8, 0.96, 209.3, 0.71, -5.7e-9, 1.5e-10,
        517, 3.12, 0, -3.0e-9, -4.2e-9, 172800.0, t0, "gal", 1};

    const auto t = t0.add_ns(1200000000000LL);
    const auto r = propagate_gps(e, t);
    ASSERT_EQ(r.status, OrbitStatus::Success);
    ASSERT_TRUE(r.state);
    EXPECT_LT((r.state->position_ecef_m -
        Eigen::Vector3d(-11377944.000847090, 25617180.837181453, -9489990.875686632)).norm(), 1e-5);
    EXPECT_LT((r.state->velocity_ecef_mps -
        Eigen::Vector3d(-542.645008942, 782.200281597, 2767.572937129)).norm(), 1e-7);
    EXPECT_NEAR(r.state->clock_bias_s, 8.9004191792341900e-05, 1e-17);
    EXPECT_NEAR(r.state->relativistic_bias_s, 1.1917923419039710e-09, 1e-20);
    EXPECT_NEAR(r.state->clock_drift_sps, 2.4269482596889992e-12, 1e-21);
    const auto rp = propagate_gps(e, t.add_ns(50000000LL));
    const auto rm = propagate_gps(e, t.add_ns(-50000000LL));
    ASSERT_TRUE(rp.state && rm.state);
    const Eigen::Vector3d fd_vel = (rp.state->position_ecef_m - rm.state->position_ecef_m) / 0.1;
    const double fd_clk = (rp.state->clock_bias_s - rm.state->clock_bias_s) / 0.1;
    EXPECT_LT((r.state->velocity_ecef_mps - fd_vel).norm(), 1e-6);
    EXPECT_NEAR(r.state->clock_drift_sps, fd_clk, 1e-13);

    /* Confirm Galileo mu produces a measurably distinct mean motion from GPS mu. */
    GpsLnavEphemeris gps_equiv{{Constellation::Gps, 2}, t0, t0, 2449, 172800.0,
        8.9e-5, 2.5e-12, 0.0, 34, 31.4, 3.4e-9, -1.26, 1.5e-6, 5.5e-4, 6.1e-6,
        5440.615, -9.3e-9, 2.35, -2.6e-8, 0.96, 209.3, 0.71, -5.7e-9, 1.5e-10,
        0, 0, 2.4, 0, 0.0, 34, 172800.0, t0, 4.0, "gps", 1};
    const auto rg = propagate_gps(gps_equiv, t);
    ASSERT_TRUE(rg.state);
    EXPECT_GT((r.state->position_ecef_m - rg.state->position_ecef_m).norm(), 0.2);
}

/**
 * @brief Verify Galileo I/NAV vs F/NAV compatibility, real-world health isolation, NAPA, BGD bounds and 4-hour age window.
 */
TEST(OracleSelection, GalileoInavFnavSignalCompatibility) {
    const auto t0 = GnssTime::from_week_tow(2449, 172800000000000LL);
    GalileoEphemeris inav{{Constellation::Galileo, 7}, t0, t0, 2449, 172800.0,
        0.0, 0.0, 0.0, 1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5440.6,
        0.0, 0.0, 0.0, 0.96, 0.0, 0.0, 0.0, 0.0,
        517, 3.12, 0, -3.0e-9, -4.0e-9, 172800.0, t0, "gal", 10};

    auto fnav = inav;
    fnav.data_sources = 258;
    fnav.bgd_e5b_e1_s.reset();
    fnav.source_line = 20;

    const Oracle store({}, {}, {fnav, inav});
    const auto e1 = store.select_for_signal(inav.satellite, SignalId::GalileoE1C, t0, t0);
    const auto e5a = store.select_for_signal(inav.satellite, SignalId::GalileoE5aQ, t0, t0);
    const auto e5b = store.select_for_signal(inav.satellite, SignalId::GalileoE5bI, t0, t0);
    ASSERT_TRUE(e1 && e5a && e5b);
    EXPECT_EQ(std::get<GalileoEphemeris>(*e1).source_line, 10u);
    EXPECT_EQ(std::get<GalileoEphemeris>(*e5a).source_line, 20u);
    EXPECT_EQ(std::get<GalileoEphemeris>(*e5b).source_line, 10u);

    const auto b_e1 = galileo_code_bias_m(std::get<GalileoEphemeris>(*e1), SignalId::GalileoE1C);
    const auto b_e5a = galileo_code_bias_m(std::get<GalileoEphemeris>(*e5a), SignalId::GalileoE5aQ);
    const auto b_e5b = galileo_code_bias_m(std::get<GalileoEphemeris>(*e5b), SignalId::GalileoE5bI);
    ASSERT_TRUE(b_e1 && b_e5a && b_e5b);
    EXPECT_NEAR(*b_e1, -4.0e-9 * kSpeedOfLightMps, 1e-12);
    const double gamma_e5a = std::pow(1575.42 / 1176.45, 2);
    const double gamma_e5b = std::pow(1575.42 / 1207.14, 2);
    EXPECT_NEAR(*b_e5a, -3.0e-9 * gamma_e5a * kSpeedOfLightMps, 1e-9);
    EXPECT_NEAR(*b_e5b, -4.0e-9 * gamma_e5b * kSpeedOfLightMps, 1e-9);

    /* Real BRDM outage pattern (e.g. E09/E14/E18): I/NAV has sv_health=130 (E1B+E5b bad)
     * while F/NAV has sv_health=16 (E5a bad, E1B bits zero because F/NAV lacks E1B health).
     * E1C must NOT fall back to F/NAV. */
    auto unhealthy_inav = inav;
    unhealthy_inav.sv_health = 130;
    auto unhealthy_fnav = fnav;
    unhealthy_fnav.sv_health = 16;
    const Oracle outage_store({}, {}, {unhealthy_inav, unhealthy_fnav});
    EXPECT_FALSE(outage_store.select_for_signal(inav.satellite, SignalId::GalileoE1C, t0, t0));
    EXPECT_FALSE(outage_store.select_for_signal(inav.satellite, SignalId::GalileoE5aQ, t0, t0));
    EXPECT_FALSE(outage_store.select_for_signal(inav.satellite, SignalId::GalileoE5bI, t0, t0));

    /* Even a healthy F/NAV record alone does not establish E1B/E1C health. */
    const Oracle fnav_only({}, {}, {fnav});
    EXPECT_FALSE(fnav_only.select_for_signal(inav.satellite, SignalId::GalileoE1C, t0, t0));
    EXPECT_TRUE(fnav_only.select_for_signal(inav.satellite, SignalId::GalileoE5aQ, t0, t0));

    /* Contradictory data_sources (both bits 8 and 9 set) and NAPA SISA must be rejected. */
    auto ambiguous_ds = inav;
    ambiguous_ds.data_sources = 768;
    EXPECT_FALSE(Oracle({}, {}, {ambiguous_ds}).select_for_signal(inav.satellite, SignalId::GalileoE1C, t0, t0));
    EXPECT_FALSE(galileo_code_bias_m(ambiguous_ds, SignalId::GalileoE1C));

    auto napa = inav;
    napa.sisa_m.reset();
    EXPECT_FALSE(Oracle({}, {}, {napa}).select_for_signal(inav.satellite, SignalId::GalileoE1C, t0, t0));

    /* Out-of-range BGD is rejected by galileo_code_bias_m. */
    auto bad_bgd = inav;
    bad_bgd.bgd_e5b_e1_s = 1.0e-5;
    EXPECT_FALSE(galileo_code_bias_m(bad_bgd, SignalId::GalileoE1C));

    /* Galileo 4-hour default orbit and clock age window (10800 s accepted, 14401 s rejected). */
    const auto t_3h = t0.add_ns(10800LL * kNanosecondsPerSecond);
    const auto t_over_4h = t0.add_ns(14401LL * kNanosecondsPerSecond);
    EXPECT_TRUE(store.select_for_signal(inav.satellite, SignalId::GalileoE1C, t_3h, t_3h));
    EXPECT_FALSE(store.select_for_signal(inav.satellite, SignalId::GalileoE1C, t_over_4h, t_over_4h));

    /* GPS record must reject non-GPS signal queries. */
    const auto gps = lnav();
    const Oracle gps_store({gps}, {});
    EXPECT_FALSE(gps_store.select_for_signal(gps.satellite, SignalId::GalileoE1C, gps.toe, gps.toe));
    EXPECT_FALSE(gps_store.select_for_signal(gps.satellite, SignalId::Unknown, gps.toe, gps.toe));
}

/**
 * @brief Verify BeiDou GEO (C01) and IGSO/MEO (C06) propagation against independent CGCS2000 reference values and analytic rates.
 */
TEST(OracleOrbit, BeidouGeoAndMeoPropagation) {
    /* 2026-12-15 00:00:00 BDT = BDT week 1093, TOW 172800 s = GPS week 2449, TOW 172814 s. */
    const auto t0_gpst = GnssTime::from_week_tow(2449, 172814000000000LL);
    const BeidouEphemeris c01{
        {Constellation::Beidou, 1}, t0_gpst, t0_gpst, 1093, 172800.0,
        -8.812639862299e-07, 5.240252676231e-14, 0.0, 1,
        -352.0, 4.037311027353e-09, -1.846755511294e-01,
        -1.171231269836e-05, 4.941619699821e-04, -2.289190888405e-06, 6.493509794235e+03,
        2.468004822731e-08, -3.011584257647e+00, 2.002343535423e-08, 8.323485998030e-02,
        71.609375, -6.092967034476e-01, -2.905478167685e-09, -3.575148919303e-10,
        2.0, 0, 4.5e-9, 4.5e-9, 1, 172800.0, t0_gpst, "bds", 1};

    const BeidouEphemeris c06{
        {Constellation::Beidou, 6}, t0_gpst, t0_gpst, 1093, 172800.0,
        3.233751049265e-04, 1.790567694115e-12, 0.0, 1,
        25.40625, 1.075401937664e-09, -1.185227140622e+00,
        5.713663995266e-07, 2.902780775912e-03, -1.219101250172e-06, 6.493068340302e+03,
        -8.661299943924e-08, -8.001828933437e-01, -5.820766091347e-08, 1.028753475529e+00,
        293.078125, -2.191778476074e+00, -2.311882013451e-09, 1.421487782100e-10,
        2.0, 0, 2.3e-9, 2.3e-9, 1, 172800.0, t0_gpst, "bds", 2};

    const auto t = t0_gpst.add_ns(1200000000000LL);
    const auto r_geo = propagate_gps(c01, t);
    const auto r_igso = propagate_gps(c06, t);
    ASSERT_EQ(r_geo.status, OrbitStatus::Success);
    ASSERT_EQ(r_igso.status, OrbitStatus::Success);
    ASSERT_TRUE(r_geo.state && r_igso.state);

    EXPECT_LT((r_geo.state->position_ecef_m -
        Eigen::Vector3d(-32266000.976059955, 27112777.308005050, -167214.295420456)).norm(), 1e-4);
    EXPECT_LT((r_geo.state->velocity_ecef_mps -
        Eigen::Vector3d(-1.586667401, -2.268917843, -25.102516457)).norm(), 1e-7);
    EXPECT_NEAR(r_geo.state->clock_bias_s, -8.8106272475683560e-07, 1e-17);
    EXPECT_NEAR(r_geo.state->relativistic_bias_s, 1.3837844094971447e-10, 1e-20);
    EXPECT_NEAR(r_geo.state->clock_drift_sps, -5.1116173508172837e-14, 1e-21);

    EXPECT_LT((r_igso.state->position_ecef_m -
        Eigen::Vector3d(-22501098.067468412, 35160543.232635684, 5499543.209784634)).norm(), 1e-4);
    EXPECT_LT((r_igso.state->velocity_ecef_mps -
        Eigen::Vector3d(1033.734634013, 1059.909155253, -2607.769686892)).norm(), 1e-7);
    EXPECT_NEAR(r_igso.state->clock_bias_s, 3.2338471750340035e-04, 1e-17);
    EXPECT_NEAR(r_igso.state->relativistic_bias_s, 7.4638956674460370e-09, 1e-20);
    EXPECT_NEAR(r_igso.state->clock_drift_sps, 1.5133399067928199e-12, 1e-21);

    /* Finite-difference verification of GEO analytic ECEF velocity and clock drift. */
    const auto gp = propagate_gps(c01, t.add_ns(50000000LL));
    const auto gm = propagate_gps(c01, t.add_ns(-50000000LL));
    ASSERT_TRUE(gp.state && gm.state);
    EXPECT_LT((r_geo.state->velocity_ecef_mps -
        (gp.state->position_ecef_m - gm.state->position_ecef_m) / 0.1).norm(), 1e-6);
    EXPECT_NEAR(r_geo.state->clock_drift_sps,
        (gp.state->clock_bias_s - gm.state->clock_bias_s) / 0.1, 1e-13);

    /* Verify BDT week-boundary rollover (toe_bdt_s = 604790 s -> next GPS week + 4 s). */
    auto rollover = c06;
    rollover.bdt_week = 1092;
    rollover.toe_bdt_s = 604790.0;
    rollover.toe = GnssTime::from_week_tow(2449, 4000000000LL);
    rollover.toc = rollover.toe;
    EXPECT_EQ(propagate_gps(rollover, rollover.toe).status, OrbitStatus::Success);
}

/**
 * @brief Verify BeiDou D1/D2 selection, SatH1 health gating, TGD1 code bias and 2-hour age window.
 */
TEST(OracleSelection, BeidouSelectionAndCodeBias) {
    const auto t0 = GnssTime::from_week_tow(2449, 172814000000000LL);
    BeidouEphemeris healthy_bds{
        {Constellation::Beidou, 27}, t0, t0, 1093, 172800.0,
        1.0e-4, 0.0, 0.0, 1, 0.0, 0.0, 0.5, 0.0, 1.0e-3, 0.0, 5282.6,
        0.0, 1.2, 0.0, 0.96, 0.0, 0.4, 0.0, 0.0,
        2.0, 0, -6.5e-9, -3.0e-9, 1, 172800.0, t0, "bds", 10};

    const Oracle store({}, {}, {}, {healthy_bds});
    EXPECT_TRUE(store.select(healthy_bds.satellite, t0, t0));
    EXPECT_TRUE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB1I, t0, t0));
    EXPECT_TRUE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB3I, t0, t0));
    EXPECT_FALSE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB1CPilot, t0, t0));
    EXPECT_FALSE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB2aPilot, t0, t0));
    EXPECT_FALSE(store.select_for_signal(healthy_bds.satellite, SignalId::GpsL1Ca, t0, t0));

    const auto b_b1i = beidou_code_bias_m(healthy_bds, SignalId::BeidouB1I);
    const auto b_b3i = beidou_code_bias_m(healthy_bds, SignalId::BeidouB3I);
    ASSERT_TRUE(b_b1i && b_b3i);
    EXPECT_NEAR(*b_b1i, -6.5e-9 * kSpeedOfLightMps, 1e-12);
    EXPECT_DOUBLE_EQ(*b_b3i, 0.0);

    auto missing_tgd = healthy_bds;
    missing_tgd.tgd1_s.reset();
    EXPECT_FALSE(beidou_code_bias_m(missing_tgd, SignalId::BeidouB1I));
    EXPECT_TRUE(beidou_code_bias_m(missing_tgd, SignalId::BeidouB3I));

    auto bad_tgd = healthy_bds;
    bad_tgd.tgd1_s = 1.0e-6;
    EXPECT_FALSE(beidou_code_bias_m(bad_tgd, SignalId::BeidouB1I));

    auto unhealthy = healthy_bds;
    unhealthy.sat_h1 = 1;
    EXPECT_FALSE(Oracle({}, {}, {}, {unhealthy}).select_for_signal(
        unhealthy.satellite, SignalId::BeidouB1I, t0, t0));

    const auto t_2h = t0.add_ns(7200LL * kNanosecondsPerSecond);
    const auto t_over = t0.add_ns(7201LL * kNanosecondsPerSecond);
    EXPECT_TRUE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB1I, t_2h, t_2h));
    EXPECT_FALSE(store.select_for_signal(healthy_bds.satellite, SignalId::BeidouB1I, t_over, t_over));
}

}
}
