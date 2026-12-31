#include "navref/fusion/float_rtk.hpp"

#include "navref/gnss/observation_model.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

namespace navref::fusion {
namespace {

/**
 * @brief Build one usable scalar measurement.
 * @param value Measurement value.
 * @param sigma Standard deviation.
 * @return Valid measurement.
 */
ScalarMeasurement scalar(double value, double sigma) {
    ScalarMeasurement measurement;
    measurement.value = value;
    measurement.status = MeasurementStatus::Valid;
    measurement.standard_deviation = sigma;
    return measurement;
}

/**
 * @brief Build a GPS LNAV record for one satellite.
 * @param prn Satellite number.
 * @param time Ephemeris epoch.
 * @return Broadcast record.
 */
gnss::GpsLnavEphemeris make_lnav(std::uint16_t prn, GnssTime time) {
    gnss::GpsLnavEphemeris e{{Constellation::Gps, prn}, time, time};
    e.gps_week = 2451;
    e.toe_s = 285370.0;
    e.af0_s = -1.0e-4 * prn;
    e.af1_sps = 1.0e-12;
    e.af2_sps2 = 0.0;
    e.iode = prn;
    e.crs_m = 20.0;
    e.delta_n_radps = 4.0e-9;
    e.m0_rad = -3.0 + 0.25 * prn;
    e.cuc_rad = 1.0e-6;
    e.eccentricity = 0.01;
    e.cus_rad = -2.0e-6;
    e.sqrt_a_sqrt_m = 5153.7;
    e.cic_rad = -3.0e-8;
    e.omega0_rad = 0.3 * prn;
    e.cis_rad = 4.0e-8;
    e.i0_rad = 0.96;
    e.crc_m = 180.0;
    e.argument_of_perigee_rad = -1.0 + 0.2 * prn;
    e.omega_dot_radps = -8.0e-9;
    e.idot_radps = 1.0e-10;
    e.codes_on_l2 = 1;
    e.l2_p_data_flag = 0;
    e.sv_accuracy_m = 2.0;
    e.sv_health = 0;
    e.tgd_s = -5.0e-9;
    e.iodc = prn;
    e.transmission_time = time;
    e.source_id = "float-rtk-test";
    e.source_line = prn;
    return e;
}

/**
 * @brief Predict a noise-free geometric range including satellite clock.
 * @param ephemeris Broadcast record.
 * @param time Reception GPST.
 * @param position Receiver ECEF position.
 * @return Range in metres.
 */
double geometric_range(const gnss::GpsLnavEphemeris& ephemeris, GnssTime time,
                       const Eigen::Vector3d& position) {
    gnss::AntennaKinematics antenna;
    antenna.position_ecef_m = position;
    antenna.velocity_ecef_mps = Eigen::Vector3d::Zero();
    const auto geometry = gnss::solve_gps_geometry(ephemeris, time, antenna);
    EXPECT_TRUE(geometry.geometry);
    const auto& link = *geometry.geometry;
    const double fraction = time.difference_seconds(link.satellite.time) - link.transit_time_s;
    return link.range_m - kSpeedOfLightMps * (link.satellite.clock_bias_s +
                                              link.satellite.clock_drift_sps * fraction);
}

/**
 * @brief Build a resolved GPS L1 epoch from synthetic ranges.
 * @param receiver Receiver identity.
 * @param time Reception GPST.
 * @param position Receiver ECEF position.
 * @param clock_m Receiver clock bias in metres.
 * @param records Broadcast records.
 * @param ambiguities_cycles Per-satellite undifferenced ambiguities.
 * @return Synthetic epoch.
 */
GnssEpoch make_epoch(const std::string& receiver, GnssTime time, const Eigen::Vector3d& position,
                     double clock_m, const std::vector<gnss::GpsLnavEphemeris>& records,
                     const std::vector<double>& ambiguities_cycles, bool half_cycle = true) {
    GnssEpoch epoch;
    epoch.receiver_id = receiver;
    epoch.measurement_time.gpst = time;
    epoch.measurement_time.quality = SyncQuality::Approximate;
    const double lambda = *wavelength_m(SignalId::GpsL1Ca);
    for (std::size_t i = 0; i < records.size(); ++i) {
        gnss::AntennaKinematics antenna;
        antenna.position_ecef_m = position;
        antenna.velocity_ecef_mps = Eigen::Vector3d::Zero();
        const auto geometry = gnss::solve_gps_geometry(records[i], time, antenna);
        if (!geometry.geometry) {
            continue;
        }
        const Eigen::Vector3d los =
            geometry.geometry->satellite_position_at_reception_ecef_m - position;
        const double elevation =
            std::asin(los.dot(position) / (los.norm() * position.norm()));
        if (elevation < 0.17) {
            continue;
        }
        const double range = geometric_range(records[i], time, position);
        GnssObservation observation;
        observation.satellite = records[i].satellite;
        observation.signal = SignalId::GpsL1Ca;
        observation.pseudorange_m = scalar(range + clock_m, 0.3);
        observation.carrier_phase_cycles =
            scalar((range + clock_m) / lambda + ambiguities_cycles[i], 0.01);
        observation.tracking.half_cycle_resolved = half_cycle;
        epoch.observations.push_back(observation);
    }
    return epoch;
}

/**
 * @brief Recover a known short baseline from synthetic GPS L1 code and phase.
 */
TEST(FloatRtk, RecoversSyntheticBaselineFromCodeAndPhase) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        ambiguities.push_back(1000.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    const auto rover_epoch = make_epoch("rover", time, rover, 25.0, records, ambiguities);
    const auto base_epoch = make_epoch("base", time, base, -8.0, records, ambiguities);
    ASSERT_GE(rover_epoch.observations.size(), 5u);
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = rover_epoch;
    input.base_epochs = {base_epoch};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = rover + Eigen::Vector3d(8.0, -5.0, 3.0);
    const auto solution = solve_float_rtk_epoch(input, oracle);
    ASSERT_EQ(solution.status, FloatRtkStatus::Success);
    ASSERT_TRUE(solution.position_ecef_m);
    EXPECT_LT((*solution.position_ecef_m - rover).norm(), 0.05);
    EXPECT_GE(solution.code_rows, 4u);
    EXPECT_GE(solution.phase_rows, 4u);
}

/**
 * @brief Recover a short baseline from double-difference code only.
 */
TEST(FloatRtk, RecoversSyntheticBaselineFromCodeOnly) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        ambiguities.push_back(1000.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = make_epoch("rover", time, rover, 25.0, records, ambiguities);
    input.base_epochs = {make_epoch("base", time, base, -8.0, records, ambiguities)};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = rover + Eigen::Vector3d(8.0, -5.0, 3.0);
    FloatRtkPolicy policy;
    policy.enable_phase = false;
    const auto solution = solve_float_rtk_epoch(input, oracle, policy);
    ASSERT_EQ(solution.status, FloatRtkStatus::Success);
    ASSERT_TRUE(solution.position_ecef_m);
    EXPECT_LT((*solution.position_ecef_m - rover).norm(), 0.05);
    EXPECT_EQ(solution.phase_rows, 0u);
}

/**
 * @brief Keep code double differences when every half-cycle is unresolved.
 */
TEST(FloatRtk, UnresolvedHalfCycleKeepsCodeSolution) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        ambiguities.push_back(1000.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = make_epoch("rover", time, rover, 25.0, records, ambiguities, false);
    input.base_epochs = {make_epoch("base", time, base, -8.0, records, ambiguities, false)};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = rover + Eigen::Vector3d(8.0, -5.0, 3.0);
    const auto solution = solve_float_rtk_epoch(input, oracle);
    ASSERT_EQ(solution.status, FloatRtkStatus::Success);
    ASSERT_TRUE(solution.position_ecef_m);
    EXPECT_LT((*solution.position_ecef_m - rover).norm(), 0.05);
    EXPECT_GE(solution.code_rows, 4u);
    EXPECT_EQ(solution.phase_rows, 0u);
    EXPECT_TRUE(solution.ambiguities.empty());
}

/**
 * @brief Recover distinct rover and base ambiguities against the selected reference.
 */
TEST(FloatRtk, RecoversDistinctDoubleDifferenceAmbiguities) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> rover_ambiguities;
    std::vector<double> base_ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        rover_ambiguities.push_back(1000.0 * prn);
        base_ambiguities.push_back(100.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = make_epoch("rover", time, rover, 25.0, records, rover_ambiguities);
    input.base_epochs = {make_epoch("base", time, base, -8.0, records, base_ambiguities)};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = rover + Eigen::Vector3d(8.0, -5.0, 3.0);
    const auto solution = solve_float_rtk_epoch(input, oracle);
    ASSERT_EQ(solution.status, FloatRtkStatus::Success);
    ASSERT_FALSE(solution.ambiguities.empty());
    for (const auto& ambiguity : solution.ambiguities) {
        const double expected =
            900.0 * (static_cast<double>(ambiguity.satellite.number) -
                     static_cast<double>(ambiguity.reference.number));
        EXPECT_NEAR(ambiguity.ambiguity_cycles, expected, 1.0e-6);
        ASSERT_TRUE(ambiguity.sigma_cycles);
        EXPECT_GT(*ambiguity.sigma_cycles, 0.0);
    }
}

/**
 * @brief Reject an epoch that does not meet the position tolerance.
 */
TEST(FloatRtk, ReportsNonConvergenceWhenIterationsAreExhausted) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        ambiguities.push_back(1000.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = make_epoch("rover", time, rover, 25.0, records, ambiguities);
    input.base_epochs = {make_epoch("base", time, base, -8.0, records, ambiguities)};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = rover + Eigen::Vector3d(80.0, -50.0, 30.0);
    FloatRtkPolicy policy;
    policy.max_iterations = 1;
    const auto solution = solve_float_rtk_epoch(input, oracle, policy);
    EXPECT_EQ(solution.status, FloatRtkStatus::NonConvergence);
    EXPECT_FALSE(solution.position_ecef_m);
}

/**
 * @brief Remap float ambiguities when a far seed changes the reference satellite.
 */
TEST(FloatRtk, RemapsAmbiguitiesAfterReferenceChange) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    std::vector<gnss::GpsLnavEphemeris> records;
    std::vector<double> rover_ambiguities;
    std::vector<double> base_ambiguities;
    for (std::uint16_t prn = 1; prn <= 24; ++prn) {
        records.push_back(make_lnav(prn, time));
        rover_ambiguities.push_back(1000.0 * prn);
        base_ambiguities.push_back(100.0 * prn);
    }
    const Eigen::Vector3d base(-2858344.2053, 4655359.9654, 3281213.1382);
    const Eigen::Vector3d rover = base + Eigen::Vector3d(120.0, -40.0, 15.0);
    const Eigen::Vector3d seed = rover + Eigen::Vector3d(0.0, 0.0, -1.7e6);
    auto highest_prn = [&](const Eigen::Vector3d& position) {
        std::uint16_t best = 0;
        double best_elevation = -2.0;
        for (const auto& record : records) {
            gnss::AntennaKinematics antenna;
            antenna.position_ecef_m = position;
            antenna.velocity_ecef_mps = Eigen::Vector3d::Zero();
            const auto geometry = gnss::solve_gps_geometry(record, time, antenna);
            if (!geometry.geometry) {
                continue;
            }
            const Eigen::Vector3d los =
                geometry.geometry->satellite_position_at_reception_ecef_m - position;
            const double elevation =
                std::asin(los.dot(position) / (los.norm() * position.norm()));
            if (elevation >= 0.17 && elevation > best_elevation) {
                best_elevation = elevation;
                best = record.satellite.number;
            }
        }
        return best;
    };
    ASSERT_NE(highest_prn(seed), highest_prn(rover));
    gnss::Oracle oracle(records, {});
    FloatRtkInput input;
    input.rover = make_epoch("rover", time, rover, 25.0, records, rover_ambiguities);
    input.base_epochs = {make_epoch("base", time, base, -8.0, records, base_ambiguities)};
    input.base_position_ecef_m = base;
    input.rover_seed_ecef_m = seed;
    FloatRtkPolicy policy;
    policy.max_iterations = 30;
    const auto solution = solve_float_rtk_epoch(input, oracle, policy);
    ASSERT_EQ(solution.status, FloatRtkStatus::Success);
    ASSERT_TRUE(solution.position_ecef_m);
    EXPECT_LT((*solution.position_ecef_m - rover).norm(), 0.05);
    ASSERT_FALSE(solution.ambiguities.empty());
    EXPECT_EQ(solution.ambiguities.front().reference.number, highest_prn(rover));
    for (const auto& ambiguity : solution.ambiguities) {
        const double expected =
            900.0 * (static_cast<double>(ambiguity.satellite.number) -
                     static_cast<double>(ambiguity.reference.number));
        EXPECT_NEAR(ambiguity.ambiguity_cycles, expected, 1.0e-6);
    }
}

/**
 * @brief Reject a rover epoch with no matching base epoch.
 */
TEST(FloatRtk, RejectsMissingBaseMatch) {
    const GnssTime time = GnssTime::from_week_tow(2451, 285370LL * kNanosecondsPerSecond);
    FloatRtkInput input;
    input.rover.measurement_time.gpst = time;
    input.rover.measurement_time.quality = SyncQuality::Approximate;
    input.base_position_ecef_m = Eigen::Vector3d(-2858344.2053, 4655359.9654, 3281213.1382);
    input.rover_seed_ecef_m = input.base_position_ecef_m;
    gnss::Oracle oracle({}, {});
    const auto solution = solve_float_rtk_epoch(input, oracle);
    EXPECT_EQ(solution.status, FloatRtkStatus::NoBaseMatch);
}

}

}
