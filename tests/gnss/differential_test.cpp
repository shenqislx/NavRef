#include "navref/gnss/differential.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace navref::gnss {
namespace {

/**
 * @brief Build one usable scalar measurement.
 * @param value Measurement value.
 * @param sigma Optional standard deviation.
 * @return Valid measurement.
 */
ScalarMeasurement scalar(double value, std::optional<double> sigma = std::nullopt) {
    ScalarMeasurement measurement;
    measurement.value = value;
    measurement.status = MeasurementStatus::Valid;
    measurement.standard_deviation = sigma;
    return measurement;
}

/**
 * @brief Build a GPS epoch with one L1 observation.
 * @param receiver Receiver identity.
 * @param week GPS week.
 * @param tow_s Seconds of week.
 * @param sat Satellite number.
 * @param code Pseudorange in metres.
 * @param phase Carrier phase in cycles.
 * @param sigma Shared code/phase sigma.
 * @return Resolved epoch.
 */
GnssEpoch make_epoch(const std::string& receiver, std::int64_t week, double tow_s,
                     std::uint16_t sat, double code, double phase,
                     std::optional<double> sigma = 1.0) {
    GnssEpoch epoch;
    epoch.receiver_id = receiver;
    epoch.measurement_time.gpst =
        GnssTime::from_week_tow(week, static_cast<std::int64_t>(std::llround(tow_s * 1e9)));
    epoch.measurement_time.quality = SyncQuality::Approximate;
    GnssObservation observation;
    observation.satellite = {Constellation::Gps, sat};
    observation.signal = SignalId::GpsL1Ca;
    observation.pseudorange_m = scalar(code, sigma);
    observation.carrier_phase_cycles = scalar(phase, sigma);
    observation.tracking.half_cycle_resolved = true;
    epoch.observations.push_back(observation);
    return epoch;
}

/**
 * @brief Append one supported observation to an epoch.
 * @param epoch Destination epoch.
 * @param satellite Satellite identity.
 * @param signal Signal identity.
 * @param code Pseudorange in metres.
 * @param phase Carrier phase in cycles.
 * @param sigma Optional shared sigma.
 * @param channel Optional GLONASS channel.
 */
void add_observation(GnssEpoch& epoch, SatelliteId satellite, SignalId signal, double code,
                     double phase, std::optional<double> sigma = 1.0,
                     std::optional<int> channel = std::nullopt) {
    GnssObservation observation;
    observation.satellite = satellite;
    observation.signal = signal;
    observation.frequency_channel = channel;
    observation.pseudorange_m = scalar(code, sigma);
    observation.carrier_phase_cycles = scalar(phase, sigma);
    observation.tracking.half_cycle_resolved = true;
    epoch.observations.push_back(observation);
}

/**
 * @brief Match the nearest base epoch inside the age gate.
 */
TEST(Differential, MatchesNearestResolvedBaseEpoch) {
    const auto rover = make_epoch("rover", 2451, 259170.003, 3, 20.0, 10.0, 1.0);
    std::vector<GnssEpoch> base{
        make_epoch("base", 2451, 259169.0, 3, 19.0, 9.0, 1.0),
        make_epoch("base", 2451, 259170.0, 3, 19.5, 9.5, 1.0),
        make_epoch("base", 2451, 259171.0, 3, 19.8, 9.8, 1.0)};
    const auto match = match_base_epoch(rover, base);
    EXPECT_EQ(match.status, EpochMatchStatus::Matched);
    ASSERT_TRUE(match.base_index);
    EXPECT_EQ(*match.base_index, 1u);
    ASSERT_TRUE(match.age_s);
    EXPECT_NEAR(*match.age_s, 0.003, 1e-9);
    ASSERT_TRUE(match.base_epoch);
    EXPECT_EQ(match.base_epoch->observations.size(), 1u);
}

/**
 * @brief Reject unresolved rover time and an age beyond the gate.
 */
TEST(Differential, RejectsUnresolvedTimeAndExcessAge) {
    auto rover = make_epoch("rover", 2451, 259170.8, 3, 20.0, 10.0, 1.0);
    std::vector<GnssEpoch> base{make_epoch("base", 2451, 259170.0, 3, 19.0, 9.0, 1.0)};
    const auto aged = match_base_epoch(rover, base);
    EXPECT_EQ(aged.status, EpochMatchStatus::AgeExceeded);
    rover.measurement_time.quality = SyncQuality::Unresolved;
    const auto unresolved = match_base_epoch(rover, base);
    EXPECT_EQ(unresolved.status, EpochMatchStatus::UnresolvedTime);
}

/**
 * @brief Merge same-time constellation fragments and match the combined epoch.
 */
TEST(Differential, MergesSameTimeConstellationEpochs) {
    const auto rover = make_epoch("rover", 2451, 285370.003, 3, 20.0, 10.0, 1.0);
    auto gps = make_epoch("base", 2451, 285370.0, 3, 19.0, 9.0, 1.0);
    auto galileo = make_epoch("base", 2451, 285370.0, 3, 0.0, 0.0, 1.0);
    galileo.observations.front().satellite = {Constellation::Galileo, 11};
    galileo.observations.front().signal = SignalId::GalileoE1C;
    auto beidou = make_epoch("base", 2451, 285370.0, 3, 0.0, 0.0, 1.0);
    beidou.observations.front().satellite = {Constellation::Beidou, 8};
    beidou.observations.front().signal = SignalId::BeidouB1I;
    auto glonass = make_epoch("base", 2451, 285370.0, 3, 0.0, 0.0, 1.0);
    glonass.observations.front().satellite = {Constellation::Glonass, 4};
    glonass.observations.front().signal = SignalId::GlonassG1Ca;
    glonass.observations.front().frequency_channel = 1;
    const std::vector<GnssEpoch> fragments{gps, glonass, galileo, beidou};
    const auto merged = merge_same_time_epochs(fragments);
    ASSERT_EQ(merged.size(), 1u);
    EXPECT_EQ(merged.front().observations.size(), 4u);
    const auto match = match_base_epoch(rover, fragments);
    EXPECT_EQ(match.status, EpochMatchStatus::Matched);
    ASSERT_TRUE(match.base_index);
    EXPECT_EQ(*match.base_index, 0u);
    ASSERT_TRUE(match.age_s);
    EXPECT_NEAR(*match.age_s, 0.003, 1e-9);
    ASSERT_TRUE(match.base_epoch);
    EXPECT_EQ(match.base_epoch->observations.size(), 4u);
}

/**
 * @brief Reject an empty candidate set.
 */
TEST(Differential, RejectsMissingCandidate) {
    const auto rover = make_epoch("rover", 2451, 259170.0, 3, 20.0, 10.0, 1.0);
    const auto match = match_base_epoch(rover, {});
    EXPECT_EQ(match.status, EpochMatchStatus::NoCandidate);
}

/**
 * @brief Form rover-minus-base single differences and SD variance.
 */
TEST(Differential, SingleDifferenceAndVariance) {
    const auto rover = make_epoch("rover", 2451, 259170.0, 3, 200.0, 100.0, 0.3);
    const auto base = make_epoch("base", 2451, 259170.0, 3, 190.0, 96.0, 0.4);
    const auto single = form_single_differences(rover, base);
    ASSERT_EQ(single.observations.size(), 1u);
    ASSERT_TRUE(single.observations.front().pseudorange_m.usable());
    EXPECT_NEAR(*single.observations.front().pseudorange_m.value, 10.0, 1e-12);
    EXPECT_NEAR(*single.observations.front().carrier_phase_cycles.value, 4.0, 1e-12);
    ASSERT_TRUE(single.observations.front().rover_tracking.half_cycle_resolved);
    EXPECT_TRUE(*single.observations.front().rover_tracking.half_cycle_resolved);
    ASSERT_TRUE(single.covariance);
    EXPECT_NEAR((*single.covariance)(0, 0), 0.25, 1e-12);
    EXPECT_NEAR((*single.covariance)(1, 1), 0.25, 1e-12);
}

/**
 * @brief Build a covariance when MSM-style observations have no reported sigma.
 */
TEST(Differential, FallbackCovarianceWithoutReportedSigma) {
    auto rover = make_epoch("rover", 2451, 259170.0, 3, 200.0, 100.0, std::nullopt);
    auto base = make_epoch("base", 2451, 259170.0, 3, 190.0, 96.0, std::nullopt);
    rover.observations.front().pseudorange_m.standard_deviation = 0.3;
    rover.observations.front().carrier_phase_cycles.standard_deviation = 0.01;
    DifferentialNoisePolicy noise;
    noise.scale_with_cn0 = false;
    const auto single = form_single_differences(rover, base, noise);
    ASSERT_EQ(single.observations.size(), 1u);
    ASSERT_TRUE(single.covariance);
    EXPECT_NEAR((*single.covariance)(0, 0), 0.3 * 0.3 + 0.30 * 0.30, 1e-12);
    EXPECT_NEAR((*single.covariance)(1, 1), 0.01 * 0.01 + 0.01 * 0.01, 1e-12);
}

/**
 * @brief Drop a phase difference when either half-cycle is unresolved.
 */
TEST(Differential, UnresolvedHalfCycleDropsPhase) {
    auto rover = make_epoch("rover", 2451, 259170.0, 3, 200.0, 100.0, 1.0);
    auto base = make_epoch("base", 2451, 259170.0, 3, 190.0, 90.0, 1.0);
    rover.observations.front().tracking.half_cycle_resolved = false;
    rover.observations.front().tracking.lock_time_s = 12.0;
    base.observations.front().tracking.lock_time_s = 30.0;
    const auto single = form_single_differences(rover, base);
    ASSERT_EQ(single.observations.size(), 1u);
    EXPECT_TRUE(single.observations.front().pseudorange_m.usable());
    EXPECT_FALSE(single.observations.front().carrier_phase_cycles.usable());
    ASSERT_TRUE(single.observations.front().rover_tracking.half_cycle_resolved);
    EXPECT_FALSE(*single.observations.front().rover_tracking.half_cycle_resolved);
    ASSERT_TRUE(single.observations.front().rover_tracking.lock_time_s);
    EXPECT_NEAR(*single.observations.front().rover_tracking.lock_time_s, 12.0, 1e-12);
    ASSERT_TRUE(single.observations.front().base_tracking.lock_time_s);
    EXPECT_NEAR(*single.observations.front().base_tracking.lock_time_s, 30.0, 1e-12);
}

/**
 * @brief Form double differences and the equal-variance 4/2 covariance.
 */
TEST(Differential, DoubleDifferenceCovariance) {
    GnssEpoch rover = make_epoch("rover", 2451, 259170.0, 3, 200.0, 100.0, 1.0);
    GnssEpoch base = make_epoch("base", 2451, 259170.0, 3, 190.0, 90.0, 1.0);
    add_observation(rover, {Constellation::Gps, 6}, SignalId::GpsL1Ca, 210.0, 110.0);
    add_observation(base, {Constellation::Gps, 6}, SignalId::GpsL1Ca, 198.0, 101.0);
    add_observation(rover, {Constellation::Gps, 12}, SignalId::GpsL1Ca, 220.0, 120.0);
    add_observation(base, {Constellation::Gps, 12}, SignalId::GpsL1Ca, 205.0, 108.0);
    const auto single = form_single_differences(rover, base);
    const auto dual =
        form_double_differences(single, SatelliteId{Constellation::Gps, 3}, SignalId::GpsL1Ca);
    ASSERT_EQ(dual.observations.size(), 2u);
    EXPECT_NEAR(*dual.observations[0].pseudorange_m.value, 2.0, 1e-12);
    EXPECT_NEAR(*dual.observations[0].carrier_phase_cycles.value, -1.0, 1e-12);
    EXPECT_NEAR(*dual.observations[1].pseudorange_m.value, 5.0, 1e-12);
    EXPECT_NEAR(*dual.observations[1].carrier_phase_cycles.value, 2.0, 1e-12);
    ASSERT_TRUE(dual.covariance);
    ASSERT_EQ(dual.covariance->rows(), 4);
    EXPECT_NEAR((*dual.covariance)(0, 0), 4.0, 1e-12);
    EXPECT_NEAR((*dual.covariance)(0, 2), 2.0, 1e-12);
    EXPECT_NEAR((*dual.covariance)(1, 1), 4.0, 1e-12);
    EXPECT_NEAR((*dual.covariance)(0, 1), 0.0, 1e-12);
}

/**
 * @brief Keep GLONASS double differences on one FDMA channel.
 */
TEST(Differential, GlonassDoubleDifferenceRequiresSameChannel) {
    GnssEpoch rover = make_epoch("rover", 2451, 259170.0, 3, 0.0, 0.0, 1.0);
    GnssEpoch base = make_epoch("base", 2451, 259170.0, 3, 0.0, 0.0, 1.0);
    rover.observations.clear();
    base.observations.clear();
    add_observation(rover, {Constellation::Glonass, 1}, SignalId::GlonassG1Ca, 200.0, 100.0, 1.0,
                    1);
    add_observation(base, {Constellation::Glonass, 1}, SignalId::GlonassG1Ca, 190.0, 90.0, 1.0, 1);
    add_observation(rover, {Constellation::Glonass, 2}, SignalId::GlonassG1Ca, 210.0, 110.0, 1.0,
                    -4);
    add_observation(base, {Constellation::Glonass, 2}, SignalId::GlonassG1Ca, 198.0, 101.0, 1.0,
                    -4);
    add_observation(rover, {Constellation::Glonass, 8}, SignalId::GlonassG1Ca, 220.0, 120.0, 1.0,
                    1);
    add_observation(base, {Constellation::Glonass, 8}, SignalId::GlonassG1Ca, 205.0, 108.0, 1.0, 1);
    const auto single = form_single_differences(rover, base);
    ASSERT_EQ(single.observations.size(), 3u);
    const auto dual = form_double_differences(single, SatelliteId{Constellation::Glonass, 1},
                                              SignalId::GlonassG1Ca);
    ASSERT_EQ(dual.observations.size(), 1u);
    EXPECT_EQ(dual.observations.front().satellite.number, 8);
    ASSERT_TRUE(dual.observations.front().frequency_channel);
    EXPECT_EQ(*dual.observations.front().frequency_channel, 1);
    EXPECT_NEAR(*dual.observations.front().pseudorange_m.value, 5.0, 1e-12);
}

/**
 * @brief Reject duplicate satellite/signal observations.
 */
TEST(Differential, RejectsDuplicateObservations) {
    auto rover = make_epoch("rover", 2451, 259170.0, 3, 200.0, 100.0, 1.0);
    const auto base = make_epoch("base", 2451, 259170.0, 3, 190.0, 90.0, 1.0);
    rover.observations.push_back(rover.observations.front());
    EXPECT_THROW(form_single_differences(rover, base), std::invalid_argument);
}

/**
 * @brief Apply A y and A R A^T for a two-row difference.
 */
TEST(Differential, TransformUsesFullCovariance) {
    Eigen::MatrixXd matrix(1, 2);
    matrix << 1.0, -1.0;
    Eigen::VectorXd measurements(2);
    measurements << 5.0, 2.0;
    Eigen::MatrixXd covariance = Eigen::MatrixXd::Identity(2, 2);
    const auto transformed =
        transform_differenced_measurements(matrix, measurements, covariance);
    EXPECT_NEAR(transformed.values(0), 3.0, 1e-12);
    EXPECT_NEAR(transformed.covariance(0, 0), 2.0, 1e-12);
}

}

}
