#include "navref/gnss/observation_model.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace navref::gnss {
namespace {

/**
 * @brief Construct a synthetic broadcast orbit with nonzero eccentricity and clock drift.
 * @return GPS LNAV fixture.
 */
GpsLnavEphemeris record() {
    const auto toe = GnssTime::from_week_tow(2400, 345600000000000LL);
    GpsLnavEphemeris e{{Constellation::Gps, 12}, toe, toe};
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
    e.source_id = "fixture";
    return e;
}

/**
 * @brief Construct antenna position/velocity for an arbitrary visible-or-not geometry test.
 * @return ECEF kinematics in SI units.
 */
AntennaKinematics antenna() {
    return {Eigen::Vector3d(4789028, 1473800, 3938424),
            Eigen::Vector3d(12, -7, 3)};
}

/**
 * @brief Create independent code, carrier phase and Doppler observations.
 * @param signal Requested GPS tracking code.
 * @return Raw observation with explicit phase tracking validity.
 */
GnssObservation observation(SignalId signal = SignalId::GpsL1Ca) {
    GnssObservation o;
    o.satellite = {Constellation::Gps, 12};
    o.signal = signal;
    o.pseudorange_m = {22000000.0, MeasurementStatus::Valid, std::nullopt};
    o.carrier_phase_cycles = {110000000.0, MeasurementStatus::Valid, std::nullopt};
    o.doppler_hz = {1250.0, MeasurementStatus::Valid, std::nullopt};
    o.tracking.half_cycle_resolved = true;
    return o;
}

/**
 * @brief Create explicit slant L1 ionosphere, troposphere and their rates.
 * @return Correction values, including nonzero independent rates.
 */
PathCorrections corrections() {
    return {5.0, 2.4, 0.004, 0.001, 0.3, -0.2, 0.003};
}

/**
 * @brief Create same-satellite L5Q ISC provenance for code prediction.
 * @return Synthetic bias record.
 */
L5BiasRecord isc() {
    const auto e = record();
    return {e.satellite, SignalId::GpsL5Q, GpsCnavMessage::Cnav, e.toc,
            e.toc, 2e-9, -5e-9, "modern", 10};
}

/** @brief Check exact Earth rotation sign, light-time closure and line-of-sight convention. */
TEST(GpsGeometry, LightTimeAndRotation) {
    const auto e = record();
    const auto r = antenna();
    const auto t = e.toe.add_ns(1234000000000LL);
    const auto solved = solve_gps_geometry(e, t, r);
    ASSERT_EQ(solved.status, GeometryStatus::Success);
    ASSERT_TRUE(solved.geometry);
    const auto& g = *solved.geometry;
    EXPECT_LT(std::abs(g.range_m - kSpeedOfLightMps * g.transit_time_s), 3.1e-5);
    EXPECT_NEAR(g.line_of_sight_ecef.norm(), 1, 1e-14);
    const double frac = t.difference_seconds(g.satellite.time) - g.transit_time_s;
    const Eigen::Vector3d s = g.satellite.position_ecef_m +
                              g.satellite.velocity_ecef_mps * frac;
    const double angle = kGpsEarthRotationRadps * g.transit_time_s;
    const Eigen::Vector3d expected(std::cos(angle)*s.x()+std::sin(angle)*s.y(),
        -std::sin(angle)*s.x()+std::cos(angle)*s.y(), s.z());
    EXPECT_LT((g.satellite_position_at_reception_ecef_m - expected).norm(), 1e-7);
    EXPECT_NEAR(g.range_m, (expected-r.position_ecef_m).norm(), 1e-7);
    const double first_order = kGpsEarthRotationRadps / kSpeedOfLightMps *
        (s.x()*r.position_ecef_m.y()-s.y()*r.position_ecef_m.x());
    EXPECT_NEAR(g.range_m - (s-r.position_ecef_m).norm(), first_order, 0.002);
    EXPECT_EQ(g.reception_time, t);
    EXPECT_EQ(g.satellite.satellite, e.satellite);
}

/** @brief Compare the implicit analytic range rate and position gradient to local differences. */
TEST(GpsGeometry, AnalyticDerivatives) {
    const auto e = record();
    const auto r = antenna();
    const auto t = e.toe.add_ns(1234000000000LL);
    const auto center = solve_gps_geometry(e, t, r);
    ASSERT_TRUE(center.geometry);
    auto a = r;
    auto b = r;
    a.position_ecef_m += 0.1*r.velocity_ecef_mps;
    b.position_ecef_m -= 0.1*r.velocity_ecef_mps;
    const auto plus = solve_gps_geometry(e, t.add_ns(100000000), a);
    const auto minus = solve_gps_geometry(e, t.add_ns(-100000000), b);
    ASSERT_TRUE(plus.geometry && minus.geometry);
    EXPECT_NEAR(center.geometry->range_rate_mps,
        (plus.geometry->range_m-minus.geometry->range_m)/0.2, 3e-4);
    for (int j = 0; j < 3; ++j) {
        a = r;
        b = r;
        a.position_ecef_m[j] += 2;
        b.position_ecef_m[j] -= 2;
        const auto p = solve_gps_geometry(e, t, a);
        const auto m = solve_gps_geometry(e, t, b);
        ASSERT_TRUE(p.geometry && m.geometry);
        EXPECT_NEAR(center.geometry->range_position_gradient[j],
            (p.geometry->range_m-m.geometry->range_m)/4, 2e-6);
    }
}

/** @brief Verify failure statuses do not manufacture geometry or satellite states. */
TEST(GpsGeometry, InvalidAndStale) {
    auto r = antenna();
    auto e = record();
    r.position_ecef_m.x() = std::numeric_limits<double>::quiet_NaN();
    EXPECT_EQ(solve_gps_geometry(e, e.toe, r).status, GeometryStatus::InvalidInput);
    r = antenna();
    const auto stale = solve_gps_geometry(e, e.toe.add_ns(kNanosecondsPerGpsWeek), r);
    EXPECT_EQ(stale.status, GeometryStatus::OrbitFailure);
    EXPECT_EQ(stale.orbit_failure, OrbitStatus::TimeOutsideDomain);
    EXPECT_FALSE(stale.geometry);
    e.eccentricity = 1;
    EXPECT_EQ(solve_gps_geometry(e, e.toe, r).orbit_failure, OrbitStatus::InvalidEphemeris);
}

/** @brief Verify uncombined code, phase and Doppler signs, units and independent biases. */
TEST(GpsObservation, L1AndL5Equations) {
    const auto e = record();
    const auto g = solve_gps_geometry(e, e.toe, antenna());
    ASSERT_TRUE(g.geometry);
    const ReceiverClock clock{42.0, -0.2};
    const auto c = corrections();
    const auto l1 = predict_gps_observation(*g.geometry, observation(), clock, c,
                                           SignalHealth::Unknown, std::nullopt, 10.0);
    const auto l5 = predict_gps_observation(*g.geometry, observation(SignalId::GpsL5Q),
                                           clock, c, SignalHealth::Healthy, isc(), 10.0);
    ASSERT_TRUE(l1.pseudorange.value && l1.carrier_phase.value && l1.range_rate.value);
    ASSERT_TRUE(l5.pseudorange.value && l5.carrier_phase.value && l5.range_rate.value);
    const double lambda1 = kSpeedOfLightMps/1575420000.0;
    const double lambda5 = kSpeedOfLightMps/1176450000.0;
    const double gamma5 = std::pow(1575420000.0/1176450000.0,2);
    EXPECT_NEAR(l5.pseudorange.value->predicted-l1.pseudorange.value->predicted,
        5*(gamma5-1)-2e-9*kSpeedOfLightMps, 1e-8);
    EXPECT_NEAR(l5.carrier_phase.value->predicted-l1.carrier_phase.value->predicted,
        -5*(gamma5-1)+10*(lambda5-lambda1), 1e-8);
    EXPECT_NEAR(l5.range_rate.value->predicted-l1.range_rate.value->predicted,
        -0.004*(gamma5-1), 1e-10);
    EXPECT_DOUBLE_EQ(l1.carrier_phase.value->observed, lambda1*110000000);
    EXPECT_DOUBLE_EQ(l5.range_rate.value->observed, -lambda5*1250);
    EXPECT_DOUBLE_EQ(l5.pseudorange.value->residual,
        l5.pseudorange.value->observed-l5.pseudorange.value->predicted);
    ASSERT_TRUE(l5.code_bias);
    EXPECT_NEAR(l5.code_bias->predicted_range_bias_m, -9e-9*kSpeedOfLightMps, 1e-12);
    EXPECT_DOUBLE_EQ(l5.carrier_phase.value->jacobian.ambiguity_cycles, lambda5);
    EXPECT_DOUBLE_EQ(l5.range_rate.value->jacobian.clock_drift, 1);
    EXPECT_DOUBLE_EQ(l5.pseudorange.value->jacobian.clock_bias, 1);
    EXPECT_FALSE(l5.range_rate.value->jacobian.position);
}

/** @brief Check code position and rate velocity partials against recomputed geometry. */
TEST(GpsObservation, ConditionalJacobians) {
    const auto e = record();
    const auto r = antenna();
    const auto t = e.toe.add_ns(1234000000000LL);
    const ReceiverClock clock{42, -0.2};
    const auto o = observation();
    const auto c = corrections();
    const auto g = solve_gps_geometry(e, t, r);
    ASSERT_TRUE(g.geometry);
    const auto p = predict_gps_observation(*g.geometry,o,clock,c,
                                            SignalHealth::Unknown,std::nullopt,10);
    ASSERT_TRUE(p.pseudorange.value && p.range_rate.value);
    ASSERT_TRUE(p.pseudorange.value->jacobian.position);
    for (int j=0;j<3;++j) {
        auto a=r;
        auto b=r;
        a.position_ecef_m[j]+=2;
        b.position_ecef_m[j]-=2;
        const auto ga=solve_gps_geometry(e,t,a);
        const auto gb=solve_gps_geometry(e,t,b);
        ASSERT_TRUE(ga.geometry && gb.geometry);
        const auto pa=predict_gps_observation(*ga.geometry,o,clock,c,
                                                SignalHealth::Unknown,std::nullopt,10);
        const auto pb=predict_gps_observation(*gb.geometry,o,clock,c,
                                                SignalHealth::Unknown,std::nullopt,10);
        ASSERT_TRUE(pa.pseudorange.value && pb.pseudorange.value);
        EXPECT_NEAR((*p.pseudorange.value->jacobian.position)[j],
            (pa.pseudorange.value->predicted-pb.pseudorange.value->predicted)/4,2e-6);
        a=r;
        b=r;
        a.velocity_ecef_mps[j]+=0.5;
        b.velocity_ecef_mps[j]-=0.5;
        const auto va=solve_gps_geometry(e,t,a);
        const auto vb=solve_gps_geometry(e,t,b);
        ASSERT_TRUE(va.geometry && vb.geometry);
        const auto ra=predict_gps_observation(*va.geometry,o,clock,c,
                                                SignalHealth::Unknown,std::nullopt,10);
        const auto rb=predict_gps_observation(*vb.geometry,o,clock,c,
                                                SignalHealth::Unknown,std::nullopt,10);
        ASSERT_TRUE(ra.range_rate.value && rb.range_rate.value);
        EXPECT_NEAR(p.range_rate.value->jacobian.velocity[j],
            ra.range_rate.value->predicted-rb.range_rate.value->predicted,1e-10);
    }
}

/** @brief Verify phase and rate remain independent of missing pseudorange or ISC. */
TEST(GpsObservation, MissingCodeAndIndependentHealth) {
    const auto e=record();
    const auto g=solve_gps_geometry(e,e.toe,antenna());
    ASSERT_TRUE(g.geometry);
    auto o=observation(SignalId::GpsL5Q);
    const ReceiverClock clock{0,0};
    const auto c=corrections();
    auto p=predict_gps_observation(*g.geometry,o,clock,c,
                                   SignalHealth::Healthy,std::nullopt,10);
    EXPECT_EQ(p.pseudorange.status,ObservationStatus::MissingCodeBias);
    EXPECT_TRUE(p.carrier_phase.value && p.range_rate.value);
    o.pseudorange_m.status=MeasurementStatus::Invalid;
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Healthy,isc(),10);
    EXPECT_EQ(p.pseudorange.status,ObservationStatus::MissingMeasurement);
    EXPECT_TRUE(p.carrier_phase.value && p.range_rate.value);
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,isc(),10);
    EXPECT_EQ(p.carrier_phase.status,ObservationStatus::UnknownHealth);
    EXPECT_EQ(p.range_rate.status,ObservationStatus::UnknownHealth);
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unhealthy,isc(),10);
    EXPECT_EQ(p.range_rate.status,ObservationStatus::UnhealthySignal);
}

/** @brief Require explicit correction and ambiguity availability; reject unresolved phase only. */
TEST(GpsObservation, CorrectionsAndTracking) {
    const auto e=record();
    const auto g=solve_gps_geometry(e,e.toe,antenna());
    ASSERT_TRUE(g.geometry);
    auto o=observation();
    const ReceiverClock clock{0,0};
    PathCorrections c;
    auto p=predict_gps_observation(*g.geometry,o,clock,c,
                                   SignalHealth::Unknown,std::nullopt,10);
    EXPECT_EQ(p.pseudorange.status,ObservationStatus::MissingPathCorrection);
    EXPECT_EQ(p.range_rate.status,ObservationStatus::MissingPathCorrection);
    c.ionosphere_l1_m=0;
    c.troposphere_m=0;
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,std::nullopt,std::nullopt);
    EXPECT_TRUE(p.pseudorange.value);
    EXPECT_EQ(p.carrier_phase.status,ObservationStatus::MissingAmbiguity);
    EXPECT_EQ(p.range_rate.status,ObservationStatus::MissingPathCorrection);
    c.ionosphere_l1_rate_mps=0;
    c.troposphere_rate_mps=0;
    o.tracking.half_cycle_resolved=false;
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,std::nullopt,10);
    EXPECT_EQ(p.carrier_phase.status,ObservationStatus::UnresolvedHalfCycle);
    EXPECT_TRUE(p.pseudorange.value && p.range_rate.value);
    o.tracking.half_cycle_resolved=true;
    o.tracking.cycle_slip=true;
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,std::nullopt,10);
    EXPECT_EQ(p.carrier_phase.status,ObservationStatus::CycleSlip);
    EXPECT_TRUE(p.range_rate.value);
    o=observation(SignalId::GpsL2Cl);
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,std::nullopt,10);
    EXPECT_EQ(p.pseudorange.status,ObservationStatus::UnsupportedSignal);
    o=observation();
    o.satellite.number=11;
    p=predict_gps_observation(*g.geometry,o,clock,c,
                              SignalHealth::Unknown,std::nullopt,10);
    EXPECT_EQ(p.range_rate.status,ObservationStatus::SatelliteMismatch);
}

/** @brief Compare broadcast adapter rows with the original physical equations. */
TEST(GpsObservation, BroadcastAdapterRegression) {
    const auto e=record();const auto c=corrections();
    const auto t=e.toe.add_ns(1234000000000LL);
    const auto solved=solve_gps_geometry(e,t,antenna());
    ASSERT_TRUE(solved.geometry);
    const auto& g=*solved.geometry;
    const auto p=predict_gps_observation(g,observation(),{42,-0.2},c,
        SignalHealth::Unknown,std::nullopt,10);
    ASSERT_TRUE(p.pseudorange.value && p.carrier_phase.value && p.range_rate.value && p.context);
    const double frac=t.difference_seconds(g.satellite.time)-g.transit_time_s;
    const double common=g.range_m+42-kSpeedOfLightMps*
        (g.satellite.clock_bias_s+g.satellite.clock_drift_sps*frac);
    EXPECT_NEAR(p.pseudorange.value->predicted,common+2.4+5+0.3+
        kSpeedOfLightMps*e.tgd_s,1e-8);
    EXPECT_NEAR(p.carrier_phase.value->predicted,common+2.4-5-0.2+
        10*kSpeedOfLightMps/1575420000.0,1e-8);
    EXPECT_NEAR(p.range_rate.value->predicted,g.range_rate_mps-0.2-
        kSpeedOfLightMps*g.satellite.clock_drift_sps*g.transmission_time_rate+
        0.001-0.004+0.003,1e-10);
    EXPECT_EQ(p.context->mode,ProductMode::Broadcast);
    EXPECT_EQ(p.context->antenna_reference,AntennaReference::BroadcastReferenceApc);
    EXPECT_TRUE(p.unspecified_path_corrections);
    const auto code_only=predict_gps_observation(g,observation(),{42},c,
        SignalHealth::Unknown,std::nullopt,10);
    EXPECT_TRUE(code_only.pseudorange.value);
    EXPECT_EQ(code_only.range_rate.status,ObservationStatus::MissingReceiverClockDrift);
}

}
}
