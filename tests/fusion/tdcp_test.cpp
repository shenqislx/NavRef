#include "gnss_test_fixture.hpp"
#include "navref/fusion/tdcp.hpp"
#include "navref/gnss/gim.hpp"
#include "navref/math/atlas.hpp"

#include <array>
#include <cmath>

namespace navref::gnss {
namespace {
using namespace test_fixture;

/**
 * @brief Build a synthetic phase-ready link request from exact forward carrier-phase prediction.
 * @param e Broadcast ephemeris record (GPS, Galileo, or BeiDou).
 * @param sig Tracking signal.
 * @param t_phys Physical reception GPST.
 * @param truth True antenna kinematics at t_phys.
 * @param rx_clock_m Receiver clock bias in metres.
 * @param ambiguity_cycles Constant integer ambiguity in cycles.
 * @param lock_time_s Carrier lock duration in seconds.
 * @param arc_id Continuous tracking arc identity.
 * @return Populated phase link request.
 */
EpochLinkRequest make_phase_request(
    const GpsBroadcastEphemeris& e, SignalId sig, GnssTime t_phys,
    const AntennaKinematics& truth, double rx_clock_m, double ambiguity_cycles,
    double lock_time_s, std::uint64_t arc_id) {
    const auto g = solve_gps_geometry(e, t_phys, truth);
    EXPECT_TRUE(g.geometry);
    auto r = code(sig);
    r.required = {false, true, false};
    r.observation.satellite = std::visit([](const auto& rec) { return rec.satellite; }, e);
    r.observation.tracking.half_cycle_resolved = true;
    r.observation.tracking.cycle_slip = false;
    r.observation.tracking.lock_time_s = lock_time_s;
    r.observation.tracking.arc_id = arc_id;
    const auto lam = wavelength_m(sig);
    EXPECT_TRUE(lam);
    const auto pred = predict_gps_observation(*g.geometry, r.observation, {rx_clock_m},
        corrections(), SignalHealth::Healthy, std::nullopt, ambiguity_cycles);
    EXPECT_TRUE(pred.carrier_phase.value);
    r.observation.carrier_phase_cycles.value = pred.carrier_phase.value->predicted / (*lam);
    r.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
    return r;
}

/**
 * @brief Verify multi-constellation (GPS+Galileo+BeiDou) nonlinear TDCP displacement,
 * mean velocity, covariance and RAWX +21 ms clock-reset continuity.
 */
TEST(Tdcp, MultiConstellationDisplacementAndClockResetContinuity) {
    const auto truth0 = receiver();
    const Eigen::Vector3d true_disp(-8.4, 11.7, 2.3);
    auto truth1 = truth0;
    truth1.position_ecef_m += true_disp;

    const auto t0 = at(150);
    const auto t1 = t0.add_ns(1000000000LL); /* Exactly 1.0 s physical step. */
    constexpr double clk0_m = -0.022 * kSpeedOfLightMps;
    /* Simulate a +21 ms RAWX clock reset plus +0.35 m oscillator drift between t0 and t1. */
    constexpr double reset_jump_m = 0.021 * kSpeedOfLightMps + 0.35;
    constexpr double clk1_m = clk0_m + reset_jump_m;

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> reqs0, reqs1;
    const auto rx_geo = atlas::ecef_to_geodetic(truth0.position_ecef_m);

    /* Select above-horizon (>12 deg) GPS, Galileo, and BeiDou satellites for genuine G+E+C geometry. */
    for (int i = 0; i < 32 && gps_records.size() < 4u; ++i) {
        auto e = broadcast_record();
        e.satellite.number = static_cast<decltype(e.satellite.number)>(i + 1);
        e.m0_rad += 0.91 * i;
        e.omega0_rad += 0.51 * i;
        e.source_line = static_cast<std::uint64_t>(i + 1);
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(rx_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) continue;
        gps_records.push_back(e);
        const double amb = 123456.0 + 1000.0 * i;
        reqs0.push_back(make_phase_request(e, SignalId::GpsL1Ca, t0, truth0, clk0_m, amb, 10.0, 1));
        reqs1.push_back(make_phase_request(e, SignalId::GpsL1Ca, t1, truth1, clk1_m, amb, 11.0, 1));
    }
    for (int i = 0; i < 36 && gal_records.size() < 4u; ++i) {
        const auto ep0 = at(0);
        const GalileoEphemeris e{{Constellation::Galileo, static_cast<std::uint16_t>(i + 1)},
            ep0, ep0, ep0.week_tow().week, static_cast<double>(ep0.week_tow().tow_ns) / 1e9,
            8.0e-5, 2.0e-12, 0.0, 1, 0.0, 0.0, 0.2 + 0.87 * i, 0.0, 5.0e-4, 0.0, 5440.6,
            0.0, 0.35 + 0.48 * i, 0.0, 0.96, 0.0, 0.7, 0.0, 0.0,
            517, 3.12, 0, -3.0e-9, -4.1e-9, 0.0, ep0, "gal", static_cast<std::uint64_t>(100 + i)};
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(rx_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) continue;
        gal_records.push_back(e);
        /* Constant Galileo ISB (+18.75 m) cancels identically in TDCP. */
        const double amb = 223456.0 + 1000.0 * i;
        reqs0.push_back(make_phase_request(e, SignalId::GalileoE1C, t0, truth0, clk0_m + 18.75, amb, 20.0, 2));
        reqs1.push_back(make_phase_request(e, SignalId::GalileoE1C, t1, truth1, clk1_m + 18.75, amb, 21.0, 2));
    }
    for (int i = 0; i < 30 && bds_records.size() < 4u; ++i) {
        const auto ep_bdt = at(0);
        const auto ep_gpst = ep_bdt.add_ns(kBdtToGpstOffsetNs);
        const BeidouEphemeris e{{Constellation::Beidou, static_cast<std::uint16_t>(19 + i)},
            ep_gpst, ep_gpst, ep_bdt.week_tow().week - kBdtWeekOffset,
            static_cast<double>(ep_bdt.week_tow().tow_ns) / 1e9,
            1.1e-4, 1.5e-12, 0.0, 1, 0.0, 0.0, 0.15 + 0.83 * i, 0.0, 1.0e-3, 0.0,
            5282.6, 0.0, 0.55 + 0.52 * i, 0.0, 0.96, 0.0, 0.5, 0.0, 0.0,
            2.0, 0, 3.5e-9, -2.0e-9, 1, 0.0, ep_gpst, "bds", static_cast<std::uint64_t>(200 + i)};
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(rx_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) continue;
        bds_records.push_back(e);
        /* Constant BeiDou ISB (-11.2 m) cancels identically in TDCP. */
        const double amb = 323456.0 + 1000.0 * i;
        reqs0.push_back(make_phase_request(e, SignalId::BeidouB1I, t0, truth0, clk0_m - 11.2, amb, 30.0, 3));
        reqs1.push_back(make_phase_request(e, SignalId::BeidouB1I, t1, truth1, clk1_m - 11.2, amb, 31.0, 3));
    }
    ASSERT_GE(gps_records.size(), 3u);
    ASSERT_GE(gal_records.size(), 3u);
    ASSERT_GE(bds_records.size(), 3u);

    EpochProductSelector sel(Oracle(gps_records, {}, gal_records, bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}), EpochProductPolicy{}, std::nullopt);
    auto seed0 = antenna_states(); seed0.precise.reset(); seed0.broadcast = truth0;
    auto seed1 = seed0;
    /* Perturb approximate current antenna position by 5 m to exercise nonlinear Gauss-Newton. */
    seed1.broadcast->position_ecef_m = truth1.position_ecef_m + Eigen::Vector3d(3.0, -3.5, 2.0);

    const auto s0 = sel.begin_epoch(t0, t0, seed0, reqs0);
    const auto s1 = sel.begin_epoch(t1, t1, seed1, reqs1);
    ASSERT_TRUE(s0.context && s1.context);

    const auto path = [](const EpochProductLink&) {
        return std::optional<PathCorrections>(corrections());
    };
    const auto res = fusion::solve_tdcp_displacement(*s0.context, *s1.context, path);
    ASSERT_EQ(res.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(res.solution);
    const auto& sol = *res.solution;
    EXPECT_LT((sol.displacement_ecef_m - true_disp).norm(), 1e-4);
    EXPECT_LT((sol.mean_velocity_ecef_mps - true_disp).norm(), 1e-4);
    EXPECT_NEAR(sol.clock_bias_change_m, reset_jump_m, 1e-4);
    EXPECT_DOUBLE_EQ(sol.dt_s, 1.0);
    EXPECT_EQ(sol.previous_reception_time, t0);
    EXPECT_EQ(sol.current_reception_time, t1);
    EXPECT_EQ(sol.frame, "WGS84");
    EXPECT_EQ(sol.clock_datum, "gps-galileo-beidou-broadcast-reference");
    EXPECT_EQ(sol.covariance.llt().info(), Eigen::Success);
    EXPECT_EQ(sol.irls_iterations, 0u);
    EXPECT_EQ(sol.downweighted_count, 0u);
}

/**
 * @brief Verify cycle-slip, arc-id, lock-time, ephemeris-handover QC and Huber-IRLS unflagged slip suppression.
 */
TEST(Tdcp, QualityControlExclusionsAndHuberSlipResilience) {
    const auto truth0 = receiver();
    const Eigen::Vector3d true_disp(5.0, -4.0, 0.5);
    auto truth1 = truth0;
    truth1.position_ecef_m += true_disp;
    const auto t0 = at(150);
    const auto t1 = t0.add_ns(1000000000LL);

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> reqs0, reqs1;
    const auto receiver_geo = atlas::ecef_to_geodetic(truth0.position_ecef_m);

    /* Generate >= 12 GPS+Galileo satellites above 12 deg elevation for strong geometry + QC cases. */
    for (int i = 0; i < 32; ++i) {
        auto e = broadcast_record();
        e.satellite.number = static_cast<decltype(e.satellite.number)>(i + 1);
        e.m0_rad += 0.91 * i;
        e.omega0_rad += 0.51 * i;
        e.source_line = static_cast<std::uint64_t>(i + 1);
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(receiver_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) {
            continue;
        }
        gps_records.push_back(e);
        const double amb = 50000.0 + 500.0 * i;
        reqs0.push_back(make_phase_request(e, SignalId::GpsL1Ca, t0, truth0, 100.0, amb, 30.0, 10));
        reqs1.push_back(make_phase_request(e, SignalId::GpsL1Ca, t1, truth1, 102.5, amb, 31.0, 10));
    }
    for (int i = 0; i < 36 && reqs0.size() < 14u; ++i) {
        const auto ep0 = at(0);
        const GalileoEphemeris e{{Constellation::Galileo, static_cast<std::uint16_t>(i + 1)},
            ep0, ep0, ep0.week_tow().week, static_cast<double>(ep0.week_tow().tow_ns) / 1e9,
            8.0e-5, 2.0e-12, 0.0, 1, 0.0, 0.0, 0.2 + 0.87 * i, 0.0, 5.0e-4, 0.0, 5440.6,
            0.0, 0.35 + 0.48 * i, 0.0, 0.96, 0.0, 0.7, 0.0, 0.0,
            517, 3.12, 0, -3.0e-9, -4.1e-9, 0.0, ep0, "gal", static_cast<std::uint64_t>(100 + i)};
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(receiver_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) {
            continue;
        }
        gal_records.push_back(e);
        const double amb = 90000.0 + 500.0 * i;
        reqs0.push_back(make_phase_request(e, SignalId::GalileoE1C, t0, truth0, 110.0, amb, 30.0, 10));
        reqs1.push_back(make_phase_request(e, SignalId::GalileoE1C, t1, truth1, 112.5, amb, 31.0, 10));
    }
    ASSERT_GE(reqs0.size(), 12u);

    /* Inject explicit QC faults on first 3 GPS satellites + an unflagged 5-cycle slip on index 3. */
    reqs1[0].observation.tracking.arc_id = 11;       /* ArcDiscontinuity */
    reqs1[1].observation.tracking.lock_time_s = 2.0; /* LockTimeReset (< 30.0 s) */
    auto swapped_eph = gps_records[2];
    swapped_eph.source_line = 999;
    swapped_eph.toe = t1;
    swapped_eph.toc = t1;
    swapped_eph.toe_s = static_cast<double>(t1.week_tow().tow_ns) / 1e9;
    swapped_eph.transmission_time = t1;
    gps_records.push_back(swapped_eph); /* Selected at t1 (age=0) -> EphemerisChanged vs t0! */

    /* Unflagged 5-cycle (~0.95 m) carrier-phase slip on satellite index 3. */
    *reqs1[3].observation.carrier_phase_cycles.value += 5.0;

    EpochProductSelector sel(Oracle(gps_records, {}, gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}), EpochProductPolicy{}, std::nullopt);
    auto seed0 = antenna_states(); seed0.precise.reset(); seed0.broadcast = truth0;
    auto seed1 = seed0; seed1.broadcast->position_ecef_m = truth1.position_ecef_m;

    const auto s0 = sel.begin_epoch(t0, t0, seed0, reqs0);
    const auto s1 = sel.begin_epoch(t1, t1, seed1, reqs1);
    ASSERT_TRUE(s0.context && s1.context);

    const auto path = [](const EpochProductLink&) {
        return std::optional<PathCorrections>(corrections());
    };

    /* 1. Plain L2 TDCP catches explicit QC exclusions but is biased by the unflagged 5-cycle slip. */
    const auto l2 = fusion::solve_tdcp_displacement(*s0.context, *s1.context, path);
    ASSERT_EQ(l2.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(l2.solution);
    const double l2_err = (l2.solution->displacement_ecef_m - true_disp).norm();
    EXPECT_GT(l2_err, 0.05);

    bool saw_arc = false, saw_lock = false, saw_eph = false;
    for (const auto& ex : l2.exclusions) {
        if (ex.reason == fusion::TdcpExclusionReason::ArcDiscontinuity) saw_arc = true;
        if (ex.reason == fusion::TdcpExclusionReason::LockTimeReset) saw_lock = true;
        if (ex.reason == fusion::TdcpExclusionReason::EphemerisChanged) saw_eph = true;
    }
    EXPECT_TRUE(saw_arc);
    EXPECT_TRUE(saw_lock);
    EXPECT_TRUE(saw_eph);

    /* 2. Huber-IRLS TDCP downweights the unflagged 5-cycle slip (>20x error reduction vs L2). */
    fusion::TdcpPolicy huber_policy;
    huber_policy.zenith_phase_diff_sigma_m = 0.005;
    huber_policy.robust.method = fusion::RobustWeighting::Huber;
    huber_policy.robust.huber_threshold = 2.0;
    huber_policy.robust.max_iterations = 15;
    huber_policy.robust.min_weight = 1e-6;
    const auto huber = fusion::solve_tdcp_displacement(*s0.context, *s1.context, path, huber_policy);
    ASSERT_EQ(huber.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(huber.solution);
    const double huber_err = (huber.solution->displacement_ecef_m - true_disp).norm();
    EXPECT_LT(huber_err, 0.05);
    EXPECT_LT(huber_err, 0.06 * l2_err);
    EXPECT_NEAR(huber.solution->clock_bias_change_m, 2.5, 0.04);
    EXPECT_GE(huber.solution->irls_iterations, 1u);
    EXPECT_EQ(huber.solution->downweighted_count, 1u);
    EXPECT_TRUE(huber.solution->irls_converged);

    /* 3. Invalid time step and invalid policy fail cleanly. */
    const auto same_epoch = fusion::solve_tdcp_displacement(*s0.context, *s0.context, path);
    EXPECT_EQ(same_epoch.status, fusion::TdcpStatus::InvalidTimeStep);
    fusion::TdcpPolicy bad_policy;
    bad_policy.min_dt_s = 0.0;
    EXPECT_FALSE(fusion::valid_tdcp_policy(bad_policy));
    EXPECT_EQ(fusion::solve_tdcp_displacement(*s0.context, *s1.context, path, bad_policy).status,
              fusion::TdcpStatus::InvalidInput);
}

/**
 * @brief Verify nonzero tropospheric, ionospheric (with -gamma_i scaling across L1/L5/B1I) and other_phase differences.
 */
TEST(Tdcp, NonzeroAtmosphericDifferencesAndMultiFrequencyScaling) {
    const auto truth0 = receiver();
    const Eigen::Vector3d true_disp(3.2, -6.1, 1.4);
    auto truth1 = truth0;
    truth1.position_ecef_m += true_disp;
    const auto t0 = at(150);
    const auto t1 = t0.add_ns(1000000000LL);
    const auto rx_geo = atlas::ecef_to_geodetic(truth0.position_ecef_m);

    const auto make_corr = [&](GnssTime epoch, SatelliteId sat) {
        PathCorrections c = corrections();
        const double scale = 1.0 + 0.1 * static_cast<double>(sat.number % 5);
        if (epoch == t1) {
            *c.troposphere_m += 0.08 * scale;
            *c.ionosphere_l1_m += 0.15 * scale;
            c.other_phase_m -= 0.03 * scale;
        }
        return c;
    };

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GpsCnavEphemeris> cnav_records;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> reqs0, reqs1;

    for (int i = 0; i < 32 && gps_records.size() < 6u; ++i) {
        auto e = broadcast_record();
        e.satellite.number = static_cast<decltype(e.satellite.number)>(i + 1);
        e.m0_rad += 0.91 * i;
        e.omega0_rad += 0.51 * i;
        e.source_line = static_cast<std::uint64_t>(i + 1);
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(rx_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) continue;
        gps_records.push_back(e);
        const SignalId sig = (gps_records.size() % 2 == 0) ? SignalId::GpsL5Q : SignalId::GpsL1Ca;
        const auto lam = wavelength_m(sig);
        ASSERT_TRUE(lam);
        const auto g1 = solve_gps_geometry(e, t1, truth1);
        ASSERT_TRUE(g1.geometry);
        auto r0 = code(sig); r0.required = {false, true, false}; r0.observation.satellite = e.satellite;
        r0.observation.tracking.half_cycle_resolved = true; r0.observation.tracking.cycle_slip = false;
        auto r1 = r0;
        const auto p0 = predict_gps_observation(*g0.geometry, r0.observation, {10.0},
            make_corr(t0, e.satellite), SignalHealth::Healthy, std::nullopt, 40000.0);
        const auto p1 = predict_gps_observation(*g1.geometry, r1.observation, {11.2},
            make_corr(t1, e.satellite), SignalHealth::Healthy, std::nullopt, 40000.0);
        ASSERT_TRUE(p0.carrier_phase.value && p1.carrier_phase.value);
        r0.observation.carrier_phase_cycles.value = p0.carrier_phase.value->predicted / (*lam);
        r0.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        r1.observation.carrier_phase_cycles.value = p1.carrier_phase.value->predicted / (*lam);
        r1.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        reqs0.push_back(r0);
        reqs1.push_back(r1);
    }
    for (int i = 0; i < 30 && bds_records.size() < 4u; ++i) {
        const auto ep_bdt = at(0);
        const auto ep_gpst = ep_bdt.add_ns(kBdtToGpstOffsetNs);
        const BeidouEphemeris e{{Constellation::Beidou, static_cast<std::uint16_t>(19 + i)},
            ep_gpst, ep_gpst, ep_bdt.week_tow().week - kBdtWeekOffset,
            static_cast<double>(ep_bdt.week_tow().tow_ns) / 1e9,
            1.1e-4, 1.5e-12, 0.0, 1, 0.0, 0.0, 0.15 + 0.83 * i, 0.0, 1.0e-3, 0.0,
            5282.6, 0.0, 0.55 + 0.52 * i, 0.0, 0.96, 0.0, 0.5, 0.0, 0.0,
            2.0, 0, 3.5e-9, -2.0e-9, 1, 0.0, ep_gpst, "bds", static_cast<std::uint64_t>(200 + i)};
        const auto g0 = solve_gps_geometry(e, t0, truth0);
        ASSERT_TRUE(g0.geometry);
        if (look_angles(rx_geo, g0.geometry->line_of_sight_ecef).elevation_rad < 0.22) continue;
        bds_records.push_back(e);
        const auto lam = wavelength_m(SignalId::BeidouB1I);
        ASSERT_TRUE(lam);
        const auto g1 = solve_gps_geometry(e, t1, truth1);
        ASSERT_TRUE(g1.geometry);
        auto r0 = code(SignalId::BeidouB1I); r0.required = {false, true, false}; r0.observation.satellite = e.satellite;
        r0.observation.tracking.half_cycle_resolved = true; r0.observation.tracking.cycle_slip = false;
        auto r1 = r0;
        const auto p0 = predict_gps_observation(*g0.geometry, r0.observation, {10.0},
            make_corr(t0, e.satellite), SignalHealth::Healthy, std::nullopt, 60000.0);
        const auto p1 = predict_gps_observation(*g1.geometry, r1.observation, {11.2},
            make_corr(t1, e.satellite), SignalHealth::Healthy, std::nullopt, 60000.0);
        ASSERT_TRUE(p0.carrier_phase.value && p1.carrier_phase.value);
        r0.observation.carrier_phase_cycles.value = p0.carrier_phase.value->predicted / (*lam);
        r0.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        r1.observation.carrier_phase_cycles.value = p1.carrier_phase.value->predicted / (*lam);
        r1.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        reqs0.push_back(r0);
        reqs1.push_back(r1);
    }

    EpochProductSelector sel(Oracle(gps_records, cnav_records, {}, bds_records),
        SignalBiasStore(cnav_records), EpochProductPolicy{}, std::nullopt);
    auto seed0 = antenna_states(); seed0.precise.reset(); seed0.broadcast = truth0;
    auto seed1 = seed0; seed1.broadcast->position_ecef_m = truth1.position_ecef_m;
    const auto s0 = sel.begin_epoch(t0, t0, seed0, reqs0);
    const auto s1 = sel.begin_epoch(t1, t1, seed1, reqs1);
    ASSERT_TRUE(s0.context && s1.context);

    /* Exact atmospheric differences recover displacement to < 0.1 mm. */
    const auto exact_path = [&](const EpochProductLink& link) -> std::optional<PathCorrections> {
        const auto& g = std::get<GpsSignalGeometry>(link.geometry);
        return make_corr(g.reception_time, link.request.observation.satellite);
    };
    const auto exact = fusion::solve_tdcp_displacement(*s0.context, *s1.context, exact_path);
    ASSERT_EQ(exact.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(exact.solution);
    EXPECT_LT((exact.solution->displacement_ecef_m - true_disp).norm(), 1e-4);
    EXPECT_NEAR(exact.solution->clock_bias_change_m, 1.2, 1e-4);

    /* Omitting the atmospheric change biases the solution significantly, confirming active differencing. */
    const auto frozen_path = [](const EpochProductLink&) {
        return std::optional<PathCorrections>(corrections());
    };
    const auto biased = fusion::solve_tdcp_displacement(*s0.context, *s1.context, frozen_path);
    ASSERT_EQ(biased.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(biased.solution);
    EXPECT_GT((biased.solution->displacement_ecef_m - true_disp).norm(), 0.05);
}

/**
 * @brief Verify Precise SP3+CLK TDCP displacement and explicit exclusion of PreciseClockDiscontinuity links.
 */
TEST(Tdcp, PreciseModeAndClockDiscontinuityExclusion) {
    const auto truth0 = receiver();
    const Eigen::Vector3d true_disp(2.5, -3.5, 1.2);
    auto truth1 = truth0;
    truth1.position_ecef_m += true_disp;
    const auto t0 = at(148);
    const auto t1 = at(152);

    /* Six above-horizon synthetic GPS satellites around receiver's local zenith. */
    const auto geo = atlas::ecef_to_geodetic(truth0.position_ecef_m);
    const Eigen::Matrix3d R_ne = atlas::rotation_ecef_to_ned(geo).transpose();
    const std::array<Eigen::Vector3d, 6> ned_dirs{{
        Eigen::Vector3d(0.6, 0.0, -0.8), Eigen::Vector3d(-0.6, 0.0, -0.8),
        Eigen::Vector3d(0.0, 0.6, -0.8), Eigen::Vector3d(0.0, -0.6, -0.8),
        Eigen::Vector3d(0.4, 0.4, -0.824621125), Eigen::Vector3d(-0.4, -0.4, -0.824621125)}};

    Sp3Data orbit{"sp3", "IGS20", "COD", 30, {}, {}, "FIT", {}};
    ClockData clk{"clk", false, {}, {}};
    BiasSinexData bia{};
    bia.source_id = "bia"; bia.agency = "COD"; bia.mode = BiasMode::Absolute; bia.time_system = "G";
    bia.gps_clock_reference = std::make_pair(std::string("C1W"), std::string("C2W"));

    std::vector<EpochLinkRequest> reqs0, reqs1;
    for (std::size_t i = 0; i < ned_dirs.size(); ++i) {
        const SatelliteId sat{Constellation::Gps, static_cast<std::uint16_t>(i + 1)};
        const Eigen::Vector3d pos = truth0.position_ecef_m + (R_ne * ned_dirs[i].normalized()) * 22000000.0;
        for (int j = 0; j <= 12; ++j) {
            const auto tj = at(j * 30);
            orbit.satellites[sat].push_back({tj, pos, false, false, false, "sp3"});
            if (i != 0) {
                clk.satellites[sat].push_back({tj, 2e-4, {}, "clk"});
            }
        }
        if (i == 0) {
            /* Sat 1 has a 2e-7 s (60 m) precise clock step at t = 150 s between t0=148 and t1=152,
             * so EpochProductSelector emits PreciseClockDiscontinuity at t1. */
            for (int sec = 140; sec <= 160; sec += 2) {
                clk.satellites[sat].push_back({at(sec), 2e-4 + (sec >= 150 ? 2e-7 : 0.0), {}, "clk"});
            }
        }
        for (auto rec : {osb("C1W", 0, {}, 3 * i + 1), osb("C2W", 0, {}, 3 * i + 2),
                         osb("C1C", 1.0, {}, 3 * i + 3)}) {
            rec.satellite = sat; rec.svn = "G" + std::to_string(100 + i);
            bia.records.push_back(rec);
        }
        auto r0 = code(SignalId::GpsL1Ca); r0.required = {false, true, false}; r0.observation.satellite = sat;
        r0.observation.tracking.half_cycle_resolved = true; r0.observation.tracking.cycle_slip = false;
        auto r1 = r0;
        const auto lam = wavelength_m(SignalId::GpsL1Ca);
        ASSERT_TRUE(lam);
        const double sv_clk0 = 2e-4;
        const double sv_clk1 = (i == 0) ? (2e-4 + 2e-7) : 2e-4;
        const double phi0 = static_range(pos, truth0.position_ecef_m) + 100.0 - kSpeedOfLightMps * sv_clk0 +
            2.4 - 5.0 + 0.3 + (*lam) * 10000.0;
        /* Add a 10 m clock step artifact on sat 1 to confirm it would poison L2 if not excluded. */
        const double phi1 = static_range(pos, truth1.position_ecef_m) + 103.0 - kSpeedOfLightMps * sv_clk1 +
            2.4 - 5.0 + 0.3 + (*lam) * 10000.0 + (i == 0 ? 10.0 : 0.0);
        r0.observation.carrier_phase_cycles.value = phi0 / (*lam);
        r0.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        r1.observation.carrier_phase_cycles.value = phi1 / (*lam);
        r1.observation.carrier_phase_cycles.status = MeasurementStatus::Valid;
        reqs0.push_back(r0);
        reqs1.push_back(r1);
    }

    PreciseInterpolationPolicy ip; ip.orbit_nodes = 9; ip.rotate_orbit_nodes = false;
    auto model = binding();
    model.orbit_reference = OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal = SignalId::GpsL1Ca;
    model.periodic_relativity = PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    PreciseProductBundle b{PreciseProducts({orbit}, {clk}, ip, {"test", false, datum()}),
        PreciseBiasStore(std::move(bia), {"test-if", {"clk"}, "C1W", "C2W", 0.2, "COD-test"}),
        model, {}};
    auto sel = selector(ProductMode::Precise, std::move(b));

    auto kin0 = antenna_states(); kin0.broadcast.reset(); kin0.precise = truth0;
    auto kin1 = kin0; kin1.precise = truth1;
    const auto s0 = sel.begin_epoch(t0, t0, kin0, reqs0);
    const auto s1 = sel.begin_epoch(t1, t1, kin1, reqs1);
    ASSERT_TRUE(s0.context && s1.context);
    ASSERT_EQ(s0.context->links().size(), 6u);
    ASSERT_EQ(s1.context->links().size(), 6u);

    const auto path = [](const EpochProductLink&) {
        return std::optional<PathCorrections>(corrections());
    };
    const auto res = fusion::solve_tdcp_displacement(*s0.context, *s1.context, path);
    ASSERT_EQ(res.status, fusion::TdcpStatus::Success);
    ASSERT_TRUE(res.solution);
    EXPECT_EQ(res.solution->mode, ProductMode::Precise);
    EXPECT_EQ(res.solution->frame, "IGS20");
    EXPECT_EQ(res.solution->clock_datum, "test-if");
    EXPECT_EQ(res.solution->rows.size(), 5u);
    EXPECT_LT((res.solution->displacement_ecef_m - true_disp).norm(), 1e-3);
    EXPECT_NEAR(res.solution->clock_bias_change_m, 3.0, 1e-3);

    bool saw_clk_disc = false;
    for (const auto& ex : res.exclusions) {
        if (ex.satellite.number == 1 && ex.reason == fusion::TdcpExclusionReason::ClockDiscontinuity) {
            saw_clk_disc = true;
        }
    }
    EXPECT_TRUE(saw_clk_disc);
}

}
}
