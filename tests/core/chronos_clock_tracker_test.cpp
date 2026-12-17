#include "navref/core/chronos_clock_tracker.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>
#include <vector>

namespace navref {
namespace {

/**
 * @brief Build a realistic baseline ChronosClockPolicy for synthetic tests.
 * @param nominal_rate Nominal oscillator rate in tick/s.
 * @return Valid ChronosClockPolicy.
 */
ChronosClockPolicy make_policy(double nominal_rate = 42726.6) {
    ChronosClockPolicy p;
    p.nominal_rate_ticks_per_s = nominal_rate;
    p.initial_bias_sigma_s = 0.1;
    p.initial_drift_sigma_sps = 1e-4;
    p.measurement_sigma_s = 3e-3;
    p.drift_random_walk_sps_per_sqrt_s = 1.5e-7;
    p.max_holdover_s = 600.0;
    return p;
}

/**
 * @brief Verify policy validation and Unresolved -> RelativeRateTracked -> PhysicalOffsetCalibrated lifecycle.
 */
TEST(ChronosClockTracker, PolicyValidationAndStatusLifecycle) {
    ChronosClockPolicy bad = make_policy(0.0);
    EXPECT_FALSE(valid_chronos_clock_policy(bad));
    EXPECT_THROW(ChronosClockTracker{bad}, std::invalid_argument);

    /* Thermal feedforward reference rate incompatible with nominal rate fails fast at construction. */
    ChronosClockPolicy bad_thermal = make_policy(42726.6);
    bad_thermal.thermal_feedforward = ThermalFeedforwardModel{25.0, 1000.0, -1.365};
    EXPECT_FALSE(valid_chronos_clock_policy(bad_thermal));
    EXPECT_THROW(ChronosClockTracker{bad_thermal}, std::invalid_argument);

    ChronosClockTracker tracker(make_policy(42726.6));
    EXPECT_FALSE(tracker.initialized());
    EXPECT_EQ(tracker.status(), ClockSyncStatus::Unresolved);
    EXPECT_FALSE(tracker.map_to_gpst(1000));
    EXPECT_FALSE(tracker.snapshot_mapper());

    const auto t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    const auto r0 = tracker.update({100000, t0});
    EXPECT_EQ(r0.status, ClockUpdateStatus::Initialized);
    EXPECT_EQ(r0.sync_status, ClockSyncStatus::RelativeRateTracked);
    EXPECT_TRUE(tracker.initialized());
    EXPECT_EQ(tracker.status(), ClockSyncStatus::RelativeRateTracked);

    /* Invalid physical offset is rejected without changing status. */
    EXPECT_FALSE(tracker.set_physical_offset({"", 0.203, 0.003}));
    EXPECT_FALSE(tracker.set_physical_offset({"cal", 0.203, -0.001}));
    EXPECT_EQ(tracker.status(), ClockSyncStatus::RelativeRateTracked);

    /* Valid physical offset upgrades status and adds exact offset + quadrature sigma. */
    ASSERT_TRUE(tracker.set_physical_offset({"tdcp-eskf-20261215", 0.203, 0.003}));
    EXPECT_EQ(tracker.status(), ClockSyncStatus::PhysicalOffsetCalibrated);
    const auto mapped = tracker.map_to_gpst(100000);
    ASSERT_TRUE(mapped);
    EXPECT_EQ(mapped->status, ClockSyncStatus::PhysicalOffsetCalibrated);
    EXPECT_EQ(mapped->anchor_time, t0);
    EXPECT_EQ(mapped->physical_time, t0.add_ns(203000000LL));
    EXPECT_NEAR(mapped->sigma_s, std::hypot(0.1, 0.003), 1e-12);
    EXPECT_TRUE(mapped->within_holdover_limit);

    /* Clearing calibration cleanly downgrades back to RelativeRateTracked. */
    tracker.clear_physical_offset();
    EXPECT_EQ(tracker.status(), ClockSyncStatus::RelativeRateTracked);
    const auto downgraded = tracker.map_to_gpst(100000);
    ASSERT_TRUE(downgraded);
    EXPECT_EQ(downgraded->anchor_time, t0);
    EXPECT_EQ(downgraded->physical_time, t0);
}

/**
 * @brief Verify exact drift tracking, holdover forecast accuracy, and snapshot_mapper agreement on a synthetic drifting clock.
 */
TEST(ChronosClockTracker, TracksConstantDriftAndMapsAccurately) {
    constexpr double r_nom = 42726.0;
    constexpr double true_drift_ppm = 45.0; /* True rate slower by 45 ppm -> dt/dtau = 1 + 45e-6. */
    constexpr double r_true = r_nom / (1.0 + true_drift_ppm * 1e-6);
    const auto t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    constexpr std::int64_t s0 = 5000000LL;

    auto policy = make_policy(r_nom);
    policy.measurement_sigma_s = 1e-3;
    ChronosClockTracker tracker(policy);

    for (int sec = 0; sec <= 120; ++sec) {
        const auto s = s0 + static_cast<std::int64_t>(std::llround(sec * r_true));
        const auto t = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond);
        const auto r = tracker.update({s, t});
        EXPECT_TRUE(r.status == ClockUpdateStatus::Initialized || r.status == ClockUpdateStatus::Updated);
    }
    EXPECT_NEAR(tracker.residual_drift_sps() * 1e6, true_drift_ppm, 0.25);

    /* Holdover forecast 300 s ahead matches truth within 0.2 ms and stays inside holdover limit. */
    const auto s_future = s0 + static_cast<std::int64_t>(std::llround(420.0 * r_true));
    const auto t_future_true = t0.add_ns(420LL * kNanosecondsPerSecond);
    const auto mapped = tracker.map_to_gpst(s_future);
    ASSERT_TRUE(mapped);
    EXPECT_LT(std::abs(mapped->anchor_time.difference_seconds(t_future_true)), 2e-4);
    EXPECT_TRUE(mapped->within_holdover_limit);
    EXPECT_NEAR(mapped->holdover_s, 300.0, 0.5);

    /* Exceeding max_holdover_s flags within_holdover_limit == false. */
    const auto s_far = s0 + static_cast<std::int64_t>(std::llround(900.0 * r_true));
    const auto mapped_far = tracker.map_to_gpst(s_far);
    ASSERT_TRUE(mapped_far);
    EXPECT_FALSE(mapped_far->within_holdover_limit);

    /* Snapshot affine mapper matches map_to_gpst to within a few nanoseconds locally. */
    ASSERT_TRUE(tracker.set_physical_offset({"cal", 0.200, 0.002}));
    const auto mapper = tracker.snapshot_mapper();
    ASSERT_TRUE(mapper);
    const auto s_local = s0 + static_cast<std::int64_t>(std::llround(130.0 * r_true));
    const auto m_tracker = tracker.map_to_gpst(s_local);
    ASSERT_TRUE(m_tracker);
    EXPECT_LE(std::abs(mapper->map_to_gpst(s_local).difference_ns(m_tracker->physical_time)), 5);
}

/**
 * @brief Verify BiasOnly reset absorbs a +21 ms RAWX clock jump while preserving estimated oscillator drift.
 */
TEST(ChronosClockTracker, BiasOnlyResetPreservesDriftAcrossClockJump) {
    constexpr double r_nom = 42726.0;
    constexpr double true_drift_ppm = -35.0;
    constexpr double r_true = r_nom / (1.0 + true_drift_ppm * 1e-6);
    const auto t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    constexpr std::int64_t s0 = 1000000LL;

    auto policy = make_policy(r_nom);
    policy.measurement_sigma_s = 1e-3;
    policy.reset_mode = ClockResetMode::BiasOnly;
    policy.max_innovation_sigma = 5.0; /* Must be bypassed on explicit clock reset! */
    ChronosClockTracker tracker(policy);

    for (int sec = 0; sec <= 100; ++sec) {
        const auto s = s0 + static_cast<std::int64_t>(std::llround(sec * r_true));
        const auto t = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond);
        const auto r = tracker.update({s, t});
        ASSERT_TRUE(r.status == ClockUpdateStatus::Initialized || r.status == ClockUpdateStatus::Updated);
    }
    const double drift_before = tracker.residual_drift_sps();

    /* Inject +21 ms clock jump at sec = 101 with receiver_clock_reset = true. */
    const std::int64_t jump_ns = 21000000LL;
    for (int sec = 101; sec <= 110; ++sec) {
        const auto s = s0 + static_cast<std::int64_t>(std::llround(sec * r_true));
        const auto t = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond + jump_ns);
        const auto r = tracker.update({s, t, std::nullopt, sec == 101});
        ASSERT_EQ(r.status, ClockUpdateStatus::Updated);
    }
    EXPECT_EQ(tracker.segment_id(), 1u);
    EXPECT_EQ(tracker.bias_reset_count(), 1u);
    /* Drift estimate stays preserved across the +21 ms jump. */
    EXPECT_NEAR(tracker.residual_drift_sps() * 1e6, drift_before * 1e6, 0.5);

    /* Post-reset mapping accurately reflects the +21 ms shifted anchor domain. */
    const auto s_check = s0 + static_cast<std::int64_t>(std::llround(110.0 * r_true));
    const auto t_check = t0.add_ns(110LL * kNanosecondsPerSecond + jump_ns);
    const auto mapped = tracker.map_to_gpst(s_check);
    ASSERT_TRUE(mapped);
    EXPECT_LT(std::abs(mapped->anchor_time.difference_seconds(t_check)), 5e-4);

    /* Reject an unflagged +50 ms outlier via max_innovation_sigma without mutating state. */
    const double bias_saved = tracker.bias_s();
    const auto s_bad = s0 + static_cast<std::int64_t>(std::llround(111.0 * r_true));
    const auto t_bad = t0.add_ns(111LL * kNanosecondsPerSecond + jump_ns + 50000000LL);
    const auto rejected = tracker.update({s_bad, t_bad});
    EXPECT_EQ(rejected.status, ClockUpdateStatus::InnovationRejected);
    EXPECT_DOUBLE_EQ(tracker.bias_s(), bias_saved);

    /* Non-monotonic tick is rejected cleanly while preserving state in the returned result. */
    const auto r_nonmono = tracker.update({s_check, t_check});
    EXPECT_EQ(r_nonmono.status, ClockUpdateStatus::NonMonotonicTick);
    EXPECT_DOUBLE_EQ(r_nonmono.bias_s, tracker.bias_s());
    EXPECT_DOUBLE_EQ(r_nonmono.residual_drift_sps, tracker.residual_drift_sps());
    EXPECT_TRUE(r_nonmono.covariance.isApprox(tracker.covariance()));

    /* Verify ClockResetMode::FullReset sets exact R (no double-counting) and reports jump without fake NIS. */
    auto full_policy = make_policy(r_nom);
    full_policy.initial_bias_sigma_s = 1e-3; /* Intentionally smaller than measurement_sigma_s = 3e-3. */
    full_policy.measurement_sigma_s = 3e-3;
    full_policy.reset_mode = ClockResetMode::FullReset;
    ChronosClockTracker full_tracker(full_policy);
    for (int sec = 0; sec <= 50; ++sec) {
        const auto s = s0 + static_cast<std::int64_t>(std::llround(sec * r_true));
        const auto t = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond);
        ASSERT_TRUE(full_tracker.update({s, t}).status != ClockUpdateStatus::InvalidInput);
    }
    EXPECT_NEAR(full_tracker.residual_drift_sps() * 1e6, true_drift_ppm, 3.0);
    const auto s_rst = s0 + static_cast<std::int64_t>(std::llround(51.0 * r_true));
    const auto t_rst = t0.add_ns(51LL * kNanosecondsPerSecond + jump_ns);
    const auto r_full = full_tracker.update({s_rst, t_rst, std::nullopt, true});
    ASSERT_EQ(r_full.status, ClockUpdateStatus::Updated);
    EXPECT_DOUBLE_EQ(full_tracker.residual_drift_sps(), 0.0);
    EXPECT_DOUBLE_EQ(full_tracker.covariance()(0, 0), 3e-3 * 3e-3);
    EXPECT_DOUBLE_EQ(full_tracker.covariance()(0, 1), 0.0);
    EXPECT_DOUBLE_EQ(full_tracker.covariance()(1, 1),
                     full_policy.initial_drift_sigma_sps * full_policy.initial_drift_sigma_sps);
    ASSERT_TRUE(r_full.innovation_s);
    EXPECT_NEAR(*r_full.innovation_s, 0.021, 1e-3);
    EXPECT_FALSE(r_full.nis);
    EXPECT_EQ(full_tracker.segment_id(), 1u);

    /* Verify ClockResetMode::Reject leaves state untouched and returns preserved state on reset. */
    auto rej_policy = make_policy(r_nom);
    rej_policy.reset_mode = ClockResetMode::Reject;
    ChronosClockTracker rej_tracker(rej_policy);
    ASSERT_EQ(rej_tracker.update({s0, t0}).status, ClockUpdateStatus::Initialized);
    const auto r_rej = rej_tracker.update(
        {s0 + static_cast<std::int64_t>(std::llround(r_nom)), t0.add_ns(kNanosecondsPerSecond),
         std::nullopt, true});
    EXPECT_EQ(r_rej.status, ClockUpdateStatus::ResetRejected);
    EXPECT_EQ(rej_tracker.segment_id(), 0u);
    EXPECT_DOUBLE_EQ(r_rej.bias_s, rej_tracker.bias_s());
    EXPECT_TRUE(r_rej.covariance.isApprox(rej_tracker.covariance()));
}

/**
 * @brief Verify linear thermal feedforward cuts 300 s cold-start holdover error by >5x across a 10 C warm-up.
 */
TEST(ChronosClockTracker, ThermalFeedforwardImprovesColdStartHoldover) {
    constexpr double r_ref = 42726.6;
    constexpr double t_ref_c = 25.0;
    constexpr double slope_tps_per_c = -1.365; /* Empirical F9K thermal slope (~-31.9 ppm/C). */
    const auto t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    constexpr std::int64_t s0 = 2000000LL;

    auto policy_plain = make_policy(r_ref);
    auto policy_thermal = make_policy(r_ref);
    policy_thermal.thermal_feedforward = ThermalFeedforwardModel{t_ref_c, r_ref, slope_tps_per_c};

    ChronosClockTracker plain(policy_plain);
    ChronosClockTracker thermal(policy_thermal);

    /* Simulate a 600 s cold-start ramp from 15 C to 25 C (0.01667 C/s) with +2 ppm residual offset. */
    double tick_acc = static_cast<double>(s0);
    std::vector<ClockAnchor> trace;
    for (int sec = 0; sec <= 600; ++sec) {
        const double temp_c = 15.0 + 10.0 * (static_cast<double>(sec) / 600.0);
        const auto t = t0.add_ns(static_cast<std::int64_t>(sec) * kNanosecondsPerSecond);
        trace.push_back({static_cast<std::int64_t>(std::llround(tick_acc)), t, temp_c, false});
        const double r_inst = (r_ref + slope_tps_per_c * (temp_c - t_ref_c)) * (1.0 - 2e-6);
        tick_acc += r_inst;
    }

    /* Update both trackers on [0, 300] s, then hold over open-loop to 600 s (300 s holdover). */
    for (int sec = 0; sec <= 300; ++sec) {
        EXPECT_TRUE(plain.update(trace[sec]).status != ClockUpdateStatus::InvalidInput);
        EXPECT_TRUE(thermal.update(trace[sec]).status != ClockUpdateStatus::InvalidInput);
    }
    const auto& end = trace[600];
    const auto m_plain = plain.map_to_gpst(end.unwrapped_tick, end.temperature_c);
    const auto m_thermal = thermal.map_to_gpst(end.unwrapped_tick, end.temperature_c);
    ASSERT_TRUE(m_plain && m_thermal);
    const double err_plain_ms = std::abs(m_plain->anchor_time.difference_seconds(end.anchor_gpst)) * 1e3;
    const double err_thermal_ms = std::abs(m_thermal->anchor_time.difference_seconds(end.anchor_gpst)) * 1e3;
    EXPECT_GT(err_plain_ms, 10.0);
    EXPECT_LT(err_thermal_ms, 1.5);
    EXPECT_LT(err_thermal_ms, 0.15 * err_plain_ms);

    /* InnovationRejected must NOT leak the rejected anchor's temperature into feedforward_drift_sps. */
    auto gated_policy = policy_thermal;
    gated_policy.max_innovation_sigma = 5.0;
    ChronosClockTracker gated(gated_policy);
    ASSERT_EQ(gated.update(trace[0]).status, ClockUpdateStatus::Initialized);
    const auto r_ok = gated.update(trace[1]);
    ASSERT_EQ(r_ok.status, ClockUpdateStatus::Updated);
    ClockAnchor outlier = trace[2];
    outlier.anchor_gpst = outlier.anchor_gpst.add_ns(100000000LL);
    outlier.temperature_c = 45.0; /* Drastically different temperature on rejected outlier. */
    const auto r_rej = gated.update(outlier);
    EXPECT_EQ(r_rej.status, ClockUpdateStatus::InnovationRejected);
    EXPECT_DOUBLE_EQ(r_rej.feedforward_drift_sps, r_ok.feedforward_drift_sps);
}

/**
 * @brief Verify multi-anchor averaging cancels alternating wire-order scheduling jitter.
 */
TEST(ChronosClockTracker, MultiAnchorAveragingCancelsAlternatingJitter) {
    constexpr double r_nom = 42726.0;
    const auto t0 = GnssTime::from_week_tow(2449, 200000000000000LL);
    ChronosClockTracker tracker(make_policy(r_nom));

    for (int sec = 0; sec < 20; ++sec) {
        std::vector<ClockAnchor> batch;
        for (int k = 0; k < 10; ++k) {
            const double t_s = static_cast<double>(sec) + 0.1 * static_cast<double>(k);
            /* Exact +/- 10 ms alternating jitter cancels cleanly across an even 10-anchor batch. */
            const double jitter_s = (k % 2 == 0) ? 0.010 : -0.010;
            const auto tick = static_cast<std::int64_t>(std::llround(t_s * r_nom));
            const auto gpst = t0.add_ns(static_cast<std::int64_t>(std::llround((t_s + jitter_s) * 1e9)));
            batch.push_back({tick, gpst, 25.0, false});
        }
        const auto res = tracker.update_averaged(batch, 2e-3);
        ASSERT_TRUE(res.status == ClockUpdateStatus::Initialized || res.status == ClockUpdateStatus::Updated);
        if (sec >= 1) {
            ASSERT_TRUE(res.innovation_s);
            EXPECT_LT(std::abs(*res.innovation_s), 1e-4);
        }
    }
    EXPECT_LT(std::abs(tracker.bias_s()), 1e-4);

    /* Overlapping batch whose first tick is <= previous last tick is rejected as NonMonotonicTick. */
    const auto overlap_tick_0 = static_cast<std::int64_t>(std::llround(19.5 * r_nom));
    const auto overlap_tick_1 = static_cast<std::int64_t>(std::llround(20.5 * r_nom));
    const auto r_overlap = tracker.update_averaged({
        {overlap_tick_0, t0.add_ns(19500000000LL), 25.0, false},
        {overlap_tick_1, t0.add_ns(20500000000LL), 25.0, false},
    });
    EXPECT_EQ(r_overlap.status, ClockUpdateStatus::NonMonotonicTick);

    /* Batch with an internal receiver clock reset after the first element is rejected as InvalidInput. */
    const auto next_tick_0 = static_cast<std::int64_t>(std::llround(20.1 * r_nom));
    const auto next_tick_1 = static_cast<std::int64_t>(std::llround(20.2 * r_nom));
    const auto r_internal_rst = tracker.update_averaged({
        {next_tick_0, t0.add_ns(20100000000LL), 25.0, false},
        {next_tick_1, t0.add_ns(20200000000LL), 25.0, true},
    });
    EXPECT_EQ(r_internal_rst.status, ClockUpdateStatus::InvalidInput);
}

}
}
