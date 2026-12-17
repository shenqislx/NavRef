#include "navref/core/chronos_clock_tracker.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace navref {
namespace {

constexpr std::int64_t kExactDoubleIntegerLimit = 9007199254740992LL;

/**
 * @brief Safely compute signed tick difference without signed integer overflow.
 * @param a Later tick.
 * @param b Earlier tick.
 * @return Exact difference in double if within safe integer range, else nullopt.
 */
std::optional<double> safe_tick_diff(std::int64_t a, std::int64_t b) noexcept {
    constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    if ((b > 0 && a < kMin + b) || (b < 0 && a > kMax + b)) {
        return std::nullopt;
    }
    const std::int64_t diff = a - b;
    if (diff < -kExactDoubleIntegerLimit || diff > kExactDoubleIntegerLimit) {
        return std::nullopt;
    }
    return static_cast<double>(diff);
}

/**
 * @brief Convert a finite seconds offset to integer nanoseconds with overflow checking.
 * @param seconds Offset in seconds.
 * @return Rounded nanoseconds or nullopt if nonfinite or out of safe range.
 */
std::optional<std::int64_t> seconds_to_ns(double seconds) noexcept {
    if (!std::isfinite(seconds)) {
        return std::nullopt;
    }
    const double ns_d = std::round(seconds * static_cast<double>(kNanosecondsPerSecond));
    if (!std::isfinite(ns_d) ||
        std::abs(ns_d) > static_cast<double>(std::numeric_limits<std::int64_t>::max() / 2)) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(ns_d);
}

}

/**
 * @brief Validate a thermal feedforward clock model.
 * @param model Linear thermal rate model.
 * @return True if reference rate is positive finite and temperature/slope are finite.
 */
bool valid_thermal_feedforward(const ThermalFeedforwardModel& model) noexcept {
    return std::isfinite(model.reference_temperature_c) &&
           std::isfinite(model.reference_rate_ticks_per_s) &&
           model.reference_rate_ticks_per_s > 0.0 &&
           std::isfinite(model.rate_slope_ticks_per_s_per_c);
}

/**
 * @brief Validate an explicit physical time-offset calibration record.
 * @param calibration Physical offset and uncertainty metadata.
 * @return True if source_id is nonempty, offset is finite and sigma is finite nonnegative.
 */
bool valid_physical_offset_calibration(const PhysicalOffsetCalibration& calibration) noexcept {
    return !calibration.source_id.empty() &&
           std::isfinite(calibration.offset_s) &&
           std::isfinite(calibration.sigma_s) && calibration.sigma_s >= 0.0;
}

/**
 * @brief Validate a ChronosClockTracker policy.
 * @param policy Tracker configuration.
 * @return True if all rates, sigmas, reset options and optional models are valid.
 */
bool valid_chronos_clock_policy(const ChronosClockPolicy& policy) noexcept {
    const bool valid_rate = std::isfinite(policy.nominal_rate_ticks_per_s) &&
                            policy.nominal_rate_ticks_per_s > 0.0;
    const bool valid_reset = policy.reset_mode == ClockResetMode::BiasOnly ||
                             policy.reset_mode == ClockResetMode::FullReset ||
                             policy.reset_mode == ClockResetMode::Reject;
    const bool valid_gate = !policy.max_innovation_sigma ||
                            (std::isfinite(*policy.max_innovation_sigma) &&
                             *policy.max_innovation_sigma > 0.0);
    const bool valid_thermal =
        !policy.thermal_feedforward ||
        (valid_thermal_feedforward(*policy.thermal_feedforward) && valid_rate &&
         policy.thermal_feedforward->reference_rate_ticks_per_s >
             0.5 * policy.nominal_rate_ticks_per_s &&
         policy.thermal_feedforward->reference_rate_ticks_per_s <
             2.0 * policy.nominal_rate_ticks_per_s);
    return valid_rate && valid_reset && valid_gate && valid_thermal &&
           std::isfinite(policy.initial_bias_sigma_s) && policy.initial_bias_sigma_s > 0.0 &&
           std::isfinite(policy.initial_drift_sigma_sps) && policy.initial_drift_sigma_sps > 0.0 &&
           std::isfinite(policy.measurement_sigma_s) && policy.measurement_sigma_s > 0.0 &&
           std::isfinite(policy.drift_random_walk_sps_per_sqrt_s) &&
           policy.drift_random_walk_sps_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.bias_random_walk_s_per_sqrt_s) &&
           policy.bias_random_walk_s_per_sqrt_s >= 0.0 &&
           std::isfinite(policy.warmup_duration_s) && policy.warmup_duration_s >= 0.0 &&
           std::isfinite(policy.warmup_q_multiplier) && policy.warmup_q_multiplier >= 1.0 &&
           std::isfinite(policy.reset_bias_sigma_s) && policy.reset_bias_sigma_s > 0.0 &&
           std::isfinite(policy.max_holdover_s) && policy.max_holdover_s > 0.0;
}

/**
 * @brief Construct an uninitialized Chronos clock tracker.
 * @param policy Validated clock tracker policy.
 * @throws std::invalid_argument If policy fails valid_chronos_clock_policy.
 */
ChronosClockTracker::ChronosClockTracker(ChronosClockPolicy policy)
    : policy_(std::move(policy)) {
    if (!valid_chronos_clock_policy(policy_)) {
        throw std::invalid_argument("Invalid ChronosClockTracker policy");
    }
}

/**
 * @brief Compute dimensionless thermal feedforward drift d_ff = r_nom / r(T) - 1.
 * @param temperature_c Optional sensor temperature in degC.
 * @return Dimensionless drift in s/s, or 0.0 if feedforward is disabled or temperature unavailable.
 */
double ChronosClockTracker::feedforward_drift(
    std::optional<double> temperature_c) const noexcept {
    if (!policy_.thermal_feedforward || !temperature_c || !std::isfinite(*temperature_c)) {
        return 0.0;
    }
    const auto& m = *policy_.thermal_feedforward;
    const double r_t = m.reference_rate_ticks_per_s +
        m.rate_slope_ticks_per_s_per_c * (*temperature_c - m.reference_temperature_c);
    if (!std::isfinite(r_t) || r_t <= 0.5 * policy_.nominal_rate_ticks_per_s ||
        r_t >= 2.0 * policy_.nominal_rate_ticks_per_s) {
        return 0.0;
    }
    return (policy_.nominal_rate_ticks_per_s / r_t) - 1.0;
}

/**
 * @brief Populate result fields from the tracker's currently active state without mutating state.
 * @param out Update result to populate.
 */
void ChronosClockTracker::populate_current_state(ClockUpdateResult& out) const noexcept {
    out.sync_status = status();
    out.segment_id = segment_id_;
    if (!initialized_) {
        return;
    }
    const double d_ff = feedforward_drift(last_temperature_c_);
    out.bias_s = state_(0);
    out.residual_drift_sps = state_(1);
    out.feedforward_drift_sps = d_ff;
    out.total_drift_sps = d_ff + state_(1);
    out.covariance = covariance_;
}

/**
 * @brief Process one effective anchor observation (single or averaged).
 * @param tick_offset_from_origin Mean tick offset relative to origin_tick_ (or relative to last_tick_int before init).
 * @param anchor_gpst Effective physical anchor GPST.
 * @param last_tick_int Latest integer tick in the anchor (for strict monotonicity).
 * @param temperature_c Optional mean sensor temperature in degC.
 * @param receiver_clock_reset True if a receiver clock reset occurred since the previous update.
 * @param measurement_sigma_s Optional per-update measurement sigma in seconds.
 * @return Update result and posterior diagnostics.
 */
ClockUpdateResult ChronosClockTracker::process_effective_anchor(
    double tick_offset_from_origin, GnssTime anchor_gpst, std::int64_t last_tick_int,
    std::optional<double> temperature_c, bool receiver_clock_reset,
    std::optional<double> measurement_sigma_s) {
    ClockUpdateResult out;
    populate_current_state(out);

    if (temperature_c && !std::isfinite(*temperature_c)) {
        return out;
    }
    const double meas_sigma = measurement_sigma_s.value_or(policy_.measurement_sigma_s);
    if (!std::isfinite(meas_sigma) || meas_sigma <= 0.0) {
        return out;
    }

    if (!initialized_) {
        if (!std::isfinite(tick_offset_from_origin)) {
            return out;
        }
        const auto rounded_offset = static_cast<std::int64_t>(std::llround(tick_offset_from_origin));
        origin_tick_ = last_tick_int + rounded_offset;
        origin_time_ = anchor_gpst;
        last_tick_int_ = last_tick_int;
        const double fractional_ticks = tick_offset_from_origin - static_cast<double>(rounded_offset);
        last_tau_s_ = fractional_ticks / policy_.nominal_rate_ticks_per_s;
        last_temperature_c_ = temperature_c;
        state_ = Eigen::Vector2d(-last_tau_s_, 0.0);
        covariance_ = Eigen::Matrix2d::Zero();
        covariance_(0, 0) = policy_.initial_bias_sigma_s * policy_.initial_bias_sigma_s;
        covariance_(1, 1) = policy_.initial_drift_sigma_sps * policy_.initial_drift_sigma_sps;
        initialized_ = true;
        segment_id_ = 0;
        update_count_ = 1;
        out.status = ClockUpdateStatus::Initialized;
        populate_current_state(out);
        return out;
    }

    if (last_tick_int <= last_tick_int_) {
        out.status = ClockUpdateStatus::NonMonotonicTick;
        return out;
    }
    const double tau_k = tick_offset_from_origin / policy_.nominal_rate_ticks_per_s;
    const double dtau = tau_k - last_tau_s_;
    if (!std::isfinite(tau_k) || !std::isfinite(dtau) || dtau <= 0.0) {
        out.status = ClockUpdateStatus::NonMonotonicTick;
        return out;
    }

    double t_rel_s = 0.0;
    try {
        t_rel_s = anchor_gpst.difference_seconds(origin_time_);
    } catch (const std::overflow_error&) {
        out.status = ClockUpdateStatus::NumericalFailure;
        return out;
    }
    const double z_k = t_rel_s - tau_k;
    if (!std::isfinite(z_k)) {
        out.status = ClockUpdateStatus::NumericalFailure;
        return out;
    }

    if (receiver_clock_reset && policy_.reset_mode == ClockResetMode::Reject) {
        out.status = ClockUpdateStatus::ResetRejected;
        return out;
    }

    /* Evaluate mean temperature over [last_tau, tau_k] for thermal feedforward. */
    std::optional<double> avg_temp = temperature_c;
    if (temperature_c && last_temperature_c_) {
        avg_temp = 0.5 * (*temperature_c + *last_temperature_c_);
    } else if (!temperature_c) {
        avg_temp = last_temperature_c_;
    }
    const double d_ff = feedforward_drift(avg_temp);

    /* State prediction: b_{k|k-1} = b_{k-1} + (d_ff + d_{k-1}) * dtau, d_{k|k-1} = d_{k-1}. */
    Eigen::Vector2d x_pred(state_(0) + (d_ff + state_(1)) * dtau, state_(1));
    Eigen::Matrix2d F;
    F << 1.0, dtau,
         0.0, 1.0;
    const double q_mult = (tau_k < policy_.warmup_duration_s) ? policy_.warmup_q_multiplier : 1.0;
    const double qd = q_mult * policy_.drift_random_walk_sps_per_sqrt_s *
                      policy_.drift_random_walk_sps_per_sqrt_s;
    const double qb = q_mult * policy_.bias_random_walk_s_per_sqrt_s *
                      policy_.bias_random_walk_s_per_sqrt_s;
    Eigen::Matrix2d Q;
    Q << qd * (dtau * dtau * dtau / 3.0) + qb * dtau, qd * (dtau * dtau / 2.0),
         qd * (dtau * dtau / 2.0),                     qd * dtau;
    Eigen::Matrix2d P_pred = F * covariance_ * F.transpose() + Q;

    std::uint64_t next_segment = segment_id_;
    std::size_t next_resets = bias_reset_count_;
    const double R = meas_sigma * meas_sigma;
    Eigen::Vector2d x_post = Eigen::Vector2d::Zero();
    Eigen::Matrix2d P_post = Eigen::Matrix2d::Zero();

    if (receiver_clock_reset && policy_.reset_mode == ClockResetMode::FullReset) {
        /* Re-anchor directly to z_k with observation variance R and fresh drift prior (no double-counting). */
        const double pre_reset_innov = z_k - x_pred(0);
        if (!std::isfinite(pre_reset_innov) || !std::isfinite(R) || R <= 0.0) {
            out.status = ClockUpdateStatus::NumericalFailure;
            return out;
        }
        ++next_segment;
        ++next_resets;
        x_post = Eigen::Vector2d(z_k, 0.0);
        P_post(0, 0) = R;
        P_post(1, 1) = policy_.initial_drift_sigma_sps * policy_.initial_drift_sigma_sps;
        out.innovation_s = pre_reset_innov;
    } else {
        if (receiver_clock_reset) {
            ++next_segment;
            ++next_resets;
            P_pred(0, 0) += policy_.reset_bias_sigma_s * policy_.reset_bias_sigma_s;
            P_pred(0, 1) = 0.0;
            P_pred(1, 0) = 0.0;
        }

        const double innov = z_k - x_pred(0);
        const double S = P_pred(0, 0) + R;
        if (!std::isfinite(innov) || !std::isfinite(S) || S <= 0.0) {
            out.status = ClockUpdateStatus::NumericalFailure;
            return out;
        }
        const double nis = (innov * innov) / S;
        out.innovation_s = innov;
        out.nis = nis;

        /* Innovation gate applies to normal updates (bypassed on explicit receiver clock resets). */
        if (!receiver_clock_reset && policy_.max_innovation_sigma) {
            const double limit2 = (*policy_.max_innovation_sigma) * (*policy_.max_innovation_sigma);
            if (nis > limit2) {
                out.status = ClockUpdateStatus::InnovationRejected;
                populate_current_state(out);
                return out;
            }
        }

        /* Scalar measurement H = [1, 0], Joseph-form covariance update. */
        const Eigen::Vector2d K(P_pred(0, 0) / S, P_pred(1, 0) / S);
        x_post = x_pred + K * innov;
        Eigen::Matrix2d I_KH;
        I_KH << 1.0 - K(0), 0.0,
                -K(1),      1.0;
        P_post = I_KH * P_pred * I_KH.transpose() + (K * K.transpose()) * R;
        P_post = 0.5 * (P_post + P_post.transpose());
    }

    if (!x_post.allFinite() || !P_post.allFinite() || P_post(0, 0) <= 0.0 || P_post(1, 1) < 0.0) {
        out.status = ClockUpdateStatus::NumericalFailure;
        return out;
    }

    state_ = x_post;
    covariance_ = P_post;
    last_tick_int_ = last_tick_int;
    last_tau_s_ = tau_k;
    if (temperature_c) {
        last_temperature_c_ = temperature_c;
    }
    segment_id_ = next_segment;
    bias_reset_count_ = next_resets;
    ++update_count_;

    out.status = ClockUpdateStatus::Updated;
    populate_current_state(out);
    return out;
}

/**
 * @brief Process a single monotonic unwrapped-tick anchor observation.
 * @param anchor Anchor tick, physical GPST, optional temperature and reset indicator.
 * @param measurement_sigma_s Optional per-update measurement sigma override in seconds.
 * @return Update status, posterior state/covariance and innovation diagnostics.
 */
ClockUpdateResult ChronosClockTracker::update(
    const ClockAnchor& anchor, std::optional<double> measurement_sigma_s) {
    if (!initialized_) {
        return process_effective_anchor(
            0.0, anchor.anchor_gpst, anchor.unwrapped_tick,
            anchor.temperature_c, anchor.receiver_clock_reset, measurement_sigma_s);
    }
    const auto diff = safe_tick_diff(anchor.unwrapped_tick, origin_tick_);
    if (!diff) {
        ClockUpdateResult out;
        out.status = ClockUpdateStatus::NumericalFailure;
        populate_current_state(out);
        return out;
    }
    return process_effective_anchor(
        *diff, anchor.anchor_gpst, anchor.unwrapped_tick,
        anchor.temperature_c, anchor.receiver_clock_reset, measurement_sigma_s);
}

/**
 * @brief Average multiple consecutive same-segment anchors and perform one tracker update.
 * @param anchors Nonempty strictly increasing unwrapped-tick anchors without internal resets.
 * @param measurement_sigma_s Optional measurement sigma override in seconds for the averaged anchor.
 * @return Update status, posterior state/covariance and innovation diagnostics.
 */
ClockUpdateResult ChronosClockTracker::update_averaged(
    const std::vector<ClockAnchor>& anchors, std::optional<double> measurement_sigma_s) {
    ClockUpdateResult invalid;
    populate_current_state(invalid);
    if (anchors.empty()) {
        return invalid;
    }
    if (anchors.size() == 1) {
        return update(anchors.front(), measurement_sigma_s);
    }
    if (initialized_ && anchors.front().unwrapped_tick <= last_tick_int_) {
        invalid.status = ClockUpdateStatus::NonMonotonicTick;
        return invalid;
    }
    for (std::size_t i = 0; i < anchors.size(); ++i) {
        if (i > 0 && anchors[i].unwrapped_tick <= anchors[i - 1].unwrapped_tick) {
            invalid.status = ClockUpdateStatus::NonMonotonicTick;
            return invalid;
        }
        if (i > 0 && anchors[i].receiver_clock_reset) {
            return invalid;
        }
        if (anchors[i].temperature_c && !std::isfinite(*anchors[i].temperature_c)) {
            return invalid;
        }
    }

    const std::int64_t ref_tick = initialized_ ? origin_tick_ : anchors.back().unwrapped_tick;
    const GnssTime ref_time = anchors.front().anchor_gpst;
    double tick_sum = 0.0;
    double dt_sum = 0.0;
    double temp_sum = 0.0;
    std::size_t temp_count = 0;
    for (const auto& a : anchors) {
        const auto d_tick = safe_tick_diff(a.unwrapped_tick, ref_tick);
        if (!d_tick) {
            invalid.status = ClockUpdateStatus::NumericalFailure;
            return invalid;
        }
        tick_sum += *d_tick;
        try {
            dt_sum += a.anchor_gpst.difference_seconds(ref_time);
        } catch (const std::overflow_error&) {
            invalid.status = ClockUpdateStatus::NumericalFailure;
            return invalid;
        }
        if (a.temperature_c) {
            temp_sum += *a.temperature_c;
            ++temp_count;
        }
    }
    const double n = static_cast<double>(anchors.size());
    const double mean_tick_offset = tick_sum / n;
    const auto mean_dt_ns = seconds_to_ns(dt_sum / n);
    if (!mean_dt_ns) {
        invalid.status = ClockUpdateStatus::NumericalFailure;
        return invalid;
    }
    GnssTime mean_time = ref_time;
    try {
        mean_time = ref_time.add_ns(*mean_dt_ns);
    } catch (const std::overflow_error&) {
        invalid.status = ClockUpdateStatus::NumericalFailure;
        return invalid;
    }
    const std::optional<double> mean_temp =
        temp_count > 0 ? std::optional<double>(temp_sum / static_cast<double>(temp_count))
                       : std::nullopt;
    return process_effective_anchor(
        mean_tick_offset, mean_time, anchors.back().unwrapped_tick,
        mean_temp, anchors.front().receiver_clock_reset, measurement_sigma_s);
}

/**
 * @brief Apply an explicitly calibrated physical sensor-to-GNSS time offset.
 * @param calibration Validated physical offset calibration record.
 * @return True if valid and applied, false otherwise (leaving existing state unchanged).
 */
bool ChronosClockTracker::set_physical_offset(PhysicalOffsetCalibration calibration) {
    if (!valid_physical_offset_calibration(calibration)) {
        return false;
    }
    physical_offset_ = std::move(calibration);
    return true;
}

/**
 * @brief Remove any applied physical offset, downgrading PhysicalOffsetCalibrated to RelativeRateTracked.
 */
void ChronosClockTracker::clear_physical_offset() noexcept {
    physical_offset_.reset();
}

/**
 * @brief Map an unwrapped sensor tick to GPST with uncertainty and explicit sync status.
 * @param unwrapped_tick Unwrapped sensor tick in the active native counter domain.
 * @param temperature_c Optional sensor temperature in degC for thermal feedforward propagation.
 * @return Mapped time and uncertainty, or nullopt if tracker is unresolved or tick overflows.
 */
std::optional<MappedClockTime> ChronosClockTracker::map_to_gpst(
    std::int64_t unwrapped_tick, std::optional<double> temperature_c) const noexcept {
    if (!initialized_) {
        return std::nullopt;
    }
    if (temperature_c && !std::isfinite(*temperature_c)) {
        return std::nullopt;
    }
    const auto d_tick = safe_tick_diff(unwrapped_tick, origin_tick_);
    if (!d_tick) {
        return std::nullopt;
    }
    const double tau = *d_tick / policy_.nominal_rate_ticks_per_s;
    const double dtau = tau - last_tau_s_;
    if (!std::isfinite(tau) || !std::isfinite(dtau)) {
        return std::nullopt;
    }
    std::optional<double> eff_temp = temperature_c;
    if (temperature_c && last_temperature_c_) {
        eff_temp = 0.5 * (*temperature_c + *last_temperature_c_);
    } else if (!temperature_c) {
        eff_temp = last_temperature_c_;
    }
    const double d_ff = feedforward_drift(eff_temp);
    const double b_pred = state_(0) + (d_ff + state_(1)) * dtau;
    const double rel_s = tau + b_pred;
    const auto anchor_ns = seconds_to_ns(rel_s);
    if (!anchor_ns) {
        return std::nullopt;
    }

    GnssTime anchor_time = origin_time_;
    try {
        anchor_time = origin_time_.add_ns(*anchor_ns);
    } catch (const std::overflow_error&) {
        return std::nullopt;
    }

    /* Propagate forecast bias variance over |dtau| (symmetric for slight backward interpolation). */
    const double abs_dtau = std::abs(dtau);
    const double qd = policy_.drift_random_walk_sps_per_sqrt_s *
                      policy_.drift_random_walk_sps_per_sqrt_s;
    const double qb = policy_.bias_random_walk_s_per_sqrt_s *
                      policy_.bias_random_walk_s_per_sqrt_s;
    const double var_kf = covariance_(0, 0) +
                          2.0 * dtau * covariance_(0, 1) +
                          dtau * dtau * covariance_(1, 1) +
                          qd * (abs_dtau * abs_dtau * abs_dtau / 3.0) +
                          qb * abs_dtau;
    if (!std::isfinite(var_kf) || var_kf < 0.0) {
        return std::nullopt;
    }

    GnssTime physical_time = anchor_time;
    double total_var = var_kf;
    if (physical_offset_) {
        const auto off_ns = seconds_to_ns(physical_offset_->offset_s);
        if (!off_ns) {
            return std::nullopt;
        }
        try {
            physical_time = anchor_time.add_ns(*off_ns);
        } catch (const std::overflow_error&) {
            return std::nullopt;
        }
        total_var += physical_offset_->sigma_s * physical_offset_->sigma_s;
    }
    if (!std::isfinite(total_var) || total_var < 0.0) {
        return std::nullopt;
    }

    return MappedClockTime{
        anchor_time,
        physical_time,
        std::sqrt(total_var),
        abs_dtau,
        abs_dtau <= policy_.max_holdover_s,
        status(),
        segment_id_};
}

/**
 * @brief Export a frozen local affine ChronosClockMapper at the current tracker anchor.
 * @param temperature_c Optional sensor temperature in degC for effective local tick scale.
 * @return Local affine mapper reflecting physical offset if calibrated, or nullopt if unresolved.
 */
std::optional<ChronosClockMapper> ChronosClockTracker::snapshot_mapper(
    std::optional<double> temperature_c) const noexcept {
    const auto mapped = map_to_gpst(last_tick_int_, temperature_c);
    if (!mapped) {
        return std::nullopt;
    }
    const double d_ff = feedforward_drift(temperature_c ? temperature_c : last_temperature_c_);
    const double total_scale = 1.0 + d_ff + state_(1);
    const double ns_per_tick =
        (static_cast<double>(kNanosecondsPerSecond) / policy_.nominal_rate_ticks_per_s) *
        total_scale;
    if (!std::isfinite(ns_per_tick) || ns_per_tick <= 0.0) {
        return std::nullopt;
    }
    try {
        return ChronosClockMapper(last_tick_int_, mapped->physical_time, ns_per_tick);
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

/** @brief Get explicit synchronization status. @return Current ClockSyncStatus. */
ClockSyncStatus ChronosClockTracker::status() const noexcept {
    if (!initialized_) {
        return ClockSyncStatus::Unresolved;
    }
    return physical_offset_ ? ClockSyncStatus::PhysicalOffsetCalibrated
                            : ClockSyncStatus::RelativeRateTracked;
}

/** @brief Test whether the tracker has been initialized by a valid anchor. @return True if initialized. */
bool ChronosClockTracker::initialized() const noexcept {
    return initialized_;
}

/** @brief Get active clock segment identifier. @return Zero-based segment count incremented on resets. */
std::uint64_t ChronosClockTracker::segment_id() const noexcept {
    return segment_id_;
}

/** @brief Get total accepted updates including initialization. @return Update count. */
std::size_t ChronosClockTracker::update_count() const noexcept {
    return update_count_;
}

/** @brief Get total accepted receiver clock resets. @return Reset count. */
std::size_t ChronosClockTracker::bias_reset_count() const noexcept {
    return bias_reset_count_;
}

/** @brief Get active physical offset calibration, if any. @return Optional calibration record. */
const std::optional<PhysicalOffsetCalibration>& ChronosClockTracker::physical_offset() const noexcept {
    return physical_offset_;
}

/** @brief Get current posterior bias state in seconds. @return Bias relative to nominal tick elapsed time. */
double ChronosClockTracker::bias_s() const noexcept {
    return state_(0);
}

/** @brief Get current posterior residual fractional drift in s/s. @return Residual drift. */
double ChronosClockTracker::residual_drift_sps() const noexcept {
    return state_(1);
}

/** @brief Get current 2x2 posterior covariance in [s^2, s; s, (s/s)^2]. @return Covariance matrix. */
const Eigen::Matrix2d& ChronosClockTracker::covariance() const noexcept {
    return covariance_;
}

}
