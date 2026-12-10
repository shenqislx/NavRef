#include "navref/gnss/ionosphere.hpp"
#include "navref/math/numerical.hpp"

#include <algorithm>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace navref::gnss {
namespace {

/** @brief Check the initial GPS L1/L5 pair identity.
 * @param satellite Requested GPS satellite. @param l5 L5 tracking code.
 * @return True for GPS PRN 1–32 and L5 I or Q. */
bool valid_pair(SatelliteId satellite, SignalId l5) {
    return satellite.constellation == Constellation::Gps &&
        satellite.number >= 1 && satellite.number <= 32 &&
        (l5 == SignalId::GpsL5I || l5 == SignalId::GpsL5Q);
}

/** @brief Check explicit phase tracking eligibility.
 * @param observation Raw observation. @return True for a usable resolved phase
 * without a confirmed slip. */
bool phase_usable(const GnssObservation& observation) {
    return observation.carrier_phase_cycles.usable() &&
        observation.tracking.half_cycle_resolved.value_or(false) &&
        !observation.tracking.cycle_slip.value_or(false) &&
        (!observation.tracking.lock_time_s ||
         (std::isfinite(*observation.tracking.lock_time_s) &&
          *observation.tracking.lock_time_s >= 0.0));
}

/** @brief Return the single observation for an exact satellite and tracking code.
 * @param epoch Simultaneous receiver epoch. @param satellite Satellite identity.
 * @param signal Exact signal. @return Borrowed pointer or null for absence.
 * @throws std::invalid_argument On duplicate identities. */
const GnssObservation* find_observation(const GnssEpoch& epoch, SatelliteId satellite,
                                        SignalId signal) {
    const GnssObservation* result = nullptr;
    for (const auto& observation : epoch.observations) {
        if (observation.satellite == satellite && observation.signal == signal) {
            if (result) {
                throw std::invalid_argument("Duplicate geometry-free observation identity");
            }
            result = &observation;
        }
    }
    return result;
}

/** @brief Check a positive finite variance or time limit.
 * @param value Scalar. @return True for finite positive value. */
bool positive(double value) {
    return std::isfinite(value) && value > 0.0;
}

/** @brief Validate filter configuration.
 * @param policy Caller-specified GF noise and dynamics.
 * @throws std::invalid_argument For invalid or nonfinite values. */
void validate_policy(const IonospherePolicy& policy) {
    if (!positive(policy.code_variance_m2) || !positive(policy.phase_variance_m2) ||
        !positive(policy.initial_rate_variance_m2ps2) || !positive(policy.max_prediction_gap_s) ||
        !positive(policy.max_phase_gap_s) ||
        !std::isfinite(policy.acceleration_spectral_density_m2ps3) ||
        policy.acceleration_spectral_density_m2ps3 < 0.0 ||
        !std::isfinite(policy.lock_time_tolerance_s) || policy.lock_time_tolerance_s < 0.0 ||
        (policy.lock_time_saturation_s && !positive(*policy.lock_time_saturation_s)) ||
        (policy.code_nis_limit && !positive(*policy.code_nis_limit)) ||
        (policy.phase_nis_limit && !positive(*policy.phase_nis_limit))) {
        throw std::invalid_argument("Invalid ionosphere filter policy");
    }
}

/** @brief Validate optional lock time against its declared counter domain.
 * @param tracking Phase metadata. @param policy Counter saturation and tolerance.
 * @return True for absent or valid lock time. */
bool valid_lock_time(const PhaseTracking& tracking, const IonospherePolicy& policy) {
    return !tracking.lock_time_s ||
        (std::isfinite(*tracking.lock_time_s) && *tracking.lock_time_s >= 0.0 &&
         (!policy.lock_time_saturation_s ||
          *tracking.lock_time_s <= *policy.lock_time_saturation_s + policy.lock_time_tolerance_s));
}

/** @brief Check whether two tracking records can share an assumed continuous arc.
 * @param old Previous metadata. @param current Current metadata.
 * @param dt Positive epoch interval in seconds.
 * @param policy Counter tolerance and saturation.
 * @return False for metadata changes or insufficient lock-time growth.
 * @note Missing or saturated counters cannot prove continuity; not a slip detector. */
bool tracking_continuous(const PhaseTracking& old, const PhaseTracking& current,
                         double dt, const IonospherePolicy& policy) {
    if (old.arc_id != current.arc_id ||
        old.half_cycle_subtracted != current.half_cycle_subtracted ||
        current.cycle_slip.value_or(false) ||
        !valid_lock_time(old, policy) || !valid_lock_time(current, policy) ||
        old.lock_time_s.has_value() != current.lock_time_s.has_value()) {
        return false;
    }
    if (!old.lock_time_s) {
        return true;
    }
    double expected = *old.lock_time_s + dt;
    if (policy.lock_time_saturation_s) {
        expected = std::min(expected, *policy.lock_time_saturation_s);
    }
    return *current.lock_time_s >= *old.lock_time_s &&
        *current.lock_time_s + policy.lock_time_tolerance_s >= expected;
}

/** @brief Check whether available tracking metadata rules out arc reuse.
 * @param current Metadata, possibly absent for one signal.
 * @return True for a reported slip or explicitly unresolved half-cycle. */
bool explicit_tracking_break(const PhaseTracking& current) {
    return current.cycle_slip.value_or(false) ||
        (current.half_cycle_resolved && !*current.half_cycle_resolved);
}

/** @brief Check partial tracking evidence without treating absent fields as a loss.
 * @param old Metadata at the last usable phase pair.
 * @param current Metadata from a partial or temporarily unusable pair.
 * @param dt Elapsed seconds since the last usable phase pair.
 * @param policy Counter policy.
 * @return True if present metadata contradicts arc continuity. */
bool partial_tracking_break(const PhaseTracking& old, const PhaseTracking& current,
                            double dt, const IonospherePolicy& policy) {
    if (explicit_tracking_break(current) || !valid_lock_time(current, policy) ||
        (old.arc_id && current.arc_id && old.arc_id != current.arc_id) ||
        (old.half_cycle_subtracted && current.half_cycle_subtracted &&
         old.half_cycle_subtracted != current.half_cycle_subtracted)) {
        return true;
    }
    if (!old.lock_time_s || !current.lock_time_s) {
        return false;
    }
    double expected = *old.lock_time_s + dt;
    if (policy.lock_time_saturation_s) {
        expected = std::min(expected, *policy.lock_time_saturation_s);
    }
    return *current.lock_time_s < *old.lock_time_s ||
        *current.lock_time_s + policy.lock_time_tolerance_s < expected;
}

/** @brief Compute a positive elapsed interval or infinity on integer overflow.
 * @param current Later GPST instant. @param previous Earlier GPST instant.
 * @return Elapsed seconds; infinity forces expiration rather than wraparound. */
double elapsed_seconds(GnssTime current, GnssTime previous) {
    try {
        return current.difference_seconds(previous);
    } catch (const std::overflow_error&) {
        return std::numeric_limits<double>::infinity();
    }
}

/** @brief Validate an optional finite scalar. @param value Scalar.
 * @return True for absent or finite. */
bool finite_optional(const std::optional<double>& value) {
    return !value || std::isfinite(*value);
}

/** @brief Validate externally constructed sample and optional calibration/prior.
 * @param sample Geometry-free sample. @param calibration Complete code DCB correction.
 * @param prior Independent external slant ionosphere constraint.
 * @param policy Time acceptance and lock-counter policy.
 * @throws std::invalid_argument On inconsistent input. */
void validate_sample(const GeometryFreeEpoch& sample,
                     const std::optional<GfCodeCalibration>& calibration,
                     const std::optional<SlantIonospherePrior>& prior, const IonospherePolicy& policy) {
    if (!finite_optional(sample.code_51_m) || !finite_optional(sample.phase_15_m) ||
        (sample.time_quality != SyncQuality::NativeGpst &&
         sample.time_quality != SyncQuality::Calibrated &&
         !(policy.allow_approximate_time && sample.time_quality == SyncQuality::Approximate)) ||
        (sample.status != GfStatus::Ready && sample.status != GfStatus::MissingPair &&
         sample.status != GfStatus::UnknownHealth && sample.status != GfStatus::Unhealthy) ||
        (sample.status != GfStatus::Ready && (sample.code_51_m || sample.phase_15_m)) ||
        (sample.phase_15_m &&
         (!sample.l1_tracking.half_cycle_resolved.value_or(false) ||
          !sample.l5_tracking.half_cycle_resolved.value_or(false) ||
          sample.l1_tracking.cycle_slip.value_or(false) ||
          sample.l5_tracking.cycle_slip.value_or(false) ||
          !valid_lock_time(sample.l1_tracking, policy) ||
          !valid_lock_time(sample.l5_tracking, policy)))) {
        throw std::invalid_argument("Inconsistent geometry-free sample");
    }
    if (calibration && (!std::isfinite(calibration->satellite_51_m) ||
        !std::isfinite(calibration->receiver_51_m) || calibration->source_id.empty() ||
        calibration->receiver_id != sample.receiver_id ||
        !(calibration->satellite == sample.satellite) ||
        calibration->l5_signal != sample.l5_signal ||
        calibration->convention != GfCodeBiasConvention::RawP5MinusP1 ||
        calibration->valid_from >= calibration->valid_until ||
        sample.time < calibration->valid_from || sample.time >= calibration->valid_until)) {
        throw std::invalid_argument("Invalid geometry-free code calibration");
    }
    if (prior && (!std::isfinite(prior->delay_l1_m) || prior->delay_l1_m < 0.0 ||
        !positive(prior->variance_m2) || prior->source_id.empty() ||
        prior->receiver_id != sample.receiver_id || !(prior->satellite == sample.satellite) ||
        prior->time != sample.time)) {
        throw std::invalid_argument("Invalid independent ionosphere prior");
    }
}

/** @brief Inspect covariance in dimensionless marginal-standard-deviation coordinates.
 * @param covariance State covariance in native units.
 * @return True for finite symmetric PSD covariance within numerical tolerance. */
bool valid_covariance(const Eigen::Matrix3d& covariance) {
    if (!covariance.allFinite() || (covariance.diagonal().array() < 0.0).any()) {
        return false;
    }
    const Eigen::Vector3d sigma = covariance.diagonal().cwiseSqrt();
    Eigen::MatrixXd normalized(3,3);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (sigma[i] == 0.0 || sigma[j] == 0.0) {
                if (covariance(i,j) != 0.0) {
                    return false;
                }
                normalized(i,j) = 0.0;
            } else {
                normalized(i,j) = covariance(i,j) / sigma[i] / sigma[j];
            }
        }
    }
    if (!normalized.allFinite()) {
        return false;
    }
    try {
        return inspect_covariance(normalized, 1e-12, 1e-12).positive_semidefinite;
    } catch (const std::runtime_error&) {
        return false;
    }
}

/** @brief Apply constant-rate Kalman time update.
 * @param mean In/out state. @param covariance In/out state covariance.
 * @param dt Elapsed seconds. @param density White acceleration spectral density.
 * @return True if predicted state and covariance are numerically valid. */
bool time_update(Eigen::Vector3d& mean, Eigen::Matrix3d& covariance,
                 double dt, double density) {
    Eigen::Matrix3d f = Eigen::Matrix3d::Identity();
    f(0,1) = dt;
    Eigen::Matrix3d q = Eigen::Matrix3d::Zero();
    q(0,0) = density * dt*dt*dt/3.0;
    q(0,1) = q(1,0) = density * dt*dt/2.0;
    q(1,1) = density * dt;
    mean = (f*mean).eval();
    covariance = (f*covariance*f.transpose() + q).eval();
    covariance = (0.5*covariance + 0.5*covariance.transpose()).eval();
    return mean.allFinite() && valid_covariance(covariance);
}

/** @brief Apply one scalar gated Joseph-form Kalman measurement update.
 * @param mean In/out state. @param covariance In/out covariance.
 * @param h Prediction gradient. @param observed Measurement in meters.
 * @param variance Conditional variance in square meters.
 * @param nis_limit Optional scalar NIS rejection threshold.
 * @return Innovation diagnostics, or absence for numerical failure before evaluation.
 * @note Rejection leaves state and covariance unchanged. */
std::optional<InnovationDiagnostics> measurement_update(
    Eigen::Vector3d& mean, Eigen::Matrix3d& covariance, const Eigen::Vector3d& h,
    double observed, double variance, const std::optional<double>& nis_limit) {
    const Eigen::Vector3d ph = covariance * h;
    const double innovation_variance = h.dot(ph) + variance;
    const double innovation = observed - h.dot(mean);
    if (!positive(innovation_variance) || !std::isfinite(innovation)) {
        return std::nullopt;
    }
    const double normalized = innovation / std::sqrt(innovation_variance);
    const double nis = normalized * normalized;
    if (!std::isfinite(nis)) {
        return std::nullopt;
    }
    InnovationDiagnostics diagnostic{innovation, innovation_variance, nis,
                                     MeasurementUpdateStatus::Accepted};
    if (nis_limit && nis > *nis_limit) {
        diagnostic.status = MeasurementUpdateStatus::Rejected;
        return diagnostic;
    }
    const Eigen::Vector3d gain = ph / innovation_variance;
    const Eigen::Vector3d next_mean = mean + gain * innovation;
    const Eigen::Matrix3d a = Eigen::Matrix3d::Identity() - gain * h.transpose();
    Eigen::Matrix3d next_covariance =
        (a * covariance * a.transpose() + variance * gain * gain.transpose()).eval();
    next_covariance = (0.5*next_covariance + 0.5*next_covariance.transpose()).eval();
    if (!next_mean.allFinite() || !valid_covariance(next_covariance)) {
        diagnostic.status = MeasurementUpdateStatus::NumericalFailure;
        return diagnostic;
    }
    mean = next_mean;
    covariance = next_covariance;
    diagnostic.gain = gain;
    return diagnostic;
}

}

/**
 * @brief Construct same-epoch GPS L1/L5 geometry-free code and phase observations.
 * @param epoch Receiver epoch, including time/provenance and reset metadata.
 * @param satellite GPS satellite. @param l5_signal Exact L5 I or Q.
 * @param health Independently checked L5 health.
 * @param allow_approximate_time Explicit opt-in to approximate receiver time labels.
 * @return Raw P5-P1 and lambda1*phi1-lambda5*phi5, independently optional.
 * @throws std::invalid_argument For unsupported identity, time or duplicates.
 * @note No code-bias or phase correction is applied. L1 orbit/health and quality
 * screening remain caller responsibilities. Retain available per-signal tracking
 * metadata even when a pair or health is unavailable. No pairing across epochs.
 */
GeometryFreeEpoch make_geometry_free_epoch(
    const GnssEpoch& epoch, SatelliteId satellite, SignalId l5_signal,
    SignalHealth health, bool allow_approximate_time) {
    const auto& time = epoch.measurement_time;
    if (!valid_pair(satellite, l5_signal) || epoch.receiver_id.empty() || !time.gpst ||
        (time.quality != SyncQuality::NativeGpst && time.quality != SyncQuality::Calibrated &&
         !(allow_approximate_time && time.quality == SyncQuality::Approximate))) {
        throw std::invalid_argument("Invalid geometry-free identity or time");
    }
    GeometryFreeEpoch result{epoch.receiver_id, satellite, l5_signal, *time.gpst, time.quality,
        time.clock_domain, time.clock_segment, epoch.receiver_clock_reset.value_or(false),
        GfStatus::MissingPair, std::nullopt, std::nullopt, {}, {}, epoch.source,
        std::nullopt, std::nullopt};
    const auto* l1 = find_observation(epoch, satellite, SignalId::GpsL1Ca);
    const auto* l5 = find_observation(epoch, satellite, l5_signal);
    if (l1 && l1->has_supported_signal()) {
        result.l1_tracking = l1->tracking;
        result.l1_source = l1->source;
    }
    if (l5 && l5->has_supported_signal()) {
        result.l5_tracking = l5->tracking;
        result.l5_source = l5->source;
    }
    if (health != SignalHealth::Healthy) {
        result.status = health == SignalHealth::Unhealthy ? GfStatus::Unhealthy :
            GfStatus::UnknownHealth;
        return result;
    }
    if (!l1 || !l5 || !l1->has_supported_signal() || !l5->has_supported_signal()) {
        return result;
    }
    result.status = GfStatus::Ready;
    if (l1->pseudorange_m.usable() && l5->pseudorange_m.usable()) {
        const double value = *l5->pseudorange_m.value - *l1->pseudorange_m.value;
        if (std::isfinite(value)) {
            result.code_51_m = value;
        }
    }
    if (phase_usable(*l1) && phase_usable(*l5)) {
        const double value = *wavelength_m(l1->signal) * *l1->carrier_phase_cycles.value -
            *wavelength_m(l5->signal) * *l5->carrier_phase_cycles.value;
        if (std::isfinite(value)) {
            result.phase_15_m = value;
        }
    }
    return result;
}

/**
 * @brief Initialize a causal filter for one receiver, GPS satellite and exact signal pair.
 * @param receiver_id Receiver identity. @param satellite GPS satellite.
 * @param l5_signal L5 I or Q. @param policy Explicit dynamics and GF noise parameters.
 * @throws std::invalid_argument For invalid identity or policy.
 */
IonosphereFilter::IonosphereFilter(std::string receiver_id, SatelliteId satellite,
                                   SignalId l5_signal, IonospherePolicy policy)
    : receiver_id_(std::move(receiver_id)), satellite_(satellite), l5_signal_(l5_signal),
      policy_(policy) {
    if (receiver_id_.empty() || !valid_pair(satellite_, l5_signal_)) {
        throw std::invalid_argument("Invalid ionosphere filter identity");
    }
    validate_policy(policy_);
}

/**
 * @brief Process one receiver epoch, managing arcs, initialization, time and measurement updates.
 * @param sample Same receiver/satellite/signal pair, in strictly increasing GPST.
 * @param calibration Optional complete satellite and receiver P5-P1 biases in meters.
 * These must be independently known in the sample's datum, not estimated from this GF data.
 * @param prior Optional independent external L1 slant delay and variance, used at
 * initialization only (preferred to calibrated code when both are present).
 * @return Conditional delay/rate/offset and covariance, or explicit unavailable status.
 * @throws std::invalid_argument For mismatched identity, time order or malformed inputs.
 * @note Missing phase alone does not retire an arc. Predict only within the output
 * horizon and compare recovered phase against the last usable pair, not the last
 * received epoch. Explicit tracking/clock breaks, unhealthy signal, arc timeout or
 * rejected phase innovation retire the arc. Code-only epochs do not update this model.
 * Code without full DCB calibration is not used. Noise is caller-supplied conditional GF variance;
 * independent white code/phase noise and independent anchor/rate prior are assumed.
 * Code NIS rejection skips that update; phase rejection discards the arc state.
 * Initialization has no independent innovation test. The estimate reuses raw observations.
 */
IonosphereResult IonosphereFilter::process_epoch(
    const GeometryFreeEpoch& sample, const std::optional<GfCodeCalibration>& calibration,
    const std::optional<SlantIonospherePrior>& prior) {
    if (sample.receiver_id != receiver_id_ || !(sample.satellite == satellite_) ||
        sample.l5_signal != l5_signal_ || (last_epoch_ && sample.time <= last_epoch_->time)) {
        throw std::invalid_argument("Ionosphere sample identity or time order mismatch");
    }
    validate_sample(sample, calibration, prior, policy_);

    auto continuity = TrackingContinuity::Unknown;
    auto break_reason = ArcBreakReason::None;
    const auto retire_arc = [this]() {
        state_.reset();
        last_valid_phase_.reset();
        last_update_time_.reset();
    };
    const double phase_gap = last_valid_phase_ ?
        elapsed_seconds(sample.time, last_valid_phase_->time) : 0.0;
    const bool clock_break = sample.clock_reset || (last_epoch_ &&
        (sample.clock_domain != last_epoch_->clock_domain ||
         sample.clock_segment != last_epoch_->clock_segment ||
         sample.time_quality != last_epoch_->time_quality));
    if (last_valid_phase_) {
        if (clock_break) {
            break_reason = ArcBreakReason::ClockDiscontinuity;
            continuity = TrackingContinuity::Discontinuous;
        } else if (sample.status == GfStatus::Unhealthy) {
            break_reason = ArcBreakReason::UnhealthySignal;
        } else if (phase_gap > policy_.max_phase_gap_s) {
            break_reason = ArcBreakReason::PhaseGapExceeded;
        } else if (partial_tracking_break(last_valid_phase_->l1_tracking,
                                          sample.l1_tracking, phase_gap, policy_) ||
                   partial_tracking_break(last_valid_phase_->l5_tracking,
                                          sample.l5_tracking, phase_gap, policy_) ||
                   (sample.phase_15_m &&
                    (!tracking_continuous(last_valid_phase_->l1_tracking,
                                          sample.l1_tracking, phase_gap, policy_) ||
                     !tracking_continuous(last_valid_phase_->l5_tracking,
                                          sample.l5_tracking, phase_gap, policy_)))) {
            break_reason = ArcBreakReason::TrackingMetadata;
            continuity = TrackingContinuity::Discontinuous;
        } else if (sample.phase_15_m) {
            continuity = TrackingContinuity::Continuous;
        }
        if (break_reason != ArcBreakReason::None) {
            retire_arc();
        }
    }
    last_epoch_ = sample;

    std::optional<InnovationDiagnostics> code_innovation, phase_innovation;
    std::optional<std::string> code_source;
    double current_code_sensitivity=0.0;
    bool initialized_this_epoch=false;
    std::optional<double> current_gf_code_variance;
    const auto result = [&](IonosphereStatus status, bool include_estimate) {
        std::optional<IonosphereEstimate> estimate;
        if (include_estimate) {
            const auto& s = *state_;
            estimate = IonosphereEstimate{sample.time, arc_id_, s.mean[0], s.mean[1],
                s.mean[2], s.covariance, s.anchor, s.anchor_source, code_source,
                current_code_sensitivity, initialized_this_epoch, current_gf_code_variance,
                receiver_id_, satellite_, l5_signal_};
        }
        return IonosphereResult{status, last_valid_phase_ ?
            std::optional<std::uint64_t>(arc_id_) : std::nullopt,
            estimate, code_innovation, phase_innovation, continuity, break_reason};
    };
    const auto failure = [&]() {
        auto failed = result(IonosphereStatus::NumericalFailure, false);
        failed.arc_break_reason = ArcBreakReason::NumericalFailure;
        failed.continuity = TrackingContinuity::Unknown;
        retire_arc();
        return failed;
    };

    if (!sample.phase_15_m) {
        if (!state_) {
            return result(IonosphereStatus::NoPhasePair, false);
        }
        if (phase_gap > policy_.max_prediction_gap_s) {
            return result(IonosphereStatus::PredictionHorizonExceeded, false);
        }
        const double dt = elapsed_seconds(sample.time, *last_update_time_);
        if (!time_update(state_->mean, state_->covariance, dt,
                         policy_.acceleration_spectral_density_m2ps3)) {
            return failure();
        }
        last_update_time_ = sample.time;
        return result(IonosphereStatus::PredictionOnly, true);
    }

    if (!last_valid_phase_) {
        if (arc_id_ == std::numeric_limits<std::uint64_t>::max()) {
            throw std::overflow_error("Ionosphere arc counter exhausted");
        }
        ++arc_id_;
    }
    last_valid_phase_ = sample;
    std::optional<double> corrected_code;
    if (calibration && sample.code_51_m) {
        corrected_code = *sample.code_51_m - calibration->satellite_51_m -
            calibration->receiver_51_m;
        if (!std::isfinite(*corrected_code)) {
            return failure();
        }
    }
    const double k = kGpsL1L5Kappa;
    if (!state_) {
        if (!prior && !corrected_code) {
            return result(IonosphereStatus::AwaitingAnchor, false);
        }
        const double delay = prior ? prior->delay_l1_m : *corrected_code / k;
        const double variance = prior ? prior->variance_m2 : policy_.code_variance_m2 / (k*k);
        State initial{Eigen::Vector3d(delay, 0.0, *sample.phase_15_m - k*delay),
            Eigen::Matrix3d::Zero(), prior ? IonosphereAnchor::ExternalPrior :
                IonosphereAnchor::CalibratedCode,
            prior ? prior->source_id : calibration->source_id};
        initial.covariance(0,0) = variance;
        initial.covariance(1,1) = policy_.initial_rate_variance_m2ps2;
        initial.covariance(2,2) = policy_.phase_variance_m2 + k*k*variance;
        initial.covariance(0,2) = initial.covariance(2,0) = -k*variance;
        initialized_this_epoch=true;
        if (!prior) {
            code_source = calibration->source_id;
            current_code_sensitivity=1.0/k;
            current_gf_code_variance=policy_.code_variance_m2;
        }
        if (!initial.mean.allFinite() || !valid_covariance(initial.covariance)) {
            return failure();
        }
        state_ = std::move(initial);
    } else {
        auto& s = *state_;
        const double dt = elapsed_seconds(sample.time, *last_update_time_);
        if (!time_update(s.mean, s.covariance, dt, policy_.acceleration_spectral_density_m2ps3)) {
            return failure();
        }
        if (corrected_code) {
            code_innovation = measurement_update(s.mean, s.covariance, Eigen::Vector3d(k,0,0),
                *corrected_code, policy_.code_variance_m2, policy_.code_nis_limit);
            if (!code_innovation || code_innovation->status == MeasurementUpdateStatus::NumericalFailure) {
                return failure();
            }
            if (code_innovation->status == MeasurementUpdateStatus::Accepted) {
                code_source = calibration->source_id;
            }
        }
        phase_innovation = measurement_update(s.mean, s.covariance, Eigen::Vector3d(k,0,1),
            *sample.phase_15_m, policy_.phase_variance_m2, policy_.phase_nis_limit);
        if (!phase_innovation || phase_innovation->status == MeasurementUpdateStatus::NumericalFailure) {
            return failure();
        }
        if (phase_innovation->status == MeasurementUpdateStatus::Rejected) {
            auto rejected = result(IonosphereStatus::PhaseInnovationRejected, false);
            rejected.arc_break_reason = ArcBreakReason::PhaseInnovationRejected;
            rejected.continuity = TrackingContinuity::Unknown;
            retire_arc();
            return rejected;
        }
        if(code_innovation && code_innovation->gain && phase_innovation->gain) {
            const Eigen::Vector3d h(k,0,1);
            const Eigen::Vector3d derivative=(Eigen::Matrix3d::Identity()-
                *phase_innovation->gain*h.transpose())* *code_innovation->gain;
            current_code_sensitivity=derivative(0);
            current_gf_code_variance=policy_.code_variance_m2;
            if(!std::isfinite(current_code_sensitivity)) return failure();
        }
    }
    last_update_time_ = sample.time;
    return result(IonosphereStatus::Success, true);
}

}
