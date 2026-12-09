#include "navref/gnss/observation_model.hpp"

#include <cmath>
#include <stdexcept>

namespace navref::gnss {
namespace {

constexpr double kMaxTransitS = 1.0;
constexpr double kTransitToleranceS = 1e-13;
constexpr double kL1FrequencyHz = 1575420000.0;

/**
 * @brief Rotate a transmit-epoch ECEF vector into reception-epoch ECEF axes.
 * @param vector Transmit-epoch ECEF vector.
 * @param transit_s Physical signal transit time in seconds.
 * @return Rotated vector; no additional Sagnac term is needed.
 */
Eigen::Vector3d rotate_to_reception(const Eigen::Vector3d& vector, double transit_s) {
    const double angle = kGpsEarthRotationRadps * transit_s;
    const double co = std::cos(angle);
    const double si = std::sin(angle);
    return {co * vector.x() + si * vector.y(),
            -si * vector.x() + co * vector.y(), vector.z()};
}

/**
 * @brief Form the cross product of the Earth rotation vector with an ECEF position.
 * @param position ECEF position in meters.
 * @return Rotational velocity in meters per second.
 */
Eigen::Vector3d earth_cross(const Eigen::Vector3d& position) {
    return {-kGpsEarthRotationRadps * position.y(),
             kGpsEarthRotationRadps * position.x(), 0.0};
}

/**
 * @brief Test availability and finiteness of an optional correction or state.
 * @param value Optional scalar.
 * @return True for a present finite value, including explicit zero.
 */
bool finite(const std::optional<double>& value) {
    return value && std::isfinite(*value);
}

/**
 * @brief Construct an unavailable scalar prediction.
 * @param status Reason for rejection.
 * @return Status with no numerical prediction.
 */
ObservationPrediction rejected(ObservationStatus status) {
    return {status, std::nullopt};
}

/**
 * @brief Reject all observables for an invalid common input.
 * @param status Common rejection reason.
 * @return Three unavailable predictions.
 */
GpsObservationPrediction rejected_all(ObservationStatus status) {
    return {rejected(status), rejected(status), rejected(status), std::nullopt};
}

/**
 * @brief Construct a scalar observation prediction in meters or meters per second.
 * @param observed Converted measurement.
 * @param predicted Physical prediction.
 * @param jacobian Derivatives of predicted measurement, not residual.
 * @return Prediction and observed-minus-predicted residual, or invalid status.
 */
ObservationPrediction predicted_row(double observed, double predicted,
                                    const ObservationJacobian& jacobian) {
    const double residual = observed - predicted;
    if (!std::isfinite(observed) || !std::isfinite(predicted) ||
        !std::isfinite(residual) || (jacobian.position && !jacobian.position->allFinite()) ||
        !jacobian.velocity.allFinite() || !std::isfinite(jacobian.clock_bias) ||
        !std::isfinite(jacobian.clock_drift) || !std::isfinite(jacobian.ambiguity_cycles)) {
        return rejected(ObservationStatus::InvalidInput);
    }
    return {ObservationStatus::Success,
            ScalarPrediction{observed, predicted, residual, jacobian}};
}

/**
 * @brief Validate the common geometry and clock data used by observation predictions.
 * @param geometry Previously solved GPS link geometry.
 * @param clock Receiver clock bias in meters and drift in meters per second.
 * @return True if numerical inputs are usable.
 */
bool valid_context(const GpsSignalGeometry& geometry, const ReceiverClock& clock) {
    return std::isfinite(clock.bias_m) && std::isfinite(clock.drift_mps) &&
           geometry.line_of_sight_ecef.allFinite() &&
           geometry.range_position_gradient.allFinite() &&
           std::isfinite(geometry.range_m) && geometry.range_m > 0.0 &&
           std::isfinite(geometry.range_rate_mps) &&
           std::isfinite(geometry.light_time_denominator) &&
           geometry.light_time_denominator > 0.5 &&
           std::isfinite(geometry.transmission_time_rate) &&
           std::isfinite(geometry.satellite.clock_bias_s) &&
           std::isfinite(geometry.satellite.clock_drift_sps);
}

}

/**
 * @brief Solve vacuum geometric light time for one fixed GPS broadcast record.
 * @param ephemeris Common selected orbit/clock record, retained by value in the result.
 * @param reception_time Physical reception GPST (not uncorrected receiver clock time).
 * @param antenna Antenna ECEF position and coordinate velocity at reception.
 * @return Link geometry and analytic geometric range rate, or explicit failure.
 * @note Ignores atmospheric/relativistic path delays in the light-time iteration.
 * Satellite clock is evaluated at the transmit epoch, not used as a geometric delay.
 * Orbit propagation uses integer-nanosecond epochs; interpolate position/clock to
 * the continuous trial time using the analytic first derivatives.
 */
GeometryResult solve_gps_geometry(const GpsBroadcastEphemeris& ephemeris,
                                  GnssTime reception_time,
                                  const AntennaKinematics& antenna) {
    if (!antenna.position_ecef_m.allFinite() || !antenna.velocity_ecef_mps.allFinite() ||
        antenna.velocity_ecef_mps.stableNorm() >= kSpeedOfLightMps * 0.01) {
        return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
    }
    double transit = 0.075;
    for (int iteration = 0; iteration < 20; ++iteration) {
        if (!std::isfinite(transit) || transit <= 0.0 || transit >= kMaxTransitS) {
            return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
        }
        const auto ns = std::llround(transit * kNanosecondsPerSecond);
        GnssTime transmit = reception_time;
        try {
            transmit = reception_time.add_ns(-ns);
        } catch (const std::overflow_error&) {
            return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
        }
        const auto propagated = propagate_gps(ephemeris, transmit);
        if (!propagated.state) {
            return {GeometryStatus::OrbitFailure, std::nullopt, propagated.status};
        }
        const auto& sv = *propagated.state;
        const double fraction_s = static_cast<double>(ns) / kNanosecondsPerSecond - transit;
        const Eigen::Vector3d q = rotate_to_reception(
            sv.position_ecef_m + sv.velocity_ecef_mps * fraction_s, transit);
        const Eigen::Vector3d w = rotate_to_reception(sv.velocity_ecef_mps, transit);
        const Eigen::Vector3d delta = q - antenna.position_ecef_m;
        const double range = delta.stableNorm();
        if (!std::isfinite(range) || range <= 1.0 || !w.allFinite()) {
            return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
        }
        const double next = range / kSpeedOfLightMps;
        if (std::abs(next - transit) <= kTransitToleranceS) {
            const Eigen::Vector3d u = delta / range;
            const double denominator = 1.0 + u.dot(w + earth_cross(q)) / kSpeedOfLightMps;
            if (!std::isfinite(denominator) || denominator <= 0.5) {
                return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
            }
            const double rate = u.dot(w - antenna.velocity_ecef_mps) / denominator;
            const double transmit_rate = 1.0 - rate / kSpeedOfLightMps;
            if (!std::isfinite(rate) || !std::isfinite(transmit_rate)) {
                return {GeometryStatus::InvalidInput, std::nullopt, std::nullopt};
            }
            auto state = sv;
            /* Keep the native state at its actual integer epoch; the observation
             * prediction separately interpolates its clock to the continuous time. */
            return {GeometryStatus::Success,
                    GpsSignalGeometry{ephemeris, reception_time, antenna, state, transit,
                        q, w, u, range, rate, denominator, -u / denominator,
                        transmit_rate}, std::nullopt};
        }
        transit = next;
    }
    return {GeometryStatus::NonConvergence, std::nullopt, std::nullopt};
}

/**
 * @brief Predict undifferenced GPS L1 C/A or L5 I/Q code, phase and Doppler.
 * @param geometry Solved common orbit link for this satellite and antenna.
 * @param observation Raw GNSS measurement and tracking flags.
 * @param clock Receiver clock bias and drift in range units.
 * @param corrections Explicit slant L1 ionosphere, troposphere and corresponding
 * GPST rates; other range terms are already in the requested signal's units.
 * @param l5_health Independently selected CNAV health; required for all L5 rows.
 * @param l5_bias Independently selected ISC metadata; required only for L5 code.
 * @param ambiguity_cycles Caller-managed phase ambiguity in cycles, not inferred here.
 * @return Per-observable status, observed/predicted/residual, Jacobians and code bias.
 * @note Position derivatives include implicit vacuum light time and satellite clock;
 * corrections and physical reception GPST are held fixed. Rate position derivative
 * is intentionally absent. No covariance, elevation mask or arc management here.
 */
GpsObservationPrediction predict_gps_observation(
    const GpsSignalGeometry& geometry, const GnssObservation& observation,
    const ReceiverClock& clock, const PathCorrections& corrections,
    SignalHealth l5_health, const std::optional<L5BiasRecord>& l5_bias,
    std::optional<double> ambiguity_cycles) {
    const bool l5 = observation.signal == SignalId::GpsL5I ||
                    observation.signal == SignalId::GpsL5Q;
    if ((!l5 && observation.signal != SignalId::GpsL1Ca) ||
        !observation.has_supported_signal()) {
        return rejected_all(ObservationStatus::UnsupportedSignal);
    }
    const auto orbit_satellite =
        std::visit([](const auto& e) { return e.satellite; }, geometry.ephemeris);
    if (!(observation.satellite == geometry.satellite.satellite) ||
        !(observation.satellite == orbit_satellite)) {
        return rejected_all(ObservationStatus::SatelliteMismatch);
    }
    if (l5 && l5_health != SignalHealth::Healthy) {
        return rejected_all(l5_health == SignalHealth::Unhealthy ?
            ObservationStatus::UnhealthySignal : ObservationStatus::UnknownHealth);
    }
    if (!valid_context(geometry, clock)) {
        return rejected_all(ObservationStatus::InvalidInput);
    }
    const auto frequency = carrier_frequency_hz(observation.signal);
    if (!frequency) {
        return rejected_all(ObservationStatus::UnsupportedSignal);
    }
    const double lambda = kSpeedOfLightMps / *frequency;
    const double ratio = kL1FrequencyHz / *frequency;
    const double gamma = ratio * ratio;
    double fraction_s;
    try {
        fraction_s = geometry.reception_time.difference_seconds(geometry.satellite.time) -
                     geometry.transit_time_s;
    } catch (const std::overflow_error&) {
        return rejected_all(ObservationStatus::InvalidInput);
    }
    const double sv_clock = geometry.satellite.clock_bias_s +
                            geometry.satellite.clock_drift_sps * fraction_s;
    const double sv_drift = geometry.satellite.clock_drift_sps;
    const double common = geometry.range_m + clock.bias_m - kSpeedOfLightMps * sv_clock;
    ObservationJacobian range_jac;
    range_jac.position = (1.0 + sv_drift) * geometry.range_position_gradient;
    range_jac.clock_bias = 1.0;
    const bool delays = finite(corrections.ionosphere_l1_m) &&
                        finite(corrections.troposphere_m);
    GpsObservationPrediction result = rejected_all(ObservationStatus::MissingMeasurement);
    if (observation.pseudorange_m.usable()) {
        if (!delays) {
            result.pseudorange = rejected(ObservationStatus::MissingPathCorrection);
        } else {
            result.code_bias = gps_code_bias(geometry.ephemeris, observation.signal, l5_bias);
            if (!result.code_bias) {
                result.pseudorange = rejected(ObservationStatus::MissingCodeBias);
            } else {
                const double prediction = common + *corrections.troposphere_m +
                    gamma * *corrections.ionosphere_l1_m + corrections.other_code_m +
                    result.code_bias->predicted_range_bias_m;
                result.pseudorange = predicted_row(*observation.pseudorange_m.value,
                                                    prediction, range_jac);
            }
        }
    }
    if (observation.carrier_phase_cycles.usable()) {
        if (observation.tracking.cycle_slip.value_or(false)) {
            result.carrier_phase = rejected(ObservationStatus::CycleSlip);
        } else if (!observation.tracking.half_cycle_resolved.value_or(false)) {
            result.carrier_phase = rejected(ObservationStatus::UnresolvedHalfCycle);
        } else if (!finite(ambiguity_cycles)) {
            result.carrier_phase = rejected(ObservationStatus::MissingAmbiguity);
        } else if (!delays) {
            result.carrier_phase = rejected(ObservationStatus::MissingPathCorrection);
        } else {
            auto jac = range_jac;
            jac.ambiguity_cycles = lambda;
            const double prediction = common + *corrections.troposphere_m -
                gamma * *corrections.ionosphere_l1_m + lambda * *ambiguity_cycles +
                corrections.other_phase_m;
            result.carrier_phase = predicted_row(lambda * *observation.carrier_phase_cycles.value,
                                                  prediction, jac);
        }
    }
    if (observation.doppler_hz.usable()) {
        if (!finite(corrections.ionosphere_l1_rate_mps) ||
            !finite(corrections.troposphere_rate_mps)) {
            result.range_rate = rejected(ObservationStatus::MissingPathCorrection);
        } else {
            ObservationJacobian jac;
            jac.velocity = (1.0 + sv_drift) * geometry.range_position_gradient;
            jac.clock_drift = 1.0;
            const double prediction = geometry.range_rate_mps + clock.drift_mps -
                kSpeedOfLightMps * sv_drift * geometry.transmission_time_rate +
                *corrections.troposphere_rate_mps - gamma * *corrections.ionosphere_l1_rate_mps +
                corrections.other_phase_rate_mps;
            result.range_rate = predicted_row(-lambda * *observation.doppler_hz.value,
                                               prediction, jac);
        }
    }
    return result;
}

}
