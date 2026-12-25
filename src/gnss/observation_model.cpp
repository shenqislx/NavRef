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
 * @param omega_e_radps Constellation Earth rotation rate in rad/s.
 * @return Rotated vector; no additional Sagnac term is needed.
 */
Eigen::Vector3d rotate_to_reception(const Eigen::Vector3d& vector, double transit_s,
                                    double omega_e_radps) {
    const double angle = omega_e_radps * transit_s;
    const double co = std::cos(angle);
    const double si = std::sin(angle);
    return {co * vector.x() + si * vector.y(),
            -si * vector.x() + co * vector.y(), vector.z()};
}

/**
 * @brief Form the cross product of the Earth rotation vector with an ECEF position.
 * @param position ECEF position in meters.
 * @param omega_e_radps Constellation Earth rotation rate in rad/s.
 * @return Rotational velocity in meters per second.
 */
Eigen::Vector3d earth_cross(const Eigen::Vector3d& position, double omega_e_radps) {
    return {-omega_e_radps * position.y(),
             omega_e_radps * position.x(), 0.0};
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
LinkObservationPrediction rejected_all(ObservationStatus status) {
    return {rejected(status), rejected(status), rejected(status), false};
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
bool valid_context(const GpsLinkGeometry& geometry, const ReceiverClock& clock) {
    static_cast<void>(clock);
    return geometry.line_of_sight_ecef.allFinite() &&
           geometry.range_position_gradient.allFinite() &&
           std::isfinite(geometry.range_m) && geometry.range_m > 0.0 &&
           std::isfinite(geometry.range_rate_mps) &&
           std::isfinite(geometry.light_time_denominator) &&
           geometry.light_time_denominator > 0.5 &&
           std::isfinite(geometry.transmission_time_rate) &&
           (!geometry.satellite.clock_bias_s || std::isfinite(*geometry.satellite.clock_bias_s)) &&
           (!geometry.satellite.clock_drift_sps ||
            std::isfinite(*geometry.satellite.clock_drift_sps)) &&
           std::isfinite(geometry.transmit_fraction_s) &&
           std::abs(geometry.transmit_fraction_s) <= 1.000001e-9;
}

/** @brief Compare complete link identities. @param a First context.
 * @param b Second context. @return Exact identity agreement. */
bool same_context(const ObservationModelContext& a,const ObservationModelContext& b) {
    return a.mode==b.mode && a.satellite==b.satellite && a.signal==b.signal &&
        a.transmit_time==b.transmit_time && a.model_id==b.model_id &&
        a.clock_datum_id==b.clock_datum_id && a.antenna_reference==b.antenna_reference &&
        a.orbit_sources==b.orbit_sources && a.clock_sources==b.clock_sources &&
        a.clock_reference1==b.clock_reference1 && a.clock_reference2==b.clock_reference2 &&
        a.product_family==b.product_family && a.frame==b.frame &&
        a.antenna_model_id==b.antenna_model_id && a.broadcast_record_id==b.broadcast_record_id &&
        a.orbit_nodes==b.orbit_nodes && a.clock_segment==b.clock_segment;
}

/** @brief Check aggregate path correction policy. @param status Declared availability.
 * @param value Numerical correction. @param precise Require explicit declaration.
 * @return True for available or intentionally omitted correction. */
bool correction_available(CorrectionAvailability status,double value,bool precise) {
    if(!std::isfinite(value)) return false;
    switch(status) {
    case CorrectionAvailability::Applied: return true;
    case CorrectionAvailability::ExplicitlyNeglected:
    case CorrectionAvailability::NotRequired: return value==0;
    case CorrectionAvailability::Unspecified: return !precise;
    default: return false;
    }
}

}

/**
 * @brief Solve the common GPS vacuum light-time equation with a fixed provider.
 * @param satellite Requested satellite identity.
 * @param reception_time Physical reception GPST, not raw receiver time.
 * @param antenna ECEF antenna position and coordinate velocity.
 * @param evaluate State evaluator bound to one selected product context.
 * @return Shared link geometry or explicit failure.
 * @note Provider is invoked at integer GPST nanoseconds. Use a floor transmit
 * epoch (ceil transit duration) and a sub-nanosecond first-order position
 * adjustment; this avoids extrapolating backward through half-open bias bounds.
 * Atmosphere and relativistic path terms are not part of the vacuum iteration.
 */
LinkGeometryResult solve_gps_link_geometry(SatelliteId satellite,GnssTime reception_time,
    const AntennaKinematics& antenna,const LinkStateEvaluator& evaluate) {
    const bool gps_sat = satellite.constellation == Constellation::Gps &&
        satellite.number >= 1 && satellite.number <= 32;
    const bool gal_sat = satellite.constellation == Constellation::Galileo &&
        satellite.number >= 1 && satellite.number <= 36;
    const bool bds_sat = satellite.constellation == Constellation::Beidou &&
        satellite.number >= 1 && satellite.number <= 63;
    const bool qzss_sat = satellite.constellation == Constellation::Qzss &&
        satellite.number >= 1 && satellite.number <= 10;
    const bool glo_sat = satellite.constellation == Constellation::Glonass &&
        satellite.number >= 1 && satellite.number <= 31;
    if ((!gps_sat && !gal_sat && !bds_sat && !qzss_sat && !glo_sat) || !evaluate ||
        !antenna.position_ecef_m.allFinite() ||
        !antenna.velocity_ecef_mps.allFinite() ||
        antenna.velocity_ecef_mps.stableNorm() >= kSpeedOfLightMps * 0.01) {
        return {GeometryStatus::InvalidInput, std::nullopt};
    }
    const double omega_e = bds_sat ? kBeidouEarthRotationRadps : kGpsEarthRotationRadps;
    double transit = 0.075;
    for (int iteration = 0; iteration < 20; ++iteration) {
        if (!std::isfinite(transit) || transit <= 0.0 || transit >= kMaxTransitS) {
            return {GeometryStatus::InvalidInput, std::nullopt};
        }
        /* Treat a near-integer query as exact only within the same closure
         * tolerance as the vacuum solve. Avoid rounding an exact sample to
         * the preceding nanosecond because of floating-point iteration noise. */
        const auto nearest_ns=std::llround(transit*kNanosecondsPerSecond);
        const double nearest_s=static_cast<double>(nearest_ns)/kNanosecondsPerSecond;
        if(std::abs(transit-nearest_s)<=kTransitToleranceS) transit=nearest_s;
        const auto ns=std::abs(transit-nearest_s)<=kTransitToleranceS?
            static_cast<std::int64_t>(nearest_ns):
            static_cast<std::int64_t>(std::ceil(transit*kNanosecondsPerSecond));
        GnssTime transmit = reception_time;
        try {
            transmit = reception_time.add_ns(-ns);
        } catch (const std::overflow_error&) {
            return {GeometryStatus::InvalidInput, std::nullopt};
        }
        const auto state = evaluate(transmit);
        if (!state) return {GeometryStatus::OrbitFailure, std::nullopt};
        const auto& sv = *state;
        if (!(sv.satellite==satellite) || sv.time!=transmit ||
            !sv.position_ecef_m.allFinite() || !sv.velocity_ecef_mps.allFinite() ||
            sv.velocity_ecef_mps.stableNorm() >= kSpeedOfLightMps*0.01 ||
            (sv.clock_bias_s && !std::isfinite(*sv.clock_bias_s)) ||
            (sv.clock_drift_sps && !std::isfinite(*sv.clock_drift_sps))) {
            return {GeometryStatus::InvalidInput,std::nullopt};
        }
        const double fraction_s = static_cast<double>(ns) / kNanosecondsPerSecond - transit;
        const Eigen::Vector3d q = rotate_to_reception(
            sv.position_ecef_m + sv.velocity_ecef_mps * fraction_s, transit, omega_e);
        const Eigen::Vector3d w = rotate_to_reception(sv.velocity_ecef_mps, transit, omega_e);
        const Eigen::Vector3d delta = q - antenna.position_ecef_m;
        const double range = delta.stableNorm();
        if (!std::isfinite(range) || range <= 1.0 || !w.allFinite()) {
            return {GeometryStatus::InvalidInput,std::nullopt};
        }
        const double next = range / kSpeedOfLightMps;
        if (std::abs(next - transit) <= kTransitToleranceS) {
            const Eigen::Vector3d u = delta / range;
            const double denominator = 1.0 + u.dot(w + earth_cross(q, omega_e)) / kSpeedOfLightMps;
            if (!std::isfinite(denominator) || denominator <= 0.5) {
                return {GeometryStatus::InvalidInput,std::nullopt};
            }
            const double rate = u.dot(w - antenna.velocity_ecef_mps) / denominator;
            const double transmit_rate = 1.0 - rate / kSpeedOfLightMps;
            if (!std::isfinite(rate) || !std::isfinite(transmit_rate)) {
                return {GeometryStatus::InvalidInput,std::nullopt};
            }
            return {GeometryStatus::Success,GpsLinkGeometry{reception_time,antenna,sv,
                transit,fraction_s,q,w,u,range,rate,denominator,-u/denominator,transmit_rate}};
        }
        transit = next;
    }
    return {GeometryStatus::NonConvergence,std::nullopt};
}

/**
 * @brief Adapt a fixed GPS broadcast record to the shared light-time solver.
 * @param ephemeris Selected record retained by value in the legacy result.
 * @param reception_time Physical reception GPST.
 * @param antenna ECEF antenna kinematics.
 * @return Broadcast geometry and propagation failure detail.
 */
GeometryResult solve_gps_geometry(const GpsBroadcastEphemeris& ephemeris,
                                  GnssTime reception_time,
                                  const AntennaKinematics& antenna) {
    const auto satellite=std::visit([](const auto& e){return e.satellite;},ephemeris);
    std::optional<OrbitStatus> failure;
    std::optional<SatelliteState> native;
    const auto result=solve_gps_link_geometry(satellite,reception_time,antenna,
        [&](GnssTime t)->std::optional<LinkSatelliteState> {
            const auto r=propagate_gps(ephemeris,t);
            if(!r.state) {failure=r.status;return std::nullopt;}
            native=r.state;
            const auto& s=*native;
            return LinkSatelliteState{s.satellite,s.time,s.position_ecef_m,s.velocity_ecef_mps,
                s.clock_bias_s,s.clock_drift_sps};
        });
    if(!result.geometry) return {result.status,std::nullopt,failure};
    const auto& g=*result.geometry;
    return {GeometryStatus::Success,GpsSignalGeometry{ephemeris,g.reception_time,g.antenna,
        *native,g.transit_time_s,g.satellite_position_at_reception_ecef_m,
        g.rotated_satellite_velocity_ecef_mps,g.line_of_sight_ecef,g.range_m,g.range_rate_mps,
        g.light_time_denominator,g.range_position_gradient,g.transmission_time_rate},std::nullopt};
}

/**
 * @brief Predict GPS L1 C/A and L5 I/Q observables using one physical link model.
 * @param geometry Shared geometry with clock state at transmit time.
 * @param observation Raw observation and tracking validity.
 * @param clock Receiver clock bias/drift in range units.
 * @param corrections Explicit propagation and other range terms.
 * @param health Independently established signal health.
 * @param code_bias Additive code bias at integer transmit epoch and its slope.
 * @param ambiguity_cycles Caller-managed float phase ambiguity in cycles.
 * @return Per-observable prediction, residual and conditional Jacobian.
 * @note Hold path corrections and product interval fixed in Jacobians. If satellite
 * clock drift is unavailable, hold clock bias fixed for the sub-ns adjustment and
 * code/phase position Jacobian; flag this approximation and reject Doppler.
 * No phase OSB or integer fixing is implied. Rate position derivative is absent.
 */
LinkObservationPrediction predict_gps_link_observation(
    const GpsLinkGeometry& geometry,const GnssObservation& observation,
    const ReceiverClock& clock,const PathCorrections& corrections,
    SignalHealth health,const std::optional<LinkCodeBias>& code_bias,
    std::optional<double> ambiguity_cycles) {
    const bool gps_sig = observation.signal==SignalId::GpsL1Ca ||
        observation.signal==SignalId::GpsL5I || observation.signal==SignalId::GpsL5Q;
    const bool gal_sig = observation.signal==SignalId::GalileoE1B ||
        observation.signal==SignalId::GalileoE1C || observation.signal==SignalId::GalileoE5aI ||
        observation.signal==SignalId::GalileoE5aQ || observation.signal==SignalId::GalileoE5bI ||
        observation.signal==SignalId::GalileoE5bQ;
    const bool bds_sig = observation.signal==SignalId::BeidouB1I ||
        observation.signal==SignalId::BeidouB3I || observation.signal==SignalId::BeidouB2aData ||
        observation.signal==SignalId::BeidouB2aPilot;
    const bool qzss_sig = observation.signal==SignalId::QzssL1Ca ||
        observation.signal==SignalId::QzssL5I || observation.signal==SignalId::QzssL5Q;
    const bool glo_sig = observation.signal==SignalId::GlonassG1Ca ||
        observation.signal==SignalId::GlonassG2Ca;
    if((!gps_sig && !gal_sig && !bds_sig && !qzss_sig && !glo_sig) ||
       !observation.has_supported_signal())
        return rejected_all(ObservationStatus::UnsupportedSignal);
    if(!(observation.satellite==geometry.satellite.satellite))
        return rejected_all(ObservationStatus::SatelliteMismatch);
    if(health!=SignalHealth::Healthy)
        return rejected_all(health==SignalHealth::Unhealthy?
            ObservationStatus::UnhealthySignal:ObservationStatus::UnknownHealth);
    if(!valid_context(geometry,clock)) return rejected_all(ObservationStatus::InvalidInput);
    if(!geometry.context || !(geometry.context->satellite==geometry.satellite.satellite) ||
       geometry.context->signal!=observation.signal ||
       geometry.context->transmit_time!=geometry.satellite.time ||
       geometry.context->model_id.empty() || geometry.context->clock_datum_id.empty() ||
       (geometry.context->mode!=ProductMode::Precise && geometry.context->mode!=ProductMode::Broadcast) ||
       (geometry.context->mode==ProductMode::Precise &&
        geometry.context->antenna_reference!=AntennaReference::SignalSpecificApc) ||
       (geometry.context->mode==ProductMode::Broadcast &&
        geometry.context->antenna_reference!=AntennaReference::BroadcastReferenceApc))
        return rejected_all(ObservationStatus::ModelContextMismatch);
    const bool precise=geometry.context->mode==ProductMode::Precise;
    const auto frequency=carrier_frequency_hz(observation.signal,observation.frequency_channel);
    if(!frequency) return rejected_all(ObservationStatus::UnsupportedSignal);
    const double lambda=kSpeedOfLightMps / *frequency;
    const double ratio=kL1FrequencyHz / *frequency;
    const double gamma=ratio*ratio;
    const double sv_drift=geometry.satellite.clock_drift_sps.value_or(0.0);
    std::optional<double> common;
    if(geometry.satellite.clock_bias_s && std::isfinite(clock.bias_m)) {
        const double sv_clock=*geometry.satellite.clock_bias_s+sv_drift*geometry.transmit_fraction_s;
        common=geometry.range_m+clock.bias_m-kSpeedOfLightMps*sv_clock;
    }
    ObservationJacobian range_jac;
    range_jac.position=(1.0+sv_drift)*geometry.range_position_gradient;
    range_jac.clock_bias=1.0;
    const bool delays=finite(corrections.ionosphere_l1_m) && finite(corrections.troposphere_m);
    auto result=rejected_all(ObservationStatus::MissingMeasurement);
    result.clock_bias_held_fixed=geometry.satellite.clock_bias_s && !geometry.satellite.clock_drift_sps;
    result.unspecified_path_corrections=
        (observation.pseudorange_m.usable() && corrections.code_availability==CorrectionAvailability::Unspecified) ||
        (observation.carrier_phase_cycles.usable() && corrections.phase_availability==CorrectionAvailability::Unspecified) ||
        (observation.doppler_hz.usable() && corrections.phase_rate_availability==CorrectionAvailability::Unspecified);
    if(observation.pseudorange_m.usable()) {
        if(!std::isfinite(clock.bias_m)) result.pseudorange=rejected(ObservationStatus::MissingReceiverClockBias);
        else if(!geometry.satellite.clock_bias_s) result.pseudorange=rejected(ObservationStatus::MissingClockBias);
        else if(!delays || !correction_available(corrections.code_availability,corrections.other_code_m,precise))
            result.pseudorange=rejected(ObservationStatus::MissingPathCorrection);
        else if(!code_bias) result.pseudorange=rejected(ObservationStatus::MissingCodeBias);
        else if(!code_bias->context || !same_context(*geometry.context,*code_bias->context))
            result.pseudorange=rejected(ObservationStatus::ModelContextMismatch);
        else if(!std::isfinite(code_bias->range_bias_m) || !std::isfinite(code_bias->rate_mps))
            result.pseudorange=rejected(ObservationStatus::InvalidInput);
        else {
            auto jac=range_jac;
            jac.position=(1.0+sv_drift-code_bias->rate_mps/kSpeedOfLightMps)*
                geometry.range_position_gradient;
            const double b=code_bias->range_bias_m+code_bias->rate_mps*geometry.transmit_fraction_s;
            const double prediction=*common+*corrections.troposphere_m+
                gamma* *corrections.ionosphere_l1_m+corrections.other_code_m+b;
            result.pseudorange=predicted_row(*observation.pseudorange_m.value,prediction,jac);
        }
    }
    if(observation.carrier_phase_cycles.usable()) {
        if(observation.tracking.cycle_slip.value_or(false))
            result.carrier_phase=rejected(ObservationStatus::CycleSlip);
        else if(!observation.tracking.half_cycle_resolved.value_or(false))
            result.carrier_phase=rejected(ObservationStatus::UnresolvedHalfCycle);
        else if(!finite(ambiguity_cycles))
            result.carrier_phase=rejected(ObservationStatus::MissingAmbiguity);
        else if(!std::isfinite(clock.bias_m)) result.carrier_phase=rejected(ObservationStatus::MissingReceiverClockBias);
        else if(!geometry.satellite.clock_bias_s) result.carrier_phase=rejected(ObservationStatus::MissingClockBias);
        else if(!delays || !correction_available(corrections.phase_availability,corrections.other_phase_m,precise))
            result.carrier_phase=rejected(ObservationStatus::MissingPathCorrection);
        else {
            auto jac=range_jac;
            jac.ambiguity_cycles=lambda;
            const double prediction=*common+*corrections.troposphere_m-
                gamma* *corrections.ionosphere_l1_m+lambda* *ambiguity_cycles+corrections.other_phase_m;
            result.carrier_phase=predicted_row(lambda* *observation.carrier_phase_cycles.value,
                prediction,jac);
        }
    }
    if(observation.doppler_hz.usable()) {
        if(!std::isfinite(clock.drift_mps)) result.range_rate=rejected(ObservationStatus::MissingReceiverClockDrift);
        else if(!geometry.satellite.clock_drift_sps)
            result.range_rate=rejected(ObservationStatus::MissingClockDrift);
        else if(!finite(corrections.ionosphere_l1_rate_mps) || !finite(corrections.troposphere_rate_mps) ||
                !correction_available(corrections.phase_rate_availability,corrections.other_phase_rate_mps,precise))
            result.range_rate=rejected(ObservationStatus::MissingPathCorrection);
        else {
            ObservationJacobian jac;
            jac.velocity=(1.0+sv_drift)*geometry.range_position_gradient;
            jac.clock_drift=1.0;
            const double prediction=geometry.range_rate_mps+clock.drift_mps-
                kSpeedOfLightMps*sv_drift*geometry.transmission_time_rate+
                *corrections.troposphere_rate_mps-gamma* *corrections.ionosphere_l1_rate_mps+
                corrections.other_phase_rate_mps;
            result.range_rate=predicted_row(-lambda* *observation.doppler_hz.value,prediction,jac);
        }
    }
    return result;
}

/**
 * @brief Preserve the broadcast API while sharing all observation equations.
 * @param geometry Solved fixed broadcast link.
 * @param observation Raw GPS observation.
 * @param clock Receiver clock.
 * @param corrections Path corrections.
 * @param l5_health Independently selected L5 health; legacy L1 health is caller QC.
 * @param l5_bias CNAV ISC metadata.
 * @param ambiguity_cycles Caller-managed phase ambiguity.
 * @return Broadcast predictions and native broadcast code-bias provenance.
 */
GpsObservationPrediction predict_gps_observation(
    const GpsSignalGeometry& geometry,const GnssObservation& observation,
    const ReceiverClock& clock,const PathCorrections& corrections,
    SignalHealth l5_health,const std::optional<L5BiasRecord>& l5_bias,
    std::optional<double> ambiguity_cycles) {
    const bool l5=observation.signal==SignalId::GpsL5I || observation.signal==SignalId::GpsL5Q ||
        observation.signal==SignalId::QzssL5I || observation.signal==SignalId::QzssL5Q;
    const auto health=l5?l5_health:SignalHealth::Healthy;
    const auto orbit_satellite=std::visit([](const auto& e){return e.satellite;},geometry.ephemeris);
    if(!(orbit_satellite==geometry.satellite.satellite)) {
        const auto p=rejected_all(ObservationStatus::SatelliteMismatch);
        return {p.pseudorange,p.carrier_phase,p.range_rate,std::nullopt};
    }
    double fraction;
    try {
        fraction=geometry.reception_time.difference_seconds(geometry.satellite.time)-
            geometry.transit_time_s;
    } catch(const std::overflow_error&) {
        const auto p=rejected_all(ObservationStatus::InvalidInput);
        return {p.pseudorange,p.carrier_phase,p.range_rate,std::nullopt};
    }
    const auto& s=geometry.satellite;
    const auto source=std::visit([](const auto& e){return e.source_id;},geometry.ephemeris);
    const bool is_galileo=std::holds_alternative<GalileoEphemeris>(geometry.ephemeris);
    const bool is_beidou=std::holds_alternative<BeidouEphemeris>(geometry.ephemeris) ||
        std::holds_alternative<BeidouCnav2Ephemeris>(geometry.ephemeris);
    const bool is_qzss=orbit_satellite.constellation==Constellation::Qzss;
    const bool is_glonass=std::holds_alternative<GlonassEphemeris>(geometry.ephemeris);
    ObservationModelContext context{ProductMode::Broadcast,s.satellite,observation.signal,s.time,
        is_galileo?"galileo-broadcast":(is_beidou?"beidou-broadcast":
            (is_qzss?"qzss-broadcast":(is_glonass?"glonass-broadcast":"gps-broadcast"))),
        is_galileo?"galileo-broadcast-if-reference":
            (is_beidou?"beidou-broadcast-b3i-reference":
            (is_qzss?"qzss-broadcast-if-reference":
            (is_glonass?"glonass-broadcast-if-reference":"gps-broadcast-if-reference"))),
        geometry.antenna_reference,{source},{source}};
    context.product_family=is_galileo?"Galileo broadcast":
        (is_beidou?"BeiDou broadcast":(is_qzss?"QZSS broadcast":
        (is_glonass?"GLONASS broadcast":"GPS broadcast")));
    context.frame=is_galileo?"GTRF broadcast":
        (is_beidou?"CGCS2000 broadcast":(is_glonass?"PZ-90 broadcast":"WGS84 broadcast"));
    context.broadcast_record_id=std::visit([](const auto& e){
        return e.source_id+":"+std::to_string(e.source_line);
    },geometry.ephemeris);
    const GpsLinkGeometry link{geometry.reception_time,geometry.antenna,
        {s.satellite,s.time,s.position_ecef_m,s.velocity_ecef_mps,s.clock_bias_s,s.clock_drift_sps},
        geometry.transit_time_s,fraction,geometry.satellite_position_at_reception_ecef_m,
        geometry.rotated_satellite_velocity_ecef_mps,geometry.line_of_sight_ecef,geometry.range_m,
        geometry.range_rate_mps,geometry.light_time_denominator,geometry.range_position_gradient,
        geometry.transmission_time_rate,context};
    std::optional<GpsCodeBias> b;
    std::optional<LinkCodeBias> bias;
    if(is_galileo) {
        if(const auto bgd_m=galileo_code_bias_m(std::get<GalileoEphemeris>(geometry.ephemeris),
                                                observation.signal)) {
            bias=LinkCodeBias{*bgd_m,0,context};
        }
    } else if(std::holds_alternative<BeidouEphemeris>(geometry.ephemeris)) {
        if(const auto tgd_m=beidou_code_bias_m(std::get<BeidouEphemeris>(geometry.ephemeris),
                                               observation.signal)) {
            bias=LinkCodeBias{*tgd_m,0,context};
        }
    } else if(std::holds_alternative<BeidouCnav2Ephemeris>(geometry.ephemeris)) {
        if(const auto tgd_m=beidou_cnav2_code_bias_m(
               std::get<BeidouCnav2Ephemeris>(geometry.ephemeris),observation.signal)) {
            bias=LinkCodeBias{*tgd_m,0,context};
        }
    } else if(is_glonass) {
        bias=LinkCodeBias{0.0,0,context};
    } else {
        b=gps_code_bias(geometry.ephemeris,observation.signal,l5_bias);
        if(b) bias=LinkCodeBias{b->predicted_range_bias_m,0,context};
    }
    const auto p=predict_gps_link_observation(link,observation,clock,corrections,health,bias,
        ambiguity_cycles);
    return {p.pseudorange,p.carrier_phase,p.range_rate,
        p.pseudorange.status==ObservationStatus::Success?b:std::nullopt,
        p.unspecified_path_corrections,context};
}

}
