#include "navref/gnss/precise_observation_model.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace navref::gnss {
namespace {

/** @brief Check the implemented GPS observation subset. @param signal Exact signal.
 * @return True for L1 C/A or L5 I/Q. */
bool supported(SignalId signal) {
    return signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I ||
        signal==SignalId::GpsL5Q;
}

/** @brief Compare explicitly declared clock datums. @param a First datum.
 * @param b Second datum. @return Exact compatibility. */
bool same_datum(const ClockDatum& a,const ClockDatum& b) {
    return a.datum_id==b.datum_id && a.reference1==b.reference1 &&
        a.reference2==b.reference2 && a.product_family==b.product_family;
}

/** @brief Validate nonempty unique source identities. @param ids Source IDs.
 * @return True for a nonempty unique list. */
bool valid_sources(const std::vector<std::string>& ids) {
    const std::set<std::string> unique(ids.begin(),ids.end());
    return !ids.empty() && unique.size()==ids.size() && !unique.count("");
}

/** @brief Check that all contributing source identities are explicitly allowed.
 * @param allowed Attested source list. @param primary Native primary source.
 * @param actual All native contributors. @return True for complete membership. */
bool allowed_sources(const std::vector<std::string>& allowed,const std::string& primary,
                     const std::vector<std::string>& actual) {
    return valid_sources(actual) &&
        std::find(actual.begin(),actual.end(),primary)!=actual.end() &&
        std::all_of(actual.begin(),actual.end(),[&](const auto& id){
            return std::find(allowed.begin(),allowed.end(),id)!=allowed.end();
        });
}

/** @brief Validate caller-declared model compatibility and supported reference policy.
 * @param b Binding. @param signal Requested signal.
 * @return True when all required conventions are explicit. */
bool valid_binding(const PreciseModelBinding& b,SignalId signal) {
    if(b.model_id.empty() || b.frame.empty() || !valid_sources(b.orbit_source_ids) ||
       !valid_sources(b.clock_source_ids) || b.clock_datum.datum_id.empty() ||
       b.clock_datum.product_family.empty() || b.clock_datum.reference1.empty() ||
       b.clock_datum.reference2.empty() ||
       b.clock_datum.reference1==b.clock_datum.reference2 ||
       (b.periodic_relativity!=PeriodicRelativity::Excluded &&
        b.periodic_relativity!=PeriodicRelativity::Included)) return false;
    if(b.orbit_reference==OrbitReference::CenterOfMass)
        return !b.native_apc_signal && !b.antenna_model_id.empty();
    if(b.orbit_reference==OrbitReference::AntennaPhaseCenter)
        return b.native_apc_signal && *b.native_apc_signal==signal &&
            b.periodic_relativity==PeriodicRelativity::Included &&
            b.antenna_model_id.empty();
    return false;
}

/** @brief Construct unavailable observations for a common model rejection.
 * @param status Failure reason. @return No numerical rows. */
LinkObservationPrediction rejected(ObservationStatus status) {
    const ObservationPrediction row{status,std::nullopt};
    return {row,row,row,false};
}

/** @brief Validate a resolved precise code bias against its actual link and clock.
 * @param g Solved precise context. @param b Bias result.
 * @return True only for the same signal, satellite, transmit epoch and datum. */
bool matching_bias(const PreciseLinkGeometry& g,const PreciseCodeBias& b) {
    const auto definition=signal_definition(g.signal);
    return definition && g.native_clock.datum &&
        b.satellite==g.link.satellite.satellite && b.query_time==g.link.satellite.time &&
        b.observation_code=="C"+std::string(definition->rinex_suffix) &&
        same_datum(b.clock_datum,*g.native_clock.datum) &&
        b.datum_id==g.native_clock.datum->datum_id &&
        b.clock_source_ids==g.native_clock.source_ids && !b.source_id.empty() &&
        (!b.valid_from || *b.valid_from<=b.query_time) &&
        (!b.valid_until || b.query_time<*b.valid_until) &&
        std::isfinite(b.predicted_range_bias_m) && std::isfinite(b.rate_mps);
}

}

/**
 * @brief Adapt native precise products to the common GPS light-time model.
 * @param products Immutable compatible SP3/CLK provider.
 * @param biases Datum-bound BIA store.
 * @param binding Explicit frame, orbit reference, clock and antenna conventions.
 * @param satellite GPS satellite identity. @param signal Exact L1/L5 signal.
 * @param reception_time Physical GPST reception epoch.
 * @param antenna Receiver antenna kinematics in the declared SP3 frame.
 * @param antenna_evaluator Compatible CoM-to-APC offset evaluator.
 * @param orbit_context Optional local polynomial lock from a previous linearization.
 * @return Shared geometry and native product provenance, or explicit failure.
 * @note For CoM orbits compute any excluded periodic relativity from native CoM
 * position, velocity and acceleration, never the corrected signal APC state.
 * Native APC is supported only for the identical signal and a clock already
 * including periodic relativity; no implicit use of an IF APC or zero offset.
 * During light-time iteration use only orbit and antenna geometry, with fixed
 * interpolation nodes. Query CLK and BIA at the converged transmit epoch.
 * Code-bias availability is independent of geometry, phase and Doppler.
 */
PreciseLinkResult solve_precise_gps_geometry(
    const PreciseProducts& products,const PreciseBiasStore& biases,
    const PreciseModelBinding& binding,SatelliteId satellite,SignalId signal,
    GnssTime reception_time,const AntennaKinematics& antenna,
    const SatelliteAntennaEvaluator& antenna_evaluator,
    const std::optional<OrbitInterpolationContext>& orbit_context) {
    PreciseLinkResult result{PreciseModelStatus::GeometryFailure,GeometryStatus::InvalidInput,
        std::nullopt,std::nullopt,std::nullopt,std::nullopt};
    if(!supported(signal) || satellite.constellation!=Constellation::Gps ||
       satellite.number<1 || satellite.number>32) {
        result.status=PreciseModelStatus::UnsupportedSignal;
        return result;
    }
    if(!valid_binding(binding,signal)) {
        result.status=PreciseModelStatus::InvalidBinding;
        return result;
    }
    std::optional<PreciseOrbit> orbit;
    auto locked=orbit_context;
    std::optional<SatelliteAntennaOffset> offset;
    double relativity=0,relativity_rate=0;
    const auto solved=solve_gps_link_geometry(satellite,reception_time,antenna,
        [&](GnssTime t)->std::optional<LinkSatelliteState> {
            const auto native=products.evaluate_orbit(satellite,t,locked);
            result.orbit_status=native.status;
            if(!native.orbit) {
                result.status=locked?PreciseModelStatus::ProductBoundary:PreciseModelStatus::MissingOrbit;
                return std::nullopt;
            }
            const auto& o=*native.orbit;
            if(o.frame!=binding.frame || !o.interpolation_context ||
               !allowed_sources(binding.orbit_source_ids,o.source_id,o.source_ids)) {
                result.status=PreciseModelStatus::IncompatibleProducts;
                return std::nullopt;
            }
            locked=o.interpolation_context;
            LinkSatelliteState state{satellite,t,o.position_ecef_m,o.velocity_ecef_mps,
                std::nullopt,std::nullopt};
            offset.reset();
            if(binding.orbit_reference==OrbitReference::CenterOfMass) {
                if(!antenna_evaluator) {
                    result.status=PreciseModelStatus::MissingAntennaOffset;
                    return std::nullopt;
                }
                offset=antenna_evaluator(satellite,signal,t);
                if(!offset) {
                    result.status=PreciseModelStatus::MissingAntennaOffset;
                    return std::nullopt;
                }
                if(!(offset->satellite==satellite) || offset->signal!=signal || offset->time!=t ||
                   offset->frame!=binding.frame || offset->source_id!=binding.antenna_model_id ||
                   !offset->offset_ecef_m.allFinite() || !offset->offset_rate_ecef_mps.allFinite()) {
                    result.status=PreciseModelStatus::InvalidAntennaOffset;
                    return std::nullopt;
                }
                state.position_ecef_m+=offset->offset_ecef_m;
                state.velocity_ecef_mps+=offset->offset_rate_ecef_mps;
            }
            if(!state.position_ecef_m.allFinite() || !state.velocity_ecef_mps.allFinite() ||
               !o.acceleration_ecef_mps2.allFinite()) {
                result.status=PreciseModelStatus::NumericalFailure;
                return std::nullopt;
            }
            orbit=o;
            result.status=PreciseModelStatus::GeometryFailure;
            return state;
        });
    result.geometry_status=solved.status;
    if(!solved.geometry) return result;
    auto g=*solved.geometry;
    const auto t=g.satellite.time;
    /* The geometric convergence tolerance is 1e-13 s. Do not extend a lone
     * clock sample or the final valid segment past its end, except numerical
     * equality within that same tolerance. */
    constexpr double kBoundaryToleranceS=1e-13;
    if(t==orbit->last_epoch && g.transmit_fraction_s>kBoundaryToleranceS) {
        result.status=PreciseModelStatus::ProductBoundary;
        return result;
    }
    const auto native=products.evaluate_clock(satellite,t);
    result.clock_status=native.status;
    result.clock_drift_status=native.drift_status;
    if(!native.clock) {result.status=PreciseModelStatus::MissingClock;return result;}
    const auto& clock=*native.clock;
    if(!clock.datum || !same_datum(*clock.datum,binding.clock_datum) ||
       !(clock.satellite==satellite) || !clock.query_time || *clock.query_time!=t ||
       !allowed_sources(binding.clock_source_ids,clock.source_id,clock.source_ids)) {
        result.status=PreciseModelStatus::IncompatibleProducts;
        return result;
    }
    if(t==clock.last_epoch && g.transmit_fraction_s>kBoundaryToleranceS) {
        result.status=PreciseModelStatus::ProductBoundary;
        return result;
    }
    if(binding.periodic_relativity==PeriodicRelativity::Excluded) {
        constexpr double factor=-2.0/(kSpeedOfLightMps*kSpeedOfLightMps);
        const auto& r=orbit->position_ecef_m;
        const auto& v=orbit->velocity_ecef_mps;
        const auto& a=orbit->acceleration_ecef_mps2;
        relativity=factor*r.dot(v);
        relativity_rate=factor*(v.squaredNorm()+r.dot(a));
    }
    g.satellite.clock_bias_s=clock.bias_s+relativity;
    g.satellite.clock_drift_sps=clock.drift_sps;
    if(g.satellite.clock_drift_sps) *g.satellite.clock_drift_sps+=relativity_rate;
    if(!std::isfinite(*g.satellite.clock_bias_s) || !std::isfinite(relativity_rate) ||
       (g.satellite.clock_drift_sps && !std::isfinite(*g.satellite.clock_drift_sps))) {
        result.status=PreciseModelStatus::NumericalFailure;
        return result;
    }
    g.context=ObservationModelContext{ProductMode::Precise,satellite,signal,t,binding.model_id,
        binding.clock_datum.datum_id,AntennaReference::SignalSpecificApc,
        orbit->source_ids,clock.source_ids};
    g.context->clock_reference1=binding.clock_datum.reference1;
    g.context->clock_reference2=binding.clock_datum.reference2;
    g.context->product_family=binding.clock_datum.product_family;
    g.context->frame=binding.frame;
    g.context->antenna_model_id=binding.antenna_model_id;
    g.context->orbit_nodes=orbit->interpolation_context->nodes;
    g.context->clock_segment=std::make_pair(clock.first_epoch,clock.last_epoch);
    auto bias=biases.code_bias(satellite,signal,t,clock);
    result.geometry=PreciseLinkGeometry{g,signal,*orbit,clock,offset,binding.model_id,
        relativity,relativity_rate,std::move(bias)};
    result.status=PreciseModelStatus::Success;
    return result;
}

/**
 * @brief Predict precise GPS observations with the shared physical equations.
 * @param geometry Signal-specific precise link and native product provenance.
 * @param observation Raw measurement for that exact satellite and signal.
 * @param clock Receiver clock in range units. @param corrections Path corrections.
 * @param health Independently established signal health.
 * @param ambiguity_cycles Float ambiguity in this model datum, not a fixed integer.
 * @return Separate code, phase and Doppler predictions with explicit availability.
 * @note Only compatible precise code bias is supplied to the common equations.
 * No broadcast TGD/ISC, no code-bias rate in carrier Doppler, no phase OSB.
 * Caller must reset or transform ambiguity/clock/ionosphere states on datum changes.
 */
LinkObservationPrediction predict_precise_gps_observation(
    const PreciseLinkGeometry& geometry,const GnssObservation& observation,
    const ReceiverClock& clock,const PathCorrections& corrections,
    SignalHealth health,std::optional<double> ambiguity_cycles) {
    if(observation.signal!=geometry.signal) return rejected(ObservationStatus::UnsupportedSignal);
    if(!(observation.satellite==geometry.link.satellite.satellite))
        return rejected(ObservationStatus::SatelliteMismatch);
    const auto& ctx=geometry.link.context;
    if(!ctx || ctx->mode!=ProductMode::Precise || ctx->model_id!=geometry.model_id ||
       ctx->antenna_reference!=AntennaReference::SignalSpecificApc ||
       !geometry.native_clock.datum ||
       ctx->clock_datum_id!=geometry.native_clock.datum->datum_id ||
       ctx->clock_reference1!=geometry.native_clock.datum->reference1 ||
       ctx->clock_reference2!=geometry.native_clock.datum->reference2 ||
       ctx->product_family!=geometry.native_clock.datum->product_family ||
       ctx->frame!=geometry.native_orbit.frame ||
       ctx->clock_segment!=std::make_optional(std::make_pair(
           geometry.native_clock.first_epoch,geometry.native_clock.last_epoch)) ||
       (geometry.antenna_offset && ctx->antenna_model_id!=geometry.antenna_offset->source_id) ||
       ctx->orbit_sources!=geometry.native_orbit.source_ids ||
       ctx->clock_sources!=geometry.native_clock.source_ids ||
       !(geometry.native_clock.satellite==geometry.link.satellite.satellite) ||
       !geometry.native_clock.query_time ||
       *geometry.native_clock.query_time!=geometry.link.satellite.time ||
       !geometry.native_orbit.interpolation_context ||
       !(geometry.native_orbit.interpolation_context->satellite==geometry.link.satellite.satellite) ||
       ctx->orbit_nodes!=geometry.native_orbit.interpolation_context->nodes)
        return rejected(ObservationStatus::ModelContextMismatch);
    std::optional<LinkCodeBias> bias;
    if(geometry.code_bias.status==PreciseBiasStatus::Success && geometry.code_bias.bias &&
       matching_bias(geometry,*geometry.code_bias.bias)) {
        const auto& b=*geometry.code_bias.bias;
        bias=LinkCodeBias{b.predicted_range_bias_m,b.rate_mps,ctx};
    }
    return predict_gps_link_observation(geometry.link,observation,clock,corrections,
        health,bias,ambiguity_cycles);
}

}
