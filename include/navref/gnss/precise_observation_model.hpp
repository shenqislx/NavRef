#pragma once

#include "navref/gnss/observation_model.hpp"
#include "navref/gnss/precise_bias.hpp"

#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace navref::gnss {

enum class OrbitReference { CenterOfMass, AntennaPhaseCenter };
enum class PeriodicRelativity { Excluded, Included };

/* Caller-attested compatibility, not an automatic frame or datum transform.
 * frame is the declared SP3 frame and the receiver antenna coordinates must
 * already be expressed in that frame. For native APC, identify its exact
 * signal; an IF-reference APC is not implicitly an individual signal APC. */
struct PreciseModelBinding {
    std::string model_id;
    std::string frame;
    std::vector<std::string> orbit_source_ids;
    std::vector<std::string> clock_source_ids;
    ClockDatum clock_datum;
    OrbitReference orbit_reference;
    PeriodicRelativity periodic_relativity;
    std::optional<SignalId> native_apc_signal;
    std::string antenna_model_id;
};

/* ECEF CoM-to-signal-APC offset and its coordinate-time derivative.
 * Caller must use a compatible antenna calibration and attitude model.
 * PCV, wind-up and receiver corrections are separate path terms. */
struct SatelliteAntennaOffset {
    SatelliteId satellite;
    SignalId signal;
    GnssTime time;
    std::string frame;
    std::string source_id;
    Eigen::Vector3d offset_ecef_m;
    Eigen::Vector3d offset_rate_ecef_mps;
};

using SatelliteAntennaEvaluator = std::function<std::optional<SatelliteAntennaOffset>(
    SatelliteId, SignalId, GnssTime)>;

enum class PreciseModelStatus {
    Success, UnsupportedSignal, InvalidBinding, MissingOrbit, MissingClock,
    IncompatibleProducts, MissingAntennaOffset, InvalidAntennaOffset,
    ProductBoundary, NumericalFailure, GeometryFailure
};

struct PreciseLinkGeometry {
    GpsLinkGeometry link;
    SignalId signal;
    PreciseOrbit native_orbit;
    PreciseClock native_clock;
    std::optional<SatelliteAntennaOffset> antenna_offset;
    std::string model_id;
    double applied_relativity_s;
    double applied_relativity_rate_sps;
    PreciseBiasResult code_bias;
};

struct PreciseLinkResult {
    PreciseModelStatus status;
    GeometryStatus geometry_status;
    std::optional<PreciseLinkGeometry> geometry;
    std::optional<PreciseStatus> orbit_status;
    std::optional<PreciseStatus> clock_status;
    std::optional<PreciseStatus> clock_drift_status;
};

[[nodiscard]] PreciseLinkResult solve_precise_gps_geometry(
    const PreciseProducts& products, const PreciseBiasStore& biases,
    const PreciseModelBinding& binding, SatelliteId satellite, SignalId signal,
    GnssTime reception_time, const AntennaKinematics& antenna,
    const SatelliteAntennaEvaluator& antenna_evaluator = {},
    const std::optional<OrbitInterpolationContext>& orbit_context = std::nullopt);

[[nodiscard]] LinkObservationPrediction predict_precise_gps_observation(
    const PreciseLinkGeometry& geometry, const GnssObservation& observation,
    const ReceiverClock& clock, const PathCorrections& corrections,
    SignalHealth health, std::optional<double> ambiguity_cycles);

}
