#include "navref/gnss/atmosphere.hpp"

#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <variant>

namespace navref::gnss {
namespace {

constexpr double kMinElevationRad = 5.0 * kPi / 180.0;

struct LinkGeometryView {
    Eigen::Vector3d position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d line_of_sight_ecef{Eigen::Vector3d::Zero()};
    GnssTime reception_time{GnssTime::from_gpst_ns(0)};
};

/** @brief Extract reception-epoch antenna position and LOS from a selected link.
 * @param link Product-selected observation.
 * @return Geometry view, or absence when the link variant is unsupported. */
std::optional<LinkGeometryView> link_geometry_view(const EpochProductLink& link) {
    if (const auto* precise = std::get_if<PreciseLinkGeometry>(&link.geometry)) {
        return LinkGeometryView{precise->link.antenna.position_ecef_m,
                                precise->link.line_of_sight_ecef,
                                precise->link.reception_time};
    }
    if (const auto* broadcast = std::get_if<GpsSignalGeometry>(&link.geometry)) {
        return LinkGeometryView{broadcast->antenna.position_ecef_m,
                                broadcast->line_of_sight_ecef,
                                broadcast->reception_time};
    }
    return std::nullopt;
}

/** @brief Map a zenith residual sigma to a simple slant sigma.
 * @param zenith_sigma_m Nonnegative zenith residual.
 * @param elevation_rad Elevation in radians.
 * @return Slant residual sigma, or absence outside the mapping domain. */
std::optional<double> slant_sigma(double zenith_sigma_m, double elevation_rad) {
    if (!std::isfinite(zenith_sigma_m) || zenith_sigma_m < 0.0 ||
        !std::isfinite(elevation_rad) || elevation_rad < kMinElevationRad) {
        return std::nullopt;
    }
    const double mapped = zenith_sigma_m / std::sin(elevation_rad);
    if (!std::isfinite(mapped) || mapped < 0.0) {
        return std::nullopt;
    }
    return mapped;
}

}

/**
 * @brief Validate a broadcast atmosphere policy.
 * @param policy Weather, ionosphere selection and residual budgets.
 * @return True when all numeric parameters and model bindings are admissible.
 */
bool valid_broadcast_atmosphere_policy(const BroadcastAtmospherePolicy& policy) noexcept {
    const bool weather_ok = std::isfinite(policy.weather.pressure_hpa) &&
        policy.weather.pressure_hpa > 0.0 && policy.weather.pressure_hpa <= 1200.0 &&
        std::isfinite(policy.weather.temperature_k) &&
        policy.weather.temperature_k >= 180.0 && policy.weather.temperature_k <= 330.0 &&
        std::isfinite(policy.weather.relative_humidity) &&
        policy.weather.relative_humidity >= 0.0 && policy.weather.relative_humidity <= 1.0;
    const bool residuals_ok = std::isfinite(policy.tropo_residual_zenith_sigma_m) &&
        policy.tropo_residual_zenith_sigma_m >= 0.0 &&
        std::isfinite(policy.klobuchar_residual_fraction) &&
        policy.klobuchar_residual_fraction > 0.0 &&
        std::isfinite(policy.gim_fallback_zenith_sigma_m) &&
        policy.gim_fallback_zenith_sigma_m > 0.0 &&
        std::isfinite(policy.gim_residual_zenith_sigma_m) &&
        policy.gim_residual_zenith_sigma_m > 0.0 &&
        std::isfinite(policy.neglected_iono_zenith_sigma_m) &&
        policy.neglected_iono_zenith_sigma_m > 0.0;
    const bool names_ok = !policy.tropo_source_id.empty() && !policy.gim_source_id.empty() &&
        !policy.klobuchar_source_id.empty();
    if (!weather_ok || !residuals_ok || !names_ok) {
        return false;
    }
    if (policy.ionosphere == IonosphereModel::None) {
        return true;
    }
    if (policy.ionosphere == IonosphereModel::Klobuchar) {
        return policy.klobuchar && valid_klobuchar_coefficients(*policy.klobuchar);
    }
    if (policy.ionosphere == IonosphereModel::Gim) {
        if (policy.gim == nullptr) {
            return false;
        }
        if (policy.allow_klobuchar_fallback) {
            return policy.klobuchar && valid_klobuchar_coefficients(*policy.klobuchar);
        }
        return true;
    }
    return false;
}

/**
 * @brief Evaluate Saastamoinen troposphere and the selected ionosphere model.
 * @param link Selected epoch product link with reception-epoch geometry.
 * @param policy Explicit atmosphere configuration.
 * @return Path corrections, residual provenance and look angles, or absence
 * when a required model cannot be evaluated at the current geometry.
 */
std::optional<BroadcastAtmosphereEvaluation> evaluate_broadcast_atmosphere(
    const EpochProductLink& link,
    const BroadcastAtmospherePolicy& policy) {
    if (!valid_broadcast_atmosphere_policy(policy)) {
        return std::nullopt;
    }
    const auto geometry = link_geometry_view(link);
    if (!geometry) {
        return std::nullopt;
    }
    BroadcastAtmosphereEvaluation out;
    try {
        out.receiver = atlas::ecef_to_geodetic(geometry->position_ecef_m);
        out.look_angles = look_angles(out.receiver, geometry->line_of_sight_ecef);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    if (out.look_angles.elevation_rad < kMinElevationRad) {
        return std::nullopt;
    }
    const auto tropo = saastamoinen_delay_m(
        out.receiver, out.look_angles.elevation_rad, policy.weather);
    if (!tropo) {
        return std::nullopt;
    }
    const auto tropo_sigma = slant_sigma(
        policy.tropo_residual_zenith_sigma_m, out.look_angles.elevation_rad);
    if (!tropo_sigma) {
        return std::nullopt;
    }

    out.corrections.troposphere_m = *tropo;
    out.corrections.code_availability = CorrectionAvailability::Applied;
    out.corrections.phase_availability = CorrectionAvailability::Applied;
    out.correction_context.troposphere_source_id = policy.tropo_source_id;
    out.correction_context.slant_tropo_sigma_m = *tropo_sigma;

    if (policy.ionosphere == IonosphereModel::None) {
        const auto iono_sigma = slant_sigma(
            policy.neglected_iono_zenith_sigma_m, out.look_angles.elevation_rad);
        if (!iono_sigma) {
            return std::nullopt;
        }
        out.corrections.ionosphere_l1_m = 0.0;
        out.correction_context.ionosphere_source = IonosphereCorrectionSource::ExplicitlyNeglected;
        out.correction_context.ionosphere_source_id = "unmodeled";
        out.correction_context.slant_iono_l1_sigma_m = *iono_sigma;
        return out;
    }

    std::optional<double> iono_delay;
    std::optional<double> iono_sigma;
    std::string iono_id;
    if (policy.ionosphere == IonosphereModel::Gim) {
        const auto gim = policy.gim->evaluate(
            geometry->reception_time, out.receiver, out.look_angles, policy.gim_policy);
        if (gim.status == GimStatus::Success && gim.estimate) {
            iono_delay = gim.estimate->delay_l1_m;
            iono_id = policy.gim_source_id;
            iono_sigma = slant_sigma(
                policy.gim_residual_zenith_sigma_m, out.look_angles.elevation_rad);
            if (iono_sigma && gim.estimate->rms_l1_m && std::isfinite(*gim.estimate->rms_l1_m) &&
                *gim.estimate->rms_l1_m > *iono_sigma) {
                iono_sigma = *gim.estimate->rms_l1_m;
            }
        } else if (policy.allow_klobuchar_fallback && policy.klobuchar) {
            iono_delay = klobuchar_delay_l1_m(
                out.receiver, out.look_angles.azimuth_rad, out.look_angles.elevation_rad,
                geometry->reception_time, *policy.klobuchar);
            iono_id = policy.klobuchar_source_id;
        } else {
            return std::nullopt;
        }
    } else {
        iono_delay = klobuchar_delay_l1_m(
            out.receiver, out.look_angles.azimuth_rad, out.look_angles.elevation_rad,
            geometry->reception_time, *policy.klobuchar);
        iono_id = policy.klobuchar_source_id;
    }
    if (!iono_delay || !std::isfinite(*iono_delay) || *iono_delay < 0.0) {
        return std::nullopt;
    }
    if (!iono_sigma) {
        const double residual = std::max(
            policy.klobuchar_residual_fraction * *iono_delay,
            0.5);
        iono_sigma = residual;
    }
    if (!iono_sigma || !std::isfinite(*iono_sigma) || *iono_sigma <= 0.0) {
        return std::nullopt;
    }
    out.corrections.ionosphere_l1_m = *iono_delay;
    out.correction_context.ionosphere_source = IonosphereCorrectionSource::ExternalIndependent;
    out.correction_context.ionosphere_source_id = std::move(iono_id);
    out.correction_context.slant_iono_l1_sigma_m = *iono_sigma;
    return out;
}

/**
 * @brief Evaluate atmosphere delays only, without residual provenance.
 * @param link Selected epoch product link with reception-epoch geometry.
 * @param policy Explicit atmosphere configuration.
 * @return Path corrections with applied code/phase delays, or absence.
 */
std::optional<PathCorrections> evaluate_broadcast_path_corrections(
    const EpochProductLink& link,
    const BroadcastAtmospherePolicy& policy) {
    const auto evaluation = evaluate_broadcast_atmosphere(link, policy);
    if (!evaluation) {
        return std::nullopt;
    }
    return evaluation->corrections;
}

}
