#pragma once

#include "navref/gnss/gim.hpp"
#include "navref/gnss/klobuchar.hpp"
#include "navref/gnss/observation_model.hpp"
#include "navref/gnss/stochastic_model.hpp"

#include <optional>
#include <string>

namespace navref::gnss {

enum class IonosphereModel { None, Klobuchar, Gim };

/* Explicit broadcast atmosphere configuration. Meteorology is caller-supplied;
 * there is no hidden standard atmosphere. GIM is preferred when a provider is
 * attached. Klobuchar is an explicit fallback, never a silent substitute after
 * a GIM coverage failure unless allow_klobuchar_fallback is true. */
struct BroadcastAtmospherePolicy {
    SurfaceWeather weather{1013.25, 288.15, 0.50};
    IonosphereModel ionosphere{IonosphereModel::None};
    std::optional<KlobucharCoefficients> klobuchar{};
    const GimProvider* gim{nullptr};
    GimPolicy gim_policy{};
    bool allow_klobuchar_fallback{false};
    /* Residual zenith sigmas after applying the selected models, in metres. */
    double tropo_residual_zenith_sigma_m{0.05};
    double klobuchar_residual_fraction{0.50};
    /* Kept for callers that still name the previous GIM fallback budget.
     * Measurement sigma uses gim_residual_zenith_sigma_m. */
    double gim_fallback_zenith_sigma_m{0.80};
    /* Post-GIM residual zenith sigma. Mapped RMS may raise this floor, not lower it. */
    double gim_residual_zenith_sigma_m{4.00};
    double neglected_iono_zenith_sigma_m{4.00};
    std::string tropo_source_id{"saastamoinen"};
    std::string gim_source_id{"ionex-gim"};
    std::string klobuchar_source_id{"klobuchar"};
};

struct BroadcastAtmosphereEvaluation {
    PathCorrections corrections{};
    CodeCorrectionContext correction_context{};
    LookAngles look_angles{};
    atlas::GeodeticPosition receiver{};
};

/**
 * @brief Validate a broadcast atmosphere policy.
 * @param policy Weather, ionosphere selection and residual budgets.
 * @return True when all numeric parameters and model bindings are admissible.
 */
[[nodiscard]] bool valid_broadcast_atmosphere_policy(
    const BroadcastAtmospherePolicy& policy) noexcept;

/**
 * @brief Evaluate Saastamoinen troposphere and the selected ionosphere model.
 * @param link Selected epoch product link with reception-epoch geometry.
 * @param policy Explicit atmosphere configuration.
 * @return Path corrections, residual provenance and look angles, or absence
 * when a required model cannot be evaluated at the current geometry.
 * @note Path rates are left absent. Callers that need Doppler/TDCP rates must
 * supply an explicit zero-rate or independently computed derivative.
 */
[[nodiscard]] std::optional<BroadcastAtmosphereEvaluation> evaluate_broadcast_atmosphere(
    const EpochProductLink& link,
    const BroadcastAtmospherePolicy& policy);

/**
 * @brief Evaluate atmosphere delays only, without residual provenance.
 * @param link Selected epoch product link with reception-epoch geometry.
 * @param policy Explicit atmosphere configuration.
 * @return Path corrections with applied code/phase delays, or absence.
 */
[[nodiscard]] std::optional<PathCorrections> evaluate_broadcast_path_corrections(
    const EpochProductLink& link,
    const BroadcastAtmospherePolicy& policy);

}
