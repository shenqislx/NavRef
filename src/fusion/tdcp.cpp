#include "navref/fusion/tdcp.hpp"
#include "navref/gnss/gim.hpp"
#include "navref/math/atlas.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <type_traits>
#include <utility>

namespace navref::fusion {
namespace {

constexpr double kL1FrequencyHz = 1575420000.0;
constexpr double kHalfPi = 0.5 * kPi;

/**
 * @brief Map generic WLS status to TDCP status.
 * @param status Linear solver status.
 * @return Corresponding TDCP status.
 */
TdcpStatus translate(estimation::WlsStatus status) noexcept {
    using S = estimation::WlsStatus;
    switch (status) {
        case S::Success: return TdcpStatus::Success;
        case S::InvalidInput: return TdcpStatus::InvalidInput;
        case S::RankDeficient: return TdcpStatus::RankDeficient;
        case S::IllConditioned: return TdcpStatus::IllConditioned;
        case S::InvalidCovariance: return TdcpStatus::InvalidCovariance;
        case S::NumericalFailure: return TdcpStatus::NumericalFailure;
    }
    return TdcpStatus::NumericalFailure;
}

/**
 * @brief Extract the common antenna position in ECEF metres from a selected link.
 * @param link Selected product link.
 * @return ECEF antenna position in metres.
 */
const Eigen::Vector3d& link_antenna_position(const gnss::EpochProductLink& link) noexcept {
    if (const auto* g = std::get_if<gnss::PreciseLinkGeometry>(&link.geometry)) {
        return g->link.antenna.position_ecef_m;
    }
    return std::get<gnss::GpsSignalGeometry>(link.geometry).antenna.position_ecef_m;
}

/**
 * @brief Compare two broadcast ephemeris records for exact identity across epochs.
 * @param a First broadcast record.
 * @param b Second broadcast record.
 * @return True if both records refer to the same immutable broadcast ephemeris entry.
 */
bool same_broadcast_record(const gnss::GpsBroadcastEphemeris& a,
                           const gnss::GpsBroadcastEphemeris& b) noexcept {
    if (a.index() != b.index()) {
        return false;
    }
    return std::visit([](const auto& x, const auto& y) -> bool {
        if constexpr (std::is_same_v<std::decay_t<decltype(x)>, std::decay_t<decltype(y)>>) {
            return x.satellite == y.satellite && x.source_id == y.source_id &&
                   x.source_line == y.source_line && x.toe == y.toe && x.toc == y.toc &&
                   x.transmission_time == y.transmission_time;
        } else {
            return false;
        }
    }, a, b);
}

/**
 * @brief Validate explicit phase path corrections before differencing.
 * @param corrections Caller-supplied path corrections.
 * @return True if phase availability is explicitly declared and finite delays are present.
 */
bool valid_phase_corrections(const gnss::PathCorrections& corrections) noexcept {
    const auto a = corrections.phase_availability;
    if (a != gnss::CorrectionAvailability::Applied &&
        a != gnss::CorrectionAvailability::ExplicitlyNeglected &&
        a != gnss::CorrectionAvailability::NotRequired) {
        return false;
    }
    if ((a == gnss::CorrectionAvailability::ExplicitlyNeglected ||
         a == gnss::CorrectionAvailability::NotRequired) &&
        corrections.other_phase_m != 0.0) {
        return false;
    }
    return corrections.troposphere_m && std::isfinite(*corrections.troposphere_m) &&
           corrections.ionosphere_l1_m && std::isfinite(*corrections.ionosphere_l1_m) &&
           std::isfinite(corrections.other_phase_m);
}

struct ExtractedPhaseEndpoint {
    Eigen::Vector3d sat_pos_ecef_m;
    double sv_clock_m;
    double light_time_denominator;
    double elevation_rad;
    double phase_m;
    double gamma;
};

/**
 * @brief Extract physical carrier-phase geometry, satellite clock and elevation for one link.
 * @param link Selected epoch link.
 * @return Extracted endpoint quantities or nullopt if geometry/clock/frequency is unavailable.
 */
std::optional<ExtractedPhaseEndpoint> extract_endpoint(const gnss::EpochProductLink& link) {
    const auto& obs = link.request.observation;
    const auto freq = carrier_frequency_hz(obs.signal, obs.frequency_channel);
    const auto lam = wavelength_m(obs.signal, obs.frequency_channel);
    if (!freq || !lam || *freq <= 0.0 || !obs.carrier_phase_cycles.usable()) {
        return std::nullopt;
    }
    const double ratio = kL1FrequencyHz / *freq;
    const double gamma = ratio * ratio;
    const double phase_m = (*lam) * (*obs.carrier_phase_cycles.value);
    if (!std::isfinite(phase_m) || !std::isfinite(gamma)) {
        return std::nullopt;
    }

    Eigen::Vector3d sat_pos;
    Eigen::Vector3d antenna_pos;
    Eigen::Vector3d los;
    double sv_clock_m = 0.0;
    double denom = 1.0;

    if (const auto* g = std::get_if<gnss::PreciseLinkGeometry>(&link.geometry)) {
        if (!g->link.satellite.clock_bias_s || !std::isfinite(*g->link.satellite.clock_bias_s)) {
            return std::nullopt;
        }
        const double drift = g->link.satellite.clock_drift_sps.value_or(0.0);
        if (!std::isfinite(drift) || !std::isfinite(g->link.transmit_fraction_s)) {
            return std::nullopt;
        }
        sat_pos = g->link.satellite_position_at_reception_ecef_m;
        antenna_pos = g->link.antenna.position_ecef_m;
        los = g->link.line_of_sight_ecef;
        sv_clock_m = kSpeedOfLightMps *
            (*g->link.satellite.clock_bias_s + drift * g->link.transmit_fraction_s);
        denom = g->link.light_time_denominator;
    } else {
        const auto& gb = std::get<gnss::GpsSignalGeometry>(link.geometry);
        double fraction = 0.0;
        try {
            fraction = gb.reception_time.difference_seconds(gb.satellite.time) - gb.transit_time_s;
        } catch (const std::overflow_error&) {
            return std::nullopt;
        }
        if (!std::isfinite(fraction) || !std::isfinite(gb.satellite.clock_bias_s) ||
            !std::isfinite(gb.satellite.clock_drift_sps)) {
            return std::nullopt;
        }
        sat_pos = gb.satellite_position_at_reception_ecef_m;
        antenna_pos = gb.antenna.position_ecef_m;
        los = gb.line_of_sight_ecef;
        sv_clock_m = kSpeedOfLightMps *
            (gb.satellite.clock_bias_s + gb.satellite.clock_drift_sps * fraction);
        denom = gb.light_time_denominator;
    }

    if (!sat_pos.allFinite() || !antenna_pos.allFinite() || !los.allFinite() ||
        !std::isfinite(sv_clock_m) || !std::isfinite(denom) || denom <= 0.5) {
        return std::nullopt;
    }
    try {
        const auto geo = atlas::ecef_to_geodetic(antenna_pos);
        const double elev = gnss::look_angles(geo, los).elevation_rad;
        if (!std::isfinite(elev)) {
            return std::nullopt;
        }
        return ExtractedPhaseEndpoint{sat_pos, sv_clock_m, denom, elev, phase_m, gamma};
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

struct MatchedTdcpPair {
    SatelliteId satellite;
    SignalId signal;
    Eigen::Vector3d sat_pos_0;
    Eigen::Vector3d sat_pos_1;
    double rho_0;
    /* Observed delta_phi minus known satellite clock and atmospheric/path phase differences. */
    double corrected_delta_phi_m;
    double sigma_m;
};

/**
 * @brief Solve nonlinear multi-constellation TDCP displacement using supplied sigma callback.
 * @param previous Selected epoch context at t0.
 * @param current Selected epoch context at t1.
 * @param path Deterministic path correction evaluator.
 * @param sigma_fn Per-pair phase-difference sigma callback.
 * @param policy Solver, QC and optional Huber IRLS policy.
 * @return Displacement solution and diagnostics.
 */
TdcpResult solve_tdcp_impl(
    const gnss::EpochProductContext& previous,
    const gnss::EpochProductContext& current,
    const TdcpPathEvaluator& path,
    const TdcpSigmaEvaluator& sigma_fn,
    const TdcpPolicy& policy) {
    TdcpResult result;
    if (!path || !sigma_fn || !valid_tdcp_policy(policy) ||
        previous.links().empty() || current.links().empty()) {
        return result;
    }
    if (previous.mode() != current.mode()) {
        result.status = TdcpStatus::ModeMismatch;
        return result;
    }

    double dt_s = 0.0;
    try {
        dt_s = current.reception_time().difference_seconds(previous.reception_time());
    } catch (const std::overflow_error&) {
        result.status = TdcpStatus::InvalidTimeStep;
        return result;
    }
    if (!std::isfinite(dt_s) || dt_s < policy.min_dt_s || dt_s > policy.max_dt_s) {
        result.status = TdcpStatus::InvalidTimeStep;
        return result;
    }

    const Eigen::Vector3d origin = link_antenna_position(previous.links().front());
    const Eigen::Vector3d current_seed = link_antenna_position(current.links().front());
    if (!origin.allFinite() || !current_seed.allFinite()) {
        return result;
    }

    std::set<std::pair<SatelliteId, SignalId>> precise_clock_discontinuities;
    if (previous.mode() == gnss::ProductMode::Precise) {
        const auto* p0 = std::get_if<gnss::PreciseLinkGeometry>(&previous.links().front().geometry);
        const auto* p1 = std::get_if<gnss::PreciseLinkGeometry>(&current.links().front().geometry);
        if (!p0 || !p1 || !p0->link.context || !p1->link.context ||
            p0->link.context->frame != p1->link.context->frame ||
            p0->link.context->clock_datum_id != p1->link.context->clock_datum_id) {
            result.status = TdcpStatus::ModeMismatch;
            return result;
        }
        if (current.epoch_time() > previous.epoch_time()) {
            for (const auto& change : current.transition().link_changes) {
                if (change.reason == gnss::LinkTransitionReason::PreciseClockDiscontinuity) {
                    precise_clock_discontinuities.emplace(change.satellite, change.signal);
                }
            }
        }
    }

    std::map<std::pair<SatelliteId, SignalId>, const gnss::EpochProductLink*> prev_index;
    for (const auto& link : previous.links()) {
        const auto& obs = link.request.observation;
        prev_index.emplace(std::make_pair(obs.satellite, obs.signal), &link);
    }

    std::vector<MatchedTdcpPair> pairs;
    std::set<SatelliteId> accepted_sats;

    for (const auto& curr_link : current.links()) {
        const auto& c_obs = curr_link.request.observation;
        const auto exclude = [&](TdcpExclusionReason reason) {
            result.exclusions.push_back({c_obs.satellite, c_obs.signal, reason});
        };
        if (!curr_link.request.required.phase || !c_obs.carrier_phase_cycles.usable()) {
            exclude(TdcpExclusionReason::NotPhaseEligible);
            continue;
        }
        const auto it = prev_index.find({c_obs.satellite, c_obs.signal});
        if (it == prev_index.end()) {
            exclude(TdcpExclusionReason::MissingPartner);
            continue;
        }
        const auto& prev_link = *it->second;
        const auto& p_obs = prev_link.request.observation;
        if (!prev_link.request.required.phase || !p_obs.carrier_phase_cycles.usable()) {
            exclude(TdcpExclusionReason::NotPhaseEligible);
            continue;
        }
        if (p_obs.tracking.cycle_slip.value_or(false) ||
            c_obs.tracking.cycle_slip.value_or(false)) {
            exclude(TdcpExclusionReason::CycleSlip);
            continue;
        }
        if (!p_obs.tracking.half_cycle_resolved.value_or(false) ||
            !c_obs.tracking.half_cycle_resolved.value_or(false)) {
            exclude(TdcpExclusionReason::UnresolvedHalfCycle);
            continue;
        }
        if (p_obs.tracking.arc_id && c_obs.tracking.arc_id &&
            *p_obs.tracking.arc_id != *c_obs.tracking.arc_id) {
            exclude(TdcpExclusionReason::ArcDiscontinuity);
            continue;
        }
        if (policy.require_nondecreasing_lock_time &&
            p_obs.tracking.lock_time_s && c_obs.tracking.lock_time_s &&
            (*c_obs.tracking.lock_time_s + 1e-6 < *p_obs.tracking.lock_time_s)) {
            exclude(TdcpExclusionReason::LockTimeReset);
            continue;
        }
        if (policy.require_same_broadcast_ephemeris &&
            previous.mode() == gnss::ProductMode::Broadcast) {
            const auto& g0 = std::get<gnss::GpsSignalGeometry>(prev_link.geometry);
            const auto& g1 = std::get<gnss::GpsSignalGeometry>(curr_link.geometry);
            if (!same_broadcast_record(g0.ephemeris, g1.ephemeris)) {
                exclude(TdcpExclusionReason::EphemerisChanged);
                continue;
            }
        }
        if (previous.mode() == gnss::ProductMode::Precise) {
            const auto* p0 = std::get_if<gnss::PreciseLinkGeometry>(&prev_link.geometry);
            const auto* p1 = std::get_if<gnss::PreciseLinkGeometry>(&curr_link.geometry);
            if (!p0 || !p1 || !p0->link.context || !p1->link.context ||
                p0->link.context->frame != p1->link.context->frame ||
                p0->link.context->clock_datum_id != p1->link.context->clock_datum_id ||
                p0->link.context->clock_sources != p1->link.context->clock_sources ||
                precise_clock_discontinuities.count({c_obs.satellite, c_obs.signal}) != 0u) {
                exclude(TdcpExclusionReason::ClockDiscontinuity);
                continue;
            }
        }
        if (accepted_sats.count(c_obs.satellite)) {
            exclude(TdcpExclusionReason::DuplicateSatellite);
            continue;
        }

        const auto ep0 = extract_endpoint(prev_link);
        const auto ep1 = extract_endpoint(curr_link);
        if (!ep0 || !ep1) {
            exclude(TdcpExclusionReason::PredictionFailure);
            continue;
        }
        if (ep0->elevation_rad < policy.min_elevation_rad ||
            ep1->elevation_rad < policy.min_elevation_rad) {
            exclude(TdcpExclusionReason::BelowElevationMask);
            continue;
        }
        const auto c0 = path(prev_link);
        const auto c1 = path(curr_link);
        if (!c0 || !c1 || !valid_phase_corrections(*c0) || !valid_phase_corrections(*c1)) {
            exclude(TdcpExclusionReason::MissingPath);
            continue;
        }
        const auto sig = sigma_fn(prev_link, curr_link);
        if (!sig || !std::isfinite(*sig) || *sig <= 0.0 || *sig > policy.max_sigma_m) {
            exclude(TdcpExclusionReason::InvalidWeight);
            continue;
        }
        const double bounded_sigma = std::max(*sig, policy.min_sigma_m);
        const double rho0 = (ep0->sat_pos_ecef_m - origin).stableNorm();
        if (!std::isfinite(rho0) || rho0 <= 1.0) {
            exclude(TdcpExclusionReason::PredictionFailure);
            continue;
        }
        const double delta_path =
            (*c1->troposphere_m - *c0->troposphere_m) -
            ep1->gamma * (*c1->ionosphere_l1_m - *c0->ionosphere_l1_m) +
            (c1->other_phase_m - c0->other_phase_m);
        const double delta_sv_clk = ep1->sv_clock_m - ep0->sv_clock_m;
        const double corrected_obs = (ep1->phase_m - ep0->phase_m) + delta_sv_clk - delta_path;
        if (!std::isfinite(corrected_obs)) {
            exclude(TdcpExclusionReason::PredictionFailure);
            continue;
        }
        pairs.push_back(MatchedTdcpPair{
            c_obs.satellite, c_obs.signal, ep0->sat_pos_ecef_m, ep1->sat_pos_ecef_m,
            rho0, corrected_obs, bounded_sigma});
        accepted_sats.insert(c_obs.satellite);
    }

    const auto n = static_cast<Eigen::Index>(pairs.size());
    if (n < 4) {
        result.status = TdcpStatus::InsufficientPhase;
        return result;
    }

    Eigen::Vector3d dr = current_seed - origin;
    double dclk = 0.0;
    Eigen::VectorXd prior_sigma(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        prior_sigma(i) = pairs[static_cast<std::size_t>(i)].sigma_m;
    }
    Eigen::VectorXd weights = Eigen::VectorXd::Ones(n);
    Eigen::VectorXd effective_sigma = prior_sigma;

    const bool use_huber = policy.robust.method == RobustWeighting::Huber;
    bool irls_converged = !use_huber;
    const std::size_t max_outer = use_huber ? (policy.robust.max_iterations + 1) : 1;
    std::size_t total_gn_iterations = 0;
    std::size_t irls_iterations = 0;

    Eigen::MatrixXd H(n, 4);
    Eigen::VectorXd post(n);
    Eigen::Vector3d prev_outer_dr = dr;
    double prev_outer_dclk = dclk;

    for (std::size_t outer = 0; outer < max_outer; ++outer) {
        bool gn_converged = false;
        for (std::size_t it = 0; it < policy.max_iterations; ++it) {
            for (Eigen::Index i = 0; i < n; ++i) {
                const auto& pair = pairs[static_cast<std::size_t>(i)];
                const Eigen::Vector3d d1 = pair.sat_pos_1 - (origin + dr);
                const double rho1 = d1.stableNorm();
                if (!std::isfinite(rho1) || rho1 <= 1.0) {
                    result.status = TdcpStatus::NumericalFailure;
                    return result;
                }
                const Eigen::Vector3d u1 = d1 / rho1;
                const double pred = (rho1 - pair.rho_0) + dclk;
                post(i) = pair.corrected_delta_phi_m - pred;
                /* Exact analytic derivative of frozen-sat_pos_1 range pred(dr). */
                H.block<1, 3>(i, 0) = (-u1).transpose();
                H(i, 3) = 1.0;
            }
            result.linear_diagnostics = estimation::solve_wls(H, post, effective_sigma, policy.wls);
            const auto& fit = *result.linear_diagnostics;
            result.status = translate(fit.status);
            if (fit.status != estimation::WlsStatus::Success) {
                return result;
            }
            if (!fit.increment || !fit.covariance) {
                result.status = TdcpStatus::NumericalFailure;
                return result;
            }
            const Eigen::Vector4d step = *fit.increment;
            dr += step.head<3>();
            dclk += step(3);
            ++total_gn_iterations;
            if (!dr.allFinite() || !std::isfinite(dclk)) {
                result.status = TdcpStatus::NumericalFailure;
                return result;
            }
            if (step.head<3>().norm() <= policy.displacement_tolerance_m &&
                std::abs(step(3)) <= policy.clock_tolerance_m) {
                gn_converged = true;
                break;
            }
        }
        if (!gn_converged) {
            result.status = TdcpStatus::NonConvergence;
            return result;
        }

        /* Recompute exact nonlinear post-fit residuals at converged (dr, dclk). */
        for (Eigen::Index i = 0; i < n; ++i) {
            const auto& pair = pairs[static_cast<std::size_t>(i)];
            const double rho1 = (pair.sat_pos_1 - (origin + dr)).stableNorm();
            post(i) = pair.corrected_delta_phi_m - ((rho1 - pair.rho_0) + dclk);
        }
        if (!post.allFinite()) {
            result.status = TdcpStatus::NumericalFailure;
            return result;
        }

        const bool outer_converged = outer > 0 &&
            (dr - prev_outer_dr).norm() <= policy.robust.step_tolerance &&
            std::abs(dclk - prev_outer_dclk) <= policy.robust.step_tolerance;
        prev_outer_dr = dr;
        prev_outer_dclk = dclk;
        if (!use_huber) {
            break;
        }
        if (outer_converged) {
            irls_converged = true;
            break;
        }
        if (outer + 1 == max_outer) {
            irls_converged = false;
            break;
        }

        bool any_changed = false;
        for (Eigen::Index i = 0; i < n; ++i) {
            const double w = huber_weight(post(i) / prior_sigma(i),
                policy.robust.huber_threshold, policy.robust.min_weight);
            if (std::abs(w - weights(i)) > 1e-12) {
                any_changed = true;
            }
            weights(i) = w;
            effective_sigma(i) = prior_sigma(i) / std::sqrt(w);
        }
        if (!any_changed) {
            irls_converged = true;
            break;
        }
        ++irls_iterations;
    }

    const auto& fit = *result.linear_diagnostics;
    const double cost = post.cwiseQuotient(effective_sigma).squaredNorm();
    const Eigen::Vector3d mean_vel = dr / dt_s;
    if (!std::isfinite(cost) || !mean_vel.allFinite()) {
        result.status = TdcpStatus::NumericalFailure;
        return result;
    }

    std::vector<TdcpRow> rows;
    rows.reserve(static_cast<std::size_t>(n));
    std::size_t downweighted = 0;
    bool has_gps = false, has_galileo = false, has_beidou = false;
    bool has_qzss = false, has_glonass = false;
    for (Eigen::Index i = 0; i < n; ++i) {
        const auto& pair = pairs[static_cast<std::size_t>(i)];
        rows.push_back({pair.satellite, pair.signal, post(i), pair.sigma_m, weights(i)});
        if (weights(i) < 1.0) {
            ++downweighted;
        }
        has_gps = has_gps || pair.satellite.constellation == Constellation::Gps;
        has_galileo = has_galileo || pair.satellite.constellation == Constellation::Galileo;
        has_beidou = has_beidou || pair.satellite.constellation == Constellation::Beidou;
        has_qzss = has_qzss || pair.satellite.constellation == Constellation::Qzss;
        has_glonass = has_glonass || pair.satellite.constellation == Constellation::Glonass;
    }

    const auto* precise = std::get_if<gnss::PreciseLinkGeometry>(&current.links().front().geometry);
    const std::string frame = precise ? precise->link.context->frame :
        gnss::broadcast_frame(has_gps, has_galileo, has_qzss, has_glonass);
    const std::string datum = precise ? current.transition().current_datum :
        gnss::broadcast_clock_datum(has_gps, has_galileo, has_beidou, has_qzss, has_glonass);

    result.solution = TdcpSolution{
        origin, dr, mean_vel, dclk, *fit.covariance,
        current.mode(), frame, datum,
        previous.epoch_time(), current.epoch_time(),
        previous.reception_time(), current.reception_time(),
        previous.reception_time_status(), current.reception_time_status(),
        dt_s, std::move(rows), cost, n - 4,
        total_gn_iterations, irls_iterations, downweighted, irls_converged};
    result.status = TdcpStatus::Success;
    return result;
}

}

/**
 * @brief Validate a TDCP displacement solver policy.
 * @param policy TDCP configuration.
 * @return True if all bounds, WLS limits and robust weighting options are valid.
 */
bool valid_tdcp_policy(const TdcpPolicy& policy) noexcept {
    return estimation::valid_wls_policy(policy.wls) &&
           valid_robust_weighting_policy(policy.robust) &&
           std::isfinite(policy.min_dt_s) && policy.min_dt_s > 0.0 &&
           std::isfinite(policy.max_dt_s) && policy.max_dt_s >= policy.min_dt_s &&
           std::isfinite(policy.min_elevation_rad) && policy.min_elevation_rad > 0.0 &&
           policy.min_elevation_rad <= kHalfPi &&
           std::isfinite(policy.zenith_phase_diff_sigma_m) && policy.zenith_phase_diff_sigma_m > 0.0 &&
           std::isfinite(policy.min_sigma_m) && policy.min_sigma_m > 0.0 &&
           std::isfinite(policy.max_sigma_m) && policy.max_sigma_m >= policy.min_sigma_m &&
           policy.max_iterations > 0 && policy.max_iterations <= 50 &&
           std::isfinite(policy.displacement_tolerance_m) && policy.displacement_tolerance_m > 0.0 &&
           std::isfinite(policy.clock_tolerance_m) && policy.clock_tolerance_m > 0.0;
}

/**
 * @brief Solve nonlinear multi-constellation (GPS/Galileo/BeiDou) TDCP displacement with built-in elevation sigma.
 * @param previous Selected epoch context at t0.
 * @param current Selected epoch context at t1.
 * @param path Explicit deterministic path-correction evaluator invoked at both epochs.
 * @param policy Solver, QC, elevation sigma and optional Huber IRLS policy.
 * @return Displacement solution in ECEF metres, mean velocity and explicit exclusions/diagnostics.
 */
TdcpResult solve_tdcp_displacement(
    const gnss::EpochProductContext& previous,
    const gnss::EpochProductContext& current,
    const TdcpPathEvaluator& path,
    const TdcpPolicy& policy) {
    if (!valid_tdcp_policy(policy)) {
        return {};
    }
    const TdcpSigmaEvaluator built_in = [&policy](
        const gnss::EpochProductLink& prev_link,
        const gnss::EpochProductLink& curr_link) -> std::optional<double> {
        const auto ep0 = extract_endpoint(prev_link);
        const auto ep1 = extract_endpoint(curr_link);
        if (!ep0 || !ep1) {
            return std::nullopt;
        }
        const double elev = std::min(ep0->elevation_rad, ep1->elevation_rad);
        if (elev <= 0.0) {
            return std::nullopt;
        }
        return policy.zenith_phase_diff_sigma_m / std::max(std::sin(elev), 0.1);
    };
    return solve_tdcp_impl(previous, current, path, built_in, policy);
}

/**
 * @brief Solve nonlinear multi-constellation TDCP displacement with caller-supplied phase-difference sigma.
 * @param previous Selected epoch context at t0.
 * @param current Selected epoch context at t1.
 * @param path Explicit deterministic path-correction evaluator invoked at both epochs.
 * @param sigma Caller-supplied phase-difference standard deviation in metres per matched link pair.
 * @param policy Solver, QC and optional Huber IRLS policy.
 * @return Displacement solution in ECEF metres, mean velocity and explicit exclusions/diagnostics.
 */
TdcpResult solve_tdcp_displacement(
    const gnss::EpochProductContext& previous,
    const gnss::EpochProductContext& current,
    const TdcpPathEvaluator& path,
    const TdcpSigmaEvaluator& sigma,
    const TdcpPolicy& policy) {
    return solve_tdcp_impl(previous, current, path, sigma, policy);
}

}
