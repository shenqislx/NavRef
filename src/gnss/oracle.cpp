#include "navref/gnss/oracle.hpp"
#include "navref/math/physical_constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace navref::gnss {
namespace {

constexpr double kHalfWeekS = 302400.0;

struct OrbitParameters {
    SatelliteId satellite;
    GnssTime toe;
    GnssTime toc;
    double toe_s;
    double sqrt_a0;
    double a_dot;
    double eccentricity;
    double m0;
    double delta_n;
    double delta_n_dot;
    double omega0;
    double omega_dot;
    double i0;
    double idot;
    double perigee;
    double cuc;
    double cus;
    double crc;
    double crs;
    double cic;
    double cis;
    double af0;
    double af1;
    double af2;
    double mu_m3ps2;
    double earth_rotation_radps;
    double relativity_s_per_sqrt_m;
    bool is_beidou_geo{false};
    bool toe_is_bdt{false};
};

/**
 * @brief Verify GPS satellite identity.
 * @param satellite Constellation and satellite number.
 * @return True for GPS PRNs 1 through 32.
 */
bool gps_satellite(SatelliteId satellite) {
    return satellite.constellation == Constellation::Gps &&
           satellite.number >= 1 && satellite.number <= 32;
}

/**
 * @brief Verify Galileo satellite identity.
 * @param satellite Constellation and satellite number.
 * @return True for Galileo SVIDs 1 through 36.
 */
bool galileo_satellite(SatelliteId satellite) {
    return satellite.constellation == Constellation::Galileo &&
           satellite.number >= 1 && satellite.number <= 36;
}

/**
 * @brief Verify BeiDou satellite identity.
 * @param satellite Constellation and satellite number.
 * @return True for BeiDou PRNs 1 through 63.
 */
bool beidou_satellite(SatelliteId satellite) {
    return satellite.constellation == Constellation::Beidou &&
           satellite.number >= 1 && satellite.number <= 63;
}

/**
 * @brief Normalize LNAV parameters to the common broadcast orbit equations.
 * @param e GPS LNAV record.
 * @return Orbit and clock parameters; modern rates set to zero.
 */
OrbitParameters orbit_parameters(const GpsLnavEphemeris& e) {
    return {e.satellite, e.toe, e.toc, e.toe_s, e.sqrt_a_sqrt_m, 0.0,
            e.eccentricity, e.m0_rad, e.delta_n_radps, 0.0, e.omega0_rad,
            e.omega_dot_radps, e.i0_rad, e.idot_radps, e.argument_of_perigee_rad,
            e.cuc_rad, e.cus_rad, e.crc_m, e.crs_m, e.cic_rad, e.cis_rad,
            e.af0_s, e.af1_sps, e.af2_sps2,
            kGpsGravitationalParameterM3ps2, kGpsEarthRotationRadps, kGpsRelativitySPerSqrtM};
}

/**
 * @brief Normalize CNAV/CNV2 parameters without treating TOP as TOE.
 * @param e Modern GPS record.
 * @return Orbit and clock parameters with modern secular rates.
 */
OrbitParameters orbit_parameters(const GpsCnavEphemeris& e) {
    return {e.satellite, e.toe, e.toc,
            static_cast<double>(e.toe.week_tow().tow_ns) / kNanosecondsPerSecond,
            e.sqrt_a0_sqrt_m, e.a_dot_mps, e.eccentricity, e.m0_rad,
            e.delta_n0_radps, e.delta_n0_dot_radps2, e.omega0_rad,
            e.omega_dot_radps, e.i0_rad, e.idot_radps, e.argument_of_perigee_rad,
            e.cuc_rad, e.cus_rad, e.crc_m, e.crs_m, e.cic_rad, e.cis_rad,
            e.af0_s, e.af1_sps, e.af2_sps2,
            kGpsGravitationalParameterM3ps2, kGpsEarthRotationRadps, kGpsRelativitySPerSqrtM};
}

/**
 * @brief Normalize Galileo INAV/FNAV parameters with Galileo physical constants.
 * @param e Galileo broadcast record.
 * @return Orbit and clock parameters using Galileo mu and relativity constants.
 */
OrbitParameters orbit_parameters(const GalileoEphemeris& e) {
    return {e.satellite, e.toe, e.toc, e.toe_s, e.sqrt_a_sqrt_m, 0.0,
            e.eccentricity, e.m0_rad, e.delta_n_radps, 0.0, e.omega0_rad,
            e.omega_dot_radps, e.i0_rad, e.idot_radps, e.argument_of_perigee_rad,
            e.cuc_rad, e.cus_rad, e.crc_m, e.crs_m, e.cic_rad, e.cis_rad,
            e.af0_s, e.af1_sps, e.af2_sps2,
            kGalileoGravitationalParameterM3ps2, kGalileoEarthRotationRadps,
            kGalileoRelativitySPerSqrtM, false, false};
}

/**
 * @brief Normalize BeiDou D1/D2 parameters with CGCS2000 physical constants and GEO indicator.
 * @param e BeiDou broadcast record.
 * @return Orbit and clock parameters using CGCS2000 constants and native BDT TOE seconds of week.
 */
OrbitParameters orbit_parameters(const BeidouEphemeris& e) {
    return {e.satellite, e.toe, e.toc, e.toe_bdt_s, e.sqrt_a_sqrt_m, 0.0,
            e.eccentricity, e.m0_rad, e.delta_n_radps, 0.0, e.omega0_rad,
            e.omega_dot_radps, e.i0_rad, e.idot_radps, e.argument_of_perigee_rad,
            e.cuc_rad, e.cus_rad, e.crc_m, e.crs_m, e.cic_rad, e.cis_rad,
            e.af0_s, e.af1_sps, e.af2_sps2,
            kBeidouGravitationalParameterM3ps2, kBeidouEarthRotationRadps,
            kBeidouRelativitySPerSqrtM, beidou_is_geo(e.satellite), true};
}

/**
 * @brief Compute a signed full-week time difference, treating overflow as out of domain.
 * @param time Evaluation instant.
 * @param reference Reference instant.
 * @return Difference in seconds or signed infinity when unrepresentable.
 */
double elapsed(GnssTime time, GnssTime reference) {
    try {
        return time.difference_seconds(reference);
    } catch (const std::overflow_error&) {
        return time < reference ? -std::numeric_limits<double>::infinity() :
                                  std::numeric_limits<double>::infinity();
    }
}

/**
 * @brief Check finite orbit parameters and the consistency of the stored TOE label.
 * @param p Normalized orbit parameters.
 * @return True for a structurally evaluable parameter set.
 */
bool valid_parameters(const OrbitParameters& p) {
    const std::array<double, 21> values{
        p.toe_s, p.sqrt_a0, p.a_dot, p.eccentricity, p.m0, p.delta_n, p.delta_n_dot,
        p.omega0, p.omega_dot, p.i0, p.idot, p.perigee, p.cuc, p.cus,
        p.crc, p.crs, p.cic, p.cis, p.af0, p.af1, p.af2};
    GnssTime canonical_epoch = p.toe;
    if (p.toe_is_bdt) {
        try {
            canonical_epoch = p.toe.add_ns(-kBdtToGpstOffsetNs);
        } catch (const std::overflow_error&) {
            return false;
        }
    }
    const double canonical_toe =
        static_cast<double>(canonical_epoch.week_tow().tow_ns) / kNanosecondsPerSecond;
    return (gps_satellite(p.satellite) || galileo_satellite(p.satellite) ||
            beidou_satellite(p.satellite)) &&
           std::all_of(values.begin(), values.end(), [](double x) { return std::isfinite(x); }) &&
           p.sqrt_a0 > 0.0 && p.eccentricity >= 0.0 && p.eccentricity < 1.0 &&
           p.toe_s >= 0.0 && p.toe_s < 604800.0 &&
           std::abs(p.toe_s - canonical_toe) <= 1e-9;
}

/**
 * @brief Solve elliptic Kepler's equation with safeguarded Newton iteration.
 * @param mean_anomaly Unwrapped mean anomaly in radians.
 * @param eccentricity Eccentricity in [0,1).
 * @return Principal eccentric anomaly, or absence on nonconvergence.
 */
std::optional<double> eccentric_anomaly(double mean_anomaly, double eccentricity) {
    const double m = std::remainder(mean_anomaly, 2.0 * kPi);
    double lo = m - eccentricity;
    double hi = m + eccentricity;
    double e = m;
    for (int i = 0; i < 80; ++i) {
        const double residual = e - eccentricity * std::sin(e) - m;
        if (residual == 0.0) {
            return e;
        }
        if (residual < 0.0) {
            lo = e;
        } else {
            hi = e;
        }
        if (hi - lo <= 2e-14) {
            return (lo + hi) * 0.5;
        }
        const double proposal = e - residual / (1.0 - eccentricity * std::cos(e));
        const double next = proposal > lo && proposal < hi ? proposal : (lo + hi) * 0.5;
        if (std::abs(next - e) <= 1e-14) {
            return next;
        }
        e = next;
    }
    return std::nullopt;
}

/**
 * @brief Evaluate broadcast position, its analytic derivative and common clock.
 * @param p Normalized orbit parameters.
 * @param time Requested GPST instant, normally signal transmission time.
 * @return State or explicit numerical/domain failure.
 */
OrbitResult evaluate(const OrbitParameters& p, GnssTime time) {
    if (!valid_parameters(p)) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    const double tk = elapsed(time, p.toe);
    const double tc = elapsed(time, p.toc);
    if (std::abs(tk) >= kHalfWeekS || std::abs(tc) >= kHalfWeekS) {
        return {OrbitStatus::TimeOutsideDomain, std::nullopt};
    }
    const double a0 = p.sqrt_a0 * p.sqrt_a0;
    const double a = a0 + p.a_dot * tk;
    if (!std::isfinite(a0) || !std::isfinite(a) || a0 <= 0.0 || a <= 0.0) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    const double n0 = std::sqrt(p.mu_m3ps2 / a0) / a0;
    const double mean = p.m0 + (n0 + p.delta_n + 0.5 * p.delta_n_dot * tk) * tk;
    const double mean_rate = n0 + p.delta_n + p.delta_n_dot * tk;
    if (!std::isfinite(mean) || !std::isfinite(mean_rate)) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    const auto solved = eccentric_anomaly(mean, p.eccentricity);
    if (!solved) {
        return {OrbitStatus::NonConvergence, std::nullopt};
    }
    const double e = *solved;
    const double se = std::sin(e);
    const double ce = std::cos(e);
    const double denominator = 1.0 - p.eccentricity * ce;
    const double e_rate = mean_rate / denominator;
    const double q = std::sqrt((1.0 - p.eccentricity) * (1.0 + p.eccentricity));
    const double nu = std::atan2(q * se, ce - p.eccentricity);
    const double nu_rate = q * e_rate / denominator;
    const double phi = nu + p.perigee;
    const double s2 = std::sin(2.0 * phi);
    const double c2 = std::cos(2.0 * phi);
    const double u = phi + p.cus * s2 + p.cuc * c2;
    const double u_rate = nu_rate * (1.0 + 2.0 * (p.cus * c2 - p.cuc * s2));
    const double r = a * denominator + p.crs * s2 + p.crc * c2;
    const double r_rate = p.a_dot * denominator + a * p.eccentricity * se * e_rate +
                          2.0 * nu_rate * (p.crs * c2 - p.crc * s2);
    const double i = p.i0 + p.idot * tk + p.cis * s2 + p.cic * c2;
    const double i_rate = p.idot + 2.0 * nu_rate * (p.cis * c2 - p.cic * s2);
    const double node_rate = p.is_beidou_geo ? p.omega_dot : (p.omega_dot - p.earth_rotation_radps);
    const double node = p.omega0 + node_rate * tk - p.earth_rotation_radps * p.toe_s;
    const double x = r * std::cos(u);
    const double y = r * std::sin(u);
    const double vx = r_rate * std::cos(u) - y * u_rate;
    const double vy = r_rate * std::sin(u) + x * u_rate;
    const double sn = std::sin(node);
    const double cn = std::cos(node);
    const double si = std::sin(i);
    const double ci = std::cos(i);
    Eigen::Vector3d position(x * cn - y * ci * sn,
                             x * sn + y * ci * cn, y * si);
    Eigen::Vector3d velocity(
        vx * cn - x * sn * node_rate - vy * ci * sn +
            y * si * i_rate * sn - y * ci * cn * node_rate,
        vx * sn + x * cn * node_rate + vy * ci * cn -
            y * si * i_rate * cn - y * ci * sn * node_rate,
        vy * si + y * ci * i_rate);
    if (p.is_beidou_geo) {
        /* BDS-SIS-ICD-B1I-3.0 Table 5-11: r_ECEF = R_z(omega_e * tk) * R_x(-5 deg) * r_GK. */
        constexpr double phi_x = -5.0 * kPi / 180.0;
        const double cx = std::cos(phi_x);
        const double sx = std::sin(phi_x);
        const Eigen::Vector3d p1(position.x(),
                                 cx * position.y() + sx * position.z(),
                                 -sx * position.y() + cx * position.z());
        const Eigen::Vector3d v1(velocity.x(),
                                 cx * velocity.y() + sx * velocity.z(),
                                 -sx * velocity.y() + cx * velocity.z());
        const double theta = p.earth_rotation_radps * tk;
        const double cz = std::cos(theta);
        const double sz = std::sin(theta);
        position = Eigen::Vector3d(cz * p1.x() + sz * p1.y(),
                                   -sz * p1.x() + cz * p1.y(),
                                   p1.z());
        velocity = Eigen::Vector3d(
            cz * v1.x() + sz * v1.y() + p.earth_rotation_radps * (-sz * p1.x() + cz * p1.y()),
            -sz * v1.x() + cz * v1.y() + p.earth_rotation_radps * (-cz * p1.x() - sz * p1.y()),
            v1.z());
    }
    const double sqrt_a = std::sqrt(a);
    const double relativity = p.relativity_s_per_sqrt_m * p.eccentricity * sqrt_a * se;
    const double relativity_rate = p.relativity_s_per_sqrt_m * p.eccentricity *
        (0.5 * p.a_dot / sqrt_a * se + sqrt_a * ce * e_rate);
    const double clock = p.af0 + tc * (p.af1 + tc * p.af2) + relativity;
    const double clock_rate = p.af1 + 2.0 * tc * p.af2 + relativity_rate;
    if (r <= 0.0 || !position.allFinite() || !velocity.allFinite() ||
        !std::isfinite(clock) || !std::isfinite(clock_rate) ||
        !std::isfinite(relativity) || !std::isfinite(relativity_rate)) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    return {OrbitStatus::Success, SatelliteState{p.satellite, time, position, velocity,
                                                clock, clock_rate, relativity, relativity_rate}};
}

/**
 * @brief Check legacy orbit/clock record eligibility, independent of observation signal.
 * @param e LNAV record.
 * @return True for zero health word and consistent issue of data.
 */
bool healthy(const GpsLnavEphemeris& e) {
    return e.sv_health == 0 && e.iode <= 255 && e.iodc <= 1023 &&
           e.iode == (e.iodc & 0xff);
}

/**
 * @brief Check conservative eligibility of a CNAV common-orbit fallback.
 * @param e Modern GPS record.
 * @return True for CNAV with all three health bits clear and no known alert.
 * @note CNV2 does not establish health of current catalog signals.
 */
bool healthy(const GpsCnavEphemeris& e) {
    return e.message == GpsCnavMessage::Cnav && e.sv_health == 0 &&
           (!e.flags || (*e.flags <= 7 && (*e.flags & 4) == 0));
}

/**
 * @brief Limit LNAV age using the configured cap and half the stated fit interval.
 * @param e LNAV record.
 * @param policy Selection policy.
 * @return Maximum absolute TOE age, or negative value for invalid fit metadata.
 */
double orbit_age_limit(const GpsLnavEphemeris& e, const EphemerisSelectionPolicy& policy) {
    if (!e.fit_interval_hours) {
        return policy.lnav_max_age_s;
    }
    if (!std::isfinite(*e.fit_interval_hours) || *e.fit_interval_hours <= 0.0) {
        return -1.0;
    }
    return std::min(policy.lnav_max_age_s, *e.fit_interval_hours * 1800.0);
}

/**
 * @brief Return the configured modern orbit age limit.
 * @param policy Selection policy.
 * @return Maximum absolute TOE age in seconds.
 */
double orbit_age_limit(const GpsCnavEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.modern_max_age_s;
}

/**
 * @brief Return the configured Galileo orbit age limit.
 * @param policy Selection policy.
 * @return Maximum absolute TOE age in seconds.
 */
double orbit_age_limit(const GalileoEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.galileo_max_age_s;
}

/**
 * @brief Return the configured BeiDou orbit age limit.
 * @param policy Selection policy.
 * @return Maximum absolute TOE age in seconds.
 */
double orbit_age_limit(const BeidouEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.beidou_max_age_s;
}

/**
 * @brief Return the configured clock age limit for GPS broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const GpsLnavEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.max_clock_age_s;
}

/**
 * @brief Return the configured clock age limit for modern GPS broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const GpsCnavEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.max_clock_age_s;
}

/**
 * @brief Return the configured clock age limit for Galileo broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const GalileoEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.galileo_max_clock_age_s;
}

/**
 * @brief Return the configured clock age limit for BeiDou broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const BeidouEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.beidou_max_clock_age_s;
}

/**
 * @brief Check whether a catalog signal belongs to GPS.
 * @param signal Requested tracking signal.
 * @return True if the catalog defines the signal as a GPS signal.
 */
bool gps_signal(SignalId signal) noexcept {
    const auto definition = signal_definition(signal);
    return definition && definition->constellation == Constellation::Gps;
}

/**
 * @brief Validate configurable age caps.
 * @param policy Selection policy.
 * @throws std::invalid_argument For invalid caps or availability policy.
 */
void validate_policy(const EphemerisSelectionPolicy& policy) {
    for (const double limit : {policy.lnav_max_age_s, policy.modern_max_age_s,
                               policy.galileo_max_age_s, policy.beidou_max_age_s,
                               policy.max_clock_age_s, policy.galileo_max_clock_age_s,
                               policy.beidou_max_clock_age_s}) {
        if (!std::isfinite(limit) || limit <= 0.0 || limit >= kHalfWeekS) {
            throw std::invalid_argument("Oracle age limits must be finite and within (0, half week)");
        }
    }
    if (policy.availability != EphemerisAvailability::ReportedTransmission &&
        policy.availability != EphemerisAvailability::Offline) {
        throw std::invalid_argument("Unknown ephemeris availability policy");
    }
}

}

/**
 * @brief Evaluate one explicitly supplied GPS, Galileo or BeiDou broadcast record.
 * @param ephemeris Record with full GPST epochs and SI orbit parameters.
 * @param time GPST evaluation instant, normally satellite signal transmission.
 * @return Native-time ECEF antenna phase center state and common clock, or failure.
 * @note Does not establish health, fit validity, information availability or apply TGD/ISC/BGD.
 * @see docs/mathematical-reference.md, Section 7, Oracle.
 */
OrbitResult propagate_gps(const GpsBroadcastEphemeris& ephemeris, GnssTime time) {
    return std::visit([time](const auto& e) -> OrbitResult {
        using Record = std::decay_t<decltype(e)>;
        if constexpr (std::is_same_v<Record, GpsCnavEphemeris>) {
            if (e.toe != e.toc || (e.message != GpsCnavMessage::Cnav &&
                                    e.message != GpsCnavMessage::Cnav2)) {
                return {OrbitStatus::InvalidEphemeris, std::nullopt};
            }
        } else if constexpr (std::is_same_v<Record, GpsLnavEphemeris>) {
            if (e.gps_week != e.toe.week_tow().week) {
                return {OrbitStatus::InvalidEphemeris, std::nullopt};
            }
        } else if constexpr (std::is_same_v<Record, GalileoEphemeris>) {
            if (e.gal_week != e.toe.week_tow().week) {
                return {OrbitStatus::InvalidEphemeris, std::nullopt};
            }
        } else {
            try {
                const auto bdt_toe = e.toe.add_ns(-kBdtToGpstOffsetNs);
                if (e.bdt_week < 0 || e.bdt_week + kBdtWeekOffset != bdt_toe.week_tow().week) {
                    return {OrbitStatus::InvalidEphemeris, std::nullopt};
                }
            } catch (const std::overflow_error&) {
                return {OrbitStatus::InvalidEphemeris, std::nullopt};
            }
        }
        return evaluate(orbit_parameters(e), time);
    }, ephemeris);
}

/**
 * @brief Build an owning broadcast record index by satellite.
 * @param lnav GPS LNAV records; consumed by value.
 * @param modern Modern GPS records; consumed by value.
 * @param galileo Galileo INAV/FNAV records; consumed by value.
 * @param beidou BeiDou D1/D2 records; consumed by value.
 * @throws std::invalid_argument For an invalid satellite identity.
 */
Oracle::Oracle(std::vector<GpsLnavEphemeris> lnav, std::vector<GpsCnavEphemeris> modern,
               std::vector<GalileoEphemeris> galileo, std::vector<BeidouEphemeris> beidou) {
    for (auto& e : lnav) {
        if (!gps_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid LNAV satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : modern) {
        if (!gps_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid modern GPS satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : galileo) {
        if (!galileo_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid Galileo satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : beidou) {
        if (!beidou_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid BeiDou satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
}

/**
 * @brief Select one common orbit/clock record per satellite (GpsL1Ca for GPS, GalileoE1C I/NAV for Galileo, BeidouB1I for BeiDou).
 * @param satellite Requested GPS, Galileo or BeiDou satellite.
 * @param time GPST evaluation instant.
 * @param available_at Information cutoff for reported message transmission time.
 * @param policy Age caps, optional CNAV fallback and availability mode.
 * @return Owning copy of the selected record, or absence if none is eligible.
 * @throws std::invalid_argument If the policy is invalid.
 */
std::optional<GpsBroadcastEphemeris> Oracle::select(
    SatelliteId satellite, GnssTime time, GnssTime available_at,
    const EphemerisSelectionPolicy& policy) const {
    SignalId default_signal = SignalId::GpsL1Ca;
    if (satellite.constellation == Constellation::Galileo) {
        default_signal = SignalId::GalileoE1C;
    } else if (satellite.constellation == Constellation::Beidou) {
        default_signal = SignalId::BeidouB1I;
    }
    return select_for_signal(satellite, default_signal, time, available_at, policy);
}

/**
 * @brief Select one orbit/clock record compatible with the requested satellite and signal.
 * @param satellite Requested GPS, Galileo or BeiDou satellite.
 * @param signal Requested tracking signal (validated against constellation and message family).
 * @param time GPST evaluation instant.
 * @param available_at Information cutoff for reported message transmission time.
 * @param policy Age caps, optional CNAV fallback and availability mode.
 * @return Owning copy of the selected record, or absence if none is eligible.
 * @throws std::invalid_argument If the policy is invalid.
 */
std::optional<BroadcastEphemeris> Oracle::select_for_signal(
    SatelliteId satellite, SignalId signal, GnssTime time, GnssTime available_at,
    const EphemerisSelectionPolicy& policy) const {
    validate_policy(policy);
    const auto it = records_.find(satellite);
    if (it == records_.end()) {
        return std::nullopt;
    }
    using Rank = std::tuple<int, double, double, std::uint64_t, std::string, std::uint64_t>;
    std::optional<Rank> best_rank;
    const GpsBroadcastEphemeris* best = nullptr;
    for (const auto& record : it->second) {
        std::visit([&](const auto& e) {
            using Record = std::decay_t<decltype(e)>;
            int family = 0;
            if constexpr (std::is_same_v<Record, GalileoEphemeris>) {
                if (!galileo_record_compatible(e, signal)) {
                    return;
                }
                family = galileo_inav_clock(e.data_sources) ? 0 : 1;
            } else if constexpr (std::is_same_v<Record, BeidouEphemeris>) {
                if (!beidou_record_compatible(e, signal)) {
                    return;
                }
                family = 0;
            } else {
                constexpr bool legacy = std::is_same_v<Record, GpsLnavEphemeris>;
                if (!gps_signal(signal) || (!legacy && !policy.allow_cnav_fallback) || !healthy(e)) {
                    return;
                }
                family = legacy ? 0 : 1;
            }
            const double age = std::abs(elapsed(time, e.toe));
            const double clock_age = std::abs(elapsed(time, e.toc));
            if (age > orbit_age_limit(e, policy) || clock_age > clock_age_limit(e, policy)) {
                return;
            }
            if (policy.availability == EphemerisAvailability::ReportedTransmission &&
                (!e.transmission_time || *e.transmission_time > available_at)) {
                return;
            }
            if (!valid_parameters(orbit_parameters(e))) {
                return;
            }
            /* Prefer the most recent TOE on an exact age tie, without negating int64_min. */
            const auto week_time = e.toe.gpst_ns();
            const auto reverse_time =
                static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) -
                static_cast<std::uint64_t>(week_time);
            const Rank rank{family, age, clock_age, reverse_time, e.source_id, e.source_line};
            if (!best_rank || rank < *best_rank) {
                if (propagate_gps(record, time).status != OrbitStatus::Success) {
                    return;
                }
                best_rank = rank;
                best = &record;
            }
        }, record);
    }
    return best ? std::optional<GpsBroadcastEphemeris>(*best) : std::nullopt;
}

}
