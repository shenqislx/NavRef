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
 * @brief Verify QZSS satellite identity.
 * @param satellite Constellation and satellite number.
 * @return True for QZSS PRNs 1 through 10.
 */
bool qzss_satellite(SatelliteId satellite) {
    return satellite.constellation == Constellation::Qzss &&
           satellite.number >= 1 && satellite.number <= 10;
}

/**
 * @brief Verify GLONASS slot identity.
 * @param satellite Constellation and satellite number.
 * @return True for GLONASS slots 1 through 31.
 */
bool glonass_satellite(SatelliteId satellite) {
    return satellite.constellation == Constellation::Glonass &&
           satellite.number >= 1 && satellite.number <= 31;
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
 * @brief Normalize BeiDou CNAV-2 parameters with CGCS2000 constants and modern rates.
 * @param e BeiDou CNAV-2 record.
 * @return Orbit and clock parameters using native BDT TOE seconds of week.
 */
OrbitParameters orbit_parameters(const BeidouCnav2Ephemeris& e) {
    return {e.satellite, e.toe, e.toc, e.toe_bdt_s, e.sqrt_a0_sqrt_m, e.a_dot_mps,
            e.eccentricity, e.m0_rad, e.delta_n0_radps, e.delta_n0_dot_radps2, e.omega0_rad,
            e.omega_dot_radps, e.i0_rad, e.idot_radps, e.argument_of_perigee_rad,
            e.cuc_rad, e.cus_rad, e.crc_m, e.crs_m, e.cic_rad, e.cis_rad,
            e.af0_s, e.af1_sps, e.af2_sps2,
            kBeidouGravitationalParameterM3ps2, kBeidouEarthRotationRadps,
            kBeidouRelativitySPerSqrtM, false, true};
}

/**
 * @brief Placeholder so generic record visits can request Keplerian parameters.
 * @param e GLONASS record.
 * @return Unused parameters; GLONASS uses numerical integration instead.
 */
OrbitParameters orbit_parameters(const GlonassEphemeris& e) {
    return {e.satellite, e.toe, e.toc, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            e.clock_bias_s, e.relative_frequency_bias, 0.0,
            kGpsGravitationalParameterM3ps2, kGpsEarthRotationRadps, kGpsRelativitySPerSqrtM};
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
            beidou_satellite(p.satellite) || qzss_satellite(p.satellite)) &&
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
 * @brief Check QZSS LNAV health for one catalog signal.
 * @param e QZSS LNAV record.
 * @param signal Requested QZSS signal.
 * @return True when the L1 health bit and the signal-specific health bit are clear.
 * @note IS-QZSS-PNT-006 Table 4.1.2-5: bit 0x20 is L1 health, 0x10 is L1C/A,
 * 0x04 is L5. Bit 0x01 is set when L1C/A is the transmitted L1 code.
 */
bool qzss_lnav_healthy(const GpsLnavEphemeris& e, SignalId signal) {
    if (e.iode > 255 || e.iodc > 1023 || e.iode != (e.iodc & 0xff) ||
        (e.sv_health & 0x20) != 0) {
        return false;
    }
    if (signal == SignalId::QzssL1Ca) {
        return (e.sv_health & 0x10) == 0;
    }
    if (signal == SignalId::QzssL5I || signal == SignalId::QzssL5Q) {
        return (e.sv_health & 0x04) == 0;
    }
    return false;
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
    const double cap = e.satellite.constellation == Constellation::Qzss ?
        policy.qzss_max_age_s : policy.lnav_max_age_s;
    if (!e.fit_interval_hours) {
        return cap;
    }
    if (!std::isfinite(*e.fit_interval_hours) || *e.fit_interval_hours <= 0.0) {
        return -1.0;
    }
    return std::min(cap, *e.fit_interval_hours * 1800.0);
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
 * @brief Return the configured BeiDou CNAV-2 orbit age limit.
 * @param policy Selection policy.
 * @return Maximum absolute TOE age in seconds.
 */
double orbit_age_limit(const BeidouCnav2Ephemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.beidou_max_age_s;
}


/**
 * @brief Return the configured GLONASS orbit age limit.
 * @param policy Selection policy.
 * @return Maximum absolute clock-epoch age in seconds.
 */
double orbit_age_limit(const GlonassEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.glonass_max_age_s;
}

/**
 * @brief Return the configured clock age limit for GPS broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const GpsLnavEphemeris& e, const EphemerisSelectionPolicy& policy) {
    return e.satellite.constellation == Constellation::Qzss ?
        policy.qzss_max_clock_age_s : policy.max_clock_age_s;
}

/**
 * @brief Return the configured clock age limit for modern GPS broadcast records.
 * @param policy Selection policy.
 * @return Maximum absolute TOC age in seconds.
 */
double clock_age_limit(const GpsCnavEphemeris& e, const EphemerisSelectionPolicy& policy) {
    return e.satellite.constellation == Constellation::Qzss ?
        policy.qzss_max_clock_age_s : policy.max_clock_age_s;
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

double clock_age_limit(const BeidouCnav2Ephemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.beidou_max_clock_age_s;
}

double clock_age_limit(const GlonassEphemeris&, const EphemerisSelectionPolicy& policy) {
    return policy.glonass_max_age_s;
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
 * @brief Check whether a catalog signal belongs to QZSS.
 * @param signal Requested tracking signal.
 * @return True for QZSS L1 C/A or L5 I/Q.
 */
bool qzss_signal(SignalId signal) noexcept {
    return signal == SignalId::QzssL1Ca || signal == SignalId::QzssL5I ||
           signal == SignalId::QzssL5Q;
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
                               policy.beidou_max_clock_age_s, policy.qzss_max_age_s,
                               policy.qzss_max_clock_age_s, policy.glonass_max_age_s}) {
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
 * @brief Integrate a GLONASS broadcast state from the clock epoch to the requested GPST.
 * @param e GLONASS FDMA record with PZ-90 position, velocity and lunar-solar acceleration.
 * @param time Requested GPST instant.
 * @return ECEF state and clock, or an explicit domain/numerical failure.
 * @note Uses the GLONASS ICD 5.1 rotating-frame model. PZ-90.11 is treated as coincident
 * with WGS84 at broadcast code-SPP level. The broadcast clock already includes relativity.
 */
OrbitResult propagate_glonass(const GlonassEphemeris& e, GnssTime time) {
    if (!glonass_satellite(e.satellite) || e.leap_seconds < 0 || e.health > 1 ||
        !e.position_pz90_m.allFinite() || !e.velocity_pz90_mps.allFinite() ||
        !e.acceleration_pz90_mps2.allFinite() || !std::isfinite(e.clock_bias_s) ||
        !std::isfinite(e.relative_frequency_bias)) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    const double dt = elapsed(time, e.toe);
    if (!std::isfinite(dt) || std::abs(dt) > 1800.0) {
        return {OrbitStatus::TimeOutsideDomain, std::nullopt};
    }
    constexpr double mu = 3.986004418e14;
    constexpr double ae = 6378136.0;
    constexpr double j2 = 1.08262575e-3;
    constexpr double omega = 7.292115e-5;
    const auto derivative = [&](const Eigen::Matrix<double, 6, 1>& state) {
        Eigen::Matrix<double, 6, 1> rate;
        const Eigen::Vector3d r = state.head<3>();
        const Eigen::Vector3d v = state.tail<3>();
        const double radius = r.norm();
        rate.head<3>() = v;
        if (!(radius > 0.0) || !std::isfinite(radius)) {
            rate.tail<3>().setConstant(std::numeric_limits<double>::quiet_NaN());
            return rate;
        }
        const double r2 = radius * radius;
        const double r3 = r2 * radius;
        const double r5 = r3 * r2;
        const double z2 = r.z() * r.z();
        const double factor = 1.5 * j2 * mu * ae * ae / r5;
        rate(3) = -mu * r.x() / r3 - factor * r.x() * (1.0 - 5.0 * z2 / r2) +
                  omega * omega * r.x() + 2.0 * omega * v.y() + e.acceleration_pz90_mps2.x();
        rate(4) = -mu * r.y() / r3 - factor * r.y() * (1.0 - 5.0 * z2 / r2) +
                  omega * omega * r.y() - 2.0 * omega * v.x() + e.acceleration_pz90_mps2.y();
        rate(5) = -mu * r.z() / r3 - factor * r.z() * (3.0 - 5.0 * z2 / r2) +
                  e.acceleration_pz90_mps2.z();
        return rate;
    };
    Eigen::Matrix<double, 6, 1> state;
    state.head<3>() = e.position_pz90_m;
    state.tail<3>() = e.velocity_pz90_mps;
    double remaining = dt;
    const double direction = remaining < 0.0 ? -1.0 : 1.0;
    while (std::abs(remaining) > 1e-9) {
        const double step = direction * std::min(30.0, std::abs(remaining));
        const auto k1 = derivative(state);
        const auto k2 = derivative(state + 0.5 * step * k1);
        const auto k3 = derivative(state + 0.5 * step * k2);
        const auto k4 = derivative(state + step * k3);
        state += (step / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        if (!state.allFinite()) {
            return {OrbitStatus::NonConvergence, std::nullopt};
        }
        remaining -= step;
    }
    const double clock = e.clock_bias_s + e.relative_frequency_bias * dt;
    const double clock_rate = e.relative_frequency_bias;
    if (!std::isfinite(clock) || !std::isfinite(clock_rate)) {
        return {OrbitStatus::InvalidEphemeris, std::nullopt};
    }
    return {OrbitStatus::Success, SatelliteState{e.satellite, time, state.head<3>(), state.tail<3>(),
                                                clock, clock_rate, 0.0, 0.0}};
}

/**
 * @brief Evaluate one explicitly supplied broadcast record.
 * @param ephemeris Record with full GPST epochs and SI orbit parameters.
 * @param time GPST evaluation instant, normally satellite signal transmission.
 * @return Native-time ECEF state and common clock, or failure.
 * @note Does not establish health, fit validity, information availability or apply TGD/ISC/BGD.
 * @see docs/mathematical-reference.md, Section 7, Oracle.
 */
OrbitResult propagate_gps(const GpsBroadcastEphemeris& ephemeris, GnssTime time) {
    return std::visit([time](const auto& e) -> OrbitResult {
        using Record = std::decay_t<decltype(e)>;
        if constexpr (std::is_same_v<Record, GlonassEphemeris>) {
            return propagate_glonass(e, time);
        } else if constexpr (std::is_same_v<Record, GpsCnavEphemeris>) {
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
        } else if constexpr (std::is_same_v<Record, BeidouEphemeris> ||
                             std::is_same_v<Record, BeidouCnav2Ephemeris>) {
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
               std::vector<GalileoEphemeris> galileo, std::vector<BeidouEphemeris> beidou,
               std::vector<GpsLnavEphemeris> qzss_lnav, std::vector<GpsCnavEphemeris> qzss_cnav,
               std::vector<BeidouCnav2Ephemeris> beidou_cnav2,
               std::vector<GlonassEphemeris> glonass) {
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
    for (auto& e : qzss_lnav) {
        if (!qzss_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid QZSS LNAV satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : qzss_cnav) {
        if (!qzss_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid QZSS modern satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : beidou_cnav2) {
        if (!beidou_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid BeiDou CNAV-2 satellite identity");
        }
        records_[e.satellite].emplace_back(std::move(e));
    }
    for (auto& e : glonass) {
        if (!glonass_satellite(e.satellite)) {
            throw std::invalid_argument("Invalid GLONASS satellite identity");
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
    } else if (satellite.constellation == Constellation::Qzss) {
        default_signal = SignalId::QzssL1Ca;
    } else if (satellite.constellation == Constellation::Glonass) {
        default_signal = SignalId::GlonassG1Ca;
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
            } else if constexpr (std::is_same_v<Record, BeidouCnav2Ephemeris>) {
                if (!beidou_cnav2_record_compatible(e, signal)) {
                    return;
                }
                family = 1;
            } else if constexpr (std::is_same_v<Record, GlonassEphemeris>) {
                if (!glonass_record_compatible(e, signal)) {
                    return;
                }
                family = 0;
            } else {
                constexpr bool legacy = std::is_same_v<Record, GpsLnavEphemeris>;
                const bool gps = e.satellite.constellation == Constellation::Gps && gps_signal(signal);
                const bool qzss = e.satellite.constellation == Constellation::Qzss && qzss_signal(signal);
                bool signal_healthy = false;
                if constexpr (std::is_same_v<Record, GpsLnavEphemeris>) {
                    signal_healthy = qzss ? qzss_lnav_healthy(e, signal) : healthy(e);
                } else {
                    signal_healthy = healthy(e);
                }
                if ((!gps && !qzss) || (!legacy && !policy.allow_cnav_fallback) || !signal_healthy) {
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
            if constexpr (!std::is_same_v<Record, GlonassEphemeris>) {
                if (!valid_parameters(orbit_parameters(e))) {
                    return;
                }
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
