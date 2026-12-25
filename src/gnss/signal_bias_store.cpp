#include "navref/gnss/signal_bias_store.hpp"

#include <cmath>
#include <stdexcept>
#include <tuple>
#include <type_traits>

namespace navref::gnss {
namespace {

/**
 * @brief Check the supported GPS L5 tracking codes.
 * @param signal Requested signal.
 * @return True for L5 I or Q.
 */
bool is_l5(SignalId signal) {
    return signal == SignalId::GpsL5I || signal == SignalId::GpsL5Q ||
           signal == SignalId::QzssL5I || signal == SignalId::QzssL5Q;
}

/**
 * @brief Check a GPS or QZSS satellite identity used by the L5 bias store.
 * @param satellite Satellite identity.
 * @return True for GPS PRNs 1-32 or QZSS PRNs 1-10.
 */
bool l5_satellite(SatelliteId satellite) {
    return (satellite.constellation == Constellation::Gps &&
            satellite.number >= 1 && satellite.number <= 32) ||
           (satellite.constellation == Constellation::Qzss &&
            satellite.number >= 1 && satellite.number <= 10);
}

/**
 * @brief Validate independent metadata age limits and availability policy.
 * @param policy Bias and health selection configuration.
 * @throws std::invalid_argument For nonpositive/nonfinite age caps or invalid mode.
 */
void validate(const SignalBiasPolicy& policy) {
    if (!std::isfinite(policy.l5_bias_max_age_s) || policy.l5_bias_max_age_s <= 0.0 ||
        !std::isfinite(policy.l5_health_max_age_s) || policy.l5_health_max_age_s <= 0.0 ||
        (policy.availability != EphemerisAvailability::ReportedTransmission &&
         policy.availability != EphemerisAvailability::Offline)) {
        throw std::invalid_argument("Invalid GPS signal bias policy");
    }
}

/**
 * @brief Obtain the metadata freshness label under the explicit availability mode.
 * @param transmission Reported message transmission time, if known.
 * @param toc Clock reference epoch used only for unknown TTM in offline mode.
 * @param time Requested evaluation time.
 * @param cutoff Information availability cutoff.
 * @param age_limit Maximum absolute label age in seconds.
 * @param mode Availability policy.
 * @return Eligible label, or absence if unavailable or stale.
 */
std::optional<GnssTime> eligible_time(
    const std::optional<GnssTime>& transmission, GnssTime toc, GnssTime time,
    GnssTime cutoff, double age_limit, EphemerisAvailability mode) {
    if (mode == EphemerisAvailability::ReportedTransmission &&
        (!transmission || *transmission > cutoff)) {
        return std::nullopt;
    }
    const auto label = transmission.value_or(toc);
    try {
        if (std::abs(time.difference_seconds(label)) > age_limit) {
            return std::nullopt;
        }
    } catch (const std::overflow_error&) {
        return std::nullopt;
    }
    return label;
}

/**
 * @brief Check the representable modern broadcast group-delay range.
 * @param value Delay in seconds, possibly absent.
 * @return True for a finite, available value within the broadcast range.
 */
bool valid_delay(const std::optional<double>& value) {
    constexpr double max_delay = 4095.0 * 0x1p-35 + 1e-18;
    return value && std::isfinite(*value) && std::abs(*value) <= max_delay;
}

/**
 * @brief Interpret a CNAV L5 health report independently of orbit selection.
 * @param health Three-bit CNAV health word.
 * @param flags Optional RINEX 4.02 flags.
 * @param bypass_l5_bit Ignore a set GPS L5 health bit; the alert flag still fails.
 * @return Unhealthy for a known L5 fault/alert; Unknown for malformed metadata.
 */
SignalHealth report_health(std::uint8_t health, std::optional<std::uint8_t> flags,
                           bool bypass_l5_bit) {
    if (health > 7 || (flags && *flags > 7)) {
        return SignalHealth::Unknown;
    }
    const bool alert = flags && (*flags & 4) != 0;
    const bool l5_unhealthy = (health & 1) != 0 && !bypass_l5_bit;
    if (l5_unhealthy || alert) {
        return SignalHealth::Unhealthy;
    }
    return SignalHealth::Healthy;
}

/**
 * @brief Assign a conservative priority when equally recent health reports disagree.
 * @param health Health classification.
 * @return Larger priority for Unhealthy, then Unknown, then Healthy.
 */
int health_priority(SignalHealth health) {
    switch (health) {
        case SignalHealth::Unhealthy: return 2;
        case SignalHealth::Unknown: return 1;
        case SignalHealth::Healthy: return 0;
    }
    return 1;
}

}

/**
 * @brief Extract only signal-bias and health metadata from modern GPS records.
 * @param modern Parsed CNAV/CNV2 records; no orbit coefficients are retained here.
 * @throws std::invalid_argument For invalid satellite identity or message family.
 */
SignalBiasStore::SignalBiasStore(const std::vector<GpsCnavEphemeris>& modern) {
    for (const auto& e : modern) {
        if (!l5_satellite(e.satellite) ||
            (e.message != GpsCnavMessage::Cnav && e.message != GpsCnavMessage::Cnav2)) {
            throw std::invalid_argument("Invalid GPS bias metadata identity");
        }
        records_[e.satellite].push_back({
            e.message, e.toc, e.transmission_time, e.sv_health, e.flags,
            e.code_biases.tgd_s, e.code_biases.isc_l5i5_s, e.code_biases.isc_l5q5_s,
            e.source_id, e.source_line});
    }
}

/**
 * @brief Check the newest eligible CNAV L5 health report, including unhealthy reports.
 * @param satellite GPS satellite.
 * @param time GPST evaluation time.
 * @param available_at Information cutoff.
 * @param policy Independent health age limit and availability mode.
 * @return Healthy, Unhealthy or Unknown; CNV2 is not an L5 health source.
 * @note This is broadcast metadata, not an integrity or actual page-reception guarantee.
 * bypass_gps_l5_health admits GPS L5 when only the L5 health bit is set.
 */
SignalHealth SignalBiasStore::l5_health(
    SatelliteId satellite, GnssTime time, GnssTime available_at,
    const SignalBiasPolicy& policy) const {
    validate(policy);
    const auto found = records_.find(satellite);
    if (found == records_.end()) {
        return SignalHealth::Unknown;
    }
    std::optional<GnssTime> newest;
    SignalHealth result = SignalHealth::Unknown;
    for (const auto& record : found->second) {
        if (record.message != GpsCnavMessage::Cnav) {
            continue;
        }
        const auto label = eligible_time(record.transmission_time, record.toc, time,
            available_at, policy.l5_health_max_age_s, policy.availability);
        if (!label) {
            continue;
        }
        const bool bypass = policy.bypass_gps_l5_health &&
            satellite.constellation == Constellation::Gps;
        const auto health = report_health(record.sv_health, record.flags, bypass);
        if (!newest || *label > *newest ||
            (*label == *newest && health_priority(health) > health_priority(result))) {
            newest = label;
            result = health;
        }
    }
    return result;
}

/**
 * @brief Select the most recent available ISC for the requested L5 code.
 * @param satellite GPS satellite.
 * @param signal GPS L5 I or Q; other signals are outside the initial bias scope.
 * @param time GPST evaluation time.
 * @param available_at Information cutoff.
 * @param policy Independent bias age limit and availability mode.
 * @return Owning ISC metadata with optional modern TGD, or absence.
 * @note Bias availability is not signal health. Call l5_health separately for all
 * L5 observables. A set L5 health bit does not by itself discard a numeric ISC.
 * An alert flag still rejects the CNAV record. CNV2 may supply ISC but never
 * L5 health. No I/Q substitution.
 */
std::optional<L5BiasRecord> SignalBiasStore::select_l5(
    SatelliteId satellite, SignalId signal, GnssTime time, GnssTime available_at,
    const SignalBiasPolicy& policy) const {
    validate(policy);
    const auto found = records_.find(satellite);
    if (!is_l5(signal) || found == records_.end()) {
        return std::nullopt;
    }
    std::optional<L5BiasRecord> result;
    std::optional<GnssTime> newest;
    for (const auto& record : found->second) {
        const auto label = eligible_time(record.transmission_time, record.toc, time,
            available_at, policy.l5_bias_max_age_s, policy.availability);
        const auto isc = (signal == SignalId::GpsL5I || signal == SignalId::QzssL5I) ?
            record.isc_l5i5_s : record.isc_l5q5_s;
        if (!label || !valid_delay(isc)) {
            continue;
        }
        /* ISC is a bias parameter. L5 health remains a separate caller gate.
         * An alert flag still rejects the record as an integrity fault. */
        if (record.message == GpsCnavMessage::Cnav && record.flags &&
            (*record.flags > 7 || (*record.flags & 4) != 0)) {
            continue;
        }
        if (record.message == GpsCnavMessage::Cnav2 && record.flags && *record.flags > 1) {
            continue;
        }
        const auto rank = std::make_tuple(record.message, record.source_id, record.source_line);
        if (!newest || *label > *newest ||
            (*label == *newest && rank <
                std::make_tuple(result->message, result->source_id, result->source_line))) {
            newest = label;
            result = L5BiasRecord{satellite, signal, record.message, record.toc,
                record.transmission_time, *isc,
                valid_delay(record.tgd_s) ? record.tgd_s : std::nullopt,
                record.source_id, record.source_line};
        }
    }
    return result;
}

/**
 * @brief Compute the satellite code bias relative to the selected common orbit/clock.
 * @param orbit Selected LNAV or modern record; its TGD is authoritative.
 * @param signal GPS L1 C/A or L5 I/Q.
 * @param l5 Independently selected L5 ISC metadata for the same satellite/signal.
 * @return Predicted pseudorange bias in meters plus provenance, or absence.
 * @note L1 is explicitly TGD-only. L5 requires ISC; never substitute zero.
 * The caller must enforce health and time eligibility, and add this term only to code.
 * Modern-minus-orbit TGD is diagnostic only, not another correction.
 */
std::optional<GpsCodeBias> gps_code_bias(
    const GpsBroadcastEphemeris& orbit, SignalId signal,
    const std::optional<L5BiasRecord>& l5) {
    const auto satellite = std::visit([](const auto& e) { return e.satellite; }, orbit);
    const auto tgd = std::visit([](const auto& e) -> std::optional<double> {
        using Record = std::decay_t<decltype(e)>;
        if constexpr (std::is_same_v<Record, GpsLnavEphemeris>) {
            return e.tgd_s;
        } else if constexpr (std::is_same_v<Record, GpsCnavEphemeris>) {
            return e.code_biases.tgd_s;
        } else {
            return std::nullopt;
        }
    }, orbit);
    if (!l5_satellite(satellite) || !valid_delay(tgd)) {
        return std::nullopt;
    }
    if (signal == SignalId::GpsL1Ca || signal == SignalId::QzssL1Ca) {
        return GpsCodeBias{CodeBiasConvention::L1TgdOnly, kSpeedOfLightMps * *tgd,
                           *tgd, std::nullopt, std::nullopt};
    }
    if (!is_l5(signal) || !l5 || !(l5->satellite == satellite) || l5->signal != signal ||
        !valid_delay(l5->isc_s) ||
        (l5->message != GpsCnavMessage::Cnav && l5->message != GpsCnavMessage::Cnav2)) {
        return std::nullopt;
    }
    std::optional<double> difference;
    if (valid_delay(l5->modern_tgd_s)) {
        difference = *l5->modern_tgd_s - *tgd;
    }
    return GpsCodeBias{CodeBiasConvention::L5TgdAndIsc,
                       kSpeedOfLightMps * (*tgd - l5->isc_s), *tgd, l5, difference};
}

/**
 * @brief Compute Galileo broadcast satellite code range bias in metres from BGD.
 * @param orbit Selected Galileo INAV or FNAV ephemeris record.
 * @param signal Galileo E1B/E1C, E5aI/E5aQ, or E5bI/E5bQ signal.
 * @return Additive pseudorange bias in metres, or nullopt if incompatible or BGD missing.
 * @see Galileo OS SIS ICD v2.1, Section 5.1.5.
 */
std::optional<double> galileo_code_bias_m(
    const GalileoEphemeris& orbit, SignalId signal) {
    if (orbit.satellite.constellation != Constellation::Galileo ||
        orbit.satellite.number < 1 || orbit.satellite.number > 36) {
        return std::nullopt;
    }
    const auto freq = carrier_frequency_hz(signal);
    const auto e1_freq = carrier_frequency_hz(SignalId::GalileoE1C);
    if (!freq || !e1_freq || *freq <= 0.0) {
        return std::nullopt;
    }
    const double ratio = *e1_freq / *freq;
    const double gamma = ratio * ratio;
    switch (signal) {
        case SignalId::GalileoE1B:
        case SignalId::GalileoE1C:
            if (galileo_inav_clock(orbit.data_sources) && galileo_valid_bgd(orbit.bgd_e5b_e1_s)) {
                return kSpeedOfLightMps * *orbit.bgd_e5b_e1_s;
            }
            if (galileo_fnav_clock(orbit.data_sources) && galileo_valid_bgd(orbit.bgd_e5a_e1_s)) {
                return kSpeedOfLightMps * *orbit.bgd_e5a_e1_s;
            }
            return std::nullopt;
        case SignalId::GalileoE5aI:
        case SignalId::GalileoE5aQ:
            if (galileo_fnav_clock(orbit.data_sources) && galileo_valid_bgd(orbit.bgd_e5a_e1_s)) {
                return kSpeedOfLightMps * gamma * *orbit.bgd_e5a_e1_s;
            }
            return std::nullopt;
        case SignalId::GalileoE5bI:
        case SignalId::GalileoE5bQ:
            if (galileo_inav_clock(orbit.data_sources) && galileo_valid_bgd(orbit.bgd_e5b_e1_s)) {
                return kSpeedOfLightMps * gamma * *orbit.bgd_e5b_e1_s;
            }
            return std::nullopt;
        default:
            return std::nullopt;
    }
}

/**
 * @brief Compute BeiDou D1/D2 broadcast satellite code range bias in metres from TGD1.
 * @param orbit Selected BeiDou D1/D2 ephemeris record (broadcast clock referenced to B3I).
 * @param signal BeiDou B1I or B3I catalog signal.
 * @return Additive pseudorange bias in metres (+c*TGD1 for B1I, 0 for B3I), or nullopt if incompatible or TGD1 missing.
 * @see BDS-SIS-ICD-B1I-3.0, Section 5.2.4.10.
 */
std::optional<double> beidou_code_bias_m(
    const BeidouEphemeris& orbit, SignalId signal) {
    if (orbit.satellite.constellation != Constellation::Beidou ||
        orbit.satellite.number < 1 || orbit.satellite.number > 63) {
        return std::nullopt;
    }
    switch (signal) {
        case SignalId::BeidouB3I:
            return 0.0;
        case SignalId::BeidouB1I:
            if (beidou_valid_tgd(orbit.tgd1_s)) {
                return kSpeedOfLightMps * *orbit.tgd1_s;
            }
            return std::nullopt;
        default:
            return std::nullopt;
    }
}

/**
 * @brief Compute BeiDou CNAV-2 B2a code bias relative to the B3I clock reference.
 * @param orbit Selected CNAV-2 record.
 * @param signal B2a data or pilot.
 * @return Additive pseudorange bias in metres, or absence if the required delay is missing.
 * @note Pilot uses +c*TGD_B2ap. Data uses +c*(TGD_B2ap+ISC_B2ad).
 * @see BDS-SIS-ICD-B2a-1.0, Section 7.6.2.
 */
std::optional<double> beidou_cnav2_code_bias_m(
    const BeidouCnav2Ephemeris& orbit, SignalId signal) {
    if (orbit.satellite.constellation != Constellation::Beidou ||
        orbit.satellite.number < 1 || orbit.satellite.number > 63 ||
        !beidou_valid_cnav_delay(orbit.tgd_b2ap_s)) {
        return std::nullopt;
    }
    if (signal == SignalId::BeidouB2aPilot) {
        return kSpeedOfLightMps * *orbit.tgd_b2ap_s;
    }
    if (signal == SignalId::BeidouB2aData && beidou_valid_cnav_delay(orbit.isc_b2ad_s)) {
        return kSpeedOfLightMps * (*orbit.tgd_b2ap_s + *orbit.isc_b2ad_s);
    }
    return std::nullopt;
}

}
