#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"
#include <optional>
#include <string>
#include <vector>

namespace navref::io {

enum class NmeaPositionValidity { Unknown, Invalid, ReportedValid };

struct NmeaFixResult {
    SourceLocation source;
    std::string talker,kind,raw_sentence;
    std::optional<double> utc_seconds_of_day,latitude_deg,longitude_deg;
    std::string utc_date_ddmmyy; // No century or GPST inference.
    std::string rmc_status,position_mode,navigation_status;
    std::optional<double> speed_mps,course_deg,magnetic_variation_deg;
    std::optional<unsigned> fix_quality,num_sv;
    std::optional<double> hdop,msl_height_m,geoid_separation_m,ellipsoidal_height_m,differential_age_s;
    std::string differential_station;
    NmeaPositionValidity position_validity{NmeaPositionValidity::Unknown};
    bool position_reported_valid{false}; // True only for explicit RMC validity evidence.
    bool utc_leap_second_candidate{false};
    std::vector<std::string> invalid_auxiliary_fields;
};

/**
 * @brief Identify standard GGA or RMC with a two-letter talker ID.
 * @param sentence Checksum-validated sentence.
 * @return True for supported sentence type.
 */
[[nodiscard]] bool is_nmea_fix(const NmeaSentence& sentence) noexcept;

/**
 * @brief Decode GGA/RMC while preserving absent fields and invalid fix flags.
 * @param sentence Checksum-validated sentence from mixed reader.
 * @param source_id Log identity.
 * @return Native UTC fields, fix data and provenance.
 * @throws std::invalid_argument Malformed fields or unsupported sentence.
 * @note No GPST inference, datum assumption or association with UBX navigation groups.
 */
[[nodiscard]] NmeaFixResult decode_nmea_fix(const NmeaSentence& sentence,const std::string& source_id);

}
