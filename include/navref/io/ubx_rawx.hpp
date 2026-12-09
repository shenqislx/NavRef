#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace navref::io {

struct RawxRecordMetadata {
    std::uint8_t gnss_id;
    std::uint8_t sv_id;
    std::uint8_t signal_id;
    std::uint8_t frequency_id;
    std::uint16_t lock_time_ms;
    std::uint8_t pseudorange_std_code;
    std::uint8_t carrier_phase_std_code;
    std::uint8_t doppler_std_code;
    std::uint8_t tracking_status;
};

struct RawxResult {
    GnssEpoch epoch;
    std::int8_t leap_seconds;
    bool leap_seconds_valid;
    std::uint8_t receiver_status;
    std::uint8_t version;
    /* Same order and cardinality as epoch.observations. */
    std::vector<RawxRecordMetadata> records;
};

[[nodiscard]] bool is_rawx(const UbxFrame& frame) noexcept;
[[nodiscard]] RawxResult decode_rawx(const UbxFrame& frame, const std::string& receiver_id,
                                    const std::string& source_id);

}
