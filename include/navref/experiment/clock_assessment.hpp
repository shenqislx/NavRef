#pragma once

#include "navref/io/ubx_reader.hpp"
#include <cstdint>
#include <iosfwd>
#include <string>

namespace navref::experiment {

struct ClockAssessmentResult {
    io::UbxReaderStats reader;
    std::uint64_t rawx_frames{0},rawx_timed{0},status_frames{0},status_valid{0},clock_frames{0};
    std::uint64_t raw_frames{0},meas_frames{0},decode_failures{0},global_boundaries{0};
    std::uint64_t sensor_streams{0},sensor_wraps{0},sensor_boundaries{0},rate_windows{0},uptime_fits{0};
    std::uint64_t calibrated_tags{0},calibrated_equal{0},calibrated_different{0};
    bool basic_coverage{false};
};
struct ClockAssessmentOutputs {
    std::ostream &segments,&windows,&uptime,&events;
};

/**
 * @brief Stream long-duration native clock diagnostics with bounded state.
 * @param input Mixed UBX/NMEA byte stream.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @param out Independent CSV output streams.
 * @return Reader and diagnostic coverage counts.
 * @note No sample-to-GPST mapping is calibrated. RAWX-window rates use file order only.
 * At most 32 MEAS providers are accepted; additional providers fail explicitly.
 */
[[nodiscard]] ClockAssessmentResult assess_clocks(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,ClockAssessmentOutputs out);

}
