#pragma once

#include "navref/io/ubx_reader.hpp"
#include <cstdint>
#include <iosfwd>
#include <string>

namespace navref::experiment {

struct ClockAssessmentResult {
    io::UbxReaderStats reader;
    std::uint64_t rawx_frames{0},rawx_timed{0},status_frames{0},status_valid{0},clock_frames{0};
    std::uint64_t raw_frames{0},meas_frames{0},decode_failures{0},global_boundaries{0},evidence_boundaries{0};
    std::uint64_t sensor_streams{0},sensor_wraps{0},sensor_boundaries{0},reordered_tags{0},forward_gaps{0};
    std::uint64_t rate_windows{0},uptime_fits{0},uptime_rejected{0},uptime_validated{0};
    std::uint64_t calibrated_tags{0},calibrated_equal{0},calibrated_different{0};
    std::uint64_t raw_cadence_segments{0},meas_cadence_segments{0},raw_rate_models{0},meas_rate_models{0};
    std::uint64_t raw_validated_models{0},meas_validated_models{0};
    std::uint64_t meas_late_dropped{0},meas_buffer_overflows{0},suppressed_short_segments{0},suppressed_short_models{0},suppressed_short_windows{0},suppressed_events{0};
    std::uint64_t empty_esf_meas{0},raw_epoch_gaps{0},raw_missing_epochs_candidate{0},meas_axis_gaps{0},meas_missing_samples_candidate{0},speed_tick_messages{0};
    bool timebase_exported{false};
    std::uint32_t meas_reorder_ticks{0};
    bool basic_coverage{false}; // At least one independent diagnostic capability; never sync readiness.
};
struct ClockAssessmentOutputs {
    std::ostream &segments,&windows,&uptime,&events,&models,&validation,&calibrated,&sequence,&event_summary;
    std::ostream* timebase{nullptr}; // Optional raw diagnostic anchors, never calibrated timestamps.
};

/**
 * @brief Stream independent native cadence, file-order rates and same-message clock relations.
 * @param input Mixed UBX/NMEA log.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @param out Distinct writable CSV streams.
 * @param meas_reorder_ticks Optional native-tick reorder horizon per MEAS axis (0 disables).
 * @return Coverage counts and reader integrity.
 * @note No calibrated sensor-to-GPST mapping. Domain unwrapping and rates are candidate evidence.
 * At most 32 MEAS providers; state is bounded independently of log duration.
 */
[[nodiscard]] ClockAssessmentResult assess_clocks(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,ClockAssessmentOutputs out,std::uint32_t meas_reorder_ticks=0);

}
