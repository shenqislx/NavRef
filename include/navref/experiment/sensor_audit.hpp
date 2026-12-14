#pragma once

#include "navref/io/ubx_reader.hpp"
#include <array>
#include <iosfwd>
#include <map>
#include <string>

namespace navref::experiment {

enum class SensorAuditStatus { Success, PartialData, NoUsableData };

struct SensorAuditResult {
    io::UbxReaderStats reader;
    SensorAuditStatus status{SensorAuditStatus::NoUsableData};
    std::uint64_t rawx_frames{0},raw_frames{0},meas_frames{0},clock_frames{0},legacy_timegps_frames{0},nmea_fix_frames{0},mon_ver_frames{0},ack_frames{0},valget_frames{0},decode_failures{0};
    std::uint64_t rawx_timed{0},clock_timed{0},clock_gnss_time_confirmed{0},clock_confirmed_intervals{0},clock_consistency_intervals{0},navigation_polls{0},configuration_failures{0},nmea_auxiliary_invalid{0},raw_complete{0},meas_complete{0},association_candidates{0};
    std::uint64_t empty_esf_meas{0};
    std::array<std::uint64_t,6> raw_axes{},meas_axes{};
    std::map<std::string,std::uint64_t> failed_messages;
};

// All streams must be distinct, writable and outlive the audit.
struct SensorAuditOutputs {
    std::ostream &sensors,&gnss,&frames,&summary,&diagnostics,&segments,&windows,&histogram,
        &epochs,&association,&pvt,&attitude,&dynamics,&alignment,&clock,&nmea,&configuration,&clock_consistency;
};

/**
 * @brief Audit one receiver's UBX time streams without inferring cross-clock anchors.
 * @param input Binary UBX stream.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @param out Distinct output streams.
 * @return Dataset coverage and reader diagnostics.
 * @note Candidate segments and matches are diagnostic, not calibrated clock mappings.
 * Success means basic audit coverage, never physical synchronization.
 */
[[nodiscard]] SensorAuditResult audit_sensor_timing(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,SensorAuditOutputs out);

/**
 * @brief Stable dataset status name.
 * @param status Audit coverage status.
 * @return Name.
 */
[[nodiscard]] const char* sensor_audit_status_name(SensorAuditStatus status) noexcept;

}
