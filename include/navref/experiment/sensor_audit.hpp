#pragma once

#include "navref/io/ubx_reader.hpp"
#include <iosfwd>
#include <string>

namespace navref::experiment {

struct SensorAuditResult {
    io::UbxReaderStats reader;
    std::uint64_t rawx_frames{0},raw_frames{0},meas_frames{0},timegps_frames{0},decode_failures{0};
};

/** @brief Audit one receiver's UBX time streams without inferring cross-clock anchors.
 * @param input Binary UBX stream. @param receiver_id Receiver identity. @param source_id Log identity.
 * @param sensors Raw sensor CSV. @param gnss GNSS time CSV. @param frames Frame completeness CSV.
 * @param summary Per-axis cadence CSV. @param diagnostics Diagnostic CSV. @return Reader/count statistics.
 * @note No sensor-to-GPST mapping, rollover inference or physical simultaneity assertion. */
[[nodiscard]] SensorAuditResult audit_sensor_timing(std::istream& input,const std::string& receiver_id,
    const std::string& source_id,std::ostream& sensors,std::ostream& gnss,std::ostream& frames,
    std::ostream& summary,std::ostream& diagnostics);

}
