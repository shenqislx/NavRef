#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"
#include "navref/io/ubx_navigation_time.hpp"
#include <array>

namespace navref::io {

struct NavAttResult {
    std::string receiver_id;
    SourceLocation source;
    std::uint32_t itow_ms{0};
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    std::uint8_t version{0};
    // Vehicle roll, pitch, heading, in radians. Accuracy zero means unavailable.
    std::array<ScalarMeasurement,3> attitude_rad;
    // Receiver accuracy estimates, not assumed to be calibrated 1-sigma values.
    std::array<double,3> reported_accuracy_rad{};
};

struct NavStatusResult {
    std::string receiver_id;
    SourceLocation source;
    std::uint32_t itow_ms{0};
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    std::uint8_t gps_fix{0},flags{0},fix_status{0},flags2{0};
    bool fix_ok{false},differential_solution{false},week_set{false},tow_set{false};
    bool differential_corrections_available{false},carrier_solution_valid{false};
    std::uint8_t map_matching{0},power_save_state{0},spoof_detection_state{0},carrier_solution{0};
    std::uint32_t time_to_first_fix_ms{0},milliseconds_since_startup{0};
};

/** @brief Identify primary NAV-ATT. @param frame UBX frame. @return ID match. */
[[nodiscard]] bool is_nav_att(const UbxFrame& frame) noexcept;
/** @brief Decode vehicle attitude, retaining unavailable angles. @param frame UBX frame.
 * @param receiver_id Receiver identity. @param source_id Log identity. @return Native attitude.
 * @throws std::invalid_argument Invalid message, version, length or identity. */
[[nodiscard]] NavAttResult decode_nav_att(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

/** @brief Identify primary NAV-STATUS. @param frame UBX frame. @return ID match. */
[[nodiscard]] bool is_nav_status(const UbxFrame& frame) noexcept;
/** @brief Decode navigation status flags. @param frame UBX frame.
 * @param receiver_id Receiver identity. @param source_id Log identity. @return Native status.
 * @throws std::invalid_argument Invalid message, length or identity.
 * @note week_set/tow_set alone do not provide the missing GPS week or absolute time. */
[[nodiscard]] NavStatusResult decode_nav_status(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

}
