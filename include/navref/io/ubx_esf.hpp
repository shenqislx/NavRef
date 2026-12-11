#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"
#include "navref/io/ubx_navigation_time.hpp"
#include <array>
#include <variant>

namespace navref::io {

// Sensor values remain in their source frame and clock domain.
enum class EsfSensorUnit { Unknown, AngularRateRadps, SpecificForceMps2, Celsius, SpeedMps, WheelTicks };
enum class EsfSensorType : std::uint8_t {
    None=0, GyroscopeZ=5, WheelTickLeft=8, WheelTickRight=9, SpeedTick=10,
    Speed=11, Temperature=12, GyroscopeY=13, GyroscopeX=14,
    AccelerometerX=16, AccelerometerY=17, AccelerometerZ=18, Unknown=255
};
// Compatibility with documented F9K output/input type, not estimator acceptance.
enum class EsfTypeCompatibility { NoData, Supported, UnsupportedInMessage, UnknownType };

struct EsfSensorWord {
    std::uint32_t raw_word{0};
    std::uint8_t data_type{0};
    EsfSensorType sensor_type{EsfSensorType::None};
    EsfTypeCompatibility compatibility{EsfTypeCompatibility::NoData};
    std::uint32_t data_field{0}; // Original 24 bits, including sign/direction.
    EsfSensorUnit unit{EsfSensorUnit::Unknown};
    std::optional<double> value; // Scaled physical value; ticks are unsigned counts.
    std::optional<bool> backwards; // Only wheel/speed ticks.
};

struct EsfMeas {
    std::uint32_t time_tag{0};
    MeasurementTime sensor_time; // Provider-scoped native tick; tick factor unknown.
    std::uint16_t flags{0},provider_id{0};
    std::uint8_t time_mark_sent{0},reported_count{0};
    bool falling_edge{false};
    std::optional<std::uint32_t> calibrated_time_tag_ms;
    MeasurementTime calibrated_receiver_time; // Local receiver time only, not GPST.
    std::vector<EsfSensorWord> measurements;
};

struct EsfRawRecord {
    EsfSensorWord measurement;
    std::uint32_t sensor_time_tag{0}; // Native per-record tick; units not inferred.
    MeasurementTime sensor_time;
};
struct EsfRaw { std::vector<EsfRawRecord> measurements; };

struct EsfAlg {
    std::uint32_t itow_ms{0};
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    std::uint8_t version{0},flags{0},error{0},alignment_status{0};
    bool automatic_alignment_running{false},tilt_error{false},yaw_error{false},angle_error{false};
    // Installation-frame to IMU-frame angles; not a navigation attitude.
    double yaw_rad{0},pitch_rad{0},roll_rad{0};

    /** @brief Check finite protocol angle ranges, independent of alignment state.
     * @return True for yaw [0,2pi], pitch [-pi/2,pi/2], roll [-pi,pi]. */
    [[nodiscard]] bool angles_in_range() const noexcept;

    /** @brief Conservative candidate gate for fixed/coarse/fine alignment angles.
     * @return True for in-range angles, supported usable status and no reported errors.
     * @note Does not validate mounting calibration or infer a rotation convention. */
    [[nodiscard]] bool usable_alignment_angles() const noexcept;
};

struct EsfIns {
    std::uint32_t bitfield{0},itow_ms{0};
    std::uint8_t version{0};
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    // Filter-compensated vehicle-frame dynamics; acceleration excludes gravity.
    std::array<ScalarMeasurement,3> angular_rate_radps;
    std::array<ScalarMeasurement,3> gravity_free_acceleration_mps2;
};

struct EsfSensorStatus {
    std::uint8_t status1{0},status2{0},frequency_hz{0},faults{0},data_type{0};
    EsfSensorType sensor_type{EsfSensorType::None};
    bool used{false},ready{false};
    std::uint8_t calibration_status{0},time_status{0};
    bool bad_measurement{false},bad_time_tag{false},missing_measurement{false},noisy_measurement{false};
};

struct EsfStatus {
    std::uint32_t itow_ms{0};
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    std::uint8_t version{0},init_status1{0},init_status2{0},fusion_mode{0};
    std::uint8_t wheel_tick_init{0},mount_alignment_init{0},ins_init{0},imu_init{0};
    std::vector<EsfSensorStatus> sensors;
};

// A captured command, not evidence that a reset succeeded.
struct EsfResetAlg {};
using EsfPayload=std::variant<EsfMeas,EsfRaw,EsfStatus,EsfResetAlg,EsfAlg,EsfIns>;
struct EsfResult {
    std::string receiver_id;
    SourceLocation source;
    UbxMessageId message_id{0,0};
    EsfPayload payload;
};

/** @brief Identify one of the six F9 LAP 1.50 ESF message IDs.
 * @param frame UBX frame. @return True for a supported ESF ID, regardless of payload length. */
[[nodiscard]] bool is_esf(const UbxFrame& frame) noexcept;

/** @brief Decode ESF data or captured RESETALG command from a checksum-validated frame.
 * @param frame UBX frame. @param receiver_id Receiver identity. @param source_id Log identity.
 * @return Typed payload with raw flags, native ticks and provenance.
 * @throws std::invalid_argument Unsupported ID/version, malformed length/count or empty identity.
 * @note No clock mapping, grouping of IMU axes, mounting rotation, reset action or fusion. */
[[nodiscard]] EsfResult decode_esf(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

}
