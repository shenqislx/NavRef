#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"

#include <Eigen/Core>
#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace navref::io {

// Navigation time metadata

/** Message association class when priority navigation is enabled; not a physical clock. */
enum class NavigationGroup { Unknown, PrimaryPriority, PrimaryNonPriority, Secondary };

/**
 * @brief Preserve receiver navigation iTOW without inferring GPS week or synchronization.
 * @param itow Native milliseconds of week.
 * @param receiver Receiver identity.
 * @return Unresolved time in the receiver's navigation iTOW domain; invalid ticks omitted.
 * @note Same domain/tick is not evidence of the same solution, particularly across
 * navigation groups, resets, week rollovers or priority-mode changes.
 */
[[nodiscard]] inline MeasurementTime navigation_itow(std::uint32_t itow,const std::string& receiver) {
    MeasurementTime t;
    t.clock_domain=receiver+":navigation_itow_ms";
    if(itow<604800000u) t.native_tick=itow;
    return t;
}

// RXM-RAWX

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

// NAV-PVT / NAV2-PVT

enum class NavPvtFixType : std::uint8_t {
    NoFix=0, DeadReckoning=1, Fix2D=2, Fix3D=3, GnssDeadReckoning=4, TimeOnly=5, Unknown=255
};
enum class NavPvtCarrierSolution : std::uint8_t { None=0, Float=1, Fixed=2, Reserved=3 };
enum class NavPvtSource { Unknown, Primary, Secondary };

struct NavPvtUtc {
    std::uint16_t year{0};
    std::uint8_t month{0},day{0},hour{0},minute{0},second{0};
    std::int32_t nano{0}; // Signed fraction of UTC second; do not add to iTOW.
    std::uint32_t accuracy_ns{0};
    bool valid_date{false},valid_time{false},fully_resolved{false};

    /**
     * @brief Check Gregorian calendar fields and documented UTC time ranges.
     * @return True for a structurally plausible calendar, without checking receiver flags.
     * @note Second 60 is permitted; actual leap-second occurrence is not verified.
     * Signed nano may be in [-1e9,1e9], per F9 LAP 1.50. No GPST inference.
     */
    [[nodiscard]] bool calendar_fields_valid() const noexcept;

    /**
     * @brief Check calendar fields and receiver UTC validity flags.
     * @return True if fields are plausible and validDate, validTime and fullyResolved are set.
     * @note This is a conservative calendar-use gate, not an absolute time or sync guarantee.
     */
    [[nodiscard]] bool usable_calendar() const noexcept;
};

struct NavPvtResult {
    std::string receiver_id;
    SourceLocation source;
    NavPvtSource navigation_source{NavPvtSource::Unknown};
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    // Native navigation epoch only: NAV-PVT does not carry GPS week.
    std::uint32_t itow_ms{0};
    MeasurementTime measurement_time;
    NavPvtUtc utc;
    std::uint8_t native_fix_type{255},valid{0},flags{0},flags2{0},num_sv{0};
    std::uint16_t flags3{0};
    // flags3 bits 4..1: interval code, not seconds (0 unavailable, >=12 at least 120 s).
    std::uint8_t last_correction_age_code{0};
    NavPvtFixType fix_type{NavPvtFixType::Unknown};
    NavPvtCarrierSolution carrier_solution{NavPvtCarrierSolution::None};
    bool fix_ok{false},differential_solution{false},invalid_llh{true},
        vehicle_heading_valid{false},magnetic_declination_valid{false};
    double longitude_deg{0},latitude_deg{0},ellipsoidal_height_m{0},msl_height_m{0};
    double horizontal_accuracy_m{0},vertical_accuracy_m{0};
    Eigen::Vector3d velocity_ned_mps=Eigen::Vector3d::Zero();
    double ground_speed_mps{0},motion_heading_deg{0},speed_accuracy_mps{0},
        heading_accuracy_deg{0},pdop{0};
    double vehicle_heading_deg{0},magnetic_declination_deg{0},magnetic_accuracy_deg{0};

    /**
     * @brief Check receiver-reported fix and plausible 3D coordinates for comparison.
     * @return True for valid 3D GNSS, combined GNSS/DR or DR-only fix, with valid LLH.
     * @note A DR or combined fix is not an independent GNSS solution or ground truth.
     * This is a conservative comparison gate, not a claim of integrity or time alignment.
     */
    [[nodiscard]] bool usable_3d_position() const noexcept;
};

struct NavPvtEcef {
    Eigen::Vector3d position_ecef_m=Eigen::Vector3d::Zero();
    Eigen::Vector3d velocity_ecef_mps=Eigen::Vector3d::Zero();
};

/**
 * @brief Identify UBX-NAV-PVT (01/07) or UBX-NAV2-PVT (29/07).
 * @param frame UBX frame.
 * @return Match for either navigation stream.
 */
[[nodiscard]] bool is_nav_pvt(const UbxFrame& frame) noexcept;

/**
 * @brief Decode a checksum-validated 92-byte F9 LAP NAV-PVT or NAV2-PVT frame.
 * @param frame Frame supplied by UbxReader.
 * @param receiver_id Nonempty receiver identity.
 * @param source_id Nonempty log identity.
 * @return Scaled values, original flags and native time.
 * @throws std::invalid_argument Invalid class/id, length or source identities.
 * @note Invalid fixes and timestamps remain decoded; native_tick is absent for out-of-range iTOW.
 * Navigation stream identity is retained. No UTC/GPST conversion, week inference, datum transform,
 * time alignment, covariance inference or reference-point adjustment is performed.
 */
[[nodiscard]] NavPvtResult decode_nav_pvt(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

/**
 * @brief Convert a usable 3D solution, explicitly assumed to use WGS84 ellipsoidal LLH.
 * @param pvt Decoded solution; caller verifies configured datum and output reference point.
 * @return ECEF position and velocity or absence for unusable 3D position.
 * @note NED velocity is rotated at its own LLH; down is positive. No lever arm, frame
 * realization/epoch alignment or time matching. Receiver accuracy fields are not covariance.
 */
[[nodiscard]] std::optional<NavPvtEcef> nav_pvt_wgs84_ecef(const NavPvtResult& pvt);

/**
 * @brief Encode one F9 LAP 92-byte NAV-PVT payload from scaled fields.
 * @param pvt Solution fields to pack. Source identities are ignored.
 * @return Little-endian 92-byte payload.
 * @throws std::invalid_argument If a packed field is non-finite or outside the protocol range.
 * @note Longitude, latitude, height, velocity and heading are rounded to the NAV-PVT LSBs.
 * Raw flag bytes are rebuilt from the decoded semantic flags. This writes an interchange
 * payload; it does not claim that the source was a receiver NAV-PVT solution.
 */
[[nodiscard]] std::vector<std::uint8_t> encode_nav_pvt_payload(const NavPvtResult& pvt);

/**
 * @brief Wrap a payload in a checksum-valid UBX frame.
 * @param message_class UBX class byte.
 * @param message_id UBX identifier byte.
 * @param payload Message payload, at most 65535 bytes.
 * @return Complete frame including sync bytes and CK_A/CK_B.
 * @throws std::invalid_argument If the payload exceeds the protocol length.
 */
[[nodiscard]] std::vector<std::uint8_t> encode_ubx_frame(
    std::uint8_t message_class, std::uint8_t message_id,
    const std::vector<std::uint8_t>& payload);

// NAV-ATT / NAV-STATUS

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

/**
 * @brief Identify primary NAV-ATT.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_nav_att(const UbxFrame& frame) noexcept;
/**
 * @brief Decode vehicle attitude, retaining unavailable angles.
 * @param frame UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Native attitude.
 * @throws std::invalid_argument Invalid message, version, length or identity.
 */
[[nodiscard]] NavAttResult decode_nav_att(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

/**
 * @brief Identify primary NAV-STATUS.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_nav_status(const UbxFrame& frame) noexcept;
/**
 * @brief Decode navigation status flags.
 * @param frame UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Native status.
 * @throws std::invalid_argument Invalid message, length or identity.
 * @note week_set/tow_set alone do not provide the missing GPS week or absolute time.
 */
[[nodiscard]] NavStatusResult decode_nav_status(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

// NAV-TIMEGPS / NAV2-TIMEGPS

struct NavTimeGpsResult {
    std::string receiver_id;
    SourceLocation source;
    NavigationGroup navigation_group{NavigationGroup::Unknown};
    std::uint32_t itow_ms{0},accuracy_ns{0};
    std::int32_t ftow_ns{0};
    std::int16_t week{0};
    std::int8_t leap_seconds{0};
    std::uint8_t valid{0};
    bool tow_valid{false},week_valid{false},leap_seconds_valid{false};
    MeasurementTime measurement_time;
};

/**
 * @brief Identify NAV/NAV2 TIMEGPS.
 * @param frame UBX frame.
 * @return Match.
 */
[[nodiscard]] bool is_nav_timegps(const UbxFrame& frame) noexcept;
/**
 * @brief Decode GPS navigation time; not a sensor sample anchor.
 * @param frame Validated UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Native fields and GPST only when validity and range checks pass.
 */
[[nodiscard]] NavTimeGpsResult decode_nav_timegps(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

// ESF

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

    /**
     * @brief Check finite protocol angle ranges, independent of alignment state.
     * @return True for yaw [0,2pi], pitch [-pi/2,pi/2], roll [-pi,pi].
     */
    [[nodiscard]] bool angles_in_range() const noexcept;

    /**
     * @brief Conservative candidate gate for fixed/coarse/fine alignment angles.
     * @return True for in-range angles, supported usable status and no reported errors.
     * @note Does not validate mounting calibration or infer a rotation convention.
     */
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

/**
 * @brief Identify one of the six F9 LAP 1.50 ESF message IDs.
 * @param frame UBX frame.
 * @return True for a supported ESF ID, regardless of payload length.
 */
[[nodiscard]] bool is_esf(const UbxFrame& frame) noexcept;

/**
 * @brief Identify a checksum-valid empty ESF-MEAS frame, not a documented poll.
 * @param frame Validated UBX frame.
 * @return True for class 0x10, ID 0x02 and empty payload.
 */
[[nodiscard]] bool is_empty_esf_meas(const UbxFrame& frame) noexcept;

/**
 * @brief Decode ESF data or captured RESETALG command from a checksum-validated frame.
 * @param frame UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Typed payload with raw flags, native ticks and provenance.
 * @throws std::invalid_argument Unsupported ID/version, malformed length/count or empty identity.
 * @note No clock mapping, grouping of IMU axes, mounting rotation, reset action or fusion.
 */
[[nodiscard]] EsfResult decode_esf(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);


// Receiver clock and configuration diagnostics

struct NavClockResult {
    std::string receiver_id;
    SourceLocation source;
    MeasurementTime measurement_time;
    NavigationGroup navigation_group{NavigationGroup::PrimaryNonPriority};
    std::uint32_t itow_ms{0},time_accuracy_ns{0},frequency_accuracy_psps{0};
    std::int32_t clock_bias_ns{0},clock_drift_nsps{0};
};
struct MonVerResult {
    SourceLocation source;
    bool poll{false};
    std::string software,hardware;
    std::vector<std::string> extensions;
};
struct AckResult {
    SourceLocation source;
    bool acknowledged{false};
    UbxMessageId target{0,0};
};
enum class CfgDataType { Unknown, L, U1, U2, U4, I2, E1 };
struct CfgKeyDescriptor {
    std::uint32_t key;
    const char* name;
    CfgDataType type;
    double scale;
    const char* unit;
};
struct CfgValue {
    std::uint32_t key{0};
    std::vector<std::uint8_t> bytes; // Empty for a query; response bytes are little endian.
    std::optional<std::uint64_t> raw_bits;
    std::string name; // Empty for keys not in the small verified catalog.
    CfgDataType type{CfgDataType::Unknown};
    std::string unit,enum_label;
    std::optional<double> physical_value;
    std::optional<bool> semantic_valid;
};
struct CfgValgetResult {
    SourceLocation source;
    std::uint8_t version{0},layer{0};
    std::uint16_t position{0};
    std::vector<CfgValue> items;
    bool protocol_constraints_valid{false};
};

/**
 * @brief Identify NAV-CLOCK.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_nav_clock(const UbxFrame& frame) noexcept;
/**
 * @brief Identify supported documented empty navigation poll requests.
 * @param frame UBX frame.
 * @return True for a supported poll, never an empty sensor telemetry frame.
 */
[[nodiscard]] bool is_navigation_poll(const UbxFrame& frame) noexcept;
/**
 * @brief Decode receiver clock solution without inferring GPS week or sensor synchronization.
 * @param frame Validated UBX frame.
 * @param receiver_id Receiver identity.
 * @param source_id Log identity.
 * @return Clock estimates and unresolved native iTOW.
 */
[[nodiscard]] NavClockResult decode_nav_clock(const UbxFrame& frame,const std::string& receiver_id,const std::string& source_id);
/**
 * @brief Identify MON-VER.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_mon_ver(const UbxFrame& frame) noexcept;
/**
 * @brief Decode a MON-VER poll or version response.
 * @param frame Validated frame.
 * @param source_id Log identity.
 * @return Bounded version strings and extensions.
 */
[[nodiscard]] MonVerResult decode_mon_ver(const UbxFrame& frame,const std::string& source_id);
/**
 * @brief Identify ACK-ACK or ACK-NAK.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_ack(const UbxFrame& frame) noexcept;
/**
 * @brief Decode acknowledgement and referenced message identity.
 * @param frame Validated frame.
 * @param source_id Log identity.
 * @return ACK or NAK evidence, not a configuration transaction result.
 */
[[nodiscard]] AckResult decode_ack(const UbxFrame& frame,const std::string& source_id);
/**
 * @brief Identify CFG-VALGET.
 * @param frame UBX frame.
 * @return ID match.
 */
[[nodiscard]] bool is_cfg_valget(const UbxFrame& frame) noexcept;
/**
 * @brief Decode CFG-VALGET request keys or response values by encoded storage width.
 * @param frame Validated frame.
 * @param source_id Log identity.
 * @return Version, layer, position and ordered entries, including unknown keys.
 * @note Storage width does not determine signedness, floating point type or scale.
 */
[[nodiscard]] CfgValgetResult decode_cfg_valget(const UbxFrame& frame,const std::string& source_id);

}
