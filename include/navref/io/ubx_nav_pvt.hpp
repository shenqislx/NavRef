#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"
#include "navref/io/ubx_navigation_time.hpp"

#include <Eigen/Core>
#include <cstdint>
#include <optional>
#include <string>

namespace navref::io {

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

    /** @brief Check Gregorian calendar fields and documented UTC time ranges.
     * @return True for a structurally plausible calendar, without checking receiver flags.
     * @note Second 60 is permitted; actual leap-second occurrence is not verified.
     * Signed nano may be in [-1e9,1e9], per F9 LAP 1.50. No GPST inference. */
    [[nodiscard]] bool calendar_fields_valid() const noexcept;

    /** @brief Check calendar fields and receiver UTC validity flags.
     * @return True if fields are plausible and validDate, validTime and fullyResolved are set.
     * @note This is a conservative calendar-use gate, not an absolute time or sync guarantee. */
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

    /** @brief Check receiver-reported fix and plausible 3D coordinates for comparison.
     * @return True for valid 3D GNSS, combined GNSS/DR or DR-only fix, with valid LLH.
     * @note A DR or combined fix is not an independent GNSS solution or ground truth.
     * This is a conservative comparison gate, not a claim of integrity or time alignment. */
    [[nodiscard]] bool usable_3d_position() const noexcept;
};

struct NavPvtEcef {
    Eigen::Vector3d position_ecef_m=Eigen::Vector3d::Zero();
    Eigen::Vector3d velocity_ecef_mps=Eigen::Vector3d::Zero();
};

/** @brief Identify UBX-NAV-PVT (01/07) or UBX-NAV2-PVT (29/07).
 * @param frame UBX frame. @return Match for either navigation stream. */
[[nodiscard]] bool is_nav_pvt(const UbxFrame& frame) noexcept;

/** @brief Decode a checksum-validated 92-byte F9 LAP NAV-PVT or NAV2-PVT frame.
 * @param frame Frame supplied by UbxReader. @param receiver_id Nonempty receiver identity.
 * @param source_id Nonempty log identity. @return Scaled values, original flags and native time.
 * @throws std::invalid_argument Invalid class/id, length or source identities.
 * @note Invalid fixes and timestamps remain decoded; native_tick is absent for out-of-range iTOW.
 * Navigation stream identity is retained. No UTC/GPST conversion, week inference, datum transform,
 * time alignment, covariance inference or reference-point adjustment is performed. */
[[nodiscard]] NavPvtResult decode_nav_pvt(const UbxFrame& frame,const std::string& receiver_id,
    const std::string& source_id);

/** @brief Convert a usable 3D solution, explicitly assumed to use WGS84 ellipsoidal LLH.
 * @param pvt Decoded solution; caller verifies configured datum and output reference point.
 * @return ECEF position and velocity or absence for unusable 3D position.
 * @note NED velocity is rotated at its own LLH; down is positive. No lever arm, frame
 * realization/epoch alignment or time matching. Receiver accuracy fields are not covariance. */
[[nodiscard]] std::optional<NavPvtEcef> nav_pvt_wgs84_ecef(const NavPvtResult& pvt);

}
