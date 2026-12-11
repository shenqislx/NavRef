#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/ubx_reader.hpp"

#include <Eigen/Core>
#include <cstdint>
#include <optional>
#include <string>

namespace navref::io {

enum class NavPvtFixType : std::uint8_t {
    NoFix=0, DeadReckoning=1, Fix2D=2, Fix3D=3, GnssDeadReckoning=4, TimeOnly=5, Unknown=255
};
enum class NavPvtCarrierSolution : std::uint8_t { None=0, Float=1, Fixed=2, Reserved=3 };

struct NavPvtUtc {
    std::uint16_t year;
    std::uint8_t month,day,hour,minute,second;
    std::int32_t nano; // Signed fraction of UTC second; do not add to iTOW.
    std::uint32_t accuracy_ns;
    bool valid_date,valid_time,fully_resolved;
};

struct NavPvtResult {
    std::string receiver_id;
    SourceLocation source;
    // Native navigation epoch only: NAV-PVT does not carry GPS week.
    std::uint32_t itow_ms;
    MeasurementTime measurement_time;
    NavPvtUtc utc;
    std::uint8_t native_fix_type,valid,flags,flags2,num_sv;
    std::uint16_t flags3;
    NavPvtFixType fix_type;
    NavPvtCarrierSolution carrier_solution;
    bool fix_ok,differential_solution,invalid_llh,vehicle_heading_valid,magnetic_declination_valid;
    double longitude_deg,latitude_deg,ellipsoidal_height_m,msl_height_m;
    double horizontal_accuracy_m,vertical_accuracy_m;
    Eigen::Vector3d velocity_ned_mps;
    double ground_speed_mps,motion_heading_deg,speed_accuracy_mps,heading_accuracy_deg,pdop;
    double vehicle_heading_deg,magnetic_declination_deg,magnetic_accuracy_deg;

    /** @brief Check receiver-reported fix and plausible 3D coordinates for comparison.
     * @return True for valid 3D GNSS, combined GNSS/DR or DR-only fix, with valid LLH.
     * @note A DR or combined fix is not an independent GNSS solution or ground truth.
     * This is a conservative comparison gate, not a claim of integrity or time alignment. */
    [[nodiscard]] bool usable_3d_position() const noexcept;
};

struct NavPvtEcef {
    Eigen::Vector3d position_ecef_m;
    Eigen::Vector3d velocity_ecef_mps;
};

/** @brief Identify primary UBX-NAV-PVT (01/07). @param frame UBX frame. @return Match. */
[[nodiscard]] bool is_nav_pvt(const UbxFrame& frame) noexcept;

/** @brief Decode a checksum-validated primary 92-byte F9 LAP NAV-PVT frame.
 * @param frame Frame supplied by UbxReader. @param receiver_id Nonempty receiver identity.
 * @param source_id Nonempty log identity. @return Scaled values, original flags and native time.
 * @throws std::invalid_argument Invalid class/id, length or source identities.
 * @note Invalid fixes remain decoded. No UTC/GPST conversion, week inference, datum transform,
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
