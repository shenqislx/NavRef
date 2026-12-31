#include "navref/experiment/nav_pvt_export.hpp"

#include "navref/core/gnss_time.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/math/atlas.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace navref::experiment {
namespace {

constexpr double kRadToDeg = 57.295779513082320876;
constexpr double kHeadingValidSpeedMps = 0.5;
constexpr double kUnknownPdop = 99.99;
constexpr double kUnknownSpeedAccuracyMps = 99.999;
constexpr std::int64_t kNanosecondsPerDay = 86400LL * kNanosecondsPerSecond;
constexpr int kUnixDaysAtGpsEpoch = 3657;

/**
 * @brief Split one CSV line on commas.
 * @param line Input line without requiring a trailing comma.
 * @return Field strings, including empty trailing fields.
 */
std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::string current;
    for (const char ch : line) {
        if (ch == ',') {
            fields.push_back(current);
            current.clear();
        } else if (ch != '\r') {
            current.push_back(ch);
        }
    }
    fields.push_back(current);
    return fields;
}

/**
 * @brief Parse a required floating-point CSV field.
 * @param text Field text.
 * @param name Field name used in the error message.
 * @return Parsed value.
 * @throws std::runtime_error If the field is empty or not finite.
 */
double parse_required_double(const std::string& text, const char* name) {
    if (text.empty()) {
        throw std::runtime_error(std::string("missing trajectory field ") + name);
    }
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error(std::string("invalid trajectory field ") + name);
    }
    return value;
}

/**
 * @brief Convert days since 1970-01-01 to a Gregorian civil date.
 * @param unix_days Days since the Unix epoch.
 * @param year Output year.
 * @param month Output month in [1, 12].
 * @param day Output day of month.
 */
void civil_from_unix_days(int unix_days, int& year, unsigned& month, unsigned& day) {
    unix_days += 719468;
    const int era = (unix_days >= 0 ? unix_days : unix_days - 146096) / 146097;
    const unsigned day_of_era = static_cast<unsigned>(unix_days - era * 146097);
    const unsigned year_of_era =
        (day_of_era - day_of_era / 1460 + day_of_era / 36524 - day_of_era / 146096) / 365;
    year = static_cast<int>(year_of_era) + era * 400;
    const unsigned day_of_year =
        day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    const unsigned month_prime = (5 * day_of_year + 2) / 153;
    day = day_of_year - (153 * month_prime + 2) / 5 + 1;
    month = month_prime < 10 ? month_prime + 3 : month_prime - 9;
    year += month <= 2 ? 1 : 0;
}

/**
 * @brief Convert a GPST instant to UTC calendar fields with a constant leap offset.
 * @param time GPST epoch.
 * @param gps_minus_utc_s GPST minus UTC in seconds.
 * @return UTC fields with valid-date, valid-time and fully-resolved flags set.
 */
io::NavPvtUtc utc_from_gpst(GnssTime time, int gps_minus_utc_s) {
    const std::int64_t utc_ns =
        time.gpst_ns() - static_cast<std::int64_t>(gps_minus_utc_s) * kNanosecondsPerSecond;
    std::int64_t days = utc_ns / kNanosecondsPerDay;
    std::int64_t sod_ns = utc_ns % kNanosecondsPerDay;
    if (sod_ns < 0) {
        sod_ns += kNanosecondsPerDay;
        --days;
    }
    int year = 0;
    unsigned month = 0;
    unsigned day = 0;
    civil_from_unix_days(static_cast<int>(days) + kUnixDaysAtGpsEpoch, year, month, day);
    const std::int64_t second_of_day = sod_ns / kNanosecondsPerSecond;
    io::NavPvtUtc utc;
    utc.year = static_cast<std::uint16_t>(year);
    utc.month = static_cast<std::uint8_t>(month);
    utc.day = static_cast<std::uint8_t>(day);
    utc.hour = static_cast<std::uint8_t>(second_of_day / 3600);
    utc.minute = static_cast<std::uint8_t>((second_of_day / 60) % 60);
    utc.second = static_cast<std::uint8_t>(second_of_day % 60);
    utc.nano = static_cast<std::int32_t>(sod_ns % kNanosecondsPerSecond);
    utc.accuracy_ns = 1000000;
    utc.valid_date = true;
    utc.valid_time = true;
    utc.fully_resolved = true;
    return utc;
}

/**
 * @brief Load used-satellite counts keyed by GPST nanoseconds.
 * @param quality_csv Quality file path. Empty returns an empty map.
 * @return Satellite counts.
 */
std::map<std::int64_t, std::uint8_t> load_used_satellites(
    const std::filesystem::path& quality_csv) {
    std::map<std::int64_t, std::uint8_t> counts;
    if (quality_csv.empty()) {
        return counts;
    }
    std::ifstream input(quality_csv);
    if (!input) {
        throw std::runtime_error("Cannot open quality CSV");
    }
    std::string line;
    if (!std::getline(input, line)) {
        throw std::runtime_error("quality CSV is empty");
    }
    while (std::getline(input, line)) {
        if (line.empty()) {
            continue;
        }
        const auto fields = split_csv(line);
        if (fields.size() < 3) {
            throw std::runtime_error("quality CSV row is missing used_satellites");
        }
        const auto gpst_ns = std::stoll(fields[0]);
        const int used = std::stoi(fields[2]);
        counts[gpst_ns] = static_cast<std::uint8_t>(used < 0 ? 0 : (used > 255 ? 255 : used));
    }
    return counts;
}

/**
 * @brief Map ECEF one-sigma components into NAV-PVT horizontal and vertical accuracy.
 * @param origin Geodetic epoch position.
 * @param sigma_ecef_m ECEF one-sigma components in metres.
 * @param horizontal_accuracy_m Output horizontal accuracy.
 * @param vertical_accuracy_m Output vertical accuracy.
 */
void ned_accuracy(const atlas::GeodeticPosition& origin, const Eigen::Vector3d& sigma_ecef_m,
                  double& horizontal_accuracy_m, double& vertical_accuracy_m) {
    const Eigen::Matrix3d rotation = atlas::rotation_ecef_to_ned(origin);
    Eigen::Vector3d variance_ned = Eigen::Vector3d::Zero();
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            variance_ned[row] += rotation(row, col) * rotation(row, col) * sigma_ecef_m[col] *
                                 sigma_ecef_m[col];
        }
    }
    horizontal_accuracy_m = std::sqrt(std::max(0.0, variance_ned.x() + variance_ned.y()));
    vertical_accuracy_m = std::sqrt(std::max(0.0, variance_ned.z()));
}

/**
 * @brief Build one NAV-PVT record from a valid trajectory epoch.
 * @param time GPST epoch.
 * @param position_ecef_m Antenna ECEF position.
 * @param velocity_ecef_mps Antenna ECEF velocity.
 * @param sigma_ecef_m ECEF one-sigma position components.
 * @param solution_type Solve solution label.
 * @param num_sv Used satellite count.
 * @param gps_minus_utc_s GPST minus UTC in seconds.
 * @return Packed-ready NAV-PVT fields.
 */
io::NavPvtResult make_nav_pvt(GnssTime time, const Eigen::Vector3d& position_ecef_m,
                              const Eigen::Vector3d& velocity_ecef_mps,
                              const Eigen::Vector3d& sigma_ecef_m, const std::string& solution_type,
                              std::uint8_t num_sv, int gps_minus_utc_s) {
    const auto llh = atlas::ecef_to_geodetic(position_ecef_m);
    const Eigen::Vector3d velocity_ned_mps =
        atlas::rotation_ecef_to_ned(llh) * velocity_ecef_mps;
    io::NavPvtResult pvt;
    const auto week_tow = time.week_tow();
    std::int64_t itow_ms = (week_tow.tow_ns + 500000) / 1000000;
    if (itow_ms >= 604800000) {
        itow_ms = 0;
    }
    pvt.itow_ms = static_cast<std::uint32_t>(itow_ms);
    pvt.utc = utc_from_gpst(time, gps_minus_utc_s);
    const bool fused = solution_type.find("loosely_coupled") != std::string::npos;
    pvt.native_fix_type = fused ? 4 : 3;
    pvt.fix_type = fused ? io::NavPvtFixType::GnssDeadReckoning : io::NavPvtFixType::Fix3D;
    pvt.fix_ok = true;
    pvt.differential_solution = false;
    pvt.carrier_solution = io::NavPvtCarrierSolution::None;
    pvt.invalid_llh = false;
    pvt.num_sv = num_sv;
    pvt.longitude_deg = llh.longitude_rad * kRadToDeg;
    pvt.latitude_deg = llh.latitude_rad * kRadToDeg;
    pvt.ellipsoidal_height_m = llh.ellipsoidal_height_m;
    pvt.msl_height_m = llh.ellipsoidal_height_m;
    ned_accuracy(llh, sigma_ecef_m, pvt.horizontal_accuracy_m, pvt.vertical_accuracy_m);
    pvt.velocity_ned_mps = velocity_ned_mps;
    pvt.ground_speed_mps = std::hypot(velocity_ned_mps.x(), velocity_ned_mps.y());
    double heading_deg = std::atan2(velocity_ned_mps.y(), velocity_ned_mps.x()) * kRadToDeg;
    if (heading_deg < 0.0) {
        heading_deg += 360.0;
    }
    pvt.motion_heading_deg = heading_deg;
    pvt.vehicle_heading_deg = heading_deg;
    pvt.vehicle_heading_valid = pvt.ground_speed_mps >= kHeadingValidSpeedMps;
    pvt.speed_accuracy_mps = kUnknownSpeedAccuracyMps;
    pvt.heading_accuracy_deg = pvt.vehicle_heading_valid ? 0.0 : 180.0;
    pvt.pdop = kUnknownPdop;
    return pvt;
}

}  /* namespace */

/**
 * @brief Convert a Schema v2 trajectory into checksum-valid UBX-NAV-PVT frames.
 * @param trajectory_csv Solve trajectory path.
 * @param output_ubx Destination UBX path.
 * @param quality_csv Optional quality path.
 * @param gps_minus_utc_s GPST minus UTC in seconds.
 * @return Export counts.
 */
NavPvtExportResult export_trajectory_nav_pvt(const std::filesystem::path& trajectory_csv,
                                             const std::filesystem::path& output_ubx,
                                             const std::filesystem::path& quality_csv,
                                             int gps_minus_utc_s) {
    if (gps_minus_utc_s < 0) {
        throw std::runtime_error("gps_minus_utc_s must be non-negative");
    }
    if (std::filesystem::exists(output_ubx)) {
        throw std::runtime_error("NAV-PVT output file already exists");
    }
    std::ifstream trajectory(trajectory_csv);
    if (!trajectory) {
        throw std::runtime_error("Cannot open trajectory CSV");
    }
    const auto satellites = load_used_satellites(quality_csv);
    std::string header;
    if (!std::getline(trajectory, header) ||
        header.find("gpst_ns,stream,valid,reference_point,x_m,y_m,z_m") != 0) {
        throw std::runtime_error("trajectory CSV header is not a Schema v2 trajectory");
    }
    if (output_ubx.has_parent_path()) {
        std::filesystem::create_directories(output_ubx.parent_path());
    }
    const auto temporary = output_ubx.string() + ".tmp";
    std::filesystem::remove(temporary);
    try {
        std::ofstream output(temporary, std::ios::binary);
        if (!output) {
            throw std::runtime_error("Cannot create NAV-PVT UBX output");
        }

        NavPvtExportResult result;
        std::string line;
        while (std::getline(trajectory, line)) {
            if (line.empty()) {
                continue;
            }
            const auto fields = split_csv(line);
            if (fields.size() < 19) {
                throw std::runtime_error("trajectory CSV row has too few fields");
            }
            if (fields[2] != "1") {
                ++result.epochs_skipped;
                continue;
            }
            const auto gpst_ns = std::stoll(fields[0]);
            const Eigen::Vector3d position(parse_required_double(fields[4], "x_m"),
                                           parse_required_double(fields[5], "y_m"),
                                           parse_required_double(fields[6], "z_m"));
            const Eigen::Vector3d velocity(parse_required_double(fields[7], "vx_mps"),
                                           parse_required_double(fields[8], "vy_mps"),
                                           parse_required_double(fields[9], "vz_mps"));
            const Eigen::Vector3d sigma(parse_required_double(fields[15], "sigma_x_m"),
                                        parse_required_double(fields[16], "sigma_y_m"),
                                        parse_required_double(fields[17], "sigma_z_m"));
            std::uint8_t num_sv = 0;
            const auto found = satellites.find(gpst_ns);
            if (found != satellites.end()) {
                num_sv = found->second;
            }
            const auto pvt = make_nav_pvt(GnssTime::from_gpst_ns(gpst_ns), position, velocity, sigma,
                                          fields[18], num_sv, gps_minus_utc_s);
            const auto frame = io::encode_ubx_frame(0x01, 0x07, io::encode_nav_pvt_payload(pvt));
            output.write(reinterpret_cast<const char*>(frame.data()),
                         static_cast<std::streamsize>(frame.size()));
            if (!output) {
                throw std::runtime_error("Failed to write NAV-PVT UBX output");
            }
            ++result.epochs_written;
        }
        output.close();
        if (result.epochs_written == 0) {
            throw std::runtime_error("trajectory CSV has no valid epochs");
        }
        std::filesystem::rename(temporary, output_ubx);
        return result;
    } catch (...) {
        std::filesystem::remove(temporary);
        std::filesystem::remove(output_ubx);
        throw;
    }
}

}  /* namespace navref::experiment */
