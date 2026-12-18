#include "navref/experiment/manifest.hpp"
#include "navref/experiment/time_calibration.hpp"

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace navref::experiment {
namespace {

/**
 * @brief Build a minimal valid RINEX 3.05 empty mixed navigation header.
 * @return Minimal RINEX 3.05 header string.
 */
std::string minimal_rinex_header() {
    std::string first(60, ' ');
    first.replace(0, 9, "     3.05");
    first[20] = 'N';
    first[40] = 'M';
    return first + "RINEX VERSION / TYPE\n" +
           std::string(60, ' ') + "END OF HEADER\n";
}

/**
 * @brief Verify option validation rejects invalid bounds, zero averaging, and empty receiver identity.
 */
TEST(TimeCalibration, OptionValidation) {
    TimeCalibrationOptions opts;
    EXPECT_TRUE(valid_time_calibration_options(opts));

    auto bad_rx = opts;
    bad_rx.receiver_id.clear();
    EXPECT_FALSE(valid_time_calibration_options(bad_rx));

    auto bad_rate = opts;
    bad_rate.nominal_rate_ticks_per_s = -10.0;
    EXPECT_FALSE(valid_time_calibration_options(bad_rate));

    auto bad_avg = opts;
    bad_avg.anchor_averaging = 0u;
    EXPECT_FALSE(valid_time_calibration_options(bad_avg));

    auto bad_bounds = opts;
    bad_bounds.min_offset_s = 0.2;
    bad_bounds.max_offset_s = 0.1;
    EXPECT_FALSE(valid_time_calibration_options(bad_bounds));

    auto bad_window = opts;
    bad_window.evaluation_start_rel_s = 500.0;
    bad_window.evaluation_end_rel_s = 400.0;
    EXPECT_FALSE(valid_time_calibration_options(bad_window));
}

/**
 * @brief Verify canonical string labels for anchor modes, calibration status, and sync status.
 */
TEST(TimeCalibration, CanonicalStatusNames) {
    EXPECT_STREQ(time_anchor_mode_name(TimeAnchorMode::WireOrder), "wire_order");
    EXPECT_STREQ(time_anchor_mode_name(TimeAnchorMode::CalibTagDeembedded), "calib_tag_deembedded");
    EXPECT_STREQ(
        time_offset_calibration_status_name(fusion::TimeOffsetCalibrationStatus::Success),
        "Success");
    EXPECT_STREQ(
        time_offset_calibration_status_name(fusion::TimeOffsetCalibrationStatus::InsufficientData),
        "InsufficientData");
    EXPECT_STREQ(clock_sync_status_name(ClockSyncStatus::Unresolved), "Unresolved");
    EXPECT_STREQ(
        clock_sync_status_name(ClockSyncStatus::PhysicalOffsetCalibrated),
        "PhysicalOffsetCalibrated");
}

/**
 * @brief Verify empty UBX stream with valid RINEX header returns InsufficientData and Unresolved sync status.
 */
TEST(TimeCalibration, EmptyUbxReturnsInsufficientData) {
    std::istringstream ubx_in("");
    std::istringstream nav_in(minimal_rinex_header());
    std::ostringstream profile, residuals, anchors;

    const auto result = calibrate_ubx_time_alignment(
        ubx_in, nav_in, "empty.ubx", "empty.rnx", TimeCalibrationOptions{},
        {&profile, &residuals, &anchors});
    EXPECT_EQ(result.rinex_version, "3.05");
    EXPECT_EQ(result.imu_samples, 0u);
    EXPECT_EQ(result.valid_rawx_epochs, 0u);
    EXPECT_EQ(result.spp_solved_epochs, 0u);
    EXPECT_EQ(result.tdcp_intervals, 0u);
    EXPECT_EQ(result.calibration.status, fusion::TimeOffsetCalibrationStatus::InsufficientData);
    EXPECT_EQ(result.final_sync_status, ClockSyncStatus::Unresolved);
    EXPECT_FALSE(result.handoff.has_value());
    EXPECT_FALSE(result.hardware_latency_median_ms.has_value());
}

/**
 * @brief Verify invalid options or empty source identities throw std::invalid_argument.
 */
TEST(TimeCalibration, RejectsInvalidArguments) {
    std::istringstream ubx_in("");
    std::istringstream nav_in(minimal_rinex_header());
    EXPECT_THROW(
        static_cast<void>(calibrate_ubx_time_alignment(ubx_in, nav_in, "", "nav.rnx")),
        std::invalid_argument);
    EXPECT_THROW(
        static_cast<void>(calibrate_ubx_time_alignment(ubx_in, nav_in, "ubx.log", "")),
        std::invalid_argument);
    TimeCalibrationOptions bad;
    bad.anchor_averaging = 0u;
    EXPECT_THROW(
        static_cast<void>(calibrate_ubx_time_alignment(ubx_in, nav_in, "ubx.log", "nav.rnx", bad)),
        std::invalid_argument);
}

/**
 * @brief Verify write_time_calibration_summary serializes valid schema-1 provenance JSON.
 */
TEST(TimeCalibration, WritesSummaryJson) {
    const auto dir = std::filesystem::temp_directory_path() / "navref_time_cal_summary_test";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    const auto ubx_path = dir / "empty.ubx";
    const auto nav_path = dir / "empty.rnx";
    {
        std::ofstream f(ubx_path, std::ios::binary);
    }
    {
        std::ofstream f(nav_path);
        f << minimal_rinex_header();
    }
    const auto ubx_id = identify_input("sensor_log", "UBX", ubx_path);
    const auto nav_id = identify_input("broadcast_ephemeris", "RINEX_NAV", nav_path);

    std::ifstream ubx_in(ubx_path, std::ios::binary);
    std::ifstream nav_in(nav_path);
    TimeCalibrationOptions opts;
    opts.anchor_mode = TimeAnchorMode::CalibTagDeembedded;
    const auto result = calibrate_ubx_time_alignment(
        ubx_in, nav_in, ubx_path.string(), nav_path.string(), opts);

    const auto summary_path = dir / "time_calibration_summary.json";
    write_time_calibration_summary(summary_path, ubx_id, nav_id, opts, result);

    std::ifstream jf(summary_path);
    nlohmann::json parsed;
    jf >> parsed;
    EXPECT_EQ(parsed.at("schema_version").get<int>(), 1);
    EXPECT_EQ(parsed.at("calibration_status").get<std::string>(), "InsufficientData");
    EXPECT_EQ(parsed.at("sync_status").get<std::string>(), "Unresolved");
    EXPECT_EQ(parsed.at("options").at("anchor_mode").get<std::string>(), "calib_tag_deembedded");
    EXPECT_EQ(parsed.at("inputs").at("ubx").at("sha256").get<std::string>(), ubx_id.sha256);
    EXPECT_EQ(parsed.at("inputs").at("rinex_nav").at("sha256").get<std::string>(), nav_id.sha256);
    EXPECT_TRUE(parsed.at("physical_offset_handoff").is_null());

    std::filesystem::remove_all(dir);
}

}
}
