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

    auto narrow_grid = opts;
    narrow_grid.min_offset_s = 0.0;
    narrow_grid.max_offset_s = 0.005;
    EXPECT_FALSE(valid_time_calibration_options(narrow_grid));

    auto bad_boot = opts;
    bad_boot.bootstrap_samples = 1u;
    EXPECT_FALSE(valid_time_calibration_options(bad_boot));

    auto ok_boot_zero = opts;
    ok_boot_zero.bootstrap_samples = 0u;
    EXPECT_TRUE(valid_time_calibration_options(ok_boot_zero));

    auto bad_thermal = opts;
    bad_thermal.nominal_rate_ticks_per_s = 42730.0;
    bad_thermal.thermal_feedforward = ThermalFeedforwardModel{25.0, 1000.0, -1.0};
    EXPECT_FALSE(valid_time_calibration_options(bad_thermal));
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

/**
 * @brief Encode one complete 6-axis UBX-ESF-RAW frame with a given 32-bit sensor_time_tag.
 * @param stag 32-bit native sensor time tag.
 * @return Checksum-valid binary UBX-ESF-RAW frame.
 */
std::string make_esf_raw_frame(std::uint32_t stag) {
    /* 4-byte reserved header + 6 records (GX, GY, GZ, AX, AY, AZ) x 8 bytes = 52 bytes payload. */
    std::string payload(52u, '\0');
    const std::uint8_t types[6] = {14u, 13u, 5u, 16u, 17u, 18u};
    for (std::size_t k = 0; k < 6u; ++k) {
        const std::size_t off = 4u + 8u * k;
        const std::uint32_t word = (static_cast<std::uint32_t>(types[k]) << 24u);
        payload[off + 0u] = static_cast<char>(word & 0xFFu);
        payload[off + 1u] = static_cast<char>((word >> 8u) & 0xFFu);
        payload[off + 2u] = static_cast<char>((word >> 16u) & 0xFFu);
        payload[off + 3u] = static_cast<char>((word >> 24u) & 0xFFu);
        payload[off + 4u] = static_cast<char>(stag & 0xFFu);
        payload[off + 5u] = static_cast<char>((stag >> 8u) & 0xFFu);
        payload[off + 6u] = static_cast<char>((stag >> 16u) & 0xFFu);
        payload[off + 7u] = static_cast<char>((stag >> 24u) & 0xFFu);
    }
    std::string frame;
    frame.push_back(static_cast<char>(0xB5u));
    frame.push_back(static_cast<char>(0x62u));
    frame.push_back(static_cast<char>(0x10u));
    frame.push_back(static_cast<char>(0x03u));
    frame.push_back(static_cast<char>(payload.size() & 0xFFu));
    frame.push_back(static_cast<char>((payload.size() >> 8u) & 0xFFu));
    frame.append(payload);
    std::uint8_t ck_a = 0u;
    std::uint8_t ck_b = 0u;
    for (std::size_t i = 2u; i < frame.size(); ++i) {
        ck_a = static_cast<std::uint8_t>(ck_a + static_cast<std::uint8_t>(frame[i]));
        ck_b = static_cast<std::uint8_t>(ck_b + ck_a);
    }
    frame.push_back(static_cast<char>(ck_a));
    frame.push_back(static_cast<char>(ck_b));
    return frame;
}

/**
 * @brief Verify ESF-RAW unwrapping accepts genuine 32-bit wrap while rejecting backsteps and reboot jumps.
 */
TEST(TimeCalibration, EsfRawUnwrapRejectsBackstepAndRebootRollover) {
    std::string stream;
    stream += make_esf_raw_frame(0xFFFFFF00u); /* Accepted (#1). */
    stream += make_esf_raw_frame(0xFFFFFE00u); /* Backward out-of-order: rejected. */
    stream += make_esf_raw_frame(0x00000080u); /* Genuine 32-bit wrap (+384 ticks): accepted (#2). */
    stream += make_esf_raw_frame(0x00000200u); /* Normal forward (+384 ticks): accepted (#3). */
    stream += make_esf_raw_frame(0x90000000u); /* Large jump (> 2^31): rejected. */
    stream += make_esf_raw_frame(0x00000380u); /* Normal forward from #3 (+384 ticks): accepted (#4). */

    std::istringstream ubx_in(stream);
    std::istringstream nav_in(minimal_rinex_header());
    const auto result = calibrate_ubx_time_alignment(ubx_in, nav_in, "synth.ubx", "empty.rnx");
    EXPECT_EQ(result.imu_samples, 4u);
    EXPECT_EQ(result.calibration.status, fusion::TimeOffsetCalibrationStatus::InsufficientData);
}

}
}
