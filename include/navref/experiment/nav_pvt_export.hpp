#pragma once

#include <cstdint>
#include <filesystem>

namespace navref::experiment {

/**
 * @brief Result of converting a solve trajectory into a NAV-PVT UBX file.
 */
struct NavPvtExportResult {
    std::uint64_t epochs_written{0};
    std::uint64_t epochs_skipped{0};
};

/**
 * @brief Convert a Schema v2 trajectory into checksum-valid UBX-NAV-PVT frames.
 * @param trajectory_csv Solve `trajectory.csv` path.
 * @param output_ubx Destination UBX path. The file must not already exist.
 * @param quality_csv Optional `quality.csv` used for `numSV`. Empty skips that file.
 * @param gps_minus_utc_s Constant GPST minus UTC offset in seconds.
 * @return Written and skipped epoch counts.
 * @throws std::runtime_error If an input is missing, malformed, or the output exists.
 * @note The UBX file is an interchange encoding of a NavRef trajectory. It is not a
 * receiver solution and not independently certified ground truth. Carrier solution
 * is left unset. Mean-sea-level height repeats the ellipsoidal height because no
 * geoid model is applied. Speed accuracy is written as 99.999 m/s because the
 * trajectory file has no velocity covariance. A failed export removes the
 * temporary output.
 */
[[nodiscard]] NavPvtExportResult export_trajectory_nav_pvt(
    const std::filesystem::path& trajectory_csv, const std::filesystem::path& output_ubx,
    const std::filesystem::path& quality_csv = {}, int gps_minus_utc_s = 18);

}
