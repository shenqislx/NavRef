#include "navref/experiment/nav_pvt_export.hpp"

#include "navref/core/gnss_time.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/io/ubx_reader.hpp"
#include "navref/math/atlas.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace navref::experiment {
namespace {

namespace fs = std::filesystem;

/**
 * @brief Write a text fixture.
 * @param path Destination path.
 * @param contents File contents.
 */
void write_fixture(const fs::path& path, const std::string& contents) {
    std::ofstream stream(path);
    stream << contents;
    stream.close();
    if (!stream) {
        throw std::runtime_error("Fixture write failed");
    }
}

}  /* namespace */

/**
 * @brief Convert one Shanghai ECEF epoch into a readable NAV-PVT frame.
 */
TEST(NavPvtExport, WritesDecodableShanghaiEpoch) {
    const fs::path directory = fs::temp_directory_path() / "navref-nav-pvt-export-test";
    fs::remove_all(directory);
    fs::create_directories(directory);
    const atlas::GeodeticPosition llh{31.16 * 0.017453292519943295769,
                                      121.55 * 0.017453292519943295769, 20.0};
    const Eigen::Vector3d position = atlas::geodetic_to_ecef(llh);
    const Eigen::Vector3d velocity_ned(3.0, 4.0, -0.2);
    const Eigen::Vector3d velocity_ecef =
        atlas::rotation_ecef_to_ned(llh).transpose() * velocity_ned;
    const auto time = GnssTime::from_week_tow(2451, 285621003000000LL);
    write_fixture(directory / "trajectory.csv",
                  "gpst_ns,stream,valid,reference_point,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps,"
                  "qw,qx,qy,qz,attitude_valid,sigma_x_m,sigma_y_m,sigma_z_m,solution_type\n" +
                      std::to_string(time.gpst_ns()) + ",rts,1,antenna," +
                      std::to_string(position.x()) + "," + std::to_string(position.y()) + "," +
                      std::to_string(position.z()) + "," + std::to_string(velocity_ecef.x()) + "," +
                      std::to_string(velocity_ecef.y()) + "," + std::to_string(velocity_ecef.z()) +
                      ",1,0,0,0,1,0.30,0.40,0.50,loosely_coupled_rts\n" +
                      std::to_string(time.gpst_ns() + 1000000000LL) +
                      ",rts,0,antenna,,,,,,,,,,,,,,,invalid\n");
    write_fixture(directory / "quality.csv",
                  "gpst_ns,stream,used_satellites,spp_status,doppler_ok,tdcp_ok,zupt,nhc,"
                  "nis_position,outage_s,sync_status\n" +
                      std::to_string(time.gpst_ns()) +
                      ",rts,34,0,1,1,0,0,0.03,0,PhysicalOffsetCalibrated\n");

    const auto result = export_trajectory_nav_pvt(directory / "trajectory.csv",
                                                  directory / "navref_rts.ubx",
                                                  directory / "quality.csv");
    EXPECT_EQ(result.epochs_written, 1u);
    EXPECT_EQ(result.epochs_skipped, 1u);

    std::ifstream input(directory / "navref_rts.ubx", std::ios::binary);
    io::UbxReader reader(input);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    const auto pvt = io::decode_nav_pvt(*frame, "navref", "export");
    EXPECT_EQ(pvt.itow_ms, 285621003u);
    EXPECT_EQ(pvt.utc.year, 2026);
    EXPECT_EQ(pvt.utc.month, 12);
    EXPECT_EQ(pvt.utc.day, 30);
    EXPECT_EQ(pvt.utc.hour, 7);
    EXPECT_EQ(pvt.utc.minute, 20);
    EXPECT_EQ(pvt.utc.second, 3);
    EXPECT_EQ(pvt.utc.nano, 3000000);
    EXPECT_TRUE(pvt.utc.usable_calendar());
    EXPECT_EQ(pvt.native_fix_type, 4);
    EXPECT_TRUE(pvt.fix_ok);
    EXPECT_EQ(pvt.carrier_solution, io::NavPvtCarrierSolution::None);
    EXPECT_EQ(pvt.num_sv, 34);
    EXPECT_NEAR(pvt.latitude_deg, 31.16, 1e-7);
    EXPECT_NEAR(pvt.longitude_deg, 121.55, 1e-7);
    EXPECT_NEAR(pvt.ellipsoidal_height_m, 20.0, 1e-3);
    EXPECT_NEAR(pvt.velocity_ned_mps.x(), 3.0, 1e-3);
    EXPECT_NEAR(pvt.velocity_ned_mps.y(), 4.0, 1e-3);
    EXPECT_NEAR(pvt.ground_speed_mps, 5.0, 1e-3);
    EXPECT_NEAR(pvt.speed_accuracy_mps, 99.999, 1e-6);
    EXPECT_TRUE(pvt.usable_3d_position());
    EXPECT_FALSE(reader.next());
    EXPECT_THROW(static_cast<void>(export_trajectory_nav_pvt(
                     directory / "trajectory.csv", directory / "navref_rts.ubx",
                     directory / "quality.csv")),
                 std::runtime_error);
    write_fixture(directory / "broken.csv",
                  "gpst_ns,stream,valid,reference_point,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps,"
                  "qw,qx,qy,qz,attitude_valid,sigma_x_m,sigma_y_m,sigma_z_m,solution_type\n" +
                      std::to_string(time.gpst_ns()) + ",rts,1,antenna," +
                      std::to_string(position.x()) + "," + std::to_string(position.y()) + "," +
                      std::to_string(position.z()) + "," + std::to_string(velocity_ecef.x()) + "," +
                      std::to_string(velocity_ecef.y()) + "," + std::to_string(velocity_ecef.z()) +
                      ",1,0,0,0,1,0.30,0.40,0.50,loosely_coupled_rts\n"
                      "not-a-valid-row\n");
    EXPECT_THROW(static_cast<void>(export_trajectory_nav_pvt(directory / "broken.csv",
                                                            directory / "broken.ubx")),
                 std::runtime_error);
    EXPECT_FALSE(fs::exists(directory / "broken.ubx"));
    EXPECT_FALSE(fs::exists(directory / "broken.ubx.tmp"));
    fs::remove_all(directory);
}

}  /* namespace navref::experiment */
