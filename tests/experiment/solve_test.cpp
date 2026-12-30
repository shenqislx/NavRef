#include "navref/experiment/config.hpp"
#include "navref/experiment/manifest.hpp"
#include "navref/experiment/solve.hpp"

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace navref::experiment {
namespace {

namespace fs = std::filesystem;

/**
 * @brief Write a small synthetic input or configuration.
 * @param path Destination path.
 * @param contents Text to write.
 */
void write_fixture(const fs::path& path, const std::string& contents) {
    std::ofstream stream(path, std::ios::binary);
    stream << contents;
    stream.close();
    if (!stream) {
        throw std::runtime_error("Fixture write failed");
    }
}

/**
 * @brief Build a minimal valid RINEX 3.05 empty mixed navigation header.
 * @return Minimal RINEX 3.05 header string.
 */
std::string minimal_rinex_header() {
    std::string first(60, ' ');
    first.replace(0, 9, "     3.05");
    first[20] = 'N';
    first[40] = 'M';
    return first + "RINEX VERSION / TYPE\n" + std::string(60, ' ') + "END OF HEADER\n";
}

class SolveTest : public ::testing::Test {
protected:
    fs::path directory;

    /** @brief Reserve a unique temporary directory and create synthetic inputs. */
    void SetUp() override {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; ++attempt) {
            const auto candidate =
                fs::temp_directory_path() /
                ("navref-solve-" + std::to_string(stamp) + "-" + std::to_string(attempt));
            if (fs::create_directory(candidate)) {
                directory = candidate;
                break;
            }
        }
        ASSERT_FALSE(directory.empty());
        write_fixture(directory / "rover.ubx", "abc");
        write_fixture(directory / "nav.rnx", minimal_rinex_header());
        write_fixture(directory / "config.yaml", valid_yaml());
    }

    /** @brief Remove only the temporary directory reserved by this test. */
    void TearDown() override {
        if (!directory.empty()) {
            std::error_code ignored;
            fs::remove_all(directory, ignored);
        }
    }

    /**
     * @brief Provide a minimal valid Schema v2 solve configuration.
     * @return YAML text with paths relative to the configuration file.
     */
    std::string valid_yaml() const {
        return "schema_version: 2\n"
               "input:\n  rover: rover.ubx\n  navigation: nav.rnx\n"
               "fusion:\n  mode: gnss_only\n"
               "clock_calibration:\n  mode: run\n"
               "output:\n  directory: result\n";
    }
};

/** @brief Verify Schema v2 defaults, path resolution and fusion-mode parsing. */
TEST_F(SolveTest, SchemaV2DefaultsAndOverrides) {
    const auto config = load_solve_config(directory / "config.yaml");
    EXPECT_EQ(config.experiment.schema_version, 2);
    EXPECT_EQ(config.experiment.rover, directory / "rover.ubx");
    EXPECT_EQ(config.fusion_mode, FusionSolveMode::GnssOnly);
    EXPECT_EQ(config.clock_mode, ClockCalibrationMode::Run);
    EXPECT_TRUE(config.enable_raim);
    EXPECT_TRUE(config.enable_tdcp);
    EXPECT_TRUE(config.enable_zupt);
    EXPECT_TRUE(config.enable_zaru);
    EXPECT_EQ(config.ionosphere, SolveIonosphereModel::None);
    ConfigOverrides overrides;
    overrides.output_directory = directory / "other";
    const auto changed = load_solve_config(directory / "config.yaml", overrides);
    EXPECT_EQ(changed.experiment.output_directory, directory / "other");
}

/** @brief Reject Schema v1 files, unknown keys, precise mode and incomplete GIM/load setups. */
TEST_F(SolveTest, SchemaV2RejectsInvalidSelections) {
    const auto path = directory / "config.yaml";
    write_fixture(path, "schema_version: 1\ninput:\n  rover: rover.ubx\n  navigation: nav.rnx\n"
                        "output:\n  directory: result\n");
    EXPECT_THROW(static_cast<void>(load_solve_config(path)), std::exception);

    write_fixture(path, valid_yaml() + "unexpected: 1\n");
    EXPECT_THROW(static_cast<void>(load_solve_config(path)), std::exception);

    write_fixture(path, valid_yaml() + "gnss:\n  product_mode: precise\n");
    EXPECT_THROW(static_cast<void>(load_solve_config(path)), std::exception);

    write_fixture(path, valid_yaml() + "gnss:\n  ionosphere: gim\n");
    EXPECT_THROW(static_cast<void>(load_solve_config(path)), std::exception);

    write_fixture(path, "schema_version: 2\ninput:\n  rover: rover.ubx\n  navigation: nav.rnx\n"
                        "clock_calibration:\n  mode: load\n"
                        "output:\n  directory: result\n");
    EXPECT_THROW(static_cast<void>(load_solve_config(path)), std::exception);
}

/** @brief Verify Schema v2 fingerprints ignore output path and change with fusion inputs. */
TEST_F(SolveTest, SchemaV2FingerprintUsesHashedInputs) {
    auto config = load_config(directory / "config.yaml");
    const auto inputs = inspect_inputs(config);
    ASSERT_EQ(inputs.size(), 2u);
    EXPECT_EQ(config.fusion_mode, FusionSolveMode::GnssOnly);
    const auto first = experiment_fingerprint(config, inputs);
    config.output_directory = directory / "new-output";
    EXPECT_EQ(experiment_fingerprint(config, inputs), first);
    config.fusion_mode = FusionSolveMode::LooselyCoupledRts;
    EXPECT_NE(experiment_fingerprint(config, inputs), first);
    config.fusion_mode = FusionSolveMode::GnssOnly;
    config.enable_tdcp = false;
    EXPECT_NE(experiment_fingerprint(config, inputs), first);
    config.enable_tdcp = true;
    write_fixture(config.rover, "abd");
    EXPECT_NE(experiment_fingerprint(config, inspect_inputs(config)), first);
}

/** @brief Verify prepare writes a reloadable Schema v2 effective configuration. */
TEST_F(SolveTest, PrepareSchemaV2KeepsSolveKeys) {
    const auto config = load_config(directory / "config.yaml");
    prepare_experiment(config);
    const auto effective = load_config(config.output_directory / "config.yaml");
    EXPECT_EQ(effective.schema_version, 2);
    EXPECT_EQ(effective.fusion_mode, FusionSolveMode::GnssOnly);
    EXPECT_EQ(effective.clock_mode, ClockCalibrationMode::Run);
    EXPECT_DOUBLE_EQ(effective.elevation_mask_deg, 10.0);
    EXPECT_TRUE(effective.enable_tdcp);
    EXPECT_TRUE(effective.enable_zupt);
    EXPECT_TRUE(effective.enable_zaru);
}

/** @brief Parse independent TDCP, ZUPT and ZARU ablation flags. */
TEST_F(SolveTest, SchemaV2ParsesFusionAblationFlags) {
    write_fixture(directory / "config.yaml",
                  "schema_version: 2\n"
                  "input:\n  rover: rover.ubx\n  navigation: nav.rnx\n"
                  "fusion:\n  mode: loosely_coupled_eskf\n"
                  "  enable_tdcp: false\n  enable_zupt: false\n"
                  "  enable_zaru: false\n"
                  "clock_calibration:\n  mode: run\n"
                  "output:\n  directory: result\n");
    const auto config = load_solve_config(directory / "config.yaml");
    EXPECT_EQ(config.fusion_mode, FusionSolveMode::LooselyCoupledEskf);
    EXPECT_FALSE(config.enable_tdcp);
    EXPECT_FALSE(config.enable_zupt);
    EXPECT_FALSE(config.enable_zaru);
    EXPECT_TRUE(config.enable_nhc);
}

/** @brief Empty synthetic logs fail solve without writing a successful trajectory. */
TEST_F(SolveTest, EmptyLogFailsWithoutSuccessMarker) {
    const auto config = load_solve_config(directory / "config.yaml");
    const auto result = solve_experiment(config);
    EXPECT_EQ(result.status, SolveStatus::InsufficientData);
    EXPECT_TRUE(fs::is_regular_file(config.experiment.output_directory / "manifest.json"));
    std::ifstream stream(config.experiment.output_directory / "manifest.json");
    const auto manifest = nlohmann::json::parse(stream);
    EXPECT_EQ(manifest.at("status"), "failed");
    EXPECT_FALSE(fs::exists(config.experiment.output_directory / "trajectory.csv"));
    EXPECT_THROW(solve_experiment(config), std::exception);
}

/** @brief Schema v1 remains accepted by load_config and rejected by solve. */
TEST_F(SolveTest, SchemaV1StillLoadsForPrepare) {
    write_fixture(directory / "v1.yaml",
                  "schema_version: 1\ninput:\n  rover: rover.ubx\n  navigation: nav.rnx\n"
                  "output:\n  directory: prepared\n");
    const auto config = load_config(directory / "v1.yaml");
    EXPECT_EQ(config.schema_version, 1);
    EXPECT_NO_THROW(validate_inputs(config));
}

}
}
