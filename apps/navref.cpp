#include "navref/core/version.hpp"
#include "navref/experiment/config.hpp"
#include "navref/experiment/manifest.hpp"
#include "navref/experiment/sensor_audit.hpp"
#include <fstream>
#include <stdexcept>

#include <CLI/CLI.hpp>
#include <fmt/format.h>

#include <exception>
#include <filesystem>
#include <string>

/**
 * @brief Run the infrastructure CLI without claiming navigation estimation.
 * @param argc Number of command-line arguments.
 * @param argv Command-line argument vector.
 * @return Zero on success, nonzero on argument, input or execution failure.
 */
int main(int argc, char** argv) {
    using namespace navref::experiment;
    CLI::App app{"Offline GNSS/INS reference navigation (infrastructure only)"};
    app.set_version_flag("--version", [] { return fmt::format("NavRef {}", navref::version()); });
    app.require_subcommand(0, 1);

    std::string validate_path;
    auto* validate = app.add_subcommand("validate", "Validate configuration and input availability");
    validate->add_option("--config", validate_path)->required();

    std::string inspect_path;
    auto* inspect = app.add_subcommand("inspect", "Identify input files without decoding");
    inspect->add_option("--config", inspect_path)->required();

    std::string prepare_path;
    std::string output_override;
    std::string log_override;
    auto* prepare = app.add_subcommand("prepare", "Prepare experiment metadata without solving");
    prepare->add_option("--config", prepare_path)->required();
    auto* output_option = prepare->add_option("--output-dir", output_override);
    auto* log_option = prepare->add_option("--log-level", log_override);

    std::string audit_input,audit_dir,audit_receiver="f9k";
    auto* audit=app.add_subcommand("sensor-audit","Export native GNSS/IMU timing diagnostics");
    audit->add_option("--input",audit_input)->required();
    audit->add_option("--output-dir",audit_dir)->required();
    audit->add_option("--receiver-id",audit_receiver);

    CLI11_PARSE(app, argc, argv);
    try {
        if (*validate) {
            const auto config = load_config(validate_path);
            validate_inputs(config);
            fmt::print("Configuration and input availability validated; format not decoded.\n");
        } else if (*inspect) {
            const auto config = load_config(inspect_path);
            for (const auto& input : inspect_inputs(config)) {
                fmt::print("{} {} bytes sha256={}\n", input.role, input.size_bytes, input.sha256);
            }
        } else if (*prepare) {
            ConfigOverrides overrides;
            if (output_option->count()) {
                overrides.output_directory = std::filesystem::path(output_override);
            }
            if (log_option->count()) {
                overrides.log_level = parse_log_level(log_override);
            }
            const auto config = load_config(prepare_path, overrides);
            prepare_experiment(config);
            fmt::print("Prepared {} (no navigation solver executed)\n", config.output_directory.string());
        } else if (*audit) {
            std::ifstream input(audit_input,std::ios::binary);
            if(!input) throw std::runtime_error("Cannot open UBX input");
            const std::filesystem::path dir(audit_dir);
            if(std::filesystem::exists(dir) && !std::filesystem::is_empty(dir))
                throw std::runtime_error("Audit output directory must be new or empty");
            std::filesystem::create_directories(dir);
            std::ofstream sensors(dir/"sensor_samples.csv"),gnss(dir/"gnss_time.csv"),
                frames(dir/"sensor_frames.csv"),summary(dir/"timing_summary.csv"),diagnostics(dir/"diagnostics.csv");
            if(!sensors || !gnss || !frames || !summary || !diagnostics)
                throw std::runtime_error("Cannot create audit outputs");
            const auto result=audit_sensor_timing(input,audit_receiver,audit_input,sensors,gnss,frames,summary,diagnostics);
            sensors.close();gnss.close();frames.close();summary.close();diagnostics.close();
            if(!sensors || !gnss || !frames || !summary || !diagnostics)
                throw std::runtime_error("Cannot flush audit outputs");
            fmt::print("RAWX={} ESF-RAW={} ESF-MEAS={} TIMEGPS={} decode failures={} checksum failures={} truncated candidates={}\n",
                result.rawx_frames,result.raw_frames,result.meas_frames,result.timegps_frames,
                result.decode_failures,result.reader.checksum_failures,result.reader.truncated_candidates);
            fmt::print("Native timing audit written to {}. Absolute sensor-to-GPST mapping unresolved.\n",dir.string());
        } else {
            fmt::print("{}", app.help());
        }
        return 0;
    } catch (const std::exception& error) {
        fmt::print(stderr, "NavRef: {}\n", error.what());
        return 1;
    }
}
