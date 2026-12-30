#include "navref/experiment/config.hpp"

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <fstream>
#include <initializer_list>
#include <set>
#include <stdexcept>

namespace navref::experiment {
namespace {

/**
 * @brief Reject invalid mapping shapes, unknown keys and duplicate keys.
 * @param node YAML mapping to check.
 * @param allowed Accepted keys at this level.
 * @param context Configuration section name for error messages.
 * @throws std::runtime_error If the mapping is invalid.
 */
void check_keys(const YAML::Node& node, std::initializer_list<std::string_view> allowed,
                std::string_view context) {
    if (!node.IsMap()) {
        throw std::runtime_error(std::string(context) + " must be a mapping");
    }
    std::set<std::string> seen;
    for (const auto& entry : node) {
        if (!entry.first.IsScalar()) {
            throw std::runtime_error(std::string(context) + " has a non-scalar key");
        }
        const auto key = entry.first.as<std::string>();
        if (!seen.insert(key).second) {
            throw std::runtime_error(std::string(context) + ": duplicate key " + key);
        }
        bool known = false;
        for (const auto candidate : allowed) {
            known |= key == candidate;
        }
        if (!known) {
            throw std::runtime_error(std::string(context) + ": unknown key " + key);
        }
    }
}

/**
 * @brief Read a mandatory nonempty scalar string.
 * @param node YAML value.
 * @param name Field name for diagnostics.
 * @return Scalar text.
 * @throws std::runtime_error If the value is absent or not a nonempty scalar.
 */
std::string required_string(const YAML::Node& node, std::string_view name) {
    if (!node.IsScalar() || node.Scalar().empty()) {
        throw std::runtime_error(std::string(name) + " must be a nonempty scalar");
    }
    const auto value = node.Scalar();
    if (value.find('\0') != std::string::npos) {
        throw std::runtime_error(std::string(name) + " contains a null character");
    }
    return value;
}

/**
 * @brief Resolve a path relative to a specified base directory.
 * @param value Path from configuration or CLI.
 * @param base Directory used for relative paths.
 * @return Absolute lexically normalized path.
 * @throws std::runtime_error If the path is empty.
 */
std::filesystem::path resolve_path(const std::filesystem::path& value,
                                   const std::filesystem::path& base) {
    if (value.empty()) {
        throw std::runtime_error("Empty configuration path");
    }
    return std::filesystem::absolute(base / value).lexically_normal();
}

/**
 * @brief Read a finite floating-point scalar.
 * @param node YAML value.
 * @param name Field name for diagnostics.
 * @return Parsed finite value.
 * @throws std::runtime_error If the value is missing, non-numeric or non-finite.
 */
double required_finite(const YAML::Node& node, std::string_view name) {
    if (!node || !node.IsScalar()) {
        throw std::runtime_error(std::string(name) + " must be a finite scalar");
    }
    const double value = node.as<double>();
    if (!std::isfinite(value)) {
        throw std::runtime_error(std::string(name) + " must be finite");
    }
    return value;
}

/**
 * @brief Read an optional boolean scalar, keeping the supplied default when absent.
 * @param node YAML value or empty node.
 * @param name Field name for diagnostics.
 * @param fallback Default when the key is absent.
 * @return Parsed boolean.
 * @throws std::runtime_error If the present value is not a boolean scalar.
 */
bool optional_bool(const YAML::Node& node, std::string_view name, bool fallback) {
    if (!node || node.IsNull()) {
        return fallback;
    }
    if (!node.IsScalar()) {
        throw std::runtime_error(std::string(name) + " must be a boolean");
    }
    const auto text = node.Scalar();
    if (text == "true" || text == "True") {
        return true;
    }
    if (text == "false" || text == "False") {
        return false;
    }
    throw std::runtime_error(std::string(name) + " must be true or false");
}

/**
 * @brief Check the only supported estimator/observation selection in schema v1.
 * @param root Root YAML mapping.
 * @throws std::runtime_error If the requested selection is unsupported.
 */
void check_selection(const YAML::Node& root) {
    const auto estimator = root["estimator"];
    if (estimator) {
        check_keys(estimator, {"mode", "backend"}, "estimator");
        if ((estimator["mode"] && required_string(estimator["mode"], "estimator.mode") != "spp") ||
            (estimator["backend"] && required_string(estimator["backend"], "estimator.backend") != "wls")) {
            throw std::runtime_error("Only the planned spp/wls configuration is accepted");
        }
    }
    const auto gnss = root["gnss"];
    if (gnss) {
        check_keys(gnss, {"systems", "signals", "observations", "elevation_mask_deg"}, "gnss");
        if (gnss["systems"] && (!gnss["systems"].IsSequence() || gnss["systems"].size() != 1 ||
            required_string(gnss["systems"][0], "gnss.systems") != "GPS")) {
            throw std::runtime_error("Schema v1 accepts only systems: [GPS]");
        }
        if (gnss["signals"] && (!gnss["signals"].IsSequence() || gnss["signals"].size() != 1 ||
            required_string(gnss["signals"][0], "gnss.signals") != "GPS_L1_CA")) {
            throw std::runtime_error("Schema v1 accepts only signals: [GPS_L1_CA]");
        }
        const auto observations = gnss["observations"];
        if (observations && (!observations.IsSequence() || observations.size() != 2 ||
            required_string(observations[0], "gnss.observations") != "pseudorange" ||
            required_string(observations[1], "gnss.observations") != "doppler")) {
            throw std::runtime_error("Schema v1 accepts observations: [pseudorange, doppler]");
        }
    }
}

/**
 * @brief Load a YAML document and require exactly one mapping.
 * @param path Configuration file path.
 * @return Root mapping node.
 * @throws std::runtime_error If the file cannot be parsed as one document.
 */
YAML::Node load_root(const std::filesystem::path& path) {
    const auto absolute = std::filesystem::absolute(path);
    const auto documents = YAML::LoadAllFromFile(absolute.string());
    if (documents.size() != 1) {
        throw std::runtime_error("Exactly one YAML document is required");
    }
    return documents.front();
}

/**
 * @brief Apply CLI output-directory and log-level overrides.
 * @param config Configuration to update.
 * @param overrides Optional CLI overrides.
 */
void apply_overrides(ExperimentConfig& config, const ConfigOverrides& overrides) {
    if (overrides.output_directory) {
        config.output_directory =
            resolve_path(*overrides.output_directory, std::filesystem::current_path());
    }
    if (overrides.log_level) {
        config.log_level = *overrides.log_level;
    }
}

/**
 * @brief Parse a Schema v1 configuration.
 * @param root Root YAML mapping.
 * @param base Directory used for relative paths.
 * @return Typed Schema v1 configuration.
 */
ExperimentConfig parse_schema_v1(const YAML::Node& root, const std::filesystem::path& base) {
    check_keys(root, {"schema_version", "input", "gnss", "estimator", "output"}, "root");
    check_keys(root["input"], {"rover", "navigation"}, "input");
    check_keys(root["output"], {"directory", "reference_point", "log_level"}, "output");
    check_selection(root);

    ExperimentConfig config;
    config.schema_version = 1;
    config.rover = resolve_path(required_string(root["input"]["rover"], "input.rover"), base);
    config.navigation =
        resolve_path(required_string(root["input"]["navigation"], "input.navigation"), base);
    config.output_directory =
        resolve_path(required_string(root["output"]["directory"], "output.directory"), base);
    if (root["gnss"] && root["gnss"]["elevation_mask_deg"]) {
        config.elevation_mask_deg = root["gnss"]["elevation_mask_deg"].as<double>();
    }
    if (!std::isfinite(config.elevation_mask_deg) || config.elevation_mask_deg < 0.0 ||
        config.elevation_mask_deg >= 90.0) {
        throw std::runtime_error("gnss.elevation_mask_deg must be in [0, 90)");
    }
    if (root["output"]["reference_point"] &&
        required_string(root["output"]["reference_point"], "output.reference_point") != "antenna") {
        throw std::runtime_error("Schema v1 accepts only antenna reference point");
    }
    if (root["output"]["log_level"]) {
        config.log_level =
            parse_log_level(required_string(root["output"]["log_level"], "output.log_level"));
    }
    return config;
}

/**
 * @brief Parse Schema v2 GNSS, clock, INS, fusion, output and evaluation sections.
 * @param root Root YAML mapping.
 * @param base Directory used for relative paths.
 * @return Typed Schema v2 solve configuration.
 */
SolveConfig parse_schema_v2(const YAML::Node& root, const std::filesystem::path& base) {
    check_keys(root,
               {"schema_version", "input", "gnss", "clock_calibration", "ins", "fusion", "output",
                "evaluation"},
               "root");
    check_keys(root["input"], {"rover", "navigation", "ionex", "clock_calibration"}, "input");
    check_keys(root["output"], {"directory", "reference_point", "log_level"}, "output");

    SolveConfig config;
    config.experiment.schema_version = 2;
    config.experiment.rover =
        resolve_path(required_string(root["input"]["rover"], "input.rover"), base);
    config.experiment.navigation =
        resolve_path(required_string(root["input"]["navigation"], "input.navigation"), base);
    config.experiment.output_directory =
        resolve_path(required_string(root["output"]["directory"], "output.directory"), base);
    if (root["input"]["ionex"]) {
        config.experiment.ionex =
            resolve_path(required_string(root["input"]["ionex"], "input.ionex"), base);
    }
    if (root["input"]["clock_calibration"]) {
        config.experiment.clock_calibration = resolve_path(
            required_string(root["input"]["clock_calibration"], "input.clock_calibration"), base);
    }
    if (root["output"]["reference_point"] &&
        required_string(root["output"]["reference_point"], "output.reference_point") != "antenna") {
        throw std::runtime_error("Schema v2 accepts only antenna reference point");
    }
    if (root["output"]["log_level"]) {
        config.experiment.log_level =
            parse_log_level(required_string(root["output"]["log_level"], "output.log_level"));
    }

    if (root["gnss"]) {
        check_keys(root["gnss"],
                   {"product_mode", "elevation_mask_deg", "ionosphere", "weather", "gps_minus_utc_s",
                    "enable_huber", "enable_raim", "max_pdop", "max_residual_rms_m",
                    "min_degrees_of_freedom", "reception_time", "receiver_id"},
                   "gnss");
        if (root["gnss"]["product_mode"]) {
            const auto mode = required_string(root["gnss"]["product_mode"], "gnss.product_mode");
            if (mode == "broadcast") {
                config.product_mode = SolveProductMode::Broadcast;
            } else if (mode == "precise") {
                throw std::runtime_error(
                    "Schema v2 precise product_mode is not implemented; use broadcast");
            } else {
                throw std::runtime_error("gnss.product_mode must be broadcast or precise");
            }
        }
        if (root["gnss"]["elevation_mask_deg"]) {
            config.experiment.elevation_mask_deg = root["gnss"]["elevation_mask_deg"].as<double>();
        }
        if (root["gnss"]["ionosphere"]) {
            const auto model = required_string(root["gnss"]["ionosphere"], "gnss.ionosphere");
            if (model == "none") {
                config.ionosphere = SolveIonosphereModel::None;
            } else if (model == "klobuchar") {
                config.ionosphere = SolveIonosphereModel::Klobuchar;
            } else if (model == "gim") {
                config.ionosphere = SolveIonosphereModel::Gim;
            } else {
                throw std::runtime_error("gnss.ionosphere must be none, klobuchar or gim");
            }
        }
        if (root["gnss"]["weather"]) {
            check_keys(root["gnss"]["weather"],
                       {"pressure_hpa", "temperature_k", "relative_humidity"}, "gnss.weather");
            if (root["gnss"]["weather"]["pressure_hpa"]) {
                config.weather.pressure_hpa = required_finite(
                    root["gnss"]["weather"]["pressure_hpa"], "gnss.weather.pressure_hpa");
            }
            if (root["gnss"]["weather"]["temperature_k"]) {
                config.weather.temperature_k = required_finite(
                    root["gnss"]["weather"]["temperature_k"], "gnss.weather.temperature_k");
            }
            if (root["gnss"]["weather"]["relative_humidity"]) {
                config.weather.relative_humidity = required_finite(
                    root["gnss"]["weather"]["relative_humidity"], "gnss.weather.relative_humidity");
            }
        }
        if (root["gnss"]["gps_minus_utc_s"]) {
            config.gps_minus_utc_s = root["gnss"]["gps_minus_utc_s"].as<int>();
        }
        config.enable_huber = optional_bool(root["gnss"]["enable_huber"], "gnss.enable_huber", true);
        config.enable_raim = optional_bool(root["gnss"]["enable_raim"], "gnss.enable_raim", true);
        if (root["gnss"]["max_pdop"]) {
            config.max_pdop = required_finite(root["gnss"]["max_pdop"], "gnss.max_pdop");
        }
        if (root["gnss"]["max_residual_rms_m"]) {
            config.max_residual_rms_m =
                required_finite(root["gnss"]["max_residual_rms_m"], "gnss.max_residual_rms_m");
        }
        if (root["gnss"]["min_degrees_of_freedom"]) {
            config.min_degrees_of_freedom = root["gnss"]["min_degrees_of_freedom"].as<int>();
        }
        if (root["gnss"]["reception_time"]) {
            const auto convention =
                required_string(root["gnss"]["reception_time"], "gnss.reception_time");
            if (convention == "physical_gpst") {
                config.physical_gpst = true;
            } else if (convention == "receiver_local_tag") {
                config.physical_gpst = false;
            } else {
                throw std::runtime_error(
                    "gnss.reception_time must be physical_gpst or receiver_local_tag");
            }
        }
        if (root["gnss"]["receiver_id"]) {
            config.receiver_id = required_string(root["gnss"]["receiver_id"], "gnss.receiver_id");
        }
    }

    if (!std::isfinite(config.experiment.elevation_mask_deg) ||
        config.experiment.elevation_mask_deg < 0.0 || config.experiment.elevation_mask_deg >= 90.0) {
        throw std::runtime_error("gnss.elevation_mask_deg must be in [0, 90)");
    }
    if (!(config.weather.pressure_hpa > 0.0) || !(config.weather.temperature_k > 0.0) ||
        config.weather.relative_humidity < 0.0 || config.weather.relative_humidity > 1.0) {
        throw std::runtime_error("gnss.weather values are outside admissible ranges");
    }
    if (config.gps_minus_utc_s && (*config.gps_minus_utc_s < 0 || *config.gps_minus_utc_s > 60)) {
        throw std::runtime_error("gnss.gps_minus_utc_s must be in [0, 60]");
    }
    if (!(config.max_pdop > 0.0) || !(config.max_residual_rms_m > 0.0) ||
        config.min_degrees_of_freedom < 0) {
        throw std::runtime_error("GNSS quality-gate thresholds are invalid");
    }
    if (config.ionosphere == SolveIonosphereModel::Gim && !config.experiment.ionex) {
        throw std::runtime_error("gnss.ionosphere=gim requires input.ionex");
    }

    if (root["clock_calibration"]) {
        check_keys(root["clock_calibration"], {"mode"}, "clock_calibration");
        if (root["clock_calibration"]["mode"]) {
            const auto mode =
                required_string(root["clock_calibration"]["mode"], "clock_calibration.mode");
            if (mode == "load") {
                config.clock_mode = ClockCalibrationMode::Load;
            } else if (mode == "run") {
                config.clock_mode = ClockCalibrationMode::Run;
            } else {
                throw std::runtime_error("clock_calibration.mode must be load or run");
            }
        }
    }
    if (config.clock_mode == ClockCalibrationMode::Load && !config.experiment.clock_calibration) {
        throw std::runtime_error("clock_calibration.mode=load requires input.clock_calibration");
    }

    if (root["ins"]) {
        check_keys(root["ins"],
                   {"accel_noise_mps2_per_sqrt_hz", "gyro_noise_radps_per_sqrt_hz",
                    "gyro_bias_rw_radps_per_sqrt_s", "accel_bias_rw_mps2_per_sqrt_s",
                    "estimate_lever_arm", "two_stage_alignment", "enable_nhc"},
                   "ins");
        if (root["ins"]["accel_noise_mps2_per_sqrt_hz"]) {
            config.ins_noise.accel_noise_mps2_per_sqrt_hz = required_finite(
                root["ins"]["accel_noise_mps2_per_sqrt_hz"], "ins.accel_noise_mps2_per_sqrt_hz");
        }
        if (root["ins"]["gyro_noise_radps_per_sqrt_hz"]) {
            config.ins_noise.gyro_noise_radps_per_sqrt_hz = required_finite(
                root["ins"]["gyro_noise_radps_per_sqrt_hz"], "ins.gyro_noise_radps_per_sqrt_hz");
        }
        if (root["ins"]["gyro_bias_rw_radps_per_sqrt_s"]) {
            config.ins_noise.gyro_bias_rw_radps_per_sqrt_s = required_finite(
                root["ins"]["gyro_bias_rw_radps_per_sqrt_s"], "ins.gyro_bias_rw_radps_per_sqrt_s");
        }
        if (root["ins"]["accel_bias_rw_mps2_per_sqrt_s"]) {
            config.ins_noise.accel_bias_rw_mps2_per_sqrt_s = required_finite(
                root["ins"]["accel_bias_rw_mps2_per_sqrt_s"], "ins.accel_bias_rw_mps2_per_sqrt_s");
        }
        config.estimate_lever_arm =
            optional_bool(root["ins"]["estimate_lever_arm"], "ins.estimate_lever_arm", true);
        config.two_stage_alignment =
            optional_bool(root["ins"]["two_stage_alignment"], "ins.two_stage_alignment", true);
        config.enable_nhc = optional_bool(root["ins"]["enable_nhc"], "ins.enable_nhc", true);
    }
    if (!(config.ins_noise.accel_noise_mps2_per_sqrt_hz > 0.0) ||
        !(config.ins_noise.gyro_noise_radps_per_sqrt_hz > 0.0) ||
        config.ins_noise.gyro_bias_rw_radps_per_sqrt_s < 0.0 ||
        config.ins_noise.accel_bias_rw_mps2_per_sqrt_s < 0.0) {
        throw std::runtime_error("ins noise parameters are invalid");
    }

    if (root["fusion"]) {
        check_keys(root["fusion"], {"mode", "enable_tdcp", "enable_zupt", "enable_zaru"}, "fusion");
        if (root["fusion"]["mode"]) {
            const auto mode = required_string(root["fusion"]["mode"], "fusion.mode");
            if (mode == "gnss_only") {
                config.fusion_mode = FusionSolveMode::GnssOnly;
            } else if (mode == "loosely_coupled_eskf") {
                config.fusion_mode = FusionSolveMode::LooselyCoupledEskf;
            } else if (mode == "loosely_coupled_rts") {
                config.fusion_mode = FusionSolveMode::LooselyCoupledRts;
            } else {
                throw std::runtime_error(
                    "fusion.mode must be gnss_only, loosely_coupled_eskf or loosely_coupled_rts");
            }
        }
        config.enable_tdcp = optional_bool(root["fusion"]["enable_tdcp"], "fusion.enable_tdcp", true);
        config.enable_zupt = optional_bool(root["fusion"]["enable_zupt"], "fusion.enable_zupt", true);
        config.enable_zaru = optional_bool(root["fusion"]["enable_zaru"], "fusion.enable_zaru", true);
    }

    if (root["evaluation"]) {
        check_keys(root["evaluation"], {"reference", "gnss_outage_windows"}, "evaluation");
        if (root["evaluation"]["reference"]) {
            const auto reference =
                required_string(root["evaluation"]["reference"], "evaluation.reference");
            if (reference == "none") {
                config.evaluation_reference = EvaluationReference::None;
            } else if (reference == "nav_pvt") {
                config.evaluation_reference = EvaluationReference::NavPvt;
            } else {
                throw std::runtime_error("evaluation.reference must be none or nav_pvt");
            }
        }
        if (root["evaluation"]["gnss_outage_windows"]) {
            const auto windows = root["evaluation"]["gnss_outage_windows"];
            if (!windows.IsSequence()) {
                throw std::runtime_error("evaluation.gnss_outage_windows must be a sequence");
            }
            for (std::size_t i = 0; i < windows.size(); ++i) {
                check_keys(windows[i], {"start_rel_s", "duration_s"},
                           "evaluation.gnss_outage_windows");
                GnssOutageWindow window;
                window.start_rel_s =
                    required_finite(windows[i]["start_rel_s"], "start_rel_s");
                window.duration_s = required_finite(windows[i]["duration_s"], "duration_s");
                if (window.start_rel_s < 0.0 || !(window.duration_s > 0.0)) {
                    throw std::runtime_error(
                        "GNSS outage windows require start_rel_s >= 0 and duration_s > 0");
                }
                config.gnss_outage_windows.push_back(window);
            }
        }
    }
    config.experiment.receiver_id = config.receiver_id;
    config.experiment.product_mode = config.product_mode;
    config.experiment.ionosphere = config.ionosphere;
    config.experiment.weather = config.weather;
    config.experiment.gps_minus_utc_s = config.gps_minus_utc_s;
    config.experiment.enable_huber = config.enable_huber;
    config.experiment.enable_raim = config.enable_raim;
    config.experiment.max_pdop = config.max_pdop;
    config.experiment.max_residual_rms_m = config.max_residual_rms_m;
    config.experiment.min_degrees_of_freedom = config.min_degrees_of_freedom;
    config.experiment.physical_gpst = config.physical_gpst;
    config.experiment.clock_mode = config.clock_mode;
    config.experiment.ins_noise = config.ins_noise;
    config.experiment.estimate_lever_arm = config.estimate_lever_arm;
    config.experiment.two_stage_alignment = config.two_stage_alignment;
    config.experiment.enable_nhc = config.enable_nhc;
    config.experiment.enable_tdcp = config.enable_tdcp;
    config.experiment.enable_zupt = config.enable_zupt;
    config.experiment.enable_zaru = config.enable_zaru;
    config.experiment.fusion_mode = config.fusion_mode;
    config.experiment.evaluation_reference = config.evaluation_reference;
    config.experiment.gnss_outage_windows = config.gnss_outage_windows;
    return config;
}

/**
 * @brief Verify that a configured path is a readable nonempty regular file.
 * @param path File to check.
 * @throws std::runtime_error If the file is absent, empty or unreadable.
 */
void require_readable_file(const std::filesystem::path& path) {
    if (!std::filesystem::is_regular_file(path) || std::filesystem::file_size(path) == 0 ||
        !std::ifstream(path, std::ios::binary)) {
        throw std::runtime_error("Input must be a readable nonempty regular file: " + path.string());
    }
}

}

/**
 * @brief Parse a supported log severity threshold.
 * @param name Lowercase severity name.
 * @return Log level.
 * @throws std::invalid_argument If the name is unsupported.
 */
LogLevel parse_log_level(std::string_view name) {
    if (name == "error") return LogLevel::Error;
    if (name == "warning") return LogLevel::Warning;
    if (name == "info") return LogLevel::Info;
    if (name == "debug") return LogLevel::Debug;
    if (name == "trace") return LogLevel::Trace;
    throw std::invalid_argument("Unknown log level: " + std::string(name));
}

/**
 * @brief Obtain the canonical lowercase log-level name.
 * @param level Severity value.
 * @return Static severity name.
 * @throws std::invalid_argument If the enum value is unsupported.
 */
std::string_view log_level_name(LogLevel level) {
    switch (level) {
        case LogLevel::Error: return "error";
        case LogLevel::Warning: return "warning";
        case LogLevel::Info: return "info";
        case LogLevel::Debug: return "debug";
        case LogLevel::Trace: return "trace";
    }
    throw std::invalid_argument("Invalid log level");
}

/**
 * @brief Return the canonical Schema v2 product-mode name.
 * @param mode Product mode.
 * @return Lowercase identifier.
 */
std::string_view product_mode_name(SolveProductMode mode) {
    switch (mode) {
        case SolveProductMode::Broadcast: return "broadcast";
        case SolveProductMode::Precise: return "precise";
    }
    throw std::invalid_argument("Invalid product mode");
}

/**
 * @brief Return the canonical Schema v2 ionosphere-model name.
 * @param model Ionosphere selection.
 * @return Lowercase identifier.
 */
std::string_view ionosphere_model_name(SolveIonosphereModel model) {
    switch (model) {
        case SolveIonosphereModel::None: return "none";
        case SolveIonosphereModel::Klobuchar: return "klobuchar";
        case SolveIonosphereModel::Gim: return "gim";
    }
    throw std::invalid_argument("Invalid ionosphere model");
}

/**
 * @brief Return the canonical clock-calibration mode name.
 * @param mode Load-or-run selection.
 * @return Lowercase identifier.
 */
std::string_view clock_calibration_mode_name(ClockCalibrationMode mode) {
    switch (mode) {
        case ClockCalibrationMode::Load: return "load";
        case ClockCalibrationMode::Run: return "run";
    }
    throw std::invalid_argument("Invalid clock calibration mode");
}

/**
 * @brief Return the canonical fusion-mode name.
 * @param mode Solve fusion selection.
 * @return Lowercase identifier.
 */
std::string_view fusion_solve_mode_name(FusionSolveMode mode) {
    switch (mode) {
        case FusionSolveMode::GnssOnly: return "gnss_only";
        case FusionSolveMode::LooselyCoupledEskf: return "loosely_coupled_eskf";
        case FusionSolveMode::LooselyCoupledRts: return "loosely_coupled_rts";
    }
    throw std::invalid_argument("Invalid fusion mode");
}

/**
 * @brief Return the canonical evaluation-reference name.
 * @param reference Evaluation baseline selection.
 * @return Lowercase identifier.
 */
std::string_view evaluation_reference_name(EvaluationReference reference) {
    switch (reference) {
        case EvaluationReference::None: return "none";
        case EvaluationReference::NavPvt: return "nav_pvt";
    }
    throw std::invalid_argument("Invalid evaluation reference");
}

/**
 * @brief Load and validate schema v1 or v2 and apply explicit CLI overrides.
 * @param path YAML configuration file.
 * @param overrides Optional output path and log-level overrides.
 * @return Typed effective configuration; YAML paths relative to file, CLI paths to cwd.
 * @throws std::exception If parsing, validation or path resolution fails.
 */
ExperimentConfig load_config(const std::filesystem::path& path, const ConfigOverrides& overrides) {
    const auto absolute = std::filesystem::absolute(path);
    const auto root = load_root(absolute);
    const auto version = required_string(root["schema_version"], "schema_version");
    ExperimentConfig config;
    if (version == "1") {
        config = parse_schema_v1(root, absolute.parent_path());
    } else if (version == "2") {
        config = parse_schema_v2(root, absolute.parent_path()).experiment;
    } else {
        throw std::runtime_error("Unsupported schema_version");
    }
    apply_overrides(config, overrides);
    return config;
}

/**
 * @brief Load a Schema v2 solve configuration.
 * @param path YAML configuration file.
 * @param overrides Optional output path and log-level overrides.
 * @return Typed Schema v2 solve configuration.
 * @throws std::exception If the file is not Schema v2 or validation fails.
 */
SolveConfig load_solve_config(const std::filesystem::path& path, const ConfigOverrides& overrides) {
    const auto absolute = std::filesystem::absolute(path);
    const auto root = load_root(absolute);
    if (required_string(root["schema_version"], "schema_version") != "2") {
        throw std::runtime_error("navref solve requires schema_version 2");
    }
    auto config = parse_schema_v2(root, absolute.parent_path());
    apply_overrides(config.experiment, overrides);
    return config;
}

/**
 * @brief Verify the configured inputs are readable regular files.
 * @param config Effective configuration.
 * @throws std::runtime_error If a required file is absent, empty or unreadable.
 * @note This does not validate UBX, RINEX, IONEX or calibration JSON content.
 */
void validate_inputs(const ExperimentConfig& config) {
    require_readable_file(config.rover);
    require_readable_file(config.navigation);
    if (config.ionex) {
        require_readable_file(*config.ionex);
    }
    if (config.clock_calibration) {
        require_readable_file(*config.clock_calibration);
    }
}

}
