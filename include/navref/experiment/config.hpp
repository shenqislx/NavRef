#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace navref::experiment {

enum class LogLevel { Error, Warning, Info, Debug, Trace };

enum class SolveProductMode { Broadcast, Precise };

enum class SolveIonosphereModel { None, Klobuchar, Gim };

enum class ClockCalibrationMode { Load, Run };

enum class FusionSolveMode { GnssOnly, LooselyCoupledEskf, LooselyCoupledRts };

enum class EvaluationReference { None, NavPvt };

struct SurfaceWeatherConfig {
    double pressure_hpa{1013.25};
    double temperature_k{288.15};
    double relative_humidity{0.50};
};

struct GnssOutageWindow {
    double start_rel_s{0.0};
    double duration_s{0.0};
};

struct InsSolveNoise {
    double accel_noise_mps2_per_sqrt_hz{0.05};
    double gyro_noise_radps_per_sqrt_hz{0.005};
    double gyro_bias_rw_radps_per_sqrt_s{1e-4};
    double accel_bias_rw_mps2_per_sqrt_s{2e-3};
};

struct ExperimentConfig {
    int schema_version{1};
    std::filesystem::path rover;
    std::filesystem::path navigation;
    double elevation_mask_deg{10.0};
    std::filesystem::path output_directory;
    LogLevel log_level{LogLevel::Info};
    std::optional<std::filesystem::path> ionex;
    std::optional<std::filesystem::path> clock_calibration;
    std::string receiver_id{"f9k"};
    SolveProductMode product_mode{SolveProductMode::Broadcast};
    SolveIonosphereModel ionosphere{SolveIonosphereModel::None};
    SurfaceWeatherConfig weather{};
    std::optional<int> gps_minus_utc_s;
    bool enable_huber{true};
    bool enable_raim{true};
    double max_pdop{6.0};
    double max_residual_rms_m{8.0};
    int min_degrees_of_freedom{3};
    bool physical_gpst{true};
    ClockCalibrationMode clock_mode{ClockCalibrationMode::Run};
    InsSolveNoise ins_noise{};
    bool estimate_lever_arm{true};
    bool two_stage_alignment{true};
    bool enable_nhc{true};
    bool enable_tdcp{true};
    bool enable_zupt{true};
    bool enable_zaru{true};
    FusionSolveMode fusion_mode{FusionSolveMode::LooselyCoupledRts};
    EvaluationReference evaluation_reference{EvaluationReference::None};
    std::vector<GnssOutageWindow> gnss_outage_windows;
};

struct SolveConfig {
    ExperimentConfig experiment;
    std::string receiver_id{"f9k"};
    SolveProductMode product_mode{SolveProductMode::Broadcast};
    SolveIonosphereModel ionosphere{SolveIonosphereModel::None};
    SurfaceWeatherConfig weather{};
    std::optional<int> gps_minus_utc_s;
    bool enable_huber{true};
    bool enable_raim{true};
    double max_pdop{6.0};
    double max_residual_rms_m{8.0};
    int min_degrees_of_freedom{3};
    bool physical_gpst{true};
    ClockCalibrationMode clock_mode{ClockCalibrationMode::Run};
    InsSolveNoise ins_noise{};
    bool estimate_lever_arm{true};
    bool two_stage_alignment{true};
    bool enable_nhc{true};
    bool enable_tdcp{true};
    bool enable_zupt{true};
    bool enable_zaru{true};
    FusionSolveMode fusion_mode{FusionSolveMode::LooselyCoupledRts};
    EvaluationReference evaluation_reference{EvaluationReference::None};
    std::vector<GnssOutageWindow> gnss_outage_windows;
};

struct ConfigOverrides {
    std::optional<std::filesystem::path> output_directory;
    std::optional<LogLevel> log_level;
};

[[nodiscard]] LogLevel parse_log_level(std::string_view name);
[[nodiscard]] std::string_view log_level_name(LogLevel level);
[[nodiscard]] std::string_view product_mode_name(SolveProductMode mode);
[[nodiscard]] std::string_view ionosphere_model_name(SolveIonosphereModel model);
[[nodiscard]] std::string_view clock_calibration_mode_name(ClockCalibrationMode mode);
[[nodiscard]] std::string_view fusion_solve_mode_name(FusionSolveMode mode);
[[nodiscard]] std::string_view evaluation_reference_name(EvaluationReference reference);
[[nodiscard]] ExperimentConfig load_config(const std::filesystem::path& path,
                                            const ConfigOverrides& overrides = {});
[[nodiscard]] SolveConfig load_solve_config(const std::filesystem::path& path,
                                            const ConfigOverrides& overrides = {});
void validate_inputs(const ExperimentConfig& config);

}
