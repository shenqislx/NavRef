#include "navref/experiment/manifest.hpp"
#include "navref/experiment/logger.hpp"
#include "navref/core/version.hpp"

#include <nlohmann/json.hpp>
#include <picosha2.h>

#include <array>
#include <chrono>
#include <fstream>
#include <stdexcept>

namespace navref::experiment {
namespace {

using Json = nlohmann::json;

/**
 * @brief Return build provenance captured by CMake.
 * @return Build metadata; configure-time Git state is not proof of exact source identity.
 */
Json build_identity() {
    return {{"software_version", version()},
            {"git_revision_at_configure", NAVREF_GIT_REVISION},
            {"git_dirty_at_configure", NAVREF_GIT_DIRTY},
            {"compiler", NAVREF_COMPILER},
            {"platform", NAVREF_PLATFORM},
            {"build_type", NAVREF_BUILD_TYPE},
            {"dependencies", {{"eigen", "3.4.0"}, {"fmt", "11.1.4"}, {"cli11", "2.5.0"},
                              {"yaml_cpp", "0.8.0"}, {"nlohmann_json", "3.11.3"},
                              {"picosha2", "1.0.1"}}},
            {"source_reproducibility", "not_verified"}};
}

/**
 * @brief Serialize the typed effective configuration, including resolved defaults.
 * @param config Effective configuration.
 * @return JSON object (also valid YAML 1.2).
 */
Json effective_config(const ExperimentConfig& config) {
    Json input{{"rover", config.rover.string()}, {"navigation", config.navigation.string()}};
    if (config.ionex) {
        input["ionex"] = config.ionex->string();
    }
    if (config.clock_calibration) {
        input["clock_calibration"] = config.clock_calibration->string();
    }
    Json value{{"schema_version", config.schema_version},
               {"input", input},
               {"output", {{"directory", config.output_directory.string()},
                           {"reference_point", "antenna"},
                           {"log_level", log_level_name(config.log_level)}}}};
    if (config.schema_version == 1) {
        value["gnss"] = {{"systems", Json::array({"GPS"})},
                         {"signals", Json::array({"GPS_L1_CA"})},
                         {"observations", Json::array({"pseudorange", "doppler"})},
                         {"elevation_mask_deg", config.elevation_mask_deg}};
        value["estimator"] = {{"mode", "spp"}, {"backend", "wls"}};
        return value;
    }
    Json windows = Json::array();
    for (const auto& window : config.gnss_outage_windows) {
        windows.push_back({{"start_rel_s", window.start_rel_s}, {"duration_s", window.duration_s}});
    }
    Json gnss{{"product_mode", product_mode_name(config.product_mode)},
              {"elevation_mask_deg", config.elevation_mask_deg},
              {"ionosphere", ionosphere_model_name(config.ionosphere)},
              {"weather",
               {{"pressure_hpa", config.weather.pressure_hpa},
                {"temperature_k", config.weather.temperature_k},
                {"relative_humidity", config.weather.relative_humidity}}},
              {"enable_huber", config.enable_huber},
              {"enable_raim", config.enable_raim},
              {"max_pdop", config.max_pdop},
              {"max_residual_rms_m", config.max_residual_rms_m},
              {"min_degrees_of_freedom", config.min_degrees_of_freedom},
              {"reception_time", config.physical_gpst ? "physical_gpst" : "receiver_local_tag"},
              {"receiver_id", config.receiver_id}};
    if (config.gps_minus_utc_s) {
        gnss["gps_minus_utc_s"] = *config.gps_minus_utc_s;
    }
    value["gnss"] = gnss;
    value["clock_calibration"] = {{"mode", clock_calibration_mode_name(config.clock_mode)}};
    value["ins"] = {{"accel_noise_mps2_per_sqrt_hz", config.ins_noise.accel_noise_mps2_per_sqrt_hz},
                    {"gyro_noise_radps_per_sqrt_hz", config.ins_noise.gyro_noise_radps_per_sqrt_hz},
                    {"gyro_bias_rw_radps_per_sqrt_s", config.ins_noise.gyro_bias_rw_radps_per_sqrt_s},
                    {"accel_bias_rw_mps2_per_sqrt_s",
                     config.ins_noise.accel_bias_rw_mps2_per_sqrt_s},
                    {"estimate_lever_arm", config.estimate_lever_arm},
                    {"two_stage_alignment", config.two_stage_alignment},
                    {"enable_nhc", config.enable_nhc}};
    value["fusion"] = {{"mode", fusion_solve_mode_name(config.fusion_mode)},
                       {"enable_tdcp", config.enable_tdcp},
                       {"enable_zupt", config.enable_zupt},
                       {"enable_zaru", config.enable_zaru}};
    value["evaluation"] = {{"reference", evaluation_reference_name(config.evaluation_reference)},
                           {"gnss_outage_windows", windows}};
    return value;
}

/**
 * @brief Encode input identity with an optional local file locator.
 * @param input Identified file.
 * @param include_path Whether to include its local path.
 * @return Structured input record.
 */
Json input_json(const InputIdentity& input, bool include_path) {
    Json result{{"role", input.role}, {"format", input.format},
                {"size_bytes", input.size_bytes}, {"sha256", input.sha256}};
    if (include_path) {
        result["path"] = input.path.string();
    }
    return result;
}

/**
 * @brief Write JSON to a temporary file and rename it over the destination.
 * @param destination Output file within a run directory.
 * @param value Structured content.
 * @throws std::exception If serialization, writing or renaming fails.
 * @note Atomic replacement on the target POSIX platforms is not crash durability.
 */
void write_json(const std::filesystem::path& destination, const Json& value) {
    auto temporary = destination;
    temporary += ".tmp";
    std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
    stream << value.dump(2) << '\n';
    stream.close();
    if (!stream) {
        throw std::runtime_error("Cannot write " + temporary.string());
    }
    std::filesystem::rename(temporary, destination);
}

/**
 * @brief Obtain a wall-clock Unix timestamp for run metadata.
 * @return Unix milliseconds, distinct from GNSS measurement time.
 */
std::int64_t unix_ms() {
    return std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::system_clock::now().time_since_epoch()).count();
}

}

/**
 * @brief Hash a regular input file in bounded-size binary chunks.
 * @param role Input role.
 * @param format Expected input format; no format decoding is performed.
 * @param path Input file path.
 * @return File identity including observed byte count and SHA-256.
 * @throws std::exception If the file cannot be read or its size changes.
 * @note Inputs must remain immutable while being hashed and during subsequent use.
 */
InputIdentity identify_input(std::string role, std::string format,
                             const std::filesystem::path& path) {
    if (!std::filesystem::is_regular_file(path)) {
        throw std::runtime_error("Not a regular input file: " + path.string());
    }
    const auto expected_size = std::filesystem::file_size(path);
    std::ifstream stream(path, std::ios::binary);
    if (!stream) {
        throw std::runtime_error("Cannot read input: " + path.string());
    }
    picosha2::hash256_one_by_one hasher;
    std::array<unsigned char, 32768> buffer{};
    std::uintmax_t total = 0;
    while (stream.read(reinterpret_cast<char*>(buffer.data()), buffer.size()) ||
           stream.gcount() > 0) {
        const auto count = stream.gcount();
        hasher.process(buffer.begin(), buffer.begin() + count);
        total += static_cast<std::uintmax_t>(count);
    }
    if (stream.bad() || !stream.eof() || total != expected_size ||
        std::filesystem::file_size(path) != expected_size) {
        throw std::runtime_error("Input read failed or size changed: " + path.string());
    }
    hasher.finish();
    return {std::move(role), std::move(format), path, total, picosha2::get_hash_hex_string(hasher)};
}

/**
 * @brief Validate and identify the two initial standalone-GNSS inputs.
 * @param config Effective configuration.
 * @return Ordered identities for rover and navigation data.
 */
std::vector<InputIdentity> inspect_inputs(const ExperimentConfig& config) {
    validate_inputs(config);
    std::vector<InputIdentity> inputs{identify_input("rover", "UBX", config.rover),
                                      identify_input("navigation", "RINEX_NAV", config.navigation)};
    if (config.ionex) {
        inputs.push_back(identify_input("ionex", "IONEX", *config.ionex));
    }
    if (config.clock_calibration) {
        inputs.push_back(identify_input("clock_calibration", "JSON", *config.clock_calibration));
    }
    return inputs;
}

/**
 * @brief Hash the canonical algorithm configuration, input content and recorded build identity.
 * @param config Effective configuration.
 * @param inputs Ordered input identities.
 * @return SHA-256 fingerprint; does not certify exact source reproducibility.
 * @note Excludes input/output locators, logging verbosity and execution timestamps.
 */
std::string experiment_fingerprint(const ExperimentConfig& config,
                                   const std::vector<InputIdentity>& inputs) {
    auto effective = effective_config(config);
    effective.erase("input");
    effective["output"].erase("directory");
    effective["output"].erase("log_level");
    Json identities = Json::array();
    for (const auto& input : inputs) {
        identities.push_back(input_json(input, false));
    }
    const Json canonical{{"fingerprint_schema", 1}, {"configuration", effective},
                         {"inputs", identities}, {"build", build_identity()}};
    const auto serialized = canonical.dump();
    return picosha2::hash256_hex_string(serialized.begin(), serialized.end());
}

/**
 * @brief Prepare a new experiment directory without executing navigation estimation.
 * @param config Validated effective configuration.
 * @throws std::exception If hashing, directory creation or metadata writing fails.
 * @note Existing directories are never overwritten. Failure marking is best effort.
 */
void prepare_experiment(const ExperimentConfig& config) {
    const auto inputs = inspect_inputs(config);
    const auto& directory = config.output_directory;
    if (std::filesystem::exists(directory)) {
        throw std::runtime_error("Run directory already exists: " + directory.string());
    }
    std::filesystem::create_directories(directory.parent_path());
    if (!std::filesystem::create_directory(directory)) {
        throw std::runtime_error("Cannot reserve run directory: " + directory.string());
    }

    Json manifest{{"manifest_schema_version", 1}, {"run_id", directory.filename().string()},
                  {"status", "preparing"}, {"start_unix_ms", unix_ms()},
                  {"build", build_identity()}, {"algorithm_executed", false},
                  {"experiment_fingerprint", experiment_fingerprint(config, inputs)},
                  {"inputs", Json::array()}};
    for (const auto& input : inputs) {
        manifest["inputs"].push_back(input_json(input, true));
    }
    try {
        write_json(directory / "manifest.json", manifest);
        std::ofstream stream(directory / "run.log", std::ios::binary);
        if (!stream) {
            throw std::runtime_error("Cannot open run log");
        }
        Logger logger(stream, config.log_level);
        logger.write(LogLevel::Info, "experiment", "Preparing experiment metadata");
        write_json(directory / "config.yaml", effective_config(config));
        logger.write(LogLevel::Info, "experiment", "Prepared; no navigation solver executed");
        stream.close();
        if (!stream) {
            throw std::runtime_error("Cannot finalize run log");
        }
        manifest["status"] = "prepared";
        manifest["end_unix_ms"] = unix_ms();
        write_json(directory / "manifest.json", manifest);
    } catch (const std::exception& error) {
        manifest["status"] = "failed";
        manifest["error"] = error.what();
        manifest["end_unix_ms"] = unix_ms();
        try {
            write_json(directory / "manifest.json", manifest);
        } catch (...) {
            /* Preserve the original failure if metadata storage is unavailable. */
        }
        throw;
    }
}

/**
 * @brief Write audit metadata using the existing manifest identity/serialization helpers.
 */
void write_sensor_audit_summary(const std::filesystem::path& destination,const InputIdentity& input,
    const std::string& receiver_id,const SensorAuditResult& r,const std::filesystem::path& capture_config) {
    Json capture=Json::object();
    for(const auto* key:{"firmware_version","gnss_measurement_rate_hz","sensor_time_tag_configuration",
        "priority_navigation_mode","baud_rate","port","capture_mode","raw_tick_scale","meas_tick_scale"})
        capture[key]=nullptr;
    Json capture_identity=nullptr;
    if(!capture_config.empty()) {
        const auto id=identify_input("capture_configuration","JSON",capture_config);
        std::ifstream stream(capture_config);
        Json provided;stream>>provided;
        if(!provided.is_object())throw std::invalid_argument("Capture configuration must be a JSON object");
        capture.update(provided);
        capture_identity=input_json(id,true);
    }
    const auto& s=r.reader;
    const Json value{{"schema_version",4},{"audit_status",sensor_audit_status_name(r.status)},
        {"sync_status","Unresolved"},{"input",input_json(input,true)},{"build",build_identity()},
        {"receiver_id",receiver_id},{"capture_configuration",capture},{"capture_configuration_input",capture_identity},
        {"rawx_frames",r.rawx_frames},{"rawx_timed",r.rawx_timed},{"clock_frames",r.clock_frames},{"clock_native_time_valid",r.clock_timed},{"clock_gnss_time_confirmed",r.clock_gnss_time_confirmed},{"clock_confirmed_intervals",r.clock_confirmed_intervals},{"clock_consistency_intervals",r.clock_consistency_intervals},{"navigation_polls",r.navigation_polls},{"empty_esf_meas",r.empty_esf_meas},{"configuration_failures",r.configuration_failures},{"nmea_auxiliary_invalid",r.nmea_auxiliary_invalid},{"legacy_timegps_frames",r.legacy_timegps_frames},
        {"nmea_fix_frames",r.nmea_fix_frames},{"mon_ver_frames",r.mon_ver_frames},{"ack_frames",r.ack_frames},{"valget_frames",r.valget_frames},{"raw_frames",r.raw_frames},{"meas_frames",r.meas_frames},
        {"axis_order",Json::array({"gx","gy","gz","ax","ay","az"})},{"raw_axis_counts",r.raw_axes},
        {"meas_axis_counts",r.meas_axes},{"raw_complete_unique_tag_groups",r.raw_complete},
        {"meas_complete_unique_tag_groups",r.meas_complete},{"association_candidates",r.association_candidates},
        {"decode_failures",r.decode_failures},{"failed_messages_class_id_decimal",r.failed_messages},
        {"reader",{{"bytes_read",s.bytes_read},{"discarded_bytes",s.discarded_bytes},{"valid_frames",s.valid_frames},
            {"checksum_failures",s.checksum_failures},{"oversized_candidates",s.oversized_candidates},
            {"truncated_candidates",s.truncated_candidates},{"valid_nmea_sentences",s.valid_nmea_sentences},{"invalid_nmea_candidates",s.invalid_nmea_candidates}}},
        {"coverage_rule","positive interval in one RAWX segment and one NAV-CLOCK segment with consecutive unique exact-iTOW NAV-STATUS week/tow evidence, at least two complete unique tag groups in one sensor domain segment, no reader/decode defects"},
        {"notes","Coverage only; not absolute synchronization. Consult segment/window CSVs for native time spans. Capture settings are user-attested."}};
    write_json(destination,value);
}

/**
 * @brief Write long-duration diagnostic metadata without a calibration claim.
 */
void write_clock_assessment_summary(const std::filesystem::path& destination,const InputIdentity& input,
    const std::string& receiver_id,const ClockAssessmentResult& r) {
    const auto& s=r.reader;
    const bool clean=!r.decode_failures&&!s.discarded_bytes&&!s.checksum_failures&&!s.truncated_candidates&&
        !s.oversized_candidates&&!s.invalid_nmea_candidates;
    const Json value{{"schema_version",5},{"input",input_json(input,true)},{"build",build_identity()},
        {"receiver_id",receiver_id},{"sync_status","Unresolved"},{"basic_coverage",r.basic_coverage},{"reader_clean",clean},{"semantic_coverage_clean",clean&&!r.empty_esf_meas},{"meas_no_reported_reorder_loss",!r.meas_late_dropped&&!r.meas_buffer_overflows},
        {"rawx_frames",r.rawx_frames},{"rawx_timed",r.rawx_timed},{"status_frames",r.status_frames},
        {"status_valid",r.status_valid},{"nav_clock_frames",r.clock_frames},{"raw_frames",r.raw_frames},
        {"meas_frames",r.meas_frames},{"decode_failures",r.decode_failures},{"global_boundaries",r.global_boundaries},{"evidence_boundaries",r.evidence_boundaries},
        {"reordered_tags",r.reordered_tags},{"forward_gap_events",r.forward_gaps},{"empty_esf_meas",r.empty_esf_meas},{"raw_epoch_gaps",r.raw_epoch_gaps},{"raw_missing_epochs_candidate",r.raw_missing_epochs_candidate},{"meas_axis_gaps",r.meas_axis_gaps},{"meas_missing_samples_candidate",r.meas_missing_samples_candidate},{"speed_tick_messages",r.speed_tick_messages},{"timebase_exported",r.timebase_exported},{"timebase_schema_version",3},{"rawx_time_reference","ReceiverLocalApproximateGPST"},
        {"capabilities",{{"raw_cadence_segments",r.raw_cadence_segments},{"meas_cadence_segments",r.meas_cadence_segments},
            {"raw_rate_models",r.raw_rate_models},{"meas_rate_models",r.meas_rate_models},
            {"raw_validated_models",r.raw_validated_models},{"meas_validated_models",r.meas_validated_models},
            {"uptime_fits",r.uptime_fits},{"uptime_validated",r.uptime_validated},{"calibrated_tag_pairs",r.calibrated_tags}}},
        {"uptime_rejected",r.uptime_rejected},{"meas_late_dropped",r.meas_late_dropped},{"meas_buffer_overflows",r.meas_buffer_overflows},
        {"suppressed_short_segments",r.suppressed_short_segments},{"suppressed_short_models",r.suppressed_short_models},
        {"suppressed_short_windows",r.suppressed_short_windows},{"suppressed_events",r.suppressed_events},
        {"sensor_streams",r.sensor_streams},{"candidate_sensor_wraps",r.sensor_wraps},{"sensor_boundaries",r.sensor_boundaries},
        {"file_order_rate_windows",r.rate_windows},{"uptime_fits",r.uptime_fits},
        {"calibrated_tags",r.calibrated_tags},{"calibrated_equal",r.calibrated_equal},{"calibrated_different",r.calibrated_different},
        {"reader",{{"bytes_read",s.bytes_read},{"discarded_bytes",s.discarded_bytes},{"valid_frames",s.valid_frames},
            {"checksum_failures",s.checksum_failures},{"oversized_candidates",s.oversized_candidates},
            {"truncated_candidates",s.truncated_candidates},{"valid_nmea_sentences",s.valid_nmea_sentences},
            {"invalid_nmea_candidates",s.invalid_nmea_candidates}}},
        {"policy",{{"window_seconds",Json::array({10,60,600})},{"training_seconds",600},
            {"raw_wrap_max_step_ticks",1000000},{"meas_and_status_wrap_max_step_ticks",10000},
            {"max_meas_providers",32},{"minimum_heldout_window_span_s",540},
            {"minimum_training_span_s",540},{"minimum_pairs",30},{"maximum_anchor_gap_s",10},
            {"minimum_anchor_coverage",0.9},{"raw_reorder_ticks",128},{"meas_strict_reject_ticks",2},{"meas_reorder_ticks",r.meas_reorder_ticks},{"meas_buffer_cap_per_axis",1024},{"calibrated_window_messages",65536},{"event_examples_per_key",16},{"short_meas_detail_threshold",30},
            {"uptime_increment_difference_limit_ms",10},{"gap_cadence_learning_intervals",8},{"gap_cadence_initialization","median"},{"raw_gap_residual_ticks",0},{"meas_gap_residual_ticks",2}}},
        {"notes","NAV-CLOCK optional. Basic coverage means at least one independent diagnostic capability, not overlapping evidence or sync readiness. ValidatedCoverage means sufficient held-out sample coverage, not residual accuracy. File-order regression and phase residuals are not physical sample alignment. IID slope errors are conditional estimates. MEAS per-axis counters are not a shared unwrapped timebase. Optional reorder is native cadence only. Calibration comparisons use raw numeric tag differences, no fit across resets. No calibrated mapping."}};
    write_json(destination,value);
}

/**
 * @brief Persist dynamic GNSS/IMU time-offset calibration summary, provenance and handoff record.
 * @param destination Output JSON path.
 * @param ubx_input Hashed immutable UBX recording identity.
 * @param nav_input Hashed immutable RINEX navigation input identity.
 * @param options Calibration options used for the run.
 * @param r Calibration output and diagnostics.
 */
void write_time_calibration_summary(
    const std::filesystem::path& destination,
    const InputIdentity& ubx_input,
    const InputIdentity& nav_input,
    const TimeCalibrationOptions& options,
    const TimeCalibrationResult& r) {
    const auto& s = r.reader_stats;
    Json hw_latency = {
        {"samples", r.hardware_latency_samples},
        {"median_ms", r.hardware_latency_median_ms ? Json(*r.hardware_latency_median_ms) : Json(nullptr)},
        {"p10_ms", r.hardware_latency_p10_ms ? Json(*r.hardware_latency_p10_ms) : Json(nullptr)},
        {"p90_ms", r.hardware_latency_p90_ms ? Json(*r.hardware_latency_p90_ms) : Json(nullptr)}
    };
    Json evaluation = nullptr;
    if (r.calibration.optimal_evaluation) {
        const auto& ev = *r.calibration.optimal_evaluation;
        evaluation = {
            {"evaluated_intervals", ev.evaluated_intervals},
            {"student_t_nll", ev.student_t_nll},
            {"smooth_huber_nll", ev.smooth_huber_nll},
            {"horizontal_median_m", ev.horizontal_median_m},
            {"horizontal_p95_m", r.horizontal_p95_m},
            {"horizontal_rms_m", ev.horizontal_rms_m},
            {"lever_arm_body_m", Json::array({ev.final_lever_arm_body_m.x(),
                                              ev.final_lever_arm_body_m.y(),
                                              ev.final_lever_arm_body_m.z()})},
            {"accel_bias_mps2", Json::array({ev.final_accel_bias_mps2.x(),
                                             ev.final_accel_bias_mps2.y(),
                                             ev.final_accel_bias_mps2.z()})},
            {"gyro_bias_radps", Json::array({ev.final_gyro_bias_radps.x(),
                                             ev.final_gyro_bias_radps.y(),
                                             ev.final_gyro_bias_radps.z()})}
        };
    }
    Json handoff = nullptr;
    if (r.handoff) {
        handoff = {
            {"source_id", r.handoff->source_id},
            {"offset_s", r.handoff->offset_s},
            {"sigma_s", r.handoff->sigma_s}
        };
    }
    const char* weighting_name =
        (options.weighting == fusion::CalibrationWeighting::StudentT) ? "student_t" : "smooth_huber";
    const Json value{
        {"schema_version", 1},
        {"calibration_status", time_offset_calibration_status_name(r.calibration.status)},
        {"sync_status", clock_sync_status_name(r.final_sync_status)},
        {"receiver_id", options.receiver_id},
        {"build", build_identity()},
        {"inputs", {{"ubx", input_json(ubx_input, true)}, {"rinex_nav", input_json(nav_input, true)}}},
        {"options", {
            {"anchor_mode", time_anchor_mode_name(options.anchor_mode)},
            {"anchor_averaging", options.anchor_averaging},
            {"weighting", weighting_name},
            {"min_offset_s", options.min_offset_s},
            {"max_offset_s", options.max_offset_s},
            {"bootstrap_samples", options.bootstrap_samples},
            {"bootstrap_seed", options.bootstrap_seed},
            {"nominal_rate_override_ticks_per_s",
             options.nominal_rate_ticks_per_s ? Json(*options.nominal_rate_ticks_per_s) : Json(nullptr)},
            {"evaluation_start_rel_s",
             options.evaluation_start_rel_s ? Json(*options.evaluation_start_rel_s) : Json(nullptr)},
            {"evaluation_end_rel_s",
             options.evaluation_end_rel_s ? Json(*options.evaluation_end_rel_s) : Json(nullptr)}
        }},
        {"coverage", {
            {"rinex_version", r.rinex_version},
            {"gps_lnav_records", r.gps_lnav_records},
            {"gps_cnav_records", r.gps_cnav_records},
            {"galileo_records", r.galileo_records},
            {"beidou_records", r.beidou_records},
            {"skipped_rinex_records", r.skipped_rinex_records},
            {"imu_samples", r.imu_samples},
            {"valid_rawx_epochs", r.valid_rawx_epochs},
            {"spp_solved_epochs", r.spp_solved_epochs},
            {"spp_failed_epochs", r.spp_failed_epochs},
            {"tdcp_intervals", r.tdcp_intervals},
            {"tdcp_failed_intervals", r.tdcp_failed_intervals},
            {"deembedded_anchor_count", r.deembedded_anchor_count}
        }},
        {"clock_tracker", {
            {"nominal_rate_ticks_per_s", r.nominal_rate_ticks_per_s},
            {"empirical_rate_ticks_per_s", r.empirical_rate_ticks_per_s},
            {"updates", r.chronos_updates},
            {"final_drift_ppm", r.chronos_final_drift_ppm},
            {"post_warmup_innov_rms_ms", r.chronos_post_warmup_innov_rms_ms}
        }},
        {"hardware_stream_latency", hw_latency},
        {"calibration", {
            {"optimal_offset_s", r.calibration.optimal_offset_s},
            {"profile_sigma_s", r.calibration.profile_sigma_s},
            {"profile_curvature_inv_s2", r.calibration.profile_curvature_inv_s2},
            {"bootstrap_median_s", r.calibration.bootstrap_median_s},
            {"bootstrap_sigma_s", r.calibration.bootstrap_sigma_s},
            {"ci95_low_s", r.calibration.ci95_low_s},
            {"ci95_high_s", r.calibration.ci95_high_s},
            {"evaluated_intervals", r.calibration.evaluated_intervals},
            {"dynamic_intervals", r.calibration.dynamic_intervals},
            {"optimal_evaluation", evaluation}
        }},
        {"physical_offset_handoff", handoff},
        {"reader", {
            {"bytes_read", s.bytes_read},
            {"discarded_bytes", s.discarded_bytes},
            {"valid_frames", s.valid_frames},
            {"checksum_failures", s.checksum_failures},
            {"oversized_candidates", s.oversized_candidates},
            {"truncated_candidates", s.truncated_candidates},
            {"valid_nmea_sentences", s.valid_nmea_sentences},
            {"invalid_nmea_candidates", s.invalid_nmea_candidates}
        }},
        {"wall_time_s", r.wall_time_s}
    };
    write_json(destination, value);
}

}
