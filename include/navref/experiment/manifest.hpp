#pragma once

#include "navref/experiment/config.hpp"
#include "navref/experiment/sensor_audit.hpp"
#include "navref/experiment/clock_assessment.hpp"

#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace navref::experiment {

struct InputIdentity {
    std::string role;
    std::string format;
    std::filesystem::path path;
    std::uintmax_t size_bytes;
    std::string sha256;
};

[[nodiscard]] InputIdentity identify_input(std::string role, std::string format,
                                           const std::filesystem::path& path);
[[nodiscard]] std::vector<InputIdentity> inspect_inputs(const ExperimentConfig& config);
[[nodiscard]] std::string experiment_fingerprint(const ExperimentConfig& config,
                                                 const std::vector<InputIdentity>& inputs);
void prepare_experiment(const ExperimentConfig& config);

/** @brief Persist audit coverage, input identity, capture metadata and build provenance.
 * @param destination Output JSON file. @param input Hashed immutable UBX input.
 * @param receiver_id Receiver identity. @param result Native timing audit result.
 * @param capture_config Optional JSON object file containing user-attested capture settings.
 * @note Missing capture fields are null (unknown); no synchronization claim. */
void write_sensor_audit_summary(const std::filesystem::path& destination,const InputIdentity& input,
    const std::string& receiver_id,const SensorAuditResult& result,
    const std::filesystem::path& capture_config={});

/**
 * @brief Persist long-duration clock diagnostic coverage and provenance.
 * @param destination Summary JSON path.
 * @param input Immutable receiver-log identity.
 * @param receiver_id Receiver identity.
 * @param result Assessment counts and reader integrity.
 */
void write_clock_assessment_summary(const std::filesystem::path& destination,const InputIdentity& input,
    const std::string& receiver_id,const ClockAssessmentResult& result);

}
