#pragma once

#include "navref/experiment/config.hpp"
#include "navref/io/ubx_reader.hpp"

#include <cstdint>
#include <filesystem>
#include <string>

namespace navref::experiment {

enum class SolveStatus {
    Success,
    InvalidConfig,
    InsufficientData,
    ClockCalibrationFailed,
    NumericalFailure
};

struct SolveResult {
    SolveStatus status{SolveStatus::InvalidConfig};
    io::UbxReaderStats reader_stats{};
    std::uint64_t rawx_epochs{0};
    std::uint64_t imu_samples{0};
    std::uint64_t pvt_samples{0};
    std::uint64_t spp_solved_epochs{0};
    std::uint64_t spp_failed_epochs{0};
    std::uint64_t doppler_solved_epochs{0};
    std::uint64_t tdcp_solved_intervals{0};
    std::uint64_t imu_steps{0};
    std::uint64_t psd_checks{0};
    std::uint64_t psd_failures{0};
    std::uint64_t history_epochs{0};
    std::uint64_t history_failures{0};
    std::uint64_t rts_contract_failures{0};
    std::uint64_t trajectory_epochs{0};
    double clock_rate_ticks_per_s{0.0};
    double clock_offset_s{0.0};
    std::string sync_status{"Unresolved"};
    std::string rts_status{"not_run"};
    double wall_time_s{0.0};
    std::string trajectory_sha256;
};

/**
 * @brief Return the canonical name of a solve outcome.
 * @param status Solve status value.
 * @return PascalCase status identifier.
 */
[[nodiscard]] const char* solve_status_name(SolveStatus status) noexcept;

/**
 * @brief Execute one Schema v2 navigation solve into a new run directory.
 * @param config Validated Schema v2 solve configuration.
 * @return Solve diagnostics, output hashes and completion status.
 * @throws std::exception If inputs, directory reservation or output writing fail.
 */
[[nodiscard]] SolveResult solve_experiment(const SolveConfig& config);

}
