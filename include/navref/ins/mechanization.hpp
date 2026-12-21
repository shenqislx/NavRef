#pragma once

#include "navref/core/nav_state.hpp"
#include "navref/ins/imu_increment.hpp"

#include <optional>
#include <vector>

namespace navref::ins {

enum class InsMechanizationStatus {
    Success,
    InvalidState,
    InvalidIncrement,
    GravityDomainFailure,
    ImuDataFailure
};

struct InsPropagationResult {
    InsMechanizationStatus status{InsMechanizationStatus::InvalidState};
    ImuIncrementStatus imu_status{ImuIncrementStatus::Success};
    std::optional<NavState> state{};
    std::optional<ImuIncrement> increment{};
};

/**
 * @brief Check whether a nominal ECEF NavState has finite vectors and a valid unit quaternion.
 * @param state Nominal INS state in ECEF.
 * @return True if all fields are finite and the quaternion norm is within tolerance of unity.
 */
[[nodiscard]] bool valid_nav_state(const NavState& state) noexcept;

/**
 * @brief Propagate a nominal ECEF NavState across one pre-assembled IMU increment.
 * @param state Nominal INS state at increment.start_time.
 * @param increment Two-sample coning/sculling-corrected IMU increment.
 * @return Propagated nominal NavState at increment.end_time, or explicit status on failure.
 * @see Mathematical Reference Section 3.
 */
[[nodiscard]] InsPropagationResult propagate_ins_increment(
    const NavState& state,
    const ImuIncrement& increment) noexcept;

/**
 * @brief Propagate a nominal ECEF NavState between two consecutive instantaneous IMU rate samples.
 * @param state Nominal INS state at s0.physical_time.
 * @param s0 Start-of-interval raw IMU rate sample.
 * @param s1 End-of-interval raw IMU rate sample.
 * @param policy Synchronization, clock-segment and gap bounds.
 * @return Propagated nominal NavState and assembled increment, or explicit failure status.
 * @see Mathematical Reference Section 3.
 */
[[nodiscard]] InsPropagationResult propagate_ins_step(
    const NavState& state,
    const ImuRateSample& s0,
    const ImuRateSample& s1,
    const ImuIncrementPolicy& policy = {}) noexcept;

/**
 * @brief Propagate a nominal ECEF NavState across a chronological sequence of instantaneous IMU rate samples.
 * @param initial_state Nominal INS state at samples.front().physical_time.
 * @param samples Sequence of at least two instantaneous IMU rate samples.
 * @param policy Synchronization, clock-segment and gap bounds.
 * @return Final propagated nominal NavState, stopping immediately with explicit status on any gap or defect.
 */
[[nodiscard]] InsPropagationResult propagate_ins_sequence(
    const NavState& initial_state,
    const std::vector<ImuRateSample>& samples,
    const ImuIncrementPolicy& policy = {}) noexcept;

}
