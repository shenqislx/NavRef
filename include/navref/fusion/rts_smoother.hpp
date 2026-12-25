#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/core/nav_state.hpp"
#include "navref/fusion/loosely_coupled_eskf.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <optional>
#include <vector>

namespace navref::fusion {

inline constexpr int kLeverArmStateDimension = 3;
inline constexpr int kRtsBaseStateDimension = kInsErrorStateDimension;
inline constexpr int kRtsLeverArmStateDimension =
    kInsErrorStateDimension + kLeverArmStateDimension;

/**
 * @brief One recorded loosely coupled ESKF epoch for offline RTS smoothing.
 *
 * Predicted quantities live in the pre-update tangent. Filtered quantities live in the
 * post-reset tangent of filtered_state. The transition maps the previous filtered
 * tangent into this epoch's predicted tangent. The first epoch has an empty transition.
 */
struct FilterHistoryEpoch {
    GnssTime time{GnssTime::from_gpst_ns(0)};
    NavState predicted_state{};
    NavState filtered_state{};
    Eigen::Vector3d predicted_lever_arm_body_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d filtered_lever_arm_body_m{Eigen::Vector3d::Zero()};
    Eigen::MatrixXd predicted_covariance{};
    Eigen::MatrixXd filtered_covariance{};
    Eigen::MatrixXd transition{};
    Eigen::MatrixXd process_covariance{};
    bool has_filtered_update{false};
};

/**
 * @brief One smoothed navigation epoch in the filtered-state output convention.
 *
 * The covariance is expressed in the right-local tangent of state after the smoother
 * injection and SO(3) reset.
 */
struct SmoothedEpoch {
    GnssTime time{GnssTime::from_gpst_ns(0)};
    NavState state{};
    Eigen::Vector3d lever_arm_body_m{Eigen::Vector3d::Zero()};
    Eigen::MatrixXd covariance{};
};

enum class RtsSmootherStatus {
    Success,
    EmptyHistory,
    InvalidHistory,
    NumericalFailure,
    CovarianceFailure
};

struct RtsSmootherResult {
    RtsSmootherStatus status{RtsSmootherStatus::EmptyHistory};
    std::vector<SmoothedEpoch> epochs{};
};

/**
 * @brief Return true when dim is a supported RTS layout: 15D INS or 18D INS plus lever arm.
 * @param dim Candidate error-state dimension.
 * @return True for 15 or 18.
 */
[[nodiscard]] bool valid_rts_state_dimension(int dim) noexcept;

/**
 * @brief Build the full-dimension discrete transition from a 15x15 INS Phi.
 * @param phi_15 Composite INS transition over the recorded interval.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @return Block-diagonal transition with identity lever-arm block, or nullopt if invalid.
 */
[[nodiscard]] std::optional<Eigen::MatrixXd> compose_rts_transition(
    const InsErrorCovariance& phi_15,
    int state_dimension) noexcept;

/**
 * @brief Build the full-dimension process covariance from a 15x15 INS Q_d.
 * @param q_d_15 Composite INS process covariance over the recorded interval.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @param lever_arm_rw_m_per_sqrt_s Nonnegative lever-arm random-walk density.
 * @param dt_s Nonnegative interval duration in seconds.
 * @return Process covariance with optional lever-arm random walk, or nullopt if invalid.
 */
[[nodiscard]] std::optional<Eigen::MatrixXd> compose_rts_process_covariance(
    const InsErrorCovariance& q_d_15,
    int state_dimension,
    double lever_arm_rw_m_per_sqrt_s,
    double dt_s) noexcept;

/**
 * @brief Inject a persistent-state tangent correction into a nominal pose and lever arm.
 * @param state Nominal ECEF NavState.
 * @param lever_arm_body_m Nominal body-frame lever arm in metres.
 * @param delta Tangent correction of size 15 or 18.
 * @param injected_state Output injected NavState.
 * @param injected_lever_arm_body_m Output injected lever arm.
 * @return True if the correction, injection and resulting state are valid.
 */
[[nodiscard]] bool inject_rts_correction(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    const Eigen::VectorXd& delta,
    NavState& injected_state,
    Eigen::Vector3d& injected_lever_arm_body_m) noexcept;

/**
 * @brief Compute the persistent-state tangent difference target minus reference.
 * @param target_state Target NavState.
 * @param target_lever_arm_body_m Target body-frame lever arm in metres.
 * @param reference_state Reference NavState defining the attitude tangent.
 * @param reference_lever_arm_body_m Reference body-frame lever arm in metres.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @return Tangent difference, or nullopt if any input is invalid.
 */
[[nodiscard]] std::optional<Eigen::VectorXd> rts_boxminus(
    const NavState& target_state,
    const Eigen::Vector3d& target_lever_arm_body_m,
    const NavState& reference_state,
    const Eigen::Vector3d& reference_lever_arm_body_m,
    int state_dimension) noexcept;

/**
 * @brief Build the SO(3) reset Jacobian for a persistent-state injection.
 * @param injected_error Tangent correction of size 15 or 18.
 * @return Identity with right Jacobian on the body-attitude block, or nullopt if invalid.
 */
[[nodiscard]] std::optional<Eigen::MatrixXd> rts_reset_jacobian(
    const Eigen::VectorXd& injected_error) noexcept;

/**
 * @brief Transport a covariance from a corrected tangent back to the pre-injection tangent.
 * @param covariance Covariance in the post-reset tangent of the injected state.
 * @param injected_error Injection that produced that tangent, size 15 or 18.
 * @return Covariance expressed in the reference tangent, or nullopt if the map is invalid.
 */
[[nodiscard]] std::optional<Eigen::MatrixXd> transport_covariance_to_reference_tangent(
    const Eigen::MatrixXd& covariance,
    const Eigen::VectorXd& injected_error) noexcept;

/**
 * @brief Check Loewner contraction of a smoothed covariance against the filtered covariance.
 * @param filtered_epoch Recorded filtered epoch.
 * @param smoothed_epoch Smoothed epoch at the same time.
 * @param tolerance Nonnegative eigenvalue tolerance after tangent transport.
 * @return True if P_filtered - P_smoothed is PSD in the filtered tangent, or nullopt if invalid.
 */
[[nodiscard]] std::optional<bool> smoothed_covariance_contracts(
    const FilterHistoryEpoch& filtered_epoch,
    const SmoothedEpoch& smoothed_epoch,
    double tolerance = 1e-8) noexcept;

/**
 * @brief Offline filter-history buffer for loosely coupled ESKF RTS smoothing.
 *
 * Records a consistent 15D or 18D persistent state. Transient TDCP clones must be
 * marginalized before a filtered snapshot is stored.
 */
class MnemosyneFilterHistory {
public:
    MnemosyneFilterHistory() = default;

    /**
     * @brief Discard every recorded epoch.
     */
    void clear() noexcept;

    [[nodiscard]] bool empty() const noexcept;
    [[nodiscard]] int state_dimension() const noexcept;
    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] const std::vector<FilterHistoryEpoch>& epochs() const noexcept;

    /**
     * @brief Start a history from an initialized filter with no active TDCP clone.
     * @param eskf Initialized loosely coupled ESKF.
     * @return True if the snapshot is a valid persistent-state epoch.
     */
    [[nodiscard]] bool record_initialized_filter(const LooselyCoupledEskf& eskf) noexcept;

    /**
     * @brief Record the predicted state after propagating to a later epoch.
     * @param eskf Filter after a successful propagate_to or propagate_step sequence.
     * @param propagation Composite transition, process covariance and duration of that propagation.
     * @return True if the prediction continues the previous filtered epoch.
     * @note An active TDCP clone is allowed; only the persistent covariance block is stored.
     */
    [[nodiscard]] bool record_prediction(
        const LooselyCoupledEskf& eskf,
        const EskfPropagationResult& propagation) noexcept;

    /**
     * @brief Record the filtered state after all updates at the current epoch.
     * @param eskf Filter after updates, with any TDCP clone already marginalized.
     * @return True if the snapshot matches the pending predicted epoch.
     */
    [[nodiscard]] bool record_filtered_update(const LooselyCoupledEskf& eskf) noexcept;

    /**
     * @brief Append a fully populated epoch, used by tests and custom recorders.
     * @param epoch Candidate history epoch.
     * @return True if the epoch is consistent with the history recorded so far.
     */
    [[nodiscard]] bool append_epoch(const FilterHistoryEpoch& epoch) noexcept;

private:
    std::vector<FilterHistoryEpoch> epochs_{};
    int state_dimension_{0};
};

/**
 * @brief Fixed-interval manifold RTS smoother over a Mnemosyne history.
 */
class PenelopeRtsSmoother {
public:
    PenelopeRtsSmoother() = default;

    /**
     * @brief Run the backward RTS recursion on a complete recorded history.
     * @param history Mnemosyne history whose every epoch has a filtered update.
     * @return Smoothed trajectory, or an explicit failure status.
     * @see Mathematical Reference Sections 8 and 9.6.
     */
    [[nodiscard]] RtsSmootherResult smooth(const MnemosyneFilterHistory& history) const noexcept;
};

}
