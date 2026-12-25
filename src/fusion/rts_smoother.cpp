#include "navref/fusion/rts_smoother.hpp"

#include "navref/ins/mechanization.hpp"
#include "navref/math/so3.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace navref::fusion {
namespace {

constexpr double kSymmetryTolerance = 1e-9;
constexpr double kCovariancePsdTolerance = 1e-8;

/**
 * @brief Return true if a covariance is square, finite, symmetric and numerically PSD.
 * @param covariance Candidate covariance matrix.
 * @param dim Expected dimension.
 * @return True if the matrix can be used as an RTS covariance.
 */
bool valid_covariance(const Eigen::MatrixXd& covariance, int dim) noexcept {
    if (covariance.rows() != dim || covariance.cols() != dim || !covariance.allFinite()) {
        return false;
    }
    const auto diagnostics = inspect_eskf_covariance(covariance, kCovariancePsdTolerance);
    return diagnostics && diagnostics->symmetric && diagnostics->positive_semidefinite;
}

/**
 * @brief Symmetrize a square matrix by averaging with its transpose.
 * @param matrix Input square matrix.
 * @return Symmetric part of matrix.
 */
Eigen::MatrixXd symmetrize(const Eigen::MatrixXd& matrix) {
    return 0.5 * (matrix + matrix.transpose());
}

/**
 * @brief Safely inject a 15D INS correction without throwing from SO(3) helpers.
 * @param state Nominal NavState.
 * @param delta 15D tangent correction.
 * @return Injected state, or nullopt if the injection is invalid.
 */
std::optional<NavState> safe_nav_boxplus(
    const NavState& state,
    const InsErrorState& delta) noexcept {
    try {
        NavState injected = boxplus(state, delta);
        if (!ins::valid_nav_state(injected)) {
            return std::nullopt;
        }
        return injected;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Safely compute a 15D INS boxminus without throwing from SO(3) helpers.
 * @param target Target NavState.
 * @param reference Reference NavState.
 * @return Tangent difference, or nullopt if invalid.
 */
std::optional<InsErrorState> safe_nav_boxminus(
    const NavState& target,
    const NavState& reference) noexcept {
    try {
        return boxminus(target, reference);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Safely evaluate the SO(3) right Jacobian.
 * @param delta_rad Body-attitude correction in radians.
 * @return Right Jacobian, or nullopt if invalid.
 */
std::optional<Eigen::Matrix3d> safe_right_jacobian(const Eigen::Vector3d& delta_rad) noexcept {
    if (!delta_rad.allFinite() || !std::isfinite(delta_rad.stableNorm())) {
        return std::nullopt;
    }
    try {
        const Eigen::Matrix3d jacobian = so3::right_jacobian(delta_rad);
        if (!jacobian.allFinite()) {
            return std::nullopt;
        }
        return jacobian;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/**
 * @brief Invert a 3x3 right Jacobian with a dense LU factorization.
 * @param jacobian Right Jacobian matrix.
 * @return Inverse Jacobian, or nullopt if singular or nonfinite.
 */
std::optional<Eigen::Matrix3d> invert_right_jacobian(const Eigen::Matrix3d& jacobian) noexcept {
    Eigen::FullPivLU<Eigen::Matrix3d> lu(jacobian);
    if (!lu.isInvertible()) {
        return std::nullopt;
    }
    const Eigen::Matrix3d inverse = lu.inverse();
    if (!inverse.allFinite()) {
        return std::nullopt;
    }
    return inverse;
}

/**
 * @brief Check that a recorded epoch has a consistent persistent-state layout.
 * @param epoch Candidate epoch.
 * @param expected_dimension Required dimension, or 0 to accept 15 or 18.
 * @param require_filtered True if the filtered snapshot must already be present.
 * @param require_transition True if a square transition and process covariance are required.
 * @return True if times, states, lever arms and matrices are valid.
 */
bool valid_history_epoch(
    const FilterHistoryEpoch& epoch,
    int expected_dimension,
    bool require_filtered,
    bool require_transition) noexcept {
    const int dim = static_cast<int>(epoch.predicted_covariance.rows());
    if (!valid_rts_state_dimension(dim)) {
        return false;
    }
    if (expected_dimension != 0 && dim != expected_dimension) {
        return false;
    }
    if (!ins::valid_nav_state(epoch.predicted_state) ||
        !epoch.predicted_lever_arm_body_m.allFinite() ||
        !valid_covariance(epoch.predicted_covariance, dim)) {
        return false;
    }
    if (require_filtered) {
        if (!epoch.has_filtered_update || !ins::valid_nav_state(epoch.filtered_state) ||
            !epoch.filtered_lever_arm_body_m.allFinite() ||
            !valid_covariance(epoch.filtered_covariance, dim)) {
            return false;
        }
    }
    if (require_transition) {
        if (epoch.transition.rows() != dim || epoch.transition.cols() != dim ||
            epoch.process_covariance.rows() != dim || epoch.process_covariance.cols() != dim ||
            !epoch.transition.allFinite() || !epoch.process_covariance.allFinite()) {
            return false;
        }
        const Eigen::MatrixXd q_sym = symmetrize(epoch.process_covariance);
        if ((epoch.process_covariance - q_sym).cwiseAbs().maxCoeff() > kSymmetryTolerance) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Copy the persistent covariance block from a loosely coupled filter.
 * @param eskf Initialized filter whose covariance is at least the persistent dimension.
 * @param covariance Output 15x15 or 18x18 persistent covariance.
 * @return True if the persistent block is a valid RTS covariance.
 */
bool snapshot_persistent_covariance(
    const LooselyCoupledEskf& eskf,
    Eigen::MatrixXd& covariance) noexcept {
    const int dim = eskf.base_state_dimension();
    if (!valid_rts_state_dimension(dim) || eskf.covariance().rows() < dim ||
        eskf.covariance().cols() < dim) {
        return false;
    }
    covariance = eskf.covariance().topLeftCorner(dim, dim);
    return valid_covariance(covariance, dim);
}

/**
 * @brief Snapshot the persistent filter state into a history epoch skeleton.
 * @param eskf Initialized filter without an active TDCP clone.
 * @param epoch Output epoch filled with the current nominal state and covariance.
 * @return True if the filter is initialized, clone-free and numerically valid.
 */
bool snapshot_persistent_filter(
    const LooselyCoupledEskf& eskf,
    FilterHistoryEpoch& epoch) noexcept {
    if (!eskf.initialized() || eskf.has_tdcp_clone()) {
        return false;
    }
    const int dim = eskf.base_state_dimension();
    Eigen::MatrixXd covariance;
    if (!snapshot_persistent_covariance(eskf, covariance) || covariance.rows() != dim) {
        return false;
    }
    epoch.time = eskf.current_time();
    epoch.predicted_state = eskf.state();
    epoch.filtered_state = eskf.state();
    epoch.predicted_lever_arm_body_m = eskf.lever_arm_body_m();
    epoch.filtered_lever_arm_body_m = eskf.lever_arm_body_m();
    epoch.predicted_covariance = covariance;
    epoch.filtered_covariance = covariance;
    epoch.has_filtered_update = true;
    return valid_history_epoch(epoch, dim, true, false);
}

}

/**
 * @brief Return true when dim is a supported RTS layout: 15D INS or 18D INS plus lever arm.
 * @param dim Candidate error-state dimension.
 * @return True for 15 or 18.
 */
bool valid_rts_state_dimension(int dim) noexcept {
    return dim == kRtsBaseStateDimension || dim == kRtsLeverArmStateDimension;
}

/**
 * @brief Build the full-dimension discrete transition from a 15x15 INS Phi.
 * @param phi_15 Composite INS transition over the recorded interval.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @return Block-diagonal transition with identity lever-arm block, or nullopt if invalid.
 */
std::optional<Eigen::MatrixXd> compose_rts_transition(
    const InsErrorCovariance& phi_15,
    int state_dimension) noexcept {
    if (!valid_rts_state_dimension(state_dimension) || !phi_15.allFinite()) {
        return std::nullopt;
    }
    Eigen::MatrixXd transition = Eigen::MatrixXd::Identity(state_dimension, state_dimension);
    transition.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>() = phi_15;
    return transition;
}

/**
 * @brief Build the full-dimension process covariance from a 15x15 INS Q_d.
 * @param q_d_15 Composite INS process covariance over the recorded interval.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @param lever_arm_rw_m_per_sqrt_s Nonnegative lever-arm random-walk density.
 * @param dt_s Nonnegative interval duration in seconds.
 * @return Process covariance with optional lever-arm random walk, or nullopt if invalid.
 */
std::optional<Eigen::MatrixXd> compose_rts_process_covariance(
    const InsErrorCovariance& q_d_15,
    int state_dimension,
    double lever_arm_rw_m_per_sqrt_s,
    double dt_s) noexcept {
    if (!valid_rts_state_dimension(state_dimension) || !q_d_15.allFinite() ||
        !std::isfinite(lever_arm_rw_m_per_sqrt_s) || lever_arm_rw_m_per_sqrt_s < 0.0 ||
        !std::isfinite(dt_s) || dt_s < 0.0) {
        return std::nullopt;
    }
    Eigen::MatrixXd process = Eigen::MatrixXd::Zero(state_dimension, state_dimension);
    process.topLeftCorner<kInsErrorStateDimension, kInsErrorStateDimension>() = q_d_15;
    if (state_dimension == kRtsLeverArmStateDimension && lever_arm_rw_m_per_sqrt_s > 0.0) {
        const double variance = lever_arm_rw_m_per_sqrt_s * lever_arm_rw_m_per_sqrt_s * dt_s;
        if (!std::isfinite(variance)) {
            return std::nullopt;
        }
        for (int i = 0; i < kLeverArmStateDimension; ++i) {
            process(kInsErrorStateDimension + i, kInsErrorStateDimension + i) = variance;
        }
    }
    return process;
}

/**
 * @brief Inject a persistent-state tangent correction into a nominal pose and lever arm.
 * @param state Nominal ECEF NavState.
 * @param lever_arm_body_m Nominal body-frame lever arm in metres.
 * @param delta Tangent correction of size 15 or 18.
 * @param injected_state Output injected NavState.
 * @param injected_lever_arm_body_m Output injected lever arm.
 * @return True if the correction, injection and resulting state are valid.
 */
bool inject_rts_correction(
    const NavState& state,
    const Eigen::Vector3d& lever_arm_body_m,
    const Eigen::VectorXd& delta,
    NavState& injected_state,
    Eigen::Vector3d& injected_lever_arm_body_m) noexcept {
    const int dim = static_cast<int>(delta.size());
    if (!valid_rts_state_dimension(dim) || !delta.allFinite() || !lever_arm_body_m.allFinite()) {
        return false;
    }
    const auto injected = safe_nav_boxplus(state, delta.head<kInsErrorStateDimension>());
    if (!injected) {
        return false;
    }
    Eigen::Vector3d lever = lever_arm_body_m;
    if (dim == kRtsLeverArmStateDimension) {
        lever += delta.segment<3>(kInsErrorStateDimension);
        if (!lever.allFinite()) {
            return false;
        }
    }
    injected_state = *injected;
    injected_lever_arm_body_m = lever;
    return true;
}

/**
 * @brief Compute the persistent-state tangent difference target minus reference.
 * @param target_state Target NavState.
 * @param target_lever_arm_body_m Target body-frame lever arm in metres.
 * @param reference_state Reference NavState defining the attitude tangent.
 * @param reference_lever_arm_body_m Reference body-frame lever arm in metres.
 * @param state_dimension Persistent filter dimension, 15 or 18.
 * @return Tangent difference, or nullopt if any input is invalid.
 */
std::optional<Eigen::VectorXd> rts_boxminus(
    const NavState& target_state,
    const Eigen::Vector3d& target_lever_arm_body_m,
    const NavState& reference_state,
    const Eigen::Vector3d& reference_lever_arm_body_m,
    int state_dimension) noexcept {
    if (!valid_rts_state_dimension(state_dimension) || !target_lever_arm_body_m.allFinite() ||
        !reference_lever_arm_body_m.allFinite()) {
        return std::nullopt;
    }
    const auto delta15 = safe_nav_boxminus(target_state, reference_state);
    if (!delta15) {
        return std::nullopt;
    }
    Eigen::VectorXd delta = Eigen::VectorXd::Zero(state_dimension);
    delta.head<kInsErrorStateDimension>() = *delta15;
    if (state_dimension == kRtsLeverArmStateDimension) {
        delta.segment<3>(kInsErrorStateDimension) =
            target_lever_arm_body_m - reference_lever_arm_body_m;
    }
    return delta;
}

/**
 * @brief Build the SO(3) reset Jacobian for a persistent-state injection.
 * @param injected_error Tangent correction of size 15 or 18.
 * @return Identity with right Jacobian on the body-attitude block, or nullopt if invalid.
 */
std::optional<Eigen::MatrixXd> rts_reset_jacobian(const Eigen::VectorXd& injected_error) noexcept {
    const int dim = static_cast<int>(injected_error.size());
    if (!valid_rts_state_dimension(dim) || !injected_error.allFinite()) {
        return std::nullopt;
    }
    const auto jacobian = safe_right_jacobian(injected_error.segment<3>(6));
    if (!jacobian) {
        return std::nullopt;
    }
    Eigen::MatrixXd reset = Eigen::MatrixXd::Identity(dim, dim);
    reset.block<3, 3>(6, 6) = *jacobian;
    return reset;
}

/**
 * @brief Transport a covariance from a corrected tangent back to the pre-injection tangent.
 * @param covariance Covariance in the post-reset tangent of the injected state.
 * @param injected_error Injection that produced that tangent, size 15 or 18.
 * @return Covariance expressed in the reference tangent, or nullopt if the map is invalid.
 */
std::optional<Eigen::MatrixXd> transport_covariance_to_reference_tangent(
    const Eigen::MatrixXd& covariance,
    const Eigen::VectorXd& injected_error) noexcept {
    const int dim = static_cast<int>(injected_error.size());
    if (!valid_covariance(covariance, dim)) {
        return std::nullopt;
    }
    const auto reset = rts_reset_jacobian(injected_error);
    if (!reset) {
        return std::nullopt;
    }
    const auto inverse_attitude = invert_right_jacobian(reset->block<3, 3>(6, 6));
    if (!inverse_attitude) {
        return std::nullopt;
    }
    Eigen::MatrixXd inverse_reset = Eigen::MatrixXd::Identity(dim, dim);
    inverse_reset.block<3, 3>(6, 6) = *inverse_attitude;
    const Eigen::MatrixXd transported =
        symmetrize(inverse_reset * covariance * inverse_reset.transpose());
    if (!transported.allFinite()) {
        return std::nullopt;
    }
    return transported;
}

/**
 * @brief Check Loewner contraction of a smoothed covariance against the filtered covariance.
 * @param filtered_epoch Recorded filtered epoch.
 * @param smoothed_epoch Smoothed epoch at the same time.
 * @param tolerance Nonnegative eigenvalue tolerance after tangent transport.
 * @return True if P_filtered - P_smoothed is PSD in the filtered tangent, or nullopt if invalid.
 */
std::optional<bool> smoothed_covariance_contracts(
    const FilterHistoryEpoch& filtered_epoch,
    const SmoothedEpoch& smoothed_epoch,
    double tolerance) noexcept {
    if (!std::isfinite(tolerance) || tolerance < 0.0 || !filtered_epoch.has_filtered_update) {
        return std::nullopt;
    }
    const int dim = static_cast<int>(filtered_epoch.filtered_covariance.rows());
    if (!valid_covariance(filtered_epoch.filtered_covariance, dim) ||
        !valid_covariance(smoothed_epoch.covariance, dim) ||
        filtered_epoch.time != smoothed_epoch.time) {
        return std::nullopt;
    }
    const auto injection = rts_boxminus(
        smoothed_epoch.state,
        smoothed_epoch.lever_arm_body_m,
        filtered_epoch.filtered_state,
        filtered_epoch.filtered_lever_arm_body_m,
        dim);
    if (!injection) {
        return std::nullopt;
    }
    const auto smoothed_in_filtered =
        transport_covariance_to_reference_tangent(smoothed_epoch.covariance, *injection);
    if (!smoothed_in_filtered) {
        return std::nullopt;
    }
    const Eigen::MatrixXd delta =
        symmetrize(filtered_epoch.filtered_covariance - *smoothed_in_filtered);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(delta, Eigen::EigenvaluesOnly);
    if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite()) {
        return std::nullopt;
    }
    return solver.eigenvalues().minCoeff() >= -tolerance;
}

/**
 * @brief Discard every recorded epoch.
 */
void MnemosyneFilterHistory::clear() noexcept {
    epochs_.clear();
    state_dimension_ = 0;
}

bool MnemosyneFilterHistory::empty() const noexcept {
    return epochs_.empty();
}

int MnemosyneFilterHistory::state_dimension() const noexcept {
    return state_dimension_;
}

std::size_t MnemosyneFilterHistory::size() const noexcept {
    return epochs_.size();
}

const std::vector<FilterHistoryEpoch>& MnemosyneFilterHistory::epochs() const noexcept {
    return epochs_;
}

/**
 * @brief Start a history from an initialized filter with no active TDCP clone.
 * @param eskf Initialized loosely coupled ESKF.
 * @return True if the snapshot is a valid persistent-state epoch.
 */
bool MnemosyneFilterHistory::record_initialized_filter(const LooselyCoupledEskf& eskf) noexcept {
    FilterHistoryEpoch epoch{};
    if (!snapshot_persistent_filter(eskf, epoch)) {
        return false;
    }
    epochs_.clear();
    epochs_.push_back(std::move(epoch));
    state_dimension_ = eskf.base_state_dimension();
    return true;
}

/**
 * @brief Record the predicted state after propagating to a later epoch.
 * @param eskf Filter after a successful propagate_to or propagate_step sequence.
 * @param propagation Composite transition, process covariance and duration of that propagation.
 * @return True if the prediction continues the previous filtered epoch.
 */
bool MnemosyneFilterHistory::record_prediction(
    const LooselyCoupledEskf& eskf,
    const EskfPropagationResult& propagation) noexcept {
    if (epochs_.empty() || !epochs_.back().has_filtered_update || !eskf.initialized() ||
        propagation.status != EskfPropagationStatus::Success) {
        return false;
    }
    if (eskf.base_state_dimension() != state_dimension_ ||
        eskf.current_time() <= epochs_.back().time) {
        return false;
    }
    const auto transition = compose_rts_transition(propagation.phi_15, state_dimension_);
    const auto process = compose_rts_process_covariance(
        propagation.q_d_15,
        state_dimension_,
        eskf.policy().estimate_lever_arm ? eskf.policy().lever_arm_rw_m_per_sqrt_s : 0.0,
        propagation.total_dt_s);
    if (!transition || !process) {
        return false;
    }

    FilterHistoryEpoch epoch{};
    epoch.time = eskf.current_time();
    epoch.predicted_state = eskf.state();
    epoch.predicted_lever_arm_body_m = eskf.lever_arm_body_m();
    if (!snapshot_persistent_covariance(eskf, epoch.predicted_covariance)) {
        return false;
    }
    epoch.transition = *transition;
    epoch.process_covariance = *process;
    epoch.has_filtered_update = false;
    if (!valid_history_epoch(epoch, state_dimension_, false, true)) {
        return false;
    }
    epochs_.push_back(std::move(epoch));
    return true;
}

/**
 * @brief Record the filtered state after all updates at the current epoch.
 * @param eskf Filter after updates, with any TDCP clone already marginalized.
 * @return True if the snapshot matches the pending predicted epoch.
 */
bool MnemosyneFilterHistory::record_filtered_update(const LooselyCoupledEskf& eskf) noexcept {
    if (epochs_.empty() || epochs_.back().has_filtered_update || !eskf.initialized() ||
        eskf.has_tdcp_clone() || eskf.base_state_dimension() != state_dimension_) {
        return false;
    }
    if (eskf.current_time() != epochs_.back().time) {
        return false;
    }
    FilterHistoryEpoch snapshot{};
    if (!snapshot_persistent_filter(eskf, snapshot)) {
        return false;
    }
    epochs_.back().filtered_state = snapshot.filtered_state;
    epochs_.back().filtered_lever_arm_body_m = snapshot.filtered_lever_arm_body_m;
    epochs_.back().filtered_covariance = snapshot.filtered_covariance;
    epochs_.back().has_filtered_update = true;
    return true;
}

/**
 * @brief Append a fully populated epoch, used by tests and custom recorders.
 * @param epoch Candidate history epoch.
 * @return True if the epoch is consistent with the history recorded so far.
 */
bool MnemosyneFilterHistory::append_epoch(const FilterHistoryEpoch& epoch) noexcept {
    const bool first = epochs_.empty();
    if (!valid_history_epoch(epoch, first ? 0 : state_dimension_, true, !first)) {
        return false;
    }
    if (!first && epoch.time <= epochs_.back().time) {
        return false;
    }
    if (first) {
        state_dimension_ = static_cast<int>(epoch.predicted_covariance.rows());
    }
    epochs_.push_back(epoch);
    return true;
}

/**
 * @brief Run the backward RTS recursion on a complete recorded history.
 * @param history Mnemosyne history whose every epoch has a filtered update.
 * @return Smoothed trajectory, or an explicit failure status.
 * @see Mathematical Reference Sections 8 and 9.6.
 */
RtsSmootherResult PenelopeRtsSmoother::smooth(
    const MnemosyneFilterHistory& history) const noexcept {
    RtsSmootherResult result{};
    if (history.empty()) {
        result.status = RtsSmootherStatus::EmptyHistory;
        return result;
    }
    const int dim = history.state_dimension();
    const auto& epochs = history.epochs();
    if (!valid_rts_state_dimension(dim)) {
        result.status = RtsSmootherStatus::InvalidHistory;
        return result;
    }
    for (std::size_t i = 0; i < epochs.size(); ++i) {
        if (!valid_history_epoch(epochs[i], dim, true, i > 0)) {
            result.status = RtsSmootherStatus::InvalidHistory;
            return result;
        }
    }

    result.epochs.resize(epochs.size());
    const FilterHistoryEpoch& last = epochs.back();
    result.epochs.back().time = last.time;
    result.epochs.back().state = last.filtered_state;
    result.epochs.back().lever_arm_body_m = last.filtered_lever_arm_body_m;
    result.epochs.back().covariance = last.filtered_covariance;

    for (std::size_t reverse = epochs.size() - 1; reverse > 0; --reverse) {
        const std::size_t k = reverse - 1;
        const FilterHistoryEpoch& current = epochs[k];
        const FilterHistoryEpoch& next = epochs[k + 1];
        const SmoothedEpoch& next_smooth = result.epochs[k + 1];

        const auto next_from_predicted = rts_boxminus(
            next_smooth.state,
            next_smooth.lever_arm_body_m,
            next.predicted_state,
            next.predicted_lever_arm_body_m,
            dim);
        if (!next_from_predicted) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }
        const auto smooth_from_filtered = rts_boxminus(
            next_smooth.state,
            next_smooth.lever_arm_body_m,
            next.filtered_state,
            next.filtered_lever_arm_body_m,
            dim);
        const auto filtered_from_predicted = rts_boxminus(
            next.filtered_state,
            next.filtered_lever_arm_body_m,
            next.predicted_state,
            next.predicted_lever_arm_body_m,
            dim);
        if (!smooth_from_filtered || !filtered_from_predicted) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }
        const auto next_smooth_in_filtered = transport_covariance_to_reference_tangent(
            next_smooth.covariance, *smooth_from_filtered);
        if (!next_smooth_in_filtered) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }
        const auto next_smooth_in_predicted = transport_covariance_to_reference_tangent(
            *next_smooth_in_filtered, *filtered_from_predicted);
        if (!next_smooth_in_predicted) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }

        Eigen::LDLT<Eigen::MatrixXd> ldlt(next.predicted_covariance);
        if (ldlt.info() != Eigen::Success || !ldlt.isPositive()) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }

        const Eigen::MatrixXd cross =
            current.filtered_covariance * next.transition.transpose();
        const Eigen::MatrixXd gain = ldlt.solve(cross.transpose()).transpose();
        if (!gain.allFinite() || gain.rows() != dim || gain.cols() != dim) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }

        const Eigen::VectorXd correction = gain * (*next_from_predicted);
        if (!correction.allFinite()) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }

        SmoothedEpoch smoothed{};
        smoothed.time = current.time;
        if (!inject_rts_correction(
                current.filtered_state,
                current.filtered_lever_arm_body_m,
                correction,
                smoothed.state,
                smoothed.lever_arm_body_m)) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }

        const Eigen::MatrixXd covariance_predicted_tangent = symmetrize(
            current.filtered_covariance +
            gain * (*next_smooth_in_predicted - next.predicted_covariance) * gain.transpose());
        const auto reset = rts_reset_jacobian(correction);
        if (!reset || !covariance_predicted_tangent.allFinite()) {
            result.status = RtsSmootherStatus::NumericalFailure;
            result.epochs.clear();
            return result;
        }
        smoothed.covariance =
            symmetrize((*reset) * covariance_predicted_tangent * reset->transpose());
        if (!valid_covariance(smoothed.covariance, dim)) {
            result.status = RtsSmootherStatus::CovarianceFailure;
            result.epochs.clear();
            return result;
        }
        result.epochs[k] = std::move(smoothed);
    }

    result.status = RtsSmootherStatus::Success;
    return result;
}

}
