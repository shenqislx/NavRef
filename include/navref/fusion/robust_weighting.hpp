#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace navref::fusion {

enum class RobustWeighting { None, Huber };

struct RobustWeightingPolicy {
    RobustWeighting method{RobustWeighting::None};
    /* Dimensionless normalized residual threshold k = |r| / sigma. */
    double huber_threshold{2.5};
    std::size_t max_iterations{8};
    double step_tolerance{1e-4};
    /* Lower weight floor preventing singular normal equations under extreme outliers. */
    double min_weight{1e-4};
};

/**
 * @brief Validate a robust IRLS weighting configuration.
 * @param policy Robust weighting policy.
 * @return True if method, threshold, iteration bound, tolerance and weight floor are valid.
 */
[[nodiscard]] inline bool valid_robust_weighting_policy(
    const RobustWeightingPolicy& policy) noexcept {
    if (policy.method != RobustWeighting::None && policy.method != RobustWeighting::Huber) {
        return false;
    }
    if (policy.method == RobustWeighting::None) {
        return true;
    }
    return std::isfinite(policy.huber_threshold) && policy.huber_threshold > 0.0 &&
           policy.max_iterations > 0 && policy.max_iterations <= 50 &&
           std::isfinite(policy.step_tolerance) && policy.step_tolerance > 0.0 &&
           std::isfinite(policy.min_weight) && policy.min_weight > 0.0 &&
           policy.min_weight <= 1.0;
}

/**
 * @brief Compute the continuous Huber IRLS weight for one normalized residual.
 * @param normalized_residual Absolute residual divided by prior sigma, |r| / sigma.
 * @param threshold Positive Huber transition threshold k.
 * @param min_weight Positive lower bound in (0, 1].
 * @return Weight in [min_weight, 1.0], continuous across normalized_residual == threshold;
 * nonfinite inputs return min_weight.
 */
[[nodiscard]] inline double huber_weight(
    double normalized_residual, double threshold, double min_weight) noexcept {
    const double u = std::abs(normalized_residual);
    if (!std::isfinite(u)) {
        return min_weight;
    }
    if (u <= threshold) {
        return 1.0;
    }
    return std::max(min_weight, threshold / u);
}

}
