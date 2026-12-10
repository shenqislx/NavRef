#pragma once

#include <Eigen/Core>
#include <optional>

namespace navref::estimation {

enum class WlsStatus { Success, InvalidInput, RankDeficient, IllConditioned, NumericalFailure };

struct WlsPolicy {
    double relative_rank_tolerance{1e-12};
    double max_condition_number{1e8};
};

struct WlsResult {
    WlsStatus status{WlsStatus::InvalidInput};
    Eigen::Index rank{0};
    std::optional<double> condition_number;
    std::optional<Eigen::VectorXd> increment;
    std::optional<Eigen::MatrixXd> covariance;
    Eigen::VectorXd singular_values;
    std::optional<Eigen::VectorXd> weakest_state_direction;
    std::optional<Eigen::MatrixXd> covariance_factor;
};

/* Independent, absolute measurement standard deviations; no residual scaling,
 * normal equations, regularization, or implicit prior. */
[[nodiscard]] WlsResult solve_wls(const Eigen::Ref<const Eigen::MatrixXd>& H,
    const Eigen::Ref<const Eigen::VectorXd>& residual,
    const Eigen::Ref<const Eigen::VectorXd>& sigma,
    const WlsPolicy& policy = {});

}
