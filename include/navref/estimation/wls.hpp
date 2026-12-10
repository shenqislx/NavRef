#pragma once

#include <Eigen/Core>
#include <cstddef>
#include <optional>
#include <vector>

namespace navref::estimation {

enum class WlsStatus { Success, InvalidInput, RankDeficient, IllConditioned, NumericalFailure, InvalidCovariance };

struct CovariancePolicy {
    double symmetry_tolerance{64.0*2.2204460492503131e-16};
    double relative_eigenvalue_tolerance{1e-12};
    double max_condition_number{1e12};
};

struct WlsPolicy {
    double relative_rank_tolerance{1e-12};
    double max_condition_number{1e8};
    CovariancePolicy measurement_covariance;
};

/** @brief Validate rank and conditioning limits before any state mutation.
 * @note Covariance policy is independently validated by covariance-aware callers. */
[[nodiscard]] bool valid_wls_policy(const WlsPolicy& policy) noexcept;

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

/* Connected components of the exact nonzero covariance pattern; original row
 * order is retained in all whitened outputs. Each block stores its lower factor. */
struct CovarianceBlock {
    std::vector<Eigen::Index> rows;
    Eigen::MatrixXd lower;
};

class MeasurementWhitening {
public:
    [[nodiscard]] std::size_t block_count() const noexcept {return blocks.size();}
    [[nodiscard]] double condition_number() const noexcept {return correlation_condition_number;}
    [[nodiscard]] std::optional<Eigen::MatrixXd> apply_matrix(
        const Eigen::Ref<const Eigen::MatrixXd>& values) const;
    [[nodiscard]] std::optional<Eigen::VectorXd> apply_vector(
        const Eigen::Ref<const Eigen::VectorXd>& values) const;
    [[nodiscard]] Eigen::MatrixXd dense_factor() const;
private:
    friend std::optional<MeasurementWhitening> make_measurement_whitening(
        const Eigen::Ref<const Eigen::MatrixXd>&,const CovariancePolicy&);
    explicit MeasurementWhitening(Eigen::Index n):size(n) {}
    Eigen::Index size;
    std::vector<CovarianceBlock> blocks;
    double correlation_condition_number{1.0};
};

[[nodiscard]] bool valid_covariance_policy(const CovariancePolicy& policy) noexcept;
[[nodiscard]] std::optional<MeasurementWhitening> make_measurement_whitening(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance, const CovariancePolicy& policy = {});
[[nodiscard]] std::optional<Eigen::MatrixXd> measurement_covariance_factor(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance, const CovariancePolicy& policy = {});

[[nodiscard]] WlsResult solve_wls_covariance(const Eigen::Ref<const Eigen::MatrixXd>& H,
    const Eigen::Ref<const Eigen::VectorXd>& residual,
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,
    const WlsPolicy& policy = {});

}
