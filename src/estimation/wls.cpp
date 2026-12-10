#include "navref/estimation/wls.hpp"

#include <Eigen/SVD>
#include <Eigen/Eigenvalues>
#include <limits>
#include <cmath>

namespace navref::estimation {

/** @brief Solve a whitened linear least squares problem by thin SVD.
 * @param H Prediction Jacobian, with rows in measurement units.
 * @param residual Observed minus predicted measurement.
 * @param sigma Positive absolute independent measurement standard deviations.
 * @param policy Relative singular-value rank and conditioning limits.
 * @return Increment, unscaled conditional covariance and rank diagnostics, or failure.
 * @note State columns must have commensurate scaling for the condition limit to be meaningful.
 * @see docs/mathematical-reference.md, Phase 1.6.
 */
WlsResult solve_wls(const Eigen::Ref<const Eigen::MatrixXd>& H,
    const Eigen::Ref<const Eigen::VectorXd>& residual,
    const Eigen::Ref<const Eigen::VectorXd>& sigma,const WlsPolicy& policy) {
    WlsResult result;
    if(H.rows()==0 || H.cols()==0 || H.rows()!=residual.size() ||
       H.rows()!=sigma.size() || !H.allFinite() || !residual.allFinite() ||
       !sigma.allFinite() || (sigma.array()<=0.0).any() ||
       !std::isfinite(policy.relative_rank_tolerance) ||
       policy.relative_rank_tolerance<=0.0 || policy.relative_rank_tolerance>=1.0 ||
       !std::isfinite(policy.max_condition_number) || policy.max_condition_number<1.0)
        return result;
    const Eigen::MatrixXd A=(H.array().colwise()/sigma.array()).matrix();
    const Eigen::VectorXd y=residual.cwiseQuotient(sigma);
    result.status=WlsStatus::NumericalFailure;
    if(!A.allFinite() || !y.allFinite()) return result;
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(A,Eigen::ComputeThinU|Eigen::ComputeThinV);
    if(svd.info()!=Eigen::Success || !svd.singularValues().allFinite()) return result;
    svd.setThreshold(policy.relative_rank_tolerance);
    result.rank=svd.rank();
    result.singular_values=svd.singularValues();
    if(H.rows()>=H.cols()) result.weakest_state_direction=svd.matrixV().col(H.cols()-1);
    if(result.rank!=H.cols()) {
        result.status=WlsStatus::RankDeficient;
        return result;
    }
    const auto& singular=svd.singularValues();
    const double condition=singular(0)/singular(singular.size()-1);
    if(!std::isfinite(condition)) return result;
    result.condition_number=condition;
    if(condition>policy.max_condition_number) {
        result.status=WlsStatus::IllConditioned;
        return result;
    }
    const Eigen::VectorXd increment=svd.solve(y);
    const Eigen::VectorXd inverse=singular.cwiseInverse();
    const Eigen::MatrixXd factor=svd.matrixV()*inverse.asDiagonal();
    const Eigen::MatrixXd covariance=factor*factor.transpose();
    if(!increment.allFinite() || !covariance.allFinite() ||
       (covariance.diagonal().array()<=0.0).any()) return result;
    const Eigen::MatrixXd scaled=covariance/covariance.cwiseAbs().maxCoeff();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(scaled,Eigen::EigenvaluesOnly);
    if(eigen.info()!=Eigen::Success || !eigen.eigenvalues().allFinite() ||
       eigen.eigenvalues().minCoeff()<=0.0) return result;
    result.covariance_factor=factor;
    result.status=WlsStatus::Success;
    result.increment=increment;
    result.covariance=covariance;
    return result;
}

}
