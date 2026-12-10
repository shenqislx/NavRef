#include "navref/estimation/wls.hpp"

#include <Eigen/SVD>
#include <Eigen/Cholesky>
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

/** @brief Factor a full measurement covariance via scaled Cholesky.
 * @param covariance Finite symmetric positive-definite measurement covariance.
 * @return Lower triangular factor L with covariance approximately L L^T, or absence.
 * @note Normalize by marginal standard deviations before testing symmetry and SPD.
 * Only roundoff-scale asymmetry is averaged. No jitter, clipping or pseudo-inverse.
 */
std::optional<Eigen::MatrixXd> measurement_covariance_factor(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance) {
    if(covariance.rows()==0 || covariance.rows()!=covariance.cols() || !covariance.allFinite() ||
       (covariance.diagonal().array()<=0.0).any()) return std::nullopt;
    const Eigen::VectorXd sigma=covariance.diagonal().cwiseSqrt();
    Eigen::MatrixXd C=(covariance.array().colwise()/sigma.array()).matrix();
    C=(C.array().rowwise()/sigma.transpose().array()).matrix();
    if(!C.allFinite() || (C-C.transpose()).cwiseAbs().maxCoeff()>
       64*std::numeric_limits<double>::epsilon()) return std::nullopt;
    C=(0.5*C+0.5*C.transpose()).eval();
    Eigen::LLT<Eigen::MatrixXd> llt(C);
    if(llt.info()!=Eigen::Success) return std::nullopt;
    const Eigen::MatrixXd lower=llt.matrixL();
    const Eigen::MatrixXd L=sigma.asDiagonal()*lower;
    if(!L.allFinite() || (L.diagonal().array()<=0.0).any()) return std::nullopt;
    return L;
}

/** @brief Solve WLS with correlated measurement noise via Cholesky whitening and SVD.
 * @param H Prediction Jacobian. @param residual Observed minus predicted.
 * @param covariance Absolute SPD measurement covariance in row order.
 * @param policy Rank and conditioning limits. @return WLS result or explicit failure.
 */
WlsResult solve_wls_covariance(const Eigen::Ref<const Eigen::MatrixXd>& H,
    const Eigen::Ref<const Eigen::VectorXd>& residual,
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,const WlsPolicy& policy) {
    WlsResult result;
    if(H.rows()==0 || H.cols()==0 || H.rows()!=residual.size() ||
       !H.allFinite() || !residual.allFinite()) return result;
    if(covariance.rows()!=H.rows() || covariance.cols()!=H.rows()) {
        result.status=WlsStatus::InvalidCovariance;return result;
    }
    const auto L=measurement_covariance_factor(covariance);
    if(!L) {result.status=WlsStatus::InvalidCovariance;return result;}
    const Eigen::MatrixXd A=L->triangularView<Eigen::Lower>().solve(H);
    const Eigen::VectorXd y=L->triangularView<Eigen::Lower>().solve(residual);
    if(!A.allFinite() || !y.allFinite()) {result.status=WlsStatus::NumericalFailure;return result;}
    const Eigen::VectorXd ones=Eigen::VectorXd::Ones(H.rows());
    return solve_wls(A,y,ones,policy);
}

}
