#include "navref/estimation/wls.hpp"

#include <Eigen/SVD>
#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <limits>
#include <cmath>
#include <algorithm>
#include <numeric>

namespace navref::estimation {

/** @brief Check numerical rank and design conditioning policy. @param p Policy. @return Validity. */
bool valid_wls_policy(const WlsPolicy& p) noexcept {
    return std::isfinite(p.relative_rank_tolerance) && p.relative_rank_tolerance>0.0 &&
        p.relative_rank_tolerance<1.0 && std::isfinite(p.max_condition_number) &&
        p.max_condition_number>=1.0;
}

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
       !valid_wls_policy(policy))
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

/** @brief Validate numerical covariance gates. @param p Gate policy. @return Validity. */
bool valid_covariance_policy(const CovariancePolicy& p) noexcept {
    return std::isfinite(p.symmetry_tolerance) && p.symmetry_tolerance>=0 &&
        p.symmetry_tolerance<1 && std::isfinite(p.relative_eigenvalue_tolerance) &&
        p.relative_eigenvalue_tolerance>0 && p.relative_eigenvalue_tolerance<1 &&
        std::isfinite(p.max_condition_number) && p.max_condition_number>=1;
}

/** @brief Build block Cholesky whitening in normalized correlation coordinates.
 * @param covariance Absolute covariance in original row order.
 * @param policy Symmetry, relative eigenvalue and condition gates.
 * @return Immutable-by-convention factor or absence; no regularization.
 * @note Exact structural zeros identify connected components, including
 * noncontiguous rows. The eigenvalue gates apply globally across all blocks.
 */
std::optional<MeasurementWhitening> make_measurement_whitening(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,const CovariancePolicy& policy) {
    const auto n=covariance.rows();
    if(!valid_covariance_policy(policy) || n==0 || n!=covariance.cols() ||
       !covariance.allFinite() || (covariance.diagonal().array()<=0.0).any()) return std::nullopt;
    const Eigen::VectorXd sigma=covariance.diagonal().cwiseSqrt();
    Eigen::MatrixXd C=(covariance.array().colwise()/sigma.array()).matrix();
    C=(C.array().rowwise()/sigma.transpose().array()).matrix();
    if(!C.allFinite() || (C-C.transpose()).cwiseAbs().maxCoeff()>policy.symmetry_tolerance)
        return std::nullopt;
    C=(0.5*C+0.5*C.transpose()).eval();
    C.diagonal().setOnes();
    std::vector<bool> seen(static_cast<std::size_t>(n),false);
    MeasurementWhitening out(n);
    double lo=std::numeric_limits<double>::infinity(),hi=0;
    for(Eigen::Index i=0;i<n;++i) {
        if(seen[static_cast<std::size_t>(i)]) continue;
        std::vector<Eigen::Index> rows{i};
        seen[static_cast<std::size_t>(i)]=true;
        for(std::size_t k=0;k<rows.size();++k) {
            for(Eigen::Index j=0;j<n;++j) {
                if(!seen[static_cast<std::size_t>(j)] &&
                   (covariance(rows[k],j)!=0.0 || covariance(j,rows[k])!=0.0)) {
                    seen[static_cast<std::size_t>(j)]=true;rows.push_back(j);
                }
            }
        }
        std::sort(rows.begin(),rows.end());
        const auto m=static_cast<Eigen::Index>(rows.size());
        Eigen::MatrixXd L(m,m);
        if(m==1) {
            L(0,0)=sigma(rows[0]);lo=std::min(lo,1.0);hi=std::max(hi,1.0);
        } else {
            Eigen::MatrixXd block(m,m);
            Eigen::VectorXd scales(m);
            for(Eigen::Index r=0;r<m;++r) {
                scales(r)=sigma(rows[static_cast<std::size_t>(r)]);
                for(Eigen::Index c=0;c<m;++c)
                    block(r,c)=C(rows[static_cast<std::size_t>(r)],rows[static_cast<std::size_t>(c)]);
            }
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(block,Eigen::EigenvaluesOnly);
            if(eigen.info()!=Eigen::Success || !eigen.eigenvalues().allFinite() ||
               eigen.eigenvalues().minCoeff()<=0) return std::nullopt;
            lo=std::min(lo,eigen.eigenvalues().minCoeff());
            hi=std::max(hi,eigen.eigenvalues().maxCoeff());
            Eigen::LLT<Eigen::MatrixXd> llt(block);
            if(llt.info()!=Eigen::Success) return std::nullopt;
            const Eigen::MatrixXd lower=llt.matrixL();
            L=scales.asDiagonal()*lower;
        }
        if(!L.allFinite() || (L.diagonal().array()<=0).any()) return std::nullopt;
        out.blocks.push_back({std::move(rows),std::move(L)});
    }
    if(!(lo>policy.relative_eigenvalue_tolerance*hi) || !std::isfinite(hi/lo) ||
       hi/lo>policy.max_condition_number) return std::nullopt;
    out.correlation_condition_number=hi/lo;
    return out;
}

/** @brief Apply each triangular factor and scatter back to original rows.
 * @param values Matrix with measurement rows. @return Whitened matrix or absence. */
std::optional<Eigen::MatrixXd> MeasurementWhitening::apply_matrix(
    const Eigen::Ref<const Eigen::MatrixXd>& values) const {
    if(values.rows()!=size || !values.allFinite()) return std::nullopt;
    Eigen::MatrixXd out(values.rows(),values.cols());
    for(const auto& b:blocks) {
        const auto m=static_cast<Eigen::Index>(b.rows.size());
        if(m==1) {out.row(b.rows[0])=values.row(b.rows[0])/b.lower(0,0);continue;}
        Eigen::MatrixXd local(m,values.cols());
        for(Eigen::Index i=0;i<m;++i) local.row(i)=values.row(b.rows[static_cast<std::size_t>(i)]);
        local=b.lower.triangularView<Eigen::Lower>().solve(local).eval();
        for(Eigen::Index i=0;i<m;++i) out.row(b.rows[static_cast<std::size_t>(i)])=local.row(i);
    }
    if(!out.allFinite()) return std::nullopt;
    return out;
}

/** @brief Whiten a measurement vector. @param values Residual. @return Whitened residual. */
std::optional<Eigen::VectorXd> MeasurementWhitening::apply_vector(
    const Eigen::Ref<const Eigen::VectorXd>& values) const {
    const Eigen::MatrixXd matrix=values;
    const auto whitened=apply_matrix(matrix);
    if(!whitened) return std::nullopt;
    return Eigen::VectorXd(whitened->col(0));
}

/** @brief Reconstruct a lower factor in original row order. @return Dense lower factor. */
Eigen::MatrixXd MeasurementWhitening::dense_factor() const {
    Eigen::MatrixXd L=Eigen::MatrixXd::Zero(size,size);
    for(const auto& b:blocks)
        for(std::size_t i=0;i<b.rows.size();++i)
            for(std::size_t j=0;j<=i;++j) L(b.rows[i],b.rows[j])=b.lower(i,j);
    return L;
}

/** @brief Compatibility factor API. @param covariance Absolute covariance.
 * @param policy Numerical gates. @return Dense lower factor or absence. */
std::optional<Eigen::MatrixXd> measurement_covariance_factor(
    const Eigen::Ref<const Eigen::MatrixXd>& covariance,const CovariancePolicy& policy) {
    const auto factor=make_measurement_whitening(covariance,policy);
    if(!factor) return std::nullopt;
    return factor->dense_factor();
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
       !H.allFinite() || !residual.allFinite() || !valid_wls_policy(policy)) return result;
    if(covariance.rows()!=H.rows() || covariance.cols()!=H.rows()) {
        result.status=WlsStatus::InvalidCovariance;return result;
    }
    if(!valid_covariance_policy(policy.measurement_covariance)) return result;
    const auto L=make_measurement_whitening(covariance,policy.measurement_covariance);
    if(!L) {result.status=WlsStatus::InvalidCovariance;return result;}
    const auto A=L->apply_matrix(H);
    const auto y=L->apply_vector(residual);
    if(!A || !y) {result.status=WlsStatus::NumericalFailure;return result;}
    const Eigen::VectorXd ones=Eigen::VectorXd::Ones(H.rows());
    return solve_wls(*A,*y,ones,policy);
}

}
