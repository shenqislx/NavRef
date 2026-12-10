#include "navref/fusion/spp.hpp"

#include <cmath>
#include <algorithm>
#include <limits>
#include <set>
#include <utility>

namespace navref::fusion {
namespace {

using namespace gnss;

struct Linearization {
    Eigen::MatrixXd H;
    Eigen::VectorXd residual;
    std::vector<SppRow> rows;
    double cost;
    bool frozen_path_jacobian{false};
};

/** @brief Test an explicit code correction and optional path gradient.
 * @param terms Caller-supplied terms. @return True when admissible. */
bool valid_terms(const SppPathTerms& terms) {
    const auto a=terms.corrections.code_availability;
    return (!terms.code_position_gradient || terms.code_position_gradient->allFinite()) &&
        (a==CorrectionAvailability::Applied || a==CorrectionAvailability::ExplicitlyNeglected ||
         a==CorrectionAvailability::NotRequired);
}

/** @brief Select the antenna coordinates in the locked mode.
 * @param antenna Frame-specific states. @param mode Product mode. @return Selected state. */
const AntennaKinematics& selected_antenna(const EpochAntennaKinematics& antenna,ProductMode mode) {
    return mode==ProductMode::Broadcast?*antenna.broadcast:*antenna.precise;
}

/** @brief Perturb only the selected position in its declared frame.
 * @param antenna Original frame-specific states. @param mode Locked mode.
 * @param delta ECEF position increment in metres. @return Updated state. */
EpochAntennaKinematics displaced(EpochAntennaKinematics antenna,ProductMode mode,
                                const Eigen::Vector3d& delta) {
    auto& selected=mode==ProductMode::Broadcast?antenna.broadcast:antenna.precise;
    selected->position_ecef_m+=delta;
    return antenna;
}

/** @brief Assemble an immutable accepted row set with current path terms.
 * @param plan Locked product plan. @param indices Selected code link indices.
 * @param L Frozen lower covariance factor. @param clock Receiver clock in metres.
 * @param path Deterministic path evaluator. @return Linearization or unavailable model.
 * @note Path terms are recomputed; use supplied gradient or flag the frozen-path approximation.
 */
std::optional<Linearization> linearize(const EpochProductPlan& plan,
    const std::vector<std::size_t>& indices,const Eigen::MatrixXd& L,double clock,
    const SppPathEvaluator& path) {
    const auto n=static_cast<Eigen::Index>(indices.size());
    Linearization x{Eigen::MatrixXd(n,4),Eigen::VectorXd(n),{},0.0};
    for(Eigen::Index i=0;i<n;++i) {
        const auto& link=plan.links()[indices[static_cast<std::size_t>(i)]];
        const auto terms=path(link);
        if(!terms || !valid_terms(*terms)) return std::nullopt;
        const auto p=predict_epoch_link(link,{clock},terms->corrections,std::nullopt).pseudorange;
        if(p.status!=ObservationStatus::Success || !p.value || !p.value->jacobian.position)
            return std::nullopt;
        x.H.block<1,3>(i,0)=p.value->jacobian.position->transpose();
        if(terms->code_position_gradient) x.H.block<1,3>(i,0)+=terms->code_position_gradient->transpose();
        else x.frozen_path_jacobian=true;
        x.H(i,3)=p.value->jacobian.clock_bias;
        x.residual(i)=p.value->residual;
        x.rows.push_back({link.request.observation.satellite,link.request.observation.signal,
                          p.value->residual,L.row(i).stableNorm()});
    }
    x.H=L.triangularView<Eigen::Lower>().solve(x.H).eval();
    x.residual=L.triangularView<Eigen::Lower>().solve(x.residual).eval();
    x.cost=x.residual.squaredNorm();
    if(!std::isfinite(x.cost) || !x.H.allFinite() || !x.residual.allFinite()) return std::nullopt;
    return x;
}

/** @brief Map a numerical WLS outcome to an SPP status.
 * @param status Linear solver status. @return Navigation solver status. */
SppStatus map_status(estimation::WlsStatus status) {
    switch(status) {
    case estimation::WlsStatus::Success: return SppStatus::Success;
    case estimation::WlsStatus::RankDeficient: return SppStatus::RankDeficient;
    case estimation::WlsStatus::IllConditioned: return SppStatus::IllConditioned;
    case estimation::WlsStatus::InvalidInput: return SppStatus::InvalidInput;
    case estimation::WlsStatus::InvalidCovariance: return SppStatus::InvalidCovariance;
    case estimation::WlsStatus::NumericalFailure: return SppStatus::NumericalFailure;
    }
    return SppStatus::NumericalFailure;
}

}

/** @brief Estimate ECEF antenna position and GPS receiver clock from code observations.
 * @param selector Session-locked product selector, advanced once for this epoch.
 * @param reception Physical reception GPST.
 * @param available_at Broadcast information cutoff.
 * @param seed Caller-supplied approximate antenna state in the selected frame.
 * @param clock_seed_m Approximate receiver clock offset in metres.
 * @param requests Raw observations and independent health; only requested code is used.
 * @param path Explicit deterministic path evaluator.
 * @param noise Noise components, called only at initialization.
 * @param multicode True to retain multiple signals per satellite.
 * @param policy Iteration, convergence and numerical conditioning limits.
 * @return Solution and conditional covariance only on convergence; explicit diagnostics otherwise.
 * @note No state is transferred between calls. Distinct satellites and rank are checked.
 * @see docs/mathematical-reference.md, Phase 1.6.
 */
static SppResult solve_spp_impl(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,bool multicode,const SppPolicy& policy) {
    SppResult result;
    if(!path || !noise || !std::isfinite(clock_seed_m) || policy.max_iterations==0 ||
       policy.max_backtracks>30 || !std::isfinite(policy.position_tolerance_m) ||
       policy.position_tolerance_m<=0 || !std::isfinite(policy.clock_tolerance_m) ||
       policy.clock_tolerance_m<=0 || !std::isfinite(policy.wls.relative_rank_tolerance) ||
       policy.wls.relative_rank_tolerance<=0 || policy.wls.relative_rank_tolerance>=1 ||
       !std::isfinite(policy.wls.max_condition_number) || policy.wls.max_condition_number<1)
        return result;
    auto code_requests=requests;
    for(auto& r:code_requests) r.required={r.required.code,false,false};
    result.selection=selector.begin_epoch(reception,available_at,seed,code_requests);
    if(!result.selection->plan) {
        result.status=result.selection->status==EpochProductStatus::NoEligibleObservations?
            SppStatus::InsufficientCode:SppStatus::ProductSelectionFailed;
        return result;
    }
    auto plan=*result.selection->plan;
    const auto mode=plan.mode();
    std::vector<std::size_t> indices;
    std::vector<CodeNoiseTerms> noise_rows;
    std::set<SatelliteId> satellites;
    for(std::size_t i=0;i<plan.links().size();++i) {
        const auto& link=plan.links()[i];
        const auto& o=link.request.observation;
        const auto terms=path(link);
        if(!terms || !valid_terms(*terms)) {
            result.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::MissingPath,ObservationStatus::MissingPathCorrection});
            continue;
        }
        const auto p=predict_epoch_link(link,{clock_seed_m},terms->corrections,std::nullopt).pseudorange;
        if(p.status!=ObservationStatus::Success || !p.value || !p.value->jacobian.position) {
            result.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::PredictionFailure,p.status});
            continue;
        }
        auto report=noise(link);
        if(report.status==CodeNoiseStatus::Success &&
           (!report.terms || !(report.terms->satellite==o.satellite) ||
            report.terms->signal!=o.signal || !assemble_code_covariance({*report.terms}))) {
            report.status=CodeNoiseStatus::InvalidInput;
            report.terms.reset();
        }
        result.noise_diagnostics.push_back({o.satellite,o.signal,report});
        if(report.status!=CodeNoiseStatus::Success || !report.terms) {
            result.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::InvalidWeight,std::nullopt});
            continue;
        }
        if(!multicode && satellites.count(o.satellite)) {
            result.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::DuplicateSatellite,std::nullopt});
            continue;
        }
        indices.push_back(i);
        noise_rows.push_back(*report.terms);
        satellites.insert(o.satellite);
    }
    if(satellites.size()<4) {result.status=SppStatus::InsufficientCode;return result;}
    const auto restricted=selector.restrict_links(plan,indices);
    if(!restricted) {result.status=SppStatus::LocalContextChanged;return result;}
    plan=*restricted;
    for(std::size_t i=0;i<indices.size();++i) indices[i]=i;
    result.accepted_noise=noise_rows;
    const auto R=assemble_code_covariance(noise_rows);
    const auto L=R?estimation::measurement_covariance_factor(*R):std::nullopt;
    if(!L) {result.status=SppStatus::InvalidCovariance;return result;}
    const Eigen::VectorXd ones=Eigen::VectorXd::Ones(static_cast<Eigen::Index>(indices.size()));
    auto antenna=seed;
    double clock=clock_seed_m;
    auto current=linearize(plan,indices,*L,clock,path);
    if(!current) {result.status=SppStatus::ModelUnavailable;return result;}
    for(std::size_t iteration=0;;++iteration) {
        result.iterations=iteration;
        auto fit=estimation::solve_wls(current->H,current->residual,ones,policy.wls);
        result.linear_diagnostics=fit;
        if(fit.status!=estimation::WlsStatus::Success) {
            result.status=map_status(fit.status);return result;
        }
        const Eigen::Vector4d delta=*fit.increment;
        if(delta.head<3>().norm()<=policy.position_tolerance_m &&
           std::abs(delta(3))<=policy.clock_tolerance_m) {
            const auto& state=selected_antenna(antenna,mode);
            result.solution=SppSolution{state.position_ecef_m,clock,*fit.covariance,mode,
                mode==ProductMode::Broadcast?"WGS84":antenna.precise_frame,
                plan.transition().current_datum,reception,current->rows,current->cost,
                current->H.rows()-4,current->frozen_path_jacobian,satellites.size(),*R};
            result.status=SppStatus::Success;
            return result;
        }
        if(iteration==policy.max_iterations) {result.status=SppStatus::NonConvergence;return result;}
        bool accepted=false,model_available=false,local_available=false,geometry_failure=false;
        double scale=1.0;
        for(std::size_t trial=0;trial<=policy.max_backtracks;++trial,scale*=0.5) {
            auto candidate=displaced(antenna,mode,scale*delta.head<3>());
            const double candidate_clock=clock+scale*delta(3);
            if(!std::isfinite(candidate_clock)) continue;
            auto locked=selector.relinearize(plan,candidate);
            bool refreshed=false;
            if(!locked.plan && mode==ProductMode::Precise) {
                locked=selector.refresh_local_context(plan,candidate);
                refreshed=locked.plan.has_value();
            }
            if(!locked.plan) {
                geometry_failure=geometry_failure || locked.status==EpochProductStatus::GeometryFailure;
                result.local_diagnostics=locked.diagnostics;continue;
            }
            local_available=true;
            auto next=linearize(*locked.plan,indices,*L,candidate_clock,path);
            if(!next) continue;
            model_available=true;
            if(next->cost>=current->cost) {
                const double roundoff=64*std::numeric_limits<double>::epsilon()*
                    std::max(1.0,current->cost);
                if(next->cost-current->cost>roundoff) continue;
                const auto check=estimation::solve_wls(next->H,next->residual,ones,policy.wls);
                if(!check.increment || check.increment->head<3>().norm()>policy.position_tolerance_m ||
                   std::abs((*check.increment)(3))>policy.clock_tolerance_m) continue;
            }
            if(refreshed) ++result.context_refreshes;
            antenna=std::move(candidate);
            clock=candidate_clock;
            plan=*locked.plan;
            current=std::move(next);
            accepted=true;
            result.local_diagnostics.clear();
            break;
        }
        if(!accepted) {
            result.status=!local_available?(geometry_failure?SppStatus::GeometryFailure:SppStatus::LocalContextChanged):
                (!model_available?SppStatus::ModelUnavailable:SppStatus::NoDescent);
            return result;
        }
    }
}

/** @brief Compatibility entry point for independent absolute code standard deviations.
 * @param selector Session selector. @param reception Physical GPST. @param available_at Cutoff.
 * @param seed Initial antenna. @param clock_seed_m Receiver clock metres. @param requests Code links.
 * @param path Deterministic model. @param noise Independent absolute sigma callback.
 * @param policy Solver policy; independent multicode requires explicit opt-in.
 * @return SPP result.
 */
SppResult solve_spp_epoch(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppNoiseEvaluator& noise,const SppPolicy& policy) {
    if(!noise) return {};
    const SppStochasticEvaluator adapter=[&](const EpochProductLink& link){
        const auto sigma=noise(link);
        CodeNoiseResult report;
        if(!sigma || !std::isfinite(*sigma) || *sigma<=0) return report;
        report.status=CodeNoiseStatus::Success;
        report.terms=CodeNoiseTerms{link.request.observation.satellite,link.request.observation.signal,
            0,0,0,0,0,0,*sigma};
        return report;
    };
    return solve_spp_impl(selector,reception,available_at,seed,clock_seed_m,requests,path,
        adapter,policy.allow_independent_multicode,policy);
}

/** @brief Solve SPP with full same-satellite correlated code covariance.
 * @param selector Session selector. @param reception Physical GPST. @param available_at Cutoff.
 * @param seed Initial antenna. @param clock_seed_m Receiver clock metres. @param requests Code links.
 * @param path Deterministic model. @param noise Correlated code error components.
 * @param policy Solver policy; independent multicode flag is irrelevant here.
 * @return SPP result with frozen measurement covariance.
 */
SppResult solve_spp_epoch_correlated(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,const SppPolicy& policy) {
    return solve_spp_impl(selector,reception,available_at,seed,clock_seed_m,requests,path,noise,true,policy);
}

}
