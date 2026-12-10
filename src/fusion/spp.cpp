#include "navref/fusion/spp.hpp"

#include <cmath>
#include <algorithm>
#include <limits>
#include <set>
#include <map>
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

/** @brief Map supported GPS code to frequency group. @param signal Signal. @return Band or zero. */
int band(SignalId signal) {
    if(signal==SignalId::GpsL1Ca) return 1;
    if(signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q) return 5;
    return 0;
}

/** @brief Resolve a calibrated additive receiver bias relative to the clock reference.
 * @param signal Exact tracking signal. @param time Reception GPST. @param policy Receiver binding.
 * @return Mean and residual sigma, or absence for uncalibrated signal. */
std::optional<std::pair<double,double>> receiver_bias(SignalId signal,GnssTime time,const SppPolicy& policy) {
    if(signal==policy.clock_reference_signal) return std::make_pair(0.0,0.0);
    const auto it=policy.receiver_bias_calibration.find(signal);
    if(it==policy.receiver_bias_calibration.end()) return std::nullopt;
    const auto& b=it->second;
    if(policy.receiver_id.empty() || b.source_id.empty() || !(b.valid_from<b.valid_until) ||
       time<b.valid_from || !(time<b.valid_until) || !std::isfinite(b.additive_range_bias_m) ||
       !std::isfinite(b.residual_sigma_m) || b.residual_sigma_m<0) return std::nullopt;
    return std::make_pair(b.additive_range_bias_m,b.residual_sigma_m);
}

/** @brief Check a supported independent correction, including explicit neglected delay.
 * @param terms Path terms. @return True when independence contract is satisfied. */
bool valid_provenance(const SppPathTerms& terms) {
    const auto& c=terms.correction_context;
    if(!independent_code_correction(c)) return false;
    if(c.ionosphere_source==IonosphereCorrectionSource::ExplicitlyNeglected)
        return terms.corrections.ionosphere_l1_m && *terms.corrections.ionosphere_l1_m==0.0 &&
            c.slant_iono_l1_sigma_m && *c.slant_iono_l1_sigma_m>0;
    return true;
}

/** @brief Compare correction model identities, not geometry-dependent sigma values.
 * @param a Frozen provenance. @param b Trial provenance. @return Same correction sources. */
bool same_provenance(const CodeCorrectionContext& a,const CodeCorrectionContext& b) {
    return a.ionosphere_source==b.ionosphere_source &&
        a.ionosphere_source_id==b.ionosphere_source_id && a.troposphere_source_id==b.troposphere_source_id;
}

struct ScreenedEpoch {
    std::optional<EpochProductPlan> plan;
    std::vector<CodeNoiseTerms> noise;
    std::vector<CodeCorrectionContext> contexts;
    std::vector<double> bias_means;
    std::vector<SppNoiseDiagnostic> diagnostics;
    std::vector<SppExclusion> exclusions;
    std::optional<Eigen::MatrixXd> R;
    std::optional<estimation::MeasurementWhitening> whitening;
    std::size_t distinct_satellites{0};
    SppStatus status{SppStatus::InsufficientCode};
};

/** @brief Screen candidate links and build one frozen covariance.
 * @param selector Session selector. @param pool Current candidate plan.
 * @param clock Receiver clock in metres. @param path Path evaluator. @param noise Noise evaluator.
 * @param multicode Enable distinct bands per satellite. @param policy Solver and receiver binding.
 * @return Accepted subset and explicit exclusions, in original row order.
 */
ScreenedEpoch screen(EpochProductSelector& selector,const EpochProductPlan& pool,double clock,
    const SppPathEvaluator& path,const SppStochasticEvaluator& noise,bool multicode,const SppPolicy& policy) {
    ScreenedEpoch out;
    std::vector<std::size_t> indices;
    std::set<SatelliteId> satellites;
    std::set<std::pair<SatelliteId,int>> bands;
    for(std::size_t i=0;i<pool.links().size();++i) {
        const auto& link=pool.links()[i];
        const auto& o=link.request.observation;
        const auto bias=receiver_bias(o.signal,pool.reception_time(),policy);
        if(!bias) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::UncalibratedReceiverBias,std::nullopt});
            continue;
        }
        auto terms=path(link);
        if(!terms || !valid_terms(*terms)) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::MissingPath,ObservationStatus::MissingPathCorrection});
            continue;
        }
        if(!valid_provenance(*terms)) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::UnsupportedCorrectionProvenance,std::nullopt});
            continue;
        }
        terms->corrections.other_code_m+=bias->first;
        const auto p=predict_epoch_link(link,{clock},terms->corrections,std::nullopt).pseudorange;
        if(p.status!=ObservationStatus::Success || !p.value || !p.value->jacobian.position) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::PredictionFailure,p.status});
            continue;
        }
        auto report=noise(link,terms->correction_context);
        if(report.status==CodeNoiseStatus::Success) {
            if(!report.terms || !(report.terms->satellite==o.satellite) ||
               report.terms->signal!=o.signal || report.terms->receiver_bias_loading_m!=0) {
                report.status=CodeNoiseStatus::InvalidInput;report.terms.reset();
            } else {
                report.terms->receiver_bias_loading_m=bias->second;
                if(!assemble_code_covariance({*report.terms})) {
                    report.status=CodeNoiseStatus::InvalidInput;report.terms.reset();
                }
            }
        }
        out.diagnostics.push_back({o.satellite,o.signal,report});
        if(report.status!=CodeNoiseStatus::Success || !report.terms) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::InvalidWeight,std::nullopt});
            continue;
        }
        if(!multicode && satellites.count(o.satellite)) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::DuplicateSatellite,std::nullopt});
            continue;
        }
        if(bands.count({o.satellite,band(o.signal)})) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::DuplicateFrequency,std::nullopt});
            continue;
        }
        indices.push_back(i);out.noise.push_back(*report.terms);
        out.contexts.push_back(terms->correction_context);out.bias_means.push_back(bias->first);
        satellites.insert(o.satellite);bands.emplace(o.satellite,band(o.signal));
    }
    out.distinct_satellites=satellites.size();
    if(satellites.size()<4) return out;
    out.plan=selector.restrict_links(pool,indices);
    if(!out.plan) {out.status=SppStatus::LocalContextChanged;return out;}
    out.R=assemble_code_covariance(out.noise);
    if(out.R) out.whitening=estimation::make_measurement_whitening(*out.R,policy.wls.measurement_covariance);
    if(!out.whitening) {out.status=SppStatus::InvalidCovariance;return out;}
    out.status=SppStatus::Success;return out;
}

/** @brief Compare accepted row identities and covariance in marginally scaled coordinates.
 * @param a Frozen model. @param b Re-screened model.
 * @return Maximum normalized entry change, absent if row/provenance differs or invalid.
 */
std::optional<double> covariance_change(const ScreenedEpoch& a,const ScreenedEpoch& b) {
    if(!a.R || !b.R || a.noise.size()!=b.noise.size() || b.status!=SppStatus::Success) return std::nullopt;
    for(std::size_t i=0;i<a.noise.size();++i)
        if(!(a.noise[i].satellite==b.noise[i].satellite) || a.noise[i].signal!=b.noise[i].signal ||
           !same_provenance(a.contexts[i],b.contexts[i])) return std::nullopt;
    double change=0;
    for(Eigen::Index i=0;i<a.R->rows();++i)
        for(Eigen::Index j=0;j<a.R->cols();++j) {
            const double si=std::sqrt(std::max((*a.R)(i,i),(*b.R)(i,i)));
            const double sj=std::sqrt(std::max((*a.R)(j,j),(*b.R)(j,j)));
            change=std::max(change,std::abs(((*a.R)(i,j)-(*b.R)(i,j))/si/sj));
        }
    return std::isfinite(change)?std::optional<double>(change):std::nullopt;
}

/** @brief Assemble an immutable accepted row set with current path terms.
 * @param plan Locked product plan. @param model Frozen noise, provenance and receiver calibration.
 * @param clock Receiver clock in metres.
 * @param path Deterministic path evaluator. @return Linearization or unavailable model.
 * @note Path terms are recomputed; use supplied gradient or flag the frozen-path approximation.
 */
std::optional<Linearization> linearize(const EpochProductPlan& plan,
    const ScreenedEpoch& model,double clock,const SppPathEvaluator& path) {
    const auto n=static_cast<Eigen::Index>(plan.links().size());
    Linearization x{Eigen::MatrixXd(n,4),Eigen::VectorXd(n),{},0.0};
    for(Eigen::Index i=0;i<n;++i) {
        const auto row=static_cast<std::size_t>(i);
        const auto& link=plan.links()[row];
        auto terms=path(link);
        if(!terms || !valid_terms(*terms) || !valid_provenance(*terms) ||
           !same_provenance(model.contexts[row],terms->correction_context)) return std::nullopt;
        terms->corrections.other_code_m+=model.bias_means[row];
        const auto p=predict_epoch_link(link,{clock},terms->corrections,std::nullopt).pseudorange;
        if(p.status!=ObservationStatus::Success || !p.value || !p.value->jacobian.position)
            return std::nullopt;
        x.H.block<1,3>(i,0)=p.value->jacobian.position->transpose();
        if(terms->code_position_gradient) x.H.block<1,3>(i,0)+=terms->code_position_gradient->transpose();
        else x.frozen_path_jacobian=true;
        x.H(i,3)=p.value->jacobian.clock_bias;
        x.residual(i)=p.value->residual;
        x.rows.push_back({link.request.observation.satellite,link.request.observation.signal,
                          p.value->residual,std::sqrt((*model.R)(i,i))});
    }
    auto H=model.whitening->apply_matrix(x.H);
    auto v=model.whitening->apply_vector(x.residual);
    if(!H || !v) return std::nullopt;
    x.H=std::move(*H);x.residual=std::move(*v);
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
 * @param noise Noise components, evaluated only at outer screening boundaries.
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
       !std::isfinite(policy.wls.max_condition_number) || policy.wls.max_condition_number<1 ||
       !estimation::valid_covariance_policy(policy.wls.measurement_covariance) ||
       band(policy.clock_reference_signal)==0 || policy.max_outer_reweights>20 ||
       !std::isfinite(policy.relative_covariance_tolerance) || policy.relative_covariance_tolerance<=0 ||
       policy.relative_covariance_tolerance>=1)
        return result;
    auto code_requests=requests;
    for(auto& r:code_requests) r.required={r.required.code,false,false};
    result.selection=selector.begin_epoch(reception,available_at,seed,code_requests);
    if(!result.selection->plan) {
        result.status=result.selection->status==EpochProductStatus::NoEligibleObservations?
            SppStatus::InsufficientCode:SppStatus::ProductSelectionFailed;
        return result;
    }
    const auto initial=*result.selection->plan;
    const auto mode=initial.mode();
    auto antenna=seed;
    double clock=clock_seed_m;
    auto model=screen(selector,initial,clock,path,noise,multicode,policy);
    for(;;) {
        result.accepted_noise=model.noise;
        result.noise_diagnostics=model.diagnostics;
        result.exclusions=model.exclusions;
        if(model.status!=SppStatus::Success) {result.status=model.status;return result;}
        auto plan=*model.plan;
        const Eigen::VectorXd ones=Eigen::VectorXd::Ones(static_cast<Eigen::Index>(model.noise.size()));
        auto current=linearize(plan,model,clock,path);
        if(!current) {result.status=SppStatus::ModelUnavailable;return result;}
        for(std::size_t iteration=0;;++iteration) {
            auto fit=estimation::solve_wls(current->H,current->residual,ones,policy.wls);
            result.linear_diagnostics=fit;
            if(fit.status!=estimation::WlsStatus::Success) {
                result.status=map_status(fit.status);return result;
            }
            const Eigen::Vector4d delta=*fit.increment;
            if(delta.head<3>().norm()<=policy.position_tolerance_m &&
               std::abs(delta(3))<=policy.clock_tolerance_m) {
                auto refreshed=selector.refresh_available_links(initial,antenna);
                result.outer_product_diagnostics=refreshed.diagnostics;
                ScreenedEpoch final_model;
                if(refreshed.plan) final_model=screen(selector,*refreshed.plan,clock,path,noise,multicode,policy);
                result.final_noise_diagnostics=final_model.diagnostics;
                result.final_screen_exclusions=final_model.exclusions;
                result.final_relative_covariance_change=covariance_change(model,final_model);
                result.final_weight_consistent=result.final_relative_covariance_change &&
                    *result.final_relative_covariance_change<=policy.relative_covariance_tolerance;
                if(!*result.final_weight_consistent && policy.max_outer_reweights>0) {
                    if(result.outer_reweights>=policy.max_outer_reweights || final_model.status!=SppStatus::Success) {
                        result.status=SppStatus::ReweightingNonConvergence;return result;
                    }
                    model=std::move(final_model);++result.outer_reweights;break;
                }
                const auto& state=selected_antenna(antenna,mode);
                std::map<SignalId,SppReceiverBiasCalibration> applied;
                for(const auto& row:model.noise)
                    if(row.signal!=policy.clock_reference_signal)
                        applied.emplace(row.signal,policy.receiver_bias_calibration.at(row.signal));
                result.solution=SppSolution{state.position_ecef_m,clock,*fit.covariance,mode,
                    mode==ProductMode::Broadcast?"WGS84":antenna.precise_frame,
                    plan.transition().current_datum,reception,current->rows,current->cost,
                    current->H.rows()-4,current->frozen_path_jacobian,model.distinct_satellites,*model.R,
                    policy.clock_reference_signal,policy.receiver_id,std::move(applied),
                    model.whitening->condition_number()};
                result.status=SppStatus::Success;return result;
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
                auto next=linearize(*locked.plan,model,candidate_clock,path);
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
                ++result.iterations;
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
    const SppStochasticEvaluator adapter=[&](const EpochProductLink& link,const CodeCorrectionContext&){
        const auto sigma=noise(link);
        CodeNoiseResult report;
        if(!sigma || !std::isfinite(*sigma) || *sigma<=0) return report;
        report.status=CodeNoiseStatus::Success;
        report.dominant_source=TrackingNoiseDominantSource::External;
        report.terms=CodeNoiseTerms{link.request.observation.satellite,link.request.observation.signal,
            0,0,0,0,0,0,*sigma};
        return report;
    };
    return solve_spp_impl(selector,reception,available_at,seed,clock_seed_m,requests,path,
        adapter,policy.allow_independent_multicode,policy);
}

/** @brief Solve SPP with full satellite and receiver calibration covariance.
 * @param selector Session selector. @param reception Physical GPST. @param available_at Cutoff.
 * @param seed Initial antenna. @param clock_seed_m Receiver clock metres. @param requests Code links.
 * @param path Deterministic model. @param noise Correlated code error components.
 * @param policy Solver policy; independent multicode flag is irrelevant here.
 * @return SPP result with the final inner solve's frozen measurement covariance.
 */
SppResult solve_spp_epoch_correlated(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,const SppPolicy& policy) {
    return solve_spp_impl(selector,reception,available_at,seed,clock_seed_m,requests,path,noise,true,policy);
}

}
