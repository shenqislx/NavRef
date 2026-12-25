#include "navref/fusion/spp.hpp"

#include "navref/math/atlas.hpp"

#include <Eigen/Cholesky>

#include <cmath>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <set>
#include <map>
#include <stdexcept>
#include <utility>

namespace navref::fusion {
namespace {

using namespace gnss;

struct ObservationKey {
    SatelliteId satellite;
    SignalId signal;
};

/** @brief Order code-row identities for FDE exclusion. @param a First row. @param b Second row. @return Strict weak order. */
bool operator<(ObservationKey a,ObservationKey b) {
    if(a.satellite<b.satellite) return true;
    if(b.satellite<a.satellite) return false;
    return static_cast<int>(a.signal)<static_cast<int>(b.signal);
}

struct Linearization {
    Eigen::MatrixXd H;
    Eigen::VectorXd residual;
    std::vector<SppRow> rows;
    double cost;
    bool frozen_path_jacobian{false};
    Eigen::MatrixXd unwhitened_H;
    Eigen::VectorXd unwhitened_residual;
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

/**
 * @brief Map supported GPS, Galileo or BeiDou code to constellation-local frequency band group.
 * @param signal Signal.
 * @return Band number or zero if unsupported.
 */
int band(SignalId signal) {
    if(signal==SignalId::GpsL1Ca || signal==SignalId::GalileoE1B || signal==SignalId::GalileoE1C ||
       signal==SignalId::QzssL1Ca || signal==SignalId::GlonassG1Ca) return 1;
    if(signal==SignalId::BeidouB1I || signal==SignalId::GlonassG2Ca) return 2;
    if(signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q ||
       signal==SignalId::GalileoE5aI || signal==SignalId::GalileoE5aQ ||
       signal==SignalId::BeidouB2aData || signal==SignalId::BeidouB2aPilot ||
       signal==SignalId::QzssL5I || signal==SignalId::QzssL5Q) return 5;
    if(signal==SignalId::BeidouB3I) return 6;
    if(signal==SignalId::GalileoE5bI || signal==SignalId::GalileoE5bQ) return 7;
    return 0;
}

/**
 * @brief Check whether a signal belongs to supported GPS code signals.
 * @param signal Signal.
 * @return True for GPS L1 C/A or L5 I/Q.
 */
bool is_gps_code_signal(SignalId signal) {
    return signal==SignalId::GpsL1Ca || signal==SignalId::GpsL5I || signal==SignalId::GpsL5Q;
}

/**
 * @brief Check whether a signal belongs to supported Galileo code signals.
 * @param signal Signal.
 * @return True for Galileo E1B/E1C, E5aI/E5aQ, or E5bI/E5bQ.
 */
bool is_galileo_code_signal(SignalId signal) {
    return signal==SignalId::GalileoE1B || signal==SignalId::GalileoE1C ||
           signal==SignalId::GalileoE5aI || signal==SignalId::GalileoE5aQ ||
           signal==SignalId::GalileoE5bI || signal==SignalId::GalileoE5bQ;
}

/**
 * @brief Check whether a signal belongs to supported BeiDou code signals.
 * @param signal Signal.
 * @return True for BeiDou B1I or B3I.
 */
bool is_beidou_code_signal(SignalId signal) {
    return signal==SignalId::BeidouB1I || signal==SignalId::BeidouB3I ||
           signal==SignalId::BeidouB2aData || signal==SignalId::BeidouB2aPilot;
}

/**
 * @brief Check whether a signal belongs to supported QZSS code signals.
 * @param signal Signal.
 * @return True for QZSS L1 C/A or L5 I/Q.
 */
bool is_qzss_code_signal(SignalId signal) {
    return signal==SignalId::QzssL1Ca || signal==SignalId::QzssL5I || signal==SignalId::QzssL5Q;
}

/**
 * @brief Check whether a signal belongs to supported GLONASS code signals.
 * @param signal Signal.
 * @return True for GLONASS G1 or G2 C/A.
 */
bool is_glonass_code_signal(SignalId signal) {
    return signal==SignalId::GlonassG1Ca || signal==SignalId::GlonassG2Ca;
}

struct ClockLayout {
    bool has_gps{false};
    bool has_galileo{false};
    bool has_beidou{false};
    bool has_qzss{false};
    bool has_glonass{false};
    Eigen::Index state_dim{4};
    std::optional<Eigen::Index> galileo_isb_index;
    std::optional<Eigen::Index> beidou_isb_index;
    std::optional<Eigen::Index> qzss_isb_index;
    std::optional<Eigen::Index> glonass_isb_index;
    std::map<SignalId,Eigen::Index> signal_bias_index;
};

/**
 * @brief Build multi-constellation clock and ISB state layout from active constellation flags.
 * @param has_gps True if at least one GPS code row is accepted.
 * @param has_galileo True if at least one Galileo code row is accepted.
 * @param has_beidou True if at least one BeiDou code row is accepted.
 * @return State dimension (4, 5 or 6) and optional ISB column indices.
 */
ClockLayout make_clock_layout(bool has_gps,bool has_galileo,bool has_beidou,
    const std::vector<SignalId>& estimated_signals={},bool has_qzss=false,bool has_glonass=false) {
    ClockLayout layout{has_gps,has_galileo,has_beidou,has_qzss,has_glonass,4,
        std::nullopt,std::nullopt,std::nullopt,std::nullopt,{}};
    Eigen::Index next=4;
    const bool base_gps=has_gps;
    const bool base_galileo=!base_gps && has_galileo;
    const bool base_beidou=!base_gps && !base_galileo && has_beidou;
    const bool base_qzss=!base_gps && !base_galileo && !base_beidou && has_qzss;
    if(has_galileo && !base_galileo) layout.galileo_isb_index=next++;
    if(has_beidou && !base_beidou) layout.beidou_isb_index=next++;
    if(has_qzss && !base_qzss) layout.qzss_isb_index=next++;
    if(has_glonass && (base_gps || base_galileo || base_beidou || base_qzss))
        layout.glonass_isb_index=next++;
    for(const auto signal:estimated_signals) layout.signal_bias_index.emplace(signal,next++);
    layout.state_dim=next;
    return layout;
}

/**
 * @brief Return whether a non-reference signal may be estimated instead of calibrated.
 * @param signal Tracking signal.
 * @param policy Solver policy.
 * @return True when estimation is enabled and the signal is not a clock reference.
 */
bool estimated_signal(SignalId signal,const SppPolicy& policy) {
    return policy.estimate_uncalibrated_signal_bias &&
        signal!=policy.clock_reference_signal &&
        signal!=policy.galileo_clock_reference_signal &&
        signal!=policy.beidou_clock_reference_signal &&
        signal!=policy.qzss_clock_reference_signal &&
        signal!=policy.glonass_clock_reference_signal &&
        (is_gps_code_signal(signal) || is_galileo_code_signal(signal) ||
         is_beidou_code_signal(signal) || is_qzss_code_signal(signal) ||
         is_glonass_code_signal(signal));
}

/**
 * @brief Read the current estimated bias of one signal.
 * @param signal Tracking signal.
 * @param signal_bias Current estimated biases in metres.
 * @return Bias in metres, or zero when the signal has no estimated state.
 */
double signal_bias_m(SignalId signal,const std::map<SignalId,double>& signal_bias) {
    const auto it=signal_bias.find(signal);
    return it==signal_bias.end()?0.0:it->second;
}

/**
 * @brief Keep estimated signal biases aligned with the active clock layout.
 * @param signal_bias Current estimated biases in metres.
 * @param layout Active state layout.
 */
void sync_signal_bias(std::map<SignalId,double>& signal_bias,const ClockLayout& layout) {
    for(auto it=signal_bias.begin();it!=signal_bias.end();) {
        if(!layout.signal_bias_index.count(it->first)) it=signal_bias.erase(it);
        else ++it;
    }
    for(const auto& item:layout.signal_bias_index)
        signal_bias.emplace(item.first,0.0);
}

/**
 * @brief Apply a scaled WLS increment to every estimated signal bias.
 * @param signal_bias Current estimated biases in metres.
 * @param layout Active state layout.
 * @param delta State increment.
 * @param scale Backtracking scale.
 * @return Updated biases, or absence if any candidate is non-finite.
 */
std::optional<std::map<SignalId,double>> stepped_signal_bias(
    const std::map<SignalId,double>& signal_bias,const ClockLayout& layout,
    const Eigen::VectorXd& delta,double scale) {
    auto next=signal_bias;
    for(const auto& item:layout.signal_bias_index) {
        next[item.first]=signal_bias_m(item.first,signal_bias)+scale*delta(item.second);
        if(!std::isfinite(next[item.first])) return std::nullopt;
    }
    return next;
}

/**
 * @brief Resolve a calibrated additive receiver bias relative to the constellation clock reference.
 * @param signal Exact tracking signal.
 * @param time Reception GPST.
 * @param policy Receiver binding.
 * @return Mean and residual sigma, or absence for uncalibrated signal.
 */
std::optional<std::pair<double,double>> receiver_bias(SignalId signal,GnssTime time,const SppPolicy& policy) {
    if(signal==policy.clock_reference_signal || signal==policy.galileo_clock_reference_signal ||
       signal==policy.beidou_clock_reference_signal ||
       signal==policy.qzss_clock_reference_signal ||
       signal==policy.glonass_clock_reference_signal)
        return std::make_pair(0.0,0.0);
    const auto it=policy.receiver_bias_calibration.find(signal);
    if(it==policy.receiver_bias_calibration.end()) return std::nullopt;
    const auto& b=it->second;
    if(policy.receiver_id.empty() || b.source_id.empty() || !(b.valid_from<b.valid_until) ||
       time<b.valid_from || !(time<b.valid_until) || !std::isfinite(b.additive_range_bias_m) ||
       !std::isfinite(b.residual_sigma_m) || b.residual_sigma_m<0) return std::nullopt;
    return std::make_pair(b.additive_range_bias_m,b.residual_sigma_m);
}

/** @brief Check correction validity and exact filtered delay/epoch/receiver binding.
 * @param terms Path terms. @param sat Satellite. @param epoch Reception GPST.
 * @param receiver Receiver identity. @return True for an admissible correction. */
bool valid_provenance(const SppPathTerms& terms,SatelliteId sat,GnssTime epoch,const std::string& receiver) {
    const auto& c=terms.correction_context;
    if(!valid_code_correction(c)) return false;
    if(c.filtered) return c.filtered->satellite==sat && c.filtered->time==epoch &&
        c.filtered->receiver_id==receiver && terms.corrections.ionosphere_l1_m &&
        *terms.corrections.ionosphere_l1_m==c.filtered->delay_l1_m;
    if(c.ionosphere_source==IonosphereCorrectionSource::ExplicitlyNeglected)
        return terms.corrections.ionosphere_l1_m && *terms.corrections.ionosphere_l1_m==0.0 &&
            c.slant_iono_l1_sigma_m && *c.slant_iono_l1_sigma_m>0;
    return true;
}

/** @brief Compare correction model identities, not geometry-dependent sigma values.
 * @param a Frozen provenance. @param b Trial provenance. @return Same correction sources. */
bool same_provenance(const CodeCorrectionContext& a,const CodeCorrectionContext& b) {
    return a.ionosphere_source==b.ionosphere_source &&
        a.ionosphere_source_id==b.ionosphere_source_id && a.troposphere_source_id==b.troposphere_source_id &&
        a.filtered.has_value()==b.filtered.has_value() && (!a.filtered || same_filtered_ionosphere(*a.filtered,*b.filtered));
}

struct ScreenedEpoch {
    std::optional<EpochProductContext> context;
    std::vector<CodeNoiseTerms> noise;
    std::vector<CodeCorrectionContext> contexts;
    std::vector<double> bias_means;
    std::vector<SppNoiseDiagnostic> diagnostics;
    std::vector<IonosphereCovarianceDiagnostic> ionosphere_diagnostics;
    std::string receiver_id;
    std::vector<SppExclusion> exclusions;
    std::optional<Eigen::MatrixXd> R;
    std::optional<estimation::MeasurementWhitening> whitening;
    std::size_t distinct_satellites{0};
    ClockLayout layout{};
    SppStatus status{SppStatus::InsufficientCode};
};

/**
 * @brief Screen candidate links and build one frozen covariance.
 * @param selector Session selector.
 * @param pool Current candidate plan.
 * @param clock Reference receiver clock in metres.
 * @param galileo_isb Galileo ISB in metres (used when Galileo is a secondary system).
 * @param beidou_isb BeiDou ISB in metres (used when BeiDou is a secondary system).
 * @param path Path evaluator.
 * @param noise Noise evaluator.
 * @param multicode Enable distinct bands per satellite.
 * @param policy Solver and receiver binding.
 * @param excluded_rows Optional FDE blacklist of code rows removed after RAIM.
 * @return Accepted subset and explicit exclusions, in original row order.
 */
ScreenedEpoch screen(EpochProductSelector& selector,const EpochProductContext& pool,double clock,
    double galileo_isb,double beidou_isb,double qzss_isb,double glonass_isb,
    const std::map<SignalId,double>& signal_bias,
    const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,bool multicode,const SppPolicy& policy,
    const std::set<ObservationKey>& excluded_rows = {}) {
    ScreenedEpoch out;
    out.receiver_id=policy.receiver_id;
    std::vector<std::size_t> indices;
    std::set<SatelliteId> satellites;
    std::set<std::pair<SatelliteId,int>> bands;
    for(std::size_t i=0;i<pool.links().size();++i) {
        const auto& link=pool.links()[i];
        const auto& o=link.request.observation;
        if(excluded_rows.count(ObservationKey{o.satellite,o.signal})) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::RaimFde,std::nullopt});
            continue;
        }
        auto bias=receiver_bias(o.signal,pool.reception_time(),policy);
        const bool listed=policy.receiver_bias_calibration.count(o.signal)!=0;
        const bool estimate=!bias && !listed && estimated_signal(o.signal,policy);
        if(estimate) bias=std::make_pair(0.0,0.0);
        if(!bias) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::UncalibratedReceiverBias,std::nullopt});
            continue;
        }
        auto terms=path(link);
        if(!terms || !valid_terms(*terms)) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::MissingPath,ObservationStatus::MissingPathCorrection});
            continue;
        }
        if(!valid_provenance(*terms,o.satellite,pool.reception_time(),policy.receiver_id)) {
            out.exclusions.push_back({o.satellite,o.signal,SppExclusionReason::UnsupportedCorrectionProvenance,std::nullopt});
            continue;
        }
        terms->corrections.other_code_m+=bias->first;
        double row_clock=clock;
        if(o.satellite.constellation==Constellation::Galileo) row_clock+=galileo_isb;
        else if(o.satellite.constellation==Constellation::Beidou) row_clock+=beidou_isb;
        else if(o.satellite.constellation==Constellation::Qzss) row_clock+=qzss_isb;
        else if(o.satellite.constellation==Constellation::Glonass) row_clock+=glonass_isb;
        if(estimate) row_clock+=signal_bias_m(o.signal,signal_bias);
        const auto p=predict_epoch_link(link,{row_clock},terms->corrections,std::nullopt).pseudorange;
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
                const auto& c=terms->correction_context.filtered;
                /* Path owns the coupling. A callback may not add an independent
                 * copy of the filtered ionosphere uncertainty. */
                const bool mismatch=report.terms->filtered_ionosphere &&
                    (!c || !same_filtered_ionosphere(*report.terms->filtered_ionosphere,*c));
                report.terms->filtered_ionosphere=c;
                if(mismatch || !assemble_code_covariance({*report.terms})) {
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
        out.contexts.push_back(terms->correction_context);
        out.bias_means.push_back(estimate?0.0:bias->first);
        satellites.insert(o.satellite);bands.emplace(o.satellite,band(o.signal));
    }
    out.distinct_satellites=satellites.size();
    bool has_gps=false,has_galileo=false,has_beidou=false,has_qzss=false,has_glonass=false;
    for(const auto& s:satellites) {
        if(s.constellation==Constellation::Gps) has_gps=true;
        if(s.constellation==Constellation::Galileo) has_galileo=true;
        if(s.constellation==Constellation::Beidou) has_beidou=true;
        if(s.constellation==Constellation::Qzss) has_qzss=true;
        if(s.constellation==Constellation::Glonass) has_glonass=true;
    }
    auto estimated_signals=[&]() {
        std::vector<SignalId> estimated;
        if(!policy.estimate_uncalibrated_signal_bias) return estimated;
        std::map<SignalId,std::size_t> counts;
        for(const auto& row:out.noise) {
            if(estimated_signal(row.signal,policy) &&
               !receiver_bias(row.signal,pool.reception_time(),policy))
                ++counts[row.signal];
        }
        for(const auto& item:counts) if(item.second>=2) estimated.push_back(item.first);
        return estimated;
    };
    auto drop_sparse_estimates=[&]() {
        const auto estimated=estimated_signals();
        std::set<SignalId> keep_signals(estimated.begin(),estimated.end());
        std::vector<std::size_t> kept;
        std::vector<CodeNoiseTerms> kept_noise;
        std::vector<CodeCorrectionContext> kept_contexts;
        std::vector<double> kept_bias;
        for(std::size_t i=0;i<out.noise.size();++i) {
            const auto signal=out.noise[i].signal;
            if(estimated_signal(signal,policy) &&
               !receiver_bias(signal,pool.reception_time(),policy) &&
               !keep_signals.count(signal)) {
                out.exclusions.push_back({out.noise[i].satellite,signal,
                    SppExclusionReason::UncalibratedReceiverBias,std::nullopt});
                continue;
            }
            kept.push_back(indices[i]);
            kept_noise.push_back(out.noise[i]);
            kept_contexts.push_back(out.contexts[i]);
            kept_bias.push_back(out.bias_means[i]);
        }
        indices=std::move(kept);
        out.noise=std::move(kept_noise);
        out.contexts=std::move(kept_contexts);
        out.bias_means=std::move(kept_bias);
        satellites.clear();
        for(const auto& row:out.noise) satellites.insert(row.satellite);
        out.distinct_satellites=satellites.size();
        has_gps=has_galileo=has_beidou=has_qzss=has_glonass=false;
        for(const auto& s:satellites) {
            if(s.constellation==Constellation::Gps) has_gps=true;
            if(s.constellation==Constellation::Galileo) has_galileo=true;
            if(s.constellation==Constellation::Beidou) has_beidou=true;
            if(s.constellation==Constellation::Qzss) has_qzss=true;
            if(s.constellation==Constellation::Glonass) has_glonass=true;
        }
    };
    drop_sparse_estimates();
    out.layout=make_clock_layout(has_gps,has_galileo,has_beidou,estimated_signals(),has_qzss,has_glonass);
    const auto base_dim=static_cast<std::size_t>(
        make_clock_layout(has_gps,has_galileo,has_beidou,{},has_qzss,has_glonass).state_dim);
    if(satellites.size()<base_dim ||
       out.noise.size()<static_cast<std::size_t>(out.layout.state_dim)) return out;
    out.R=assemble_code_covariance(out.noise,&out.ionosphere_diagnostics);
    if(!out.R) {out.status=SppStatus::InvalidCovariance;return out;}
    // A direct GF-code anchor makes the two corrected paired codes the same
    // information direction in the common-geometry approximation. Retain
    // the first preferred code using the already propagated marginal R.
    std::vector<std::size_t> keep;
    std::set<SatelliteId> direct_anchor_retained;
    for(std::size_t i=0;i<out.noise.size();++i) {
        const auto& row=out.noise[i];
        const auto& c=row.filtered_ionosphere;
        const bool pair_code=c && (row.signal==SignalId::GpsL1Ca || row.signal==c->l5_signal);
        const bool direct=pair_code && std::abs(1-kGpsL1L5Kappa*c->current_code_sensitivity)<=1e-12 &&
            c->initialized_this_epoch;
        if(direct && !direct_anchor_retained.insert(row.satellite).second) {
            out.exclusions.push_back({row.satellite,row.signal,
                SppExclusionReason::RedundantIonosphereFreeCode,std::nullopt});
            continue;
        }
        keep.push_back(i);
    }
    if(keep.size()!=out.noise.size()) {
        const auto n=static_cast<Eigen::Index>(keep.size());
        Eigen::MatrixXd marginal(n,n);
        std::vector<std::size_t> selected;
        std::vector<CodeNoiseTerms> selected_noise;
        std::vector<CodeCorrectionContext> selected_contexts;
        std::vector<double> selected_bias;
        for(Eigen::Index i=0;i<n;++i) {
            const auto k=keep[static_cast<std::size_t>(i)];
            selected.push_back(indices[k]);selected_noise.push_back(out.noise[k]);
            selected_contexts.push_back(out.contexts[k]);selected_bias.push_back(out.bias_means[k]);
            for(Eigen::Index j=0;j<n;++j) marginal(i,j)=(*out.R)(k,keep[static_cast<std::size_t>(j)]);
        }
        indices=std::move(selected);out.noise=std::move(selected_noise);
        out.contexts=std::move(selected_contexts);out.bias_means=std::move(selected_bias);
        out.R=std::move(marginal);
        drop_sparse_estimates();
        out.layout=make_clock_layout(has_gps,has_galileo,has_beidou,estimated_signals(),has_qzss,has_glonass);
        const auto kept_base_dim=static_cast<std::size_t>(
            make_clock_layout(has_gps,has_galileo,has_beidou,{},has_qzss,has_glonass).state_dim);
        if(satellites.size()<kept_base_dim ||
           out.noise.size()<static_cast<std::size_t>(out.layout.state_dim)) {
            out.status=SppStatus::InsufficientCode;
            return out;
        }
        out.R=assemble_code_covariance(out.noise,&out.ionosphere_diagnostics);
        if(!out.R) {out.status=SppStatus::InvalidCovariance;return out;}
    }
    out.context=selector.restrict_links(pool,indices);
    if(!out.context) {out.status=SppStatus::LocalContextChanged;return out;}
    out.whitening=estimation::make_measurement_whitening(*out.R,policy.wls.measurement_covariance);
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

/**
 * @brief Assemble an immutable accepted row set with current path terms.
 * @param plan Locked product plan.
 * @param model Frozen noise, provenance and receiver calibration.
 * @param clock Reference receiver clock in metres.
 * @param galileo_isb Galileo ISB in metres (used when Galileo is a secondary system).
 * @param beidou_isb BeiDou ISB in metres (used when BeiDou is a secondary system).
 * @param path Deterministic path evaluator.
 * @return Linearization or unavailable model.
 * @note Path terms are recomputed; use supplied gradient or flag the frozen-path approximation.
 */
std::optional<Linearization> linearize(const EpochProductContext& plan,
    const ScreenedEpoch& model,double clock,double galileo_isb,double beidou_isb,
    double qzss_isb,double glonass_isb,
    const std::map<SignalId,double>& signal_bias,const SppPathEvaluator& path) {
    const auto n=static_cast<Eigen::Index>(plan.links().size());
    const auto& layout=model.layout;
    Linearization x{Eigen::MatrixXd::Zero(n,layout.state_dim),Eigen::VectorXd(n),{},0.0,false,{},{}};
    for(Eigen::Index i=0;i<n;++i) {
        const auto row=static_cast<std::size_t>(i);
        const auto& link=plan.links()[row];
        auto terms=path(link);
        if(!terms || !valid_terms(*terms) || !valid_provenance(*terms,link.request.observation.satellite,
           plan.reception_time(),model.receiver_id) ||
           !same_provenance(model.contexts[row],terms->correction_context)) return std::nullopt;
        terms->corrections.other_code_m+=model.bias_means[row];
        const auto constellation=link.request.observation.satellite.constellation;
        double row_clock=clock;
        if(constellation==Constellation::Galileo && layout.galileo_isb_index) row_clock+=galileo_isb;
        else if(constellation==Constellation::Beidou && layout.beidou_isb_index) row_clock+=beidou_isb;
        else if(constellation==Constellation::Qzss && layout.qzss_isb_index) row_clock+=qzss_isb;
        else if(constellation==Constellation::Glonass && layout.glonass_isb_index) row_clock+=glonass_isb;
        row_clock+=signal_bias_m(link.request.observation.signal,signal_bias);
        const auto p=predict_epoch_link(link,{row_clock},terms->corrections,std::nullopt).pseudorange;
        if(p.status!=ObservationStatus::Success || !p.value || !p.value->jacobian.position)
            return std::nullopt;
        x.H.block<1,3>(i,0)=p.value->jacobian.position->transpose();
        if(terms->code_position_gradient) x.H.block<1,3>(i,0)+=terms->code_position_gradient->transpose();
        else x.frozen_path_jacobian=true;
        x.H(i,3)=p.value->jacobian.clock_bias;
        if(constellation==Constellation::Galileo && layout.galileo_isb_index)
            x.H(i,*layout.galileo_isb_index)=p.value->jacobian.clock_bias;
        if(constellation==Constellation::Beidou && layout.beidou_isb_index)
            x.H(i,*layout.beidou_isb_index)=p.value->jacobian.clock_bias;
        if(constellation==Constellation::Qzss && layout.qzss_isb_index)
            x.H(i,*layout.qzss_isb_index)=p.value->jacobian.clock_bias;
        if(constellation==Constellation::Glonass && layout.glonass_isb_index)
            x.H(i,*layout.glonass_isb_index)=p.value->jacobian.clock_bias;
        const auto bias_index=layout.signal_bias_index.find(link.request.observation.signal);
        if(bias_index!=layout.signal_bias_index.end())
            x.H(i,bias_index->second)=p.value->jacobian.clock_bias;
        x.residual(i)=p.value->residual;
        x.rows.push_back({link.request.observation.satellite,link.request.observation.signal,
                          p.value->residual,std::sqrt((*model.R)(i,i)),1.0});
    }
    x.unwhitened_H=x.H;
    x.unwhitened_residual=x.residual;
    auto H=model.whitening->apply_matrix(x.H);
    auto v=model.whitening->apply_vector(x.residual);
    if(!H || !v) return std::nullopt;
    x.H=std::move(*H);x.residual=std::move(*v);
    x.cost=x.residual.squaredNorm();
    if(!std::isfinite(x.cost) || !x.H.allFinite() || !x.residual.allFinite()) return std::nullopt;
    return x;
}

/**
 * @brief Inflate a frozen measurement covariance by Huber row weights.
 * @param covariance Original SPD covariance.
 * @param weights Per-row weights in (0, 1].
 * @return Correlation-preserving inflated covariance, or absence on invalid input.
 */
std::optional<Eigen::MatrixXd> inflate_covariance(
    const Eigen::MatrixXd& covariance,const Eigen::VectorXd& weights) {
    if(covariance.rows()!=covariance.cols() || covariance.rows()!=weights.size()) return std::nullopt;
    Eigen::MatrixXd inflated=covariance;
    for(Eigen::Index i=0;i<weights.size();++i) {
        if(!std::isfinite(weights(i)) || weights(i)<=0.0 || weights(i)>1.0+1e-12) return std::nullopt;
        for(Eigen::Index j=0;j<weights.size();++j) {
            inflated(i,j)=covariance(i,j)/std::sqrt(weights(i)*weights(j));
        }
    }
    if(!inflated.allFinite()) return std::nullopt;
    return inflated;
}

/**
 * @brief Compute unweighted PDOP from an accepted design matrix.
 * @param H Unwhitened geometry/clock design matrix.
 * @return PDOP, or absence if the normal matrix is not SPD.
 */
std::optional<double> geometry_pdop(const Eigen::MatrixXd& H) {
    if(H.rows()<H.cols() || H.cols()<4 || !H.allFinite()) return std::nullopt;
    const Eigen::MatrixXd normal=H.transpose()*H;
    Eigen::LDLT<Eigen::MatrixXd> ldlt(normal);
    if(ldlt.info()!=Eigen::Success || !ldlt.isPositive()) return std::nullopt;
    const Eigen::MatrixXd q=ldlt.solve(Eigen::MatrixXd::Identity(H.cols(),H.cols()));
    if(!q.allFinite()) return std::nullopt;
    const double pdop=std::sqrt(std::max(0.0,q(0,0)+q(1,1)+q(2,2)));
    if(!std::isfinite(pdop)) return std::nullopt;
    return pdop;
}

/**
 * @brief Compute PDOP from one geometry row per satellite.
 * @param H Unweighted design matrix.
 * @param rows Residual rows aligned with H.
 * @param geometry_cols Position, clock and inter-system bias columns.
 * @return PDOP, or absence when the distinct-satellite geometry is invalid.
 * @note Extra frequencies repeat the same line of sight and must not shrink PDOP.
 * Receiver inter-frequency bias columns are omitted from this geometry check.
 */
std::optional<double> geometry_pdop(const Eigen::MatrixXd& H,const std::vector<SppRow>& rows,
    Eigen::Index geometry_cols) {
    if(H.rows()!=static_cast<Eigen::Index>(rows.size()) || geometry_cols<4 ||
       geometry_cols>H.cols()) return std::nullopt;
    std::map<SatelliteId,Eigen::Index> chosen;
    for(Eigen::Index i=0;i<H.rows();++i) {
        const auto& row=rows[static_cast<std::size_t>(i)];
        const auto it=chosen.find(row.satellite);
        if(it==chosen.end() || row.sigma_m<rows[static_cast<std::size_t>(it->second)].sigma_m)
            chosen[row.satellite]=i;
    }
    if(chosen.size()<static_cast<std::size_t>(geometry_cols)) return std::nullopt;
    Eigen::MatrixXd reduced(static_cast<Eigen::Index>(chosen.size()),geometry_cols);
    Eigen::Index out=0;
    for(const auto& item:chosen) reduced.row(out++)=H.row(item.second).head(geometry_cols);
    return geometry_pdop(reduced);
}

/**
 * @brief Compute unweighted post-fit residual RMS.
 * @param residual Unwhitened residual vector in metres.
 * @return RMS in metres, or absence on empty/nonfinite input.
 */
std::optional<double> residual_rms(const Eigen::VectorXd& residual) {
    if(residual.size()==0 || !residual.allFinite()) return std::nullopt;
    const double rms=std::sqrt(residual.squaredNorm()/static_cast<double>(residual.size()));
    if(!std::isfinite(rms)) return std::nullopt;
    return rms;
}

/**
 * @brief Identify the code row with the largest absolute normalized residual.
 * @param rows Post-fit residual rows.
 * @return Satellite and signal, or absence if no finite residual is available.
 */
std::optional<ObservationKey> worst_residual_row(const std::vector<SppRow>& rows) {
    std::optional<ObservationKey> worst;
    double worst_u=-1.0;
    for(const auto& row:rows) {
        if(!std::isfinite(row.residual_m) || !std::isfinite(row.sigma_m) || row.sigma_m<=0.0) continue;
        const double u=std::abs(row.residual_m)/row.sigma_m;
        if(u>worst_u) {
            worst_u=u;
            worst=ObservationKey{row.satellite,row.signal};
        }
    }
    return worst;
}

/**
 * @brief Test whether a WLS state increment satisfies position, clock and ISB tolerances.
 * @param delta State increment vector.
 * @param layout Active multi-constellation clock layout.
 * @param policy Convergence tolerances.
 * @return True if all active components are within tolerance.
 */
bool step_converged(const Eigen::VectorXd& delta,const ClockLayout& layout,const SppPolicy& policy) {
    if(delta.size()!=layout.state_dim) return false;
    if(delta.head<3>().norm()>policy.position_tolerance_m ||
       std::abs(delta(3))>policy.clock_tolerance_m) return false;
    if(layout.galileo_isb_index && std::abs(delta(*layout.galileo_isb_index))>policy.clock_tolerance_m)
        return false;
    if(layout.beidou_isb_index && std::abs(delta(*layout.beidou_isb_index))>policy.clock_tolerance_m)
        return false;
    if(layout.qzss_isb_index && std::abs(delta(*layout.qzss_isb_index))>policy.clock_tolerance_m)
        return false;
    if(layout.glonass_isb_index && std::abs(delta(*layout.glonass_isb_index))>policy.clock_tolerance_m)
        return false;
    for(const auto& item:layout.signal_bias_index)
        if(std::abs(delta(item.second))>policy.clock_tolerance_m) return false;
    return true;
}

/**
 * @brief Extract an optional ISB marginal standard deviation with finite/nonnegative guard.
 * @param covariance Full WLS state covariance.
 * @param index Optional ISB state index.
 * @param valid Set to false if variance is nonfinite or significantly negative.
 * @return Standard deviation in metres, or nullopt if index is absent.
 */
std::optional<double> isb_sigma(const Eigen::MatrixXd& covariance,
                                std::optional<Eigen::Index> index,bool& valid) {
    if(!index) return std::nullopt;
    const double variance=covariance(*index,*index);
    if(!std::isfinite(variance) || variance<-1e-15) {
        valid=false;return std::nullopt;
    }
    return std::sqrt(std::max(0.0,variance));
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

/**
 * @brief Validate solver policy independent of noise callback.
 * @param policy Policy.
 * @return Validity.
 */
static bool valid_spp_solver_policy(const SppPolicy& policy) noexcept {
    const bool valid_convention=policy.reception_time_convention==ReceptionTimeConvention::PhysicalGpst ||
        policy.reception_time_convention==ReceptionTimeConvention::ReceiverLocalTag;
    return valid_convention && !(policy.max_iterations==0 ||
       policy.max_backtracks>30 || !std::isfinite(policy.position_tolerance_m) ||
       policy.position_tolerance_m<=0 || !std::isfinite(policy.clock_tolerance_m) ||
       policy.clock_tolerance_m<=0 || !estimation::valid_wls_policy(policy.wls) ||
       !estimation::valid_covariance_policy(policy.wls.measurement_covariance) ||
       !is_gps_code_signal(policy.clock_reference_signal) ||
       !is_galileo_code_signal(policy.galileo_clock_reference_signal) ||
       !is_beidou_code_signal(policy.beidou_clock_reference_signal) ||
       !is_qzss_code_signal(policy.qzss_clock_reference_signal) ||
       !is_glonass_code_signal(policy.glonass_clock_reference_signal) ||
       policy.max_outer_reweights>20 ||
       !std::isfinite(policy.relative_covariance_tolerance) || policy.relative_covariance_tolerance<=0 ||
       policy.relative_covariance_tolerance>=1 || policy.max_reception_time_updates>10 ||
       !std::isfinite(policy.reception_time_tolerance_s) || policy.reception_time_tolerance_s<1e-9 ||
       !std::isfinite(policy.max_reception_time_correction_s) ||
       policy.max_reception_time_correction_s<=0 ||
       !valid_robust_weighting_policy(policy.robust) ||
       (policy.max_pdop && (!std::isfinite(*policy.max_pdop) || *policy.max_pdop<=0.0)) ||
       (policy.max_residual_rms_m &&
        (!std::isfinite(*policy.max_residual_rms_m) || *policy.max_residual_rms_m<=0.0)) ||
       !std::isfinite(policy.raim_false_alarm) || policy.raim_false_alarm<=0.0 ||
       policy.raim_false_alarm>0.5 || policy.max_fde_exclusions>8 ||
       policy.min_degrees_of_freedom>32 ||
       policy.subset_candidate_satellites==0 || policy.subset_candidate_satellites>12 ||
       policy.subset_max_exclusions==0 || policy.subset_max_exclusions>4 ||
       !std::isfinite(policy.subset_inlier_sigma) || policy.subset_inlier_sigma<=0.0 ||
       !std::isfinite(policy.subset_separation_m) || policy.subset_separation_m<=0.0 ||
       policy.subset_min_satellites>32);
}

/**
 * @brief Compute an upper-tail chi-square quantile for RAIM gating.
 * @param degrees_of_freedom Positive residual degrees of freedom.
 * @param false_alarm Upper-tail probability in (0, 0.5].
 * @return Quantile q such that P(X > q) ~= false_alarm, or absence on invalid input.
 */
std::optional<double> spp_raim_chi2_threshold(
    Eigen::Index degrees_of_freedom, double false_alarm) noexcept {
    if(degrees_of_freedom<1 || !std::isfinite(false_alarm) ||
       false_alarm<=0.0 || false_alarm>0.5) {
        return std::nullopt;
    }
    double lo=0.0;
    double hi=12.0;
    for(int i=0;i<80;++i) {
        const double mid=0.5*(lo+hi);
        const double survival=0.5*std::erfc(mid/std::sqrt(2.0));
        if(survival>false_alarm) lo=mid;
        else hi=mid;
    }
    const double z=0.5*(lo+hi);
    const double dof=static_cast<double>(degrees_of_freedom);
    const double h=2.0/(9.0*dof);
    const double q=dof*std::pow(1.0-h+z*std::sqrt(h),3);
    if(!std::isfinite(q) || q<=0.0) return std::nullopt;
    return q;
}

/** @brief Validate built-in SPP policy. @param policy Policy. @return Validity. */
bool valid_spp_policy(const SppPolicy& policy) noexcept {
    return valid_spp_solver_policy(policy) && gnss::valid_code_noise_policy(policy.noise);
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
 * @param selected Optional already selected context; no epoch advancement when present.
 * @return Solution and conditional covariance only on convergence; explicit diagnostics otherwise.
 * @note No state is transferred between calls. Distinct satellites and rank are checked.
 * @see docs/mathematical-reference.md, Phase 1.6.
 */
static SppResult solve_spp_impl(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,bool multicode,const SppPolicy& policy,
    const EpochProductContext* selected=nullptr) {
    SppResult result;
    if(!path || !noise || !std::isfinite(clock_seed_m) || !valid_spp_solver_policy(policy))
        return result;
    std::optional<EpochProductContext> initial_context;
    if(selected) {
        initial_context=selector.restrict_observables(*selected,{true,false,false});
        if(!initial_context) {
            result.status=SppStatus::InsufficientCode;return result;
        }
    } else {
        auto code_requests=requests;
        for(auto& r:code_requests) r.required={r.required.code,false,false};
        result.selection=selector.begin_epoch(reception,available_at,seed,code_requests);
        if(!result.selection->context) {
            result.status=result.selection->status==EpochProductStatus::NoEligibleObservations?
                SppStatus::InsufficientCode:SppStatus::ProductSelectionFailed;
            return result;
        }
        initial_context=result.selection->context;
    }
    const auto initial=*initial_context;
    const auto mode=initial.mode();
    const auto epoch_time=initial.epoch_time();
    auto active_initial=initial;
    auto current_reception=initial.reception_time();
    auto antenna=seed;
    double clock=clock_seed_m;
    double galileo_isb=0.0;
    double beidou_isb=0.0;
    double qzss_isb=0.0;
    double glonass_isb=0.0;
    std::map<SignalId,double> signal_bias;
    std::size_t reweights_this_time=0;
    std::set<ObservationKey> fde_excluded;
    std::size_t fde_excluded_count=0;
    auto model=screen(selector,active_initial,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,path,noise,multicode,policy,fde_excluded);
    for(;;) {
        result.accepted_noise=model.noise;
        result.accepted_correction_contexts=model.contexts;
        result.ionosphere_covariance_diagnostics=model.ionosphere_diagnostics;
        result.noise_diagnostics=model.diagnostics;
        result.exclusions=model.exclusions;
        if(model.status!=SppStatus::Success) {result.status=model.status;return result;}
        auto plan=*model.context;
        const auto& layout=model.layout;
        if(!layout.galileo_isb_index) galileo_isb=0.0;
        if(!layout.beidou_isb_index) beidou_isb=0.0;
        if(!layout.qzss_isb_index) qzss_isb=0.0;
        if(!layout.glonass_isb_index) glonass_isb=0.0;
        sync_signal_bias(signal_bias,layout);
        const Eigen::VectorXd ones=Eigen::VectorXd::Ones(static_cast<Eigen::Index>(model.noise.size()));
        auto current=linearize(plan,model,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,path);
        if(!current) {result.status=SppStatus::ModelUnavailable;return result;}
        for(std::size_t iteration=0;;++iteration) {
            auto fit=estimation::solve_wls(current->H,current->residual,ones,policy.wls);
            result.linear_diagnostics=fit;
            if(fit.status!=estimation::WlsStatus::Success) {
                result.status=map_status(fit.status);return result;
            }
            const Eigen::VectorXd delta=*fit.increment;
            if(step_converged(delta,layout,policy)) {
                auto refreshed=selector.refresh_available_links(active_initial,antenna);
                result.outer_product_diagnostics=refreshed.diagnostics;
                ScreenedEpoch final_model;
                if(refreshed.context) final_model=screen(selector,*refreshed.context,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,path,noise,multicode,policy,fde_excluded);
                result.final_noise_diagnostics=final_model.diagnostics;
                result.final_ionosphere_covariance_diagnostics=final_model.ionosphere_diagnostics;
                result.final_screen_exclusions=final_model.exclusions;
                result.final_relative_covariance_change=covariance_change(model,final_model);
                result.final_weight_consistent=result.final_relative_covariance_change &&
                    *result.final_relative_covariance_change<=policy.relative_covariance_tolerance;
                if(!*result.final_weight_consistent && policy.max_outer_reweights>0) {
                    if(reweights_this_time>=policy.max_outer_reweights || final_model.status!=SppStatus::Success) {
                        result.status=SppStatus::ReweightingNonConvergence;return result;
                    }
                    model=std::move(final_model);++reweights_this_time;++result.outer_reweights;break;
                }
                if(policy.reception_time_convention==ReceptionTimeConvention::ReceiverLocalTag) {
                    const double clock_bias_s=clock/kSpeedOfLightMps;
                    if(!std::isfinite(clock_bias_s) ||
                       std::abs(clock_bias_s)>policy.max_reception_time_correction_s) {
                        result.status=SppStatus::ReceptionTimeNonConvergence;return result;
                    }
                    const double shift_ns_d=clock_bias_s*static_cast<double>(kNanosecondsPerSecond);
                    if(!std::isfinite(shift_ns_d) ||
                       std::abs(shift_ns_d)>=static_cast<double>(std::numeric_limits<std::int64_t>::max()/2)) {
                        result.status=SppStatus::ReceptionTimeNonConvergence;return result;
                    }
                    GnssTime target_reception=epoch_time;
                    try {
                        target_reception=epoch_time.add_ns(-static_cast<std::int64_t>(std::llround(shift_ns_d)));
                    } catch(const std::overflow_error&) {
                        result.status=SppStatus::ReceptionTimeNonConvergence;return result;
                    }
                    if(std::abs(target_reception.difference_seconds(current_reception))>
                       policy.reception_time_tolerance_s) {
                        if(result.reception_time_updates>=policy.max_reception_time_updates) {
                            result.status=SppStatus::ReceptionTimeNonConvergence;return result;
                        }
                        auto time_refreshed=selector.refresh_available_links_at_reception(
                            initial,antenna,target_reception,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
                        result.reception_time_diagnostics=time_refreshed.diagnostics;
                        if(!time_refreshed.context) {
                            result.status=time_refreshed.status==EpochProductStatus::GeometryFailure?
                                SppStatus::GeometryFailure:SppStatus::ReceptionTimeNonConvergence;
                            return result;
                        }
                        active_initial=*time_refreshed.context;
                        current_reception=target_reception;
                        reweights_this_time=0;
                        ++result.reception_time_updates;
                        model=screen(selector,active_initial,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,path,noise,multicode,policy,fde_excluded);
                        break;
                    }
                }
                ScreenedEpoch original_model=model;
                const auto l2_antenna=antenna;
                const double l2_clock=clock;
                const double l2_galileo_isb=galileo_isb;
                const double l2_beidou_isb=beidou_isb;
                const double l2_qzss_isb=qzss_isb;
                const double l2_glonass_isb=glonass_isb;
                const auto l2_signal_bias=signal_bias;
                const auto l2_plan=plan;
                const auto l2_current=*current;
                const auto l2_fit=fit;
                std::size_t irls_iterations=0;
                bool irls_converged=policy.robust.method!=RobustWeighting::Huber;
                bool huber_fallback=false;
                Eigen::VectorXd weights=Eigen::VectorXd::Ones(static_cast<Eigen::Index>(model.noise.size()));
                if(policy.robust.method==RobustWeighting::Huber) {
                    irls_converged=false;
                    for(std::size_t pass=0;pass<policy.robust.max_iterations;++pass) {
                        bool any_changed=false;
                        for(Eigen::Index i=0;i<weights.size();++i) {
                            const double sigma=std::sqrt(std::max((*original_model.R)(i,i),0.0));
                            const double w=huber_weight(current->unwhitened_residual(i)/sigma,
                                policy.robust.huber_threshold,policy.robust.min_weight);
                            if(std::abs(w-weights(i))>1e-12) any_changed=true;
                            weights(i)=w;
                        }
                        if(!any_changed) {
                            irls_converged=true;
                            break;
                        }
                        auto inflated=inflate_covariance(*original_model.R,weights);
                        if(!inflated) {result.status=SppStatus::InvalidCovariance;return result;}
                        model.R=*inflated;
                        model.whitening=estimation::make_measurement_whitening(*model.R,policy.wls.measurement_covariance);
                        if(!model.whitening) {result.status=SppStatus::InvalidCovariance;return result;}
                        auto next=linearize(plan,model,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,path);
                        if(!next) {result.status=SppStatus::ModelUnavailable;return result;}
                        current=std::move(next);
                        bool reconverged=false;
                        for(std::size_t iteration=0;iteration<=policy.max_iterations;++iteration) {
                            auto robust_fit=estimation::solve_wls(current->H,current->residual,ones,policy.wls);
                            result.linear_diagnostics=robust_fit;
                            if(robust_fit.status!=estimation::WlsStatus::Success) {
                                huber_fallback=true;break;
                            }
                            const Eigen::VectorXd delta=*robust_fit.increment;
                            if(step_converged(delta,layout,policy)) {
                                fit=robust_fit;
                                reconverged=true;
                                break;
                            }
                            if(iteration==policy.max_iterations) break;
                            bool accepted_step=false;
                            double scale=1.0;
                            for(std::size_t trial=0;trial<=policy.max_backtracks;++trial,scale*=0.5) {
                                auto candidate=displaced(antenna,mode,scale*delta.head<3>());
                                const double candidate_clock=clock+scale*delta(3);
                                const double candidate_gal_isb=layout.galileo_isb_index?
                                    (galileo_isb+scale*delta(*layout.galileo_isb_index)):0.0;
                                const double candidate_bds_isb=layout.beidou_isb_index?
                                    (beidou_isb+scale*delta(*layout.beidou_isb_index)):0.0;
                                const double candidate_qzs_isb=layout.qzss_isb_index?
                                    (qzss_isb+scale*delta(*layout.qzss_isb_index)):0.0;
                                const double candidate_glo_isb=layout.glonass_isb_index?
                                    (glonass_isb+scale*delta(*layout.glonass_isb_index)):0.0;
                                const auto candidate_bias=stepped_signal_bias(signal_bias,layout,delta,scale);
                                if(!std::isfinite(candidate_clock) || !std::isfinite(candidate_gal_isb) ||
                                   !std::isfinite(candidate_bds_isb) ||
                                   !std::isfinite(candidate_qzs_isb) ||
                                   !std::isfinite(candidate_glo_isb) || !candidate_bias) continue;
                                auto locked=selector.relinearize(plan,candidate);
                                if(!locked.context) continue;
                                auto trial_lin=linearize(*locked.context,model,candidate_clock,
                                    candidate_gal_isb,candidate_bds_isb,candidate_qzs_isb,
                                    candidate_glo_isb,*candidate_bias,path);
                                if(!trial_lin) continue;
                                if(trial_lin->cost>=current->cost) {
                                    const double roundoff=64*std::numeric_limits<double>::epsilon()*
                                        std::max(1.0,current->cost);
                                    if(trial_lin->cost-current->cost>roundoff) continue;
                                }
                                antenna=std::move(candidate);
                                clock=candidate_clock;
                                galileo_isb=candidate_gal_isb;
                                beidou_isb=candidate_bds_isb;
                                qzss_isb=candidate_qzs_isb;
                                glonass_isb=candidate_glo_isb;
                                signal_bias=*candidate_bias;
                                plan=*locked.context;
                                current=std::move(trial_lin);
                                accepted_step=true;
                                ++result.iterations;
                                break;
                            }
                            if(!accepted_step) {huber_fallback=true;break;}
                        }
                        if(huber_fallback) break;
                        if(!reconverged) {huber_fallback=true;break;}
                        ++irls_iterations;
                    }
                    if(!irls_converged) {
                        bool any_changed=false;
                        for(Eigen::Index i=0;i<weights.size();++i) {
                            const double sigma=std::sqrt(std::max((*original_model.R)(i,i),0.0));
                            const double w=huber_weight(current->unwhitened_residual(i)/sigma,
                                policy.robust.huber_threshold,policy.robust.min_weight);
                            if(std::abs(w-weights(i))>1e-12) any_changed=true;
                            weights(i)=w;
                        }
                        irls_converged=!any_changed;
                    }
                    if(huber_fallback) {
                        /* Keep the converged L2 fix and let the quality gates decide. */
                        antenna=l2_antenna;
                        clock=l2_clock;
                        galileo_isb=l2_galileo_isb;
                        beidou_isb=l2_beidou_isb;
                        qzss_isb=l2_qzss_isb;
                        glonass_isb=l2_glonass_isb;
                        signal_bias=l2_signal_bias;
                        plan=l2_plan;
                        current=l2_current;
                        fit=l2_fit;
                        model=original_model;
                        weights=Eigen::VectorXd::Ones(static_cast<Eigen::Index>(model.noise.size()));
                        irls_converged=false;
                    }
                }
                for(Eigen::Index i=0;i<weights.size();++i) {
                    current->rows[static_cast<std::size_t>(i)].residual_m=current->unwhitened_residual(i);
                    current->rows[static_cast<std::size_t>(i)].sigma_m=
                        std::sqrt(std::max((*original_model.R)(i,i),0.0));
                    current->rows[static_cast<std::size_t>(i)].weight=weights(i);
                }
                const Eigen::Index geometry_cols=layout.state_dim-
                    static_cast<Eigen::Index>(layout.signal_bias_index.size());
                const auto pdop=geometry_pdop(current->unwhitened_H,current->rows,geometry_cols);
                const auto rms=residual_rms(current->unwhitened_residual);
                auto raim_whitened=original_model.whitening->apply_vector(current->unwhitened_residual);
                if(!pdop || !rms || !raim_whitened) {result.status=SppStatus::NumericalFailure;return result;}
                const double raim_statistic=raim_whitened->squaredNorm();
                const Eigen::Index dof=current->H.rows()-current->H.cols();
                bool quality_ok=true;
                SppStatus quality_status=SppStatus::Success;
                if(policy.max_pdop && *pdop>*policy.max_pdop) {
                    quality_ok=false;
                    quality_status=SppStatus::PoorGeometry;
                }
                if(policy.min_degrees_of_freedom>0 &&
                   dof<static_cast<Eigen::Index>(policy.min_degrees_of_freedom)) {
                    quality_ok=false;
                    quality_status=SppStatus::IntegrityFailure;
                }
                if(policy.max_residual_rms_m && *rms>*policy.max_residual_rms_m) {
                    quality_ok=false;
                    quality_status=SppStatus::IntegrityFailure;
                }
                if(policy.enable_raim && dof>=1) {
                    const auto threshold=spp_raim_chi2_threshold(dof,policy.raim_false_alarm);
                    if(!threshold) {result.status=SppStatus::NumericalFailure;return result;}
                    if(raim_statistic>*threshold) {
                        quality_ok=false;
                        quality_status=SppStatus::IntegrityFailure;
                    }
                }
                if(!quality_ok) {
                    const auto worst=worst_residual_row(current->rows);
                    if(quality_status==SppStatus::IntegrityFailure && worst &&
                       fde_excluded_count<policy.max_fde_exclusions &&
                       model.noise.size()>static_cast<std::size_t>(layout.state_dim)) {
                        fde_excluded.insert(*worst);
                        ++fde_excluded_count;
                        auto refreshed=selector.refresh_available_links(active_initial,antenna);
                        if(!refreshed.context) {
                            result.status=SppStatus::IntegrityFailure;return result;
                        }
                        model=screen(selector,*refreshed.context,clock,galileo_isb,beidou_isb,qzss_isb,glonass_isb,signal_bias,
                            path,noise,multicode,policy,fde_excluded);
                        reweights_this_time=0;
                        break;
                    }
                    result.status=quality_status;
                    return result;
                }
                const auto& state=selected_antenna(antenna,mode);
                std::map<SignalId,SppReceiverBiasCalibration> applied;
                for(const auto& row:model.noise)
                    if(row.signal!=policy.clock_reference_signal &&
                       row.signal!=policy.galileo_clock_reference_signal &&
                       row.signal!=policy.beidou_clock_reference_signal &&
                       row.signal!=policy.qzss_clock_reference_signal &&
                       row.signal!=policy.glonass_clock_reference_signal &&
                       policy.receiver_bias_calibration.count(row.signal))
                        applied.emplace(row.signal,policy.receiver_bias_calibration.at(row.signal));
                const auto time_status=policy.reception_time_convention==ReceptionTimeConvention::ReceiverLocalTag?
                    ReceptionTimeStatus::ClockCorrectedPhysicalGpst:
                    ReceptionTimeStatus::CallerAttestedPhysicalGpst;
                const SignalId ref_sig=layout.has_gps?policy.clock_reference_signal:
                    (layout.has_galileo?policy.galileo_clock_reference_signal:
                     (layout.has_beidou?policy.beidou_clock_reference_signal:
                      (layout.has_qzss?policy.qzss_clock_reference_signal:
                       policy.glonass_clock_reference_signal)));
                const Eigen::Matrix4d cov4=fit.covariance->topLeftCorner<4,4>();
                bool cov_ok=true;
                const std::optional<double> gal_isb_out=layout.galileo_isb_index?
                    std::optional<double>(galileo_isb):std::nullopt;
                const std::optional<double> gal_isb_sig=isb_sigma(*fit.covariance,layout.galileo_isb_index,cov_ok);
                const std::optional<double> bds_isb_out=layout.beidou_isb_index?
                    std::optional<double>(beidou_isb):std::nullopt;
                const std::optional<double> bds_isb_sig=isb_sigma(*fit.covariance,layout.beidou_isb_index,cov_ok);
                if(!cov_ok) {result.status=SppStatus::InvalidCovariance;return result;}
                const std::optional<SignalId> gal_ref=layout.has_galileo?
                    std::optional<SignalId>(policy.galileo_clock_reference_signal):std::nullopt;
                const std::optional<SignalId> bds_ref=layout.has_beidou?
                    std::optional<SignalId>(policy.beidou_clock_reference_signal):std::nullopt;
                const std::string frame=mode==ProductMode::Broadcast?
                    broadcast_frame(layout.has_gps,layout.has_galileo,layout.has_qzss,layout.has_glonass):
                    antenna.precise_frame;
                const std::string clock_datum=mode==ProductMode::Broadcast?
                    broadcast_clock_datum(layout.has_gps,layout.has_galileo,layout.has_beidou,
                        layout.has_qzss,layout.has_glonass):
                    plan.transition().current_datum;
                std::size_t downweighted_count=0;
                for(const auto& row:current->rows) if(row.weight<1.0) ++downweighted_count;
                result.solution=SppSolution{state.position_ecef_m,clock,cov4,mode,
                    frame,clock_datum,current_reception,current->rows,current->cost,
                    current->H.rows()-current->H.cols(),current->frozen_path_jacobian,model.distinct_satellites,*model.R,
                    ref_sig,policy.receiver_id,std::move(applied),
                    model.whitening->condition_number(),epoch_time,time_status,
                    gal_isb_out,gal_isb_sig,gal_ref,
                    bds_isb_out,bds_isb_sig,bds_ref,*fit.covariance,
                    *pdop,*rms,raim_statistic,irls_iterations,downweighted_count,irls_converged,
                    fde_excluded_count};
                for(const auto& item:layout.signal_bias_index) {
                    result.solution->estimated_signal_bias_m[item.first]=
                        signal_bias_m(item.first,signal_bias);
                    const auto sigma=isb_sigma(*fit.covariance,item.second,cov_ok);
                    if(!cov_ok || !sigma) {result.status=SppStatus::InvalidCovariance;return result;}
                    result.solution->estimated_signal_bias_sigma_m[item.first]=*sigma;
                }
                if(layout.qzss_isb_index) {
                    result.solution->qzss_isb_m=qzss_isb;
                    result.solution->qzss_isb_sigma_m=isb_sigma(*fit.covariance,layout.qzss_isb_index,cov_ok);
                    result.solution->qzss_clock_reference_signal=policy.qzss_clock_reference_signal;
                } else if(layout.has_qzss) {
                    result.solution->qzss_clock_reference_signal=policy.qzss_clock_reference_signal;
                }
                if(layout.glonass_isb_index) {
                    result.solution->glonass_isb_m=glonass_isb;
                    result.solution->glonass_isb_sigma_m=isb_sigma(*fit.covariance,layout.glonass_isb_index,cov_ok);
                    result.solution->glonass_clock_reference_signal=policy.glonass_clock_reference_signal;
                } else if(layout.has_glonass) {
                    result.solution->glonass_clock_reference_signal=policy.glonass_clock_reference_signal;
                }
                if(!cov_ok) {result.status=SppStatus::InvalidCovariance;return result;}
                result.status=SppStatus::Success;return result;
            }
            if(iteration==policy.max_iterations) {result.status=SppStatus::NonConvergence;return result;}
            bool accepted=false,model_available=false,local_available=false,geometry_failure=false;
            double scale=1.0;
            for(std::size_t trial=0;trial<=policy.max_backtracks;++trial,scale*=0.5) {
                auto candidate=displaced(antenna,mode,scale*delta.head<3>());
                const double candidate_clock=clock+scale*delta(3);
                const double candidate_gal_isb=layout.galileo_isb_index?
                    (galileo_isb+scale*delta(*layout.galileo_isb_index)):0.0;
                const double candidate_bds_isb=layout.beidou_isb_index?
                    (beidou_isb+scale*delta(*layout.beidou_isb_index)):0.0;
                const double candidate_qzs_isb=layout.qzss_isb_index?
                    (qzss_isb+scale*delta(*layout.qzss_isb_index)):0.0;
                const double candidate_glo_isb=layout.glonass_isb_index?
                    (glonass_isb+scale*delta(*layout.glonass_isb_index)):0.0;
                const auto candidate_bias=stepped_signal_bias(signal_bias,layout,delta,scale);
                if(!std::isfinite(candidate_clock) || !std::isfinite(candidate_gal_isb) ||
                   !std::isfinite(candidate_bds_isb) || !std::isfinite(candidate_qzs_isb) ||
                   !std::isfinite(candidate_glo_isb) || !candidate_bias) continue;
                auto locked=selector.relinearize(plan,candidate);
                bool refreshed=false;
                if(!locked.context && mode==ProductMode::Precise) {
                    locked=selector.refresh_local_context(plan,candidate);
                    refreshed=locked.context.has_value();
                }
                if(!locked.context) {
                    geometry_failure=geometry_failure || locked.status==EpochProductStatus::GeometryFailure;
                    result.local_diagnostics=locked.diagnostics;continue;
                }
                local_available=true;
                auto next=linearize(*locked.context,model,candidate_clock,candidate_gal_isb,candidate_bds_isb,
                    candidate_qzs_isb,candidate_glo_isb,*candidate_bias,path);
                if(!next) continue;
                model_available=true;
                if(next->cost>=current->cost) {
                    const double roundoff=64*std::numeric_limits<double>::epsilon()*
                        std::max(1.0,current->cost);
                    if(next->cost-current->cost>roundoff) continue;
                    const auto check=estimation::solve_wls(next->H,next->residual,ones,policy.wls);
                    if(!check.increment || !step_converged(*check.increment,layout,policy)) continue;
                }
                if(refreshed) ++result.context_refreshes;
                antenna=std::move(candidate);
                clock=candidate_clock;
                galileo_isb=candidate_gal_isb;
                beidou_isb=candidate_bds_isb;
                qzss_isb=candidate_qzs_isb;
                glonass_isb=candidate_glo_isb;
                signal_bias=*candidate_bias;
                plan=*locked.context;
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

/**
 * @brief Keep only links whose satellites belong to a candidate consensus set.
 * @param selector Session selector.
 * @param pool Full selected epoch.
 * @param satellites Candidate satellite identities.
 * @return Restricted context, or absence when the subset is empty or invalid.
 */
std::optional<EpochProductContext> restrict_satellites(
    const EpochProductSelector& selector,const EpochProductContext& pool,
    const std::set<SatelliteId>& satellites) {
    std::vector<std::size_t> indices;
    for(std::size_t i=0;i<pool.links().size();++i) {
        if(satellites.count(pool.links()[i].request.observation.satellite))
            indices.push_back(i);
    }
    if(indices.empty()) return std::nullopt;
    return selector.restrict_links(pool,indices);
}

/**
 * @brief Horizontal separation of two ECEF positions in the local ENU frame.
 * @param a First ECEF position in metres.
 * @param b Second ECEF position in metres.
 * @return Horizontal distance in metres.
 */
double horizontal_separation_m(const Eigen::Vector3d& a,const Eigen::Vector3d& b) {
    const atlas::LocalFrame local(atlas::ecef_to_geodetic(a));
    const auto enu=local.ecef_to_enu(b);
    return std::hypot(enu.x(),enu.y());
}

/**
 * @brief Count distinct constellations represented by a satellite set.
 * @param satellites Satellite identities.
 * @return Number of GPS, Galileo and BeiDou constellations present.
 */
std::size_t constellation_count(const std::set<SatelliteId>& satellites) {
    bool gps=false,galileo=false,beidou=false,qzss=false,glonass=false;
    for(const auto& sat:satellites) {
        gps=gps || sat.constellation==Constellation::Gps;
        galileo=galileo || sat.constellation==Constellation::Galileo;
        beidou=beidou || sat.constellation==Constellation::Beidou;
        qzss=qzss || sat.constellation==Constellation::Qzss;
        glonass=glonass || sat.constellation==Constellation::Glonass;
    }
    return static_cast<std::size_t>(gps)+static_cast<std::size_t>(galileo)+
        static_cast<std::size_t>(beidou)+static_cast<std::size_t>(qzss)+
        static_cast<std::size_t>(glonass);
}

/**
 * @brief Collect satellites that remain inliers at a candidate position and clock.
 * @param selector Session selector.
 * @param pool Full selected epoch.
 * @param solution Candidate SPP solution.
 * @param path Deterministic path evaluator.
 * @param noise Code-noise evaluator.
 * @param policy Solver policy, including the inlier sigma gate.
 * @return Distinct inlier satellites.
 */
std::set<SatelliteId> consensus_inliers(
    EpochProductSelector& selector,const EpochProductContext& pool,const SppSolution& solution,
    const SppPathEvaluator& path,const SppStochasticEvaluator& noise,const SppPolicy& policy) {
    std::set<SatelliteId> inliers;
    EpochAntennaKinematics antenna;
    if(pool.mode()==ProductMode::Broadcast)
        antenna.broadcast=AntennaKinematics{solution.position_ecef_m,Eigen::Vector3d::Zero()};
    else {
        antenna.precise=AntennaKinematics{solution.position_ecef_m,Eigen::Vector3d::Zero()};
        antenna.precise_frame=solution.frame;
    }
    const auto refreshed=selector.refresh_available_links(pool,antenna);
    if(!refreshed.context) return inliers;
    for(const auto& link:refreshed.context->links()) {
        const auto& observation=link.request.observation;
        auto terms=path(link);
        if(!terms || !valid_terms(*terms)) continue;
        auto bias=receiver_bias(observation.signal,refreshed.context->reception_time(),policy);
        const bool estimate=!bias && estimated_signal(observation.signal,policy);
        if(estimate) bias=std::make_pair(0.0,0.0);
        if(!bias) continue;
        terms->corrections.other_code_m+=bias->first;
        double row_clock=solution.clock_bias_m;
        if(observation.satellite.constellation==Constellation::Galileo && solution.galileo_isb_m)
            row_clock+=*solution.galileo_isb_m;
        else if(observation.satellite.constellation==Constellation::Beidou && solution.beidou_isb_m)
            row_clock+=*solution.beidou_isb_m;
        else if(observation.satellite.constellation==Constellation::Qzss && solution.qzss_isb_m)
            row_clock+=*solution.qzss_isb_m;
        else if(observation.satellite.constellation==Constellation::Glonass && solution.glonass_isb_m)
            row_clock+=*solution.glonass_isb_m;
        if(estimate)
            row_clock+=signal_bias_m(observation.signal,solution.estimated_signal_bias_m);
        const auto predicted=predict_epoch_link(link,{row_clock},terms->corrections,std::nullopt).pseudorange;
        if(predicted.status!=ObservationStatus::Success || !predicted.value) continue;
        auto report=noise(link,terms->correction_context);
        if(report.status!=CodeNoiseStatus::Success || !report.terms) continue;
        const auto assembled=assemble_code_covariance({*report.terms});
        if(!assembled || assembled->rows()!=1) continue;
        const double sigma=std::sqrt(std::max((*assembled)(0,0),0.0));
        if(!(sigma>0.0) || !std::isfinite(predicted.value->residual)) continue;
        if(std::abs(predicted.value->residual)<=policy.subset_inlier_sigma*sigma)
            inliers.insert(observation.satellite);
    }
    return inliers;
}

/**
 * @brief Solve one consensus subset, falling back from Huber NoDescent to L2.
 * @param selector Session selector.
 * @param pool Full selected epoch.
 * @param seed Antenna seed.
 * @param clock_seed_m Receiver clock seed in metres.
 * @param satellites Candidate satellite set.
 * @param path Deterministic path evaluator.
 * @param noise Code-noise evaluator.
 * @param policy Consensus policy; greedy FDE is disabled for the subset solve.
 * @param multicode True to retain multiple signals per satellite.
 * @return Subset SPP result.
 */
SppResult solve_consensus_subset(
    EpochProductSelector& selector,const EpochProductContext& pool,
    const EpochAntennaKinematics& seed,double clock_seed_m,const std::set<SatelliteId>& satellites,
    const SppPathEvaluator& path,const SppStochasticEvaluator& noise,const SppPolicy& policy,
    bool multicode) {
    const auto subset=restrict_satellites(selector,pool,satellites);
    if(!subset) {
        SppResult failed;
        failed.status=SppStatus::InsufficientCode;
        return failed;
    }
    SppPolicy local=policy;
    local.enable_subset_consensus=false;
    local.max_fde_exclusions=0;
    auto result=solve_spp_impl(selector,pool.reception_time(),pool.reception_time(),seed,clock_seed_m,
        {},path,noise,multicode,local,&*subset);
    if(result.status==SppStatus::NoDescent && local.robust.method==RobustWeighting::Huber) {
        local.robust.method=RobustWeighting::None;
        result=solve_spp_impl(selector,pool.reception_time(),pool.reception_time(),seed,clock_seed_m,
            {},path,noise,multicode,local,&*subset);
    }
    return result;
}

/**
 * @brief Search leave-k-out and constellation-pair seeds, then accept a separated consensus set.
 * @param selector Session selector, advanced once for this epoch.
 * @param reception Physical reception GPST.
 * @param available_at Broadcast information cutoff.
 * @param seed Caller-supplied approximate antenna state.
 * @param clock_seed_m Approximate receiver clock offset in metres.
 * @param requests Raw observations and independent health.
 * @param path Deterministic path evaluator.
 * @param noise Code-noise evaluator.
 * @param multicode True to retain multiple signals per satellite.
 * @param policy Solver policy with subset consensus enabled.
 * @param selected Optional already selected context.
 * @return Consensus solution, or IntegrityFailure when no unique consistent subset exists.
 */
SppResult solve_subset_consensus(
    EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,bool multicode,const SppPolicy& policy,
    const EpochProductContext* selected) {
    SppResult result;
    std::optional<EpochProductContext> pool;
    if(selected) {
        pool=selector.restrict_observables(*selected,{true,false,false});
        if(!pool) {
            result.status=SppStatus::InsufficientCode;
            return result;
        }
    } else {
        auto code_requests=requests;
        for(auto& request:code_requests) request.required={request.required.code,false,false};
        result.selection=selector.begin_epoch(reception,available_at,seed,code_requests);
        if(!result.selection->context) {
            result.status=result.selection->status==EpochProductStatus::NoEligibleObservations?
                SppStatus::InsufficientCode:SppStatus::ProductSelectionFailed;
            return result;
        }
        pool=result.selection->context;
    }

    std::set<SatelliteId> all_satellites;
    for(const auto& link:pool->links())
        all_satellites.insert(link.request.observation.satellite);
    const std::size_t available_constellations=constellation_count(all_satellites);

    SppPolicy explore=policy;
    explore.enable_subset_consensus=false;
    explore.max_fde_exclusions=0;
    explore.enable_raim=false;
    explore.max_pdop.reset();
    explore.max_residual_rms_m.reset();
    explore.min_degrees_of_freedom=0;
    auto explored=solve_consensus_subset(selector,*pool,seed,clock_seed_m,all_satellites,
        path,noise,explore,multicode);

    std::vector<std::pair<double,SatelliteId>> ranked;
    if(explored.solution) {
        std::map<SatelliteId,double> scores;
        for(const auto& row:explored.solution->rows) {
            auto& score=scores[row.satellite];
            score=std::max(score,std::abs(row.residual_m));
        }
        std::vector<SatelliteId> worst;
        for(const auto& item:scores) worst.push_back(item.first);
        std::sort(worst.begin(),worst.end(),[&](SatelliteId a,SatelliteId b) {
            return scores[a]>scores[b];
        });
        if(worst.size()>policy.subset_candidate_satellites)
            worst.resize(policy.subset_candidate_satellites);
        for(const auto& sat:worst) {
            auto reduced=all_satellites;
            reduced.erase(sat);
            const auto loo=solve_consensus_subset(selector,*pool,seed,clock_seed_m,reduced,
                path,noise,explore,multicode);
            double shift=scores[sat];
            if(loo.solution)
                shift=std::max(shift,(loo.solution->position_ecef_m-
                    explored.solution->position_ecef_m).norm());
            ranked.push_back({shift,sat});
        }
        std::sort(ranked.begin(),ranked.end(),[](const auto& a,const auto& b) {
            return a.first>b.first;
        });
    } else {
        for(const auto& sat:all_satellites) ranked.push_back({0.0,sat});
        if(ranked.size()>policy.subset_candidate_satellites)
            ranked.resize(policy.subset_candidate_satellites);
    }

    std::vector<SatelliteId> candidates;
    for(const auto& item:ranked) candidates.push_back(item.second);

    std::vector<std::set<SatelliteId>> seeds;
    seeds.push_back(all_satellites);
    if(explored.solution) {
        auto explored_inliers=consensus_inliers(selector,*pool,*explored.solution,path,noise,policy);
        if(explored_inliers.size()>=4) seeds.push_back(std::move(explored_inliers));
    }
    const std::size_t n=candidates.size();
    const std::size_t max_k=std::min(policy.subset_max_exclusions,n);
    for(std::size_t i=0;i<n;++i) {
        auto reduced=all_satellites;
        reduced.erase(candidates[i]);
        seeds.push_back(std::move(reduced));
    }
    if(max_k>=2) {
        for(std::size_t i=0;i<n;++i) for(std::size_t j=i+1;j<n;++j) {
            auto reduced=all_satellites;
            reduced.erase(candidates[i]);
            reduced.erase(candidates[j]);
            seeds.push_back(std::move(reduced));
        }
    }
    if(max_k>=3) {
        for(std::size_t i=0;i<n;++i) for(std::size_t j=i+1;j<n;++j)
            for(std::size_t k=j+1;k<n;++k) {
                auto reduced=all_satellites;
                reduced.erase(candidates[i]);
                reduced.erase(candidates[j]);
                reduced.erase(candidates[k]);
                seeds.push_back(std::move(reduced));
            }
    }
    if(available_constellations>=2) {
        for(const auto drop:{Constellation::Gps,Constellation::Galileo,Constellation::Beidou,
                             Constellation::Qzss,Constellation::Glonass}) {
            std::set<SatelliteId> reduced;
            for(const auto& sat:all_satellites)
                if(sat.constellation!=drop) reduced.insert(sat);
            if(constellation_count(reduced)>=2) seeds.push_back(std::move(reduced));
        }
    }
    if(all_satellites.size()<=14) {
        std::vector<SatelliteId> ordered(all_satellites.begin(),all_satellites.end());
        const std::size_t m=ordered.size();
        for(std::size_t a=0;a<m;++a) for(std::size_t b=a+1;b<m;++b)
            for(std::size_t c=b+1;c<m;++c) for(std::size_t d=c+1;d<m;++d)
                seeds.push_back({ordered[a],ordered[b],ordered[c],ordered[d]});
    }

    struct Eligible {
        SppResult result;
        std::set<SatelliteId> inliers;
    };
    std::vector<Eligible> eligible;
    std::vector<Eligible> competitors;
    SppPolicy competitor_policy=policy;
    competitor_policy.max_residual_rms_m.reset();
    const std::size_t min_sats=policy.subset_min_satellites==0?
        static_cast<std::size_t>(4+policy.min_degrees_of_freedom):
        policy.subset_min_satellites;
    std::set<std::set<SatelliteId>> seen;
    auto usable=[&](const SppResult& candidate) {
        if(candidate.status!=SppStatus::Success || !candidate.solution) return false;
        if(candidate.solution->distinct_satellites<min_sats) return false;
        if(available_constellations>=2) {
            std::set<SatelliteId> used;
            for(const auto& row:candidate.solution->rows) used.insert(row.satellite);
            if(constellation_count(used)<2) return false;
        }
        return true;
    };
    for(const auto& seed_set:seeds) {
        if(seed_set.size()<4 || !seen.insert(seed_set).second) continue;
        auto solved=solve_consensus_subset(selector,*pool,seed,clock_seed_m,seed_set,
            path,noise,policy,multicode);
        SppPolicy grow_policy=policy;
        bool solved_accepted=solved.status==SppStatus::Success && solved.solution;
        if(!solved_accepted) {
            solved=solve_consensus_subset(selector,*pool,seed,clock_seed_m,seed_set,
                path,noise,competitor_policy,multicode);
            grow_policy=competitor_policy;
        }
        if((solved.status!=SppStatus::Success || !solved.solution) && seed_set.size()==4) {
            SppPolicy loose=policy;
            loose.enable_raim=false;
            loose.max_residual_rms_m.reset();
            loose.min_degrees_of_freedom=0;
            loose.max_pdop.reset();
            solved=solve_consensus_subset(selector,*pool,seed,clock_seed_m,seed_set,
                path,noise,loose,multicode);
            grow_policy=policy;
            solved_accepted=false;
        }
        if(solved.status!=SppStatus::Success || !solved.solution) continue;
        auto inliers=consensus_inliers(selector,*pool,*solved.solution,path,noise,policy);
        for(int iter=0;iter<4 && inliers.size()>=4;++iter) {
            auto grown=solve_consensus_subset(selector,*pool,seed,clock_seed_m,inliers,
                path,noise,grow_policy,multicode);
            if(grown.status!=SppStatus::Success || !grown.solution) break;
            auto next=consensus_inliers(selector,*pool,*grown.solution,path,noise,policy);
            solved=std::move(grown);
            solved_accepted=grow_policy.max_residual_rms_m.has_value();
            if(next==inliers) break;
            inliers=std::move(next);
        }
        if(inliers.size()<min_sats) continue;
        if(available_constellations>=2 && constellation_count(inliers)<2) continue;
        auto refined=solve_consensus_subset(selector,*pool,seed,clock_seed_m,inliers,
            path,noise,policy,multicode);
        bool accepted=usable(refined);
        if(!accepted) {
            auto rival=solve_consensus_subset(selector,*pool,seed,clock_seed_m,inliers,
                path,noise,competitor_policy,multicode);
            if(usable(rival)) {
                std::set<SatelliteId> used;
                for(const auto& row:rival.solution->rows) used.insert(row.satellite);
                competitors.push_back({std::move(rival),std::move(used)});
            }
            if(solved_accepted && usable(solved) && seed_set.size()>=min_sats) {
                refined=solved;
                accepted=true;
            }
        }
        if(!accepted) continue;
        std::set<SatelliteId> used;
        for(const auto& row:refined.solution->rows) used.insert(row.satellite);
        eligible.push_back({std::move(refined),std::move(used)});
    }

    if(eligible.empty()) {
        result.status=SppStatus::IntegrityFailure;
        return result;
    }
    std::sort(eligible.begin(),eligible.end(),[](const Eligible& a,const Eligible& b) {
        if(a.inliers.size()!=b.inliers.size()) return a.inliers.size()>b.inliers.size();
        return a.result.solution->residual_rms_m<b.result.solution->residual_rms_m;
    });
    const auto& best=eligible.front();
    double max_separation=0.0;
    auto separated=[&](const Eligible& candidate) {
        const double separation=horizontal_separation_m(
            best.result.solution->position_ecef_m,candidate.result.solution->position_ecef_m);
        max_separation=std::max(max_separation,separation);
        return separation>policy.subset_separation_m &&
            candidate.inliers.size()+2>=best.inliers.size();
    };
    for(const auto& candidate:eligible) {
        if(separated(candidate)) {
            result.status=SppStatus::IntegrityFailure;
            return result;
        }
    }
    for(const auto& candidate:competitors) {
        if(separated(candidate)) {
            result.status=SppStatus::IntegrityFailure;
            return result;
        }
    }
    std::set<SatelliteId> complement;
    for(const auto& sat:all_satellites)
        if(!best.inliers.count(sat)) complement.insert(sat);
    if(complement.size()>=min_sats) {
        SppPolicy competitor=policy;
        competitor.max_residual_rms_m.reset();
        auto other=solve_consensus_subset(selector,*pool,seed,clock_seed_m,complement,
            path,noise,competitor,multicode);
        if(other.status==SppStatus::Success && other.solution) {
            const double separation=horizontal_separation_m(
                best.result.solution->position_ecef_m,other.solution->position_ecef_m);
            max_separation=std::max(max_separation,separation);
            if(separation>policy.subset_separation_m) {
                result.status=SppStatus::IntegrityFailure;
                return result;
            }
        }
    }
    result=best.result;
    if(result.solution) {
        result.solution->consensus_inlier_satellites=best.inliers.size();
        result.solution->consensus_separation_m=max_separation;
        result.solution->fde_excluded_satellites=
            all_satellites.size()>best.inliers.size()?
            all_satellites.size()-best.inliers.size():0;
    }
    return result;
}

/** @brief Compatibility entry point for independent absolute code standard deviations.
 * @param selector Session selector. @param reception Physical GPST. @param available_at Cutoff.
 * @param seed Initial antenna. @param clock_seed_m Receiver clock metres. @param requests Code links.
 * @param path Deterministic model. @param noise Independent absolute sigma callback.
 * @param policy Solver policy; independent multicode requires explicit opt-in.
 * @return SPP result.
 */
SppResult solve_pseudorange_position_epoch(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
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
    if(policy.enable_subset_consensus)
        return solve_subset_consensus(selector,reception,available_at,seed,clock_seed_m,requests,path,
            adapter,policy.allow_independent_multicode,policy,nullptr);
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
SppResult solve_pseudorange_position_epoch(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,
    const SppStochasticEvaluator& noise,const SppPolicy& policy) {
    if(policy.enable_subset_consensus)
        return solve_subset_consensus(selector,reception,available_at,seed,clock_seed_m,requests,path,
            noise,true,policy,nullptr);
    return solve_spp_impl(selector,reception,available_at,seed,clock_seed_m,requests,path,noise,true,policy);
}


/** @brief Built-in code noise adapter. @param selector Session selector. @param reception GPST.
 * @param available_at Cutoff. @param seed Initial antenna. @param clock_seed_m Clock seed.
 * @param requests Code links. @param path Corrections. @param policy Solver/noise policy.
 * @return SPP solution and diagnostics. */
SppResult solve_pseudorange_position_epoch(EpochProductSelector& selector,GnssTime reception,GnssTime available_at,
    const EpochAntennaKinematics& seed,double clock_seed_m,
    const std::vector<EpochLinkRequest>& requests,const SppPathEvaluator& path,const SppPolicy& policy) {
    if(!valid_spp_policy(policy)) return {};
    const SppStochasticEvaluator noise=[&](const EpochProductLink& link,const CodeCorrectionContext& context) {
        return evaluate_link_code_noise(link,context,policy.noise);
    };
    return solve_pseudorange_position_epoch(selector,reception,available_at,seed,clock_seed_m,requests,path,noise,policy);
}


/** @brief Solve from existing products. @param selector Owning selector. @param context Selected epoch.
 * @param clock_seed_m Clock seed. @param path Corrections. @param policy Built-in policy. @return Result. */
SppResult solve_pseudorange_position(EpochProductSelector& selector,const EpochProductContext& context,
    double clock_seed_m,const SppPathEvaluator& path,const SppPolicy& policy) {
    if(!valid_spp_policy(policy) || context.links().empty()) return {};
    EpochAntennaKinematics seed;
    const auto& g=context.links().front().geometry;
    if(const auto* precise=std::get_if<PreciseLinkGeometry>(&g)) {
        if(!precise->link.context) return {};
        seed.precise=precise->link.antenna;seed.precise_frame=precise->link.context->frame;
    } else seed.broadcast=std::get<GpsSignalGeometry>(g).antenna;
    const SppStochasticEvaluator noise=[&](const EpochProductLink& link,const CodeCorrectionContext& c) {
        return evaluate_link_code_noise(link,c,policy.noise);
    };
    if(policy.enable_subset_consensus)
        return solve_subset_consensus(selector,context.reception_time(),context.reception_time(),seed,
            clock_seed_m,{},path,noise,true,policy,&context);
    return solve_spp_impl(selector,context.reception_time(),context.reception_time(),seed,clock_seed_m,
        {},path,noise,true,policy,&context);
}

}
