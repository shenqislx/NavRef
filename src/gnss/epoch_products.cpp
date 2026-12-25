#include "navref/gnss/epoch_products.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace navref::gnss {
namespace {

/** @brief Check if any observation row is required. @param r Row mask.
 * @return True if at least one row is selected. */
bool any(const RequiredObservables& r) {return r.code || r.phase || r.doppler;}

/** @brief Count selected rows. @param r Row mask. @return Row count. */
std::size_t count_rows(const RequiredObservables& r) {
    return static_cast<std::size_t>(r.code)+r.phase+r.doppler;
}

/** @brief Check exact link identity. @param a First link. @param b Second link.
 * @return Same satellite and signal. */
bool same_link(const EpochProductLink& a,const EpochProductLink& b) {
    return a.request.observation.satellite==b.request.observation.satellite &&
        a.request.observation.signal==b.request.observation.signal;
}

/**
 * @brief Identify the supported GPS, Galileo and BeiDou link subset.
 * @param o Observation.
 * @return True for GPS L1 C/A or L5 I/Q, Galileo E1B/E1C/E5a/E5b, or BeiDou B1I/B3I.
 */
bool supported(const GnssObservation& o) {
    if(!o.has_supported_signal()) return false;
    if(o.satellite.constellation==Constellation::Gps && o.satellite.number>=1 &&
       o.satellite.number<=32) {
        return o.signal==SignalId::GpsL1Ca || o.signal==SignalId::GpsL5I || o.signal==SignalId::GpsL5Q;
    }
    if(o.satellite.constellation==Constellation::Galileo && o.satellite.number>=1 &&
       o.satellite.number<=36) {
        return o.signal==SignalId::GalileoE1B || o.signal==SignalId::GalileoE1C ||
               o.signal==SignalId::GalileoE5aI || o.signal==SignalId::GalileoE5aQ ||
               o.signal==SignalId::GalileoE5bI || o.signal==SignalId::GalileoE5bQ;
    }
    if(o.satellite.constellation==Constellation::Beidou && o.satellite.number>=1 &&
       o.satellite.number<=63) {
        return o.signal==SignalId::BeidouB1I || o.signal==SignalId::BeidouB3I ||
               o.signal==SignalId::BeidouB2aData || o.signal==SignalId::BeidouB2aPilot;
    }
    if(o.satellite.constellation==Constellation::Qzss && o.satellite.number>=1 &&
       o.satellite.number<=10) {
        return o.signal==SignalId::QzssL1Ca || o.signal==SignalId::QzssL5I ||
               o.signal==SignalId::QzssL5Q;
    }
    if(o.satellite.constellation==Constellation::Glonass && o.satellite.number>=1 &&
       o.satellite.number<=31) {
        return o.signal==SignalId::GlonassG1Ca || o.signal==SignalId::GlonassG2Ca;
    }
    return false;
}

/** @brief Create a diagnostic tied to one requested link. @param r Request.
 * @param status Result classification. @return Diagnostic. */
EpochLinkDiagnostic diagnostic(const EpochLinkRequest& r,EpochLinkStatus status) {
    EpochLinkDiagnostic d{r.observation.satellite,r.observation.signal,r.required,status};
    d.requested=r.required;
    return d;
}

/** @brief Intersect requested rows with independent raw measurement and tracking QC.
 * @param request Raw request. @return Filtered required row mask. */
RequiredObservables eligible(const EpochLinkRequest& request) {
    const auto& o=request.observation;
    return {request.required.code && o.pseudorange_m.usable(),
        request.required.phase && o.carrier_phase_cycles.usable() &&
            o.tracking.half_cycle_resolved.value_or(false) &&
            !o.tracking.cycle_slip.value_or(false),
        request.required.doppler && o.doppler_hz.usable()};
}

/** @brief Validate finite receiver kinematics before any product attempt.
 * @param a Optional frame-specific receiver antenna state. @return Usable state. */
bool valid_antenna(const std::optional<AntennaKinematics>& a) {
    return a && a->position_ecef_m.allFinite() && a->velocity_ecef_mps.allFinite() &&
        a->velocity_ecef_mps.stableNorm()<0.01*kSpeedOfLightMps;
}

/** @brief Compare immutable broadcast record provenance.
 * @param a First record. @param b Second record. @return Same selected record.
 * @note Source IDs and source lines must uniquely identify immutable records. */
bool same_ephemeris(const GpsBroadcastEphemeris& a,const GpsBroadcastEphemeris& b) {
    if(a.index()!=b.index()) return false;
    return std::visit([](const auto& x,const auto& y){
        if constexpr(std::is_same_v<std::decay_t<decltype(x)>,std::decay_t<decltype(y)>>)
            return x.satellite==y.satellite && x.source_id==y.source_id &&
                x.source_line==y.source_line && x.toe==y.toe && x.toc==y.toc &&
                x.transmission_time==y.transmission_time;
        else return false;
    },a,b);
}

/** @brief Compare the frozen ISC record. @param a First record. @param b Second record.
 * @return Same source and bias convention. */
bool same_isc(const std::optional<L5BiasRecord>& a,const std::optional<L5BiasRecord>& b) {
    if(!a || !b) return !a && !b;
    return a->satellite==b->satellite && a->signal==b->signal && a->message==b->message &&
        a->toc==b->toc && a->transmission_time==b->transmission_time &&
        a->source_id==b->source_id && a->source_line==b->source_line &&
        a->isc_s==b->isc_s && a->modern_tgd_s==b->modern_tgd_s;
}

struct BuiltLink {
    EpochLinkDiagnostic diagnostic;
    std::optional<EpochProductLink> link;
};

/** @brief Build one broadcast link using a frozen orbit record and ISC metadata.
 * @param oracle Broadcast record index. @param biases CNAV metadata index.
 * @param policy Selection policy. @param r Eligible request. @param reception Reception GPST.
 * @param cutoff Information cutoff. @param antenna WGS84 antenna kinematics.
 * @param frozen Optional previous locked link. @return Complete product link or failure. */
BuiltLink build_broadcast(const Oracle& oracle,const SignalBiasStore& biases,
    const EpochProductPolicy& policy,const EpochLinkRequest& r,GnssTime reception,
    GnssTime cutoff,const AntennaKinematics& antenna,const EpochProductLink* frozen) {
    auto d=diagnostic(r,EpochLinkStatus::MissingEphemeris);
    const auto& o=r.observation;
    const auto seed=reception.add_ns(-75000000);
    const auto e=frozen?std::optional<GpsBroadcastEphemeris>(
        std::get<GpsSignalGeometry>(frozen->geometry).ephemeris):
        oracle.select_for_signal(o.satellite,o.signal,seed,cutoff,policy.ephemeris);
    if(!e) return {d,std::nullopt};
    auto g=solve_gps_geometry(*e,reception,antenna);
    d.geometry_status=g.status;d.broadcast_orbit_status=g.orbit_failure;
    if(!g.geometry) {
        d.status=EpochLinkStatus::GeometryFailure;
        return {d,std::nullopt};
    }
    const auto t=g.geometry->satellite.time;
    /* Conservative final-time eligibility/ranking check, never replace a record
     * inside the link or across a locked local linearization. */
    const auto final=oracle.select_for_signal(o.satellite,o.signal,t,cutoff,policy.ephemeris);
    if(!final || !same_ephemeris(*e,*final)) {
        d.status=EpochLinkStatus::BroadcastBoundary;return {d,std::nullopt};
    }
    std::optional<L5BiasRecord> isc;
    const bool is_galileo=std::holds_alternative<GalileoEphemeris>(*e);
    const bool is_beidou=std::holds_alternative<BeidouEphemeris>(*e);
    const bool is_beidou_cnav2=std::holds_alternative<BeidouCnav2Ephemeris>(*e);
    const bool is_glonass=std::holds_alternative<GlonassEphemeris>(*e);
    if(is_glonass && o.frequency_channel &&
       *o.frequency_channel!=std::get<GlonassEphemeris>(*e).frequency_channel) {
        d.status=EpochLinkStatus::MissingEphemeris;return {d,std::nullopt};
    }
    const bool needs_l5_isc=r.required.code &&
        (o.signal==SignalId::GpsL5I || o.signal==SignalId::GpsL5Q ||
         o.signal==SignalId::QzssL5I || o.signal==SignalId::QzssL5Q);
    if(needs_l5_isc)
        isc=biases.select_l5(o.satellite,o.signal,t,cutoff,policy.signal_bias);
    if(frozen && !same_isc(isc,frozen->broadcast_l5_bias)) {
        d.status=EpochLinkStatus::LocalContextChanged;return {d,std::nullopt};
    }
    auto accepted=r;
    const bool has_bias=is_galileo?
        galileo_code_bias_m(std::get<GalileoEphemeris>(*e),o.signal).has_value():
        (is_beidou?
            beidou_code_bias_m(std::get<BeidouEphemeris>(*e),o.signal).has_value():
            (is_beidou_cnav2?
                beidou_cnav2_code_bias_m(std::get<BeidouCnav2Ephemeris>(*e),o.signal).has_value():
                (is_glonass?true:gps_code_bias(*e,o.signal,isc).has_value())));
    if(r.required.code && !has_bias) {
        d.code_rejection=EpochLinkStatus::MissingBroadcastBias;
        accepted.required.code=false;
        isc.reset();
    }
    d.ready=accepted.required;
    if(!any(d.ready) || (frozen && count_rows(d.ready)!=count_rows(r.required))) {
        d.status=EpochLinkStatus::MissingBroadcastBias;
        d.ready={};return {d,std::nullopt};
    }
    d.status=count_rows(d.ready)==count_rows(r.required)?EpochLinkStatus::Ready:EpochLinkStatus::PartialReady;
    return {d,EpochProductLink{accepted,std::move(*g.geometry),std::move(isc)}};
}

/** @brief Compare actual local precise clock and bias interval identities.
 * @param a Locked context. @param b Recomputed context. @param required Row mask.
 * @return True if the local model is unchanged (query epoch itself may move). */
bool same_local_precise(const PreciseLinkGeometry& a,const PreciseLinkGeometry& b,
                       const RequiredObservables& required) {
    const auto& x=a.native_clock;const auto& y=b.native_clock;
    if(x.source_ids!=y.source_ids || x.first_epoch!=y.first_epoch || x.last_epoch!=y.last_epoch ||
       x.drift_sps.has_value()!=y.drift_sps.has_value()) return false;
    if(!a.native_orbit.interpolation_context || !b.native_orbit.interpolation_context ||
       a.native_orbit.interpolation_context->nodes!=b.native_orbit.interpolation_context->nodes)
        return false;
    if(!required.code) return true;
    const auto& u=a.code_bias.bias;const auto& v=b.code_bias.bias;
    return u && v && u->source_id==v->source_id && u->svn==v->svn &&
        u->valid_from==v->valid_from && u->valid_until==v->valid_until &&
        u->source_lines==v->source_lines && u->datum_id==v->datum_id &&
        u->reference_verified==v->reference_verified;
}

/** @brief Build a link from a single compatible precise bundle.
 * @param bundle Precise provider and conventions. @param r Eligible request.
 * @param reception Physical reception GPST. @param antenna Frame-specific kinematics.
 * @param frozen Optional previous locked link. @return Product link or reason. */
BuiltLink build_precise(const PreciseProductBundle* bundle,const EpochLinkRequest& r,
    GnssTime reception,const AntennaKinematics& antenna,const EpochProductLink* frozen) {
    auto d=diagnostic(r,EpochLinkStatus::MissingPreciseBundle);
    if(!bundle) return {d,std::nullopt};
    const auto& o=r.observation;
    const auto* old=frozen?&std::get<PreciseLinkGeometry>(frozen->geometry):nullptr;
    auto x=solve_precise_gps_geometry(bundle->products,bundle->biases,bundle->binding,
        o.satellite,o.signal,reception,antenna,bundle->antenna_evaluator,
        old?old->native_orbit.interpolation_context:std::nullopt);
    d.geometry_status=x.geometry_status;d.precise_model_status=x.status;
    d.orbit_status=x.orbit_status;d.clock_status=x.clock_status;
    d.clock_drift_status=x.clock_drift_status;
    if(!x.geometry) {
        d.status=(x.status==PreciseModelStatus::GeometryFailure ||
                  x.status==PreciseModelStatus::NumericalFailure)?
                  EpochLinkStatus::GeometryFailure:EpochLinkStatus::PreciseModelFailure;
        return {d,std::nullopt};
    }
    d.bias_status=x.geometry->code_bias.status;
    auto accepted=r;
    if(r.required.code && (x.geometry->code_bias.status!=PreciseBiasStatus::Success ||
                          !x.geometry->code_bias.bias)) {
        d.code_rejection=EpochLinkStatus::MissingPreciseBias;
        accepted.required.code=false;
    }
    if(r.required.doppler && !x.geometry->link.satellite.clock_drift_sps) {
        d.doppler_rejection=EpochLinkStatus::MissingClockDrift;
        accepted.required.doppler=false;
    }
    d.ready=accepted.required;
    if(!any(d.ready) || (old && count_rows(d.ready)!=count_rows(r.required))) {
        d.status=d.code_rejection.value_or(EpochLinkStatus::MissingClockDrift);
        d.ready={};return {d,std::nullopt};
    }
    if(old && !same_local_precise(*old,*x.geometry,r.required)) {
        d.status=EpochLinkStatus::LocalContextChanged;d.ready={};return {d,std::nullopt};
    }
    d.status=count_rows(d.ready)==count_rows(r.required)?EpochLinkStatus::Ready:EpochLinkStatus::PartialReady;
    return {d,EpochProductLink{accepted,std::move(*x.geometry),std::nullopt}};
}

struct Attempt {
    EpochProductAttempt report;
    std::vector<EpochProductLink> links;
    bool geometry_failure{false};
};

/** @brief Attempt all eligible links in exactly one mode, retaining usable rows.
 * @param mode Candidate mode. @param oracle Broadcast provider. @param biases Broadcast biases.
 * @param policy Selection policy. @param precise Optional precise bundle. @param requests Eligible requests.
 * @param reception Reception GPST. @param cutoff Information cutoff. @param antenna Frame-specific state.
 * @return Candidate diagnostics and internal successful links. */
Attempt attempt(ProductMode mode,const Oracle& oracle,const SignalBiasStore& biases,
    const EpochProductPolicy& policy,const PreciseProductBundle* precise,
    const std::vector<EpochLinkRequest>& requests,GnssTime reception,GnssTime cutoff,
    const AntennaKinematics& antenna) {
    Attempt a{{mode,{},requests.size(),0},{},false};
    std::set<SatelliteId> eligible_satellites,ready_satellites;
    for(const auto& r:requests) {
        eligible_satellites.insert(r.observation.satellite);
        a.report.eligible_rows+=count_rows(r.required);
        auto x=mode==ProductMode::Broadcast?
            build_broadcast(oracle,biases,policy,r,reception,cutoff,antenna,nullptr):
            build_precise(precise,r,reception,antenna,nullptr);
        a.geometry_failure=a.geometry_failure || x.diagnostic.status==EpochLinkStatus::GeometryFailure;
        a.report.ready_rows+=count_rows(x.diagnostic.ready);
        a.report.links.push_back(std::move(x.diagnostic));
        if(x.link) {
            ready_satellites.insert(r.observation.satellite);
            a.links.push_back(std::move(*x.link));
        }
    }
    a.report.ready_links=a.links.size();
    a.report.eligible_satellites=eligible_satellites.size();
    a.report.ready_satellites=ready_satellites.size();
    return a;
}

/** @brief Compare stable bias provenance without treating the query time as a change.
 * @param a First precise bias. @param b Second precise bias. @return Same record set. */
bool same_bias_interval(const std::optional<PreciseCodeBias>& a,
                        const std::optional<PreciseCodeBias>& b) {
    if(!a || !b) return !a && !b;
    return a->source_id==b->source_id && a->svn==b->svn &&
        a->valid_from==b->valid_from && a->valid_until==b->valid_until &&
        a->source_lines==b->source_lines && a->datum_id==b->datum_id &&
        a->reference_verified==b->reference_verified;
}

/** @brief Report per-link changes against last usable context, even across gaps.
 * @param previous Last usable contexts. @param previous_code Last usable code contexts.
 * @param adjacent Immediately preceding selected links.
 * @param current Current selected links.
 * @param precise Precise product provider, if selected.
 * @return Conservative notifications; new links are not a global datum reset. */
std::vector<EpochLinkTransition> link_transitions(const std::vector<EpochProductLink>& previous,
    const std::vector<EpochProductLink>& previous_code,
    const std::vector<EpochProductLink>& adjacent,
    const std::vector<EpochProductLink>& current,const PreciseProductBundle* precise) {
    std::vector<EpochLinkTransition> out;
    for(const auto& link:current) {
        const auto sat=link.request.observation.satellite;
        const auto sig=link.request.observation.signal;
        const auto found=std::find_if(previous.begin(),previous.end(),[&](const auto& old){
            return old.request.observation.satellite==sat && old.request.observation.signal==sig;
        });
        if(found==previous.end()) {
            out.push_back({sat,sig,LinkTransitionReason::NewLink});continue;
        }
        const auto recent=std::find_if(adjacent.begin(),adjacent.end(),[&](const auto& old){
            return same_link(old,link);
        });
        if(recent==adjacent.end())
            out.push_back({sat,sig,LinkTransitionReason::LinkResumed});
        if(link.request.required.phase &&
           (recent==adjacent.end() || !recent->request.required.phase))
            out.push_back({sat,sig,LinkTransitionReason::PhaseRowResumed});
        if(link.request.required.code &&
           (recent==adjacent.end() || !recent->request.required.code))
            out.push_back({sat,sig,LinkTransitionReason::CodeRowResumed});
        const auto old_code=std::find_if(previous_code.begin(),previous_code.end(),[&](const auto& old){
            return same_link(old,link);
        });
        if(const auto* g=std::get_if<GpsSignalGeometry>(&link.geometry)) {
            const auto* old=std::get_if<GpsSignalGeometry>(&found->geometry);
            if(!old) continue;
            if(!same_ephemeris(old->ephemeris,g->ephemeris))
                out.push_back({sat,sig,LinkTransitionReason::BroadcastRecordChanged});
            if(link.request.required.code && old_code!=previous_code.end() &&
               !same_isc(old_code->broadcast_l5_bias,link.broadcast_l5_bias))
                out.push_back({sat,sig,LinkTransitionReason::BroadcastBiasChanged});
        } else if(precise) {
            const auto* old=std::get_if<PreciseLinkGeometry>(&found->geometry);
            if(!old) continue;
            const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
            const auto status=precise->products.clock_continuity(sat,
                old->link.satellite.time,g.link.satellite.time);
            if(status!=PreciseStatus::Success)
                out.push_back({sat,sig,LinkTransitionReason::PreciseClockDiscontinuity,status});
            if(link.request.required.code && old_code!=previous_code.end() &&
               !same_bias_interval(std::get<PreciseLinkGeometry>(old_code->geometry).code_bias.bias,g.code_bias.bias))
                out.push_back({sat,sig,LinkTransitionReason::PreciseBiasChanged});
        }
    }
    return out;
}

/** @brief Mask numerical predictions not selected by the epoch request.
 * @param p Prediction to restrict. @param r Required row mask. */
void mask_rows(LinkObservationPrediction& p,const RequiredObservables& r) {
    const ObservationPrediction absent{ObservationStatus::MissingMeasurement,std::nullopt};
    if(!r.code) p.pseudorange=absent;
    if(!r.phase) p.carrier_phase=absent;
    if(!r.doppler) p.range_rate=absent;
}

}

/**
 * @brief Construct a selector-owned immutable plan.
 * @param owner Selector identity.
 * @param mode Selected product mode.
 * @param epoch_time Immutable epoch-stream timestamp from begin_epoch.
 * @param reception_time Reception GPST used for link geometry evaluation.
 * @param reception_time_status Explicit semantic status of reception_time.
 * @param available_at Broadcast information cutoff.
 * @param links Complete selected links.
 * @param transition Estimator transition notification.
 */
EpochProductContext::EpochProductContext(std::shared_ptr<const int> owner,ProductMode mode,
    GnssTime epoch_time,GnssTime reception_time,ReceptionTimeStatus reception_time_status,
    GnssTime available_at,std::vector<EpochProductLink> links,EpochProductTransition transition)
    :owner_(std::move(owner)),mode_(mode),epoch_time_(epoch_time),reception_time_(reception_time),
     reception_time_status_(reception_time_status),available_at_(available_at),
     links_(std::move(links)),transition_(std::move(transition)) {}

/** @brief Get the selected mode. @return Actual product mode. */
ProductMode EpochProductContext::mode() const noexcept {return mode_;}

/**
 * @brief Get the immutable epoch-stream timestamp from begin_epoch.
 * @return Epoch identity timestamp used for stream ordering and staleness checks.
 */
GnssTime EpochProductContext::epoch_time() const noexcept {return epoch_time_;}

/** @brief Get the reception epoch used for link geometry. @return Reception GPST. */
GnssTime EpochProductContext::reception_time() const noexcept {return reception_time_;}

/**
 * @brief Get the semantic status of reception_time().
 * @return Explicit status indicating whether reception_time() is unrefined, caller-attested, or clock-corrected.
 */
ReceptionTimeStatus EpochProductContext::reception_time_status() const noexcept {
    return reception_time_status_;
}

/** @brief Get the complete immutable link list. @return Selected links. */
const std::vector<EpochProductLink>& EpochProductContext::links() const noexcept {return links_;}

/** @brief Get transition notification. @return Datum/mode transition. */
const EpochProductTransition& EpochProductContext::transition() const noexcept {return transition_;}

/** @brief Own fixed product inputs for one receiver stream.
 * @param oracle Broadcast ephemerides. @param broadcast_biases CNAV metadata.
 * @param policy Fixed session mode and selection policy. @param precise Optional precise bundle.
 * @throws std::invalid_argument For unsupported policy. */
EpochProductSelector::EpochProductSelector(Oracle oracle,SignalBiasStore broadcast_biases,
    EpochProductPolicy policy,std::optional<PreciseProductBundle> precise)
    :oracle_(std::move(oracle)),broadcast_biases_(std::move(broadcast_biases)),
     policy_(policy),precise_(std::move(precise)),owner_(std::make_shared<const int>(0)) {
    if(policy_.requested_mode!=ProductMode::Broadcast && policy_.requested_mode!=ProductMode::Precise)
        throw std::invalid_argument("Invalid epoch product policy");
    if(precise_ && (precise_->binding.model_id.empty() || precise_->binding.clock_datum.datum_id.empty()))
        throw std::invalid_argument("Missing precise model/datum identity");
}

/** @brief Select one whole product bundle at a strictly increasing epoch.
 * @param reception Physical GPST. @param cutoff Broadcast information cutoff.
 * @param antenna Mode-specific antenna coordinates. @param requests Raw/QC link requests.
 * @return Nonempty usable row subset and attempted-mode diagnostics.
 * @note Product gaps never change the session mode. Receiver clock,
 * atmospheric correction and ambiguity availability are estimator inputs. */
EpochSelectionResult EpochProductSelector::begin_epoch(GnssTime reception,GnssTime cutoff,
    const EpochAntennaKinematics& antenna,const std::vector<EpochLinkRequest>& requests) {
    EpochSelectionResult result{EpochProductStatus::InvalidInput,policy_.requested_mode,
        std::nullopt,{},{},std::nullopt};
    if(last_epoch_ && reception<=*last_epoch_) return result;
    if(policy_.requested_mode==ProductMode::Broadcast &&
       !valid_antenna(antenna.broadcast)) return result;
    if(policy_.requested_mode==ProductMode::Precise && precise_ &&
       (!valid_antenna(antenna.precise) || antenna.precise_frame!=precise_->binding.frame)) return result;
    /* Ensure the initial transmit query is representable before any state mutation. */
    try {static_cast<void>(reception.add_ns(-kNanosecondsPerSecond));}
    catch(const std::overflow_error&) {return result;}
    std::set<std::pair<SatelliteId,SignalId>> seen;
    std::vector<EpochLinkRequest> active;
    for(const auto& r:requests) {
        if(!seen.emplace(r.observation.satellite,r.observation.signal).second) return result;
        auto status=EpochLinkStatus::Ready;
        if(!any(r.required)) status=EpochLinkStatus::NotRequested;
        else if(!supported(r.observation)) status=EpochLinkStatus::UnsupportedSignal;
        else if(r.health!=SignalHealth::Healthy)
            status=r.health==SignalHealth::Unhealthy?EpochLinkStatus::Unhealthy:EpochLinkStatus::UnknownHealth;
        else if(!any(eligible(r))) status=EpochLinkStatus::InvalidMeasurement;
        if(status!=EpochLinkStatus::Ready) {
            auto d=diagnostic(r,status);d.eligible={};result.exclusions.push_back(std::move(d));
            continue;
        }
        auto selected=r;selected.required=eligible(r);
        if(selected.required.code!=r.required.code || selected.required.phase!=r.required.phase ||
           selected.required.doppler!=r.required.doppler) {
            auto d=diagnostic(selected,EpochLinkStatus::InvalidMeasurement);
            d.requested=r.required;
            result.exclusions.push_back(std::move(d));
        }
        active.push_back(std::move(selected));
    }
    last_epoch_=reception;
    if(active.empty()) {result.status=EpochProductStatus::NoEligibleObservations;outage_=true;last_links_.clear();return result;}
    const auto mode=policy_.requested_mode;
    /* Missing precise bundle is reported without dereferencing absent coordinates. */
    const auto initial_antenna=mode==ProductMode::Broadcast?*antenna.broadcast:
        (precise_?*antenna.precise:AntennaKinematics{Eigen::Vector3d::Zero(),Eigen::Vector3d::Zero()});
    auto a=attempt(mode,oracle_,broadcast_biases_,policy_,precise_?&*precise_:nullptr,
        active,reception,cutoff,initial_antenna);
    result.attempts.push_back(a.report);
    if(a.links.empty()) {
        result.status=a.geometry_failure?EpochProductStatus::GeometryFailure:EpochProductStatus::ProductsUnavailable;
        outage_=true;last_links_.clear();return result;
    }
    std::string datum;
    if(mode==ProductMode::Broadcast) {
        bool has_gps=false,has_galileo=false,has_beidou=false,has_qzss=false,has_glonass=false;
        for(const auto& link:a.links) {
            const auto constellation=link.request.observation.satellite.constellation;
            has_gps=has_gps || constellation==Constellation::Gps;
            has_galileo=has_galileo || constellation==Constellation::Galileo;
            has_beidou=has_beidou || constellation==Constellation::Beidou;
            has_qzss=has_qzss || constellation==Constellation::Qzss;
            has_glonass=has_glonass || constellation==Constellation::Glonass;
        }
        datum=broadcast_clock_datum(has_gps,has_galileo,has_beidou,has_qzss,has_glonass);
    } else {
        datum=precise_->binding.clock_datum.datum_id;
    }
    ProductTransition kind=ProductTransition::Initial;
    if(last_mode_ && last_datum_!=datum) kind=ProductTransition::DatumChanged;
    else if(outage_) kind=ProductTransition::AfterOutage;
    else if(last_mode_) kind=ProductTransition::Unchanged;
    auto changes=link_transitions(link_history_,code_history_,last_links_,a.links,mode==ProductMode::Precise?&*precise_:nullptr);
    if(kind==ProductTransition::Unchanged && std::any_of(changes.begin(),changes.end(),
        [](const auto& c){return c.reason==LinkTransitionReason::BroadcastRecordChanged ||
            c.reason==LinkTransitionReason::BroadcastBiasChanged ||
            c.reason==LinkTransitionReason::PreciseClockDiscontinuity ||
            c.reason==LinkTransitionReason::PreciseBiasChanged;}))
        kind=ProductTransition::DatumChanged;
    const bool reset=kind!=ProductTransition::Unchanged;
    EpochProductTransition transition{kind,last_mode_,last_datum_,datum,reset,outage_,std::move(changes)};
    for(const auto& link:a.links) {
        const auto old=std::find_if(link_history_.begin(),link_history_.end(),[&](const auto& x){
            return same_link(x,link);
        });
        if(old==link_history_.end()) link_history_.push_back(link);
        else *old=link;
        if(link.request.required.code) {
            const auto old_code=std::find_if(code_history_.begin(),code_history_.end(),[&](const auto& x){
                return same_link(x,link);
            });
            if(old_code==code_history_.end()) code_history_.push_back(link);
            else *old_code=link;
        }
    }
    last_links_=a.links;
    result.context=EpochProductContext(owner_,mode,reception,reception,
        ReceptionTimeStatus::UnrefinedEpochTag,cutoff,std::move(a.links),std::move(transition));
    result.status=EpochProductStatus::Success;result.actual_mode=mode;
    last_mode_=mode;last_datum_=datum;outage_=false;
    return result;
}

/** @brief Derive a nonempty immutable subset of a current selector-owned plan.
 * @param plan Current plan. @param indices Strictly increasing selected link indices.
 * @return Restricted plan with unchanged provenance/transition, or absence on invalid input.
 * @note Does not mutate selection history or permit adding previously rejected links. */
std::optional<EpochProductContext> EpochProductSelector::restrict_links(const EpochProductContext& plan,
    const std::vector<std::size_t>& indices) const {
    if(plan.owner_!=owner_ || !last_epoch_ || plan.epoch_time_!=*last_epoch_ ||
       indices.empty()) return std::nullopt;
    std::vector<EpochProductLink> links;
    links.reserve(indices.size());
    for(std::size_t i=0;i<indices.size();++i) {
        if(indices[i]>=plan.links_.size() || (i>0 && indices[i]<=indices[i-1]))
            return std::nullopt;
        links.push_back(plan.links_[indices[i]]);
    }
    return EpochProductContext(owner_,plan.mode_,plan.epoch_time_,plan.reception_time_,
        plan.reception_time_status_,plan.available_at_,std::move(links),plan.transition_);
}

/** @brief Project eligible masks without selecting new products.
 * @param context Current owned context. @param mask Desired row types. @return Subset or absence. */
std::optional<EpochProductContext> EpochProductSelector::restrict_observables(
    const EpochProductContext& context,RequiredObservables mask) const {
    if(context.owner_!=owner_ || !last_epoch_ || context.epoch_time_!=*last_epoch_)
        return std::nullopt;
    std::vector<EpochProductLink> links;
    for(auto link:context.links_) {
        auto& r=link.request.required;
        r={r.code && mask.code,r.phase && mask.phase,r.doppler && mask.doppler};
        if(!any(r)) continue;
        if(!r.code) link.broadcast_l5_bias.reset();
        links.push_back(std::move(link));
    }
    if(links.empty()) return std::nullopt;
    return EpochProductContext(owner_,context.mode_,context.epoch_time_,context.reception_time_,
        context.reception_time_status_,context.available_at_,std::move(links),context.transition_);
}

/** @brief Recompute a selected epoch with exactly its frozen product context.
 * @param plan Current selector-owned plan. @param antenna Updated frame-specific kinematics.
 * @return Complete replacement plan or failure; never changes mode or selector state. */
LockedEpochResult EpochProductSelector::relinearize(const EpochProductContext& plan,
    const EpochAntennaKinematics& antenna) const {
    LockedEpochResult result{EpochProductStatus::StaleContext,{},std::nullopt};
    if(plan.owner_!=owner_ || !last_epoch_ || plan.epoch_time_!=*last_epoch_) return result;
    const auto& a=plan.mode_==ProductMode::Broadcast?antenna.broadcast:antenna.precise;
    if(!valid_antenna(a) || (plan.mode_==ProductMode::Precise &&
       (!precise_ || antenna.precise_frame!=precise_->binding.frame))) {
        result.status=EpochProductStatus::InvalidInput;return result;
    }
    std::vector<EpochProductLink> links;
    bool failure=false;
    for(const auto& old:plan.links_) {
        auto x=plan.mode_==ProductMode::Broadcast?
            build_broadcast(oracle_,broadcast_biases_,policy_,old.request,plan.reception_time_,
                plan.available_at_,*a,&old):
            build_precise(&*precise_,old.request,plan.reception_time_,*a,&old);
        failure=failure || x.diagnostic.status==EpochLinkStatus::GeometryFailure;
        result.diagnostics.push_back(std::move(x.diagnostic));
        if(x.link) links.push_back(std::move(*x.link));
    }
    if(links.size()!=plan.links_.size()) {
        result.status=failure?EpochProductStatus::GeometryFailure:EpochProductStatus::LocalContextChanged;
        return result;
    }
    result.status=EpochProductStatus::Success;
    result.context=EpochProductContext(owner_,plan.mode_,plan.epoch_time_,plan.reception_time_,
        plan.reception_time_status_,plan.available_at_,std::move(links),plan.transition_);
    return result;
}

/** @brief Refresh native precise interpolation context without changing session or row membership.
 * @param plan Current selector-owned plan. @param antenna Trial receiver state.
 * @return Complete candidate plan or failure; no selection-history mutation.
 * @note Only verified continuous CLK segments and overlapping same-source orbit
 * polynomials are accepted. Broadcast record and code-bias interval changes remain prohibited.
 */
LockedEpochResult EpochProductSelector::refresh_local_context(const EpochProductContext& plan,
    const EpochAntennaKinematics& antenna) const {
    auto strict=relinearize(plan,antenna);
    if(strict.context || strict.status==EpochProductStatus::StaleContext ||
       strict.status==EpochProductStatus::InvalidInput || plan.mode_!=ProductMode::Precise)
        return strict;
    LockedEpochResult result{EpochProductStatus::LocalContextChanged,{},std::nullopt};
    std::vector<EpochProductLink> links;
    bool geometry_failure=false;
    for(const auto& old:plan.links_) {
        auto x=build_precise(&*precise_,old.request,plan.reception_time_,*antenna.precise,nullptr);
        auto& d=x.diagnostic;
        geometry_failure=geometry_failure || d.status==EpochLinkStatus::GeometryFailure;
        if(x.link && count_rows(x.link->request.required)==count_rows(old.request.required)) {
            const auto& a=std::get<PreciseLinkGeometry>(old.geometry);
            const auto& b=std::get<PreciseLinkGeometry>(x.link->geometry);
            const auto t0=a.link.satellite.time,t1=b.link.satellite.time;
            const auto sat=old.request.observation.satellite;
            const auto continuity=precise_->products.clock_continuity(sat,std::min(t0,t1),std::max(t0,t1));
            bool compatible=continuity==PreciseStatus::Success &&
                a.native_clock.source_ids==b.native_clock.source_ids &&
                a.native_clock.drift_sps.has_value()==b.native_clock.drift_sps.has_value() &&
                a.native_orbit.source_ids==b.native_orbit.source_ids &&
                (!old.request.required.code || same_bias_interval(a.code_bias.bias,b.code_bias.bias));
            const auto& ac=a.native_orbit.interpolation_context;
            const auto& bc=b.native_orbit.interpolation_context;
            if(!ac || !bc) compatible=false;
            else if(ac->nodes!=bc->nodes) {
                /* Require a shared interval and compare both polynomials at both query
                 * epochs; no extrapolation, product seam or discontinuous stencil change. */
                const auto a1=precise_->products.evaluate_orbit(sat,t1,ac);
                const auto b0=precise_->products.evaluate_orbit(sat,t0,bc);
                compatible=compatible && a1.orbit && b0.orbit &&
                    (a1.orbit->position_ecef_m-b.native_orbit.position_ecef_m).norm()<=0.01 &&
                    (b0.orbit->position_ecef_m-a.native_orbit.position_ecef_m).norm()<=0.01 &&
                    (a1.orbit->velocity_ecef_mps-b.native_orbit.velocity_ecef_mps).norm()<=1e-4 &&
                    (b0.orbit->velocity_ecef_mps-a.native_orbit.velocity_ecef_mps).norm()<=1e-4;
            }
            if(compatible) links.push_back(std::move(*x.link));
            else {d.status=EpochLinkStatus::LocalContextChanged;d.ready={};
                  if(continuity!=PreciseStatus::Success) d.clock_status=continuity;}
        } else if(x.link) {d.status=EpochLinkStatus::LocalContextChanged;d.ready={};}
        result.diagnostics.push_back(std::move(d));
    }
    if(links.size()!=plan.links_.size()) {
        if(geometry_failure) result.status=EpochProductStatus::GeometryFailure;
        return result;
    }
    result.status=EpochProductStatus::Success;
    result.context=EpochProductContext(owner_,plan.mode_,plan.epoch_time_,plan.reception_time_,
        plan.reception_time_status_,plan.available_at_,std::move(links),plan.transition_);
    return result;
}

/**
 * @brief Re-evaluate initial candidate links at an outer iteration boundary.
 * @param initial Initial selector-owned plan.
 * @param antenna Updated antenna.
 * @return Available subset and diagnostics, without modifying history or adding
 * previously product-unavailable links. Each retained link preserves provenance.
 */
LockedEpochResult EpochProductSelector::refresh_available_links(const EpochProductContext& initial,
    const EpochAntennaKinematics& antenna) const {
    return refresh_available_links_at_reception(initial,antenna,initial.reception_time_,
        initial.reception_time_status_);
}

/**
 * @brief Re-evaluate initial candidate links at a refined physical reception time.
 * @param initial Initial selector-owned plan for the current epoch.
 * @param antenna Updated antenna kinematics.
 * @param reception_time Physical reception GPST used for link geometry.
 * @param status Explicit semantic status recorded for reception_time.
 * @return Available subset at the specified reception time and per-link diagnostics.
 * @note Preserves immutable epoch_time(), selector history and per-link product provenance.
 */
LockedEpochResult EpochProductSelector::refresh_available_links_at_reception(
    const EpochProductContext& initial,const EpochAntennaKinematics& antenna,
    GnssTime reception_time,ReceptionTimeStatus status) const {
    LockedEpochResult result{EpochProductStatus::StaleContext,{},std::nullopt};
    if(initial.owner_!=owner_ || !last_epoch_ || initial.epoch_time_!=*last_epoch_)
        return result;
    const bool valid_status=status==ReceptionTimeStatus::UnrefinedEpochTag ||
        status==ReceptionTimeStatus::CallerAttestedPhysicalGpst ||
        status==ReceptionTimeStatus::ClockCorrectedPhysicalGpst;
    if(!valid_status || (reception_time!=initial.epoch_time_ &&
       status==ReceptionTimeStatus::UnrefinedEpochTag)) {
        result.status=EpochProductStatus::InvalidInput;return result;
    }
    try {static_cast<void>(reception_time.add_ns(-kNanosecondsPerSecond));}
    catch(const std::overflow_error&) {
        result.status=EpochProductStatus::InvalidInput;return result;
    }
    const EpochProductContext shifted(owner_,initial.mode_,initial.epoch_time_,reception_time,
        status,initial.available_at_,initial.links_,initial.transition_);
    std::vector<EpochProductLink> links;
    bool geometry_failure=false;
    for(std::size_t i=0;i<shifted.links_.size();++i) {
        const auto one=restrict_links(shifted,{i});
        if(!one) return result;
        auto refreshed=refresh_local_context(*one,antenna);
        if(refreshed.status==EpochProductStatus::InvalidInput) {
            result.status=refreshed.status;return result;
        }
        geometry_failure=geometry_failure || refreshed.status==EpochProductStatus::GeometryFailure;
        for(auto& d:refreshed.diagnostics) result.diagnostics.push_back(std::move(d));
        if(refreshed.context) links.push_back(refreshed.context->links().front());
    }
    result.status=links.empty()?
        (geometry_failure?EpochProductStatus::GeometryFailure:EpochProductStatus::ProductsUnavailable):
        EpochProductStatus::Success;
    if(!links.empty()) result.context=EpochProductContext(owner_,initial.mode_,initial.epoch_time_,
        reception_time,status,initial.available_at_,std::move(links),initial.transition_);
    return result;
}

/** @brief Evaluate only the selected observation rows using the locked adapter.
 * @param link Selected link. @param clock Receiver clock state.
 * @param corrections Path terms evaluated for this exact link/model.
 * @param ambiguity_cycles Caller-managed float ambiguity.
 * @return Independent observation predictions, restricted to eligible requested rows. */
LinkObservationPrediction predict_epoch_link(const EpochProductLink& link,const ReceiverClock& clock,
    const PathCorrections& corrections,std::optional<double> ambiguity_cycles) {
    const auto& r=link.request;
    LinkObservationPrediction result;
    if(const auto* g=std::get_if<PreciseLinkGeometry>(&link.geometry)) {
        result=predict_precise_gps_observation(*g,r.observation,clock,corrections,r.health,ambiguity_cycles);
    } else {
        const auto p=predict_gps_observation(std::get<GpsSignalGeometry>(link.geometry),
            r.observation,clock,corrections,r.health,link.broadcast_l5_bias,ambiguity_cycles);
        result={p.pseudorange,p.carrier_phase,p.range_rate,false,p.unspecified_path_corrections};
    }
    mask_rows(result,r.required);
    return result;
}

}
