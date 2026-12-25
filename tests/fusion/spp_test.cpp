#include "gnss_test_fixture.hpp"

namespace navref::gnss {
namespace {
using namespace test_fixture;

/** @brief Use a known broadcast receiver and clock to synthesize code, then solve from a seed. */
TEST(Spp, BroadcastPositionClockAndPartialProducts) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=12345.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<7;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        auto terms=corrections();
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},terms,SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        records.push_back(e);requests.push_back(r);
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto evaluate=[](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        if(link.request.observation.satellite.number==7) return std::nullopt;
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto r=fusion::solve_pseudorange_position_epoch(selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;});
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,clock,1e-3);
    EXPECT_EQ(r.solution->mode,ProductMode::Broadcast);
    EXPECT_EQ(r.solution->rows.size(),6u);
    EXPECT_EQ(r.solution->degrees_of_freedom,2);
    ASSERT_EQ(r.exclusions.size(),1u);
    EXPECT_EQ(r.exclusions[0].satellite.number,7);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,8u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,7u);
    EXPECT_TRUE(r.solution->covariance.allFinite());
    EXPECT_GT(r.solution->covariance.diagonal().minCoeff(),0.0);
}

/** @brief A product-available code link does not imply an observable SPP solution. */
TEST(Spp, RejectInsufficientCode) {
    auto s=selector(ProductMode::Precise,bundle());
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto r=fusion::solve_pseudorange_position_epoch(s,at(150),at(150),antenna_states(),0,{code()},evaluate,[](const EpochProductLink&){return 1.0;});
    EXPECT_EQ(r.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(r.solution);
    ASSERT_TRUE(r.selection && r.selection->context);
}



/** @brief Independent static APC/CLK/OSB reference, varying additive path gradient
 * and partial precise coverage. */
TEST(Spp, PreciseIndependentReference) {
    const auto truth=receiver().position_ecef_m;
    constexpr double rx_clock=4321.0;
    constexpr double sv_clock=2e-4;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{}, "FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::map<SatelliteId,Eigen::Vector3d> positions,gradients;
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth+directions[i]*22000000.0;
        const Eigen::Vector3d grad=0.02*directions[(i+1)%directions.size()];
        positions.emplace(sat,pos);gradients.emplace(sat,grad);
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25+i*0.1,{},3*i+3)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        r.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+5.0+2.4+0.3+(1.25+i*0.1)*1e-9*kSpeedOfLightMps;
        requests.push_back(r);
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL1Ca;
    model.periodic_relativity=PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,{}};
    auto s=selector(ProductMode::Precise,std::move(b));
    auto seed=antenna_states();seed.broadcast.reset();
    seed.precise->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto path=[&](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const auto grad=gradients.at(link.request.observation.satellite);
        auto c=corrections();
        c.other_code_m+=grad.dot(g.link.antenna.position_ecef_m-truth);
        return fusion::SppPathTerms{c,grad,kIndependent};
    };
    std::size_t weight_calls=0;
    const auto noise=[&](const EpochProductLink&)->std::optional<double>{++weight_calls;return 2.0;};
    const auto t=at(150).add_ns(73384000);
    const auto r=fusion::solve_pseudorange_position_epoch(s,t,t,seed,0,requests,path,noise);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection && r.linear_diagnostics);
    EXPECT_EQ(r.solution->mode,ProductMode::Precise);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    EXPECT_LT((r.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,rx_clock,1e-3);
    EXPECT_EQ(r.solution->rows.size(),6u);
    EXPECT_EQ(r.solution->distinct_satellites,6u);
    EXPECT_EQ(weight_calls,12u);
    EXPECT_FALSE(r.solution->frozen_path_jacobian);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,7u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,6u);
    Eigen::MatrixXd H(6,4);
    for(std::size_t i=0;i<r.solution->rows.size();++i) {
        const auto sat=r.solution->rows[i].satellite;
        const auto pos=positions.at(sat);
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(static_range(pos,truth+dx)-static_range(pos,truth-dx))+
                gradients.at(sat)(j);
        }
        H(i,3)=1;
    }
    const Eigen::Matrix4d expected=4.0*(H.transpose()*H).ldlt().solve(Eigen::Matrix4d::Identity());
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
}

/** @brief Independent static APC/CLK/OSB reference, varying additive path gradient
 * and partial precise coverage. */
TEST(Spp, PreciseCorrelatedMulticode) {
    const auto truth=receiver().position_ecef_m;
    constexpr double rx_clock=4321.0;
    constexpr double sv_clock=2e-4;
    constexpr double ifb_q=2.75,ifb_i=-1.0,ifb_sigma=0.4;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{}, "FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::map<SatelliteId,Eigen::Vector3d> positions,gradients;
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        r.observation.pseudorange_m.standard_deviation=1.0;
        r.observation.cn0_dbhz={45.0,MeasurementStatus::Valid,{}};
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth+directions[i]*22000000.0;
        const Eigen::Vector3d grad=0.02*directions[(i+1)%directions.size()];
        positions.emplace(sat,pos);gradients.emplace(sat,grad);
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25+i*0.1,{},3*i+3)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        r.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+5.0+2.4+0.3+(1.25+i*0.1)*1e-9*kSpeedOfLightMps;
        requests.push_back(r);
        auto l5=r;l5.observation.signal=SignalId::GpsL5Q;
        auto bias=osb("C5Q",3.0,{},100+i);
        bias.satellite=sat;bias.svn="G"+std::to_string(100+i);
        bia.records.push_back(bias);
        const double gamma=std::pow(1575420000.0/1176450000.0,2);
        l5.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+gamma*5.0+2.4+0.3+3.0e-9*kSpeedOfLightMps+ifb_q;
        requests.push_back(l5);
        if(i==0) {
            auto l5i=l5;l5i.observation.signal=SignalId::GpsL5I;
            auto ib=osb("C5I",3.0,{},200+i);
            ib.satellite=sat;ib.svn="G"+std::to_string(100+i);
            bia.records.push_back(ib);
            *l5i.observation.pseudorange_m.value+=ifb_i-ifb_q;
            requests.push_back(l5i);
        }
    }
    auto missing=code();missing.observation.satellite.number=30;requests.push_back(missing);
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.periodic_relativity=PeriodicRelativity::Included;
    const auto zero_offset=[](SatelliteId sat,SignalId sig,GnssTime t)->std::optional<SatelliteAntennaOffset>{
        return SatelliteAntennaOffset{sat,sig,t,"IGS20","antenna",Eigen::Vector3d::Zero(),Eigen::Vector3d::Zero()};
    };
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,zero_offset};
    auto s=selector(ProductMode::Precise,b);
    auto seed=antenna_states();seed.broadcast.reset();
    seed.precise->position_ecef_m+=Eigen::Vector3d(300,-200,150);
    const auto path=[&](const EpochProductLink& link)->std::optional<fusion::SppPathTerms> {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const auto grad=gradients.at(link.request.observation.satellite);
        auto c=corrections();
        c.other_code_m+=grad.dot(g.link.antenna.position_ecef_m-truth);
        return fusion::SppPathTerms{c,grad,kIndependent};
    };
    std::size_t weight_calls=0;
    CodeNoisePolicy noise_policy;
    noise_policy.multipath_zenith_sigma_m=0;
    noise_policy.precise={1.5,0};
    noise_policy.zenith_tropo_sigma_m=0.5;
    noise_policy.zenith_iono_l1_sigma_m=0.3;
    noise_policy.iono_mapping=ElevationMapping::Cosecant;
    /* This synthetic geometry includes below-horizon directions by construction.
     * Inject a common external elevation to isolate the stochastic model math. */
    constexpr double elevation=0.523598775598298873;
    const auto noise=[&](const EpochProductLink& link,const CodeCorrectionContext& context){
        ++weight_calls;
        return evaluate_code_noise(link.request.observation,elevation,ProductMode::Precise,context,noise_policy);
    };
    const auto t=at(150).add_ns(73384000);
    fusion::SppPolicy spp_policy;spp_policy.receiver_id="synthetic";
    spp_policy.receiver_bias_calibration.emplace(SignalId::GpsL5Q,
        fusion::SppReceiverBiasCalibration{"synthetic-q",at(0),at(360),ifb_q,ifb_sigma});
    spp_policy.receiver_bias_calibration.emplace(SignalId::GpsL5I,
        fusion::SppReceiverBiasCalibration{"synthetic-i",at(0),at(360),ifb_i,0.2});
    const auto r=fusion::solve_pseudorange_position_epoch(s,t,t,seed,0,requests,path,noise,spp_policy);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution && r.selection && r.linear_diagnostics);
    EXPECT_EQ(r.solution->mode,ProductMode::Precise);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    EXPECT_LT((r.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,rx_clock,1e-3);
    EXPECT_EQ(r.solution->rows.size(),12u);
    EXPECT_EQ(r.solution->distinct_satellites,6u);
    EXPECT_EQ(weight_calls,26u);
    EXPECT_FALSE(r.solution->frozen_path_jacobian);
    EXPECT_EQ(r.selection->attempts[0].eligible_satellites,7u);
    EXPECT_EQ(r.selection->attempts[0].ready_satellites,6u);
    Eigen::MatrixXd H(12,4);
    for(std::size_t i=0;i<r.solution->rows.size();++i) {
        const auto sat=r.solution->rows[i].satellite;
        const auto pos=positions.at(sat);
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(static_range(pos,truth+dx)-static_range(pos,truth-dx))+
                gradients.at(sat)(j);
        }
        H(i,3)=1;
    }
    const auto& R=r.solution->measurement_covariance_m2;
    ASSERT_EQ(R.rows(),12);
    const double gamma=std::pow(1575420000.0/1176450000.0,2);
    EXPECT_NEAR(R(0,1),1.5*1.5+1.0*1.0+0.6*0.6*gamma,1e-12);
    ASSERT_EQ(r.noise_diagnostics.size(),13u);
    EXPECT_TRUE(r.noise_diagnostics[0].result.used_receiver_sigma);
    EXPECT_TRUE(r.noise_diagnostics[0].result.used_cn0);
    EXPECT_EQ(R(0,2),0.0);
    EXPECT_NEAR(R(1,3),ifb_sigma*ifb_sigma,1e-12);
    EXPECT_EQ(r.solution->clock_reference_signal,SignalId::GpsL1Ca);
    EXPECT_EQ(r.solution->applied_receiver_bias_calibration.size(),1u);
    ASSERT_EQ(r.exclusions.size(),1u);
    EXPECT_EQ(r.exclusions[0].reason,fusion::SppExclusionReason::DuplicateFrequency);
    ASSERT_TRUE(r.final_weight_consistent);EXPECT_TRUE(*r.final_weight_consistent);
    const Eigen::Matrix4d expected=(H.transpose()*R.ldlt().solve(H)).ldlt().solve(Eigen::Matrix4d::Identity());
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
    EXPECT_EQ(r.solution->degrees_of_freedom,8);

    // Default estimation keeps uncalibrated L5 in the fix and recovers the IFB.
    auto uncalibrated=selector(ProductMode::Precise,b);
    const auto single=fusion::solve_pseudorange_position_epoch(uncalibrated,t,t,seed,0,requests,path,noise);
    ASSERT_EQ(single.status,fusion::SppStatus::Success);
    ASSERT_TRUE(single.solution);
    EXPECT_EQ(single.solution->rows.size(),12u);
    ASSERT_TRUE(single.solution->estimated_signal_bias_m.count(SignalId::GpsL5Q));
    EXPECT_NEAR(single.solution->estimated_signal_bias_m.at(SignalId::GpsL5Q),ifb_q,1e-3);
    EXPECT_LT((single.solution->position_ecef_m-truth).norm(),1e-3);

    // Explicit exclusion still drops every uncalibrated non-reference code.
    fusion::SppPolicy excluded_policy;
    excluded_policy.estimate_uncalibrated_signal_bias=false;
    auto excluded_selector=selector(ProductMode::Precise,b);
    const auto excluded=fusion::solve_pseudorange_position_epoch(
        excluded_selector,t,t,seed,0,requests,path,noise,excluded_policy);
    ASSERT_EQ(excluded.status,fusion::SppStatus::Success);
    ASSERT_TRUE(excluded.solution);
    EXPECT_EQ(excluded.solution->rows.size(),6u);
    ASSERT_EQ(excluded.exclusions.size(),7u);
    for(const auto& e:excluded.exclusions)
        EXPECT_EQ(e.reason,fusion::SppExclusionReason::UncalibratedReceiverBias);

    // Expired calibration is equally inadmissible; I is deliberately removed.
    auto expired_policy=spp_policy;
    expired_policy.receiver_bias_calibration.at(SignalId::GpsL5Q).valid_until=at(100);
    expired_policy.receiver_bias_calibration.erase(SignalId::GpsL5I);
    auto expired=selector(ProductMode::Precise,b);
    const auto stale=fusion::solve_pseudorange_position_epoch(expired,t,t,seed,0,requests,path,noise,expired_policy);
    ASSERT_EQ(stale.status,fusion::SppStatus::Success);
    ASSERT_TRUE(stale.solution);EXPECT_EQ(stale.solution->rows.size(),6u);

    // Same-epoch code-derived ionosphere is not admissible under independent-noise WLS.
    auto endogenous=selector(ProductMode::Precise,b);
    const auto bad_path=[&](const EpochProductLink& link) {
        auto p=path(link);
        p->correction_context.ionosphere_source=IonosphereCorrectionSource::SameEpochCodeDerived;
        return p;
    };
    const auto rejected=fusion::solve_pseudorange_position_epoch(endogenous,t,t,seed,0,requests,bad_path,noise,spp_policy);
    EXPECT_EQ(rejected.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(rejected.solution);
    ASSERT_EQ(rejected.exclusions.size(),13u);
    for(const auto& e:rejected.exclusions)
        EXPECT_EQ(e.reason,fusion::SppExclusionReason::UnsupportedCorrectionProvenance);

    // The actual filter estimates can be shared by L1/L5 code at the same epoch.
    const auto filtered_path=[&](const EpochProductLink& link) {
        auto p=path(link);
        const auto sat=link.request.observation.satellite;
        const double g=0.02/kGpsL1L5Kappa;
        IonosphereEstimate e{t,1,5.0,0,0,Eigen::Matrix3d::Zero(),
            IonosphereAnchor::ExternalPrior,"synthetic-gim","synthetic-gf",g,false,2.0,
            "synthetic",sat,SignalId::GpsL5Q};
        e.covariance(0,0)=0.36+g*g*2.0;
        p->correction_context=filtered_ionosphere_context(e,"synthetic-kf","synthetic-tropo");
        return p;
    };
    auto filtered_selector=selector(ProductMode::Precise,b);
    const auto filtered=fusion::solve_pseudorange_position_epoch(filtered_selector,t,t,seed,0,requests,
        filtered_path,noise,spp_policy);
    ASSERT_EQ(filtered.status,fusion::SppStatus::Success);
    ASSERT_TRUE(filtered.solution);
    EXPECT_EQ(filtered.solution->rows.size(),12u);
    EXPECT_LT((filtered.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_EQ(filtered.ionosphere_covariance_diagnostics.size(),6u);
    for(const auto& d:filtered.ionosphere_covariance_diagnostics)
        EXPECT_EQ(d.method,IonosphereCovarianceMethod::MatchedPairPropagation);
    EXPECT_FALSE(filtered.solution->measurement_covariance_m2.isApprox(R,1e-6));

    const auto initialized_path=[&](const EpochProductLink& link) {
        auto p=filtered_path(link);
        auto& c=*p->correction_context.filtered;
        c.current_code_sensitivity=1/kGpsL1L5Kappa;
        c.posterior_variance_m2=2/(kGpsL1L5Kappa*kGpsL1L5Kappa);
        c.initialized_this_epoch=true;
        return p;
    };
    auto init_selector=selector(ProductMode::Precise,b);
    const auto init=fusion::solve_pseudorange_position_epoch(init_selector,t,t,seed,0,requests,
        initialized_path,noise,spp_policy);
    ASSERT_EQ(init.status,fusion::SppStatus::Success);
    ASSERT_TRUE(init.solution);
    EXPECT_EQ(init.solution->rows.size(),6u);
    EXPECT_LT((init.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_EQ(std::count_if(init.exclusions.begin(),init.exclusions.end(),[](const auto& e){
        return e.reason==fusion::SppExclusionReason::RedundantIonosphereFreeCode;
    }),6);
    // Unknown provenance alone is not a hard rejection.
    auto unknown_selector=selector(ProductMode::Precise,b);
    const auto unknown_path=[&](const EpochProductLink& link) {
        auto p=path(link);p->correction_context={};return p;
    };
    const auto unknown=fusion::solve_pseudorange_position_epoch(unknown_selector,t,t,seed,0,requests,
        unknown_path,noise,spp_policy);
    ASSERT_EQ(unknown.status,fusion::SppStatus::Success);
    ASSERT_TRUE(unknown.solution);
    EXPECT_EQ(unknown.solution->rows.size(),12u);
    EXPECT_EQ(unknown.accepted_correction_contexts[0].ionosphere_source,IonosphereCorrectionSource::Unknown);

    // A masked link may re-enter ONLY at an outer boundary, and weights may change.
    auto reweighted=selector(ProductMode::Precise,b);
    const auto moving_noise=[&](const EpochProductLink& link,const CodeCorrectionContext& context) {
        const auto& g=std::get<PreciseLinkGeometry>(link.geometry);
        const bool far=(g.link.antenna.position_ecef_m-truth).norm()>100;
        auto report=evaluate_code_noise(link.request.observation,elevation,ProductMode::Precise,context,noise_policy);
        if(far && link.request.observation.satellite.number==6 &&
           link.request.observation.signal==SignalId::GpsL5Q) {
            report.status=CodeNoiseStatus::BelowElevationMask;report.terms.reset();
        } else if(far && report.terms) report.terms->tracking_sigma_m*=2;
        return report;
    };
    const auto rw=fusion::solve_pseudorange_position_epoch(reweighted,t,t,seed,0,requests,path,moving_noise,spp_policy);
    ASSERT_EQ(rw.status,fusion::SppStatus::Success);
    ASSERT_TRUE(rw.solution && rw.final_weight_consistent);
    EXPECT_TRUE(*rw.final_weight_consistent);
    EXPECT_EQ(rw.outer_reweights,1u);
    EXPECT_EQ(rw.solution->rows.size(),12u);
    EXPECT_TRUE(rw.solution->measurement_covariance_m2.isApprox(R,1e-12));

    auto frozen=selector(ProductMode::Precise,b);
    auto frozen_policy=spp_policy;frozen_policy.max_outer_reweights=0;
    const auto fr=fusion::solve_pseudorange_position_epoch(frozen,t,t,seed,0,requests,path,moving_noise,frozen_policy);
    ASSERT_EQ(fr.status,fusion::SppStatus::Success);
    ASSERT_TRUE(fr.solution && fr.final_weight_consistent);
    EXPECT_FALSE(*fr.final_weight_consistent);
    EXPECT_EQ(fr.solution->rows.size(),11u);
    EXPECT_EQ(fr.outer_reweights,0u);

    // Nonzero deterministic perturbations: compare both state and objective to
    // an independent finite-difference nonlinear GLS reference.
    auto perturbed=requests;
    for(auto& req:perturbed) {
        const int sat=req.observation.satellite.number;
        const double error=(sat%2?1.0:-1.0)*(0.4*sat+
            (req.observation.signal==SignalId::GpsL1Ca?0.3:1.1));
        if(req.observation.pseudorange_m.value) *req.observation.pseudorange_m.value+=error;
    }
    auto nonzero=selector(ProductMode::Precise,b);
    const auto nz=fusion::solve_pseudorange_position_epoch(nonzero,t,t,seed,0,perturbed,path,noise,spp_policy);
    ASSERT_EQ(nz.status,fusion::SppStatus::Success);
    ASSERT_TRUE(nz.solution);
    const auto& rows=nz.solution->rows;
    ASSERT_EQ(rows.size(),12u);
    Eigen::MatrixXd Rref=Eigen::MatrixXd::Zero(12,12);
    Eigen::VectorXd observations(12);
    for(Eigen::Index i=0;i<12;++i) {
        const auto& row=rows[static_cast<std::size_t>(i)];
        const auto it=std::find_if(perturbed.begin(),perturbed.end(),[&](const auto& req){
            return req.observation.satellite==row.satellite && req.observation.signal==row.signal;
        });
        ASSERT_TRUE(it!=perturbed.end() && it->observation.pseudorange_m.value);
        observations(i)=*it->observation.pseudorange_m.value;
        const double gi=row.signal==SignalId::GpsL1Ca?1.0:gamma;
        for(Eigen::Index j=0;j<12;++j) {
            const auto& other=rows[static_cast<std::size_t>(j)];
            const double gj=other.signal==SignalId::GpsL1Ca?1.0:gamma;
            Rref(i,j)=(i==j?1.0:0.0)+(row.satellite==other.satellite?3.25+0.36*gi*gj:0.0)+
                (row.signal==SignalId::GpsL5Q && other.signal==SignalId::GpsL5Q?ifb_sigma*ifb_sigma:0.0);
        }
    }
    EXPECT_TRUE(nz.solution->measurement_covariance_m2.isApprox(Rref,1e-12));
    const auto predict=[&](const Eigen::Vector4d& x) {
        Eigen::VectorXd y(12);
        for(Eigen::Index i=0;i<12;++i) {
            const auto& row=rows[static_cast<std::size_t>(i)];
            const bool l1=row.signal==SignalId::GpsL1Ca;
            const double osb_ns=l1?1.25+0.1*(row.satellite.number-1):3.0;
            y(i)=static_range(positions.at(row.satellite),x.head<3>())+x(3)-
                kSpeedOfLightMps*sv_clock+5.0*(l1?1.0:gamma)+2.4+0.3+
                osb_ns*1e-9*kSpeedOfLightMps+(l1?0.0:ifb_q)+
                gradients.at(row.satellite).dot(x.head<3>()-truth);
        }
        return y;
    };
    const auto jacobian=[&](const Eigen::Vector4d& x) {
        Eigen::MatrixXd J(12,4);
        for(int j=0;j<4;++j) {
            const Eigen::Vector4d dx=0.5*Eigen::Vector4d::Unit(j);
            J.col(j)=predict(x+dx)-predict(x-dx);
        }
        return J;
    };
    Eigen::Vector4d xref;xref<<truth,rx_clock;
    const Eigen::LDLT<Eigen::MatrixXd> rfactor(Rref);
    for(int i=0;i<8;++i) {
        const Eigen::MatrixXd J=jacobian(xref);
        const Eigen::VectorXd v=observations-predict(xref);
        const Eigen::Matrix4d info=J.transpose()*rfactor.solve(J);
        const Eigen::Vector4d increment=info.ldlt().solve(J.transpose()*rfactor.solve(v));
        xref+=increment;
    }
    const Eigen::VectorXd vref=observations-predict(xref);
    EXPECT_LT((nz.solution->position_ecef_m-xref.head<3>()).norm(),1e-3);
    EXPECT_NEAR(nz.solution->clock_bias_m,xref(3),1e-3);
    EXPECT_GT(nz.solution->weighted_residual_sum_squares,0.01);
    EXPECT_NEAR(nz.solution->weighted_residual_sum_squares,vref.dot(rfactor.solve(vref)),1e-5);
    const Eigen::MatrixXd Jref=jacobian(xref);
    const Eigen::Matrix4d info=Jref.transpose()*rfactor.solve(Jref);
    EXPECT_TRUE(nz.solution->covariance.isApprox(info.ldlt().solve(Eigen::Matrix4d::Identity()),1e-6));
}

/** @brief The default pseudorange overload binds the same code noise policy as an explicit callback. */
TEST(Spp, BuiltInNoiseOverload) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=1234.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<32;++i) {
        auto e=broadcast_record();e.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        e.m0_rad+=0.91*i;e.omega0_rad+=0.51*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto z=predict_gps_observation(*g.geometry,r.observation,{clock},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.cn0_dbhz={40.0,MeasurementStatus::Valid,{}};
        records.push_back(e);requests.push_back(r);
    }
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    EpochProductSelector other(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;policy.noise.tracking.floor_m=0.9;
    const auto a=fusion::solve_pseudorange_position_epoch(s,t,t,antenna_states(),clock,requests,path,policy);
    const auto b=fusion::solve_pseudorange_position_epoch(other,t,t,antenna_states(),clock,requests,path,
        [&](const EpochProductLink& l,const CodeCorrectionContext& c){return evaluate_link_code_noise(l,c,policy.noise);},policy);
    ASSERT_EQ(a.status,fusion::SppStatus::Success);
    ASSERT_EQ(b.status,fusion::SppStatus::Success);
    ASSERT_TRUE(a.solution && b.solution);
    EXPECT_LT((a.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-5);
    EXPECT_NEAR(a.solution->clock_bias_m,clock,1e-5);
    EXPECT_TRUE(a.solution->covariance.isApprox(b.solution->covariance,1e-12));
    EXPECT_TRUE(a.solution->measurement_covariance_m2.isApprox(b.solution->measurement_covariance_m2,1e-12));
}

/**
 * @brief ReceiverLocalTag recovers physical reception GPST, antenna position and clock bias for +21 ms and -38 ms offsets.
 */
TEST(Spp, ReceiverLocalTagConvergesForLargeClockBias) {
    const auto truth=receiver();
    const auto t_phys=at(150);
    for(const double bias_s:{0.021,-0.038}) {
        const double clock_m=bias_s*kSpeedOfLightMps;
        const auto shift_ns=static_cast<std::int64_t>(std::llround(bias_s*1e9));
        const auto t_rcv=t_phys.add_ns(shift_ns);
        std::vector<GpsLnavEphemeris> records;
        std::vector<EpochLinkRequest> requests;
        for(int i=0;i<8;++i) {
            auto e=broadcast_record();
            e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
            e.m0_rad+=0.85*i;
            e.omega0_rad+=0.9*i;
            e.source_line=i+1;
            const auto geometry=solve_gps_geometry(e,t_phys,truth);
            ASSERT_TRUE(geometry.geometry);
            auto r=code();r.observation.satellite=e.satellite;
            const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
                {clock_m},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
            ASSERT_TRUE(predicted.pseudorange.value);
            r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
            records.push_back(e);requests.push_back(r);
        }
        auto seed=antenna_states();seed.precise.reset();
        seed.broadcast->position_ecef_m+=Eigen::Vector3d(200,-150,120);
        const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
            return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
        };
        const auto sigma=[](const EpochProductLink&){return 2.0;};

        /* Passing raw t_rcv under PhysicalGpst leaves large satellite-motion error. */
        EpochProductSelector naive_sel(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
            EpochProductPolicy{},std::nullopt);
        const auto naive=fusion::solve_pseudorange_position_epoch(
            naive_sel,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma);
        ASSERT_EQ(naive.status,fusion::SppStatus::Success);
        ASSERT_TRUE(naive.solution);
        EXPECT_GT((naive.solution->position_ecef_m-truth.position_ecef_m).norm(),5.0);
        EXPECT_EQ(naive.reception_time_updates,0u);
        EXPECT_EQ(naive.solution->epoch_time,t_rcv);
        EXPECT_EQ(naive.solution->reception_time,t_rcv);
        EXPECT_EQ(naive.solution->reception_time_status,ReceptionTimeStatus::CallerAttestedPhysicalGpst);

        /* Under ReceiverLocalTag, outer refinement recovers physical reception GPST and truth. */
        EpochProductSelector tag_sel(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
            EpochProductPolicy{},std::nullopt);
        fusion::SppPolicy tag_policy;
        tag_policy.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
        const auto refined=fusion::solve_pseudorange_position_epoch(
            tag_sel,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma,tag_policy);
        ASSERT_EQ(refined.status,fusion::SppStatus::Success);
        ASSERT_TRUE(refined.solution);
        EXPECT_GE(refined.reception_time_updates,1u);
        EXPECT_LE(refined.reception_time_updates,3u);
        EXPECT_LT((refined.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
        EXPECT_NEAR(refined.solution->clock_bias_m,clock_m,1e-3);
        EXPECT_LE(std::abs(refined.solution->reception_time.difference_ns(t_phys)),10);
        EXPECT_EQ(refined.solution->epoch_time,t_rcv);
        EXPECT_EQ(refined.solution->reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    }
}

/**
 * @brief Physical reception GPST and position remain continuous across a +21 ms RAWX clock reset.
 */
TEST(Spp, ReceiverLocalTagContinuousAcrossRawxClockReset) {
    const auto truth=receiver();
    const auto t_phys_0=at(150);
    const auto t_phys_1=t_phys_0.add_ns(100000000);
    constexpr double bias_0_s=-0.022;
    constexpr double bias_1_s=-0.001;
    const auto t_rcv_0=t_phys_0.add_ns(-22000000);
    const auto t_rcv_1=t_phys_1.add_ns(-1000000);
    EXPECT_EQ(t_rcv_1.difference_ns(t_rcv_0),121000000);

    std::vector<GpsLnavEphemeris> records;
    for(int i=0;i<8;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        records.push_back(e);
    }
    const auto make_requests=[&](GnssTime t_phys,double bias_s) {
        std::vector<EpochLinkRequest> reqs;
        for(const auto& e:records) {
            const auto g=solve_gps_geometry(e,t_phys,truth);
            EXPECT_TRUE(g.geometry);
            auto r=code();r.observation.satellite=e.satellite;
            const auto p=predict_gps_observation(*g.geometry,r.observation,
                {bias_s*kSpeedOfLightMps},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
            EXPECT_TRUE(p.pseudorange.value);
            r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
            reqs.push_back(r);
        }
        return reqs;
    };
    EpochProductSelector sel(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{},std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(150,-100,80);
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};
    fusion::SppPolicy policy;
    policy.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;

    const auto r0=fusion::solve_pseudorange_position_epoch(
        sel,t_rcv_0,t_rcv_0,seed,0.0,make_requests(t_phys_0,bias_0_s),evaluate,sigma,policy);
    const auto r1=fusion::solve_pseudorange_position_epoch(
        sel,t_rcv_1,t_rcv_1,seed,0.0,make_requests(t_phys_1,bias_1_s),evaluate,sigma,policy);
    ASSERT_EQ(r0.status,fusion::SppStatus::Success);
    ASSERT_EQ(r1.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r0.solution && r1.solution);
    EXPECT_LT((r0.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_LT((r1.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r1.solution->clock_bias_m-r0.solution->clock_bias_m,0.021*kSpeedOfLightMps,1e-2);
    EXPECT_LE(std::abs(r1.solution->reception_time.difference_ns(r0.solution->reception_time)-100000000),10);
}

/**
 * @brief ReceiverLocalTag enforces correction magnitude, update budget and policy validation bounds.
 */
TEST(Spp, ReceiverLocalTagRejectsExcessiveClockCorrectionAndBudget) {
    fusion::SppPolicy bad_tol;bad_tol.reception_time_tolerance_s=0.0;
    EXPECT_FALSE(fusion::valid_spp_policy(bad_tol));
    fusion::SppPolicy bad_sub_ns;bad_sub_ns.reception_time_tolerance_s=0.5e-9;
    EXPECT_FALSE(fusion::valid_spp_policy(bad_sub_ns));
    fusion::SppPolicy bad_max;bad_max.max_reception_time_correction_s=-0.1;
    EXPECT_FALSE(fusion::valid_spp_policy(bad_max));
    fusion::SppPolicy bad_updates;bad_updates.max_reception_time_updates=11;
    EXPECT_FALSE(fusion::valid_spp_policy(bad_updates));

    const auto truth=receiver();
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    const auto t_rcv=t_phys.add_ns(21000000);
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<7;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,
            {bias_s*kSpeedOfLightMps},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        records.push_back(e);requests.push_back(r);
    }
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    EpochProductSelector s1(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy tight_bound;
    tight_bound.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    tight_bound.max_reception_time_correction_s=0.010;
    const auto r_bound=fusion::solve_pseudorange_position_epoch(
        s1,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma,tight_bound);
    EXPECT_EQ(r_bound.status,fusion::SppStatus::ReceptionTimeNonConvergence);
    EXPECT_FALSE(r_bound.solution);

    EpochProductSelector s2(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy zero_budget;
    zero_budget.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    zero_budget.max_reception_time_updates=0;
    const auto r_budget=fusion::solve_pseudorange_position_epoch(
        s2,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma,zero_budget);
    EXPECT_EQ(r_budget.status,fusion::SppStatus::ReceptionTimeNonConvergence);
    EXPECT_FALSE(r_budget.solution);
}

/**
 * @brief Precise mode under ReceiverLocalTag refines satellite SP3/CLK geometry to physical GPST for a +21 ms offset.
 */
TEST(Spp, PreciseReceiverLocalTagConvergesForLargeClockBias) {
    const auto truth=receiver();
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double rx_clock_m=bias_s*kSpeedOfLightMps;
    constexpr double sv_clock=2e-4;
    const auto t_rcv=t_phys.add_ns(21000000);
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{},"FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d base_pos=truth.position_ecef_m+directions[i]*22000000.0;
        /* Radial plus tangential motion so a +21 ms reception-time shift creates a >10 m LOS offset. */
        const Eigen::Vector3d vel=directions[i]*(800.0*(i%2==0?1.0:-1.0))+
            directions[(i+1)%directions.size()]*2800.0;
        for(int j=0;j<=12;++j) {
            const auto tj=at(j*30);
            const double dt=tj.difference_seconds(t_phys);
            orbit.satellites[sat].push_back({tj,base_pos+vel*dt,false,false,false,"sp3"});
            clk.satellites[sat].push_back({tj,sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25+i*0.1,{},3*i+3)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        requests.push_back(r);
    }
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL1Ca;
    model.periodic_relativity=PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    const auto make_bundle=[&]() {
        return PreciseProductBundle{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
            PreciseBiasStore(bia,{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,{}};
    };

    /* Synthesize exact pseudoranges at t_phys using the precise product geometry. */
    auto gen_sel=selector(ProductMode::Precise,make_bundle());
    auto truth_kin=antenna_states();truth_kin.broadcast.reset();truth_kin.precise=truth;
    const auto gen=gen_sel.begin_epoch(t_phys,t_phys,truth_kin,requests);
    ASSERT_TRUE(gen.context);
    ASSERT_EQ(gen.context->links().size(),requests.size());
    for(std::size_t i=0;i<requests.size();++i) {
        const auto pred=predict_epoch_link(gen.context->links()[i],{rx_clock_m},corrections(),std::nullopt);
        ASSERT_TRUE(pred.pseudorange.value);
        requests[i].observation.pseudorange_m.value=pred.pseudorange.value->predicted;
    }

    auto seed=truth_kin;
    seed.precise->position_ecef_m+=Eigen::Vector3d(200,-150,100);
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    auto naive_sel=selector(ProductMode::Precise,make_bundle());
    const auto naive=fusion::solve_pseudorange_position_epoch(
        naive_sel,t_rcv,t_rcv,seed,0.0,requests,path,sigma);
    ASSERT_EQ(naive.status,fusion::SppStatus::Success);
    ASSERT_TRUE(naive.solution);
    EXPECT_GT((naive.solution->position_ecef_m-truth.position_ecef_m).norm(),5.0);

    auto tag_sel=selector(ProductMode::Precise,make_bundle());
    fusion::SppPolicy tag_policy;
    tag_policy.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto refined=fusion::solve_pseudorange_position_epoch(
        tag_sel,t_rcv,t_rcv,seed,0.0,requests,path,sigma,tag_policy);
    ASSERT_EQ(refined.status,fusion::SppStatus::Success);
    ASSERT_TRUE(refined.solution);
    EXPECT_GE(refined.reception_time_updates,1u);
    EXPECT_EQ(refined.solution->mode,ProductMode::Precise);
    EXPECT_EQ(refined.solution->epoch_time,t_rcv);
    EXPECT_EQ(refined.solution->reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_LE(std::abs(refined.solution->reception_time.difference_ns(t_phys)),10);
    EXPECT_LT((refined.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(refined.solution->clock_bias_m,rx_clock_m,1e-3);
}

/**
 * @brief Five-state GPS+Galileo SPP recovers position, GPS clock, Galileo ISB and physical GPST under ReceiverLocalTag.
 */
TEST(Spp, MixedGpsGalileoWithIsbAndReceiverLocalTag) {
    const auto truth=receiver();
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double gps_clock_m=bias_s*kSpeedOfLightMps;
    constexpr double gal_isb_m=18.75;
    const auto t_rcv=t_phys.add_ns(21000000);

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<4;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gps_records.push_back(e);requests.push_back(r);
    }
    for(int i=0;i<4;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.2+0.95*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.4+1.1*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(100+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m+gal_isb_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gal_records.push_back(e);requests.push_back(r);
    }
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(200,-150,120);
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    EpochProductSelector sel(Oracle(gps_records,{},gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy policy;
    policy.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto r=fusion::solve_pseudorange_position_epoch(
        sel,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma,policy);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,gps_clock_m,1e-3);
    ASSERT_TRUE(r.solution->galileo_isb_m && r.solution->galileo_isb_sigma_m && r.solution->full_covariance);
    EXPECT_NEAR(*r.solution->galileo_isb_m,gal_isb_m,1e-3);
    EXPECT_GT(*r.solution->galileo_isb_sigma_m,0.0);
    ASSERT_TRUE(r.solution->galileo_clock_reference_signal);
    EXPECT_EQ(*r.solution->galileo_clock_reference_signal,SignalId::GalileoE1C);
    EXPECT_EQ(r.solution->frame,"WGS84");
    EXPECT_EQ(r.solution->clock_datum,"gps-galileo-broadcast-if-reference");
    EXPECT_EQ(r.solution->full_covariance->rows(),5);
    EXPECT_EQ(r.solution->full_covariance->cols(),5);
    EXPECT_TRUE(r.solution->covariance.isApprox(r.solution->full_covariance->topLeftCorner<4,4>(),1e-12));
    EXPECT_NEAR(*r.solution->galileo_isb_sigma_m,std::sqrt((*r.solution->full_covariance)(4,4)),1e-12);
    EXPECT_EQ(r.solution->degrees_of_freedom,3);
    EXPECT_EQ(r.solution->epoch_time,t_rcv);
    EXPECT_EQ(r.solution->reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_LE(std::abs(r.solution->reception_time.difference_ns(t_phys)),10);

    /* Four total satellites split 2 GPS + 2 Galileo is underdetermined for 5 states. */
    std::vector<EpochLinkRequest> four{requests[0],requests[1],requests[4],requests[5]};
    EpochProductSelector small_sel(Oracle(gps_records,{},gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto under=fusion::solve_pseudorange_position_epoch(
        small_sel,t_phys,t_phys,seed,0.0,four,evaluate,sigma);
    EXPECT_EQ(under.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(under.solution);
}

/**
 * @brief Galileo-only epochs solve as a four-state position and Galileo clock problem without an ISB state.
 */
TEST(Spp, GalileoOnlyFourState) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double gal_clock_m=5432.1;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<6;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.1+0.9*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.3+1.0*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(200+i)};
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gal_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gal_records.push_back(e);requests.push_back(r);
    }
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(150,-100,80);
    EpochProductSelector sel(Oracle({},{},gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto r=fusion::solve_pseudorange_position_epoch(sel,t,t,seed,0.0,requests,
        [](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
            return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
        },
        [](const EpochProductLink&){return 2.0;});
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,gal_clock_m,1e-3);
    EXPECT_FALSE(r.solution->galileo_isb_m);
    EXPECT_EQ(r.solution->clock_reference_signal,SignalId::GalileoE1C);
    ASSERT_TRUE(r.solution->galileo_clock_reference_signal);
    EXPECT_EQ(*r.solution->galileo_clock_reference_signal,SignalId::GalileoE1C);
    EXPECT_EQ(r.solution->frame,"GTRF");
    EXPECT_EQ(r.solution->clock_datum,"galileo-broadcast-if-reference");
    EXPECT_EQ(r.solution->degrees_of_freedom,2);
}

/**
 * @brief Calibrated multi-frequency Galileo SPP (E1C + E5aQ + E5bI) and GPS-to-Galileo datum transition.
 */
TEST(Spp, GalileoMultiFrequencyAndConstellationDatumTransition) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double gal_clock_m=3210.5;
    constexpr double ifb_e5a_m=1.85;
    constexpr double ifb_e5b_m=-0.95;

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> gps_requests;
    std::vector<EpochLinkRequest> gal_requests;
    for(int i=0;i<5;++i) {
        auto g_eph=broadcast_record();
        g_eph.satellite.number=static_cast<decltype(g_eph.satellite.number)>(i+1);
        g_eph.m0_rad+=0.85*i;g_eph.omega0_rad+=0.9*i;g_eph.source_line=i+1;
        const auto gg=solve_gps_geometry(g_eph,t,truth);
        ASSERT_TRUE(gg.geometry);
        auto gr=code(SignalId::GpsL1Ca);gr.observation.satellite=g_eph.satellite;
        const auto gp=predict_gps_observation(*gg.geometry,gr.observation,{gal_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(gp.pseudorange.value);
        gr.observation.pseudorange_m.value=gp.pseudorange.value->predicted;
        gps_records.push_back(g_eph);gps_requests.push_back(gr);
    }
    for(int i=0;i<5;++i) {
        const auto t0=at(0);
        const SatelliteId sat{Constellation::Galileo,static_cast<std::uint16_t>(i+1)};
        const GalileoEphemeris inav{sat,t0,t0,t0.week_tow().week,
            static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.15+0.92*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.3+1.05*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.2e-9,-4.4e-9,0.0,t0,"gal",static_cast<std::uint64_t>(300+i)};
        auto fnav=inav;
        fnav.data_sources=258;
        fnav.bgd_e5b_e1_s.reset();
        fnav.source_line=static_cast<std::uint64_t>(400+i);
        gal_records.push_back(inav);
        gal_records.push_back(fnav);

        const auto g_inav=solve_gps_geometry(inav,t.add_ns(1000000000LL),truth);
        const auto g_fnav=solve_gps_geometry(fnav,t.add_ns(1000000000LL),truth);
        ASSERT_TRUE(g_inav.geometry && g_fnav.geometry);
        for(const auto& item:std::array<std::pair<SignalId,double>,3>{{
                {SignalId::GalileoE1C,0.0},
                {SignalId::GalileoE5aQ,ifb_e5a_m},
                {SignalId::GalileoE5bI,ifb_e5b_m}}}) {
            auto req=code(item.first);
            req.observation.satellite=sat;
            const auto& geom=(item.first==SignalId::GalileoE5aQ)?*g_fnav.geometry:*g_inav.geometry;
            const auto pred=predict_gps_observation(geom,req.observation,{gal_clock_m},corrections(),
                SignalHealth::Healthy,std::nullopt,std::nullopt);
            ASSERT_TRUE(pred.pseudorange.value);
            req.observation.pseudorange_m.value=pred.pseudorange.value->predicted+item.second;
            gal_requests.push_back(req);
        }
    }

    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(120,-90,70);
    EpochProductSelector sel(Oracle(gps_records,{},gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    /* Epoch 1: GPS-only. */
    const auto e1=fusion::solve_pseudorange_position_epoch(sel,t,t,seed,0.0,gps_requests,path,sigma);
    ASSERT_EQ(e1.status,fusion::SppStatus::Success);
    ASSERT_TRUE(e1.solution && e1.selection && e1.selection->context);
    EXPECT_EQ(e1.solution->clock_datum,"gps-broadcast-if-reference");
    EXPECT_EQ(e1.solution->frame,"WGS84");
    EXPECT_FALSE(e1.solution->galileo_clock_reference_signal);

    /* Epoch 2: Galileo-only with three calibrated bands (E1C, E5aQ, E5bI) -> triggers DatumChanged. */
    fusion::SppPolicy gal_policy;
    gal_policy.allow_independent_multicode=true;
    gal_policy.receiver_id="gal-rx";
    gal_policy.receiver_bias_calibration.emplace(SignalId::GalileoE5aQ,
        fusion::SppReceiverBiasCalibration{"cal-e5a",at(0),at(360),ifb_e5a_m,0.0});
    gal_policy.receiver_bias_calibration.emplace(SignalId::GalileoE5bI,
        fusion::SppReceiverBiasCalibration{"cal-e5b",at(0),at(360),ifb_e5b_m,0.0});
    const auto t2=t.add_ns(1000000000LL);
    const auto e2=fusion::solve_pseudorange_position_epoch(
        sel,t2,t2,seed,0.0,gal_requests,path,sigma,gal_policy);
    ASSERT_EQ(e2.status,fusion::SppStatus::Success);
    ASSERT_TRUE(e2.solution && e2.selection && e2.selection->context);
    EXPECT_EQ(e2.selection->context->transition().kind,ProductTransition::DatumChanged);
    EXPECT_TRUE(e2.selection->context->transition().requires_state_reinitialization);
    EXPECT_EQ(e2.solution->clock_datum,"galileo-broadcast-if-reference");
    EXPECT_EQ(e2.solution->frame,"GTRF");
    EXPECT_EQ(e2.solution->rows.size(),15u);
    EXPECT_EQ(e2.solution->distinct_satellites,5u);
    EXPECT_LT((e2.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(e2.solution->clock_bias_m,gal_clock_m,1e-3);
}

/**
 * @brief Six-state GPS+Galileo+BeiDou SPP recovers position, GPS clock, both ISBs and physical GPST under ReceiverLocalTag.
 */
TEST(Spp, TripleConstellationGpsGalileoBeidouSixState) {
    const auto truth=receiver();
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double gps_clock_m=bias_s*kSpeedOfLightMps;
    constexpr double gal_isb_m=18.75;
    constexpr double bds_isb_m=-12.40;
    const auto t_rcv=t_phys.add_ns(21000000);

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> requests;

    for(int i=0;i<3;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;e.omega0_rad+=0.9*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gps_records.push_back(e);requests.push_back(r);
    }
    for(int i=0;i<3;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.2+0.95*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.4+1.1*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(100+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m+gal_isb_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gal_records.push_back(e);requests.push_back(r);
    }
    /* Mix one GEO (C01) and three MEO (C19-C21) BeiDou satellites. */
    const std::array<std::uint16_t,4> bds_prns{1,19,20,21};
    for(std::size_t i=0;i<bds_prns.size();++i) {
        const auto t0_bdt=at(0);
        const auto t0_gpst=t0_bdt.add_ns(kBdtToGpstOffsetNs);
        const bool geo=(bds_prns[i]<=5);
        const BeidouEphemeris e{
            {Constellation::Beidou,bds_prns[i]},t0_gpst,t0_gpst,
            t0_bdt.week_tow().week-kBdtWeekOffset,
            static_cast<double>(t0_bdt.week_tow().tow_ns)/1e9,
            1.2e-4,1.5e-12,0.0,1,0.0,0.0,0.3+0.8*static_cast<double>(i),0.0,1.0e-3,0.0,
            geo?6493.5:5282.6,0.0,0.6+1.0*static_cast<double>(i),0.0,
            geo?0.085:0.96,0.0,0.5,0.0,0.0,
            2.0,0,3.5e-9,-2.0e-9,1,0.0,t0_gpst,"bds",static_cast<std::uint64_t>(200+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::BeidouB1I);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m+bds_isb_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        bds_records.push_back(e);requests.push_back(r);
    }

    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(200,-150,120);
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    EpochProductSelector sel(Oracle(gps_records,{},gal_records,bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy policy;
    policy.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto r=fusion::solve_pseudorange_position_epoch(
        sel,t_rcv,t_rcv,seed,0.0,requests,evaluate,sigma,policy);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,gps_clock_m,1e-3);
    ASSERT_TRUE(r.solution->galileo_isb_m && r.solution->galileo_isb_sigma_m &&
                r.solution->beidou_isb_m && r.solution->beidou_isb_sigma_m &&
                r.solution->full_covariance);
    EXPECT_NEAR(*r.solution->galileo_isb_m,gal_isb_m,1e-3);
    EXPECT_NEAR(*r.solution->beidou_isb_m,bds_isb_m,1e-3);
    EXPECT_EQ(r.solution->full_covariance->rows(),6);
    EXPECT_EQ(r.solution->full_covariance->cols(),6);
    EXPECT_TRUE(r.solution->covariance.isApprox(r.solution->full_covariance->topLeftCorner<4,4>(),1e-12));
    EXPECT_NEAR(*r.solution->galileo_isb_sigma_m,std::sqrt((*r.solution->full_covariance)(4,4)),1e-12);
    EXPECT_NEAR(*r.solution->beidou_isb_sigma_m,std::sqrt((*r.solution->full_covariance)(5,5)),1e-12);
    ASSERT_TRUE(r.solution->galileo_clock_reference_signal && r.solution->beidou_clock_reference_signal);
    EXPECT_EQ(*r.solution->galileo_clock_reference_signal,SignalId::GalileoE1C);
    EXPECT_EQ(*r.solution->beidou_clock_reference_signal,SignalId::BeidouB1I);
    EXPECT_EQ(r.solution->frame,"WGS84");
    EXPECT_EQ(r.solution->clock_datum,"gps-galileo-beidou-broadcast-reference");
    EXPECT_EQ(r.solution->degrees_of_freedom,4);
    EXPECT_LE(std::abs(r.solution->reception_time.difference_ns(t_phys)),10);

    /* Five total satellites split 2 GPS + 2 Galileo + 1 BeiDou is underdetermined for 6 states. */
    std::vector<EpochLinkRequest> five{requests[0],requests[1],requests[3],requests[4],requests[6]};
    EpochProductSelector small_sel(Oracle(gps_records,{},gal_records,bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto under=fusion::solve_pseudorange_position_epoch(
        small_sel,t_phys,t_phys,seed,0.0,five,evaluate,sigma);
    EXPECT_EQ(under.status,fusion::SppStatus::InsufficientCode);
    EXPECT_FALSE(under.solution);
}

/**
 * @brief BeiDou-only four-state SPP with calibrated dual-band B1I + B3I reports CGCS2000 and B3I reference datum.
 */
TEST(Spp, BeidouOnlyFourStateAndCalibratedB3I) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double bds_clock_m=4123.4;
    constexpr double ifb_b3i_m=-1.35;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<5;++i) {
        const auto t0_bdt=at(0);
        const auto t0_gpst=t0_bdt.add_ns(kBdtToGpstOffsetNs);
        const SatelliteId sat{Constellation::Beidou,static_cast<std::uint16_t>(19+i)};
        const BeidouEphemeris e{
            sat,t0_gpst,t0_gpst,t0_bdt.week_tow().week-kBdtWeekOffset,
            static_cast<double>(t0_bdt.week_tow().tow_ns)/1e9,
            1.1e-4,1.0e-12,0.0,1,0.0,0.0,0.2+0.9*i,0.0,1.0e-3,0.0,5282.6,
            0.0,0.4+1.0*i,0.0,0.96,0.0,0.6,0.0,0.0,
            2.0,0,4.2e-9,-1.5e-9,1,0.0,t0_gpst,"bds",static_cast<std::uint64_t>(500+i)};
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        bds_records.push_back(e);
        for(const auto& item:std::array<std::pair<SignalId,double>,2>{{
                {SignalId::BeidouB1I,0.0},{SignalId::BeidouB3I,ifb_b3i_m}}}) {
            auto r=code(item.first);r.observation.satellite=sat;
            const auto p=predict_gps_observation(*g.geometry,r.observation,{bds_clock_m},corrections(),
                SignalHealth::Healthy,std::nullopt,std::nullopt);
            ASSERT_TRUE(p.pseudorange.value);
            r.observation.pseudorange_m.value=p.pseudorange.value->predicted+item.second;
            requests.push_back(r);
        }
    }
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(130,-90,60);
    EpochProductSelector sel(Oracle({},{},{},bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy policy;
    policy.allow_independent_multicode=true;
    policy.receiver_id="bds-rx";
    policy.receiver_bias_calibration.emplace(SignalId::BeidouB3I,
        fusion::SppReceiverBiasCalibration{"cal-b3i",at(0),at(360),ifb_b3i_m,0.0});
    const auto r=fusion::solve_pseudorange_position_epoch(sel,t,t,seed,0.0,requests,
        [](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
            return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
        },
        [](const EpochProductLink&){return 2.0;},policy);
    ASSERT_EQ(r.status,fusion::SppStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_LT((r.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(r.solution->clock_bias_m,bds_clock_m,1e-3);
    EXPECT_FALSE(r.solution->galileo_isb_m);
    EXPECT_FALSE(r.solution->beidou_isb_m);
    EXPECT_EQ(r.solution->clock_reference_signal,SignalId::BeidouB1I);
    ASSERT_TRUE(r.solution->beidou_clock_reference_signal);
    EXPECT_EQ(*r.solution->beidou_clock_reference_signal,SignalId::BeidouB1I);
    EXPECT_EQ(r.solution->frame,"CGCS2000");
    EXPECT_EQ(r.solution->clock_datum,"beidou-broadcast-b3i-reference");
    EXPECT_EQ(r.solution->rows.size(),10u);
    EXPECT_EQ(r.solution->distinct_satellites,5u);
    EXPECT_EQ(r.solution->degrees_of_freedom,6);
}

/**
 * @brief Dual-constellation GPS+BeiDou (G+C) and Galileo+BeiDou (E+C) solve as five-state SPP with correct datums and frames.
 */
TEST(Spp, DualConstellationWithBeidouFiveState) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double gps_clock_m=1500.0;
    constexpr double gal_clock_m=1518.5;
    constexpr double bds_clock_m=1491.2;

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> gps_reqs,gal_reqs,bds_reqs;

    for(int i=0;i<4;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;e.omega0_rad+=0.9*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gps_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gps_records.push_back(e);gps_reqs.push_back(r);
    }
    for(int i=0;i<4;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.2+0.95*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.4+1.1*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(600+i)};
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{gal_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        gal_records.push_back(e);gal_reqs.push_back(r);
    }
    for(int i=0;i<4;++i) {
        const auto t0_bdt=at(0);
        const auto t0_gpst=t0_bdt.add_ns(kBdtToGpstOffsetNs);
        const BeidouEphemeris e{{Constellation::Beidou,static_cast<std::uint16_t>(19+i)},
            t0_gpst,t0_gpst,t0_bdt.week_tow().week-kBdtWeekOffset,
            static_cast<double>(t0_bdt.week_tow().tow_ns)/1e9,
            1.1e-4,1.0e-12,0.0,1,0.0,0.0,0.3+0.88*i,0.0,1.0e-3,0.0,5282.6,
            0.0,0.5+0.98*i,0.0,0.96,0.0,0.6,0.0,0.0,
            2.0,0,4.2e-9,-1.5e-9,1,0.0,t0_gpst,"bds",static_cast<std::uint64_t>(700+i)};
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::BeidouB1I);r.observation.satellite=e.satellite;
        const auto p=predict_gps_observation(*g.geometry,r.observation,{bds_clock_m},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p.pseudorange.value);
        r.observation.pseudorange_m.value=p.pseudorange.value->predicted;
        bds_records.push_back(e);bds_reqs.push_back(r);
    }

    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(110,-80,60);
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 2.0;};

    /* G + C: 5 states [r, b_GPS, b_BDS - b_GPS], WGS84, gps-beidou-broadcast-reference. */
    std::vector<EpochLinkRequest> gc_reqs=gps_reqs;
    gc_reqs.insert(gc_reqs.end(),bds_reqs.begin(),bds_reqs.end());
    EpochProductSelector gc_sel(Oracle(gps_records,{},{},bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto gc=fusion::solve_pseudorange_position_epoch(gc_sel,t,t,seed,0.0,gc_reqs,path,sigma);
    ASSERT_EQ(gc.status,fusion::SppStatus::Success);
    ASSERT_TRUE(gc.solution && gc.solution->beidou_isb_m && gc.solution->full_covariance);
    EXPECT_LT((gc.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(gc.solution->clock_bias_m,gps_clock_m,1e-3);
    EXPECT_FALSE(gc.solution->galileo_isb_m);
    EXPECT_NEAR(*gc.solution->beidou_isb_m,bds_clock_m-gps_clock_m,1e-3);
    EXPECT_EQ(gc.solution->clock_reference_signal,SignalId::GpsL1Ca);
    EXPECT_FALSE(gc.solution->galileo_clock_reference_signal);
    ASSERT_TRUE(gc.solution->beidou_clock_reference_signal);
    EXPECT_EQ(*gc.solution->beidou_clock_reference_signal,SignalId::BeidouB1I);
    EXPECT_EQ(gc.solution->frame,"WGS84");
    EXPECT_EQ(gc.solution->clock_datum,"gps-beidou-broadcast-reference");
    EXPECT_EQ(gc.solution->full_covariance->rows(),5);
    EXPECT_EQ(gc.solution->degrees_of_freedom,3);

    /* E + C: 5 states [r, b_GAL, b_BDS - b_GAL], GTRF, galileo-beidou-broadcast-reference. */
    std::vector<EpochLinkRequest> ec_reqs=gal_reqs;
    ec_reqs.insert(ec_reqs.end(),bds_reqs.begin(),bds_reqs.end());
    EpochProductSelector ec_sel(Oracle({},{},gal_records,bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    const auto ec=fusion::solve_pseudorange_position_epoch(ec_sel,t,t,seed,0.0,ec_reqs,path,sigma);
    ASSERT_EQ(ec.status,fusion::SppStatus::Success);
    ASSERT_TRUE(ec.solution && ec.solution->beidou_isb_m && ec.solution->full_covariance);
    EXPECT_LT((ec.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(ec.solution->clock_bias_m,gal_clock_m,1e-3);
    EXPECT_FALSE(ec.solution->galileo_isb_m);
    EXPECT_NEAR(*ec.solution->beidou_isb_m,bds_clock_m-gal_clock_m,1e-3);
    EXPECT_EQ(ec.solution->clock_reference_signal,SignalId::GalileoE1C);
    ASSERT_TRUE(ec.solution->galileo_clock_reference_signal && ec.solution->beidou_clock_reference_signal);
    EXPECT_EQ(*ec.solution->galileo_clock_reference_signal,SignalId::GalileoE1C);
    EXPECT_EQ(*ec.solution->beidou_clock_reference_signal,SignalId::BeidouB1I);
    EXPECT_EQ(ec.solution->frame,"GTRF");
    EXPECT_EQ(ec.solution->clock_datum,"galileo-beidou-broadcast-reference");
    EXPECT_EQ(ec.solution->full_covariance->rows(),5);
    EXPECT_TRUE(ec.solution->covariance.isApprox(ec.solution->full_covariance->topLeftCorner<4,4>(),1e-12));
    EXPECT_EQ(ec.solution->degrees_of_freedom,3);
}

/** @brief Huber-IRLS downweights a biased code row and recovers the true position. */
TEST(Spp, RobustHuberDownweightsCodeOutlier) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=12345.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<8;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        if(i==0) *r.observation.pseudorange_m.value+=40.0;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(80,-40,30);
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    EpochProductSelector l2_selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    const auto l2=fusion::solve_pseudorange_position_epoch(
        l2_selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;});
    ASSERT_EQ(l2.status,fusion::SppStatus::Success);
    ASSERT_TRUE(l2.solution);
    fusion::SppPolicy robust_policy;
    robust_policy.robust.method=fusion::RobustWeighting::Huber;
    robust_policy.robust.huber_threshold=2.0;
    robust_policy.robust.max_iterations=12;
    EpochProductSelector huber_selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    const auto huber=fusion::solve_pseudorange_position_epoch(
        huber_selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;},
        robust_policy);
    ASSERT_EQ(huber.status,fusion::SppStatus::Success);
    ASSERT_TRUE(huber.solution);
    EXPECT_LT((huber.solution->position_ecef_m-truth.position_ecef_m).norm(),
              0.25*(l2.solution->position_ecef_m-truth.position_ecef_m).norm());
    EXPECT_GT(huber.solution->downweighted_count,0u);
    EXPECT_TRUE(huber.solution->irls_converged);
}

/** @brief RAIM/FDE removes a blundered satellite and restores a consistent fix. */
TEST(Spp, RaimFdeExcludesGrossOutlier) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=8000.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<8;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        if(i==2) *r.observation.pseudorange_m.value+=80.0;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;
    policy.enable_raim=true;
    policy.raim_false_alarm=1e-3;
    policy.max_fde_exclusions=2;
    policy.max_residual_rms_m=15.0;
    const auto result=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;},policy);
    ASSERT_EQ(result.status,fusion::SppStatus::Success);
    ASSERT_TRUE(result.solution);
    EXPECT_LT((result.solution->position_ecef_m-truth.position_ecef_m).norm(),1.0);
    EXPECT_GE(result.solution->fde_excluded_satellites,1u);
    EXPECT_LT(result.solution->residual_rms_m,5.0);
}

/** @brief PDOP gate rejects an ill-conditioned geometry without inventing a fix. */
TEST(Spp, PdopGateRejectsPoorGeometry) {
    const auto truth=receiver();
    const auto t=at(150);
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<5;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.02*i;
        e.omega0_rad+=0.02*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {1000.0},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;
    policy.max_pdop=1.5;
    const auto result=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;},policy);
    EXPECT_EQ(result.status,fusion::SppStatus::PoorGeometry);
    EXPECT_FALSE(result.solution);
}

/** @brief Distinct-satellite PDOP stays defined when an estimated IFB makes the state wider than the satellite count. */
TEST(Spp, PdopIgnoresInterFrequencyBiasColumns) {
    const auto truth=receiver().position_ecef_m;
    constexpr double rx_clock=2500.0;
    constexpr double sv_clock=2e-4;
    constexpr double ifb_q=1.60;
    const std::array<Eigen::Vector3d,4> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,-1,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{}, "FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::vector<EpochLinkRequest> requests;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth+directions[i].normalized()*22000000.0;
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),sv_clock,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",0,{},3*i+3),
                         osb("C5Q",0,{},3*i+4)}) {
            record.satellite=sat;
            record.svn="G"+std::to_string(100+i);
            bia.records.push_back(record);
        }
        r.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+5.0+2.4+0.3;
        requests.push_back(r);
        auto l5=r;l5.observation.signal=SignalId::GpsL5Q;
        const double gamma=std::pow(1575420000.0/1176450000.0,2);
        l5.observation.pseudorange_m.value=static_range(pos,truth)+rx_clock-
            kSpeedOfLightMps*sv_clock+gamma*5.0+2.4+0.3+ifb_q;
        requests.push_back(l5);
    }
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();
    model.periodic_relativity=PeriodicRelativity::Included;
    const auto zero_offset=[](SatelliteId sat,SignalId sig,GnssTime t)->std::optional<SatelliteAntennaOffset>{
        return SatelliteAntennaOffset{sat,sig,t,"IGS20","antenna",Eigen::Vector3d::Zero(),Eigen::Vector3d::Zero()};
    };
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,zero_offset};
    auto s=selector(ProductMode::Precise,b);
    auto seed=antenna_states();seed.broadcast.reset();
    seed.precise->position_ecef_m+=Eigen::Vector3d(80,-50,40);
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto t=at(150);
    const auto result=fusion::solve_pseudorange_position_epoch(
        s,t,t,seed,0,requests,path,[](const EpochProductLink&){return 1.0;});
    ASSERT_EQ(result.status,fusion::SppStatus::Success);
    ASSERT_TRUE(result.solution);
    EXPECT_EQ(result.solution->distinct_satellites,4u);
    EXPECT_EQ(result.solution->rows.size(),8u);
    EXPECT_LT((result.solution->position_ecef_m-truth).norm(),1e-3);
    EXPECT_NEAR(result.solution->clock_bias_m,rx_clock,1e-3);
    ASSERT_TRUE(result.solution->estimated_signal_bias_m.count(SignalId::GpsL5Q));
    EXPECT_NEAR(result.solution->estimated_signal_bias_m.at(SignalId::GpsL5Q),ifb_q,1e-3);
    EXPECT_TRUE(std::isfinite(result.solution->pdop));
    EXPECT_GT(result.solution->pdop,0.0);
}

/** @brief Subset consensus removes a blundered satellite and keeps the true fix. */
TEST(Spp, SubsetConsensusRecoversGrossOutlier) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=8000.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<8;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.85*i;
        e.omega0_rad+=0.9*i;
        e.source_line=i+1;
        const auto geometry=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        if(i==2) *r.observation.pseudorange_m.value+=80.0;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;
    policy.enable_subset_consensus=true;
    policy.enable_raim=true;
    policy.raim_false_alarm=1e-3;
    policy.max_residual_rms_m=8.0;
    policy.min_degrees_of_freedom=3;
    policy.subset_min_satellites=7;
    const auto result=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;},policy);
    ASSERT_EQ(result.status,fusion::SppStatus::Success);
    ASSERT_TRUE(result.solution);
    EXPECT_LT((result.solution->position_ecef_m-truth.position_ecef_m).norm(),1.0);
    EXPECT_GE(result.solution->consensus_inlier_satellites,7u);
    EXPECT_LT(result.solution->residual_rms_m,5.0);
}

/** @brief Two internally consistent satellite clusters that disagree are rejected. */
TEST(Spp, SubsetConsensusRejectsSeparatedClusters) {
    const auto truth=receiver();
    auto shifted=truth;
    shifted.position_ecef_m+=Eigen::Vector3d(40.0,-25.0,15.0);
    const auto t=at(150);
    constexpr double clock=5000.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<12;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.7*i;
        e.omega0_rad+=0.8*i;
        e.source_line=i+1;
        const auto& rx=i<6?truth:shifted;
        const auto geometry=solve_gps_geometry(e,t,rx);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;
    policy.enable_subset_consensus=true;
    policy.max_residual_rms_m=5.0;
    policy.min_degrees_of_freedom=2;
    policy.subset_min_satellites=6;
    policy.subset_separation_m=10.0;
    policy.subset_candidate_satellites=6;
    policy.subset_max_exclusions=3;
    const auto result=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 2.0;},policy);
    EXPECT_EQ(result.status,fusion::SppStatus::IntegrityFailure);
    EXPECT_FALSE(result.solution);
}

/** @brief A high-RMS rival cluster still vetoes a separated accepted subset. */
TEST(Spp, SubsetConsensusRejectsHighRmsCompetitor) {
    const auto truth=receiver();
    auto shifted=truth;
    shifted.position_ecef_m+=Eigen::Vector3d(40.0,-25.0,15.0);
    const auto t=at(150);
    constexpr double clock=5000.0;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<14;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.7*i;
        e.omega0_rad+=0.8*i;
        e.source_line=i+1;
        const auto& rx=i<7?truth:shifted;
        const auto geometry=solve_gps_geometry(e,t,rx);
        ASSERT_TRUE(geometry.geometry);
        auto r=code();r.observation.satellite=e.satellite;
        const auto predicted=predict_gps_observation(*geometry.geometry,r.observation,
            {clock},corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(predicted.pseudorange.value);
        r.observation.pseudorange_m.value=predicted.pseudorange.value->predicted;
        if(i>=7) *r.observation.pseudorange_m.value+=(i%2==0?12.0:-12.0);
        records.push_back(e);requests.push_back(r);
    }
    EpochProductPolicy product_policy;product_policy.requested_mode=ProductMode::Broadcast;
    EpochProductSelector selector(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        product_policy,std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    const auto evaluate=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    fusion::SppPolicy policy;
    policy.enable_subset_consensus=true;
    policy.enable_raim=true;
    policy.raim_false_alarm=1e-3;
    policy.max_residual_rms_m=8.0;
    policy.min_degrees_of_freedom=2;
    policy.subset_min_satellites=6;
    policy.subset_separation_m=10.0;
    const auto result=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0,requests,evaluate,[](const EpochProductLink&){return 6.0;},policy);
    EXPECT_EQ(result.status,fusion::SppStatus::IntegrityFailure);
    EXPECT_FALSE(result.solution);
}

/** @brief Uncalibrated Galileo E5a stays excluded unless receiver IFB estimation is enabled. */
TEST(Spp, EstimatesUncalibratedGalileoE5aBias) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double clock=4100.0;
    constexpr double ifb_e5a_m=2.40;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<6;++i) {
        const auto t0=at(0);
        const GalileoEphemeris inav{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.15+0.92*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.3+1.05*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.2e-9,-4.4e-9,0.0,t0,"gal",static_cast<std::uint64_t>(300+i)};
        auto fnav=inav;
        fnav.data_sources=258;
        fnav.bgd_e5b_e1_s.reset();
        fnav.source_line=static_cast<std::uint64_t>(400+i);
        gal_records.push_back(inav);
        gal_records.push_back(fnav);
        const auto g_inav=solve_gps_geometry(inav,t,truth);
        const auto g_fnav=solve_gps_geometry(fnav,t,truth);
        ASSERT_TRUE(g_inav.geometry && g_fnav.geometry);
        auto e1=code(SignalId::GalileoE1C);e1.observation.satellite=inav.satellite;
        const auto p1=predict_gps_observation(*g_inav.geometry,e1.observation,{clock},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p1.pseudorange.value);
        e1.observation.pseudorange_m.value=p1.pseudorange.value->predicted;
        auto e5=code(SignalId::GalileoE5aQ);e5.observation.satellite=inav.satellite;
        const auto p5=predict_gps_observation(*g_fnav.geometry,e5.observation,{clock},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(p5.pseudorange.value);
        e5.observation.pseudorange_m.value=p5.pseudorange.value->predicted+ifb_e5a_m;
        requests.push_back(e1);requests.push_back(e5);
    }
    EpochProductSelector selector(Oracle({}, {}, gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    auto seed=antenna_states();seed.precise.reset();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(80,-60,40);
    const auto path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto sigma=[](const EpochProductLink&){return 1.0;};
    fusion::SppPolicy excluded;
    excluded.allow_independent_multicode=true;
    excluded.estimate_uncalibrated_signal_bias=false;
    const auto without=fusion::solve_pseudorange_position_epoch(
        selector,t,t,seed,0.0,requests,path,sigma,excluded);
    ASSERT_EQ(without.status,fusion::SppStatus::Success);
    ASSERT_TRUE(without.solution);
    EXPECT_EQ(without.solution->rows.size(),6u);
    EXPECT_TRUE(without.solution->estimated_signal_bias_m.empty());

    EpochProductSelector estimate_selector(Oracle({}, {}, gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{},std::nullopt);
    fusion::SppPolicy estimated=excluded;
    estimated.estimate_uncalibrated_signal_bias=true;
    const auto with=fusion::solve_pseudorange_position_epoch(
        estimate_selector,t,t,seed,0.0,requests,path,sigma,estimated);
    ASSERT_EQ(with.status,fusion::SppStatus::Success);
    ASSERT_TRUE(with.solution);
    EXPECT_EQ(with.solution->rows.size(),12u);
    EXPECT_LT((with.solution->position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    ASSERT_TRUE(with.solution->estimated_signal_bias_m.count(SignalId::GalileoE5aQ));
    EXPECT_NEAR(with.solution->estimated_signal_bias_m.at(SignalId::GalileoE5aQ),ifb_e5a_m,1e-3);
    EXPECT_GT(with.solution->estimated_signal_bias_sigma_m.at(SignalId::GalileoE5aQ),0.0);
}

/** @brief Consensus policy rejects a non-positive separation threshold. */
TEST(Spp, SubsetConsensusRejectsInvalidPolicy) {
    fusion::SppPolicy policy;
    policy.enable_subset_consensus=true;
    policy.subset_separation_m=0.0;
    EXPECT_FALSE(fusion::valid_spp_policy(policy));
}

}
}

