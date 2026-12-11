#include "gnss_test_fixture.hpp"
#include "navref/fusion/doppler.hpp"

namespace navref::gnss {
namespace {
using namespace test_fixture;

/** @brief Verify nonzero velocity/drift, raw Hz conversion, partial coverage,
 * duplicate fallback and fixed-position affine model at a nonzero seed. */
TEST(Doppler, BroadcastVelocityAndClockDrift) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double drift=13.75;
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
        const auto signal=i%3==0?SignalId::GpsL1Ca:(i%3==1?SignalId::GpsL5I:SignalId::GpsL5Q);
        auto r=code(signal);r.required={false,false,true};
        r.observation.satellite=e.satellite;
        r.observation.tracking.half_cycle_resolved=false;
        r.observation.tracking.cycle_slip=true;
        const auto terms=corrections();
        const auto& g=*geometry.geometry;
        const double frequency=signal==SignalId::GpsL1Ca?1575420000.0:1176450000.0;
        const double gamma=std::pow(1575420000.0/frequency,2);
        const double rate=g.range_rate_mps+drift-kSpeedOfLightMps*g.satellite.clock_drift_sps*
            g.transmission_time_rate+*terms.troposphere_rate_mps-gamma* *terms.ionosphere_l1_rate_mps+
            terms.other_phase_rate_mps;
        r.observation.doppler_hz.value=-rate/(kSpeedOfLightMps/frequency);
        r.observation.doppler_hz.standard_deviation=0.25+0.1*i;
        if(i==1) {
            auto bad=r;bad.observation.signal=SignalId::GpsL1Ca;
            bad.observation.doppler_hz.standard_deviation.reset();
            requests.push_back(bad);
        }
        records.push_back(e);requests.push_back(r);
        if(i==0) {auto duplicate=r;duplicate.observation.signal=SignalId::GpsL5Q;
            requests.push_back(duplicate);}
    }
    auto missing=requests.back();missing.observation.satellite.number=30;requests.push_back(missing);
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{},std::nullopt);
    auto seed=antenna_states();seed.broadcast->velocity_ecef_mps=Eigen::Vector3d(-20,10,0);
    auto path=[](const EpochProductLink& link)->std::optional<PathCorrections> {
        if(link.request.observation.satellite.number==8) return std::nullopt;
        return corrections();
    };
    const auto result=fusion::solve_doppler_epoch(s,t,t,seed,requests,path,fusion::raw_doppler_sigma);
    ASSERT_EQ(result.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(result.solution && result.selection && result.selection->context);
    const auto& v=*result.solution;
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-7);
    EXPECT_NEAR(v.clock_drift_mps,drift,1e-7);
    EXPECT_EQ(v.rows.size(),7u);
    EXPECT_EQ(v.degrees_of_freedom,3);
    EXPECT_LT(v.weighted_residual_sum_squares,1e-10);
    EXPECT_TRUE(v.covariance.allFinite());
    EXPECT_GT(v.covariance.diagonal().minCoeff(),0.0);
    EXPECT_EQ(v.mode,ProductMode::Broadcast);
    for(const auto sig:{SignalId::GpsL1Ca,SignalId::GpsL5I,SignalId::GpsL5Q})
        EXPECT_TRUE(std::any_of(v.rows.begin(),v.rows.end(),[&](const auto& row){return row.signal==sig;}));
    EXPECT_TRUE(std::any_of(result.exclusions.begin(),result.exclusions.end(),[](const auto& e){
        return e.satellite.number==2 && e.signal==SignalId::GpsL1Ca &&
            e.reason==fusion::DopplerExclusionReason::InvalidWeight;}));
    EXPECT_TRUE(std::any_of(v.rows.begin(),v.rows.end(),[](const auto& row){
        return row.satellite.number==2 && row.signal==SignalId::GpsL5I;}));
    const auto again=fusion::solve_doppler_plan(*result.selection->context,path,fusion::raw_doppler_sigma);
    ASSERT_TRUE(again.solution);
    EXPECT_LT((again.solution->velocity_ecef_mps-v.velocity_ecef_mps).norm(),1e-12);
    auto second_seed=seed;second_seed.broadcast->velocity_ecef_mps=Eigen::Vector3d(200,-120,40);
    std::reverse(requests.begin(),requests.end());
    // Keep duplicate preference invariant: remove the lower-priority valid duplicate.
    requests.erase(std::remove_if(requests.begin(),requests.end(),[](const auto& r){
        return r.observation.satellite.number==1 && r.observation.signal==SignalId::GpsL5Q;}),requests.end());
    EpochProductSelector other(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    const auto perm=fusion::solve_doppler_epoch(other,t,t,second_seed,requests,path,fusion::raw_doppler_sigma);
    ASSERT_TRUE(perm.solution);
    EXPECT_LT((perm.solution->velocity_ecef_mps-v.velocity_ecef_mps).norm(),1e-7);
    EXPECT_TRUE(perm.solution->covariance.isApprox(v.covariance,1e-10));
}

/** @brief A single precise link cannot determine the four velocity states. */
TEST(Doppler, InsufficientAndExplicitPathRate) {
    auto s=selector(ProductMode::Precise,bundle());
    auto r=code();r.required={false,false,true};
    r.observation.doppler_hz.standard_deviation=0.5;
    const auto result=fusion::solve_doppler_epoch(s,at(150),at(150),antenna_states(),{r},
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());},
        fusion::raw_doppler_sigma);
    ASSERT_TRUE(result.selection && result.selection->context);
    EXPECT_EQ(result.status,fusion::DopplerStatus::InsufficientDoppler);
    const auto missing=fusion::solve_doppler_plan(*result.selection->context,
        [](const EpochProductLink&){auto p=corrections();p.phase_rate_availability=CorrectionAvailability::Unspecified;
            return std::optional<PathCorrections>(p);},fusion::raw_doppler_sigma);
    EXPECT_EQ(missing.status,fusion::DopplerStatus::InsufficientDoppler);
    ASSERT_EQ(missing.exclusions.size(),1u);
    EXPECT_EQ(missing.exclusions.front().reason,fusion::DopplerExclusionReason::MissingPath);
}


/** @brief Verify precise APC/CLK velocity with independent finite-difference
 * light-time reference and unequal absolute Doppler sigmas. */
TEST(Doppler, PreciseIndependentReference) {
    const auto truth=receiver();
    const double drift=4.5,sv_drift=3e-10,dt=0.25;
    const std::array<Eigen::Vector3d,6> directions{{
        Eigen::Vector3d(1,0,0),Eigen::Vector3d(0,1,0),Eigen::Vector3d(0,0,1),
        Eigen::Vector3d(-1,0,0),Eigen::Vector3d(0,-1,0),Eigen::Vector3d(0,0,-1)}};
    Sp3Data orbit{"sp3","IGS20","COD",30,{},{},"FIT",{}};
    ClockData clk{"clk",false,{},{}};
    BiasSinexData bia{};
    bia.source_id="bia";bia.agency="COD";bia.mode=BiasMode::Absolute;bia.time_system="G";
    bia.gps_clock_reference=std::make_pair(std::string("C1W"),std::string("C2W"));
    std::vector<EpochLinkRequest> requests;
    Eigen::MatrixXd H(6,4);
    Eigen::VectorXd sigmas(6),perturb(6);
    perturb<<0.12,-0.09,0.07,0.20,-0.04,0.03;
    for(std::size_t i=0;i<directions.size();++i) {
        auto r=code();r.required={false,false,true};
        r.observation.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        const auto sat=r.observation.satellite;
        const Eigen::Vector3d pos=truth.position_ecef_m+directions[i]*22000000.0;
        for(int j=0;j<=12;++j) {
            orbit.satellites[sat].push_back({at(j*30),pos,false,false,false,"sp3"});
            clk.satellites[sat].push_back({at(j*30),2e-4+sv_drift*j*30,{},"clk"});
        }
        for(auto record:{osb("C1W",0,{},3*i+1),osb("C2W",0,{},3*i+2),osb("C1C",1.25,{},3*i+3)}) {
            record.satellite=sat;record.svn="G"+std::to_string(100+i);bia.records.push_back(record);
        }
        const double rate=(static_range(pos,truth.position_ecef_m+truth.velocity_ecef_mps*dt)-
            static_range(pos,truth.position_ecef_m-truth.velocity_ecef_mps*dt))/(2*dt);
        const auto p=corrections();
        const double z=(1+sv_drift)*rate+drift-kSpeedOfLightMps*sv_drift+
            *p.troposphere_rate_mps-*p.ionosphere_l1_rate_mps+p.other_phase_rate_mps;
        const double lambda=*wavelength_m(r.observation.signal);
        r.observation.doppler_hz.value=-(z+perturb(i))/lambda;
        r.observation.doppler_hz.standard_deviation=0.2+0.05*i;
        sigmas(i)=lambda* *r.observation.doppler_hz.standard_deviation;
        for(int j=0;j<3;++j) {
            const Eigen::Vector3d dx=Eigen::Vector3d::Unit(j)*0.5;
            H(i,j)=(1+sv_drift)*(static_range(pos,truth.position_ecef_m+dx)-
                static_range(pos,truth.position_ecef_m-dx));
        }
        H(i,3)=1;
        requests.push_back(r);
    }
    PreciseInterpolationPolicy ip;ip.orbit_nodes=9;ip.rotate_orbit_nodes=false;
    auto model=binding();model.orbit_reference=OrbitReference::AntennaPhaseCenter;
    model.native_apc_signal=SignalId::GpsL1Ca;model.periodic_relativity=PeriodicRelativity::Included;
    model.antenna_model_id.clear();
    PreciseProductBundle b{PreciseProducts({orbit},{clk},ip,{"test",false,datum()}),
        PreciseBiasStore(std::move(bia),{"test-if",{"clk"},"C1W","C2W",0.2,"COD-test"}),model,{}};
    auto s=selector(ProductMode::Precise,std::move(b));
    auto seed=antenna_states();seed.precise->velocity_ecef_mps.setZero();
    const auto t=at(150).add_ns(73384000);
    const auto r=fusion::solve_doppler_epoch(s,t,t,seed,requests,
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());},
        fusion::raw_doppler_sigma);
    ASSERT_EQ(r.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(r.solution);
    EXPECT_EQ(r.solution->frame,"IGS20");
    EXPECT_EQ(r.solution->clock_datum,"test-if");
    const Eigen::MatrixXd A=(H.array().colwise()/sigmas.array()).matrix();
    const Eigen::Matrix4d expected=(A.transpose()*A).ldlt().solve(Eigen::Matrix4d::Identity());
    const Eigen::Vector4d offset=expected*A.transpose()*perturb.cwiseQuotient(sigmas);
    EXPECT_LT((r.solution->velocity_ecef_mps-truth.velocity_ecef_mps-offset.head<3>()).norm(),1e-5);
    EXPECT_NEAR(r.solution->clock_drift_mps,drift+offset(3),1e-5);
    EXPECT_TRUE(r.solution->covariance.isApprox(expected,1e-6));
    const Eigen::VectorXd post=perturb-H*offset;
    Eigen::VectorXd actual(6);
    ASSERT_EQ(r.solution->rows.size(),6u);
    for(Eigen::Index i=0;i<6;++i) actual(i)=r.solution->rows[static_cast<std::size_t>(i)].residual_mps;
    EXPECT_LT((actual-post).norm(),1e-5);
    EXPECT_NEAR(r.solution->weighted_residual_sum_squares,post.cwiseQuotient(sigmas).squaredNorm(),1e-3);
    EXPECT_LT((A.transpose()*actual.cwiseQuotient(sigmas)).norm(),1e-3);
    ASSERT_TRUE(r.selection && r.selection->context);

    // Independent LDLT reference for a shared exact-signal receiver residual.
    // This synthetic six-direction geometry includes below-horizon links; supply
    // explicit test budgets rather than applying a physical elevation mask.
    const auto correlated=fusion::solve_doppler_plan_correlated(*r.selection->context,
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());},
        [](const EpochProductLink& link,const PathCorrections&) {
            DopplerNoiseResult report;
            const auto& o=link.request.observation;
            DopplerNoiseTerms terms{o.satellite,o.signal};
            terms.external_independent_sigma_mps=*fusion::raw_doppler_sigma(link);
            terms.receiver_signal_rate_loading_mps=0.04+0.01*o.satellite.number;
            report.terms=terms;report.status=DopplerNoiseStatus::Success;return report;
        });
    ASSERT_EQ(correlated.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(correlated.solution);
    Eigen::VectorXd loading(6);
    for(Eigen::Index i=0;i<6;++i) loading(i)=0.04+0.01*(i+1);
    Eigen::MatrixXd R=loading*loading.transpose();
    R.diagonal()+=sigmas.array().square().matrix();
    const auto rf=R.ldlt();
    const Eigen::Matrix4d cov=(H.transpose()*rf.solve(H)).ldlt().solve(Eigen::Matrix4d::Identity());
    const Eigen::Vector4d dx=cov*H.transpose()*rf.solve(perturb);
    const Eigen::VectorXd resid=perturb-H*dx;
    EXPECT_TRUE(correlated.solution->measurement_covariance_m2ps2.isApprox(R,1e-12));
    EXPECT_TRUE(correlated.solution->covariance.isApprox(cov,1e-6));
    EXPECT_LT((correlated.solution->velocity_ecef_mps-truth.velocity_ecef_mps-dx.head<3>()).norm(),1e-5);
    EXPECT_NEAR(correlated.solution->clock_drift_mps,drift+dx(3),1e-5);
    EXPECT_NEAR(correlated.solution->weighted_residual_sum_squares,resid.dot(rf.solve(resid)),1e-3);
    EXPECT_GT(correlated.solution->correlation_condition_number,1.0);
    EXPECT_EQ(correlated.accepted_noise.size(),6u);

}


/** @brief Invalid numerical configuration must not consume the epoch. */
TEST(Doppler, InvalidPolicyLeavesEpochAvailable) {
    auto s=selector(ProductMode::Broadcast,std::nullopt);
    auto r=code();r.required={false,false,true};
    r.observation.doppler_hz.standard_deviation=1.0;
    const auto path=[](const EpochProductLink&){return std::optional<PathCorrections>(corrections());};
    estimation::WlsPolicy invalid;invalid.relative_rank_tolerance=-1;
    const auto bad=fusion::solve_doppler_epoch(s,at(150),at(150),antenna_states(),{r},path,fusion::raw_doppler_sigma,invalid);
    EXPECT_EQ(bad.status,fusion::DopplerStatus::InvalidInput);
    EXPECT_FALSE(bad.selection);
    const auto good=fusion::solve_doppler_epoch(s,at(150),at(150),antenna_states(),{r},path,fusion::raw_doppler_sigma);
    ASSERT_TRUE(good.selection && good.selection->context);
    EXPECT_EQ(good.status,fusion::DopplerStatus::InsufficientDoppler);
    const auto repeated=fusion::solve_doppler_epoch(s,at(150),at(150),antenna_states(),{r},path,fusion::raw_doppler_sigma);
    EXPECT_EQ(repeated.status,fusion::DopplerStatus::InvalidInput);
}

/** @brief Precise Doppler needs clock drift but does not require a code OSB. */
TEST(Doppler, PreciseProductAvailability) {
    auto r=code(SignalId::GpsL5Q);r.required={false,false,true};
    r.observation.doppler_hz.standard_deviation=1.0;
    const auto path=[](const EpochProductLink&){return std::optional<PathCorrections>(corrections());};
    auto no_bias=selector(ProductMode::Precise,bundle(false));
    const auto usable=fusion::solve_doppler_epoch(no_bias,at(150),at(150),antenna_states(),{r},path,fusion::raw_doppler_sigma);
    ASSERT_TRUE(usable.selection && usable.selection->context);
    EXPECT_EQ(usable.status,fusion::DopplerStatus::InsufficientDoppler);
    EXPECT_TRUE(usable.exclusions.empty());
    auto no_drift=selector(ProductMode::Precise,bundle(true,true));
    constexpr double transit=0.08;
    const auto d=offset(kSat,SignalId::GpsL5Q,at(150));
    ASSERT_TRUE(d);
    const Eigen::Vector3d native=position(150)+d->offset_ecef_m;
    const double angle=kGpsEarthRotationRadps*transit;
    const Eigen::Vector3d q(std::cos(angle)*native.x()+std::sin(angle)*native.y(),
        -std::sin(angle)*native.x()+std::cos(angle)*native.y(),native.z());
    auto a=antenna_states();
    a.precise=AntennaKinematics{q-Eigen::Vector3d(kSpeedOfLightMps*transit,0,0),Eigen::Vector3d::Zero()};
    const auto t=at(150).add_ns(80000000);
    const auto missing=fusion::solve_doppler_epoch(no_drift,t,t,a,{r},path,fusion::raw_doppler_sigma);
    EXPECT_EQ(missing.status,fusion::DopplerStatus::ProductSelectionFailed);
    ASSERT_TRUE(missing.selection);
    ASSERT_FALSE(missing.selection->attempts.empty());
    ASSERT_FALSE(missing.selection->attempts.front().links.empty());
    EXPECT_EQ(missing.selection->attempts.front().links.front().doppler_rejection,EpochLinkStatus::MissingClockDrift);
}

/** @brief Distinct satellites alone do not ensure observable or well-conditioned geometry. */
TEST(Doppler, GeometryRankAndCondition) {
    const auto t=at(150);
    const auto path=[](const EpochProductLink&){return std::optional<PathCorrections>(corrections());};
    for(const bool identical:{true,false}) {
        std::vector<GpsLnavEphemeris> records;
        std::vector<EpochLinkRequest> requests;
        for(int i=0;i<6;++i) {
            auto e=broadcast_record();e.satellite.number=static_cast<decltype(kSat.number)>(i+1);
            if(!identical) {e.m0_rad+=0.85*i;e.omega0_rad+=0.9*i;}
            e.source_line=i+1;records.push_back(e);
            auto r=code();r.required={false,false,true};r.observation.satellite=e.satellite;
            r.observation.doppler_hz.standard_deviation=1.0;requests.push_back(r);
        }
        EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
        estimation::WlsPolicy policy;policy.max_condition_number=1.0;
        const auto r=fusion::solve_doppler_epoch(s,t,t,antenna_states(),requests,path,fusion::raw_doppler_sigma,policy);
        EXPECT_EQ(r.status,identical?fusion::DopplerStatus::RankDeficient:fusion::DopplerStatus::IllConditioned);
        EXPECT_FALSE(r.solution);
        ASSERT_TRUE(r.linear_diagnostics);
    }
}


/** @brief Validate built-in policy before selecting, and preserve noise diagnostics. */
TEST(Doppler, ModeledPolicyAndDiagnostics) {
    auto s=selector(ProductMode::Precise,bundle());
    auto r=code();r.required={false,false,true};
    r.observation.doppler_hz.standard_deviation=0.5;
    const auto path=[](const EpochProductLink&){return std::optional<PathCorrections>(corrections());};
    DopplerNoisePolicy invalid;invalid.tracking.floor_mps=-1;
    const auto bad=fusion::solve_doppler_epoch_modeled(s,at(150),at(150),antenna_states(),{r},path,invalid);
    EXPECT_EQ(bad.status,fusion::DopplerStatus::InvalidInput);
    EXPECT_FALSE(bad.selection);
    estimation::WlsPolicy wp;wp.measurement_covariance.max_condition_number=0;
    const auto bad_cov=fusion::solve_doppler_epoch_modeled(s,at(150),at(150),antenna_states(),{r},path,{},wp);
    EXPECT_EQ(bad_cov.status,fusion::DopplerStatus::InvalidInput);
    EXPECT_FALSE(bad_cov.selection);
    const auto good=fusion::solve_doppler_epoch_modeled(s,at(150),at(150),antenna_states(),{r},path);
    ASSERT_TRUE(good.selection && good.selection->context);
    EXPECT_EQ(good.status,fusion::DopplerStatus::InsufficientDoppler);
    ASSERT_EQ(good.noise_diagnostics.size(),1u);
    ASSERT_TRUE(good.noise_diagnostics.front().report.elevation_rad);
    const auto direct=evaluate_link_doppler_noise(good.selection->context->links().front());
    EXPECT_EQ(good.noise_diagnostics.front().report.status,direct.status);
    const auto masked=fusion::solve_doppler_plan_correlated(*good.selection->context,path,
        [](const EpochProductLink& link,const PathCorrections&) {
            return evaluate_doppler_noise(link.request.observation,0.0,ProductMode::Precise);
        });
    ASSERT_EQ(masked.exclusions.size(),1u);
    EXPECT_EQ(masked.exclusions.front().reason,fusion::DopplerExclusionReason::BelowElevationMask);
    EXPECT_TRUE(masked.accepted_noise.empty());
}


/** @brief Exercise the built-in elevation/quality model on diverse broadcast links. */
TEST(Doppler, ModeledBroadcastVelocity) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double drift=5.25;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<32;++i) {
        auto e=broadcast_record();e.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        e.m0_rad+=0.91*i;e.omega0_rad+=0.51*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        const auto sig=i%2==0?SignalId::GpsL1Ca:SignalId::GpsL5Q;
        auto r=code(sig);r.required={false,false,true};r.observation.satellite=e.satellite;
        const double f=sig==SignalId::GpsL1Ca?1575420000.0:1176450000.0;
        const double gamma=std::pow(1575420000.0/f,2);
        const auto p=corrections();
        const auto& x=*g.geometry;
        const double rate=x.range_rate_mps+drift-kSpeedOfLightMps*x.satellite.clock_drift_sps*
            x.transmission_time_rate+*p.troposphere_rate_mps-gamma* *p.ionosphere_l1_rate_mps+p.other_phase_rate_mps;
        r.observation.doppler_hz.value=-rate*f/kSpeedOfLightMps;
        r.observation.doppler_hz.standard_deviation=0.15;
        r.observation.cn0_dbhz={35.0+static_cast<double>(i%12),MeasurementStatus::Valid,{}};
        records.push_back(e);requests.push_back(r);
    }
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto seed=antenna_states();seed.broadcast->velocity_ecef_mps.setZero();
    const auto out=fusion::solve_doppler_epoch_modeled(s,t,t,seed,requests,
        [](const EpochProductLink&){return std::optional<PathCorrections>(corrections());});
    ASSERT_EQ(out.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(out.solution);
    EXPECT_LT((out.solution->velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-7);
    EXPECT_NEAR(out.solution->clock_drift_mps,drift,1e-7);
    EXPECT_TRUE(std::any_of(out.exclusions.begin(),out.exclusions.end(),[](const auto& e){
        return e.reason==fusion::DopplerExclusionReason::BelowElevationMask;}));
    ASSERT_EQ(out.accepted_noise.size(),out.solution->rows.size());
    EXPECT_EQ(out.solution->correlation_condition_number,1.0);
    for(std::size_t i=0;i<out.accepted_noise.size();++i) {
        const auto& a=out.accepted_noise[i];
        const double v=a.tracking_sigma_mps*a.tracking_sigma_mps+a.multipath_sigma_mps*a.multipath_sigma_mps+
            a.orbit_rate_sigma_mps*a.orbit_rate_sigma_mps+a.clock_rate_sigma_mps*a.clock_rate_sigma_mps+
            a.tropo_rate_sigma_mps*a.tropo_rate_sigma_mps+a.iono_rate_sigma_mps*a.iono_rate_sigma_mps+
            a.other_independent_rate_sigma_mps*a.other_independent_rate_sigma_mps;
        EXPECT_NEAR(out.solution->rows[i].sigma_mps* out.solution->rows[i].sigma_mps,v,1e-12);
    }
}

}
}
