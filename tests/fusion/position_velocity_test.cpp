#include "gnss_test_fixture.hpp"
#include "navref/fusion/position_velocity.hpp"

namespace navref::gnss {
namespace {
using namespace test_fixture;

/** @brief Verify shared selection, separate four-state covariances and converged-position geometry. */
TEST(PositionVelocity, BroadcastSequential) {
    const auto truth=receiver();
    const auto t=at(150);
    constexpr double bias=1234.0,drift=5.25;
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<32;++i) {
        auto e=broadcast_record();e.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        e.m0_rad+=0.91*i;e.omega0_rad+=0.51*i;e.source_line=i+1;
        auto g=solve_gps_geometry(e,t,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{bias,drift},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.2;
        r.observation.cn0_dbhz={40.0,MeasurementStatus::Valid,{}};
        // Leave some usable Doppler-only and code-only links.
        if(i%7==0) r.required.code=false;
        if(i%7==1) r.required.doppler=false;
        records.push_back(e);requests.push_back(r);
    }
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto seed=antenna_states();seed.broadcast->position_ecef_m+=Eigen::Vector3d(200,-100,80);
    seed.broadcast->velocity_ecef_mps.setZero();
    const auto code_path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto rate_path=[](const EpochProductLink&)->std::optional<fusion::DopplerPathTerms> {
        return fusion::DopplerPathTerms{corrections()};
    };
    const auto out=fusion::solve_position_velocity_epoch(s,t,t,seed,bias-100,requests,code_path,rate_path);
    ASSERT_EQ(out.status,fusion::PositionVelocityStatus::Success);
    ASSERT_TRUE(out.selection && out.selection->context && out.position.solution && out.velocity.solution);
    const auto& p=*out.position.solution;const auto& v=*out.velocity.solution;
    EXPECT_LT((p.position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_LT((v.position_ecef_m-p.position_ecef_m).norm(),1e-10);
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-5);
    EXPECT_NEAR(p.clock_bias_m,bias,1e-3);EXPECT_NEAR(v.clock_drift_mps,drift,1e-5);
    EXPECT_FALSE(out.position.selection);EXPECT_FALSE(out.velocity.selection);
    EXPECT_EQ(s.begin_epoch(t,t,seed,requests).status,EpochProductStatus::InvalidInput);
    EXPECT_TRUE(p.covariance.allFinite());EXPECT_TRUE(v.covariance.allFinite());
    EXPECT_EQ(p.covariance.llt().info(),Eigen::Success);
    EXPECT_EQ(v.covariance.llt().info(),Eigen::Success);

    // Compare the unified path with independently selected standalone solvers.
    EpochProductSelector pos_only(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    const auto pos=fusion::solve_pseudorange_position_epoch(pos_only,t,t,seed,bias-100,requests,code_path);
    ASSERT_EQ(pos.status,fusion::SppStatus::Success);
    ASSERT_TRUE(pos.solution);
    auto vel_seed=seed;vel_seed.broadcast->position_ecef_m=pos.solution->position_ecef_m;
    EpochProductSelector vel_only(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    const auto vel=fusion::solve_doppler_velocity_epoch(vel_only,t,t,vel_seed,requests,rate_path);
    ASSERT_EQ(vel.status,fusion::DopplerStatus::Success);
    ASSERT_TRUE(vel.solution);
    EXPECT_LT((p.position_ecef_m-pos.solution->position_ecef_m).norm(),1e-6);
    EXPECT_NEAR(p.clock_bias_m,pos.solution->clock_bias_m,1e-6);
    EXPECT_TRUE(p.covariance.isApprox(pos.solution->covariance,1e-8));
    EXPECT_LT((v.velocity_ecef_mps-vel.solution->velocity_ecef_mps).norm(),1e-8);
    EXPECT_NEAR(v.clock_drift_mps,vel.solution->clock_drift_mps,1e-8);
    EXPECT_TRUE(v.covariance.isApprox(vel.solution->covariance,1e-8));

    // No Doppler coverage must preserve a valid position solution.
    EpochProductSelector code_only(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto only_code=requests;
    for(auto& r:only_code) r.required.doppler=false;
    const auto partial=fusion::solve_position_velocity_epoch(code_only,t,t,seed,bias-100,only_code,code_path,rate_path);
    EXPECT_EQ(partial.status,fusion::PositionVelocityStatus::VelocityUnavailable);
    ASSERT_TRUE(partial.position.solution);
    EXPECT_FALSE(partial.velocity.solution);
    EXPECT_EQ(partial.velocity.status,fusion::DopplerStatus::InsufficientDoppler);
}

/** @brief Invalid configuration cannot consume the epoch; position failure is explicit. */
TEST(PositionVelocity, InvalidPolicyAndPartial) {
    auto s=selector(ProductMode::Broadcast,std::nullopt);
    auto r=code(SignalId::GpsL1Ca);r.required={true,false,true};
    const auto code_path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto rate_path=[](const EpochProductLink&)->std::optional<fusion::DopplerPathTerms> {
        return fusion::DopplerPathTerms{corrections()};
    };
    fusion::PositionVelocityPolicy invalid;invalid.velocity.noise.max_sigma_mps=0;
    const auto bad=fusion::solve_position_velocity_epoch(s,at(150),at(150),antenna_states(),0,{r},
        code_path,rate_path,invalid);
    EXPECT_EQ(bad.status,fusion::PositionVelocityStatus::InvalidInput);EXPECT_FALSE(bad.selection);
    const auto good=fusion::solve_position_velocity_epoch(s,at(150),at(150),antenna_states(),0,{r},
        code_path,rate_path);
    ASSERT_TRUE(good.selection && good.selection->context);
    EXPECT_EQ(good.status,fusion::PositionVelocityStatus::PositionUnavailable);
    EXPECT_FALSE(good.position.solution || good.velocity.solution);
}

/** @brief A missing L5 code bias must not invalidate its selected Doppler row. */
TEST(PositionVelocity, ObservableProjection) {
    auto s=selector(ProductMode::Precise,bundle(false));
    auto l1=code(SignalId::GpsL1Ca);l1.required={true,false,true};
    auto l5=code(SignalId::GpsL5Q);l5.required={true,false,true};
    const auto selected=s.begin_epoch(at(150),at(150),antenna_states(),{l1,l5});
    ASSERT_TRUE(selected.context);
    const auto c=s.restrict_observables(*selected.context,{true,false,false});
    const auto d=s.restrict_observables(*selected.context,{false,false,true});
    ASSERT_TRUE(c && d);
    ASSERT_EQ(c->links().size(),1u);EXPECT_EQ(c->links().front().request.observation.signal,SignalId::GpsL1Ca);
    ASSERT_EQ(d->links().size(),2u);
    for(const auto& link:d->links()) {
        EXPECT_TRUE(link.request.required.doppler);EXPECT_FALSE(link.request.required.code);
    }
    EXPECT_FALSE(s.restrict_observables(*d,{true,false,false}));
    auto foreign=selector(ProductMode::Precise,bundle(false));
    ASSERT_TRUE(foreign.begin_epoch(at(150),at(150),antenna_states(),{l1}).context);
    EXPECT_FALSE(foreign.restrict_observables(*selected.context,{true,false,true}));
}

/**
 * @brief Sequential position and velocity aligns both SPP and Doppler links to converged physical reception GPST.
 */
TEST(PositionVelocity, ReceiverLocalTagAlignsBothPositionAndDopplerToPhysicalGpst) {
    auto truth=receiver();
    truth.velocity_ecef_mps=Eigen::Vector3d(12.5,-8.3,1.4);
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double bias_m=bias_s*kSpeedOfLightMps;
    constexpr double drift_mps=-206.5;
    const auto t_rcv=t_phys.add_ns(21000000);
    std::vector<GpsLnavEphemeris> records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<32;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(kSat.number)>(i+1);
        e.m0_rad+=0.91*i;
        e.omega0_rad+=0.51*i;
        e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{bias_m,drift_mps},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        records.push_back(e);requests.push_back(r);
    }
    EpochProductSelector s(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),
        EpochProductPolicy{});
    auto seed=antenna_states();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(180,-120,90);
    seed.broadcast->velocity_ecef_mps.setZero();
    const auto code_path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto rate_path=[](const EpochProductLink&)->std::optional<fusion::DopplerPathTerms> {
        return fusion::DopplerPathTerms{corrections()};
    };
    fusion::PositionVelocityPolicy policy;
    policy.position.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto out=fusion::solve_position_velocity_epoch(
        s,t_rcv,t_rcv,seed,0.0,requests,code_path,rate_path,policy);
    ASSERT_EQ(out.status,fusion::PositionVelocityStatus::Success);
    ASSERT_TRUE(out.position.solution && out.velocity.solution);
    const auto& p=*out.position.solution;
    const auto& v=*out.velocity.solution;
    EXPECT_GE(out.position.reception_time_updates,1u);
    EXPECT_LE(std::abs(p.reception_time.difference_ns(t_phys)),10);
    EXPECT_EQ(v.reception_time,p.reception_time);
    EXPECT_EQ(p.epoch_time,t_rcv);
    EXPECT_EQ(v.epoch_time,t_rcv);
    EXPECT_EQ(p.reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_EQ(v.reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_LT((p.position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(p.clock_bias_m,bias_m,1e-3);
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-4);
    EXPECT_NEAR(v.clock_drift_mps,drift_mps,1e-4);
}

/**
 * @brief Mixed GPS+Galileo sequential solve recovers 5-state SPP (with ISB) and shared-drift 4-state Doppler velocity.
 */
TEST(PositionVelocity, MixedGpsGalileoSequential) {
    auto truth=receiver();
    truth.velocity_ecef_mps=Eigen::Vector3d(-9.4,11.2,0.8);
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double gps_bias_m=bias_s*kSpeedOfLightMps;
    constexpr double gal_isb_m=15.25;
    constexpr double drift_mps=-198.4;
    const auto t_rcv=t_phys.add_ns(21000000);

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<EpochLinkRequest> requests;
    for(int i=0;i<16;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.91*i;e.omega0_rad+=0.51*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{gps_bias_m,drift_mps},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        gps_records.push_back(e);requests.push_back(r);
    }
    for(int i=0;i<16;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.25+0.87*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.35+0.48*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(100+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{gps_bias_m+gal_isb_m,drift_mps},
            corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        gal_records.push_back(e);requests.push_back(r);
    }
    EpochProductSelector s(Oracle(gps_records,{},gal_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto seed=antenna_states();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(180,-120,90);
    seed.broadcast->velocity_ecef_mps.setZero();
    const auto code_path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto rate_path=[](const EpochProductLink&)->std::optional<fusion::DopplerPathTerms> {
        return fusion::DopplerPathTerms{corrections()};
    };
    fusion::PositionVelocityPolicy policy;
    policy.position.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto out=fusion::solve_position_velocity_epoch(
        s,t_rcv,t_rcv,seed,0.0,requests,code_path,rate_path,policy);
    ASSERT_EQ(out.status,fusion::PositionVelocityStatus::Success);
    ASSERT_TRUE(out.position.solution && out.velocity.solution);
    const auto& p=*out.position.solution;
    const auto& v=*out.velocity.solution;
    ASSERT_TRUE(p.galileo_isb_m);
    EXPECT_LT((p.position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(p.clock_bias_m,gps_bias_m,1e-3);
    EXPECT_NEAR(*p.galileo_isb_m,gal_isb_m,1e-3);
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-4);
    EXPECT_NEAR(v.clock_drift_mps,drift_mps,1e-4);
    EXPECT_EQ(v.reception_time,p.reception_time);
    EXPECT_EQ(p.epoch_time,t_rcv);
    EXPECT_EQ(v.epoch_time,t_rcv);
    EXPECT_EQ(p.reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_EQ(v.reception_time_status,ReceptionTimeStatus::ClockCorrectedPhysicalGpst);
    EXPECT_EQ(p.clock_datum,"gps-galileo-broadcast-if-reference");
    EXPECT_EQ(v.clock_datum,"gps-galileo-broadcast-if-reference");
    EXPECT_LE(std::abs(p.reception_time.difference_ns(t_phys)),10);

    /* Missing Galileo BGD must drop only code while keeping its Doppler row selectable. */
    auto no_bgd=gal_records.front();
    no_bgd.bgd_e5b_e1_s.reset();
    EpochProductSelector doppler_sel(Oracle({},{},{no_bgd}),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto gal_req=requests[16];
    const auto sel_res=doppler_sel.begin_epoch(t_phys,t_phys,seed,{gal_req});
    ASSERT_TRUE(sel_res.context);
    ASSERT_EQ(sel_res.context->links().size(),1u);
    EXPECT_FALSE(sel_res.context->links().front().request.required.code);
    EXPECT_TRUE(sel_res.context->links().front().request.required.doppler);
}

/**
 * @brief Triple-constellation GPS+Galileo+BeiDou sequential solve recovers 6-state SPP and shared-drift 4-state Doppler velocity.
 */
TEST(PositionVelocity, TripleConstellationGpsGalileoBeidouSequential) {
    auto truth=receiver();
    truth.velocity_ecef_mps=Eigen::Vector3d(7.8,-6.2,1.9);
    const auto t_phys=at(150);
    constexpr double bias_s=0.021;
    constexpr double gps_bias_m=bias_s*kSpeedOfLightMps;
    constexpr double gal_isb_m=15.25;
    constexpr double bds_isb_m=-9.80;
    constexpr double drift_mps=-198.4;
    const auto t_rcv=t_phys.add_ns(21000000);

    std::vector<GpsLnavEphemeris> gps_records;
    std::vector<GalileoEphemeris> gal_records;
    std::vector<BeidouEphemeris> bds_records;
    std::vector<EpochLinkRequest> requests;

    for(int i=0;i<12;++i) {
        auto e=broadcast_record();
        e.satellite.number=static_cast<decltype(e.satellite.number)>(i+1);
        e.m0_rad+=0.91*i;e.omega0_rad+=0.51*i;e.source_line=i+1;
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GpsL1Ca);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{gps_bias_m,drift_mps},corrections(),
            SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        gps_records.push_back(e);requests.push_back(r);
    }
    for(int i=0;i<12;++i) {
        const auto t0=at(0);
        const GalileoEphemeris e{{Constellation::Galileo,static_cast<std::uint16_t>(i+1)},
            t0,t0,t0.week_tow().week,static_cast<double>(t0.week_tow().tow_ns)/1e9,
            8.0e-5,2.0e-12,0.0,1,0.0,0.0,0.25+0.87*i,0.0,5.0e-4,0.0,5440.6,
            0.0,0.35+0.48*i,0.0,0.96,0.0,0.7,0.0,0.0,
            517,3.12,0,-3.0e-9,-4.1e-9,0.0,t0,"gal",static_cast<std::uint64_t>(100+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::GalileoE1C);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{gps_bias_m+gal_isb_m,drift_mps},
            corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        gal_records.push_back(e);requests.push_back(r);
    }
    for(int i=0;i<12;++i) {
        const auto t0_bdt=at(0);
        const auto t0_gpst=t0_bdt.add_ns(kBdtToGpstOffsetNs);
        const BeidouEphemeris e{{Constellation::Beidou,static_cast<std::uint16_t>(19+i)},
            t0_gpst,t0_gpst,t0_bdt.week_tow().week-kBdtWeekOffset,
            static_cast<double>(t0_bdt.week_tow().tow_ns)/1e9,
            1.0e-4,1.5e-12,0.0,1,0.0,0.0,0.15+0.83*i,0.0,1.0e-3,0.0,5282.6,
            0.0,0.55+0.52*i,0.0,0.96,0.0,0.5,0.0,0.0,
            2.0,0,3.2e-9,-2.1e-9,1,0.0,t0_gpst,"bds",static_cast<std::uint64_t>(200+i)};
        const auto g=solve_gps_geometry(e,t_phys,truth);
        ASSERT_TRUE(g.geometry);
        auto r=code(SignalId::BeidouB1I);r.observation.satellite=e.satellite;
        r.required={true,false,true};
        const auto z=predict_gps_observation(*g.geometry,r.observation,{gps_bias_m+bds_isb_m,drift_mps},
            corrections(),SignalHealth::Healthy,std::nullopt,std::nullopt);
        ASSERT_TRUE(z.pseudorange.value && z.range_rate.value);
        r.observation.pseudorange_m.value=z.pseudorange.value->predicted;
        r.observation.pseudorange_m.standard_deviation=0.7;
        r.observation.doppler_hz.value=-z.range_rate.value->predicted/ *wavelength_m(r.observation.signal);
        r.observation.doppler_hz.standard_deviation=0.1;
        r.observation.cn0_dbhz={42.0,MeasurementStatus::Valid,{}};
        bds_records.push_back(e);requests.push_back(r);
    }

    EpochProductSelector s(Oracle(gps_records,{},gal_records,bds_records),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto seed=antenna_states();
    seed.broadcast->position_ecef_m+=Eigen::Vector3d(180,-120,90);
    seed.broadcast->velocity_ecef_mps.setZero();
    const auto code_path=[](const EpochProductLink&)->std::optional<fusion::SppPathTerms> {
        return fusion::SppPathTerms{corrections(),Eigen::Vector3d::Zero(),kIndependent};
    };
    const auto rate_path=[](const EpochProductLink&)->std::optional<fusion::DopplerPathTerms> {
        return fusion::DopplerPathTerms{corrections()};
    };
    fusion::PositionVelocityPolicy policy;
    policy.position.reception_time_convention=fusion::ReceptionTimeConvention::ReceiverLocalTag;
    const auto out=fusion::solve_position_velocity_epoch(
        s,t_rcv,t_rcv,seed,0.0,requests,code_path,rate_path,policy);
    ASSERT_EQ(out.status,fusion::PositionVelocityStatus::Success);
    ASSERT_TRUE(out.position.solution && out.velocity.solution);
    const auto& p=*out.position.solution;
    const auto& v=*out.velocity.solution;
    ASSERT_TRUE(p.galileo_isb_m && p.beidou_isb_m);
    EXPECT_LT((p.position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_NEAR(p.clock_bias_m,gps_bias_m,1e-3);
    EXPECT_NEAR(*p.galileo_isb_m,gal_isb_m,1e-3);
    EXPECT_NEAR(*p.beidou_isb_m,bds_isb_m,1e-3);
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-4);
    EXPECT_NEAR(v.clock_drift_mps,drift_mps,1e-4);
    EXPECT_EQ(p.clock_datum,"gps-galileo-beidou-broadcast-reference");
    EXPECT_EQ(v.clock_datum,"gps-galileo-beidou-broadcast-reference");
    EXPECT_EQ(v.reception_time,p.reception_time);
    EXPECT_LE(std::abs(p.reception_time.difference_ns(t_phys)),10);

    /* Missing BeiDou TGD1 drops B1I code while keeping its Doppler row selectable. */
    auto no_tgd=bds_records.front();
    no_tgd.tgd1_s.reset();
    EpochProductSelector bds_doppler_sel(Oracle({},{},{},{no_tgd}),
        SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    const auto sel_bds=bds_doppler_sel.begin_epoch(t_phys,t_phys,seed,{requests[24]});
    ASSERT_TRUE(sel_bds.context);
    ASSERT_EQ(sel_bds.context->links().size(),1u);
    EXPECT_FALSE(sel_bds.context->links().front().request.required.code);
    EXPECT_TRUE(sel_bds.context->links().front().request.required.doppler);
}

}
}
