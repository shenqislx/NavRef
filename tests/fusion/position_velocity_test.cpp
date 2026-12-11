#include "gnss_test_fixture.hpp"
#include "navref/fusion/position_velocity.hpp"

namespace navref::gnss {
namespace {
using namespace test_fixture;

/** @brief Verify shared selection, partial rows, frozen geometry and propagated covariance. */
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
    ASSERT_TRUE(out.selection && out.selection->context && out.position.solution && out.velocity.solution && out.solution);
    const auto& p=*out.position.solution;const auto& v=*out.velocity.solution;
    EXPECT_LT((p.position_ecef_m-truth.position_ecef_m).norm(),1e-3);
    EXPECT_LT((v.position_ecef_m-p.position_ecef_m).norm(),1e-10);
    EXPECT_LT((v.velocity_ecef_mps-truth.velocity_ecef_mps).norm(),1e-5);
    EXPECT_NEAR(p.clock_bias_m,bias,1e-3);EXPECT_NEAR(v.clock_drift_mps,drift,1e-5);
    EXPECT_FALSE(out.position.selection);EXPECT_FALSE(out.velocity.selection);
    EXPECT_EQ(s.begin_epoch(t,t,seed,requests).status,EpochProductStatus::InvalidInput);
    const auto& J=out.solution->velocity_position_sensitivity;
    const auto& P=out.solution->covariance;
    Eigen::Matrix4d G=Eigen::Matrix4d::Zero();G.leftCols<3>()=J;
    EXPECT_GT(J.norm(),0);
    EXPECT_TRUE((P.topLeftCorner<4,4>().isApprox(p.covariance,1e-12)));
    EXPECT_TRUE((P.bottomLeftCorner<4,4>().isApprox(G*p.covariance,1e-12)));
    EXPECT_TRUE((P.bottomRightCorner<4,4>().isApprox(v.covariance+G*p.covariance*G.transpose(),1e-12)));
    EXPECT_TRUE(P.isApprox(P.transpose(),1e-12));
    EXPECT_EQ(P.llt().info(),Eigen::Success);

    // The derivative should not depend strongly on a modest difference-step change.
    EpochProductSelector second(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    fusion::PositionVelocityPolicy other_policy;other_policy.position_difference_step_m=20.0;
    const auto again=fusion::solve_position_velocity_epoch(second,t,t,seed,bias-100,requests,code_path,rate_path,other_policy);
    ASSERT_EQ(again.status,fusion::PositionVelocityStatus::Success);
    ASSERT_TRUE(again.solution);
    EXPECT_LT((again.solution->velocity_position_sensitivity-J).norm(),1e-5);

    // No Doppler coverage must preserve a valid position solution.
    EpochProductSelector code_only(Oracle(records,{}),SignalBiasStore(std::vector<GpsCnavEphemeris>{}),EpochProductPolicy{});
    auto only_code=requests;
    for(auto& r:only_code) r.required.doppler=false;
    const auto partial=fusion::solve_position_velocity_epoch(code_only,t,t,seed,bias-100,only_code,code_path,rate_path);
    EXPECT_EQ(partial.status,fusion::PositionVelocityStatus::VelocityUnavailable);
    ASSERT_TRUE(partial.position.solution);
    EXPECT_FALSE(partial.velocity.solution || partial.solution);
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
    fusion::PositionVelocityPolicy invalid;invalid.position_difference_step_m=0;
    const auto bad=fusion::solve_position_velocity_epoch(s,at(150),at(150),antenna_states(),0,{r},
        code_path,rate_path,invalid);
    EXPECT_EQ(bad.status,fusion::PositionVelocityStatus::InvalidInput);EXPECT_FALSE(bad.selection);
    const auto good=fusion::solve_position_velocity_epoch(s,at(150),at(150),antenna_states(),0,{r},
        code_path,rate_path);
    ASSERT_TRUE(good.selection && good.selection->context);
    EXPECT_EQ(good.status,fusion::PositionVelocityStatus::PositionUnavailable);
    EXPECT_FALSE(good.solution || good.velocity.solution);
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

}
}
