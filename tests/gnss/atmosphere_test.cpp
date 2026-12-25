#include "../fusion/gnss_test_fixture.hpp"
#include "navref/gnss/atmosphere.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"

#include <optional>
#include <stdexcept>
#include <vector>

namespace navref::gnss {
namespace {
using namespace test_fixture;

/** @brief Build one above-horizon broadcast link at the fixture receiver. */
EpochProductLink fixture_link() {
    auto e = broadcast_record();
    for (int i = 0; i < 24; ++i) {
        e.m0_rad = -0.75 + 0.25 * i;
        const auto geometry = solve_gps_geometry(e, at(150), receiver());
        if (!geometry.geometry) {
            continue;
        }
        const auto geo = atlas::ecef_to_geodetic(receiver().position_ecef_m);
        const auto angles = look_angles(geo, geometry.geometry->line_of_sight_ecef);
        if (angles.elevation_rad > 15.0 * kPi / 180.0) {
            auto request = code();
            request.observation.satellite = e.satellite;
            return EpochProductLink{request, *geometry.geometry, std::nullopt};
        }
    }
    throw std::runtime_error("No visible fixture satellite");
}

}

/** @brief Apply Saastamoinen and explicit ionosphere neglect with residual budgets. */
TEST(Atmosphere, NeglectedIonosphereStillAppliesTroposphere) {
    BroadcastAtmospherePolicy policy;
    policy.ionosphere = IonosphereModel::None;
    policy.weather = {1013.25, 288.15, 0.50};
    ASSERT_TRUE(valid_broadcast_atmosphere_policy(policy));
    const auto evaluation = evaluate_broadcast_atmosphere(fixture_link(), policy);
    ASSERT_TRUE(evaluation);
    ASSERT_TRUE(evaluation->corrections.troposphere_m);
    ASSERT_TRUE(evaluation->corrections.ionosphere_l1_m);
    EXPECT_GT(*evaluation->corrections.troposphere_m, 2.0);
    EXPECT_EQ(*evaluation->corrections.ionosphere_l1_m, 0.0);
    EXPECT_EQ(evaluation->correction_context.ionosphere_source,
              IonosphereCorrectionSource::ExplicitlyNeglected);
    ASSERT_TRUE(evaluation->correction_context.slant_iono_l1_sigma_m);
    EXPECT_GT(*evaluation->correction_context.slant_iono_l1_sigma_m, 0.0);
}

/** @brief Klobuchar path produces a positive L1 delay and independent provenance. */
TEST(Atmosphere, KlobucharProducesPositiveDelay) {
    BroadcastAtmospherePolicy policy;
    policy.ionosphere = IonosphereModel::Klobuchar;
    policy.klobuchar = KlobucharCoefficients{
        {1.118e-8, 2.235e-8, -5.960e-8, -1.192e-7},
        {1.024e5, 1.6384e5, -6.5536e4, -5.2429e5}};
    const auto evaluation = evaluate_broadcast_atmosphere(fixture_link(), policy);
    ASSERT_TRUE(evaluation);
    ASSERT_TRUE(evaluation->corrections.ionosphere_l1_m);
    EXPECT_GT(*evaluation->corrections.ionosphere_l1_m, 1.0);
    EXPECT_EQ(evaluation->correction_context.ionosphere_source,
              IonosphereCorrectionSource::ExternalIndependent);
    EXPECT_EQ(evaluation->correction_context.ionosphere_source_id, "klobuchar");
}

/** @brief Build a coarse global GIM with optional constant RMS in TECU. */
IonexData gim_fixture(std::optional<double> rms_tecu) {
    IonexData data;
    data.source_id = "gim-fixture";
    data.mapping_function = "NONE";
    data.base_radius_m = 6371000.0;
    data.shell_height_m = 450000.0;
    data.latitude = {90.0, -90.0, 3};
    data.longitude = {-180.0, 90.0, 5};
    data.gps_minus_utc_s = 18;
    TecMap map{at(150), 1, {}, {}};
    map.tec.assign(15, 10.0);
    if (rms_tecu) {
        map.rms.assign(15, *rms_tecu);
    }
    data.maps.push_back(map);
    return data;
}

/** @brief GIM RMS below the residual budget does not shrink the measurement sigma. */
TEST(Atmosphere, GimRmsDoesNotLowerResidualSigma) {
    const GimProvider provider({gim_fixture(0.2)});
    BroadcastAtmospherePolicy policy;
    policy.ionosphere = IonosphereModel::Gim;
    policy.gim = &provider;
    const auto link = fixture_link();
    const auto evaluation = evaluate_broadcast_atmosphere(link, policy);
    ASSERT_TRUE(evaluation);
    ASSERT_TRUE(evaluation->correction_context.slant_iono_l1_sigma_m);
    const double mapped = policy.gim_residual_zenith_sigma_m /
        std::sin(evaluation->look_angles.elevation_rad);
    EXPECT_NEAR(*evaluation->correction_context.slant_iono_l1_sigma_m, mapped, 1e-12);
    const auto gim = provider.evaluate(
        at(150), evaluation->receiver, evaluation->look_angles, policy.gim_policy);
    ASSERT_TRUE(gim.estimate && gim.estimate->rms_l1_m);
    EXPECT_LT(*gim.estimate->rms_l1_m, mapped);
}

/** @brief A GIM RMS above the residual budget raises the measurement sigma. */
TEST(Atmosphere, GimRmsRaisesResidualSigmaWhenLarger) {
    const GimProvider provider({gim_fixture(80.0)});
    BroadcastAtmospherePolicy policy;
    policy.ionosphere = IonosphereModel::Gim;
    policy.gim = &provider;
    const auto evaluation = evaluate_broadcast_atmosphere(fixture_link(), policy);
    ASSERT_TRUE(evaluation);
    const auto gim = provider.evaluate(
        at(150), evaluation->receiver, evaluation->look_angles, policy.gim_policy);
    ASSERT_TRUE(gim.estimate && gim.estimate->rms_l1_m);
    ASSERT_TRUE(evaluation->correction_context.slant_iono_l1_sigma_m);
    EXPECT_NEAR(*evaluation->correction_context.slant_iono_l1_sigma_m, *gim.estimate->rms_l1_m, 1e-12);
    const double mapped = policy.gim_residual_zenith_sigma_m /
        std::sin(evaluation->look_angles.elevation_rad);
    EXPECT_GT(*gim.estimate->rms_l1_m, mapped);
}

/** @brief Missing GIM coverage fails unless Klobuchar fallback is explicitly enabled. */
TEST(Atmosphere, GimFailureDoesNotSilentlyFallback) {
    BroadcastAtmospherePolicy policy;
    policy.ionosphere = IonosphereModel::Gim;
    policy.gim = nullptr;
    EXPECT_FALSE(valid_broadcast_atmosphere_policy(policy));
    policy.allow_klobuchar_fallback = true;
    policy.klobuchar = KlobucharCoefficients{
        {1.118e-8, 2.235e-8, -5.960e-8, -1.192e-7},
        {1.024e5, 1.6384e5, -6.5536e4, -5.2429e5}};
    EXPECT_FALSE(valid_broadcast_atmosphere_policy(policy));
}

}
