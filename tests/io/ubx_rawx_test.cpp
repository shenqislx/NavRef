#include "navref/io/ubx_rawx.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace navref::io {
namespace {

/**
 * @brief Encode a little-endian integer bit pattern into a synthetic payload.
 * @param frame Synthetic RAWX frame to modify.
 * @param offset Payload-relative field offset.
 * @param value Unsigned bit pattern.
 * @param width Number of bytes to write.
 */
void put(UbxFrame& frame, std::size_t offset, std::uint64_t value, std::size_t width) {
    for (std::size_t i = 0; i < width; ++i) {
        frame.payload.at(offset + i) = static_cast<std::uint8_t>(value >> (8 * i));
    }
}

/**
 * @brief Encode an IEEE-754 double into a synthetic payload.
 * @param frame Synthetic RAWX frame to modify.
 * @param offset Payload-relative field offset.
 * @param value Double to encode.
 */
void put_double(UbxFrame& frame, std::size_t offset, double value) {
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    put(frame, offset, bits, 8);
}

/**
 * @brief Construct a synthetically valid RAWX v1 message.
 * @param count Number of records to allocate.
 * @return RAWX frame with a populated GPS L1 C/A baseline in each record.
 */
UbxFrame make_rawx(std::uint8_t count = 1) {
    UbxFrame frame{{2, 0x15}, 123, std::vector<std::uint8_t>(16 + 32 * count)};
    put_double(frame, 0, 345600.25);
    put(frame, 8, 2400, 2);
    frame.payload[10] = 18;
    frame.payload[11] = count;
    frame.payload[12] = 3;
    frame.payload[13] = 1;
    for (std::size_t i = 0; i < count; ++i) {
        const auto offset = 16 + 32 * i;
        put_double(frame, offset, 22345678.125);
        put_double(frame, offset + 8, 117432100.5);
        put(frame, offset + 16, 0xc0200000, 4);
        frame.payload[offset + 20] = 0;
        frame.payload[offset + 21] = 12;
        frame.payload[offset + 22] = 0;
        put(frame, offset + 24, 64500, 2);
        frame.payload[offset + 26] = 44;
        frame.payload[offset + 27] = 0xa3;
        frame.payload[offset + 28] = 0xb2;
        frame.payload[offset + 29] = 0xc4;
        frame.payload[offset + 30] = 15;
    }
    return frame;
}

/** @brief Verify header, native time, observation values, flags, scale and provenance. */
TEST(Rawx, DecodeEpochAndMeasurement) {
    const auto frame = make_rawx();
    ASSERT_TRUE(is_rawx(frame));
    const auto result = decode_rawx(frame, "rover", "fixture");
    const auto& epoch = result.epoch;
    EXPECT_EQ(epoch.receiver_id, "rover");
    EXPECT_EQ(epoch.native_gps_week, 2400);
    EXPECT_EQ(epoch.native_tow_s, 345600.25);
    ASSERT_TRUE(epoch.measurement_time.gpst);
    EXPECT_EQ(*epoch.measurement_time.gpst, GnssTime::from_week_tow(2400, 345600250000000LL));
    EXPECT_EQ(epoch.measurement_time.quality, SyncQuality::Approximate);
    EXPECT_EQ(epoch.measurement_time.clock_domain, "rover:rawx_receiver_time");
    EXPECT_FALSE(epoch.receiver_clock_valid.has_value());
    EXPECT_EQ(epoch.receiver_clock_reset, true);
    EXPECT_EQ(result.leap_seconds, 18);
    EXPECT_TRUE(result.leap_seconds_valid);
    EXPECT_EQ(result.receiver_status, 3);
    EXPECT_EQ(result.version, 1);
    ASSERT_EQ(epoch.observations.size(), 1u);
    ASSERT_EQ(result.records.size(), 1u);
    const auto& obs = epoch.observations[0];
    EXPECT_EQ(obs.satellite, (SatelliteId{Constellation::Gps, 12}));
    EXPECT_EQ(obs.signal, SignalId::GpsL1Ca);
    EXPECT_TRUE(obs.has_supported_signal());
    EXPECT_FALSE(obs.frequency_channel.has_value());
    EXPECT_EQ(obs.pseudorange_m.value, 22345678.125);
    EXPECT_EQ(obs.carrier_phase_cycles.value, 117432100.5);
    EXPECT_EQ(obs.doppler_hz.value, -2.5);
    EXPECT_EQ(obs.cn0_dbhz.value, 44.0);
    EXPECT_TRUE(obs.pseudorange_m.usable());
    EXPECT_TRUE(obs.carrier_phase_cycles.usable());
    EXPECT_TRUE(obs.doppler_hz.usable());
    ASSERT_TRUE(obs.pseudorange_m.standard_deviation);
    ASSERT_TRUE(obs.carrier_phase_cycles.standard_deviation);
    ASSERT_TRUE(obs.doppler_hz.standard_deviation);
    EXPECT_NEAR(*obs.pseudorange_m.standard_deviation, 0.08, 1e-15);
    EXPECT_NEAR(*obs.carrier_phase_cycles.standard_deviation, 0.008, 1e-15);
    EXPECT_NEAR(*obs.doppler_hz.standard_deviation, 0.032, 1e-15);
    ASSERT_TRUE(obs.tracking.lock_time_s);
    EXPECT_NEAR(*obs.tracking.lock_time_s, 64.5, 1e-12);
    EXPECT_EQ(obs.tracking.half_cycle_resolved, true);
    EXPECT_EQ(obs.tracking.half_cycle_subtracted, true);
    EXPECT_FALSE(obs.tracking.arc_id.has_value());
    EXPECT_FALSE(obs.tracking.cycle_slip.has_value());
    EXPECT_EQ(obs.source.source_id, "fixture");
    EXPECT_EQ(obs.source.byte_offset, 123u);
    EXPECT_EQ(result.records[0].pseudorange_std_code, 0xa3);
}

/** @brief Verify all catalog signals against documented UBX identifier pairs. */
TEST(Rawx, SignalMapping) {
    struct Case { std::uint8_t system; std::uint8_t signal; SignalId expected; };
    const Case cases[] = {
        {0,0,SignalId::GpsL1Ca}, {0,3,SignalId::GpsL2Cl}, {0,4,SignalId::GpsL2Cm},
        {0,6,SignalId::GpsL5I}, {0,7,SignalId::GpsL5Q},
        {2,0,SignalId::GalileoE1C}, {2,1,SignalId::GalileoE1B},
        {2,3,SignalId::GalileoE5aI}, {2,4,SignalId::GalileoE5aQ},
        {2,5,SignalId::GalileoE5bI}, {2,6,SignalId::GalileoE5bQ},
        {3,0,SignalId::BeidouB1I}, {3,1,SignalId::BeidouB1I},
        {3,4,SignalId::BeidouB3I}, {3,10,SignalId::BeidouB3I},
        {3,5,SignalId::BeidouB1CPilot}, {3,6,SignalId::BeidouB1CData},
        {3,7,SignalId::BeidouB2aPilot}, {3,8,SignalId::BeidouB2aData},
        {5,0,SignalId::QzssL1Ca}, {5,8,SignalId::QzssL5I}, {5,9,SignalId::QzssL5Q},
        {6,0,SignalId::GlonassG1Ca}, {6,2,SignalId::GlonassG2Ca}
    };
    for (const auto& item : cases) {
        auto frame = make_rawx();
        frame.payload[36] = item.system;
        frame.payload[37] = 1;
        frame.payload[38] = item.signal;
        frame.payload[39] = 7;
        const auto result = decode_rawx(frame, "r", "s");
        const auto& obs = result.epoch.observations.front();
        EXPECT_EQ(obs.signal, item.expected);
        EXPECT_TRUE(obs.has_supported_signal());
        EXPECT_EQ(obs.native_signal_id, item.signal);
        EXPECT_EQ(obs.frequency_channel.has_value(), item.system == 6);
    }
}

/** @brief Verify unsupported codes and unknown satellite identities remain traceable. */
TEST(Rawx, UnsupportedIdentitiesAndGlonassChannel) {
    auto frame = make_rawx(5);
    const std::array<std::array<std::uint8_t,4>,5> ids{{
        {{3, 7, 2, 0}}, {{6, 255, 0, 7}}, {{6, 3, 2, 14}},
        {{6, 3, 0, 0}}, {{99, 4, 22, 1}}
    }};
    for (std::size_t i = 0; i < ids.size(); ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            frame.payload[36 + 32 * i + j] = ids[i][j];
        }
    }
    const auto result = decode_rawx(frame, "r", "s");
    const auto& obs = result.epoch.observations;
    ASSERT_EQ(obs.size(), 5u);
    EXPECT_EQ(obs[0].signal, SignalId::Unknown);
    EXPECT_FALSE(obs[0].has_supported_signal());
    EXPECT_FALSE(obs[1].satellite.valid());
    EXPECT_EQ(result.records[1].sv_id, 255);
    EXPECT_EQ(obs[2].frequency_channel, 7);
    EXPECT_FALSE(obs[2].has_supported_signal());
    EXPECT_EQ(obs[3].frequency_channel, -7);
    EXPECT_TRUE(obs[3].has_supported_signal());
    EXPECT_EQ(obs[4].satellite.constellation, Constellation::Unknown);
    EXPECT_EQ(result.records[4].gnss_id, 99);
    EXPECT_EQ(result.records[4].signal_id, 22);
}

/** @brief Verify flags do not erase raw measurements or conflate phase and Doppler validity. */
TEST(Rawx, InvalidMeasurementsAndHalfCycle) {
    auto frame = make_rawx(2);
    frame.payload[46] = 0;
    frame.payload[44] = 0xff;
    put_double(frame, 48, std::numeric_limits<double>::quiet_NaN());
    put(frame, 64, 0x7f800000, 4);
    frame.payload[76] = 0;
    frame.payload[78] = 3;
    const auto result = decode_rawx(frame, "r", "s");
    const auto& a = result.epoch.observations[0];
    const auto& b = result.epoch.observations[1];
    EXPECT_EQ(a.pseudorange_m.status, MeasurementStatus::Invalid);
    EXPECT_EQ(a.pseudorange_m.value, 22345678.125);
    EXPECT_EQ(a.carrier_phase_cycles.status, MeasurementStatus::Invalid);
    EXPECT_FALSE(a.carrier_phase_cycles.standard_deviation.has_value());
    EXPECT_TRUE(a.doppler_hz.usable());
    EXPECT_EQ(a.tracking.half_cycle_resolved, false);
    EXPECT_EQ(a.tracking.half_cycle_subtracted, false);
    EXPECT_FALSE(b.pseudorange_m.usable());
    EXPECT_FALSE(b.doppler_hz.usable());
    EXPECT_TRUE(b.carrier_phase_cycles.usable());
    EXPECT_FALSE(b.carrier_phase_cycles.has_valid_stddev());
}

/** @brief Verify receiver time uncertainty and malformed native timestamps remain explicit. */
TEST(Rawx, TimePolicy) {
    auto frame = make_rawx(0);
    frame.payload[12] = 0;
    auto result = decode_rawx(frame, "r", "s");
    EXPECT_FALSE(result.leap_seconds_valid);
    EXPECT_EQ(result.epoch.receiver_clock_reset, false);
    EXPECT_FALSE(result.epoch.receiver_clock_valid.has_value());
    EXPECT_EQ(result.epoch.measurement_time.quality, SyncQuality::Approximate);
    for (const double tow : {-1.0, 604800.0, std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}) {
        put_double(frame, 0, tow);
        result = decode_rawx(frame, "r", "s");
        EXPECT_FALSE(result.epoch.measurement_time.resolved());
        EXPECT_TRUE(result.epoch.native_tow_s.has_value());
    }
    put_double(frame, 0, 0.0);
    put(frame, 8, 0, 2);
    EXPECT_FALSE(decode_rawx(frame, "r", "s").epoch.measurement_time.resolved());
    put(frame, 8, 65535, 2);
    EXPECT_FALSE(decode_rawx(frame, "r", "s").epoch.measurement_time.resolved());
    put(frame, 8, 2400, 2);
    put_double(frame, 0, std::nextafter(604800.0, 0.0));
    result = decode_rawx(frame, "r", "s");
    ASSERT_TRUE(result.epoch.measurement_time.gpst);
    EXPECT_EQ(*result.epoch.measurement_time.gpst, GnssTime::from_week_tow(2401, 0));
}

/** @brief Verify malformed headers, lengths and unsupported versions fail explicitly. */
TEST(Rawx, RejectMalformedMessages) {
    auto frame = make_rawx();
    frame.id.message_id = 0x14;
    EXPECT_FALSE(is_rawx(frame));
    EXPECT_THROW(static_cast<void>(decode_rawx(frame, "r", "s")), std::invalid_argument);
    frame = make_rawx();
    frame.payload[13] = 0;
    EXPECT_THROW(static_cast<void>(decode_rawx(frame, "r", "s")), std::invalid_argument);
    frame = make_rawx();
    frame.payload.pop_back();
    EXPECT_THROW(static_cast<void>(decode_rawx(frame, "r", "s")), std::invalid_argument);
    frame.payload.resize(15);
    EXPECT_THROW(static_cast<void>(decode_rawx(frame, "r", "s")), std::invalid_argument);
    frame = make_rawx();
    frame.payload.push_back(0);
    EXPECT_THROW(static_cast<void>(decode_rawx(frame, "r", "s")), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(decode_rawx(make_rawx(), "", "s")), std::invalid_argument);
}

/** @brief Verify empty epochs and maximum measurement count are representable. */
TEST(Rawx, EmptyAndMaximumEpoch) {
    const auto empty = decode_rawx(make_rawx(0), "r", "s");
    EXPECT_TRUE(empty.epoch.observations.empty());
    EXPECT_TRUE(empty.records.empty());
    const auto full = decode_rawx(make_rawx(255), "r", "s");
    EXPECT_EQ(full.epoch.observations.size(), 255u);
    EXPECT_EQ(full.records.size(), 255u);
}

}
}
