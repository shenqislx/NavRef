#include "navref/io/rtcm_protocol.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace navref::io {
namespace {

using Bytes = std::vector<std::uint8_t>;

class BitWriter {
public:
    void u(std::uint64_t value, int width) {
        for (int i = width - 1; i >= 0; --i) {
            bits_.push_back(static_cast<std::uint8_t>((value >> i) & 1u));
        }
    }

    void i(std::int64_t value, int width) {
        const auto mask = (width == 64) ? ~std::uint64_t{0}
                                        : ((std::uint64_t{1} << width) - 1u);
        u(static_cast<std::uint64_t>(value) & mask, width);
    }

    [[nodiscard]] Bytes payload() const {
        Bytes out((bits_.size() + 7) / 8, 0);
        for (std::size_t i = 0; i < bits_.size(); ++i) {
            if (bits_[i] != 0) {
                out[i / 8] |= static_cast<std::uint8_t>(1u << (7 - (i % 8)));
            }
        }
        return out;
    }

private:
    std::vector<std::uint8_t> bits_;
};

/**
 * @brief Build a CRC-valid frame around a payload.
 * @param payload Message payload.
 * @return Frame with type, offset and payload.
 */
RtcmFrame make_frame(const Bytes& payload) {
    RtcmFrame frame;
    frame.payload = payload;
    frame.message_type = static_cast<std::uint16_t>((payload[0] << 4) | (payload[1] >> 4));
    frame.byte_offset = 12;
    return frame;
}

/**
 * @brief Encode one GPS MSM7 cell for decoder tests.
 * @param fine_pr Fine pseudorange integer.
 * @param multiple Multiple-message bit.
 * @return MSM7 payload.
 */
Bytes gps_msm7(std::int32_t fine_pr = 10000, bool multiple = false,
               std::uint32_t tow_ms = 345000000) {
    BitWriter bits;
    bits.u(1077, 12);
    bits.u(42, 12);
    bits.u(tow_ms, 30);
    bits.u(multiple ? 1 : 0, 1);
    bits.u(0, 3);
    bits.u(0, 7);
    bits.u(0, 2);
    bits.u(0, 2);
    bits.u(0, 1);
    bits.u(0, 3);
    for (int i = 1; i <= 64; ++i) {
        bits.u(i == 3 ? 1 : 0, 1);
    }
    for (int i = 1; i <= 32; ++i) {
        bits.u(i == 2 ? 1 : 0, 1);
    }
    bits.u(1, 1);
    bits.u(70, 8);
    bits.u(0, 4);
    bits.u(512, 10);
    bits.i(-400, 14);
    bits.i(fine_pr, 20);
    bits.i(200000, 24);
    bits.u(100, 10);
    bits.u(0, 1);
    bits.u(720, 10);
    bits.i(100, 15);
    return bits.payload();
}

/**
 * @brief Decode the published MT1005 example with a negative ECEF X.
 */
TEST(RtcmMsm, Station1005PublishedVector) {
    const Bytes payload{0x3e, 0xd0, 0x2a, 0x03, 0xb9, 0xb6, 0xac, 0xad, 0x2e, 0x8a,
                        0x03, 0x00, 0x04, 0x2e, 0x08, 0xf6, 0xc7, 0x61, 0x01};
    const auto station = decode_rtcm_station(make_frame(payload), "fixture");
    EXPECT_EQ(station.message_type, 1005);
    EXPECT_EQ(station.station_id, 42);
    EXPECT_NEAR(station.arp_ecef_m[0], -2700000.1234, 1e-9);
    EXPECT_NEAR(station.arp_ecef_m[1], 4300000.5678, 1e-9);
    EXPECT_NEAR(station.arp_ecef_m[2], 3850000.0001, 1e-9);
    EXPECT_FALSE(station.antenna_height_m);
}

/**
 * @brief Decode MT1006 antenna height without changing ARP coordinates.
 */
TEST(RtcmMsm, Station1006KeepsHeightSeparate) {
    const Bytes payload{0x3e, 0xe0, 0x2a, 0x03, 0xb9, 0xb6, 0xac, 0xad, 0x2e, 0x8a,
                        0x03, 0x00, 0x04, 0x2e, 0x08, 0xf6, 0xc7, 0x61, 0x01, 0x3b, 0x6a};
    const auto station = decode_rtcm_station(make_frame(payload), "fixture");
    EXPECT_EQ(station.message_type, 1006);
    EXPECT_NEAR(station.arp_ecef_m[0], -2700000.1234, 1e-9);
    ASSERT_TRUE(station.antenna_height_m);
    EXPECT_NEAR(*station.antenna_height_m, 1.5210, 1e-9);
}

/**
 * @brief Convert MSM7 GPS L1 C/A fields into metres, cycles, hertz and CNR.
 */
TEST(RtcmMsm, GpsL1UnitsAndWeekHint) {
    RtcmTimeHint hint;
    hint.gps_week = 2451;
    const auto result = decode_rtcm_msm7(make_frame(gps_msm7()), "base", "fixture", hint);
    ASSERT_EQ(result.epoch.observations.size(), 1u);
    const auto& obs = result.epoch.observations.front();
    EXPECT_EQ(obs.satellite.constellation, Constellation::Gps);
    EXPECT_EQ(obs.satellite.number, 3);
    EXPECT_EQ(obs.signal, SignalId::GpsL1Ca);
    const double range_ms = kSpeedOfLightMps * 0.001;
    const double pr = (70.5 + 10000.0 * std::ldexp(1.0, -29)) * range_ms;
    const double phase_m = (70.5 + 200000.0 * std::ldexp(1.0, -31)) * range_ms;
    const double wavelength = kSpeedOfLightMps / 1575420000.0;
    ASSERT_TRUE(obs.pseudorange_m.usable());
    EXPECT_NEAR(*obs.pseudorange_m.value, pr, 1e-6);
    ASSERT_TRUE(obs.carrier_phase_cycles.usable());
    EXPECT_NEAR(*obs.carrier_phase_cycles.value, phase_m / wavelength, 1e-6);
    ASSERT_TRUE(obs.doppler_hz.usable());
    EXPECT_NEAR(*obs.doppler_hz.value, -(-399.9900) / wavelength, 1e-6);
    ASSERT_TRUE(obs.cn0_dbhz.usable());
    EXPECT_NEAR(*obs.cn0_dbhz.value, 45.0, 1e-9);
    ASSERT_TRUE(obs.tracking.lock_time_s);
    EXPECT_NEAR(*obs.tracking.lock_time_s, 0.144, 1e-12);
    EXPECT_EQ(result.epoch.measurement_time.quality, SyncQuality::Approximate);
    ASSERT_TRUE(result.epoch.measurement_time.gpst);
    EXPECT_EQ(*result.epoch.native_gps_week, 2451);
}

/**
 * @brief Keep an invalid fine pseudorange missing rather than zero.
 */
TEST(RtcmMsm, InvalidPseudorangeStaysMissing) {
    const auto result = decode_rtcm_msm7(make_frame(gps_msm7(-524288)), "base", "fixture");
    ASSERT_EQ(result.epoch.observations.size(), 1u);
    EXPECT_EQ(result.epoch.observations.front().pseudorange_m.status,
              MeasurementStatus::Missing);
    EXPECT_FALSE(result.epoch.observations.front().pseudorange_m.value);
}

/**
 * @brief Leave MSM time unresolved when no unique week hint is supplied.
 */
TEST(RtcmMsm, MissingWeekStaysUnresolved) {
    const auto result = decode_rtcm_msm7(make_frame(gps_msm7()), "base", "fixture");
    EXPECT_EQ(result.epoch.measurement_time.quality, SyncQuality::Unresolved);
    EXPECT_FALSE(result.epoch.measurement_time.gpst);
    EXPECT_FALSE(result.epoch.native_tow_s);
    EXPECT_EQ(result.native_epoch_ms, 345000000u);
}

/**
 * @brief Preserve an uncatalogued GPS L2W signal as Unknown with native ID.
 */
TEST(RtcmMsm, UnknownGpsL2WKeepsNativeId) {
    BitWriter bits;
    bits.u(1077, 12);
    bits.u(1, 12);
    bits.u(1000, 30);
    bits.u(0, 1);
    bits.u(0, 3);
    bits.u(0, 7);
    bits.u(0, 2);
    bits.u(0, 2);
    bits.u(0, 1);
    bits.u(0, 3);
    for (int i = 1; i <= 64; ++i) {
        bits.u(i == 1 ? 1 : 0, 1);
    }
    for (int i = 1; i <= 32; ++i) {
        bits.u(i == 10 ? 1 : 0, 1);
    }
    bits.u(1, 1);
    bits.u(80, 8);
    bits.u(0, 4);
    bits.u(0, 10);
    bits.i(0, 14);
    bits.i(0, 20);
    bits.i(0, 24);
    bits.u(10, 10);
    bits.u(0, 1);
    bits.u(640, 10);
    bits.i(0, 15);
    const auto result = decode_rtcm_msm7(make_frame(bits.payload()), "base", "fixture");
    ASSERT_EQ(result.epoch.observations.size(), 1u);
    EXPECT_EQ(result.epoch.observations.front().signal, SignalId::Unknown);
    EXPECT_EQ(result.epoch.observations.front().native_signal_id, 10u);
    EXPECT_TRUE(result.epoch.observations.front().carrier_phase_cycles.usable());
}

/**
 * @brief Concatenate two BeiDou MSM7 fragments that share an epoch.
 */
TEST(RtcmMsm, BeidouMultiMessageAssembly) {
    auto make_bds = [](int sat, bool multiple) {
        BitWriter bits;
        bits.u(1127, 12);
        bits.u(7, 12);
        bits.u(1000, 30);
        bits.u(multiple ? 1 : 0, 1);
        bits.u(0, 3);
        bits.u(0, 7);
        bits.u(0, 2);
        bits.u(0, 2);
        bits.u(0, 1);
        bits.u(0, 3);
        for (int i = 1; i <= 64; ++i) {
            bits.u(i == sat ? 1 : 0, 1);
        }
        for (int i = 1; i <= 32; ++i) {
            bits.u(i == 2 ? 1 : 0, 1);
        }
        bits.u(1, 1);
        bits.u(75, 8);
        bits.u(0, 4);
        bits.u(0, 10);
        bits.i(10, 14);
        bits.i(0, 20);
        bits.i(0, 24);
        bits.u(20, 10);
        bits.u(0, 1);
        bits.u(600, 10);
        bits.i(0, 15);
        return bits.payload();
    };
    RtcmTimeHint hint;
    hint.gps_week = 2451;
    MsmEpochAssembler assembler;
    const auto first =
        decode_rtcm_msm7(make_frame(make_bds(8, true)), "base", "fixture", hint);
    EXPECT_TRUE(assembler.push(first).empty());
    const auto second =
        decode_rtcm_msm7(make_frame(make_bds(9, false)), "base", "fixture", hint);
    const auto assembled = assembler.push(second);
    ASSERT_EQ(assembled.size(), 1u);
    ASSERT_EQ(assembled.front().epoch.observations.size(), 2u);
    EXPECT_EQ(assembled.front().epoch.observations[0].satellite.number, 8);
    EXPECT_EQ(assembled.front().epoch.observations[1].satellite.number, 9);
    EXPECT_EQ(assembled.front().epoch.observations[0].signal, SignalId::BeidouB1I);
    ASSERT_TRUE(assembled.front().epoch.native_tow_s);
    EXPECT_NEAR(*assembled.front().epoch.native_tow_s, 15.0, 1e-12);
}

/**
 * @brief Map Galileo MSM signal 23 to E5aQ rather than E5 AltBOC.
 */
TEST(RtcmMsm, GalileoE5aQUsesMsmSignal23) {
    BitWriter bits;
    bits.u(1097, 12);
    bits.u(1, 12);
    bits.u(259170000, 30);
    bits.u(0, 1);
    bits.u(0, 3);
    bits.u(0, 7);
    bits.u(0, 2);
    bits.u(0, 2);
    bits.u(0, 1);
    bits.u(0, 3);
    for (int i = 1; i <= 64; ++i) {
        bits.u(i == 11 ? 1 : 0, 1);
    }
    for (int i = 1; i <= 32; ++i) {
        bits.u(i == 23 ? 1 : 0, 1);
    }
    bits.u(1, 1);
    bits.u(80, 8);
    bits.u(0, 4);
    bits.u(0, 10);
    bits.i(0, 14);
    bits.i(0, 20);
    bits.i(0, 24);
    bits.u(10, 10);
    bits.u(0, 1);
    bits.u(640, 10);
    bits.i(0, 15);
    const auto result = decode_rtcm_msm7(make_frame(bits.payload()), "base", "fixture");
    ASSERT_EQ(result.epoch.observations.size(), 1u);
    EXPECT_EQ(result.epoch.observations.front().signal, SignalId::GalileoE5aQ);
    EXPECT_EQ(result.epoch.observations.front().native_signal_id, 23u);
}

/**
 * @brief Close a GPS MSM epoch when DF393 stays set until the next epoch.
 */
TEST(RtcmMsm, MultipleBitHeldUntilNextEpoch) {
    RtcmTimeHint hint;
    hint.gps_week = 2451;
    MsmEpochAssembler assembler;
    auto first = decode_rtcm_msm7(make_frame(gps_msm7(10000, true, 259170000)),
                                  "base", "fixture", hint);
    EXPECT_TRUE(assembler.push(std::move(first)).empty());
    auto second = decode_rtcm_msm7(make_frame(gps_msm7(10000, true, 259171000)),
                                   "base", "fixture", hint);
    const auto closed = assembler.push(std::move(second));
    ASSERT_EQ(closed.size(), 1u);
    EXPECT_EQ(closed.front().native_epoch_ms, 259170000u);
    const auto flushed = assembler.flush();
    ASSERT_TRUE(flushed);
    EXPECT_EQ(flushed->native_epoch_ms, 259171000u);
}

/**
 * @brief Apply an NMEA RMC date only when the century year is already known.
 */
TEST(RtcmMsm, NmeaDateRequiresCentury) {
    NmeaSentence sentence;
    sentence.text = "$GNRMC,235912.00,A,3109.65980308,N,12132.97039480,E,"
                    "0.000,29.8,291226,6.5,W,M,S*71\r\n";
    RtcmTimeHint hint;
    EXPECT_FALSE(apply_nmea_rmc_date(sentence, hint));
    hint.utc_year = 2026;
    hint.gps_minus_utc_s = 18;
    ASSERT_TRUE(apply_nmea_rmc_date(sentence, hint));
    EXPECT_EQ(*hint.utc_month, 12);
    EXPECT_EQ(*hint.utc_day, 29);
    const auto result =
        decode_rtcm_msm7(make_frame(gps_msm7(10000, false, 259170000)), "base", "fixture", hint);
    ASSERT_TRUE(result.epoch.native_gps_week);
    EXPECT_EQ(*result.epoch.native_gps_week, 2451);
}

/**
 * @brief Build a checksum-valid NMEA sentence from a payload without '$' or '*'.
 * @param body Sentence body.
 * @return Complete sentence with CRLF.
 */
std::string nmea_sentence(const std::string& body) {
    unsigned checksum = 0;
    for (unsigned char ch : body) {
        checksum ^= ch;
    }
    constexpr char hex[] = "0123456789ABCDEF";
    std::string text = "$" + body + "*";
    text.push_back(hex[(checksum >> 4) & 0x0f]);
    text.push_back(hex[checksum & 0x0f]);
    text += "\r\n";
    return text;
}

/**
 * @brief Encode a one-cell BeiDou MSM7 message.
 * @param tow_ms Native BDT milliseconds of week.
 * @return MSM7 payload.
 */
Bytes beidou_msm7(std::uint32_t tow_ms) {
    BitWriter bits;
    bits.u(1127, 12);
    bits.u(1, 12);
    bits.u(tow_ms, 30);
    bits.u(0, 1);
    bits.u(0, 3);
    bits.u(0, 7);
    bits.u(0, 2);
    bits.u(0, 2);
    bits.u(0, 1);
    bits.u(0, 3);
    for (int i = 1; i <= 64; ++i) {
        bits.u(i == 8 ? 1 : 0, 1);
    }
    for (int i = 1; i <= 32; ++i) {
        bits.u(i == 2 ? 1 : 0, 1);
    }
    bits.u(1, 1);
    bits.u(75, 8);
    bits.u(0, 4);
    bits.u(0, 10);
    bits.i(0, 14);
    bits.i(0, 20);
    bits.i(0, 24);
    bits.u(10, 10);
    bits.u(0, 1);
    bits.u(640, 10);
    bits.i(0, 15);
    return bits.payload();
}

/**
 * @brief Encode a one-cell GLONASS MSM7 message.
 * @param day_of_week GLONASS day of week.
 * @param tod_ms GLONASS milliseconds of day.
 * @return MSM7 payload.
 */
Bytes glonass_msm7(std::uint8_t day_of_week, std::uint32_t tod_ms) {
    BitWriter bits;
    bits.u(1087, 12);
    bits.u(1, 12);
    bits.u(day_of_week, 3);
    bits.u(tod_ms, 27);
    bits.u(0, 1);
    bits.u(0, 3);
    bits.u(0, 7);
    bits.u(0, 2);
    bits.u(0, 2);
    bits.u(0, 1);
    bits.u(0, 3);
    for (int i = 1; i <= 64; ++i) {
        bits.u(i == 5 ? 1 : 0, 1);
    }
    for (int i = 1; i <= 32; ++i) {
        bits.u(i == 2 ? 1 : 0, 1);
    }
    bits.u(1, 1);
    bits.u(80, 8);
    bits.u(7, 4);
    bits.u(0, 10);
    bits.i(0, 14);
    bits.i(0, 20);
    bits.i(0, 24);
    bits.u(10, 10);
    bits.u(0, 1);
    bits.u(640, 10);
    bits.i(0, 15);
    return bits.payload();
}

/**
 * @brief Keep BeiDou week carry from being applied twice under a date hint.
 */
TEST(RtcmMsm, BeidouWeekWrapDateHintDoesNotDoubleCarry) {
    RtcmTimeHint date_hint;
    date_hint.utc_year = 2026;
    date_hint.utc_month = 12;
    date_hint.utc_day = 26;
    date_hint.gps_minus_utc_s = 18;
    const auto dated =
        decode_rtcm_msm7(make_frame(beidou_msm7(604786000)), "base", "fixture", date_hint);
    ASSERT_TRUE(dated.epoch.native_gps_week);
    EXPECT_EQ(*dated.epoch.native_gps_week, 2451);
    ASSERT_TRUE(dated.epoch.native_tow_s);
    EXPECT_NEAR(*dated.epoch.native_tow_s, 0.0, 1e-12);

    RtcmTimeHint week_hint;
    week_hint.gps_week = 2450;
    const auto dated_week =
        decode_rtcm_msm7(make_frame(beidou_msm7(604786000)), "base", "fixture", week_hint);
    ASSERT_TRUE(dated_week.epoch.native_gps_week);
    EXPECT_EQ(*dated_week.epoch.native_gps_week, 2451);
}

/**
 * @brief Leave unresolved BeiDou native time out of native_tow_s.
 */
TEST(RtcmMsm, UnresolvedBeidouKeepsNativeEpochOnly) {
    const auto result = decode_rtcm_msm7(make_frame(beidou_msm7(259156000)), "base", "fixture");
    EXPECT_EQ(result.native_epoch_ms, 259156000u);
    EXPECT_FALSE(result.epoch.native_tow_s);
    EXPECT_EQ(result.epoch.measurement_time.quality, SyncQuality::Unresolved);
}

/**
 * @brief Roll the century year when an RMC date crosses New Year.
 */
TEST(RtcmMsm, NmeaDateRollsCenturyYear) {
    NmeaSentence sentence;
    sentence.text = nmea_sentence("GNRMC,000000.00,A,3109.65980308,N,12132.97039480,E,"
                                  "0.000,29.8,010127,6.5,W,M,S");
    RtcmTimeHint hint;
    hint.utc_year = 2026;
    hint.utc_month = 12;
    hint.utc_day = 31;
    hint.gps_minus_utc_s = 18;
    ASSERT_TRUE(apply_nmea_rmc_date(sentence, hint));
    EXPECT_EQ(*hint.utc_year, 2027);
    EXPECT_EQ(*hint.utc_month, 1);
    EXPECT_EQ(*hint.utc_day, 1);
}

/**
 * @brief Convert a GLONASS MSM day and time-of-day into GPST.
 */
TEST(RtcmMsm, GlonassDayTimeConvertsToGpst) {
    RtcmTimeHint hint;
    hint.utc_year = 2026;
    hint.utc_month = 12;
    hint.utc_day = 29;
    hint.gps_minus_utc_s = 18;
    const auto result =
        decode_rtcm_msm7(make_frame(glonass_msm7(3, 10752000)), "base", "fixture", hint);
    ASSERT_TRUE(result.epoch.native_gps_week);
    EXPECT_EQ(*result.epoch.native_gps_week, 2451);
    ASSERT_TRUE(result.epoch.native_tow_s);
    EXPECT_NEAR(*result.epoch.native_tow_s, 259170.0, 1e-9);
    EXPECT_EQ(result.native_epoch_ms, 10752000u);
}

}

}
