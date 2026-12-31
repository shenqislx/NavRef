#include "navref/io/rtcm_reader.hpp"

#include <gtest/gtest.h>

#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace navref::io {
namespace {

using Bytes = std::vector<std::uint8_t>;

static_assert(!std::is_copy_constructible_v<RtcmReader>);
static_assert(!std::is_copy_assignable_v<RtcmReader>);
static_assert(!std::is_move_constructible_v<RtcmReader>);
static_assert(!std::is_move_assignable_v<RtcmReader>);

/**
 * @brief Convert raw bytes to a binary input stream.
 * @param bytes Test data.
 * @return Input stream owning the bytes.
 */
std::istringstream make_stream(const Bytes& bytes) {
    return std::istringstream(std::string(bytes.begin(), bytes.end()), std::ios::binary);
}

/**
 * @brief Append a CRC-24Q trailer to a header-plus-payload prefix.
 * @param frame Frame bytes without CRC.
 * @return Complete RTCM3 frame.
 */
Bytes with_crc(Bytes frame) {
    const auto crc = crc24q(frame.data(), frame.size());
    frame.push_back(static_cast<std::uint8_t>((crc >> 16) & 0xffu));
    frame.push_back(static_cast<std::uint8_t>((crc >> 8) & 0xffu));
    frame.push_back(static_cast<std::uint8_t>(crc & 0xffu));
    return frame;
}

/**
 * @brief Build a synthetic RTCM3 frame.
 * @param payload Message payload.
 * @return Encoded frame.
 */
Bytes make_frame(const Bytes& payload) {
    Bytes frame{0xd3, static_cast<std::uint8_t>((payload.size() >> 8) & 0x03u),
                static_cast<std::uint8_t>(payload.size() & 0xffu)};
    frame.insert(frame.end(), payload.begin(), payload.end());
    return with_crc(std::move(frame));
}

/**
 * @brief Verify the published CRC-24Q check value.
 */
TEST(RtcmReader, Crc24qKnownVector) {
    const std::string text = "123456789";
    EXPECT_EQ(crc24q(reinterpret_cast<const std::uint8_t*>(text.data()), text.size()),
              0xcde703u);
}

/**
 * @brief Recover a valid frame after discarded leading bytes.
 */
TEST(RtcmReader, KnownFrameAndOffset) {
    auto frame = make_frame({0x3e, 0xd0, 0x00});
    Bytes bytes{0x00, 0x11};
    const auto offset = bytes.size();
    bytes.insert(bytes.end(), frame.begin(), frame.end());
    auto stream = make_stream(bytes);
    RtcmReader reader(stream);
    const auto decoded = reader.next();
    ASSERT_TRUE(decoded);
    EXPECT_EQ(decoded->byte_offset, offset);
    EXPECT_EQ(decoded->message_type, 1005);
    EXPECT_EQ(decoded->payload, (Bytes{0x3e, 0xd0, 0x00}));
    EXPECT_FALSE(reader.next());
    EXPECT_EQ(reader.stats().valid_frames, 1u);
    EXPECT_EQ(reader.stats().discarded_bytes, 2u);
}

/**
 * @brief Keep mixed NMEA sentences and RTCM frames in wire order.
 */
TEST(RtcmReader, MixedNmeaAndRtcm) {
    const std::string nmea = "$GNRMC,235912.00,A,3109.65980308,N,12132.97039480,E,"
                             "0.000,29.8,291226,6.5,W,M,S*71\r\n";
    auto frame = make_frame({0x3e, 0xd0});
    Bytes bytes(nmea.begin(), nmea.end());
    bytes.insert(bytes.end(), frame.begin(), frame.end());
    auto stream = make_stream(bytes);
    RtcmReader reader(stream);
    const auto first = reader.next_record();
    ASSERT_TRUE(first);
    ASSERT_TRUE(std::holds_alternative<NmeaSentence>(*first));
    EXPECT_EQ(std::get<NmeaSentence>(*first).text, nmea);
    const auto second = reader.next_record();
    ASSERT_TRUE(second);
    ASSERT_TRUE(std::holds_alternative<RtcmFrame>(*second));
    EXPECT_EQ(std::get<RtcmFrame>(*second).message_type, 1005);
    EXPECT_EQ(reader.stats().valid_nmea_sentences, 1u);
    EXPECT_EQ(reader.stats().valid_frames, 1u);
}

/**
 * @brief Reject a CRC failure and resynchronize on the following valid frame.
 */
TEST(RtcmReader, ChecksumFailureResync) {
    auto bad = make_frame({0x3e, 0xd0, 0x01});
    bad.back() ^= 0xffu;
    auto good = make_frame({0x3e, 0xd0, 0x02});
    Bytes bytes = bad;
    bytes.insert(bytes.end(), good.begin(), good.end());
    auto stream = make_stream(bytes);
    RtcmReader reader(stream);
    const auto decoded = reader.next();
    ASSERT_TRUE(decoded);
    EXPECT_EQ(decoded->payload, (Bytes{0x3e, 0xd0, 0x02}));
    EXPECT_GE(reader.stats().checksum_failures, 1u);
    EXPECT_EQ(reader.stats().valid_frames, 1u);
}

/**
 * @brief Count a truncated trailing candidate without emitting a frame.
 */
TEST(RtcmReader, TruncatedCandidate) {
    auto frame = make_frame({0x3e, 0xd0, 0x03, 0x04});
    frame.pop_back();
    auto stream = make_stream(frame);
    RtcmReader reader(stream);
    EXPECT_FALSE(reader.next());
    EXPECT_GE(reader.stats().truncated_candidates, 1u);
    EXPECT_EQ(reader.stats().valid_frames, 0u);
}

/**
 * @brief Reject a non-zero reserved length prefix and continue scanning.
 */
/**
 * @brief Recover a valid frame that begins after more than one refill chunk.
 */
TEST(RtcmReader, ChunkedLookaheadFindsLaterFrame) {
    auto frame = make_frame({0x3e, 0xd0, 0x07});
    Bytes bytes(70000, 0x00);
    const auto offset = bytes.size();
    bytes.insert(bytes.end(), frame.begin(), frame.end());
    auto stream = make_stream(bytes);
    RtcmReader reader(stream);
    const auto decoded = reader.next();
    ASSERT_TRUE(decoded);
    EXPECT_EQ(decoded->byte_offset, offset);
    EXPECT_EQ(decoded->payload.back(), 0x07);
    EXPECT_EQ(reader.stats().bytes_read, bytes.size());
}

TEST(RtcmReader, ReservedBitsRejected) {
    auto frame = make_frame({0x3e, 0xd0});
    frame[1] |= 0x40u;
    auto good = make_frame({0x3e, 0xd0, 0x05});
    Bytes bytes = frame;
    bytes.insert(bytes.end(), good.begin(), good.end());
    auto stream = make_stream(bytes);
    RtcmReader reader(stream);
    const auto decoded = reader.next();
    ASSERT_TRUE(decoded);
    EXPECT_EQ(decoded->payload.back(), 0x05);
}

}

}
