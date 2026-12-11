#include "navref/io/ubx_reader.hpp"
#include "navref/io/ubx_payload.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace navref::io {
namespace {

using Bytes = std::vector<std::uint8_t>;

static_assert(!std::is_copy_constructible_v<UbxReader>);
static_assert(!std::is_copy_assignable_v<UbxReader>);
static_assert(!std::is_move_constructible_v<UbxReader>);
static_assert(!std::is_move_assignable_v<UbxReader>);

/**
 * @brief Construct a synthetic UBX frame with independently calculated checksum.
 * @param cls Message class.
 * @param id Message ID.
 * @param payload Raw payload.
 * @return Encoded frame.
 */
Bytes make_frame(std::uint8_t cls, std::uint8_t id, const Bytes& payload) {
    Bytes bytes{0xb5, 0x62, cls, id, static_cast<std::uint8_t>(payload.size() & 255),
                static_cast<std::uint8_t>(payload.size() >> 8)};
    bytes.insert(bytes.end(), payload.begin(), payload.end());
    unsigned a = 0;
    unsigned b = 0;
    for (auto it = bytes.begin() + 2; it != bytes.end(); ++it) {
        a = (a + *it) % 256;
        b = (b + a) % 256;
    }
    bytes.push_back(static_cast<std::uint8_t>(a));
    bytes.push_back(static_cast<std::uint8_t>(b));
    return bytes;
}

/**
 * @brief Convert raw bytes to a binary input stream for parser tests.
 * @param bytes Test data.
 * @return Input stream owning the bytes.
 */
std::istringstream make_stream(const Bytes& bytes) {
    return std::istringstream(std::string(bytes.begin(), bytes.end()), std::ios::binary);
}

/**
 * @brief Verify independently specified ACK-ACK bytes and exact offsets.
 */
TEST(UbxReader, KnownFrameAndOffset) {
    auto stream = make_stream({0x00, 0xb5, 0xb5, 0x62, 0x05, 0x01, 0x02, 0x00,
                               0x06, 0x01, 0x0f, 0x38});
    UbxReader reader(stream);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    EXPECT_EQ(frame->byte_offset, 2u);
    EXPECT_EQ(frame->id.message_class, 5);
    EXPECT_EQ(frame->id.message_id, 1);
    EXPECT_EQ(frame->payload, (Bytes{6, 1}));
    EXPECT_FALSE(reader.next());
    EXPECT_EQ(reader.stats().valid_frames, 1u);
    EXPECT_EQ(reader.stats().discarded_bytes, 2u);
    EXPECT_EQ(reader.stats().bytes_read, 12u);
}

/**
 * @brief Verify valid frames keep embedded sync bytes, empty payloads and unknown IDs.
 */
TEST(UbxReader, BackToBackAndEmbeddedPreamble) {
    auto bytes = make_frame(0xff, 0xfe, {0xb5, 0x62, 0x00});
    const auto second_offset = bytes.size();
    const auto second = make_frame(0x01, 0x07, {});
    bytes.insert(bytes.end(), second.begin(), second.end());
    auto stream = make_stream(bytes);
    UbxReader reader(stream);
    const auto first = reader.next();
    ASSERT_TRUE(first);
    EXPECT_EQ(first->payload, (Bytes{0xb5, 0x62, 0}));
    EXPECT_EQ(first->id.message_class, 0xff);
    const auto next = reader.next();
    ASSERT_TRUE(next);
    EXPECT_EQ(next->byte_offset, second_offset);
    EXPECT_TRUE(next->payload.empty());
    EXPECT_FALSE(reader.next());
    EXPECT_EQ(reader.stats().discarded_bytes, 0u);
}

/**
 * @brief Verify checksum failure does not discard a subsequent valid frame.
 */
TEST(UbxReader, ChecksumFailureRecovery) {
    auto bytes = make_frame(1, 2, {3, 4});
    bytes.back() ^= 1;
    const auto offset = bytes.size();
    const auto good = make_frame(2, 0x15, {7, 8});
    bytes.insert(bytes.end(), good.begin(), good.end());
    auto stream = make_stream(bytes);
    UbxReader reader(stream);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    EXPECT_EQ(frame->byte_offset, offset);
    EXPECT_EQ(frame->id.message_id, 0x15);
    EXPECT_EQ(reader.stats().checksum_failures, 1u);
    EXPECT_FALSE(reader.next());
    EXPECT_EQ(reader.stats().discarded_bytes, offset);
}

/**
 * @brief Verify recovery from a corrupted length that reaches end of stream.
 */
TEST(UbxReader, CorruptLengthRecoversBufferedFrame) {
    Bytes bytes{0xb5, 0x62, 0x01, 0x02, 0xff, 0xff};
    const auto good = make_frame(2, 0x15, {9});
    bytes.insert(bytes.end(), good.begin(), good.end());
    auto stream = make_stream(bytes);
    UbxReader reader(stream);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    EXPECT_EQ(frame->byte_offset, 6u);
    EXPECT_EQ(frame->payload, (Bytes{9}));
    EXPECT_EQ(reader.stats().truncated_candidates, 1u);
    EXPECT_FALSE(reader.next());
}

/**
 * @brief Verify a configurable payload cap rejects oversized candidates.
 */
TEST(UbxReader, OversizedCandidate) {
    Bytes bytes{0xb5, 0x62, 1, 2, 0x10, 0};
    const auto good = make_frame(1, 7, {});
    bytes.insert(bytes.end(), good.begin(), good.end());
    auto stream = make_stream(bytes);
    UbxReader reader(stream, 8);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    EXPECT_EQ(frame->byte_offset, 6u);
    EXPECT_EQ(reader.stats().oversized_candidates, 1u);
    EXPECT_FALSE(reader.next());
}

/**
 * @brief Verify empty, incomplete header and incomplete payload inputs terminate cleanly.
 */
TEST(UbxReader, TruncationAndRepeatedEof) {
    for (const auto& bytes : {Bytes{}, Bytes{0xb5}, Bytes{0xb5, 0x62, 0x01},
                             Bytes{0xb5, 0x62, 1, 2, 3, 0, 1}}) {
        auto stream = make_stream(bytes);
        UbxReader reader(stream);
        EXPECT_FALSE(reader.next());
        EXPECT_FALSE(reader.next());
        EXPECT_EQ(reader.stats().truncated_candidates, bytes.empty() ? 0u : 1u);
        EXPECT_EQ(reader.stats().discarded_bytes, bytes.size());
        EXPECT_EQ(reader.stats().bytes_read, bytes.size());
    }
}

/**
 * @brief Verify the maximum legal UBX payload length is decoded without narrowing.
 */
TEST(UbxReader, MaximumPayload) {
    const Bytes payload(65535, 0x42);
    auto stream = make_stream(make_frame(0x02, 0x15, payload));
    UbxReader reader(stream);
    const auto frame = reader.next();
    ASSERT_TRUE(frame);
    EXPECT_EQ(frame->payload, payload);
    EXPECT_FALSE(reader.next());
    EXPECT_EQ(reader.stats().bytes_read, 65543u);
}

/**
 * @brief Verify non-EOF read errors and invalid limits are explicit failures.
 */
TEST(UbxReader, InvalidStreamAndLimit) {
    std::istringstream stream;
    EXPECT_THROW(UbxReader(stream, 65536), std::invalid_argument);
    stream.setstate(std::ios::badbit);
    UbxReader reader(stream);
    EXPECT_THROW(static_cast<void>(reader.next()), std::runtime_error);
}

/**
 * @brief Verify unaligned little-endian unsigned and signed integer decoding.
 */
TEST(UbxPayload, IntegerFields) {
    const Bytes bytes{0xff, 0x34, 0x12, 0x00, 0x80, 0x78, 0x56, 0x34, 0x12,
                      0x00, 0x00, 0x00, 0x80,
                      0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80};
    const UbxPayloadView view(bytes);
    EXPECT_EQ(view.size(), bytes.size());
    EXPECT_EQ(view.u1(0), 255);
    EXPECT_EQ(view.i1(0), -1);
    EXPECT_EQ(view.u2(1), 0x1234);
    EXPECT_EQ(view.i2(3), std::numeric_limits<std::int16_t>::min());
    EXPECT_EQ(view.u4(5), 0x12345678u);
    EXPECT_EQ(view.i4(9), std::numeric_limits<std::int32_t>::min());
    EXPECT_EQ(view.u8(13), 0x8000000000000000ULL);
    EXPECT_EQ(view.i8(13), std::numeric_limits<std::int64_t>::min());
}

/**
 * @brief Verify IEEE-754 fields and nonfinite bit patterns remain representable.
 */
TEST(UbxPayload, RealFields) {
    const Bytes bytes{0x00, 0x00, 0xc0, 0x3f, 0x00, 0x00, 0x00, 0x00,
                      0x00, 0x00, 0x04, 0xc0, 0x00, 0x00, 0x80, 0x7f,
                      0x00, 0x00, 0xc0, 0x7f};
    const UbxPayloadView view(bytes);
    EXPECT_FLOAT_EQ(view.r4(0), 1.5f);
    EXPECT_DOUBLE_EQ(view.r8(4), -2.5);
    EXPECT_TRUE(std::isinf(view.r4(12)));
    EXPECT_TRUE(std::isnan(view.r4(16)));
}

/**
 * @brief Verify truncated fields and extreme offsets fail without overflow.
 */
TEST(UbxPayload, BoundsCheck) {
    const Bytes bytes{1, 2, 3};
    const UbxPayloadView view(bytes);
    EXPECT_THROW(static_cast<void>(view.u4(0)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(view.u2(2)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(view.u1(3)), std::out_of_range);
    EXPECT_THROW(static_cast<void>(view.r8(std::numeric_limits<std::size_t>::max())),
                 std::out_of_range);
}

}
}
