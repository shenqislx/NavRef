#include "navref/io/ubx_payload.hpp"

#include <cstring>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace navref::io {
namespace {

/**
 * @brief Interpret an unsigned bit pattern as a two's-complement signed integer.
 * @tparam Signed Destination signed integer type.
 * @tparam Unsigned Same-width unsigned source type.
 * @param value Unsigned representation.
 * @return Signed value, without implementation-defined out-of-range conversion.
 */
template <typename Signed, typename Unsigned>
Signed decode_signed(Unsigned value) {
    static_assert(std::is_signed_v<Signed> && std::is_unsigned_v<Unsigned>);
    static_assert(sizeof(Signed) == sizeof(Unsigned));
    if (value <= static_cast<Unsigned>(std::numeric_limits<Signed>::max())) {
        return static_cast<Signed>(value);
    }
    const auto magnitude_minus_one = static_cast<Unsigned>(
        std::numeric_limits<Unsigned>::max() - value);
    return static_cast<Signed>(-1 - static_cast<Signed>(magnitude_minus_one));
}

/**
 * @brief Reinterpret an IEEE-754 bit pattern without alignment or aliasing violations.
 * @tparam Float Floating-point destination type.
 * @tparam Unsigned Same-width unsigned representation type.
 * @param bits Assembled little-endian bit pattern.
 * @return Floating-point value, preserving special values.
 */
template <typename Float, typename Unsigned>
Float decode_real(Unsigned bits) {
    static_assert(sizeof(Float) == sizeof(Unsigned));
    static_assert(std::numeric_limits<Float>::is_iec559);
    Float result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

}

/**
 * @brief Bind a non-owning read-only payload view.
 * @param payload Payload vector; must outlive this view and remain unchanged during use.
 */
UbxPayloadView::UbxPayloadView(const std::vector<std::uint8_t>& payload) noexcept
    : payload_(payload) {}

/**
 * @brief Report payload size.
 * @return Number of available payload bytes.
 */
std::size_t UbxPayloadView::size() const noexcept {
    return payload_.size();
}

/**
 * @brief Read up to eight little-endian bytes as an unsigned integer.
 * @param offset Payload-relative byte offset.
 * @param width Number of bytes to read (1 to 8).
 * @return Assembled unsigned integer.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::uint64_t UbxPayloadView::read_unsigned(std::size_t offset, std::size_t width) const {
    if (width == 0 || width > 8 || offset > payload_.size() ||
        width > payload_.size() - offset) {
        throw std::out_of_range("UBX field outside payload");
    }
    std::uint64_t value = 0;
    for (std::size_t i = 0; i < width; ++i) {
        value |= static_cast<std::uint64_t>(payload_[offset + i]) << (8 * i);
    }
    return value;
}

/**
 * @brief Decode a UBX U1 unsigned integer.
 * @param offset Payload-relative byte offset.
 * @return Unsigned 8-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::uint8_t UbxPayloadView::u1(std::size_t offset) const {
    return static_cast<std::uint8_t>(read_unsigned(offset, 1));
}

/**
 * @brief Decode a UBX U2 unsigned integer.
 * @param offset Payload-relative byte offset.
 * @return Unsigned 16-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::uint16_t UbxPayloadView::u2(std::size_t offset) const {
    return static_cast<std::uint16_t>(read_unsigned(offset, 2));
}

/**
 * @brief Decode a UBX U4 unsigned integer.
 * @param offset Payload-relative byte offset.
 * @return Unsigned 32-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::uint32_t UbxPayloadView::u4(std::size_t offset) const {
    return static_cast<std::uint32_t>(read_unsigned(offset, 4));
}

/**
 * @brief Decode a UBX U8 unsigned integer.
 * @param offset Payload-relative byte offset.
 * @return Unsigned 64-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::uint64_t UbxPayloadView::u8(std::size_t offset) const {
    return static_cast<std::uint64_t>(read_unsigned(offset, 8));
}

/**
 * @brief Decode a UBX I1 two's-complement integer.
 * @param offset Payload-relative byte offset.
 * @return Signed 8-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::int8_t UbxPayloadView::i1(std::size_t offset) const {
    return decode_signed<std::int8_t>(u1(offset));
}

/**
 * @brief Decode a UBX I2 two's-complement integer.
 * @param offset Payload-relative byte offset.
 * @return Signed 16-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::int16_t UbxPayloadView::i2(std::size_t offset) const {
    return decode_signed<std::int16_t>(u2(offset));
}

/**
 * @brief Decode a UBX I4 two's-complement integer.
 * @param offset Payload-relative byte offset.
 * @return Signed 32-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::int32_t UbxPayloadView::i4(std::size_t offset) const {
    return decode_signed<std::int32_t>(u4(offset));
}

/**
 * @brief Decode a UBX I8 two's-complement integer.
 * @param offset Payload-relative byte offset.
 * @return Signed 64-bit value.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
std::int64_t UbxPayloadView::i8(std::size_t offset) const {
    return decode_signed<std::int64_t>(u8(offset));
}

/**
 * @brief Decode a UBX R4 IEEE-754 single-precision field.
 * @param offset Payload-relative byte offset.
 * @return Decoded float, including non-finite values if present.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
float UbxPayloadView::r4(std::size_t offset) const {
    return decode_real<float>(u4(offset));
}

/**
 * @brief Decode a UBX R8 IEEE-754 double-precision field.
 * @param offset Payload-relative byte offset.
 * @return Decoded double, including non-finite values if present.
 * @throws std::out_of_range If the field crosses the payload boundary.
 */
double UbxPayloadView::r8(std::size_t offset) const {
    return decode_real<double>(u8(offset));
}

}
