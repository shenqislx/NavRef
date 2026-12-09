#include "navref/io/ubx_reader.hpp"

#include <stdexcept>
#include <utility>

namespace navref::io {
namespace {

constexpr std::uint8_t kSync1 = 0xb5;
constexpr std::uint8_t kSync2 = 0x62;
constexpr std::size_t kHeaderBytes = 6;
constexpr std::size_t kFrameOverheadBytes = 8;

/**
 * @brief Verify CK_A and CK_B over class, ID, length and payload.
 * @param bytes Buffered frame beginning at the synchronization bytes.
 * @param frame_size Total candidate frame length including checksum.
 * @return True if both checksum bytes match.
 * @pre The buffer contains at least frame_size bytes and frame_size is at least eight.
 */
bool checksum_matches(const std::deque<std::uint8_t>& bytes, std::size_t frame_size) {
    std::uint8_t a = 0;
    std::uint8_t b = 0;
    for (std::size_t i = 2; i < frame_size - 2; ++i) {
        a = static_cast<std::uint8_t>(a + bytes[i]);
        b = static_cast<std::uint8_t>(b + a);
    }
    return a == bytes[frame_size - 2] && b == bytes[frame_size - 1];
}

}

/**
 * @brief Read UBX frames from a binary stream, starting at its current position.
 * @param stream Input stream; must outlive this reader and must not be read externally.
 * @param max_payload_bytes Maximum accepted payload length, from zero to 65535 bytes.
 * @throws std::invalid_argument If the payload limit exceeds the protocol limit.
 * @note Offsets are relative to the starting stream position, normally the beginning of a file.
 */
UbxReader::UbxReader(std::istream& stream, std::size_t max_payload_bytes)
    : stream_(stream), max_payload_bytes_(max_payload_bytes) {
    if (max_payload_bytes_ > 65535) {
        throw std::invalid_argument("UBX payload limit exceeds uint16 length");
    }
}

/**
 * @brief Ensure the lookahead buffer contains the requested number of bytes.
 * @param count Minimum number of buffered bytes.
 * @return True if available; false at clean EOF before the requested count.
 * @throws std::runtime_error If reading fails for a reason other than EOF.
 */
bool UbxReader::fill(std::size_t count) {
    while (buffer_.size() < count && !eof_) {
        const auto value = stream_.get();
        if (value == std::char_traits<char>::eof()) {
            if (stream_.bad() || !stream_.eof()) {
                throw std::runtime_error("UBX stream read failed");
            }
            eof_ = true;
            break;
        }
        buffer_.push_back(static_cast<std::uint8_t>(value));
        ++stats_.bytes_read;
    }
    return buffer_.size() >= count;
}

/**
 * @brief Remove processed bytes and advance the source-relative offset.
 * @param count Number of bytes to remove.
 * @pre count does not exceed the buffered byte count.
 */
void UbxReader::consume(std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        buffer_.pop_front();
    }
    offset_ += count;
}

/**
 * @brief Return the next checksum-valid UBX frame, recovering from rejected candidates.
 * @return Frame with raw payload and byte offset, or nullopt after all input is exhausted.
 * @throws std::runtime_error On non-EOF stream failure.
 * @details A rejected candidate advances by one byte, preserving any following preamble
 * inside the buffered region. A valid frame is consumed in full, including embedded
 * preamble-like payload bytes. Candidate counts are not unique damaged-frame counts.
 * @note This offline reader may read ahead by one maximum-length frame.
 */
std::optional<UbxFrame> UbxReader::next() {
    while (fill(1)) {
        if (buffer_[0] != kSync1) {
            consume(1);
            ++stats_.discarded_bytes;
            continue;
        }
        if (!fill(2)) {
            ++stats_.truncated_candidates;
        } else if (buffer_[1] == kSync2) {
            if (!fill(kHeaderBytes)) {
                ++stats_.truncated_candidates;
            } else {
                const std::size_t length = static_cast<std::size_t>(buffer_[4]) |
                    (static_cast<std::size_t>(buffer_[5]) << 8);
                const std::size_t frame_size = length + kFrameOverheadBytes;
                if (length > max_payload_bytes_) {
                    ++stats_.oversized_candidates;
                } else if (!fill(frame_size)) {
                    ++stats_.truncated_candidates;
                } else if (!checksum_matches(buffer_, frame_size)) {
                    ++stats_.checksum_failures;
                } else {
                    UbxFrame frame{{buffer_[2], buffer_[3]}, offset_, {}};
                    frame.payload.reserve(length);
                    for (std::size_t i = 0; i < length; ++i) {
                        frame.payload.push_back(buffer_[kHeaderBytes + i]);
                    }
                    consume(frame_size);
                    ++stats_.valid_frames;
                    return frame;
                }
            }
        }
        consume(1);
        ++stats_.discarded_bytes;
    }
    return std::nullopt;
}

/**
 * @brief Access cumulative reader diagnostics.
 * @return Statistics owned by the reader; updated by subsequent next calls.
 */
const UbxReaderStats& UbxReader::stats() const noexcept {
    return stats_;
}

}
