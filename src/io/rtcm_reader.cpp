#include "navref/io/rtcm_reader.hpp"

#include <stdexcept>
#include <utility>

namespace navref::io {
namespace {

constexpr std::uint8_t kPreamble = 0xd3;
constexpr std::size_t kHeaderBytes = 3;
constexpr std::size_t kCrcBytes = 3;
constexpr std::size_t kMaxPayloadBytes = 1023;

/**
 * @brief Read a big-endian 24-bit CRC from the frame trailer.
 * @param bytes Buffered candidate frame.
 * @param offset Index of the first CRC byte.
 * @return CRC value.
 */
std::uint32_t read_crc(const std::deque<std::uint8_t>& bytes, std::size_t offset) {
    return (static_cast<std::uint32_t>(bytes[offset]) << 16) |
           (static_cast<std::uint32_t>(bytes[offset + 1]) << 8) |
           static_cast<std::uint32_t>(bytes[offset + 2]);
}

}

/**
 * @brief Compute CRC-24Q with polynomial 0x1864CFB and zero initial value.
 * @param data Input bytes.
 * @param size Byte count.
 * @return 24-bit CRC.
 */
std::uint32_t crc24q(const std::uint8_t* data, std::size_t size) noexcept {
    std::uint32_t crc = 0;
    for (std::size_t i = 0; i < size; ++i) {
        crc ^= static_cast<std::uint32_t>(data[i]) << 16;
        for (int bit = 0; bit < 8; ++bit) {
            crc <<= 1;
            if ((crc & 0x1000000u) != 0) {
                crc ^= 0x1864cfbu;
            }
        }
        crc &= 0xffffffu;
    }
    return crc;
}

/**
 * @brief Construct a mixed-stream RTCM3 reader.
 * @param stream Borrowed input stream.
 */
RtcmReader::RtcmReader(std::istream& stream) : stream_(stream) {}

/**
 * @brief Ensure the lookahead buffer contains the requested number of bytes.
 * @param count Minimum buffered bytes.
 * @return True if available; false at clean EOF.
 * @throws std::runtime_error If reading fails for a reason other than EOF.
 */
bool RtcmReader::fill(std::size_t count) {
    constexpr std::size_t kChunkBytes = 65536;
    while (buffer_.size() < count && !eof_) {
        char chunk[kChunkBytes];
        stream_.read(chunk, static_cast<std::streamsize>(kChunkBytes));
        const auto got = static_cast<std::size_t>(stream_.gcount());
        for (std::size_t i = 0; i < got; ++i) {
            buffer_.push_back(static_cast<std::uint8_t>(chunk[i]));
        }
        stats_.bytes_read += got;
        if (stream_.bad()) {
            throw std::runtime_error("RTCM stream read failed");
        }
        if (got < kChunkBytes) {
            if (!stream_.eof() && stream_.fail() && got == 0) {
                throw std::runtime_error("RTCM stream read failed");
            }
            eof_ = true;
        }
    }
    return buffer_.size() >= count;
}

/**
 * @brief Remove processed bytes and advance the source-relative offset.
 * @param count Number of bytes to remove.
 */
void RtcmReader::consume(std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        buffer_.pop_front();
    }
    offset_ += count;
}

/**
 * @brief Return the next CRC-valid RTCM3 frame.
 * @return Frame or absence after EOF.
 */
std::optional<RtcmFrame> RtcmReader::next() {
    auto record = next_impl(false);
    return record ? std::optional<RtcmFrame>(std::get<RtcmFrame>(std::move(*record)))
                  : std::nullopt;
}

/**
 * @brief Read mixed RTCM3 and NMEA records in wire order.
 * @return Next valid record.
 */
std::optional<RtcmRecord> RtcmReader::next_record() {
    return next_impl(true);
}

/**
 * @brief Inspect a bounded NMEA candidate without consuming bytes on failure.
 * @return Valid sentence or absence.
 */
std::optional<NmeaSentence> RtcmReader::read_nmea() {
    constexpr std::size_t limit = 512;
    for (std::size_t i = 1; i < limit; ++i) {
        if (!fill(i + 1)) {
            return std::nullopt;
        }
        const auto ch = buffer_[i];
        if (ch == '\n') {
            const auto end = i > 0 && buffer_[i - 1] == '\r' ? i - 1 : i;
            if (end < 5 || buffer_[end - 3] != '*') {
                return std::nullopt;
            }
            auto hex = [](unsigned x) -> int {
                if (x >= '0' && x <= '9') {
                    return static_cast<int>(x - '0');
                }
                if (x >= 'A' && x <= 'F') {
                    return static_cast<int>(x - 'A' + 10);
                }
                if (x >= 'a' && x <= 'f') {
                    return static_cast<int>(x - 'a' + 10);
                }
                return -1;
            };
            const int a = hex(buffer_[end - 2]);
            const int b = hex(buffer_[end - 1]);
            if (a < 0 || b < 0) {
                return std::nullopt;
            }
            unsigned checksum = 0;
            for (std::size_t j = 1; j < end - 3; ++j) {
                if (buffer_[j] == '*') {
                    return std::nullopt;
                }
                checksum ^= buffer_[j];
            }
            if (checksum != static_cast<unsigned>(a * 16 + b)) {
                return std::nullopt;
            }
            NmeaSentence sentence;
            sentence.byte_offset = offset_;
            for (std::size_t j = 0; j <= i; ++j) {
                sentence.text.push_back(static_cast<char>(buffer_[j]));
            }
            consume(i + 1);
            ++stats_.valid_nmea_sentences;
            return sentence;
        }
        if (ch == '\r') {
            if (!fill(i + 2) || buffer_[i + 1] != '\n') {
                return std::nullopt;
            }
        } else if (ch < 32 || ch > 126 || ch == 0x24) {
            return std::nullopt;
        }
    }
    return std::nullopt;
}

/**
 * @brief Scan mixed NMEA, RTCM3 and discarded bytes.
 * @param mixed Enable NMEA recognition.
 * @return Next valid record.
 */
std::optional<RtcmRecord> RtcmReader::next_impl(bool mixed) {
    while (fill(1)) {
        if (mixed && buffer_[0] == 0x24) {
            if (auto sentence = read_nmea()) {
                return RtcmRecord{std::move(*sentence)};
            }
            ++stats_.invalid_nmea_candidates;
        }
        if (buffer_[0] != kPreamble) {
            consume(1);
            ++stats_.discarded_bytes;
            continue;
        }
        if (!fill(kHeaderBytes)) {
            ++stats_.truncated_candidates;
        } else if ((buffer_[1] & 0xfcu) != 0) {
            ++stats_.checksum_failures;
        } else {
            const std::size_t length =
                (static_cast<std::size_t>(buffer_[1] & 0x03u) << 8) | buffer_[2];
            const std::size_t frame_size = kHeaderBytes + length + kCrcBytes;
            if (length < 2 || length > kMaxPayloadBytes) {
                ++stats_.checksum_failures;
            } else if (!fill(frame_size)) {
                ++stats_.truncated_candidates;
            } else {
                std::uint8_t covered[kHeaderBytes + kMaxPayloadBytes];
                for (std::size_t i = 0; i < kHeaderBytes + length; ++i) {
                    covered[i] = buffer_[i];
                }
                if (crc24q(covered, kHeaderBytes + length) !=
                    read_crc(buffer_, kHeaderBytes + length)) {
                    ++stats_.checksum_failures;
                } else {
                    RtcmFrame frame;
                    frame.byte_offset = offset_;
                    frame.payload.reserve(length);
                    for (std::size_t i = 0; i < length; ++i) {
                        frame.payload.push_back(buffer_[kHeaderBytes + i]);
                    }
                    frame.message_type = static_cast<std::uint16_t>(
                        (static_cast<std::uint16_t>(frame.payload[0]) << 4) |
                        (frame.payload[1] >> 4));
                    consume(frame_size);
                    ++stats_.valid_frames;
                    return RtcmRecord{std::move(frame)};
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
 * @return Statistics owned by the reader.
 */
const RtcmReaderStats& RtcmReader::stats() const noexcept {
    return stats_;
}

}
