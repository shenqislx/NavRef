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
    const auto record=next_impl(false);
    return record?std::optional<UbxFrame>(std::get<UbxFrame>(*record)):std::nullopt;
}

/**
 * @brief Read mixed receiver records without treating valid NMEA as discarded bytes.
 * @return Next wire record.
 */
std::optional<ReceiverRecord> UbxReader::next_record() {
    return next_impl(true);
}

/**
 * @brief Inspect a bounded NMEA candidate without consuming bytes on failure.
 * @return Valid sentence with original offset and wire bytes, or absence.
 */
std::optional<NmeaSentence> UbxReader::read_nmea() {
    constexpr std::size_t limit=512;
    for(std::size_t i=1;i<limit;++i) {
        if(!fill(i+1))return std::nullopt;
        const auto ch=buffer_[i];
        if(ch=='\n') {
            const auto end=i>0 && buffer_[i-1]=='\r'?i-1:i;
            if(end<5 || buffer_[end-3]!='*')return std::nullopt;
            auto hex=[](unsigned x)->int {
                if(x>='0'&&x<='9')return x-'0';
                if(x>='A'&&x<='F')return x-'A'+10;
                if(x>='a'&&x<='f')return x-'a'+10;
                return -1;
            };
            const int a=hex(buffer_[end-2]),b=hex(buffer_[end-1]);
            if(a<0||b<0)return std::nullopt;
            unsigned checksum=0;
            for(std::size_t j=1;j<end-3;++j) {
                if(buffer_[j]=='*')return std::nullopt;
                checksum^=buffer_[j];
            }
            if(checksum!=static_cast<unsigned>(a*16+b))return std::nullopt;
            NmeaSentence s;s.byte_offset=offset_;
            for(std::size_t j=0;j<=i;++j)s.text.push_back(static_cast<char>(buffer_[j]));
            consume(i+1);++stats_.valid_nmea_sentences;return s;
        }
        if(ch=='\r') {
            if(!fill(i+2)||buffer_[i+1]!='\n')return std::nullopt;
        } else if(ch<32||ch>126||ch=='
    while (fill(1)) {
        if(mixed && buffer_[0]=='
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
                    return ReceiverRecord{std::move(frame)};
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
)return std::nullopt;
    }
    return std::nullopt;
}

/**
 * @brief Scan the wire stream in legacy UBX-only or mixed mode.
 * @param mixed Enable NMEA recognition.
 * @return Next valid record.
 */
std::optional<ReceiverRecord> UbxReader::next_impl(bool mixed) {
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
) {
            if(auto n=read_nmea())return ReceiverRecord{std::move(*n)};
            ++stats_.invalid_nmea_candidates;
        }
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
)return std::nullopt;
    }
    return std::nullopt;
}

/**
 * @brief Scan the wire stream in legacy UBX-only or mixed mode.
 * @param mixed Enable NMEA recognition.
 * @return Next valid record.
 */
std::optional<ReceiverRecord> UbxReader::next_impl(bool mixed) {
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
