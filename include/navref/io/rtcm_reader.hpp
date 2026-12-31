#pragma once

#include "navref/io/ubx_reader.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <istream>
#include <optional>
#include <variant>
#include <vector>

namespace navref::io {

struct RtcmFrame {
    std::uint16_t message_type{0};
    std::uint64_t byte_offset{0};
    std::vector<std::uint8_t> payload;
};

using RtcmRecord = std::variant<RtcmFrame, NmeaSentence>;

struct RtcmReaderStats {
    std::uint64_t bytes_read{0};
    std::uint64_t discarded_bytes{0};
    std::uint64_t valid_frames{0};
    std::uint64_t checksum_failures{0};
    std::uint64_t truncated_candidates{0};
    std::uint64_t valid_nmea_sentences{0};
    std::uint64_t invalid_nmea_candidates{0};
};

/**
 * @brief Compute the RTCM3 CRC-24Q over a byte span.
 * @param data Bytes to cover, typically header plus payload.
 * @param size Byte count.
 * @return 24-bit CRC in the low bits.
 */
[[nodiscard]] std::uint32_t crc24q(const std::uint8_t* data, std::size_t size) noexcept;

class RtcmReader {
public:
    /**
     * @brief Construct a mixed NMEA/RTCM3 pull reader.
     * @param stream Input stream that must outlive the reader.
     */
    explicit RtcmReader(std::istream& stream);

    /* Parser state is inseparable from the borrowed stream's read position. */
    RtcmReader(const RtcmReader&) = delete;
    RtcmReader& operator=(const RtcmReader&) = delete;
    RtcmReader(RtcmReader&&) = delete;
    RtcmReader& operator=(RtcmReader&&) = delete;

    /**
     * @brief Read the next CRC-valid RTCM3 frame, skipping NMEA and noise.
     * @return Frame or absence at EOF.
     */
    [[nodiscard]] std::optional<RtcmFrame> next();

    /**
     * @brief Read the next CRC-valid RTCM3 frame or checksum-valid NMEA sentence.
     * @return Record or absence at EOF.
     */
    [[nodiscard]] std::optional<RtcmRecord> next_record();

    /**
     * @brief Access cumulative reader diagnostics.
     * @return Statistics owned by the reader.
     */
    [[nodiscard]] const RtcmReaderStats& stats() const noexcept;

private:
    bool fill(std::size_t count);
    [[nodiscard]] std::optional<RtcmRecord> next_impl(bool mixed);
    [[nodiscard]] std::optional<NmeaSentence> read_nmea();
    void consume(std::size_t count);

    std::istream& stream_;
    std::deque<std::uint8_t> buffer_;
    std::uint64_t offset_{0};
    bool eof_{false};
    RtcmReaderStats stats_;
};

}
