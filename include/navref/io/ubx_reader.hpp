#pragma once

#include <cstddef>
#include <cstdint>
#include <deque>
#include <istream>
#include <optional>
#include <vector>
#include <string>
#include <variant>

namespace navref::io {

struct UbxMessageId {
    std::uint8_t message_class;
    std::uint8_t message_id;
};

struct UbxFrame {
    UbxMessageId id;
    std::uint64_t byte_offset;
    std::vector<std::uint8_t> payload;
};

struct NmeaSentence {
    std::uint64_t byte_offset{0};
    std::string text; // Includes '
    std::uint64_t bytes_read{0};
    std::uint64_t discarded_bytes{0};
    std::uint64_t valid_frames{0};
    std::uint64_t checksum_failures{0};
    std::uint64_t oversized_candidates{0};
    std::uint64_t truncated_candidates{0};
    std::uint64_t valid_nmea_sentences{0},invalid_nmea_candidates{0};
};

class UbxReader {
public:
    explicit UbxReader(std::istream& stream, std::size_t max_payload_bytes = 65535);

    /* Parser state is inseparable from the borrowed stream's read position. */
    UbxReader(const UbxReader&) = delete;
    UbxReader& operator=(const UbxReader&) = delete;
    UbxReader(UbxReader&&) = delete;
    UbxReader& operator=(UbxReader&&) = delete;

    [[nodiscard]] std::optional<UbxFrame> next();
    /**
     * @brief Read the next checksum-valid UBX or NMEA record in wire order.
     * @return Record, or absence at EOF.
     * @note Unknown checksum-valid NMEA sentences are retained as records.
     */
    [[nodiscard]] std::optional<ReceiverRecord> next_record();
    [[nodiscard]] const UbxReaderStats& stats() const noexcept;

private:
    bool fill(std::size_t count);
    [[nodiscard]] std::optional<ReceiverRecord> next_impl(bool mixed);
    [[nodiscard]] std::optional<NmeaSentence> read_nmea();
    void consume(std::size_t count);

    std::istream& stream_;
    std::size_t max_payload_bytes_;
    std::deque<std::uint8_t> buffer_;
    std::uint64_t offset_{0};
    bool eof_{false};
    UbxReaderStats stats_;
};

}
, checksum and line ending.
};
using ReceiverRecord=std::variant<UbxFrame,NmeaSentence>;

struct UbxReaderStats {
    std::uint64_t bytes_read{0};
    std::uint64_t discarded_bytes{0};
    std::uint64_t valid_frames{0};
    std::uint64_t checksum_failures{0};
    std::uint64_t oversized_candidates{0};
    std::uint64_t truncated_candidates{0};
};

class UbxReader {
public:
    explicit UbxReader(std::istream& stream, std::size_t max_payload_bytes = 65535);

    /* Parser state is inseparable from the borrowed stream's read position. */
    UbxReader(const UbxReader&) = delete;
    UbxReader& operator=(const UbxReader&) = delete;
    UbxReader(UbxReader&&) = delete;
    UbxReader& operator=(UbxReader&&) = delete;

    [[nodiscard]] std::optional<UbxFrame> next();
    [[nodiscard]] const UbxReaderStats& stats() const noexcept;

private:
    bool fill(std::size_t count);
    void consume(std::size_t count);

    std::istream& stream_;
    std::size_t max_payload_bytes_;
    std::deque<std::uint8_t> buffer_;
    std::uint64_t offset_{0};
    bool eof_{false};
    UbxReaderStats stats_;
};

}
