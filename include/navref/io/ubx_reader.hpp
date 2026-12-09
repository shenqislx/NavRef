#pragma once

#include <cstddef>
#include <cstdint>
#include <deque>
#include <istream>
#include <optional>
#include <vector>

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
