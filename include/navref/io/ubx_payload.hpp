#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace navref::io {

class UbxPayloadView {
public:
    explicit UbxPayloadView(const std::vector<std::uint8_t>& payload) noexcept;
    UbxPayloadView(std::vector<std::uint8_t>&&) = delete;
    UbxPayloadView(const std::vector<std::uint8_t>&&) = delete;

    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] std::uint8_t u1(std::size_t offset) const;
    [[nodiscard]] std::uint16_t u2(std::size_t offset) const;
    [[nodiscard]] std::uint32_t u4(std::size_t offset) const;
    [[nodiscard]] std::uint64_t u8(std::size_t offset) const;
    [[nodiscard]] std::int8_t i1(std::size_t offset) const;
    [[nodiscard]] std::int16_t i2(std::size_t offset) const;
    [[nodiscard]] std::int32_t i4(std::size_t offset) const;
    [[nodiscard]] std::int64_t i8(std::size_t offset) const;
    [[nodiscard]] float r4(std::size_t offset) const;
    [[nodiscard]] double r8(std::size_t offset) const;

private:
    [[nodiscard]] std::uint64_t read_unsigned(std::size_t offset, std::size_t width) const;
    const std::vector<std::uint8_t>& payload_;
};

}
