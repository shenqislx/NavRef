#pragma once

#include "navref/core/observations.hpp"
#include "navref/io/rtcm_reader.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace navref::io {

struct RtcmTimeHint {
    std::optional<std::int64_t> gps_week;
    std::optional<int> gps_minus_utc_s;
    std::optional<int> utc_year;
    std::optional<int> utc_month;
    std::optional<int> utc_day;
};

struct BaseStation {
    std::uint16_t message_type{0};
    std::uint16_t station_id{0};
    std::uint8_t itrf_realization_year{0};
    bool gps_supported{false};
    bool glonass_supported{false};
    bool galileo_supported{false};
    bool reference_station{false};
    bool single_receiver_oscillator{false};
    std::uint8_t quarter_cycle_indicator{0};
    std::array<double, 3> arp_ecef_m{};
    std::optional<double> antenna_height_m;
    SourceLocation source;
};

struct MsmObservationMetadata {
    std::uint8_t satellite_mask_index{0};
    std::uint8_t msm_signal_id{0};
    std::uint16_t lock_time_indicator{0};
    bool half_cycle_ambiguity{false};
    std::optional<int> glonass_frequency_channel;
};

struct Msm7Result {
    GnssEpoch epoch;
    std::uint16_t station_id{0};
    std::uint16_t message_type{0};
    Constellation constellation{Constellation::Unknown};
    bool multiple_message{false};
    std::uint8_t iods{0};
    std::uint32_t native_epoch_ms{0};
    std::optional<std::uint8_t> glonass_day_of_week;
    std::vector<MsmObservationMetadata> records;
};

/**
 * @brief Identify a station-coordinate message.
 * @param frame CRC-valid RTCM frame.
 * @return True for message 1005 or 1006.
 */
[[nodiscard]] bool is_rtcm_station(const RtcmFrame& frame) noexcept;

/**
 * @brief Identify an MSM7 observation message for GPS, GLONASS, Galileo or BeiDou.
 * @param frame CRC-valid RTCM frame.
 * @return True for 1077, 1087, 1097 or 1127.
 */
[[nodiscard]] bool is_rtcm_msm7(const RtcmFrame& frame) noexcept;

/**
 * @brief Decode MT1005 or MT1006 into a base-station ARP record.
 * @param frame CRC-valid RTCM frame.
 * @param source_id Nonempty source identity.
 * @return Station coordinates and flags.
 */
[[nodiscard]] BaseStation decode_rtcm_station(const RtcmFrame& frame,
                                              const std::string& source_id);

/**
 * @brief Decode one MSM7 message into hardware-independent observations.
 * @param frame CRC-valid RTCM frame.
 * @param receiver_id Nonempty receiver identity.
 * @param source_id Nonempty source identity.
 * @param hint Optional GPS week or session UTC date used only when unique.
 * @return Epoch, native MSM metadata and per-observation records.
 */
[[nodiscard]] Msm7Result decode_rtcm_msm7(const RtcmFrame& frame,
                                         const std::string& receiver_id,
                                         const std::string& source_id,
                                         const RtcmTimeHint& hint = {});

/**
 * @brief Update a time hint from a checksum-valid NMEA RMC date when unique.
 * @param sentence NMEA sentence.
 * @param hint Hint to update.
 * @return True if a session UTC date was written.
 */
bool apply_nmea_rmc_date(const NmeaSentence& sentence, RtcmTimeHint& hint);

class MsmEpochAssembler {
public:
    /**
     * @brief Add one decoded MSM7 fragment and emit completed epochs.
     * @param fragment Single-message decode result.
     * @return Zero, one or two completed epochs.
     */
    [[nodiscard]] std::vector<Msm7Result> push(Msm7Result fragment);

    /**
     * @brief Emit an unfinished epoch, if any, and clear assembler state.
     * @return Pending epoch or absence.
     */
    [[nodiscard]] std::optional<Msm7Result> flush();

    /**
     * @brief Drop an unfinished multi-message epoch.
     */
    void reset() noexcept;

private:
    std::optional<Msm7Result> pending_;
};

}
