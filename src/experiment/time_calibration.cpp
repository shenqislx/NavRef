#include "navref/experiment/time_calibration.hpp"

#include "navref/core/chronos_clock_mapper.hpp"
#include "navref/core/gnss_time.hpp"
#include "navref/core/observations.hpp"
#include "navref/fusion/spp.hpp"
#include "navref/fusion/tdcp.hpp"
#include "navref/gnss/epoch_products.hpp"
#include "navref/gnss/observation_model.hpp"
#include "navref/gnss/oracle.hpp"
#include "navref/gnss/signal_bias_store.hpp"
#include "navref/io/rinex_nav.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <map>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace navref::experiment {
namespace {

struct RawImuSample {
    std::int64_t unwrapped_tick{0};
    Eigen::Vector3d gyro_radps{Eigen::Vector3d::Zero()};
    Eigen::Vector3d accel_mps2{Eigen::Vector3d::Zero()};
    std::optional<double> temp_c{};
};

struct RawxAnchorRecord {
    io::RawxResult rawx;
    std::int64_t anchor_tick{0};
    std::optional<double> anchor_temp_c{};
    std::optional<double> hardware_latency_s{};
};

struct SolvedSppAnchor {
    GnssTime t_phys{GnssTime::from_gpst_ns(0)};
    GnssTime t_anchor_gpst{GnssTime::from_gpst_ns(0)};
    double clk_bias_ms{0.0};
    std::int64_t anchor_tick{0};
    std::optional<double> anchor_temp_c{};
    bool clk_reset{false};
};

/**
 * @brief Compute hydrostatic Saastamoinen zenith-to-slant dry tropospheric delay in metres.
 * @param elevation_rad Satellite elevation angle in radians.
 * @return Slant hydrostatic tropospheric delay in metres.
 */
double saastamoinen_dry_m(double elevation_rad) noexcept {
    return 2.3 / std::max(0.15, std::sin(elevation_rad));
}

/**
 * @brief Compute linear-interpolated empirical quantile from a nonempty vector of finite values.
 * @param values Sample values (copied and sorted internally).
 * @param q Quantile probability in [0, 1].
 * @return Empirical quantile value.
 */
double quantile(std::vector<double> values, double q) {
    std::sort(values.begin(), values.end());
    if (values.size() == 1u) {
        return values.front();
    }
    const double idx = std::clamp(q, 0.0, 1.0) * static_cast<double>(values.size() - 1u);
    const auto lo = static_cast<std::size_t>(std::floor(idx));
    const auto hi = std::min(values.size() - 1u, lo + 1u);
    const double frac = idx - static_cast<double>(lo);
    return values[lo] * (1.0 - frac) + values[hi] * frac;
}

/**
 * @brief Compute signed modular difference (a - b) in milliseconds for 32-bit unsigned counters.
 * @param a First 32-bit unsigned counter value.
 * @param b Second 32-bit unsigned counter value.
 * @return Signed difference in [-2^31, 2^31 - 1].
 */
std::int64_t signed_u32_diff(std::uint32_t a, std::uint32_t b) noexcept {
    return static_cast<std::int64_t>(static_cast<std::int32_t>(a - b));
}

/**
 * @brief Estimate hardware stream latency (ESF-MEAS calibTtag before RAWX minus NAV-STATUS msss at RAWX iTOW).
 * @param rawx_tow_s RAWX receiver-local time of week in seconds.
 * @param last_meas_calib_ms Latest ESF-MEAS calibrated receiver tag in milliseconds prior to RAWX.
 * @param last_status_itow_ms Latest NAV-STATUS navigation iTOW in milliseconds.
 * @param last_status_msss Latest NAV-STATUS milliseconds since startup.
 * @return Hardware serialization delay in seconds if within plausible bounds, else nullopt.
 */
std::optional<double> compute_hardware_stream_latency_s(
    double rawx_tow_s,
    std::optional<std::uint32_t> last_meas_calib_ms,
    std::optional<std::uint32_t> last_status_itow_ms,
    std::optional<std::uint32_t> last_status_msss) noexcept {
    if (!last_meas_calib_ms || !last_status_itow_ms || !last_status_msss ||
        !std::isfinite(rawx_tow_s) || rawx_tow_s < 0.0 || rawx_tow_s >= 604800.0) {
        return std::nullopt;
    }
    const auto rawx_itow_ms = static_cast<std::int64_t>(std::llround(rawx_tow_s * 1000.0));
    std::int64_t dt_itow_ms = rawx_itow_ms - static_cast<std::int64_t>(*last_status_itow_ms);
    if (dt_itow_ms > 302400000LL) {
        dt_itow_ms -= 604800000LL;
    } else if (dt_itow_ms < -302400000LL) {
        dt_itow_ms += 604800000LL;
    }
    if (std::llabs(dt_itow_ms) > 5000LL) {
        return std::nullopt;
    }
    const auto expected_msss = static_cast<std::uint32_t>(
        static_cast<std::int64_t>(*last_status_msss) + dt_itow_ms);
    const double diff_s = static_cast<double>(signed_u32_diff(*last_meas_calib_ms, expected_msss)) * 1e-3;
    if (!std::isfinite(diff_s) || std::abs(diff_s) > 1.0) {
        return std::nullopt;
    }
    return diff_s;
}

/**
 * @brief Write profile likelihood CSV header and coarse/fine points.
 * @param out Destination output stream.
 * @param result Calibration result containing coarse and fine profiles.
 */
void write_profile_csv(std::ostream& out, const fusion::TdcpTimeOffsetCalibrationResult& result) {
    out << "stage,offset_ms,student_t_nll,smooth_huber_nll,horiz_med_cm,horiz_rms_cm,lx_m,ly_m,lz_m\n";
    out << std::fixed << std::setprecision(6);
    const auto emit = [&](const char* stage, const std::vector<fusion::TimeOffsetProfilePoint>& pts) {
        for (const auto& p : pts) {
            out << stage << ','
                << (p.offset_s * 1e3) << ','
                << p.student_t_nll << ','
                << p.smooth_huber_nll << ','
                << (p.horizontal_median_m * 100.0) << ','
                << (p.horizontal_rms_m * 100.0) << ','
                << p.lever_arm_body_m.x() << ','
                << p.lever_arm_body_m.y() << ','
                << p.lever_arm_body_m.z() << '\n';
        }
    };
    emit("coarse", result.coarse_profile);
    emit("fine", result.fine_profile);
}

/**
 * @brief Write per-interval TDCP-ESKF innovation residuals CSV.
 * @param out Destination output stream.
 * @param eval Optimal ESKF evaluation containing epoch residuals.
 * @param t0_ns Origin physical GPST in nanoseconds for relative elapsed time.
 */
void write_residuals_csv(
    std::ostream& out, const fusion::TdcpEskfEvaluation& eval, std::int64_t t0_ns) {
    out << "t0_rel_s,t1_rel_s,in_n_m,in_e_m,in_d_m,maha_sq,weight,student_t_nll,smooth_huber_nll\n";
    out << std::fixed << std::setprecision(6);
    for (const auto& r : eval.residuals) {
        out << (static_cast<double>(r.t0.gpst_ns() - t0_ns) * 1e-9) << ','
            << (static_cast<double>(r.t1.gpst_ns() - t0_ns) * 1e-9) << ','
            << r.innovation_ned_m.x() << ','
            << r.innovation_ned_m.y() << ','
            << r.innovation_ned_m.z() << ','
            << r.mahalanobis_sq << ','
            << r.update_weight << ','
            << r.student_t_nll << ','
            << r.smooth_huber_nll << '\n';
    }
}

}

/**
 * @brief Return stable canonical name for a TimeAnchorMode value.
 * @param mode Anchor pairing strategy.
 * @return Lowercase string identifier.
 */
const char* time_anchor_mode_name(TimeAnchorMode mode) noexcept {
    switch (mode) {
        case TimeAnchorMode::WireOrder: return "wire_order";
        case TimeAnchorMode::CalibTagDeembedded: return "calib_tag_deembedded";
    }
    return "unknown";
}

/**
 * @brief Return stable canonical name for a TimeOffsetCalibrationStatus value.
 * @param status Calibration outcome status.
 * @return PascalCase status string.
 */
const char* time_offset_calibration_status_name(
    fusion::TimeOffsetCalibrationStatus status) noexcept {
    switch (status) {
        case fusion::TimeOffsetCalibrationStatus::Success: return "Success";
        case fusion::TimeOffsetCalibrationStatus::InvalidInput: return "InvalidInput";
        case fusion::TimeOffsetCalibrationStatus::InsufficientData: return "InsufficientData";
        case fusion::TimeOffsetCalibrationStatus::InsufficientExcitation: return "InsufficientExcitation";
        case fusion::TimeOffsetCalibrationStatus::BoundaryOptimum: return "BoundaryOptimum";
        case fusion::TimeOffsetCalibrationStatus::NumericalFailure: return "NumericalFailure";
    }
    return "Unknown";
}

/**
 * @brief Return stable canonical name for a ClockSyncStatus value.
 * @param status Clock synchronization lifecycle state.
 * @return PascalCase status string.
 */
const char* clock_sync_status_name(ClockSyncStatus status) noexcept {
    switch (status) {
        case ClockSyncStatus::Unresolved: return "Unresolved";
        case ClockSyncStatus::RelativeRateTracked: return "RelativeRateTracked";
        case ClockSyncStatus::PhysicalOffsetCalibrated: return "PhysicalOffsetCalibrated";
    }
    return "Unknown";
}

/**
 * @brief Validate time-calibration pipeline options before decoding inputs.
 * @param options Caller options.
 * @return True if all bounds, receiver identity, averaging and optional models are valid.
 */
bool valid_time_calibration_options(const TimeCalibrationOptions& options) noexcept {
    if (options.receiver_id.empty()) {
        return false;
    }
    if (options.nominal_rate_ticks_per_s &&
        (!std::isfinite(*options.nominal_rate_ticks_per_s) || *options.nominal_rate_ticks_per_s <= 0.0)) {
        return false;
    }
    if (options.thermal_feedforward && !valid_thermal_feedforward(*options.thermal_feedforward)) {
        return false;
    }
    if (options.anchor_averaging == 0u || options.anchor_averaging > 600u) {
        return false;
    }
    const fusion::TdcpTimeOffsetPolicy default_cal;
    const double span = options.max_offset_s - options.min_offset_s;
    if (!std::isfinite(options.min_offset_s) || !std::isfinite(options.max_offset_s) ||
        !std::isfinite(span) || span < 2.0 * default_cal.coarse_step_s - 1e-12 ||
        (span / default_cal.coarse_step_s) > 10000.0) {
        return false;
    }
    if (options.bootstrap_samples == 1u) {
        return false;
    }
    if (options.thermal_feedforward && options.nominal_rate_ticks_per_s) {
        const double r_ref = options.thermal_feedforward->reference_rate_ticks_per_s;
        const double r_nom = *options.nominal_rate_ticks_per_s;
        if (r_ref <= 0.5 * r_nom || r_ref >= 2.0 * r_nom) {
            return false;
        }
    }
    if (options.evaluation_start_rel_s && !std::isfinite(*options.evaluation_start_rel_s)) {
        return false;
    }
    if (options.evaluation_end_rel_s && !std::isfinite(*options.evaluation_end_rel_s)) {
        return false;
    }
    if (options.evaluation_start_rel_s && options.evaluation_end_rel_s &&
        *options.evaluation_start_rel_s >= *options.evaluation_end_rel_s) {
        return false;
    }
    return true;
}

/**
 * @brief Run end-to-end Phase 1.8 + 1.9b + 1.9c GNSS/IMU dynamic time-offset calibration.
 * @param ubx_stream Binary UBX recording containing ESF-RAW and RXM-RAWX (plus optional NAV-PVT/NAV-STATUS/ESF-MEAS).
 * @param nav_stream RINEX 3.04/3.05 or 4.00-4.02 multi-constellation broadcast navigation stream.
 * @param ubx_source_id Nonempty UBX input provenance identifier.
 * @param nav_source_id Nonempty RINEX navigation provenance identifier.
 * @param options Calibration policy and anchor mode options.
 * @param outputs Optional CSV diagnostic output streams (distinct, writable if nonnull).
 * @return Calibration outcome, diagnostics, hardware latency summary and optional PhysicalOffsetCalibration handoff.
 * @throws std::invalid_argument On invalid options or empty source identities.
 */
TimeCalibrationResult calibrate_ubx_time_alignment(
    std::istream& ubx_stream,
    std::istream& nav_stream,
    const std::string& ubx_source_id,
    const std::string& nav_source_id,
    const TimeCalibrationOptions& options,
    TimeCalibrationOutputs outputs) {
    if (!valid_time_calibration_options(options) || ubx_source_id.empty() || nav_source_id.empty()) {
        throw std::invalid_argument("Invalid time calibration options or empty source identity");
    }

    const auto t_wall_start = std::chrono::steady_clock::now();
    TimeCalibrationResult out{};
    out.calibration.status = fusion::TimeOffsetCalibrationStatus::InsufficientData;

    const auto finalize = [&]() -> TimeCalibrationResult {
        out.wall_time_s =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall_start).count();
        return out;
    };

    /* 1. Decode multi-constellation broadcast navigation records. */
    const auto nav_data = io::read_rinex_nav(nav_stream, nav_source_id);
    out.rinex_version = nav_data.version;
    out.gps_lnav_records = nav_data.gps_lnav.size();
    out.gps_cnav_records = nav_data.gps_cnav.size();
    out.galileo_records = nav_data.galileo.size();
    out.beidou_records = nav_data.beidou.size();
    out.skipped_rinex_records = nav_data.skipped_records;

    /* 2. Decode UBX stream in wire order: ESF-RAW, ESF-MEAS, NAV-STATUS, NAV-PVT, RXM-RAWX. */
    io::UbxReader reader(ubx_stream);
    std::vector<RawImuSample> imu_raw;
    std::vector<RawxAnchorRecord> rawx_records;
    std::vector<double> hw_latencies_ms;

    bool have_unwrap = false;
    std::uint32_t prev_tag_u32 = 0u;
    std::int64_t wrap_offset = 0;
    bool have_last_imu = false;
    std::int64_t last_imu_tick = 0;
    std::optional<double> last_imu_temp;
    std::optional<Eigen::Vector3d> pvt_seed_ecef;
    std::optional<std::uint32_t> last_meas_calib_ms;
    std::optional<std::uint32_t> last_status_itow_ms;
    std::optional<std::uint32_t> last_status_msss;

    while (auto rec = reader.next_record()) {
        if (!std::holds_alternative<io::UbxFrame>(*rec)) {
            continue;
        }
        const auto& frame = std::get<io::UbxFrame>(*rec);
        if (io::is_nav_pvt(frame) && !pvt_seed_ecef) {
            try {
                const auto pvt = io::decode_nav_pvt(frame, options.receiver_id, ubx_source_id);
                if (const auto ecef = io::nav_pvt_wgs84_ecef(pvt)) {
                    pvt_seed_ecef = ecef->position_ecef_m;
                }
            } catch (const std::exception&) {
            }
        } else if (io::is_nav_status(frame)) {
            try {
                const auto st = io::decode_nav_status(frame, options.receiver_id, ubx_source_id);
                if (st.itow_ms < 604800000u) {
                    last_status_itow_ms = st.itow_ms;
                    last_status_msss = st.milliseconds_since_startup;
                }
            } catch (const std::exception&) {
            }
        } else if (io::is_esf(frame)) {
            if (frame.id.message_id == 0x02u && !io::is_empty_esf_meas(frame)) {
                try {
                    const auto res = io::decode_esf(frame, options.receiver_id, ubx_source_id);
                    if (std::holds_alternative<io::EsfMeas>(res.payload)) {
                        const auto& meas = std::get<io::EsfMeas>(res.payload);
                        if (meas.calibrated_time_tag_ms) {
                            last_meas_calib_ms = *meas.calibrated_time_tag_ms;
                        }
                    }
                } catch (const std::exception&) {
                }
            } else if (frame.id.message_id == 0x03u) {
                try {
                    const auto res = io::decode_esf(frame, options.receiver_id, ubx_source_id);
                    if (!std::holds_alternative<io::EsfRaw>(res.payload)) {
                        continue;
                    }
                    const auto& raw = std::get<io::EsfRaw>(res.payload);
                    std::map<std::uint32_t, RawImuSample> grouped;
                    std::map<std::uint32_t, unsigned> mask_by_tag;
                    std::vector<std::uint32_t> tag_order;
                    for (const auto& entry : raw.measurements) {
                        if (!entry.measurement.value) {
                            continue;
                        }
                        const std::uint32_t stag = entry.sensor_time_tag;
                        if (mask_by_tag.find(stag) == mask_by_tag.end()) {
                            tag_order.push_back(stag);
                        }
                        auto& sample = grouped[stag];
                        auto& mask = mask_by_tag[stag];
                        const double val = *entry.measurement.value;
                        switch (entry.measurement.sensor_type) {
                            case io::EsfSensorType::GyroscopeX: sample.gyro_radps.x() = val; mask |= 1u; break;
                            case io::EsfSensorType::GyroscopeY: sample.gyro_radps.y() = val; mask |= 2u; break;
                            case io::EsfSensorType::GyroscopeZ: sample.gyro_radps.z() = val; mask |= 4u; break;
                            case io::EsfSensorType::AccelerometerX: sample.accel_mps2.x() = val; mask |= 8u; break;
                            case io::EsfSensorType::AccelerometerY: sample.accel_mps2.y() = val; mask |= 16u; break;
                            case io::EsfSensorType::AccelerometerZ: sample.accel_mps2.z() = val; mask |= 32u; break;
                            case io::EsfSensorType::Temperature: sample.temp_c = val; break;
                            default: break;
                        }
                    }
                    constexpr std::uint32_t kMaxRolloverStepTicks = 1000000u;
                    for (const std::uint32_t stag : tag_order) {
                        if (mask_by_tag[stag] != 63u) {
                            continue;
                        }
                        std::int64_t next_wrap = wrap_offset;
                        if (have_unwrap) {
                            const std::uint32_t step = stag - prev_tag_u32;
                            if (step == 0u || step > 0x80000000u) {
                                continue;
                            }
                            if (stag < prev_tag_u32) {
                                if (step > kMaxRolloverStepTicks) {
                                    continue;
                                }
                                next_wrap += (1LL << 32);
                            }
                        }
                        const std::int64_t candidate_tick = next_wrap + static_cast<std::int64_t>(stag);
                        if (!imu_raw.empty() && candidate_tick <= imu_raw.back().unwrapped_tick) {
                            continue;
                        }
                        have_unwrap = true;
                        wrap_offset = next_wrap;
                        prev_tag_u32 = stag;
                        auto& sample = grouped[stag];
                        sample.unwrapped_tick = candidate_tick;
                        imu_raw.push_back(sample);
                        have_last_imu = true;
                        last_imu_tick = sample.unwrapped_tick;
                        last_imu_temp = sample.temp_c;
                    }
                } catch (const std::exception&) {
                }
            }
        } else if (io::is_rawx(frame)) {
            try {
                auto rawx = io::decode_rawx(frame, options.receiver_id, ubx_source_id);
                if (have_last_imu && rawx.epoch.native_gps_week && *rawx.epoch.native_gps_week > 0 &&
                    rawx.epoch.measurement_time.resolved() && !rawx.epoch.observations.empty()) {
                    const auto t_rcv_ns = rawx.epoch.measurement_time.gpst->gpst_ns();
                    if (!rawx_records.empty() &&
                        t_rcv_ns <= rawx_records.back().rawx.epoch.measurement_time.gpst->gpst_ns()) {
                        continue;
                    }
                    std::optional<double> hw_lat;
                    if (rawx.epoch.native_tow_s) {
                        hw_lat = compute_hardware_stream_latency_s(
                            *rawx.epoch.native_tow_s, last_meas_calib_ms,
                            last_status_itow_ms, last_status_msss);
                        if (hw_lat) {
                            hw_latencies_ms.push_back(*hw_lat * 1e3);
                        }
                    }
                    rawx_records.push_back({std::move(rawx), last_imu_tick, last_imu_temp, hw_lat});
                }
            } catch (const std::exception&) {
            }
        }
    }

    out.reader_stats = reader.stats();
    out.imu_samples = imu_raw.size();
    out.valid_rawx_epochs = rawx_records.size();
    out.hardware_latency_samples = hw_latencies_ms.size();
    if (!hw_latencies_ms.empty()) {
        out.hardware_latency_median_ms = quantile(hw_latencies_ms, 0.5);
        out.hardware_latency_p10_ms = quantile(hw_latencies_ms, 0.1);
        out.hardware_latency_p90_ms = quantile(hw_latencies_ms, 0.9);
    }

    if (imu_raw.size() < 20u || rawx_records.size() < 12u ||
        (nav_data.gps_lnav.empty() && nav_data.galileo.empty() && nav_data.beidou.empty())) {
        return finalize();
    }

    /* 3. Solve multi-constellation (G+E+C) ReceiverLocalTag SPP + Huber-IRLS TDCP intervals. */
    gnss::EpochProductPolicy prod_policy;
    prod_policy.requested_mode = gnss::ProductMode::Broadcast;
    prod_policy.ephemeris.availability = gnss::EphemerisAvailability::Offline;
    gnss::Oracle oracle(nav_data.gps_lnav, nav_data.gps_cnav, nav_data.galileo, nav_data.beidou);
    gnss::SignalBiasStore biases(nav_data.gps_cnav);
    gnss::EpochProductSelector spp_selector(oracle, biases, prod_policy, std::nullopt);
    gnss::EpochProductSelector tdcp_selector(oracle, biases, prod_policy, std::nullopt);

    fusion::SppPolicy spp_policy;
    spp_policy.reception_time_convention = fusion::ReceptionTimeConvention::ReceiverLocalTag;
    spp_policy.receiver_id = options.receiver_id;

    fusion::TdcpPolicy tdcp_policy;
    tdcp_policy.robust.method = fusion::RobustWeighting::Huber;
    tdcp_policy.robust.huber_threshold = 2.5;
    tdcp_policy.robust.max_iterations = 8;

    const auto spp_path = [](const gnss::EpochProductLink& link) -> std::optional<fusion::SppPathTerms> {
        if (!std::holds_alternative<gnss::GpsSignalGeometry>(link.geometry)) {
            return std::nullopt;
        }
        const auto& g = std::get<gnss::GpsSignalGeometry>(link.geometry);
        const auto rx_geo = atlas::ecef_to_geodetic(g.antenna.position_ecef_m);
        const Eigen::Vector3d los_ned = atlas::rotation_ecef_to_ned(rx_geo) * g.line_of_sight_ecef;
        const double el_rad = std::asin(std::clamp(-los_ned.z(), -1.0, 1.0));
        fusion::SppPathTerms terms;
        terms.corrections.troposphere_m = saastamoinen_dry_m(el_rad);
        terms.corrections.ionosphere_l1_m = 0.0;
        terms.corrections.code_availability = gnss::CorrectionAvailability::Applied;
        terms.correction_context.ionosphere_source = gnss::IonosphereCorrectionSource::ExplicitlyNeglected;
        terms.correction_context.ionosphere_source_id = "unmodeled";
        terms.correction_context.troposphere_source_id = "saastamoinen_dry";
        terms.correction_context.slant_iono_l1_sigma_m = 4.0 / std::max(0.2, std::sin(el_rad));
        return terms;
    };

    const auto tdcp_path = [](const gnss::EpochProductLink& link) -> std::optional<gnss::PathCorrections> {
        if (!std::holds_alternative<gnss::GpsSignalGeometry>(link.geometry)) {
            return std::nullopt;
        }
        const auto& g = std::get<gnss::GpsSignalGeometry>(link.geometry);
        const auto rx_geo = atlas::ecef_to_geodetic(g.antenna.position_ecef_m);
        const Eigen::Vector3d los_ned = atlas::rotation_ecef_to_ned(rx_geo) * g.line_of_sight_ecef;
        const double el_rad = std::asin(std::clamp(-los_ned.z(), -1.0, 1.0));
        gnss::PathCorrections c;
        c.troposphere_m = saastamoinen_dry_m(el_rad);
        c.ionosphere_l1_m = 0.0;
        c.phase_availability = gnss::CorrectionAvailability::Applied;
        return c;
    };

    std::vector<SolvedSppAnchor> spp_anchors;
    spp_anchors.reserve(rawx_records.size());
    std::vector<fusion::TdcpCalibrationInterval> tdcp_intervals;
    tdcp_intervals.reserve(rawx_records.size());

    /* Fallback coarse Earth-surface ECEF seed when NAV-PVT is absent. */
    Eigen::Vector3d pos_seed = pvt_seed_ecef.value_or(Eigen::Vector3d(6378137.0, 0.0, 0.0));
    double clk_seed_m = 0.0;
    std::optional<atlas::GeodeticPosition> origin_geo;
    if (pvt_seed_ecef) {
        origin_geo = atlas::ecef_to_geodetic(*pvt_seed_ecef);
    }

    std::optional<gnss::EpochProductContext> prev_tdcp_ctx;
    std::map<std::pair<SatelliteId, SignalId>, std::pair<std::uint64_t, double>> arc_state;
    std::map<std::pair<SatelliteId, SignalId>, std::int64_t> arc_last_ns;
    std::uint64_t next_arc_id = 1u;

    for (const auto& item : rawx_records) {
        const auto t_rcv = *item.rawx.epoch.measurement_time.gpst;
        std::vector<gnss::EpochLinkRequest> spp_reqs;
        std::vector<gnss::EpochLinkRequest> phase_reqs;
        for (const auto& obs : item.rawx.epoch.observations) {
            if (!obs.has_supported_signal()) {
                continue;
            }
            const bool is_ref_code =
                (obs.signal == SignalId::GpsL1Ca ||
                 obs.signal == SignalId::GalileoE1C ||
                 obs.signal == SignalId::BeidouB1I);
            if (is_ref_code && obs.pseudorange_m.usable()) {
                gnss::EpochLinkRequest r;
                r.observation = obs;
                r.health = gnss::SignalHealth::Healthy;
                r.required = {true, false, false};
                spp_reqs.push_back(std::move(r));
            }
            const bool is_gec =
                (obs.satellite.constellation == Constellation::Gps ||
                 obs.satellite.constellation == Constellation::Galileo ||
                 obs.satellite.constellation == Constellation::Beidou);
            if (is_gec && obs.carrier_phase_cycles.usable()) {
                gnss::EpochLinkRequest r;
                r.observation = obs;
                const auto key = std::make_pair(obs.satellite, obs.signal);
                const double lock_s = obs.tracking.lock_time_s.value_or(0.0);
                auto it = arc_state.find(key);
                bool new_arc = (it == arc_state.end());
                if (!new_arc) {
                    const double dt_gap =
                        static_cast<double>(t_rcv.gpst_ns() - arc_last_ns[key]) * 1e-9;
                    if (dt_gap > 1.5 || dt_gap <= 0.0 || lock_s + 0.05 < it->second.second ||
                        obs.tracking.cycle_slip.value_or(false)) {
                        new_arc = true;
                    }
                }
                if (new_arc) {
                    arc_state[key] = {next_arc_id++, lock_s};
                } else {
                    it->second.second = lock_s;
                }
                arc_last_ns[key] = t_rcv.gpst_ns();
                r.observation.tracking.arc_id = arc_state[key].first;
                r.health = gnss::SignalHealth::Healthy;
                r.required = {false, true, false};
                phase_reqs.push_back(std::move(r));
            }
        }
        if (spp_reqs.size() < 4u) {
            ++out.spp_failed_epochs;
            prev_tdcp_ctx.reset();
            continue;
        }

        gnss::EpochAntennaKinematics seed;
        seed.broadcast = gnss::AntennaKinematics{pos_seed, Eigen::Vector3d::Zero()};
        const auto spp_res = fusion::solve_pseudorange_position_epoch(
            spp_selector, t_rcv, t_rcv, seed, clk_seed_m, spp_reqs, spp_path, spp_policy);
        if (spp_res.status != fusion::SppStatus::Success || !spp_res.solution) {
            ++out.spp_failed_epochs;
            prev_tdcp_ctx.reset();
            continue;
        }
        ++out.spp_solved_epochs;
        const auto& sol = *spp_res.solution;
        pos_seed = sol.position_ecef_m;
        clk_seed_m = sol.clock_bias_m;
        if (!origin_geo) {
            origin_geo = atlas::ecef_to_geodetic(sol.position_ecef_m);
        }

        /* Never mix WireOrder and CalibTagDeembedded anchors or feed duplicate ticks into Chronos. */
        const bool monotonic_anchor_tick =
            spp_anchors.empty() || item.anchor_tick > spp_anchors.back().anchor_tick;
        if (monotonic_anchor_tick) {
            if (options.anchor_mode == TimeAnchorMode::WireOrder) {
                spp_anchors.push_back({
                    sol.reception_time,
                    sol.reception_time,
                    sol.clock_bias_m / kSpeedOfLightMps * 1e3,
                    item.anchor_tick,
                    item.anchor_temp_c,
                    item.rawx.epoch.receiver_clock_reset.value_or(false)
                });
            } else if (item.hardware_latency_s) {
                const auto shift_ns =
                    static_cast<std::int64_t>(std::llround(*item.hardware_latency_s * 1e9));
                ++out.deembedded_anchor_count;
                spp_anchors.push_back({
                    sol.reception_time,
                    sol.reception_time.add_ns(shift_ns),
                    sol.clock_bias_m / kSpeedOfLightMps * 1e3,
                    item.anchor_tick,
                    item.anchor_temp_c,
                    item.rawx.epoch.receiver_clock_reset.value_or(false)
                });
            }
        }

        if (phase_reqs.size() >= 4u) {
            gnss::EpochAntennaKinematics tdcp_ant;
            tdcp_ant.broadcast = gnss::AntennaKinematics{sol.position_ecef_m, Eigen::Vector3d::Zero()};
            const auto sel = tdcp_selector.begin_epoch(
                sol.reception_time, sol.reception_time, tdcp_ant, phase_reqs);
            if (sel.status == gnss::EpochProductStatus::Success && sel.context) {
                if (prev_tdcp_ctx) {
                    const auto tdcp_res = fusion::solve_tdcp_displacement(
                        *prev_tdcp_ctx, *sel.context, tdcp_path, tdcp_policy);
                    if (tdcp_res.status == fusion::TdcpStatus::Success && tdcp_res.solution) {
                        if (auto iv = fusion::make_tdcp_calibration_interval(
                                *tdcp_res.solution, *origin_geo)) {
                            ++out.tdcp_intervals;
                            tdcp_intervals.push_back(*iv);
                        } else {
                            ++out.tdcp_failed_intervals;
                        }
                    } else {
                        ++out.tdcp_failed_intervals;
                    }
                }
                prev_tdcp_ctx = *sel.context;
            } else {
                prev_tdcp_ctx.reset();
            }
        } else {
            prev_tdcp_ctx.reset();
        }
    }

    if (spp_anchors.size() < 12u || tdcp_intervals.size() < 10u || !origin_geo) {
        return finalize();
    }

    /* 4. Run Phase 1.9b ChronosClockTracker over physical GPST anchors. */
    const double span_s =
        static_cast<double>(spp_anchors.back().t_anchor_gpst.gpst_ns() -
                            spp_anchors.front().t_anchor_gpst.gpst_ns()) * 1e-9;
    const double span_ticks =
        static_cast<double>(spp_anchors.back().anchor_tick - spp_anchors.front().anchor_tick);
    if (!std::isfinite(span_s) || span_s <= 1.0 || span_ticks <= 0.0) {
        return finalize();
    }
    out.empirical_rate_ticks_per_s = span_ticks / span_s;
    out.nominal_rate_ticks_per_s =
        options.nominal_rate_ticks_per_s.value_or(out.empirical_rate_ticks_per_s);

    ChronosClockPolicy clock_policy;
    clock_policy.nominal_rate_ticks_per_s = out.nominal_rate_ticks_per_s;
    clock_policy.initial_bias_sigma_s = 0.1;
    clock_policy.initial_drift_sigma_sps = 5e-4;
    clock_policy.measurement_sigma_s = (options.anchor_averaging == 1u) ? 3e-3 : 1.5e-3;
    clock_policy.drift_random_walk_sps_per_sqrt_s = 1.5e-7;
    clock_policy.warmup_duration_s = 30.0;
    clock_policy.warmup_q_multiplier = 4.0;
    clock_policy.reset_mode = ClockResetMode::BiasOnly;
    clock_policy.thermal_feedforward = options.thermal_feedforward;

    ChronosClockTracker tracker(clock_policy);
    std::vector<std::pair<std::int64_t, ChronosClockMapper>> mappers;
    mappers.reserve(spp_anchors.size());
    std::vector<double> innovs_ms;
    std::vector<ClockAnchor> batch;
    batch.reserve(options.anchor_averaging);

    const std::int64_t t0_ns = spp_anchors.front().t_phys.gpst_ns();
    if (outputs.anchors_csv) {
        *outputs.anchors_csv
            << "t_rel_s,tick,temp_c,clk_ms,bias_ms,drift_ppm,innov_ms,nis,sigma_b_ms,sigma_d_ppm\n";
        *outputs.anchors_csv << std::fixed << std::setprecision(6);
    }

    for (std::size_t k = 0; k < spp_anchors.size(); ++k) {
        const auto& a = spp_anchors[k];
        batch.push_back({a.anchor_tick, a.t_anchor_gpst, a.anchor_temp_c, a.clk_reset});
        const bool flush = (batch.size() >= options.anchor_averaging) ||
                           a.clk_reset ||
                           (k + 1u == spp_anchors.size()) ||
                           (k + 1u < spp_anchors.size() && spp_anchors[k + 1u].clk_reset);
        if (!flush) {
            continue;
        }
        const auto upd = (batch.size() == 1u) ? tracker.update(batch.front())
                                              : tracker.update_averaged(batch);
        const double t_rel = static_cast<double>(a.t_phys.gpst_ns() - t0_ns) * 1e-9;
        if (upd.innovation_s && t_rel >= clock_policy.warmup_duration_s) {
            innovs_ms.push_back(*upd.innovation_s * 1e3);
        }
        if ((upd.status == ClockUpdateStatus::Initialized ||
             upd.status == ClockUpdateStatus::Updated)) {
            if (auto mp = tracker.snapshot_mapper(a.anchor_temp_c)) {
                mappers.push_back({a.anchor_tick, *mp});
            }
        }
        if (outputs.anchors_csv) {
            *outputs.anchors_csv << t_rel << ',' << a.anchor_tick << ',';
            if (a.anchor_temp_c) {
                *outputs.anchors_csv << *a.anchor_temp_c;
            }
            *outputs.anchors_csv << ',' << a.clk_bias_ms << ','
                                 << (upd.bias_s * 1e3) << ','
                                 << (upd.total_drift_sps * 1e6) << ',';
            if (upd.innovation_s) {
                *outputs.anchors_csv << (*upd.innovation_s * 1e3);
            }
            *outputs.anchors_csv << ',';
            if (upd.nis) {
                *outputs.anchors_csv << *upd.nis;
            }
            *outputs.anchors_csv << ','
                                 << (std::sqrt(std::max(0.0, upd.covariance(0, 0))) * 1e3) << ','
                                 << (std::sqrt(std::max(0.0, upd.covariance(1, 1))) * 1e6) << '\n';
        }
        batch.clear();
    }

    out.chronos_updates = tracker.update_count();
    out.chronos_final_drift_ppm = tracker.residual_drift_sps() * 1e6;
    if (!innovs_ms.empty()) {
        double sum_sq = 0.0;
        for (const double v : innovs_ms) {
            sum_sq += v * v;
        }
        out.chronos_post_warmup_innov_rms_ms =
            std::sqrt(sum_sq / static_cast<double>(innovs_ms.size()));
    }
    out.final_sync_status = tracker.status();
    if (mappers.empty()) {
        return finalize();
    }

    /* Map all IMU samples to the tracked anchor timeline using nearest local snapshot mapper. */
    std::vector<fusion::ImuCalibrationSample> mapped_imu;
    mapped_imu.reserve(imu_raw.size());
    std::size_t m_idx = 0u;
    for (const auto& s : imu_raw) {
        while (m_idx + 1u < mappers.size() &&
               std::llabs(mappers[m_idx + 1u].first - s.unwrapped_tick) <=
                   std::llabs(mappers[m_idx].first - s.unwrapped_tick)) {
            ++m_idx;
        }
        const GnssTime t_anc = mappers[m_idx].second.map_to_gpst(s.unwrapped_tick);
        if (!mapped_imu.empty() && t_anc.gpst_ns() <= mapped_imu.back().anchor_time.gpst_ns()) {
            continue;
        }
        mapped_imu.push_back({t_anc, s.gyro_radps, s.accel_mps2});
    }

    /* 5. Run Phase 1.9c 21-state Delayed-State TDCP-ESKF dynamic time-offset calibration. */
    fusion::TdcpTimeOffsetPolicy cal_policy;
    cal_policy.gravity_mps2 =
        fusion::normal_gravity_mps2(origin_geo->latitude_rad, origin_geo->ellipsoidal_height_m);
    cal_policy.min_offset_s = options.min_offset_s;
    cal_policy.max_offset_s = options.max_offset_s;
    cal_policy.weighting = options.weighting;
    cal_policy.bootstrap_samples = options.bootstrap_samples;
    cal_policy.bootstrap_seed = options.bootstrap_seed;
    if (options.evaluation_start_rel_s) {
        cal_policy.evaluation_start_time = spp_anchors.front().t_phys.add_ns(
            static_cast<std::int64_t>(std::llround(*options.evaluation_start_rel_s * 1e9)));
    }
    if (options.evaluation_end_rel_s) {
        cal_policy.evaluation_end_time = spp_anchors.front().t_phys.add_ns(
            static_cast<std::int64_t>(std::llround(*options.evaluation_end_rel_s * 1e9)));
    }

    out.calibration = fusion::calibrate_tdcp_time_offset(mapped_imu, tdcp_intervals, cal_policy);
    if (outputs.profile_csv) {
        write_profile_csv(*outputs.profile_csv, out.calibration);
    }
    if (out.calibration.optimal_evaluation) {
        const auto& eval = *out.calibration.optimal_evaluation;
        if (outputs.residuals_csv) {
            write_residuals_csv(*outputs.residuals_csv, eval, t0_ns);
        }
        if (!eval.residuals.empty()) {
            std::vector<double> horiz;
            horiz.reserve(eval.residuals.size());
            for (const auto& r : eval.residuals) {
                horiz.push_back(std::hypot(r.innovation_ned_m.x(), r.innovation_ned_m.y()));
            }
            out.horizontal_p95_m = quantile(horiz, 0.95);
        }
    }

    if (auto handoff = out.calibration.to_physical_offset_calibration(
            ubx_source_id + ":" + time_anchor_mode_name(options.anchor_mode))) {
        if (tracker.set_physical_offset(*handoff)) {
            out.handoff = std::move(handoff);
            out.final_sync_status = tracker.status();
        }
    }

    return finalize();
}

}
