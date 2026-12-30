#include "navref/experiment/solve.hpp"

#include "navref/core/signal_id.hpp"
#include "navref/experiment/logger.hpp"
#include "navref/experiment/manifest.hpp"
#include "navref/experiment/time_calibration.hpp"
#include "navref/fusion/doppler.hpp"
#include "navref/fusion/loosely_coupled_eskf.hpp"
#include "navref/fusion/rts_smoother.hpp"
#include "navref/fusion/spp.hpp"
#include "navref/fusion/tdcp.hpp"
#include "navref/gnss/atmosphere.hpp"
#include "navref/gnss/epoch_products.hpp"
#include "navref/gnss/klobuchar.hpp"
#include "navref/gnss/oracle.hpp"
#include "navref/gnss/signal_bias_store.hpp"
#include "navref/io/ionex_reader.hpp"
#include "navref/io/rinex_nav.hpp"
#include "navref/io/ubx_protocol.hpp"
#include "navref/math/atlas.hpp"
#include "navref/math/physical_constants.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace navref::experiment {
namespace {

using Json = nlohmann::json;

struct RawImuSample {
    std::int64_t tick{0};
    Eigen::Vector3d gyro_radps{Eigen::Vector3d::Zero()};
    Eigen::Vector3d accel_mps2{Eigen::Vector3d::Zero()};
};

struct RawxEpoch {
    io::RawxResult rawx;
    GnssTime receiver_time{GnssTime::from_gpst_ns(0)};
    std::int64_t anchor_tick{0};
    bool have_anchor{false};
};

struct PvtSample {
    GnssTime time{GnssTime::from_gpst_ns(0)};
    int carrier_solution{0};
    int fix_type{0};
    int satellite_count{0};
    Eigen::Vector3d position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d velocity_ecef_mps{Eigen::Vector3d::Zero()};
    bool usable{false};
};

struct TrajectoryRow {
    GnssTime time{GnssTime::from_gpst_ns(0)};
    std::string stream;
    bool valid{false};
    Eigen::Vector3d position_ecef_m{Eigen::Vector3d::Zero()};
    Eigen::Vector3d velocity_ecef_mps{Eigen::Vector3d::Zero()};
    Eigen::Quaterniond attitude_body_to_ecef{Eigen::Quaterniond::Identity()};
    bool attitude_valid{false};
    Eigen::Vector3d sigma_ecef_m{Eigen::Vector3d::Zero()};
    std::string solution_type;
    int used_satellites{0};
    int spp_status{-1};
    bool doppler_ok{false};
    bool tdcp_ok{false};
    bool zupt{false};
    bool nhc{false};
    double nis_position{0.0};
    bool has_nis{false};
    double outage_s{0.0};
};

struct ClockCalibration {
    double rate_ticks_per_s{0.0};
    double offset_s{0.0};
    std::string sync_status{"Unresolved"};
};

/**
 * @brief Return true when a signal is admitted to the broadcast solve.
 * @param signal Observation signal identity.
 * @return True for the currently supported code/Doppler signals.
 */
bool estimator_code(SignalId signal) {
    return signal == SignalId::GpsL1Ca || signal == SignalId::GpsL5Q ||
           signal == SignalId::GalileoE1C || signal == SignalId::GalileoE5aQ ||
           signal == SignalId::GalileoE5bQ || signal == SignalId::BeidouB1I ||
           signal == SignalId::BeidouB2aPilot || signal == SignalId::QzssL1Ca ||
           signal == SignalId::QzssL5Q || signal == SignalId::GlonassG1Ca;
}

/**
 * @brief Return true for GPS/QZSS L5 signals that need CNAV health screening.
 * @param signal Observation signal identity.
 * @return True for L5Q.
 */
bool l5_code(SignalId signal) {
    return signal == SignalId::GpsL5Q || signal == SignalId::QzssL5Q;
}

/**
 * @brief Compute a dry Saastamoinen slant delay used when atmosphere models are off.
 * @param elevation_rad Satellite elevation in radians.
 * @return Slant hydrostatic delay in metres.
 */
double dry_tropo_m(double elevation_rad) {
    return 2.3 / std::max(0.15, std::sin(elevation_rad));
}

/**
 * @brief Zero path rates after an atmosphere evaluation that leaves rates absent.
 * @param corrections Path delays.
 * @return Corrections with explicit zero rates and applied availability.
 */
gnss::PathCorrections with_zero_rates(gnss::PathCorrections corrections) {
    corrections.ionosphere_l1_rate_mps = 0.0;
    corrections.troposphere_rate_mps = 0.0;
    corrections.code_availability = gnss::CorrectionAvailability::Applied;
    corrections.phase_availability = gnss::CorrectionAvailability::Applied;
    corrections.phase_rate_availability = gnss::CorrectionAvailability::Applied;
    return corrections;
}

/**
 * @brief Recover satellite elevation from a selected broadcast geometry link.
 * @param link Selected epoch product link.
 * @return Elevation in radians, or absence when geometry is unavailable.
 */
std::optional<double> link_elevation_rad(const gnss::EpochProductLink& link) {
    if (!std::holds_alternative<gnss::GpsSignalGeometry>(link.geometry)) {
        return std::nullopt;
    }
    const auto& geometry = std::get<gnss::GpsSignalGeometry>(link.geometry);
    const auto receiver = atlas::ecef_to_geodetic(geometry.antenna.position_ecef_m);
    const Eigen::Vector3d los_ned =
        atlas::rotation_ecef_to_ned(receiver) * geometry.line_of_sight_ecef;
    return std::asin(std::clamp(-los_ned.z(), -1.0, 1.0));
}

/**
 * @brief Test whether a relative epoch time falls inside a configured GNSS outage.
 * @param t_rel_s Seconds since the first RAWX epoch.
 * @param windows Configured outage windows.
 * @return True if GNSS updates must be withheld.
 */
bool in_outage(double t_rel_s, const std::vector<GnssOutageWindow>& windows) {
    for (const auto& window : windows) {
        if (t_rel_s >= window.start_rel_s && t_rel_s < window.start_rel_s + window.duration_s) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Collect a trailing IMU window ending at or after the requested epoch.
 * @param samples Chronological calibrated IMU samples.
 * @param t0 Inclusive start time with a small look-behind margin.
 * @param t1 Inclusive end time.
 * @return Samples covering the requested interval.
 */
std::vector<ins::ImuRateSample> imu_cover(const std::vector<ins::ImuRateSample>& samples,
                                          GnssTime t0, GnssTime t1) {
    std::vector<ins::ImuRateSample> cover;
    for (const auto& sample : samples) {
        if (sample.physical_time < t0.add_ns(-20000000)) {
            continue;
        }
        cover.push_back(sample);
        if (sample.physical_time >= t1) {
            break;
        }
    }
    return cover;
}

/**
 * @brief Decode mixed UBX into RAWX epochs, ESF-RAW IMU samples and NAV-PVT.
 * @param stream Binary receiver log.
 * @param receiver_id Receiver identity.
 * @param source_id Log provenance identifier.
 * @param imu Output unwrapped IMU samples.
 * @param rawx Output RAWX epochs.
 * @param pvt Output NAV-PVT samples.
 * @return Reader statistics.
 */
io::UbxReaderStats decode_ubx(std::istream& stream, const std::string& receiver_id,
                             const std::string& source_id, std::vector<RawImuSample>& imu,
                             std::vector<RawxEpoch>& rawx, std::vector<PvtSample>& pvt) {
    io::UbxReader reader(stream);
    bool have_unwrap = false;
    std::uint32_t prev_tag = 0;
    std::int64_t wrap = 0;
    bool have_imu = false;
    std::int64_t last_imu_tick = 0;
    std::optional<std::int64_t> gps_week;
    std::vector<PvtSample> pending_pvt;
    while (auto record = reader.next_record()) {
        if (!std::holds_alternative<io::UbxFrame>(*record)) {
            continue;
        }
        const auto& frame = std::get<io::UbxFrame>(*record);
        try {
            if (io::is_rawx(frame)) {
                auto decoded = io::decode_rawx(frame, receiver_id, source_id);
                if (decoded.epoch.measurement_time.gpst && decoded.epoch.native_gps_week &&
                    *decoded.epoch.native_gps_week > 0) {
                    gps_week = *decoded.epoch.native_gps_week;
                    if (!pending_pvt.empty()) {
                        for (auto& sample : pending_pvt) {
                            sample.time = GnssTime::from_week_tow(*gps_week, sample.time.gpst_ns());
                            pvt.push_back(sample);
                        }
                        pending_pvt.clear();
                    }
                    RawxEpoch epoch;
                    epoch.receiver_time = *decoded.epoch.measurement_time.gpst;
                    epoch.rawx = std::move(decoded);
                    epoch.have_anchor = have_imu;
                    epoch.anchor_tick = last_imu_tick;
                    if (!rawx.empty() &&
                        epoch.receiver_time.gpst_ns() <= rawx.back().receiver_time.gpst_ns()) {
                        continue;
                    }
                    rawx.push_back(std::move(epoch));
                }
            } else if (io::is_nav_pvt(frame)) {
                const auto decoded = io::decode_nav_pvt(frame, receiver_id, source_id);
                if (decoded.itow_ms >= 604800000u) {
                    continue;
                }
                PvtSample sample;
                sample.time = GnssTime::from_gpst_ns(
                    static_cast<std::int64_t>(decoded.itow_ms) * 1000000LL);
                sample.carrier_solution = static_cast<int>(decoded.carrier_solution);
                sample.fix_type = static_cast<int>(decoded.fix_type);
                sample.satellite_count = decoded.num_sv;
                if (const auto ecef = io::nav_pvt_wgs84_ecef(decoded)) {
                    sample.position_ecef_m = ecef->position_ecef_m;
                    sample.velocity_ecef_mps = ecef->velocity_ecef_mps;
                    sample.usable = true;
                }
                if (gps_week) {
                    sample.time = GnssTime::from_week_tow(*gps_week, sample.time.gpst_ns());
                    pvt.push_back(sample);
                } else {
                    pending_pvt.push_back(sample);
                }
            } else if (io::is_esf(frame) && frame.id.message_id == 0x03u) {
                const auto decoded = io::decode_esf(frame, receiver_id, source_id);
                const auto* raw = std::get_if<io::EsfRaw>(&decoded.payload);
                if (!raw) {
                    continue;
                }
                std::map<std::uint32_t, RawImuSample> grouped;
                std::map<std::uint32_t, unsigned> mask;
                std::vector<std::uint32_t> order;
                for (const auto& entry : raw->measurements) {
                    if (!entry.measurement.value) {
                        continue;
                    }
                    const auto tag = entry.sensor_time_tag;
                    if (!mask.count(tag)) {
                        order.push_back(tag);
                    }
                    auto& sample = grouped[tag];
                    sample.tick = tag;
                    const double value = *entry.measurement.value;
                    switch (entry.measurement.sensor_type) {
                        case io::EsfSensorType::GyroscopeX:
                            sample.gyro_radps.x() = value;
                            mask[tag] |= 1u;
                            break;
                        case io::EsfSensorType::GyroscopeY:
                            sample.gyro_radps.y() = value;
                            mask[tag] |= 2u;
                            break;
                        case io::EsfSensorType::GyroscopeZ:
                            sample.gyro_radps.z() = value;
                            mask[tag] |= 4u;
                            break;
                        case io::EsfSensorType::AccelerometerX:
                            sample.accel_mps2.x() = value;
                            mask[tag] |= 8u;
                            break;
                        case io::EsfSensorType::AccelerometerY:
                            sample.accel_mps2.y() = value;
                            mask[tag] |= 16u;
                            break;
                        case io::EsfSensorType::AccelerometerZ:
                            sample.accel_mps2.z() = value;
                            mask[tag] |= 32u;
                            break;
                        default:
                            break;
                    }
                }
                for (const auto tag : order) {
                    if (mask[tag] != 63u) {
                        continue;
                    }
                    std::int64_t next_wrap = wrap;
                    if (have_unwrap) {
                        const std::uint32_t step = tag - prev_tag;
                        if (step == 0u || step > 0x80000000u) {
                            continue;
                        }
                        if (tag < prev_tag) {
                            next_wrap += (1LL << 32);
                        }
                    }
                    auto sample = grouped[tag];
                    sample.tick = next_wrap + static_cast<std::int64_t>(tag);
                    if (!imu.empty() && sample.tick <= imu.back().tick) {
                        continue;
                    }
                    have_unwrap = true;
                    wrap = next_wrap;
                    prev_tag = tag;
                    last_imu_tick = sample.tick;
                    have_imu = true;
                    imu.push_back(sample);
                }
            }
        } catch (const std::exception&) {
            continue;
        }
    }
    return reader.stats();
}

/**
 * @brief Load a successful calibrate-time JSON summary.
 * @param path Calibration summary path.
 * @return Rate, physical offset and synchronization status.
 * @throws std::runtime_error If the file is not a successful physical calibration.
 */
ClockCalibration load_clock_calibration(const std::filesystem::path& path) {
    std::ifstream stream(path);
    if (!stream) {
        throw std::runtime_error("Cannot open clock calibration JSON");
    }
    const auto json = Json::parse(stream);
    if (json.value("calibration_status", "") != "Success") {
        throw std::runtime_error("Clock calibration JSON is not Success");
    }
    ClockCalibration clock;
    clock.rate_ticks_per_s = json.at("clock_tracker").at("empirical_rate_ticks_per_s").get<double>();
    if (json.contains("physical_offset_handoff") && json["physical_offset_handoff"].is_object()) {
        clock.offset_s = json["physical_offset_handoff"].at("offset_s").get<double>();
    } else {
        clock.offset_s = json.at("calibration").at("optimal_offset_s").get<double>();
    }
    clock.sync_status = json.value("sync_status", "Unresolved");
    if (!(clock.rate_ticks_per_s > 0.0) || !std::isfinite(clock.offset_s) ||
        clock.sync_status != "PhysicalOffsetCalibrated") {
        throw std::runtime_error("Clock calibration JSON is missing a physical offset handoff");
    }
    return clock;
}

/**
 * @brief Require a loaded calibration JSON to name the same UBX and RINEX hashes.
 * @param path Calibration summary path.
 * @param rover Current rover identity.
 * @param navigation Current navigation identity.
 * @throws std::runtime_error If the JSON hashes are present and do not match.
 */
void verify_clock_calibration_inputs(const std::filesystem::path& path, const InputIdentity& rover,
                                     const InputIdentity& navigation) {
    std::ifstream stream(path);
    if (!stream) {
        throw std::runtime_error("Cannot open clock calibration JSON");
    }
    const auto json = Json::parse(stream);
    if (!json.contains("inputs") || !json["inputs"].is_object()) {
        return;
    }
    const auto& inputs = json["inputs"];
    if (inputs.contains("ubx") && inputs["ubx"].contains("sha256") &&
        inputs["ubx"]["sha256"].get<std::string>() != rover.sha256) {
        throw std::runtime_error("Clock calibration JSON UBX hash does not match the solve input");
    }
    if (inputs.contains("rinex_nav") && inputs["rinex_nav"].contains("sha256") &&
        inputs["rinex_nav"]["sha256"].get<std::string>() != navigation.sha256) {
        throw std::runtime_error(
            "Clock calibration JSON RINEX hash does not match the solve input");
    }
}

/**
 * @brief Run the Phase 1.9 time-offset calibrator on the configured inputs.
 * @param config Solve configuration.
 * @return Successful physical clock calibration.
 * @throws std::runtime_error If calibration does not reach PhysicalOffsetCalibrated.
 */
ClockCalibration run_clock_calibration(const SolveConfig& config) {
    std::ifstream ubx(config.experiment.rover, std::ios::binary);
    std::ifstream nav(config.experiment.navigation);
    if (!ubx || !nav) {
        throw std::runtime_error("Cannot reopen inputs for clock calibration");
    }
    TimeCalibrationOptions options;
    options.receiver_id = config.receiver_id;
    const auto result = calibrate_ubx_time_alignment(
        ubx, nav, config.experiment.rover.string(), config.experiment.navigation.string(), options);
    if (result.calibration.status != fusion::TimeOffsetCalibrationStatus::Success ||
        result.final_sync_status != ClockSyncStatus::PhysicalOffsetCalibrated ||
        !(result.empirical_rate_ticks_per_s > 0.0)) {
        throw std::runtime_error("Clock calibration did not reach PhysicalOffsetCalibrated");
    }
    ClockCalibration clock;
    clock.rate_ticks_per_s = result.empirical_rate_ticks_per_s;
    clock.offset_s = result.handoff ? result.handoff->offset_s : result.calibration.optimal_offset_s;
    clock.sync_status = "PhysicalOffsetCalibrated";
    return clock;
}

/**
 * @brief Map unwrapped IMU ticks onto physical GPST using rate and offset.
 * @param imu Unwrapped native IMU samples.
 * @param rawx RAWX epochs used to choose the first IMU/GNSS anchor.
 * @param clock Calibrated rate and offset.
 * @return Chronological IMU rate samples with PhysicalOffsetCalibrated status.
 */
std::vector<ins::ImuRateSample> map_imu(const std::vector<RawImuSample>& imu,
                                        const std::vector<RawxEpoch>& rawx,
                                        const ClockCalibration& clock) {
    std::vector<ins::ImuRateSample> mapped;
    if (rawx.empty() || !rawx.front().have_anchor) {
        return mapped;
    }
    mapped.reserve(imu.size());
    const auto anchor_time = rawx.front().receiver_time;
    const auto anchor_tick = rawx.front().anchor_tick;
    for (const auto& sample : imu) {
        ins::ImuRateSample out;
        const double dt_s =
            static_cast<double>(sample.tick - anchor_tick) / clock.rate_ticks_per_s + clock.offset_s;
        out.physical_time = anchor_time.add_ns(static_cast<std::int64_t>(std::llround(dt_s * 1e9)));
        out.sync_status = ClockSyncStatus::PhysicalOffsetCalibrated;
        out.gyro_radps = sample.gyro_radps;
        out.accel_mps2 = sample.accel_mps2;
        out.native_tick = sample.tick;
        out.clock_segment_id = 1;
        out.valid = true;
        if (!mapped.empty() && out.physical_time <= mapped.back().physical_time) {
            continue;
        }
        mapped.push_back(out);
    }
    return mapped;
}

/**
 * @brief Interpolate NAV-PVT onto a trajectory epoch when both neighbours are usable.
 * @param pvt Chronological PVT samples.
 * @param time Query GPST.
 * @return Interpolated sample, or absence when the query is outside the series.
 */
std::optional<PvtSample> interpolate_pvt(const std::vector<PvtSample>& pvt, GnssTime time) {
    if (pvt.empty()) {
        return std::nullopt;
    }
    auto it = std::lower_bound(pvt.begin(), pvt.end(), time,
                               [](const PvtSample& sample, GnssTime query) {
                                   return sample.time < query;
                               });
    if (it != pvt.end() && it->time == time) {
        return it->usable ? std::optional<PvtSample>(*it) : std::nullopt;
    }
    if (it == pvt.begin() || it == pvt.end()) {
        return std::nullopt;
    }
    const auto& next = *it;
    const auto& prev = *std::prev(it);
    const double dt = next.time.difference_seconds(prev.time);
    if (!(dt > 0.0) || dt > 0.25 || !prev.usable || !next.usable) {
        return std::nullopt;
    }
    const double u = time.difference_seconds(prev.time) / dt;
    PvtSample out = prev;
    out.time = time;
    out.position_ecef_m = (1.0 - u) * prev.position_ecef_m + u * next.position_ecef_m;
    out.velocity_ecef_mps = (1.0 - u) * prev.velocity_ecef_mps + u * next.velocity_ecef_mps;
    out.carrier_solution = (u < 0.5) ? prev.carrier_solution : next.carrier_solution;
    out.fix_type = (u < 0.5) ? prev.fix_type : next.fix_type;
    out.satellite_count = (u < 0.5) ? prev.satellite_count : next.satellite_count;
    out.usable = true;
    return out;
}

/**
 * @brief Compute a linear-interpolated empirical quantile.
 * @param values Sample values.
 * @param q Quantile in [0, 1].
 * @return Quantile, or NaN when empty.
 */
double quantile(std::vector<double> values, double q) {
    if (values.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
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
 * @brief Write JSON through a temporary file and rename it into place.
 * @param destination Output path.
 * @param value JSON content.
 */
void write_json(const std::filesystem::path& destination, const Json& value) {
    auto temporary = destination;
    temporary += ".tmp";
    std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
    stream << value.dump(2) << '\n';
    stream.close();
    if (!stream) {
        throw std::runtime_error("Cannot write " + temporary.string());
    }
    std::filesystem::rename(temporary, destination);
}

/**
 * @brief Serialize the Schema v2 effective configuration.
 * @param config Solve configuration.
 * @return JSON object that is also valid YAML 1.2.
 */
Json effective_solve_config(const SolveConfig& config) {
    Json input{{"rover", config.experiment.rover.string()},
               {"navigation", config.experiment.navigation.string()}};
    if (config.experiment.ionex) {
        input["ionex"] = config.experiment.ionex->string();
    }
    if (config.experiment.clock_calibration) {
        input["clock_calibration"] = config.experiment.clock_calibration->string();
    }
    Json windows = Json::array();
    for (const auto& window : config.gnss_outage_windows) {
        windows.push_back({{"start_rel_s", window.start_rel_s}, {"duration_s", window.duration_s}});
    }
    Json gnss{{"product_mode", product_mode_name(config.product_mode)},
              {"elevation_mask_deg", config.experiment.elevation_mask_deg},
              {"ionosphere", ionosphere_model_name(config.ionosphere)},
              {"weather",
               {{"pressure_hpa", config.weather.pressure_hpa},
                {"temperature_k", config.weather.temperature_k},
                {"relative_humidity", config.weather.relative_humidity}}},
              {"enable_huber", config.enable_huber},
              {"enable_raim", config.enable_raim},
              {"max_pdop", config.max_pdop},
              {"max_residual_rms_m", config.max_residual_rms_m},
              {"min_degrees_of_freedom", config.min_degrees_of_freedom},
              {"reception_time", config.physical_gpst ? "physical_gpst" : "receiver_local_tag"},
              {"receiver_id", config.receiver_id}};
    if (config.gps_minus_utc_s) {
        gnss["gps_minus_utc_s"] = *config.gps_minus_utc_s;
    }
    return {{"schema_version", 2},
            {"input", input},
            {"gnss", gnss},
            {"clock_calibration", {{"mode", clock_calibration_mode_name(config.clock_mode)}}},
            {"ins",
             {{"accel_noise_mps2_per_sqrt_hz", config.ins_noise.accel_noise_mps2_per_sqrt_hz},
              {"gyro_noise_radps_per_sqrt_hz", config.ins_noise.gyro_noise_radps_per_sqrt_hz},
              {"gyro_bias_rw_radps_per_sqrt_s", config.ins_noise.gyro_bias_rw_radps_per_sqrt_s},
              {"accel_bias_rw_mps2_per_sqrt_s", config.ins_noise.accel_bias_rw_mps2_per_sqrt_s},
              {"estimate_lever_arm", config.estimate_lever_arm},
              {"two_stage_alignment", config.two_stage_alignment},
              {"enable_nhc", config.enable_nhc}}},
            {"fusion",
             {{"mode", fusion_solve_mode_name(config.fusion_mode)},
              {"enable_tdcp", config.enable_tdcp},
              {"enable_zupt", config.enable_zupt},
              {"enable_zaru", config.enable_zaru}}},
            {"output",
             {{"directory", config.experiment.output_directory.string()},
              {"reference_point", "antenna"},
              {"log_level", log_level_name(config.experiment.log_level)}}},
            {"evaluation",
             {{"reference", evaluation_reference_name(config.evaluation_reference)},
              {"gnss_outage_windows", windows}}}};
}

/**
 * @brief Write trajectory.csv and quality.csv for one solution stream.
 * @param directory Run directory.
 * @param rows Trajectory epochs.
 */
void write_trajectory_files(const std::filesystem::path& directory,
                            const std::vector<TrajectoryRow>& rows) {
    std::ofstream trajectory(directory / "trajectory.csv");
    std::ofstream quality(directory / "quality.csv");
    if (!trajectory || !quality) {
        throw std::runtime_error("Cannot create trajectory outputs");
    }
    trajectory << "gpst_ns,stream,valid,reference_point,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps,"
                  "qw,qx,qy,qz,attitude_valid,sigma_x_m,sigma_y_m,sigma_z_m,solution_type\n";
    quality << "gpst_ns,stream,used_satellites,spp_status,doppler_ok,tdcp_ok,zupt,nhc,"
               "nis_position,outage_s,sync_status\n";
    trajectory << std::setprecision(17);
    quality << std::setprecision(17);
    for (const auto& row : rows) {
        trajectory << row.time.gpst_ns() << ',' << row.stream << ',' << (row.valid ? 1 : 0)
                   << ",antenna,";
        if (row.valid) {
            trajectory << row.position_ecef_m.x() << ',' << row.position_ecef_m.y() << ','
                       << row.position_ecef_m.z() << ',' << row.velocity_ecef_mps.x() << ','
                       << row.velocity_ecef_mps.y() << ',' << row.velocity_ecef_mps.z() << ',';
            if (row.attitude_valid) {
                trajectory << row.attitude_body_to_ecef.w() << ',' << row.attitude_body_to_ecef.x()
                           << ',' << row.attitude_body_to_ecef.y() << ','
                           << row.attitude_body_to_ecef.z() << ",1,";
            } else {
                trajectory << ",,,,0,";
            }
            trajectory << row.sigma_ecef_m.x() << ',' << row.sigma_ecef_m.y() << ','
                       << row.sigma_ecef_m.z() << ',' << row.solution_type << '\n';
        } else {
            trajectory << ",,,,,,,,,,,,,,invalid\n";
        }
        quality << row.time.gpst_ns() << ',' << row.stream << ',' << row.used_satellites << ','
                << row.spp_status << ',' << (row.doppler_ok ? 1 : 0) << ',' << (row.tdcp_ok ? 1 : 0)
                << ',' << (row.zupt ? 1 : 0) << ',' << (row.nhc ? 1 : 0) << ',';
        if (row.has_nis) {
            quality << row.nis_position;
        }
        quality << ',' << row.outage_s << ','
                << (row.stream == "gnss" ? "Unresolved" : "PhysicalOffsetCalibrated") << '\n';
    }
}

/**
 * @brief Compare a trajectory against NAV-PVT and write evaluation artifacts.
 * @param directory Run directory.
 * @param rows Trajectory epochs.
 * @param pvt NAV-PVT engineering baseline.
 * @param t0 First RAWX receiver time used as the relative-time origin.
 */
void write_evaluation(const std::filesystem::path& directory, const std::vector<TrajectoryRow>& rows,
                      const std::vector<PvtSample>& pvt, GnssTime t0) {
    const auto eval_dir = directory / "evaluation";
    std::filesystem::create_directories(eval_dir);
    std::ofstream comparison(eval_dir / "comparison.csv");
    if (!comparison) {
        throw std::runtime_error("Cannot create evaluation comparison");
    }
    comparison << "gpst_ns,stream,carr_soln,fix_type,horizontal_m,vertical_m,speed_err_mps,"
                  "t_rel_s,heading_err_deg\n";
    comparison << std::setprecision(17);
    std::vector<double> horiz_all;
    std::vector<double> horiz_rtk;
    std::vector<double> vert_rtk;
    for (const auto& row : rows) {
        if (!row.valid) {
            continue;
        }
        const auto ref = interpolate_pvt(pvt, row.time);
        if (!ref || !ref->usable) {
            continue;
        }
        const auto origin = atlas::ecef_to_geodetic(ref->position_ecef_m);
        const atlas::LocalFrame local(origin);
        const auto enu = local.ecef_to_enu(row.position_ecef_m);
        const double horizontal = std::hypot(enu.x(), enu.y());
        const double vertical = enu.z();
        const double speed_err = (row.velocity_ecef_mps - ref->velocity_ecef_mps).norm();
        const Eigen::Matrix3d rotation = atlas::rotation_ecef_to_enu(origin);
        const Eigen::Vector3d est_enu = rotation * row.velocity_ecef_mps;
        const Eigen::Vector3d ref_enu = rotation * ref->velocity_ecef_mps;
        comparison << row.time.gpst_ns() << ',' << row.stream << ',' << ref->carrier_solution << ','
                   << ref->fix_type << ',' << horizontal << ',' << vertical << ',' << speed_err << ','
                   << row.time.difference_seconds(t0) << ',';
        if (est_enu.head<2>().norm() > 1.5 && ref_enu.head<2>().norm() > 1.5) {
            double heading = (std::atan2(est_enu.y(), est_enu.x()) -
                              std::atan2(ref_enu.y(), ref_enu.x())) *
                             180.0 / kPi;
            while (heading > 180.0) {
                heading -= 360.0;
            }
            while (heading < -180.0) {
                heading += 360.0;
            }
            comparison << std::abs(heading);
        }
        comparison << '\n';
        horiz_all.push_back(horizontal);
        if (ref->carrier_solution == 2) {
            horiz_rtk.push_back(horizontal);
            vert_rtk.push_back(vertical);
        }
    }
    auto rms = [](const std::vector<double>& values) {
        if (values.empty()) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        double sum = 0.0;
        for (const double value : values) {
            sum += value * value;
        }
        return std::sqrt(sum / static_cast<double>(values.size()));
    };
    std::ofstream report(eval_dir / "benchmark_report.md");
    if (!report) {
        throw std::runtime_error("Cannot create benchmark report");
    }
    report << "# NavRef solve benchmark\n\n"
           << "NAV-PVT is an engineering comparison baseline, not independent ground truth.\n\n"
           << "- Paired epochs: " << horiz_all.size() << '\n'
           << "- Horizontal median / RMS / P95 (all usable PVT): " << quantile(horiz_all, 0.5)
           << " / " << rms(horiz_all) << " / " << quantile(horiz_all, 0.95) << " m\n"
           << "- RTK Fixed paired epochs: " << horiz_rtk.size() << '\n'
           << "- RTK Fixed horizontal median / RMS / P95: " << quantile(horiz_rtk, 0.5) << " / "
           << rms(horiz_rtk) << " / " << quantile(horiz_rtk, 0.95) << " m\n"
           << "- RTK Fixed vertical median / RMS: " << quantile(vert_rtk, 0.5) << " / "
           << rms(vert_rtk) << " m\n";
}

}

/**
 * @brief Return the canonical name of a solve outcome.
 * @param status Solve status value.
 * @return PascalCase status identifier.
 */
const char* solve_status_name(SolveStatus status) noexcept {
    switch (status) {
        case SolveStatus::Success: return "Success";
        case SolveStatus::InvalidConfig: return "InvalidConfig";
        case SolveStatus::InsufficientData: return "InsufficientData";
        case SolveStatus::ClockCalibrationFailed: return "ClockCalibrationFailed";
        case SolveStatus::NumericalFailure: return "NumericalFailure";
    }
    return "InvalidConfig";
}

/**
 * @brief Execute one Schema v2 navigation solve into a new run directory.
 * @param config Validated Schema v2 solve configuration.
 * @return Solve diagnostics, output hashes and completion status.
 * @throws std::exception If inputs, directory reservation or output writing fail.
 */
SolveResult solve_experiment(const SolveConfig& config) {
    const auto started = std::chrono::steady_clock::now();
    SolveResult result;
    const auto inputs = inspect_inputs(config.experiment);
    const auto& directory = config.experiment.output_directory;
    if (std::filesystem::exists(directory)) {
        throw std::runtime_error("Run directory already exists: " + directory.string());
    }
    std::filesystem::create_directories(directory.parent_path());
    if (!std::filesystem::create_directory(directory)) {
        throw std::runtime_error("Cannot reserve run directory: " + directory.string());
    }

    Json manifest{{"manifest_schema_version", 2},
                  {"run_id", directory.filename().string()},
                  {"status", "solving"},
                  {"algorithm_executed", true},
                  {"inputs", Json::array()}};
    for (const auto& input : inputs) {
        Json item{{"role", input.role},
                  {"format", input.format},
                  {"size_bytes", input.size_bytes},
                  {"sha256", input.sha256},
                  {"path", input.path.string()}};
        manifest["inputs"].push_back(item);
    }
    write_json(directory / "manifest.json", manifest);
    write_json(directory / "config.yaml", effective_solve_config(config));
    std::ofstream log_stream(directory / "run.log", std::ios::binary);
    if (!log_stream) {
        throw std::runtime_error("Cannot open run log");
    }
    Logger logger(log_stream, config.experiment.log_level);
    logger.write(LogLevel::Info, "solve", "Starting Schema v2 navigation solve");

    auto fail = [&](SolveStatus status, const std::string& message) {
        result.status = status;
        logger.write(LogLevel::Error, "solve", message);
        manifest["status"] = "failed";
        manifest["error"] = message;
        manifest["solve_status"] = solve_status_name(status);
        write_json(directory / "manifest.json", manifest);
        result.wall_time_s =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        return result;
    };

    try {
        ClockCalibration clock;
        const bool needs_ins = config.fusion_mode != FusionSolveMode::GnssOnly;
        if (needs_ins) {
            try {
                if (config.clock_mode == ClockCalibrationMode::Load) {
                    clock = load_clock_calibration(*config.experiment.clock_calibration);
                    verify_clock_calibration_inputs(*config.experiment.clock_calibration, inputs[0],
                                                    inputs[1]);
                } else {
                    clock = run_clock_calibration(config);
                }
            } catch (const std::exception& error) {
                return fail(SolveStatus::ClockCalibrationFailed, error.what());
            }
            result.clock_rate_ticks_per_s = clock.rate_ticks_per_s;
            result.clock_offset_s = clock.offset_s;
            result.sync_status = clock.sync_status;
        }

        std::ifstream nav_in(config.experiment.navigation);
        std::ifstream ubx_in(config.experiment.rover, std::ios::binary);
        if (!nav_in || !ubx_in) {
            throw std::runtime_error("Cannot open solve inputs");
        }
        const auto nav = io::read_rinex_nav(nav_in, "solve-nav");
        std::vector<RawImuSample> imu_raw;
        std::vector<RawxEpoch> rawx;
        std::vector<PvtSample> pvt;
        result.reader_stats =
            decode_ubx(ubx_in, config.receiver_id, config.experiment.rover.string(), imu_raw, rawx,
                       pvt);
        result.rawx_epochs = rawx.size();
        result.imu_samples = imu_raw.size();
        result.pvt_samples = pvt.size();
        if (rawx.size() < 4) {
            return fail(SolveStatus::InsufficientData, "Solve requires at least four RAWX epochs");
        }
        if (needs_ins && (imu_raw.size() < 100 || !rawx.front().have_anchor)) {
            return fail(SolveStatus::InsufficientData,
                        "Loosely coupled solve requires ESF-RAW aligned to the first RAWX epoch");
        }

        std::vector<ins::ImuRateSample> imu_samples;
        if (needs_ins) {
            imu_samples = map_imu(imu_raw, rawx, clock);
        }

        std::optional<gnss::GimProvider> gim;
        gnss::BroadcastAtmospherePolicy atmosphere;
        atmosphere.weather = {config.weather.pressure_hpa, config.weather.temperature_k,
                              config.weather.relative_humidity};
        if (config.ionosphere == SolveIonosphereModel::Gim) {
            const int leap = config.gps_minus_utc_s.value_or(nav.leap_seconds.value_or(-1));
            if (leap < 0) {
                throw std::runtime_error("GIM requires gnss.gps_minus_utc_s or RINEX leap seconds");
            }
            std::ifstream ionex_in(*config.experiment.ionex);
            gim.emplace(std::vector<gnss::IonexData>{io::read_ionex(ionex_in, "solve-ionex", leap)});
            atmosphere.ionosphere = gnss::IonosphereModel::Gim;
            atmosphere.gim = &*gim;
            atmosphere.gim_policy.max_gap_s = 7200.0;
        } else if (config.ionosphere == SolveIonosphereModel::Klobuchar) {
            const auto coefficients = gnss::parse_rinex_gps_klobuchar(nav.header_lines);
            if (!coefficients) {
                throw std::runtime_error("Klobuchar requested but RINEX GPSA/GPSB are absent");
            }
            atmosphere.ionosphere = gnss::IonosphereModel::Klobuchar;
            atmosphere.klobuchar = *coefficients;
        }

        gnss::EpochProductPolicy product_policy;
        product_policy.requested_mode = gnss::ProductMode::Broadcast;
        product_policy.ephemeris.availability = gnss::EphemerisAvailability::Offline;
        gnss::Oracle oracle(nav.gps_lnav, nav.gps_cnav, nav.galileo, nav.beidou, nav.qzss_lnav,
                            nav.qzss_cnav, nav.beidou_cnav2, nav.glonass);
        auto cnav = nav.gps_cnav;
        cnav.insert(cnav.end(), nav.qzss_cnav.begin(), nav.qzss_cnav.end());
        gnss::SignalBiasStore biases(cnav);
        gnss::EpochProductSelector spp_selector(oracle, biases, product_policy, std::nullopt);
        gnss::EpochProductSelector dop_selector(oracle, biases, product_policy, std::nullopt);
        gnss::EpochProductSelector tdcp_selector(oracle, biases, product_policy, std::nullopt);

        const double elevation_mask_rad =
            config.experiment.elevation_mask_deg * kPi / 180.0;
        fusion::SppPolicy spp_policy;
        spp_policy.noise.min_elevation_rad = elevation_mask_rad;
        spp_policy.reception_time_convention = config.physical_gpst
                                                   ? fusion::ReceptionTimeConvention::PhysicalGpst
                                                   : fusion::ReceptionTimeConvention::ReceiverLocalTag;
        spp_policy.receiver_id = config.receiver_id;
        spp_policy.estimate_uncalibrated_signal_bias = true;
        if (config.enable_huber) {
            spp_policy.robust.method = fusion::RobustWeighting::Huber;
            spp_policy.robust.huber_threshold = 2.5;
            spp_policy.robust.max_iterations = 8;
        }
        if (config.enable_raim) {
            spp_policy.enable_raim = true;
            spp_policy.raim_false_alarm = 1e-3;
            spp_policy.max_fde_exclusions = 8;
            spp_policy.max_pdop = config.max_pdop;
            spp_policy.max_residual_rms_m = config.max_residual_rms_m;
            spp_policy.min_degrees_of_freedom =
                static_cast<std::size_t>(config.min_degrees_of_freedom);
        }
        fusion::DopplerPolicy doppler_policy;
        doppler_policy.noise.min_elevation_rad = elevation_mask_rad;
        doppler_policy.robust.method = fusion::RobustWeighting::Huber;
        fusion::TdcpPolicy tdcp_policy;
        tdcp_policy.min_elevation_rad = elevation_mask_rad;
        tdcp_policy.robust.method = fusion::RobustWeighting::Huber;

        const bool use_atmosphere = config.ionosphere != SolveIonosphereModel::None;
        const fusion::SppPathEvaluator spp_path =
            [&](const gnss::EpochProductLink& link) -> std::optional<fusion::SppPathTerms> {
            if (use_atmosphere) {
                const auto evaluation = gnss::evaluate_broadcast_atmosphere(link, atmosphere);
                if (!evaluation) {
                    return std::nullopt;
                }
                return fusion::SppPathTerms{evaluation->corrections, std::nullopt,
                                            evaluation->correction_context};
            }
            const auto elevation = link_elevation_rad(link);
            if (!elevation) {
                return std::nullopt;
            }
            fusion::SppPathTerms terms;
            terms.corrections.troposphere_m = dry_tropo_m(*elevation);
            terms.corrections.ionosphere_l1_m = 0.0;
            terms.corrections.code_availability = gnss::CorrectionAvailability::Applied;
            terms.correction_context.ionosphere_source =
                gnss::IonosphereCorrectionSource::ExplicitlyNeglected;
            terms.correction_context.ionosphere_source_id = "unmodeled";
            terms.correction_context.troposphere_source_id = "saastamoinen_dry";
            terms.correction_context.slant_iono_l1_sigma_m =
                4.0 / std::max(0.2, std::sin(*elevation));
            return terms;
        };
        const auto phase_path =
            [&](const gnss::EpochProductLink& link) -> std::optional<gnss::PathCorrections> {
            if (use_atmosphere) {
                const auto corrections = gnss::evaluate_broadcast_path_corrections(link, atmosphere);
                if (!corrections) {
                    return std::nullopt;
                }
                return with_zero_rates(*corrections);
            }
            const auto elevation = link_elevation_rad(link);
            if (!elevation) {
                return std::nullopt;
            }
            gnss::PathCorrections corrections;
            corrections.troposphere_m = dry_tropo_m(*elevation);
            corrections.ionosphere_l1_m = 0.0;
            return with_zero_rates(corrections);
        };
        const fusion::DopplerPathEvaluator doppler_path =
            [&](const gnss::EpochProductLink& link) -> std::optional<fusion::DopplerPathTerms> {
            const auto corrections = phase_path(link);
            if (!corrections) {
                return std::nullopt;
            }
            return fusion::DopplerPathTerms{*corrections};
        };

        Eigen::Vector3d pos_seed = pvt.empty() || !pvt.front().usable
                                       ? Eigen::Vector3d(kWgs84SemiMajorAxisM, 0.0, 0.0)
                                       : pvt.front().position_ecef_m;
        double clk_seed = 0.0;
        double last_clock_m = 0.0;
        GnssTime last_phys = rawx.front().receiver_time;
        const auto t_start = rawx.front().receiver_time;

        fusion::LooselyCoupledEskfPolicy eskf_policy;
        eskf_policy.estimate_lever_arm = config.estimate_lever_arm;
        eskf_policy.noise_policy.accel_noise_mps2_per_sqrt_hz =
            config.ins_noise.accel_noise_mps2_per_sqrt_hz;
        eskf_policy.noise_policy.gyro_noise_radps_per_sqrt_hz =
            config.ins_noise.gyro_noise_radps_per_sqrt_hz;
        eskf_policy.noise_policy.gyro_bias_rw_radps_per_sqrt_s =
            config.ins_noise.gyro_bias_rw_radps_per_sqrt_s;
        eskf_policy.noise_policy.accel_bias_rw_mps2_per_sqrt_s =
            config.ins_noise.accel_bias_rw_mps2_per_sqrt_s;
        fusion::LooselyCoupledEskf eskf(eskf_policy);
        fusion::TwoStageInsAligner aligner;
        fusion::BodyToVehicleMountingCalibrator mounting;
        bool eskf_ready = false;
        bool yaw_aligned = !config.two_stage_alignment;
        bool mounting_ready = false;
        bool calib_unlocked = !config.two_stage_alignment;
        Eigen::Quaterniond body_to_vehicle = Eigen::Quaterniond::Identity();
        std::optional<GnssTime> last_align_imu_time;
        fusion::MnemosyneFilterHistory history;
        bool history_started = false;
        std::optional<gnss::EpochProductContext> prev_tdcp;
        bool tdcp_clone_ready = false;
        double current_outage_s = 0.0;
        std::vector<TrajectoryRow> forward_rows;
        std::vector<TrajectoryRow> gnss_rows;

        for (const auto& epoch : rawx) {
            const double t_rel = epoch.receiver_time.difference_seconds(t_start);
            const bool masked = in_outage(t_rel, config.gnss_outage_windows);
            std::vector<gnss::EpochLinkRequest> spp_reqs, dop_reqs, phase_reqs;
            gnss::SignalBiasPolicy bias_policy;
            bias_policy.availability = gnss::EphemerisAvailability::Offline;
            for (const auto& obs : epoch.rawx.epoch.observations) {
                if (!obs.has_supported_signal()) {
                    continue;
                }
                auto health = gnss::SignalHealth::Healthy;
                if (l5_code(obs.signal)) {
                    health = biases.l5_health(obs.satellite, epoch.receiver_time, epoch.receiver_time,
                                              bias_policy);
                }
                if (estimator_code(obs.signal) && obs.pseudorange_m.usable()) {
                    gnss::EpochLinkRequest request;
                    request.observation = obs;
                    request.health = health;
                    request.required = {true, false, false};
                    spp_reqs.push_back(request);
                }
                if (estimator_code(obs.signal) && obs.doppler_hz.usable()) {
                    gnss::EpochLinkRequest request;
                    request.observation = obs;
                    request.health = health;
                    request.required = {false, false, true};
                    dop_reqs.push_back(request);
                }
                if (obs.carrier_phase_cycles.usable()) {
                    gnss::EpochLinkRequest request;
                    request.observation = obs;
                    request.health = health;
                    request.required = {false, true, false};
                    phase_reqs.push_back(request);
                }
            }

            gnss::EpochAntennaKinematics seed;
            seed.broadcast = gnss::AntennaKinematics{pos_seed, Eigen::Vector3d::Zero()};
            std::optional<fusion::SppSolution> spp_sol;
            int spp_status = -1;
            if (!masked && spp_reqs.size() >= 4) {
                const auto spp = fusion::solve_pseudorange_position_epoch(
                    spp_selector, epoch.receiver_time, epoch.receiver_time, seed, clk_seed, spp_reqs,
                    spp_path, spp_policy);
                spp_status = static_cast<int>(spp.status);
                if (spp.status == fusion::SppStatus::Success && spp.solution) {
                    spp_sol = spp.solution;
                    pos_seed = spp.solution->position_ecef_m;
                    clk_seed = spp.solution->clock_bias_m;
                    last_clock_m = spp.solution->clock_bias_m;
                    last_phys = spp.solution->reception_time;
                    ++result.spp_solved_epochs;
                } else {
                    ++result.spp_failed_epochs;
                }
            } else if (!masked) {
                ++result.spp_failed_epochs;
            }

            GnssTime epoch_phys = last_phys;
            if (spp_sol) {
                epoch_phys = spp_sol->reception_time;
            } else if (config.physical_gpst) {
                epoch_phys = epoch.receiver_time;
            } else {
                epoch_phys = epoch.receiver_time.add_ns(
                    -static_cast<std::int64_t>(std::llround(last_clock_m / kSpeedOfLightMps * 1e9)));
            }

            std::optional<fusion::DopplerSolution> dop_sol;
            if (!masked && spp_sol && dop_reqs.size() >= 4) {
                seed.broadcast =
                    gnss::AntennaKinematics{spp_sol->position_ecef_m, Eigen::Vector3d::Zero()};
                const auto dop = fusion::solve_doppler_velocity_epoch(
                    dop_selector, spp_sol->reception_time, spp_sol->reception_time, seed, dop_reqs,
                    doppler_path, doppler_policy);
                if (dop.status == fusion::DopplerStatus::Success && dop.solution) {
                    dop_sol = dop.solution;
                    ++result.doppler_solved_epochs;
                }
            }

            std::optional<fusion::TdcpSolution> tdcp_sol;
            std::optional<gnss::EpochProductContext> tdcp_ctx;
            if (config.enable_tdcp && !masked && !phase_reqs.empty()) {
                auto selection =
                    tdcp_selector.begin_epoch(epoch_phys, epoch_phys, seed, phase_reqs);
                if (selection.context) {
                    tdcp_ctx = selection.context;
                    if (prev_tdcp) {
                        const auto tdcp = fusion::solve_tdcp_displacement(*prev_tdcp, *tdcp_ctx,
                                                                          phase_path, tdcp_policy);
                        if (tdcp.status == fusion::TdcpStatus::Success && tdcp.solution) {
                            tdcp_sol = tdcp.solution;
                            ++result.tdcp_solved_intervals;
                        }
                    }
                    prev_tdcp = tdcp_ctx;
                } else {
                    prev_tdcp.reset();
                }
            } else {
                prev_tdcp.reset();
            }

            TrajectoryRow gnss_row;
            gnss_row.time = epoch_phys;
            gnss_row.stream = "gnss";
            gnss_row.spp_status = spp_status;
            gnss_row.doppler_ok = static_cast<bool>(dop_sol);
            gnss_row.tdcp_ok = static_cast<bool>(tdcp_sol);
            if (spp_sol) {
                gnss_row.valid = true;
                gnss_row.position_ecef_m = spp_sol->position_ecef_m;
                gnss_row.used_satellites = static_cast<int>(spp_sol->distinct_satellites);
                gnss_row.solution_type = "spp";
                const double sigma = std::sqrt(std::max(0.0, spp_sol->covariance(0, 0)));
                gnss_row.sigma_ecef_m = Eigen::Vector3d::Constant(sigma);
                if (dop_sol) {
                    gnss_row.velocity_ecef_mps = dop_sol->velocity_ecef_mps;
                }
            }
            gnss_rows.push_back(gnss_row);

            if (!needs_ins) {
                continue;
            }

            if (!eskf_ready && spp_sol && dop_sol) {
                std::vector<ins::ImuRateSample> window;
                for (const auto& sample : imu_samples) {
                    const double dt = spp_sol->reception_time.difference_seconds(sample.physical_time);
                    if (dt >= 0.0 && dt <= 1.0) {
                        window.push_back(sample);
                    }
                }
                const auto stat = fusion::detect_static_window(
                    window, spp_sol->position_ecef_m, dop_sol->velocity_ecef_mps.norm());
                if (stat.is_static && window.size() >= 10) {
                    const auto aligned = fusion::align_coarse_leveling(
                        spp_sol->position_ecef_m, dop_sol->velocity_ecef_mps, stat.mean_accel_mps2,
                        stat.mean_gyro_radps, 0.0);
                    fusion::EskfInitialUncertainty uncertainty;
                    if (config.two_stage_alignment) {
                        uncertainty.yaw_sigma_rad = 1.0;
                    }
                    if (aligned &&
                        eskf.initialize(spp_sol->reception_time, aligned->state, uncertainty)) {
                        eskf_ready = true;
                        if (config.two_stage_alignment) {
                            eskf.set_accelerometer_bias_frozen(true);
                            eskf.set_lever_arm_frozen(true);
                            (void)aligner.ingest_static_epoch(spp_sol->reception_time,
                                                              spp_sol->position_ecef_m,
                                                              dop_sol->velocity_ecef_mps, window);
                            last_align_imu_time = window.back().physical_time;
                        }
                    }
                }
            }

            if (config.two_stage_alignment && eskf_ready && !yaw_aligned && dop_sol &&
                last_align_imu_time) {
                auto cover = imu_cover(imu_samples, *last_align_imu_time, epoch_phys);
                if (aligner.ingest_motion_epoch(
                        epoch_phys,
                        spp_sol ? spp_sol->position_ecef_m : eskf.state().position_ecef_m,
                        dop_sol->velocity_ecef_mps, cover)) {
                    last_align_imu_time = epoch_phys;
                }
            }

            TrajectoryRow row;
            row.time = epoch_phys;
            row.stream = "forward";
            row.spp_status = spp_status;
            row.doppler_ok = static_cast<bool>(dop_sol);
            row.tdcp_ok = static_cast<bool>(tdcp_sol);
            if (eskf_ready) {
                bool propagated = false;
                fusion::EskfPropagationResult prop{};
                if (epoch_phys > eskf.current_time()) {
                    auto cover = imu_cover(imu_samples, eskf.current_time(), epoch_phys);
                    if (cover.size() >= 2) {
                        prop = eskf.propagate_to(epoch_phys, cover);
                        if (prop.status == fusion::EskfPropagationStatus::Success) {
                            result.imu_steps += prop.steps_propagated;
                            propagated = true;
                        }
                    }
                }
                if (history_started && propagated) {
                    if (!history.record_prediction(eskf, prop)) {
                        ++result.history_failures;
                    }
                }
                if (config.enable_tdcp && tdcp_sol && tdcp_clone_ready) {
                    if (auto meas = fusion::make_tdcp_displacement_measurement(*tdcp_sol)) {
                        (void)eskf.update_tdcp_displacement(*meas, true);
                    } else {
                        eskf.marginalize_tdcp_clone();
                    }
                    tdcp_clone_ready = false;
                } else if (eskf.has_tdcp_clone()) {
                    eskf.marginalize_tdcp_clone();
                    tdcp_clone_ready = false;
                }
                if (config.two_stage_alignment && !yaw_aligned) {
                    if (const auto ready = aligner.result()) {
                        if (eskf.apply_heading_alignment(ready->yaw.yaw_rad, 0.08)) {
                            yaw_aligned = true;
                        }
                    }
                }
                if (spp_sol) {
                    if (auto meas = fusion::make_gnss_position_measurement(*spp_sol, 1.0)) {
                        const auto update = eskf.update_gnss_position(*meas);
                        row.nis_position = update.nis;
                        row.has_nis = true;
                    }
                    current_outage_s = 0.0;
                } else {
                    current_outage_s += 1.0;
                }
                if (dop_sol) {
                    if (auto meas = fusion::make_gnss_velocity_measurement(*dop_sol, 0.05)) {
                        (void)eskf.update_gnss_velocity(*meas);
                    }
                }
                auto window = imu_cover(imu_samples, eskf.current_time().add_ns(-500000000),
                                        eskf.current_time());
                const double gnss_speed = dop_sol ? dop_sol->velocity_ecef_mps.norm() : 0.0;
                const auto stat = fusion::detect_static_window(
                    window, eskf.state().position_ecef_m, gnss_speed);
                if (stat.is_static) {
                    if (config.enable_zupt) {
                        fusion::ZuptMeasurement zupt;
                        zupt.physical_time = eskf.current_time();
                        (void)eskf.update_zupt(zupt);
                        row.zupt = true;
                    }
                    if (config.enable_zaru) {
                        fusion::ZaruMeasurement zaru;
                        zaru.physical_time = eskf.current_time();
                        zaru.raw_gyro_radps = stat.mean_gyro_radps;
                        (void)eskf.update_zaru(zaru);
                    }
                }
                if (config.two_stage_alignment && yaw_aligned && !calib_unlocked) {
                    const auto yaw_sigma = eskf.heading_sigma_rad();
                    if (yaw_sigma && *yaw_sigma < 5.0 * kPi / 180.0) {
                        eskf.set_accelerometer_bias_frozen(false);
                        eskf.set_lever_arm_frozen(false);
                        calib_unlocked = true;
                    }
                }
                if (config.enable_nhc && yaw_aligned && dop_sol && !mounting_ready &&
                    !stat.is_static) {
                    const Eigen::Vector3d raw_gyro = window.empty()
                                                         ? eskf.state().gyroscope_bias_radps
                                                         : window.back().gyro_radps;
                    const Eigen::Vector3d raw_accel =
                        window.empty() ? Eigen::Vector3d(0.0, 0.0, -9.8) : window.back().accel_mps2;
                    (void)mounting.add_sample(eskf.state(), dop_sol->velocity_ecef_mps, raw_gyro,
                                              raw_accel);
                    if (const auto mounted = mounting.result()) {
                        body_to_vehicle = mounted->body_to_vehicle;
                        mounting_ready = true;
                    }
                }
                if (config.enable_nhc && mounting_ready && !stat.is_static && !dop_sol) {
                    if (eskf.state().velocity_ecef_mps.norm() > 1.5) {
                        fusion::NhcMeasurement nhc;
                        nhc.physical_time = eskf.current_time();
                        nhc.body_to_vehicle = body_to_vehicle;
                        nhc.lateral_sigma_mps = 0.20;
                        nhc.vertical_sigma_mps = 0.25;
                        if (!window.empty()) {
                            nhc.raw_gyro_radps = window.back().gyro_radps;
                        }
                        (void)eskf.update_nhc(nhc);
                        row.nhc = true;
                    }
                }
                ++result.psd_checks;
                const auto diag = eskf.check_covariance();
                if (!diag || !diag->positive_semidefinite) {
                    ++result.psd_failures;
                }
                if (!history_started && (!config.two_stage_alignment || yaw_aligned) &&
                    !eskf.has_tdcp_clone()) {
                    if (history.record_initialized_filter(eskf)) {
                        history_started = true;
                    } else {
                        ++result.history_failures;
                    }
                } else if (history_started && !eskf.has_tdcp_clone()) {
                    if (!history.record_filtered_update(eskf)) {
                        ++result.history_failures;
                    }
                }
                if (config.enable_tdcp && tdcp_ctx && spp_sol) {
                    tdcp_clone_ready = eskf.clone_tdcp_anchor();
                }
                row.time = eskf.current_time();
                row.valid = true;
                row.position_ecef_m = eskf.state().position_ecef_m;
                row.velocity_ecef_mps = eskf.state().velocity_ecef_mps;
                row.attitude_body_to_ecef = eskf.state().attitude_body_to_ecef;
                row.attitude_valid = true;
                const auto covariance = eskf.ins_covariance();
                row.sigma_ecef_m = Eigen::Vector3d(std::sqrt(std::max(0.0, covariance(0, 0))),
                                                   std::sqrt(std::max(0.0, covariance(1, 1))),
                                                   std::sqrt(std::max(0.0, covariance(2, 2))));
                row.solution_type = "loosely_coupled_eskf";
                row.used_satellites = spp_sol ? static_cast<int>(spp_sol->distinct_satellites) : 0;
                row.outage_s = current_outage_s;
            }
            forward_rows.push_back(row);
        }

        if (needs_ins && !eskf_ready) {
            return fail(SolveStatus::InsufficientData,
                        "Loosely coupled solve did not initialize the ESKF");
        }
        std::vector<TrajectoryRow> output_rows =
            needs_ins ? forward_rows : gnss_rows;
        if (config.fusion_mode == FusionSolveMode::LooselyCoupledRts) {
            const fusion::PenelopeRtsSmoother smoother;
            const auto smoothed = smoother.smooth(history);
            result.history_epochs = history.size();
            result.rts_status = smoothed.status == fusion::RtsSmootherStatus::Success ? "Success"
                                                                                     : "Failed";
            if (smoothed.status != fusion::RtsSmootherStatus::Success) {
                return fail(SolveStatus::NumericalFailure, "RTS smoothing failed");
            }
            std::vector<TrajectoryRow> rts_rows;
            for (std::size_t i = 0; i < smoothed.epochs.size(); ++i) {
                const auto& epoch = smoothed.epochs[i];
                const auto contracted =
                    fusion::smoothed_covariance_contracts(history.epochs()[i], epoch, 1e-6);
                if (!contracted || !*contracted) {
                    ++result.rts_contract_failures;
                }
                TrajectoryRow row;
                row.time = epoch.time;
                row.stream = "rts";
                row.valid = true;
                row.position_ecef_m = epoch.state.position_ecef_m;
                row.velocity_ecef_mps = epoch.state.velocity_ecef_mps;
                row.attitude_body_to_ecef = epoch.state.attitude_body_to_ecef;
                row.attitude_valid = true;
                row.sigma_ecef_m =
                    Eigen::Vector3d(std::sqrt(std::max(0.0, epoch.covariance(0, 0))),
                                    std::sqrt(std::max(0.0, epoch.covariance(1, 1))),
                                    std::sqrt(std::max(0.0, epoch.covariance(2, 2))));
                row.solution_type = "loosely_coupled_rts";
                for (const auto& forward : forward_rows) {
                    if (forward.time == epoch.time) {
                        row.used_satellites = forward.used_satellites;
                        row.spp_status = forward.spp_status;
                        row.doppler_ok = forward.doppler_ok;
                        row.tdcp_ok = forward.tdcp_ok;
                        row.zupt = forward.zupt;
                        row.nhc = forward.nhc;
                        row.nis_position = forward.nis_position;
                        row.has_nis = forward.has_nis;
                        row.outage_s = forward.outage_s;
                        break;
                    }
                }
                rts_rows.push_back(row);
            }
            output_rows = std::move(rts_rows);
            write_trajectory_files(directory, forward_rows);
            std::filesystem::rename(directory / "trajectory.csv",
                                    directory / "forward_trajectory.csv");
            std::filesystem::rename(directory / "quality.csv", directory / "forward_quality.csv");
            write_trajectory_files(directory, output_rows);
        } else {
            result.history_epochs = history.size();
            write_trajectory_files(directory, output_rows);
        }

        if (config.evaluation_reference == EvaluationReference::NavPvt) {
            write_evaluation(directory, output_rows, pvt, t_start);
            if (config.fusion_mode == FusionSolveMode::LooselyCoupledRts) {
                write_evaluation(directory / "forward", forward_rows, pvt, t_start);
                std::filesystem::rename(directory / "forward" / "evaluation" / "comparison.csv",
                                        directory / "evaluation" / "forward_comparison.csv");
                std::filesystem::rename(directory / "forward" / "evaluation" / "benchmark_report.md",
                                        directory / "evaluation" / "forward_benchmark_report.md");
                std::filesystem::remove_all(directory / "forward");
            }
        }

        const auto inputs_after = inspect_inputs(config.experiment);
        if (inputs_after.size() != inputs.size()) {
            throw std::runtime_error("Input identity count changed during solve");
        }
        for (std::size_t i = 0; i < inputs.size(); ++i) {
            if (inputs_after[i].sha256 != inputs[i].sha256 ||
                inputs_after[i].size_bytes != inputs[i].size_bytes) {
                throw std::runtime_error("Input changed during solve; outputs are incomplete");
            }
        }
        result.trajectory_epochs = output_rows.size();
        const auto trajectory_id = identify_input("trajectory", "CSV", directory / "trajectory.csv");
        result.trajectory_sha256 = trajectory_id.sha256;
        result.status = SolveStatus::Success;
        result.wall_time_s =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();

        Json summary{{"schema_version", 2},
                     {"solve_status", solve_status_name(result.status)},
                     {"fusion_mode", fusion_solve_mode_name(config.fusion_mode)},
                     {"enable_tdcp", config.enable_tdcp},
                     {"enable_zupt", config.enable_zupt},
                     {"enable_zaru", config.enable_zaru},
                     {"enable_nhc", config.enable_nhc},
                     {"rawx_epochs", result.rawx_epochs},
                     {"imu_samples", result.imu_samples},
                     {"pvt_samples", result.pvt_samples},
                     {"spp_solved_epochs", result.spp_solved_epochs},
                     {"spp_failed_epochs", result.spp_failed_epochs},
                     {"doppler_solved_epochs", result.doppler_solved_epochs},
                     {"tdcp_solved_intervals", result.tdcp_solved_intervals},
                     {"imu_steps", result.imu_steps},
                     {"psd_checks", result.psd_checks},
                     {"psd_failures", result.psd_failures},
                     {"history_epochs", result.history_epochs},
                     {"history_failures", result.history_failures},
                     {"rts_status", result.rts_status},
                     {"rts_contract_failures", result.rts_contract_failures},
                     {"trajectory_epochs", result.trajectory_epochs},
                     {"trajectory_sha256", result.trajectory_sha256},
                     {"first_rawx_gpst_ns", t_start.gpst_ns()},
                     {"clock_rate_ticks_per_s", result.clock_rate_ticks_per_s},
                     {"clock_offset_s", result.clock_offset_s},
                     {"sync_status", result.sync_status},
                     {"wall_time_s", result.wall_time_s},
                     {"experiment_fingerprint", experiment_fingerprint(config.experiment, inputs)}};
        write_json(directory / "solve_summary.json", summary);
        manifest["status"] = "solved";
        manifest["solve_status"] = "Success";
        manifest["trajectory_sha256"] = result.trajectory_sha256;
        write_json(directory / "manifest.json", manifest);
        logger.write(LogLevel::Info, "solve", "Solve completed");
        return result;
    } catch (const std::exception& error) {
        return fail(SolveStatus::NumericalFailure, error.what());
    }
}

}
