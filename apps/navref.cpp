#include "navref/core/version.hpp"
#include "navref/experiment/config.hpp"
#include "navref/experiment/manifest.hpp"
#include "navref/experiment/sensor_audit.hpp"
#include "navref/experiment/clock_assessment.hpp"
#include "navref/experiment/time_calibration.hpp"
#include "navref/experiment/nav_pvt_export.hpp"
#include "navref/experiment/solve.hpp"
#include <fstream>
#include <stdexcept>

#include <CLI/CLI.hpp>
#include <fmt/format.h>

#include <exception>
#include <filesystem>
#include <string>

/**
 * @brief Run the NavRef command-line interface.
 * @param argc Number of command-line arguments.
 * @param argv Command-line argument vector.
 * @return Zero on success, nonzero on argument, input or execution failure.
 */
int main(int argc, char** argv) {
    using namespace navref::experiment;
    CLI::App app{"Offline GNSS/INS reference navigation"};
    app.set_version_flag("--version", [] { return fmt::format("NavRef {}", navref::version()); });
    app.require_subcommand(0, 1);

    std::string validate_path;
    auto* validate = app.add_subcommand("validate", "Validate configuration and input availability");
    validate->add_option("--config", validate_path)->required();

    std::string inspect_path;
    auto* inspect = app.add_subcommand("inspect", "Identify input files without decoding");
    inspect->add_option("--config", inspect_path)->required();

    std::string prepare_path;
    std::string output_override;
    std::string log_override;
    auto* prepare = app.add_subcommand("prepare", "Prepare experiment metadata without solving");
    prepare->add_option("--config", prepare_path)->required();
    auto* output_option = prepare->add_option("--output-dir", output_override);
    auto* log_option = prepare->add_option("--log-level", log_override);

    std::string audit_input,audit_dir,audit_receiver="f9k",audit_capture;
    auto* audit=app.add_subcommand("sensor-audit","Export native GNSS/IMU timing diagnostics");
    audit->add_option("--input",audit_input)->required();
    audit->add_option("--output-dir",audit_dir)->required();
    audit->add_option("--receiver-id",audit_receiver);
    audit->add_option("--capture-config",audit_capture,"Optional JSON capture metadata");

    std::string clock_input,clock_dir,clock_receiver="f9k";
    std::uint32_t meas_reorder_ticks=0;
    bool export_timebase=false;
    auto* assess=app.add_subcommand("clock-assess","Bounded-memory long-duration clock diagnostics");
    assess->add_option("--input",clock_input)->required();
    assess->add_option("--output-dir",clock_dir)->required();
    assess->add_option("--receiver-id",clock_receiver);
    assess->add_flag("--export-timebase",export_timebase,"Export native timebase observations for offline candidate association");
    assess->add_option("--meas-reorder-ticks",meas_reorder_ticks,"Opt-in native MEAS per-axis reorder horizon; disables MEAS RAWX pairing")->check(CLI::Range(0,10000));

    std::string cal_ubx,cal_nav,cal_dir,cal_receiver="f9k",cal_anchor_mode="wire",cal_weighting="student-t";
    double cal_nominal_rate=0.0,cal_min_offset=-0.5,cal_max_offset=0.5,cal_eval_start=0.0,cal_eval_end=0.0;
    std::size_t cal_anchor_avg=1,cal_bootstrap=2000;
    auto* calibrate=app.add_subcommand("calibrate-time","Calibrate physical IMU-to-GNSS time offset via 21-state TDCP-ESKF");
    calibrate->add_option("--ubx",cal_ubx,"Input binary UBX recording (ESF-RAW + RXM-RAWX)")->required();
    calibrate->add_option("--nav",cal_nav,"Input RINEX 3.04/3.05 or 4.00-4.02 multi-GNSS broadcast ephemeris")->required();
    calibrate->add_option("--output-dir",cal_dir,"New or empty output directory")->required();
    calibrate->add_option("--receiver-id",cal_receiver,"Receiver identity");
    auto* cal_rate_opt=calibrate->add_option("--nominal-rate",cal_nominal_rate,"Optional nominal oscillator rate in tick/s");
    calibrate->add_option("--anchor-mode",cal_anchor_mode,"Anchor pairing mode: wire or calib-tag")->check(CLI::IsMember({"wire","calib-tag"}));
    calibrate->add_option("--weighting",cal_weighting,"Robust kernel: student-t or smooth-huber")->check(CLI::IsMember({"student-t","smooth-huber"}));
    calibrate->add_option("--anchor-averaging",cal_anchor_avg,"Consecutive SPP anchors averaged per Chronos update")->check(CLI::Range(1,600));
    calibrate->add_option("--min-offset",cal_min_offset,"Minimum offset search bound in seconds");
    calibrate->add_option("--max-offset",cal_max_offset,"Maximum offset search bound in seconds");
    calibrate->add_option("--bootstrap-samples",cal_bootstrap,"Stationary 5 s block-bootstrap sample count");
    auto* cal_eval_start_opt=calibrate->add_option("--eval-start-s",cal_eval_start,"Optional evaluation window start relative to first SPP epoch (s)");
    auto* cal_eval_end_opt=calibrate->add_option("--eval-end-s",cal_eval_end,"Optional evaluation window end relative to first SPP epoch (s)");

    std::string solve_path;
    std::string solve_output_override;
    std::string solve_log_override;
    auto* solve = app.add_subcommand("solve", "Run a Schema v2 GNSS/INS solve and write a trajectory");
    solve->add_option("--config", solve_path)->required();
    auto* solve_output_option = solve->add_option("--output-dir", solve_output_override);
    auto* solve_log_option = solve->add_option("--log-level", solve_log_override);

    std::string export_trajectory;
    std::string export_quality;
    std::string export_output;
    int export_gps_minus_utc_s = 18;
    auto* export_pvt = app.add_subcommand(
        "export-nav-pvt", "Convert a solve trajectory into UBX-NAV-PVT interchange frames");
    export_pvt->add_option("--trajectory", export_trajectory, "Schema v2 trajectory.csv")
        ->required();
    export_pvt->add_option("--output", export_output, "Destination UBX file")->required();
    export_pvt->add_option("--quality", export_quality, "Optional quality.csv for satellite counts");
    export_pvt->add_option("--gps-minus-utc-s", export_gps_minus_utc_s, "GPST minus UTC in seconds")
        ->check(CLI::Range(0, 64));

    CLI11_PARSE(app, argc, argv);
    try {
        if (*validate) {
            const auto config = load_config(validate_path);
            validate_inputs(config);
            fmt::print("Configuration and input availability validated; format not decoded.\n");
        } else if (*inspect) {
            const auto config = load_config(inspect_path);
            for (const auto& input : inspect_inputs(config)) {
                fmt::print("{} {} bytes sha256={}\n", input.role, input.size_bytes, input.sha256);
            }
        } else if (*prepare) {
            ConfigOverrides overrides;
            if (output_option->count()) {
                overrides.output_directory = std::filesystem::path(output_override);
            }
            if (log_option->count()) {
                overrides.log_level = parse_log_level(log_override);
            }
            const auto config = load_config(prepare_path, overrides);
            prepare_experiment(config);
            fmt::print("Prepared {} (no navigation solver executed)\n", config.output_directory.string());
        } else if (*audit) {
            const auto identity=identify_input("sensor_log","UBX",audit_input);
            std::ifstream input(audit_input,std::ios::binary);
            if(!input)throw std::runtime_error("Cannot open UBX input");
            const std::filesystem::path dir(audit_dir);
            if(std::filesystem::exists(dir) && !std::filesystem::is_empty(dir))
                throw std::runtime_error("Audit output directory must be new or empty");
            std::filesystem::create_directories(dir);
            std::ofstream sensors(dir/"sensor_samples.csv"),gnss(dir/"gnss_time.csv"),
                frames(dir/"sensor_frames.csv"),summary(dir/"timing_summary.csv"),diagnostics(dir/"diagnostics.csv"),
                segments(dir/"clock_segments.csv"),windows(dir/"timing_windows.csv"),histogram(dir/"interval_histogram.csv"),
                epochs(dir/"sensor_epochs.csv"),association(dir/"raw_meas_association.csv"),
                pvt(dir/"navigation_pvt.csv"),attitude(dir/"navigation_attitude.csv"),
                dynamics(dir/"ins_dynamics.csv"),alignment(dir/"sensor_alignment.csv"),clock(dir/"receiver_clock.csv"),nmea(dir/"nmea_fix.csv"),configuration(dir/"receiver_configuration.csv"),clock_consistency(dir/"receiver_clock_consistency.csv");
            for(auto* stream:{&sensors,&gnss,&frames,&summary,&diagnostics,&segments,&windows,&histogram,
                &epochs,&association,&pvt,&attitude,&dynamics,&alignment,&clock,&nmea,&configuration,&clock_consistency})
                if(!*stream)throw std::runtime_error("Cannot create audit outputs");
            const auto result=audit_sensor_timing(input,audit_receiver,audit_input,
                {sensors,gnss,frames,summary,diagnostics,segments,windows,histogram,epochs,association,pvt,attitude,dynamics,alignment,clock,nmea,configuration,clock_consistency});
            for(auto* stream:{&sensors,&gnss,&frames,&summary,&diagnostics,&segments,&windows,&histogram,
                &epochs,&association,&pvt,&attitude,&dynamics,&alignment,&clock,&nmea,&configuration,&clock_consistency}) {
                stream->close();if(!*stream)throw std::runtime_error("Cannot flush audit outputs");
            }
            if(result.reader.bytes_read!=identity.size_bytes ||
               identify_input("sensor_log","UBX",audit_input).sha256!=identity.sha256)
                throw std::runtime_error("UBX input changed during audit; outputs are incomplete");
            write_sensor_audit_summary(dir/"audit_summary.json",identity,audit_receiver,result,audit_capture);
            fmt::print("Audit status={} RAWX={} ESF-RAW={} ESF-MEAS={} NAV-CLOCK={} decode failures={} checksum failures={} truncated candidates={}\n",
                sensor_audit_status_name(result.status),result.rawx_frames,result.raw_frames,result.meas_frames,result.clock_frames,
                result.decode_failures,result.reader.checksum_failures,result.reader.truncated_candidates);
            fmt::print("Native timing audit written to {}. Absolute sensor-to-GPST mapping unresolved.\n",dir.string());
            if(result.status==SensorAuditStatus::NoUsableData)return 2;
            if(result.status==SensorAuditStatus::PartialData)return 3;
        } else if (*assess) {
            const auto identity=identify_input("sensor_log","UBX",clock_input);
            std::ifstream input(clock_input,std::ios::binary);
            if(!input)throw std::runtime_error("Cannot open receiver log");
            const std::filesystem::path dir(clock_dir);
            if(std::filesystem::exists(dir)&&!std::filesystem::is_empty(dir))
                throw std::runtime_error("Assessment output directory must be new or empty");
            std::filesystem::create_directories(dir);
            std::ofstream segments(dir/"clock_segments.csv"),windows(dir/"clock_rate_windows.csv"),
                uptime(dir/"uptime_fit.csv"),events(dir/"clock_events.csv"),models(dir/"clock_models.csv"),
                validation(dir/"clock_model_validation.csv"),calibrated(dir/"calibrated_tag_fit.csv"),
                sequence(dir/"meas_sequence.csv"),event_summary(dir/"clock_event_summary.csv");
            for(auto* stream:{&segments,&windows,&uptime,&events,&models,&validation,&calibrated,&sequence,&event_summary})
                if(!*stream)throw std::runtime_error("Cannot create clock assessment outputs");
            std::ofstream timebase;
            if(export_timebase){timebase.open(dir/"timebase_observations.csv");if(!timebase)throw std::runtime_error("Cannot create timebase output");}
            const auto result=assess_clocks(input,clock_receiver,clock_input,{segments,windows,uptime,events,models,validation,calibrated,sequence,event_summary,export_timebase?&timebase:nullptr},meas_reorder_ticks);
            if(export_timebase){timebase.close();if(!timebase)throw std::runtime_error("Cannot flush timebase output");}
            for(auto* stream:{&segments,&windows,&uptime,&events,&models,&validation,&calibrated,&sequence,&event_summary}) {
                stream->close();if(!*stream)throw std::runtime_error("Cannot flush clock assessment outputs");
            }
            if(result.reader.bytes_read!=identity.size_bytes||
               identify_input("sensor_log","UBX",clock_input).sha256!=identity.sha256)
                throw std::runtime_error("Input changed during assessment");
            write_clock_assessment_summary(dir/"clock_summary.json",identity,clock_receiver,result);
            fmt::print("RAWX timed={} STATUS valid={} NAV-CLOCK={} sensor streams={} rate windows={} uptime fits={}\n",
                result.rawx_timed,result.status_valid,result.clock_frames,result.sensor_streams,result.rate_windows,result.uptime_fits);
            fmt::print("Native cadence RAW/MEAS={}/{}; sufficient rate models RAW/MEAS={}/{}; validated coverage RAW/MEAS={}/{}\n",
                result.raw_cadence_segments,result.meas_cadence_segments,result.raw_rate_models,result.meas_rate_models,
                result.raw_validated_models,result.meas_validated_models);
            fmt::print("Diagnostic output: {}. Sensor-to-GPST synchronization unresolved.\n",dir.string());
            if(!result.rawx_timed&&!result.sensor_streams&&!result.status_valid&&!result.calibrated_tags)return 2;
            if(!result.basic_coverage||result.decode_failures||result.empty_esf_meas||result.meas_late_dropped||result.meas_buffer_overflows||result.reader.discarded_bytes||
                result.reader.checksum_failures||result.reader.truncated_candidates||
                result.reader.oversized_candidates||result.reader.invalid_nmea_candidates)return 3;
        } else if (*calibrate) {
            const auto ubx_id=identify_input("sensor_log","UBX",cal_ubx);
            const auto nav_id=identify_input("broadcast_ephemeris","RINEX_NAV",cal_nav);
            std::ifstream ubx_in(cal_ubx,std::ios::binary);
            if(!ubx_in)throw std::runtime_error("Cannot open UBX input");
            std::ifstream nav_in(cal_nav);
            if(!nav_in)throw std::runtime_error("Cannot open RINEX navigation input");
            const std::filesystem::path dir(cal_dir);
            if(std::filesystem::exists(dir)&&!std::filesystem::is_empty(dir))
                throw std::runtime_error("Calibration output directory must be new or empty");
            std::filesystem::create_directories(dir);
            std::ofstream profile(dir/"time_calibration_profile.csv"),
                residuals(dir/"time_calibration_residuals.csv"),
                anchors(dir/"chronos_anchors.csv");
            for(auto* stream:{&profile,&residuals,&anchors})
                if(!*stream)throw std::runtime_error("Cannot create calibration outputs");
            TimeCalibrationOptions opts;
            opts.receiver_id=cal_receiver;
            if(cal_rate_opt->count())opts.nominal_rate_ticks_per_s=cal_nominal_rate;
            opts.anchor_mode=(cal_anchor_mode=="calib-tag")
                ?TimeAnchorMode::CalibTagDeembedded:TimeAnchorMode::WireOrder;
            opts.weighting=(cal_weighting=="smooth-huber")
                ?navref::fusion::CalibrationWeighting::SmoothHuber
                :navref::fusion::CalibrationWeighting::StudentT;
            opts.anchor_averaging=cal_anchor_avg;
            opts.min_offset_s=cal_min_offset;
            opts.max_offset_s=cal_max_offset;
            opts.bootstrap_samples=cal_bootstrap;
            if(cal_eval_start_opt->count())opts.evaluation_start_rel_s=cal_eval_start;
            if(cal_eval_end_opt->count())opts.evaluation_end_rel_s=cal_eval_end;
            const auto result=calibrate_ubx_time_alignment(
                ubx_in,nav_in,cal_ubx,cal_nav,opts,{&profile,&residuals,&anchors});
            for(auto* stream:{&profile,&residuals,&anchors}) {
                stream->close();if(!*stream)throw std::runtime_error("Cannot flush calibration outputs");
            }
            if(result.reader_stats.bytes_read!=ubx_id.size_bytes||
               identify_input("sensor_log","UBX",cal_ubx).sha256!=ubx_id.sha256||
               identify_input("broadcast_ephemeris","RINEX_NAV",cal_nav).sha256!=nav_id.sha256)
                throw std::runtime_error("Input changed during calibration; outputs are incomplete");
            write_time_calibration_summary(dir/"time_calibration_summary.json",ubx_id,nav_id,opts,result);
            fmt::print("Calibration status={} sync_status={} SPP={} TDCP={} IMU={} anchor_mode={}\n",
                time_offset_calibration_status_name(result.calibration.status),
                clock_sync_status_name(result.final_sync_status),
                result.spp_solved_epochs,result.tdcp_intervals,result.imu_samples,
                time_anchor_mode_name(opts.anchor_mode));
            if(result.hardware_latency_median_ms) {
                fmt::print("Hardware stream latency (ESF-MEAS calibTtag - NAV-STATUS msss): median={:.2f} ms (n={})\n",
                    *result.hardware_latency_median_ms,result.hardware_latency_samples);
            }
            if(result.calibration.status==navref::fusion::TimeOffsetCalibrationStatus::Success) {
                fmt::print("Calibrated offset={:.3f} +/- {:.3f} ms (bootstrap={:.3f} +/- {:.3f} ms, 95% CI [{:.3f}, {:.3f}] ms) in {:.2f} s\n",
                    result.calibration.optimal_offset_s*1e3,result.calibration.profile_sigma_s*1e3,
                    result.calibration.bootstrap_median_s*1e3,result.calibration.bootstrap_sigma_s*1e3,
                    result.calibration.ci95_low_s*1e3,result.calibration.ci95_high_s*1e3,
                    result.wall_time_s);
                return 0;
            }
            return 2;
        } else if (*solve) {
            ConfigOverrides overrides;
            if (solve_output_option->count()) {
                overrides.output_directory = std::filesystem::path(solve_output_override);
            }
            if (solve_log_option->count()) {
                overrides.log_level = parse_log_level(solve_log_override);
            }
            const auto config = load_solve_config(solve_path, overrides);
            const auto result = solve_experiment(config);
            fmt::print("Solve status={} fusion={} RAWX={} SPP={}/{} trajectory={} sha256={}\n",
                       solve_status_name(result.status),
                       fusion_solve_mode_name(config.fusion_mode),
                       result.rawx_epochs, result.spp_solved_epochs, result.spp_failed_epochs,
                       result.trajectory_epochs, result.trajectory_sha256);
            if (result.status != SolveStatus::Success) {
                return 2;
            }
        } else if (*export_pvt) {
            const auto result = export_trajectory_nav_pvt(
                export_trajectory, export_output, export_quality, export_gps_minus_utc_s);
            fmt::print("Wrote {} NAV-PVT epochs to {} (skipped {})\n", result.epochs_written,
                       export_output, result.epochs_skipped);
        } else {
            fmt::print("{}", app.help());
        }
        return 0;
    } catch (const std::exception& error) {
        fmt::print(stderr, "NavRef: {}\n", error.what());
        return 1;
    }
}
