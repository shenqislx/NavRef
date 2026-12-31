cmake_minimum_required(VERSION 3.24)
project(NavRef VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Compatibility for older, pinned upstream CMake projects with CMake 4.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.0 AND NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM)
    set(CMAKE_POLICY_VERSION_MINIMUM 3.10)
endif()

include(CTest)
include(cmake/dependencies.cmake)

option(NAVREF_BYPASS_GPS_L5_HEALTH
    "Admit GPS L5 when the CNAV L5 health bit is set" ON)

add_library(navref_core STATIC
    src/core/version.cpp
    src/core/gnss_time.cpp
    src/core/chronos_clock_mapper.cpp
    src/core/chronos_clock_tracker.cpp
    src/core/signal_id.cpp
    src/core/nav_state.cpp
    src/math/atlas.cpp
    src/math/so3.cpp
    src/math/numerical.cpp
)
target_compile_features(navref_core PUBLIC cxx_std_17)
target_include_directories(navref_core PUBLIC "${PROJECT_SOURCE_DIR}/include")
target_compile_definitions(navref_core PRIVATE NAVREF_VERSION="${PROJECT_VERSION}")
target_link_libraries(navref_core PUBLIC Eigen3::Eigen)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(navref_core PRIVATE -Wall -Wextra -Wpedantic)
endif()

# This is a configure-time provenance snapshot, not an exact source fingerprint.
set(NAVREF_GIT_REVISION "unknown")
set(NAVREF_GIT_DIRTY "unknown")
find_package(Git QUIET)
if(Git_FOUND)
    execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse HEAD
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        OUTPUT_VARIABLE git_revision OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE git_result ERROR_QUIET)
    if(git_result EQUAL 0 AND git_revision MATCHES "^[0-9a-f]+$")
        set(NAVREF_GIT_REVISION "${git_revision}")
        execute_process(COMMAND "${GIT_EXECUTABLE}" status --porcelain
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            OUTPUT_VARIABLE git_status OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE status_result ERROR_QUIET)
        if(status_result EQUAL 0)
            if(git_status STREQUAL "")
                set(NAVREF_GIT_DIRTY "false")
            else()
                set(NAVREF_GIT_DIRTY "true")
            endif()
        endif()
    endif()
endif()

add_library(navref_experiment STATIC
    src/experiment/config.cpp
    src/experiment/logger.cpp
    src/experiment/manifest.cpp
    src/experiment/sensor_audit.cpp
    src/experiment/clock_assessment.cpp
    src/experiment/time_calibration.cpp
    src/experiment/solve.cpp
    src/experiment/nav_pvt_export.cpp
)
target_link_libraries(navref_experiment PUBLIC navref_core
    PRIVATE yaml-cpp::yaml-cpp nlohmann_json::nlohmann_json navref_picosha2)
target_compile_definitions(navref_experiment PRIVATE
    NAVREF_GIT_REVISION="${NAVREF_GIT_REVISION}"
    NAVREF_GIT_DIRTY="${NAVREF_GIT_DIRTY}"
    NAVREF_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}"
    NAVREF_PLATFORM="${CMAKE_SYSTEM_NAME}-${CMAKE_SYSTEM_PROCESSOR}"
    NAVREF_BUILD_TYPE="$<CONFIG>"
)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(navref_experiment PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_library(navref_io STATIC src/io/ubx_reader.cpp src/io/ubx_payload.cpp src/io/ubx_protocol.cpp src/io/nmea_protocol.cpp src/io/rtcm_reader.cpp src/io/rtcm_protocol.cpp src/io/rinex_nav.cpp src/io/ionex_reader.cpp src/io/precise_products_reader.cpp src/io/bias_sinex_reader.cpp)
target_link_libraries(navref_io PUBLIC navref_core)
target_link_libraries(navref_experiment PRIVATE navref_io)
target_include_directories(navref_io PUBLIC "${PROJECT_SOURCE_DIR}/include")
target_compile_features(navref_io PUBLIC cxx_std_17)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(navref_io PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_library(navref_gnss STATIC src/gnss/oracle.cpp src/gnss/signal_bias_store.cpp src/gnss/observation_model.cpp src/gnss/gim.cpp src/gnss/klobuchar.cpp src/gnss/atmosphere.cpp src/gnss/ionosphere.cpp src/gnss/precise_products.cpp src/gnss/precise_bias.cpp src/gnss/precise_observation_model.cpp src/gnss/epoch_products.cpp src/gnss/stochastic_model.cpp src/gnss/doppler_noise.cpp src/gnss/differential.cpp)
target_link_libraries(navref_gnss PUBLIC navref_core)
target_compile_features(navref_gnss PUBLIC cxx_std_17)
target_compile_definitions(navref_gnss PUBLIC
    NAVREF_BYPASS_GPS_L5_HEALTH=$<BOOL:${NAVREF_BYPASS_GPS_L5_HEALTH}>)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(navref_gnss PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_library(navref_estimation STATIC src/estimation/wls.cpp)
target_link_libraries(navref_estimation PUBLIC navref_core)
add_library(navref_ins STATIC
    src/ins/gravity.cpp
    src/ins/imu_increment.cpp
    src/ins/mechanization.cpp
    src/ins/error_model.cpp
)
target_link_libraries(navref_ins PUBLIC navref_core)
add_library(navref_fusion STATIC
    src/fusion/spp.cpp
    src/fusion/doppler.cpp
    src/fusion/position_velocity.cpp
    src/fusion/tdcp.cpp
    src/fusion/tdcp_time_offset_calibrator.cpp
    src/fusion/loosely_coupled_eskf.cpp
    src/fusion/rts_smoother.cpp
    src/fusion/float_rtk.cpp
)
target_link_libraries(navref_fusion PUBLIC navref_estimation navref_gnss navref_ins)
target_link_libraries(navref_experiment PRIVATE navref_fusion)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(navref_estimation PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(navref_ins PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(navref_fusion PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(navref apps/navref.cpp)
target_link_libraries(navref PRIVATE navref_experiment CLI11::CLI11 fmt::fmt)

if(BUILD_TESTING)
    add_executable(navref_tests
        tests/core/smoke_test.cpp
        tests/core/gnss_time_test.cpp
        tests/core/chronos_clock_tracker_test.cpp
        tests/core/observations_test.cpp
        tests/math/atlas_test.cpp
        tests/math/so3_test.cpp
        tests/math/nav_state_test.cpp
        tests/experiment/experiment_test.cpp
        tests/experiment/sensor_audit_test.cpp
        tests/experiment/clock_assessment_test.cpp
        tests/experiment/time_calibration_test.cpp
        tests/experiment/solve_test.cpp
        tests/experiment/nav_pvt_export_test.cpp
        tests/io/ubx_reader_test.cpp
        tests/io/ubx_rawx_test.cpp
        tests/io/ubx_nav_pvt_test.cpp
        tests/io/ubx_esf_test.cpp
        tests/io/rtcm_reader_test.cpp
        tests/io/rtcm_msm_test.cpp
        tests/io/rinex_nav_test.cpp
        tests/gnss/oracle_test.cpp
        tests/gnss/observation_model_test.cpp
        tests/gnss/gim_test.cpp
        tests/gnss/klobuchar_test.cpp
        tests/gnss/atmosphere_test.cpp
        tests/gnss/ionosphere_test.cpp
        tests/gnss/precise_products_test.cpp
        tests/gnss/precise_bias_test.cpp
        tests/gnss/precise_observation_model_test.cpp
        tests/gnss/epoch_products_test.cpp
        tests/gnss/stochastic_model_test.cpp
        tests/gnss/doppler_noise_test.cpp
        tests/gnss/differential_test.cpp
        tests/estimation/wls_test.cpp
        tests/ins/gravity_test.cpp
        tests/ins/mechanization_test.cpp
        tests/ins/error_model_test.cpp
        tests/fusion/spp_test.cpp
        tests/fusion/doppler_test.cpp
        tests/fusion/position_velocity_test.cpp
        tests/fusion/tdcp_test.cpp
        tests/fusion/tdcp_time_offset_calibrator_test.cpp
        tests/fusion/loosely_coupled_eskf_test.cpp
        tests/fusion/rts_smoother_test.cpp
        tests/fusion/float_rtk_test.cpp
    )
    target_link_libraries(navref_tests PRIVATE navref_fusion navref_ins navref_gnss navref_io navref_experiment GTest::gtest_main fmt::fmt yaml-cpp::yaml-cpp nlohmann_json::nlohmann_json)
    include(GoogleTest)
    gtest_discover_tests(navref_tests)
    add_test(NAME doxygen_io_style COMMAND ${CMAKE_COMMAND}
        -DROOT=${PROJECT_SOURCE_DIR} -P ${PROJECT_SOURCE_DIR}/tests/io/doxygen_style.cmake)
    add_test(NAME cli_version COMMAND navref --version)
    add_test(NAME cli_prepare_help COMMAND navref prepare --help)
    add_test(NAME cli_sensor_audit_help COMMAND navref sensor-audit --help)
    add_test(NAME cli_clock_assess_help COMMAND navref clock-assess --help)
    add_test(NAME cli_calibrate_time_help COMMAND navref calibrate-time --help)
    add_test(NAME cli_solve_help COMMAND navref solve --help)
    add_test(NAME cli_export_nav_pvt_help COMMAND navref export-nav-pvt --help)
    add_test(NAME cli_clock_assess_empty COMMAND ${CMAKE_COMMAND}
        -DNAVREF=$<TARGET_FILE:navref> -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/clock-assess-cli-test
        -P ${PROJECT_SOURCE_DIR}/tests/experiment/clock_assessment_cli.cmake)
    add_test(NAME cli_sensor_audit_empty COMMAND ${CMAKE_COMMAND}
        -DNAVREF=$<TARGET_FILE:navref> -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/sensor-audit-cli-test
        -P ${PROJECT_SOURCE_DIR}/tests/experiment/sensor_audit_cli.cmake)
    add_test(NAME cli_calibrate_time_empty COMMAND ${CMAKE_COMMAND}
        -DNAVREF=$<TARGET_FILE:navref> -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/calibrate-time-cli-test
        -P ${PROJECT_SOURCE_DIR}/tests/experiment/time_calibration_cli.cmake)
    add_test(NAME cli_solve_empty COMMAND ${CMAKE_COMMAND}
        -DNAVREF=$<TARGET_FILE:navref> -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/solve-cli-test
        -P ${PROJECT_SOURCE_DIR}/tests/experiment/solve_cli.cmake)
    add_test(NAME cli_export_nav_pvt_empty COMMAND ${CMAKE_COMMAND}
        -DNAVREF=$<TARGET_FILE:navref> -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/export-nav-pvt-cli-test
        -P ${PROJECT_SOURCE_DIR}/tests/experiment/nav_pvt_export_cli.cmake)
endif()
