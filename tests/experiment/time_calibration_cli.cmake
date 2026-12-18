file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(WRITE "${WORK_DIR}/empty.ubx" "")
file(WRITE "${WORK_DIR}/empty.rnx"
"     3.05           N: GNSS NAV DATA    M: MIXED            RINEX VERSION / TYPE\n"
"                                                            END OF HEADER\n")

execute_process(
    COMMAND "${NAVREF}" calibrate-time
        --ubx "${WORK_DIR}/empty.ubx"
        --nav "${WORK_DIR}/empty.rnx"
        --output-dir "${WORK_DIR}/out"
    RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE error)
if(NOT result EQUAL 2)
    message(FATAL_ERROR "Expected insufficient data exit 2: ${result} ${output} ${error}")
endif()

foreach(name time_calibration_profile.csv time_calibration_residuals.csv chronos_anchors.csv time_calibration_summary.json)
    if(NOT EXISTS "${WORK_DIR}/out/${name}")
        message(FATAL_ERROR "Missing ${name}")
    endif()
endforeach()

file(READ "${WORK_DIR}/out/time_calibration_summary.json" json)
string(JSON status GET "${json}" calibration_status)
string(JSON sync GET "${json}" sync_status)
string(JSON sha GET "${json}" inputs ubx sha256)
if(NOT status STREQUAL "InsufficientData" OR NOT sync STREQUAL "Unresolved" OR
   NOT sha STREQUAL "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855")
    message(FATAL_ERROR "Invalid calibration summary JSON: status=${status} sync=${sync} sha=${sha}")
endif()
