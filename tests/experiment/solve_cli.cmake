if(EXISTS "${WORK_DIR}")
    file(REMOVE_RECURSE "${WORK_DIR}")
endif()
file(MAKE_DIRECTORY "${WORK_DIR}")
file(WRITE "${WORK_DIR}/rover.ubx" "abc")
file(WRITE "${WORK_DIR}/nav.rnx"
    "     3.05                                                           RINEX VERSION / TYPE\n"
    "                                                            END OF HEADER\n")
file(WRITE "${WORK_DIR}/config.yaml"
    "schema_version: 2\ninput:\n  rover: rover.ubx\n  navigation: nav.rnx\nfusion:\n  mode: gnss_only\noutput:\n  directory: result\n")
execute_process(COMMAND "${NAVREF}" solve --config "${WORK_DIR}/config.yaml"
    RESULT_VARIABLE solve_result)
if(solve_result EQUAL 0)
    message(FATAL_ERROR "solve unexpectedly succeeded on an empty synthetic log")
endif()
if(NOT EXISTS "${WORK_DIR}/result/manifest.json")
    message(FATAL_ERROR "solve did not write a failed manifest")
endif()
