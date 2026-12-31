# Scope to the decoder and audit files already migrated to multiline Doxygen.
foreach(path
    include/navref/io/ubx_protocol.hpp src/io/ubx_protocol.cpp
    include/navref/io/nmea_protocol.hpp src/io/nmea_protocol.cpp
    include/navref/io/ubx_reader.hpp src/io/ubx_reader.cpp
    include/navref/io/rtcm_reader.hpp src/io/rtcm_reader.cpp
    include/navref/io/rtcm_protocol.hpp src/io/rtcm_protocol.cpp
    include/navref/experiment/sensor_audit.hpp src/experiment/sensor_audit.cpp
    include/navref/experiment/clock_assessment.hpp src/experiment/clock_assessment.cpp
    include/navref/experiment/nav_pvt_export.hpp src/experiment/nav_pvt_export.cpp
    tests/experiment/clock_assessment_test.cpp
    tests/experiment/sensor_audit_test.cpp tests/experiment/nav_pvt_export_test.cpp
    tests/io/ubx_reader_test.cpp
    tests/io/ubx_rawx_test.cpp tests/io/ubx_nav_pvt_test.cpp tests/io/ubx_esf_test.cpp
    tests/io/rtcm_reader_test.cpp tests/io/rtcm_msm_test.cpp)
    file(READ "${ROOT}/${path}" contents)
    string(FIND "${contents}" [=[*/\n]=] bad)
    if(NOT bad EQUAL -1)
        message(FATAL_ERROR "Literal newline after comment in ${path}")
    endif()
    file(STRINGS "${ROOT}/${path}" lines)
    foreach(line IN LISTS lines)
        if(line MATCHES "^[ \t]*(/\\*\\*|\\*)[^\n]*@[A-Za-z]+[^\n]*@[A-Za-z]+")
            message(FATAL_ERROR "Multiple Doxygen commands in ${path}: ${line}")
        endif()
    endforeach()
endforeach()
