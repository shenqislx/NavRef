#include "navref/io/rinex_nav.hpp"

#include <gtest/gtest.h>

#include <array>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

namespace navref::io {
namespace {

/**
 * @brief Build a fixed-column navigation header.
 * @param version RINEX version text.
 * @param system File constellation or mixed code.
 * @return Header ending in a newline.
 */
std::string header(const std::string& version, char system = 'M') {
    std::string first(60, ' ');
    first.replace(0, 9, "     " + version);
    first[20] = 'N';
    first[40] = system;
    return first + "RINEX VERSION / TYPE\n" +
           std::string(60, ' ') + "END OF HEADER\n";
}

/**
 * @brief Format a synthetic 19-character scientific notation field.
 * @param value Numeric field.
 * @param exponent Desired exponent letter (D or E).
 * @return Fixed-width field.
 */
std::string number(double value, char exponent = 'D') {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::uppercase << std::scientific << std::setprecision(12) << std::setw(19)
        << value;
    auto result = out.str();
    result[result.find('E')] = exponent;
    return result;
}

/**
 * @brief Construct a GPS LNAV fixture with independently chosen values.
 * @param epoch First 23 characters, including satellite and calendar.
 * @param week Full GPS week corresponding to TOE.
 * @param toe Seconds of week.
 * @param transmission Week-relative message availability time.
 * @param fit Fit interval in hours.
 * @return Eight GPS navigation lines with D exponents.
 */
std::string gps_record(const std::string& epoch = "G12 2020 01 05 00 00 00",
                       int week = 2087, double toe = 0.0,
                       const std::string& transmission = number(-30.0),
                       const std::string& fit = number(4.0)) {
    std::string result = epoch + number(-2.5e-4) + number(3.0e-12) + number(-1.0e-18) + "\n";
    const std::array<std::array<double, 4>, 6> rows{{
        {{42, -32, 4.0e-9, -0.75}},
        {{1.2e-6, 0.01, -2.3e-6, 5153.795}},
        {{toe, -4.0e-8, 1.1, 5.0e-8}},
        {{0.94, 225, -1.2, -8.0e-9}},
        {{2.0e-10, 3, static_cast<double>(week), 1}},
        {{2.4, 0, -2.0e-9, 298}}
    }};
    for (const auto& row : rows) {
        result += "    ";
        for (const auto value : row) {
            result += number(value);
        }
        result += "\n";
    }
    return result + "    " + transmission + fit + "\n";
}

/**
 * @brief Parse a synthetic navigation file.
 * @param text File content.
 * @return Decoded data.
 */
RinexNavData parse(const std::string& text) {
    std::istringstream input(text);
    return read_rinex_nav(input, "fixture");
}

/**
 * @brief Construct an opaque non-GPS record of the requested row count.
 * @param satellite Three-character satellite identity.
 * @param rows Total number of record lines.
 * @return Opaque record; intentionally not a semantic ephemeris fixture.
 */
std::string opaque_record(const std::string& satellite, int rows) {
    std::string text = satellite + " 2020 01 05 00 00 00\n";
    for (int i = 1; i < rows; ++i) {
        text += "    " + number(0.0) + "\n";
    }
    return text;
}

/** @brief Verify all GPS LNAV fields, units, source identity and exact week-boundary time. */
TEST(RinexNav, GpsLnavFields) {
    const auto result = parse(header("3.05", 'G') + gps_record());
    ASSERT_EQ(result.gps_lnav.size(), 1u);
    EXPECT_EQ(result.version, "3.05");
    EXPECT_EQ(result.file_system, 'G');
    EXPECT_EQ(result.header_lines.size(), 2u);
    const auto& e = result.gps_lnav.front();
    EXPECT_EQ(e.satellite, (SatelliteId{Constellation::Gps, 12}));
    EXPECT_EQ(e.toc, GnssTime::from_week_tow(2087, 0));
    EXPECT_EQ(e.toe, e.toc);
    EXPECT_EQ(e.gps_week, 2087);
    EXPECT_DOUBLE_EQ(e.toe_s, 0.0);
    EXPECT_DOUBLE_EQ(e.af0_s, -2.5e-4);
    EXPECT_DOUBLE_EQ(e.af1_sps, 3.0e-12);
    EXPECT_DOUBLE_EQ(e.af2_sps2, -1.0e-18);
    EXPECT_EQ(e.iode, 42);
    EXPECT_DOUBLE_EQ(e.crs_m, -32);
    EXPECT_DOUBLE_EQ(e.delta_n_radps, 4.0e-9);
    EXPECT_DOUBLE_EQ(e.m0_rad, -0.75);
    EXPECT_DOUBLE_EQ(e.cuc_rad, 1.2e-6);
    EXPECT_DOUBLE_EQ(e.eccentricity, 0.01);
    EXPECT_DOUBLE_EQ(e.cus_rad, -2.3e-6);
    EXPECT_DOUBLE_EQ(e.sqrt_a_sqrt_m, 5153.795);
    EXPECT_DOUBLE_EQ(e.cic_rad, -4.0e-8);
    EXPECT_DOUBLE_EQ(e.omega0_rad, 1.1);
    EXPECT_DOUBLE_EQ(e.cis_rad, 5.0e-8);
    EXPECT_DOUBLE_EQ(e.i0_rad, 0.94);
    EXPECT_DOUBLE_EQ(e.crc_m, 225);
    EXPECT_DOUBLE_EQ(e.argument_of_perigee_rad, -1.2);
    EXPECT_DOUBLE_EQ(e.omega_dot_radps, -8.0e-9);
    EXPECT_DOUBLE_EQ(e.idot_radps, 2.0e-10);
    EXPECT_EQ(e.codes_on_l2, 3);
    EXPECT_EQ(e.l2_p_data_flag, 1);
    EXPECT_DOUBLE_EQ(e.sv_accuracy_m, 2.4);
    EXPECT_EQ(e.sv_health, 0);
    EXPECT_DOUBLE_EQ(e.tgd_s, -2.0e-9);
    EXPECT_EQ(e.iodc, 298);
    EXPECT_EQ(e.transmission_time_s, -30.0);
    ASSERT_TRUE(e.transmission_time);
    EXPECT_EQ(*e.transmission_time, GnssTime::from_week_tow(2086, 604770000000000LL));
    EXPECT_EQ(e.fit_interval_hours, 4.0);
    EXPECT_EQ(e.source_id, "fixture");
    EXPECT_EQ(e.source_line, 3u);
}

/** @brief Verify version-dependent GLONASS row counts and mixed constellation skipping. */
TEST(RinexNav, MixedRinex3) {
    for (const std::string version : {"3.04", "3.05"}) {
        const auto result = parse(header(version) +
            opaque_record("R01", version == "3.05" ? 5 : 4) +
            opaque_record("S20", 4) + opaque_record("C01", 8) +
            opaque_record("E01", 8) + opaque_record("J01", 8) +
            opaque_record("I01", 8) + gps_record());
        EXPECT_EQ(result.skipped_records, 6u);
        ASSERT_EQ(result.gps_lnav.size(), 1u);
        EXPECT_EQ(result.gps_lnav.front().satellite.number, 12);
        EXPECT_EQ(result.gps_lnav.front().source_line, version == "3.05" ? 44u : 43u);
    }
}

/** @brief Verify RINEX 4 explicit records, system-only sources and unsupported message skipping. */
TEST(RinexNav, MixedRinex4) {
    for (const std::string version : {"4.00", "4.01", "4.02"}) {
        const auto result = parse(header(version) + "> ION G   LNAV\n    opaque\n" +
            "> EPH G07 CNAV\n" + opaque_record("G07", 9) +
            "> EPH E01 INAV\n" + opaque_record("E01", 8) +
            "> EPH G12 LNAV\n" + gps_record());
        EXPECT_EQ(result.skipped_records, 3u);
        ASSERT_EQ(result.gps_lnav.size(), 1u);
        EXPECT_EQ(result.gps_lnav.front().satellite.number, 12);
    }
}

/** @brief Verify blank, legacy zero, sentinel and known zero time/fit semantics. */
TEST(RinexNav, OptionalFields) {
    for (const std::string time : {std::string(19, ' '), number(999999999.999)}) {
        const auto data = parse(header("3.05") + gps_record(
            "G12 2020 01 05 00 00 00", 2087, 0, time, number(0)));
        const auto& e = data.gps_lnav.front();
        EXPECT_FALSE(e.transmission_time_s);
        EXPECT_FALSE(e.transmission_time);
        EXPECT_FALSE(e.fit_interval_hours);
    }
    const auto data = parse(header("4.02") + "> EPH G12 LNAV\n" + gps_record(
        "G12 2020 01 05 00 00 00", 2087, 0, number(0), ""));
    EXPECT_EQ(data.gps_lnav.front().transmission_time_s, 0.0);
    EXPECT_EQ(data.gps_lnav.front().transmission_time, data.gps_lnav.front().toe);
    EXPECT_FALSE(data.gps_lnav.front().fit_interval_hours);
}

/** @brief Verify distinct clock/orbit epochs across a week boundary and positive adjusted time. */
TEST(RinexNav, IndependentTocAndToe) {
    const auto result = parse(header("3.05") + gps_record(
        "G12 2020 01 05 00 00 00", 2086, 604784, number(604810)));
    const auto& e = result.gps_lnav.front();
    EXPECT_EQ(e.toc, GnssTime::from_week_tow(2087, 0));
    EXPECT_EQ(e.toe, GnssTime::from_week_tow(2086, 604784000000000LL));
    EXPECT_EQ(e.transmission_time, GnssTime::from_week_tow(2087, 10000000000LL));
}

/** @brief Verify leap-year dates, CRLF and E/e/D/d exponent variants. */
TEST(RinexNav, CalendarAndTextVariants) {
    auto text = header("3.05") + gps_record("G12 2020 02 29 00 00 00", 2094, 518400);
    std::string converted;
    for (const auto c : text) {
        if (c == '\n') {
            converted += "\r\n";
        } else {
            converted += c;
        }
    }
    for (std::size_t i = 0; i + 2 < converted.size(); ++i) {
        if (converted[i] == 'D' && (converted[i + 1] == '+' || converted[i + 1] == '-')) {
            converted[i] = i % 2 == 0 ? 'e' : 'd';
        }
    }
    const auto result = parse(converted);
    EXPECT_EQ(result.gps_lnav.front().toc, GnssTime::from_week_tow(2094, 518400000000000LL));
}

/** @brief Verify malformed headers, calendar, full week and record boundaries fail explicitly. */
TEST(RinexNav, RejectMalformed) {
    EXPECT_THROW(static_cast<void>(parse("")), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("2.11"))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05").substr(0, 80))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05") +
        gps_record("G12 2021 02 29 00 00 00", 2147))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05") +
        gps_record("G12 2020 01 05 00 00 00", 39))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05") +
        gps_record("G12 2020 01 05 00 00 00", 2087, 604800))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05") + gps_record().substr(0, 200))),
                 std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") + "> EPH G13 LNAV\n" + gps_record())),
                 std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05") + opaque_record("X01", 8))),
                 std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.05", 'G') + opaque_record("R01", 5))),
                 std::runtime_error);
    auto corrupt = gps_record();
    corrupt.replace(23, 19, std::string(19, ' '));
    EXPECT_THROW(static_cast<void>(parse(header("3.05") + corrupt)), std::runtime_error);
    corrupt = gps_record();
    corrupt.replace(23, 19, "     1.0D+00garbage");
    EXPECT_THROW(static_cast<void>(parse(header("3.05") + corrupt)), std::runtime_error);
}

/** @brief Verify empty navigation data and I/O errors are distinguishable. */
TEST(RinexNav, EmptyAndReadFailure) {
    EXPECT_TRUE(parse(header("3.05")).gps_lnav.empty());
    std::istringstream input(header("3.05"));
    input.setstate(std::ios::badbit);
    EXPECT_THROW(static_cast<void>(read_rinex_nav(input, "fixture")), std::runtime_error);
}

}
}
