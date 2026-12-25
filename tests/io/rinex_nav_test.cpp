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
 * @brief Construct a Galileo INAV or FNAV broadcast fixture.
 * @param epoch First 23 characters including satellite and calendar.
 * @param week Full GAL week aligned to GPS week.
 * @param toe Seconds of week.
 * @param data_sources RINEX data sources bitmask (517 for INAV, 258 for FNAV).
 * @param sisa SISA in metres (-1.0 for NAPA).
 * @param sv_health Nine-bit Galileo health word.
 * @param bgd_e5a Optional BGD E5a/E1 field text.
 * @param bgd_e5b Optional BGD E5b/E1 field text.
 * @param transmission Optional transmission time field text.
 * @return Eight Galileo navigation lines.
 */
std::string galileo_record(const std::string& epoch = "E02 2020 01 05 00 00 00",
                           int week = 2087, double toe = 0.0, int data_sources = 517,
                           double sisa = 3.12, int sv_health = 0,
                           const std::string& bgd_e5a = number(-3.0e-9, 'E'),
                           const std::string& bgd_e5b = number(-4.2e-9, 'E'),
                           const std::string& transmission = number(-10.0, 'E')) {
    std::string result = epoch + number(8.9e-5, 'E') + number(2.5e-12, 'E') + number(0.0, 'E') + "\n";
    const std::array<std::array<double, 4>, 4> rows{{
        {{34, 31.4, 3.4e-9, -1.26}},
        {{1.5e-6, 5.5e-4, 6.1e-6, 5440.615}},
        {{toe, -9.3e-9, 2.35, -2.6e-8}},
        {{0.96, 209.3, 0.71, -5.7e-9}}
    }};
    for (const auto& row : rows) {
        result += "    ";
        for (const auto value : row) {
            result += number(value, 'E');
        }
        result += "\n";
    }
    result += "    " + number(1.5e-10, 'E') + number(static_cast<double>(data_sources), 'E') +
              number(static_cast<double>(week), 'E') + "\n";
    result += "    " + number(sisa, 'E') + number(static_cast<double>(sv_health), 'E') +
              bgd_e5a + bgd_e5b + "\n";
    result += "    " + transmission + "\n";
    return result;
}

/**
 * @brief Construct a BeiDou D1 or D2 broadcast fixture.
 * @param epoch First 23 characters including satellite and BDT calendar.
 * @param bdt_week Native BDT week (GPS week - 1356).
 * @param toe_bdt Seconds of BDT week.
 * @param accuracy SV accuracy in metres.
 * @param sat_h1 Autonomous health flag (0 or 1).
 * @param tgd1 Optional TGD1 field text.
 * @param tgd2 Optional TGD2 field text.
 * @param transmission Optional BDT transmission time field text.
 * @param aodc Optional AODC field text.
 * @return Eight BeiDou navigation lines.
 */
std::string beidou_record(const std::string& epoch = "C06 2020 01 05 00 00 00",
                          int bdt_week = 731, double toe_bdt = 0.0,
                          double accuracy = 2.0, int sat_h1 = 0,
                          const std::string& tgd1 = number(2.3e-9, 'E'),
                          const std::string& tgd2 = number(-1.8e-9, 'E'),
                          const std::string& transmission = number(0.0, 'E'),
                          const std::string& aodc = number(1.0, 'E')) {
    std::string result = epoch + number(3.23e-4, 'E') + number(1.79e-12, 'E') + number(0.0, 'E') + "\n";
    const std::array<std::array<double, 4>, 4> rows{{
        {{1, 25.4, 1.07e-9, -1.18}},
        {{5.7e-7, 2.9e-3, -1.2e-6, 6493.068}},
        {{toe_bdt, -8.6e-8, -0.80, -5.8e-8}},
        {{1.028, 293.0, -2.19, -2.31e-9}}
    }};
    for (const auto& row : rows) {
        result += "    ";
        for (const auto value : row) {
            result += number(value, 'E');
        }
        result += "\n";
    }
    result += "    " + number(1.42e-10, 'E') + number(0.0, 'E') +
              number(static_cast<double>(bdt_week), 'E') + number(0.0, 'E') + "\n";
    result += "    " + number(accuracy, 'E') + number(static_cast<double>(sat_h1), 'E') +
              tgd1 + tgd2 + "\n";
    result += "    " + transmission + aodc + "\n";
    return result;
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

/**
 * @brief Construct a modern GPS navigation fixture with distinct prediction and clock weeks.
 * @param cnav2 Whether the record is CNAV-2.
 * @param common_bias_row Complete row of four common ISC fields, possibly blank.
 * @param l1c_bias_row Complete row of two CNAV-2 ISC fields, possibly blank.
 * @param tgd TGD field (19 characters or blank field).
 * @param flags Optional RINEX 4.02 integer flags field.
 * @param transmission Transmission time field relative to the TOC week.
 * @return Record including the RINEX 4 marker and all data rows.
 */
std::string modern_record(bool cnav2, const std::string& common_bias_row =
                              "    " + number(1.0e-9) + number(-2.0e-9) +
                              number(3.0e-9) + number(-4.0e-9),
                          const std::string& l1c_bias_row =
                              "    " + number(5.0e-9) + number(-6.0e-9),
                          const std::string& tgd = number(-7.0e-9),
                          const std::string& flags = "",
                          const std::string& transmission = number(-30.0)) {
    std::string result = cnav2 ? "> EPH G12 CNV2\n" : "> EPH G12 CNAV\n";
    result += "G12 2020 01 05 00 00 00" + number(-2.5e-4) +
              number(3.0e-12) + number(-1.0e-18) + "\n";
    const std::array<std::array<double, 4>, 5> rows{{
        {{0.002, -32, 4.0e-9, -0.75}},
        {{1.2e-6, 0.01, -2.3e-6, 5153.795}},
        {{603000, -4.0e-8, 1.1, 5.0e-8}},
        {{0.94, 225, -1.2, -8.0e-9}},
        {{2.0e-10, -3.0e-14, -2, 3}}
    }};
    for (const auto& row : rows) {
        result += "    ";
        for (const auto value : row) {
            result += number(value);
        }
        result += "\n";
    }
    result += "    " + number(-4) + number(cnav2 ? 1 : 5) + tgd + number(6) + "\n";
    result += common_bias_row + "\n";
    if (cnav2) {
        result += l1c_bias_row + "\n";
    }
    return result + "    " + transmission + number(2086) + flags + "\n";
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

/** @brief Verify version-dependent GLONASS row counts, Galileo/BeiDou decoding and mixed skipping. */
TEST(RinexNav, MixedRinex3) {
    for (const std::string version : {"3.04", "3.05"}) {
        const auto result = parse(header(version) +
            opaque_record("R01", version == "3.05" ? 5 : 4) +
            opaque_record("S20", 4) +
            beidou_record("C01 2020 01 05 00 00 00", 731, 0.0) +
            galileo_record("E01 2020 01 05 00 00 00") +
            ("J02" + gps_record().substr(3)) +
            opaque_record("I01", 8) + gps_record());
        EXPECT_EQ(result.skipped_records, 3u);
        ASSERT_EQ(result.qzss_lnav.size(), 1u);
        EXPECT_EQ(result.qzss_lnav.front().satellite, (SatelliteId{Constellation::Qzss, 2}));
        ASSERT_EQ(result.beidou.size(), 1u);
        EXPECT_EQ(result.beidou.front().satellite, (SatelliteId{Constellation::Beidou, 1}));
        ASSERT_EQ(result.galileo.size(), 1u);
        EXPECT_EQ(result.galileo.front().satellite, (SatelliteId{Constellation::Galileo, 1}));
        ASSERT_EQ(result.gps_lnav.size(), 1u);
        EXPECT_EQ(result.gps_lnav.front().satellite.number, 12);
        EXPECT_EQ(result.gps_lnav.front().source_line, version == "3.05" ? 44u : 43u);
    }
}

/** @brief Verify RINEX 4 explicit records, Galileo/BeiDou decoding and unsupported skipping. */
TEST(RinexNav, MixedRinex4) {
    for (const std::string version : {"4.00", "4.01", "4.02"}) {
        const auto result = parse(header(version) + "> ION G   LNAV\n    opaque\n" +
            "> EPH J01 XXXX\n" + opaque_record("J01", 9) +
            "> EPH E01 INAV\n" + galileo_record("E01 2020 01 05 00 00 00") +
            "> EPH C01 D2\n" + beidou_record("C01 2020 01 05 00 00 00", 731, 0.0) +
            "> EPH C19 D1\n" + beidou_record("C19 2020 01 05 00 00 00", 731, 0.0) +
            "> EPH G12 LNAV\n" + gps_record());
        EXPECT_EQ(result.skipped_records, 2u);
        ASSERT_EQ(result.galileo.size(), 1u);
        EXPECT_EQ(result.galileo.front().satellite, (SatelliteId{Constellation::Galileo, 1}));
        ASSERT_EQ(result.beidou.size(), 2u);
        EXPECT_EQ(result.beidou[0].satellite, (SatelliteId{Constellation::Beidou, 1}));
        EXPECT_EQ(result.beidou[1].satellite, (SatelliteId{Constellation::Beidou, 19}));
        ASSERT_EQ(result.gps_lnav.size(), 1u);
        EXPECT_EQ(result.gps_lnav.front().satellite.number, 12);
    }
}

/**
 * @brief Verify Galileo INAV and FNAV field mappings, NAPA SISA handling and optional BGD fields.
 */
TEST(RinexNav, GalileoInavAndFnavFields) {
    for (const std::string version : {"3.04", "3.05"}) {
        const auto result = parse(header(version, 'E') +
            galileo_record("E02 2020 01 05 00 00 00", 2087, 0.0, 517, 3.12, 0,
                           number(-3.0e-9, 'E'), number(-4.2e-9, 'E'), number(-10.0, 'E')) +
            galileo_record("E36 2020 01 05 00 10 00", 2087, 600.0, 258, -1.0, 16,
                           number(-2.5e-9, 'E'), "                   ", "                   "));
        EXPECT_EQ(result.skipped_records, 0u);
        ASSERT_EQ(result.galileo.size(), 2u);
        const auto& inav = result.galileo[0];
        EXPECT_EQ(inav.satellite, (SatelliteId{Constellation::Galileo, 2}));
        EXPECT_EQ(inav.gal_week, 2087);
        EXPECT_EQ(inav.iod_nav, 34u);
        EXPECT_EQ(inav.data_sources, 517u);
        ASSERT_TRUE(inav.sisa_m);
        EXPECT_DOUBLE_EQ(*inav.sisa_m, 3.12);
        EXPECT_EQ(inav.sv_health, 0u);
        ASSERT_TRUE(inav.bgd_e5a_e1_s && inav.bgd_e5b_e1_s);
        EXPECT_DOUBLE_EQ(*inav.bgd_e5a_e1_s, -3.0e-9);
        EXPECT_DOUBLE_EQ(*inav.bgd_e5b_e1_s, -4.2e-9);
        ASSERT_TRUE(inav.transmission_time);
        EXPECT_EQ(*inav.transmission_time, GnssTime::from_week_tow(2086, 604790000000000LL));

        const auto& fnav = result.galileo[1];
        EXPECT_EQ(fnav.satellite, (SatelliteId{Constellation::Galileo, 36}));
        EXPECT_EQ(fnav.data_sources, 258u);
        EXPECT_FALSE(fnav.sisa_m);
        EXPECT_EQ(fnav.sv_health, 16u);
        ASSERT_TRUE(fnav.bgd_e5a_e1_s);
        EXPECT_DOUBLE_EQ(*fnav.bgd_e5a_e1_s, -2.5e-9);
        EXPECT_FALSE(fnav.bgd_e5b_e1_s);
        EXPECT_FALSE(fnav.transmission_time);
    }
    const auto v4 = parse(header("4.02", 'M') +
        "> EPH E05 FNAV\n" +
        galileo_record("E05 2020 01 05 00 00 00", 2087, 0.0, 258, -5.0, 0,
                       number(-2.5e-9, 'E'), "                   ", number(10.0, 'E')));
    ASSERT_EQ(v4.galileo.size(), 1u);
    EXPECT_EQ(v4.galileo[0].satellite, (SatelliteId{Constellation::Galileo, 5}));
    EXPECT_EQ(v4.galileo[0].data_sources, 258u);
    EXPECT_FALSE(v4.galileo[0].sisa_m);
}

/**
 * @brief Reject malformed Galileo PRN, week, health, data sources, BGD range and RINEX 4 message mismatches.
 */
TEST(RinexNav, RejectMalformedGalileo) {
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'E') +
        galileo_record("E37 2020 01 05 00 00 00"))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'E') +
        galileo_record("E02 2020 01 05 00 00 00", 2087, 0.0, 1024))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'E') +
        galileo_record("E02 2020 01 05 00 00 00", 2087, 0.0, 517, 3.12, 512))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'E') +
        galileo_record("E02 2020 01 05 00 00 00", 2089, 0.0))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'E') +
        galileo_record("E02 2020 01 05 00 00 00", 2087, 0.0, 517, 3.12, 0,
                       number(1.0e-6, 'E')))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02", 'M') + "> EPH E05 INAV\n" +
        galileo_record("E05 2020 01 05 00 00 00", 2087, 0.0, 258))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02", 'M') + "> EPH E05 FNAV\n" +
        galileo_record("E05 2020 01 05 00 00 00", 2087, 0.0, 517))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02", 'M') + "> EPH E05 INAV\n" +
        galileo_record("E05 2020 01 05 00 00 00", 2087, 0.0, 768))), std::runtime_error);
}

/**
 * @brief Verify BeiDou D1/D2 field mappings, exact BDT-to-GPST +14 s conversion and week-rollover handling.
 */
TEST(RinexNav, BeidouD1AndD2Fields) {
    for (const std::string version : {"3.04", "3.05"}) {
        const auto result = parse(header(version, 'C') +
            beidou_record("C06 2020 01 05 00 00 00", 731, 0.0, 2.0, 0,
                          number(2.3e-9, 'E'), number(-1.8e-9, 'E'),
                          number(-10.0, 'E'), number(4.0, 'E')) +
            beidou_record("C63 2020 01 04 23 59 50", 730, 604790.0, 2.0, 1,
                          "                   ", "                   ",
                          "                   ", "                   "));
        EXPECT_EQ(result.skipped_records, 0u);
        ASSERT_EQ(result.beidou.size(), 2u);
        const auto& d1 = result.beidou[0];
        EXPECT_EQ(d1.satellite, (SatelliteId{Constellation::Beidou, 6}));
        EXPECT_EQ(d1.bdt_week, 731);
        EXPECT_DOUBLE_EQ(d1.toe_bdt_s, 0.0);
        EXPECT_EQ(d1.toc, GnssTime::from_week_tow(2087, 14000000000LL));
        EXPECT_EQ(d1.toe, GnssTime::from_week_tow(2087, 14000000000LL));
        EXPECT_EQ(d1.aode, 1u);
        EXPECT_EQ(d1.sat_h1, 0u);
        EXPECT_DOUBLE_EQ(d1.sv_accuracy_m, 2.0);
        ASSERT_TRUE(d1.tgd1_s && d1.tgd2_s && d1.aodc && d1.transmission_time);
        EXPECT_DOUBLE_EQ(*d1.tgd1_s, 2.3e-9);
        EXPECT_DOUBLE_EQ(*d1.tgd2_s, -1.8e-9);
        EXPECT_EQ(*d1.aodc, 4u);
        EXPECT_EQ(*d1.transmission_time, GnssTime::from_week_tow(2087, 4000000000LL));

        /* BDT week 730 + 604790 s + 14 s rolls cleanly into GPS week 2087 + 4 s. */
        const auto& d2 = result.beidou[1];
        EXPECT_EQ(d2.satellite, (SatelliteId{Constellation::Beidou, 63}));
        EXPECT_EQ(d2.bdt_week, 730);
        EXPECT_DOUBLE_EQ(d2.toe_bdt_s, 604790.0);
        EXPECT_EQ(d2.toc, GnssTime::from_week_tow(2087, 4000000000LL));
        EXPECT_EQ(d2.toe, GnssTime::from_week_tow(2087, 4000000000LL));
        EXPECT_EQ(d2.sat_h1, 1u);
        EXPECT_FALSE(d2.tgd1_s);
        EXPECT_FALSE(d2.tgd2_s);
        EXPECT_FALSE(d2.aodc);
        EXPECT_FALSE(d2.transmission_time);
    }
}

/**
 * @brief Reject malformed BeiDou PRN, BDT week, health, TGD range, accuracy and RINEX 4 D1/D2 mismatches.
 */
TEST(RinexNav, RejectMalformedBeidou) {
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C64 2020 01 05 00 00 00", 731, 0.0))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C06 2020 01 05 00 00 00", 731, 0.0, -1.0))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C06 2020 01 05 00 00 00", 731, 0.0, 2.0, -1))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C06 2020 01 05 00 00 00", 731, 0.0, 2.0, 256))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C06 2020 01 05 00 00 00", 733, 0.0))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("3.04", 'C') +
        beidou_record("C06 2020 01 05 00 00 00", 731, 0.0, 2.0, 0,
                      number(1.0e-6, 'E')))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02", 'M') + "> EPH C01 D1\n" +
        beidou_record("C01 2020 01 05 00 00 00", 731, 0.0))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02", 'M') + "> EPH C19 D2\n" +
        beidou_record("C19 2020 01 05 00 00 00", 731, 0.0))), std::runtime_error);
}

/** @brief Verify modern GPS field mappings and distinct TOC, TOP and message transmission epochs. */
TEST(RinexNav, ModernGpsFields) {
    for (const std::string version : {"4.00", "4.01", "4.02"}) {
        const auto result = parse(header(version) + modern_record(false) +
                                  modern_record(true) + "> EPH G12 LNAV\n" + gps_record());
        ASSERT_EQ(result.gps_cnav.size(), 2u);
        ASSERT_EQ(result.gps_lnav.size(), 1u);
        EXPECT_EQ(result.skipped_records, 0u);
        for (std::size_t i = 0; i < result.gps_cnav.size(); ++i) {
            const auto& e = result.gps_cnav[i];
            EXPECT_EQ(e.satellite, (SatelliteId{Constellation::Gps, 12}));
            EXPECT_EQ(e.message, i == 0 ? gnss::GpsCnavMessage::Cnav :
                                         gnss::GpsCnavMessage::Cnav2);
            EXPECT_EQ(e.toc, GnssTime::from_week_tow(2087, 0));
            EXPECT_EQ(e.toe, e.toc);
            EXPECT_EQ(e.top, GnssTime::from_week_tow(2086, 603000000000000LL));
            EXPECT_EQ(e.prediction_week, 2086);
            EXPECT_DOUBLE_EQ(e.top_s, 603000);
            EXPECT_DOUBLE_EQ(e.af0_s, -2.5e-4);
            EXPECT_DOUBLE_EQ(e.af1_sps, 3.0e-12);
            EXPECT_DOUBLE_EQ(e.af2_sps2, -1.0e-18);
            EXPECT_DOUBLE_EQ(e.a_dot_mps, 0.002);
            EXPECT_DOUBLE_EQ(e.crs_m, -32);
            EXPECT_DOUBLE_EQ(e.delta_n0_radps, 4.0e-9);
            EXPECT_DOUBLE_EQ(e.m0_rad, -0.75);
            EXPECT_DOUBLE_EQ(e.cuc_rad, 1.2e-6);
            EXPECT_DOUBLE_EQ(e.eccentricity, 0.01);
            EXPECT_DOUBLE_EQ(e.cus_rad, -2.3e-6);
            EXPECT_DOUBLE_EQ(e.sqrt_a0_sqrt_m, 5153.795);
            EXPECT_DOUBLE_EQ(e.cic_rad, -4.0e-8);
            EXPECT_DOUBLE_EQ(e.omega0_rad, 1.1);
            EXPECT_DOUBLE_EQ(e.cis_rad, 5.0e-8);
            EXPECT_DOUBLE_EQ(e.i0_rad, 0.94);
            EXPECT_DOUBLE_EQ(e.crc_m, 225);
            EXPECT_DOUBLE_EQ(e.argument_of_perigee_rad, -1.2);
            EXPECT_DOUBLE_EQ(e.omega_dot_radps, -8.0e-9);
            EXPECT_DOUBLE_EQ(e.idot_radps, 2.0e-10);
            EXPECT_DOUBLE_EQ(e.delta_n0_dot_radps2, -3.0e-14);
            EXPECT_EQ(e.urai_ned0, -2);
            EXPECT_EQ(e.urai_ned1, 3);
            EXPECT_EQ(e.urai_ed, -4);
            EXPECT_EQ(e.sv_health, i == 0 ? 5 : 1);
            EXPECT_EQ(e.urai_ned2, 6);
            EXPECT_EQ(e.code_biases.tgd_s, -7.0e-9);
            EXPECT_EQ(e.code_biases.isc_l1ca_s, 1.0e-9);
            EXPECT_EQ(e.code_biases.isc_l2c_s, -2.0e-9);
            EXPECT_EQ(e.code_biases.isc_l5i5_s, 3.0e-9);
            EXPECT_EQ(e.code_biases.isc_l5q5_s, -4.0e-9);
            EXPECT_EQ(e.transmission_time_s, -30.0);
            EXPECT_EQ(e.transmission_time, GnssTime::from_week_tow(2086, 604770000000000LL));
            EXPECT_FALSE(e.flags.has_value());
            EXPECT_EQ(e.source_id, "fixture");
            EXPECT_EQ(e.source_line, i == 0 ? 4u : 14u);
        }
        EXPECT_FALSE(result.gps_cnav[0].code_biases.isc_l1cd_s);
        EXPECT_FALSE(result.gps_cnav[0].code_biases.isc_l1cp_s);
        EXPECT_EQ(result.gps_cnav[1].code_biases.isc_l1cd_s, 5.0e-9);
        EXPECT_EQ(result.gps_cnav[1].code_biases.isc_l1cp_s, -6.0e-9);
    }
}

/** @brief Distinguish absent delays from valid zero and handle legacy unavailable encodings. */
TEST(RinexNav, ModernBiasAvailability) {
    const auto result = parse(header("4.02") + modern_record(true,
        "    " + number(0) + number(9999000000.0) + std::string(19, ' ') +
            number(-0x1p-23),
        "    " + number(999999999.999) + number(0),
        std::string(19, ' '), number(0), number(0)));
    ASSERT_EQ(result.gps_cnav.size(), 1u);
    const auto& e = result.gps_cnav.front();
    EXPECT_FALSE(e.code_biases.tgd_s);
    EXPECT_EQ(e.code_biases.isc_l1ca_s, 0.0);
    EXPECT_FALSE(e.code_biases.isc_l2c_s);
    EXPECT_FALSE(e.code_biases.isc_l5i5_s);
    EXPECT_FALSE(e.code_biases.isc_l5q5_s);
    EXPECT_FALSE(e.code_biases.isc_l1cd_s);
    EXPECT_EQ(e.code_biases.isc_l1cp_s, 0.0);
    EXPECT_EQ(e.flags, 0);
    EXPECT_EQ(e.transmission_time, e.toc);
    const auto blank = parse(header("4.01") + modern_record(true, "", ""));
    ASSERT_EQ(blank.gps_cnav.size(), 1u);
    EXPECT_FALSE(blank.gps_cnav.front().code_biases.isc_l1ca_s);
    EXPECT_FALSE(blank.gps_cnav.front().code_biases.isc_l5q5_s);
    EXPECT_FALSE(blank.gps_cnav.front().code_biases.isc_l1cp_s);
    EXPECT_FALSE(blank.gps_cnav.front().flags);
}

/** @brief Verify modern RINEX 4.02 flags and adjusted transmission times use the correct week. */
TEST(RinexNav, ModernFlagsAndTransmission) {
    const std::string bias = "    " + number(0) + number(0) + number(0) + number(0);
    const auto result = parse(header("4.02") + modern_record(false, bias, "",
        number(0), number(7), number(604810)) + modern_record(true, bias, "",
        number(0), number(1), std::string(19, ' ')));
    ASSERT_EQ(result.gps_cnav.size(), 2u);
    EXPECT_EQ(result.gps_cnav[0].flags, 7);
    EXPECT_EQ(result.gps_cnav[0].transmission_time,
              GnssTime::from_week_tow(2088, 10000000000LL));
    EXPECT_EQ(result.gps_cnav[1].flags, 1);
    EXPECT_FALSE(result.gps_cnav[1].transmission_time_s);
    EXPECT_FALSE(result.gps_cnav[1].transmission_time);
}

/** @brief Reject malformed modern GPS records instead of falling back to LNAV or skipping. */
TEST(RinexNav, RejectMalformedModernGps) {
    const std::string bias = "    " + number(0) + number(0) + number(0) + number(0);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") +
        modern_record(false, bias, "", number(1.0)))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") +
        modern_record(false, bias, "", number(0), number(8)))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") +
        modern_record(true, bias, "", number(0), number(2)))), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.01") +
        modern_record(false, bias, "", number(0), number(1)))), std::runtime_error);
    auto truncated = modern_record(true);
    truncated.erase(truncated.find_last_of('\n', truncated.size() - 2) + 1);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") + truncated)), std::runtime_error);
    EXPECT_THROW(static_cast<void>(parse(header("4.02") + truncated +
        "> EPH G12 LNAV\n" + gps_record())), std::runtime_error);
    auto mismatch = modern_record(false);
    mismatch.replace(mismatch.find("G12", 10), 3, "G13");
    EXPECT_THROW(static_cast<void>(parse(header("4.02") + mismatch)), std::runtime_error);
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

/** @brief Decode QZSS LNAV, BeiDou CNAV-2 and GLONASS FDMA records from RINEX 4. */
TEST(RinexNav, QzssBeidouCnav2AndGlonassFields) {
    const std::string text = header("4.02") +
        "    18                                                      LEAP SECONDS\n"
        "> EPH J02 LNAV\n"
        "J02 2026 12 18 00 00 00-4.284083843231e-07-1.136868377216e-13 0.000000000000e+00\n"
        "     2.900000000000e+01 3.390312500000e+02 2.574750105820e-09 1.423738082920e+00\n"
        "     1.154653728008e-05 7.531013747212e-02 1.025013625622e-05 6.493006956100e+03\n"
        "     4.320000000000e+05 8.977949619293e-07 2.772481559134e+00-4.731118679047e-07\n"
        "     6.836435607498e-01-2.103750000000e+02-1.580129529092e+00-2.239378993409e-09\n"
        "     4.714482091388e-11 2.000000000000e+00 2.449000000000e+03 1.000000000000e+00\n"
        "     2.800000000000e+00 1.000000000000e+00 9.313225746155e-10 7.970000000000e+02\n"
        "     4.284180000000e+05 0.000000000000e+00\n"
        "> EPH C06 CNV2\n"
        "C06 2026 12 18 00 00 00 3.238396602683e-04 1.826983009323e-12 0.000000000000e+00\n"
        "    -2.788782119751e-02-1.591289062500e+02 5.064496670900e-10-1.128857668127e+00\n"
        "    -5.125999450684e-06 2.880949759856e-03 1.269578933716e-05 6.493126186952e+03\n"
        "     4.320000000000e+05 2.607703208923e-08-8.007514279283e-01-2.551823854446e-07\n"
        "     1.028867531205e+00-1.238085937500e+02-2.193648591549e+00-1.836862226970e-09\n"
        "     3.798372503175e-10 9.044478998899e-14 2.000000000000e+00 4.320000000000e+05\n"
        "     0.000000000000e+00-2.000000000000e+00-1.000000000000e+00-1.000000000000e+00\n"
        "                       -2.735760062933e-09 5.587935447693e-09-5.646143108606e-09\n"
        "     0.000000000000e+00 0.000000000000e+00 0.000000000000e+00 8.000000000000e+00\n"
        "     4.320000000000e+05                                       8.000000000000e+00\n"
        "> EPH R01 FDMA\n"
        "R01 2026 12 18 00 15 00-6.278045475483e-06 0.000000000000e+00 4.320000000000e+05\n"
        "    -2.091739990234e+04-8.126697540283e-01 0.000000000000e+00 0.000000000000e+00\n"
        "     1.272759814453e+04 5.788879394531e-01 1.862645149231e-09 1.000000000000e+00\n"
        "     7.199001953125e+03-3.418251037598e+00-1.862645149231e-09 0.000000000000e+00\n"
        "     1.830000000000e+02 2.793967723846e-09 2.000000000000e+00 3.000000000000e+00\n";
    /* The leap-seconds line must be inside the header. Rebuild with a proper header. */
    std::string file = header("4.02");
    const auto end = file.rfind('\n', file.size() - 2);
    file.insert(end + 1, "    18                                                      LEAP SECONDS\n");
    file += text.substr(text.find("> EPH"));
    const auto result = parse(file);
    ASSERT_EQ(result.qzss_lnav.size(), 1u);
    EXPECT_EQ(result.qzss_lnav.front().satellite, (SatelliteId{Constellation::Qzss, 2}));
    EXPECT_FALSE(result.qzss_lnav.front().fit_interval_hours);
    ASSERT_EQ(result.beidou_cnav2.size(), 1u);
    EXPECT_EQ(result.beidou_cnav2.front().satellite.number, 6);
    EXPECT_EQ(result.beidou_cnav2.front().sat_type, 2);
    ASSERT_TRUE(result.beidou_cnav2.front().tgd_b2ap_s);
    EXPECT_NEAR(*result.beidou_cnav2.front().tgd_b2ap_s, -5.646143108606e-09, 1e-18);
    ASSERT_EQ(result.glonass.size(), 1u);
    EXPECT_EQ(result.glonass.front().frequency_channel, 1);
    EXPECT_EQ(result.glonass.front().health, 0);
    EXPECT_NEAR(result.glonass.front().position_pz90_m.norm() / 1000.0, 25521.7, 0.2);
}

/** @brief Verify empty navigation data and I/O errors are distinguishable. */
TEST(RinexNav, EmptyAndReadFailure) {
    EXPECT_TRUE(parse(header("3.05")).gps_lnav.empty());
    std::istringstream input(header("3.05"));
    input.setstate(std::ios::badbit);
    EXPECT_THROW(static_cast<void>(read_rinex_nav(input, "fixture")), std::runtime_error);
}

/**
 * @brief Verify real-world RINEX 3.05 unknown 0.9999e9 sentinels and multi-bit unhealthy BDS health flags.
 */
TEST(RinexNav, RealWorldSentinelsAndBeidouHealthBitmask) {
    const std::string sentinel = number(999900000.0, 'E');
    const auto data = parse(header("3.05", 'M') +
        gps_record("G12 2020 01 05 00 00 00", 2087, 0.0, sentinel) +
        galileo_record("E10 2020 01 05 00 00 00", 2087, 0.0, 517, 3.12, 0,
                       number(-1.4e-9, 'E'), number(-9.3e-10, 'E'), sentinel) +
        beidou_record("C02 2020 01 05 00 00 00", 731, 0.0, 2.0, 4,
                      number(2.3e-9, 'E'), number(-1.8e-9, 'E'), sentinel));
    ASSERT_EQ(data.gps_lnav.size(), 1u);
    ASSERT_EQ(data.galileo.size(), 1u);
    ASSERT_EQ(data.beidou.size(), 1u);
    EXPECT_FALSE(data.gps_lnav.front().transmission_time_s);
    EXPECT_FALSE(data.gps_lnav.front().transmission_time);
    EXPECT_FALSE(data.galileo.front().transmission_time_s);
    EXPECT_FALSE(data.galileo.front().transmission_time);
    EXPECT_FALSE(data.beidou.front().transmission_time_bdt_s);
    EXPECT_FALSE(data.beidou.front().transmission_time);
    EXPECT_EQ(data.beidou.front().sat_h1, 4u);
    EXPECT_FALSE(gnss::beidou_record_compatible(data.beidou.front(), SignalId::BeidouB1I));
}

}
}
