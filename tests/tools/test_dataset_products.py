#!/usr/bin/env python3
"""Unit tests for dataset ephemeris and ionosphere product caching."""
import gzip
import importlib.util
import json
import sys
import tempfile
import unittest
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "fetch_dataset_products", ROOT / "tools" / "fetch_dataset_products.py"
)
PRODUCTS = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = PRODUCTS
SPEC.loader.exec_module(PRODUCTS)


NAV_TEXT = """     3.05           N: GNSS NAV DATA    M: MIXED            RINEX VERSION / TYPE
                                                            END OF HEADER
G01 2026 12 30 00 00 00 0.0 0.0 0.0
"""

ION_NAV = """     4.02           NAVIGATION DATA     M                   RINEX VERSION / TYPE
    18                                                      LEAP SECONDS
                                                            END OF HEADER
> ION G10 LNAV
    2026 12 30 00 21 24 8.381903171539e-09-1.490116119385e-08-5.960464477539e-08
     1.192092895508e-07 9.420800000000e+04-1.310720000000e+05-1.310720000000e+05
     8.519680000000e+05
"""

GIM_TEXT = """     1.0            IONOSPHERE MAPS     GPS                 IONEX VERSION / TYPE
  2026    12    30     0     0     0                        EPOCH OF FIRST MAP
  2026    12    31     0     0     0                        EPOCH OF LAST MAP
   25                                                      # OF MAPS IN FILE
                                                            END OF HEADER
"""

LATE_GIM = """     1.0            IONOSPHERE MAPS     GPS                 IONEX VERSION / TYPE
  2026    12    29     0     0     0                        EPOCH OF FIRST MAP
  2026    12    30     0     0     0                        EPOCH OF LAST MAP
   25                                                      # OF MAPS IN FILE
                                                            END OF HEADER
"""


def make_pvt_frame(year, month, day, hour, minute, second):
    """Return one checksum-valid NAV-PVT frame with a UTC timestamp."""
    payload = bytearray(92)
    payload[4:6] = year.to_bytes(2, "little")
    payload[6] = month
    payload[7] = day
    payload[8] = hour
    payload[9] = minute
    payload[10] = second
    payload[11] = 0x03
    body = bytes([0x01, 0x07, 92, 0]) + payload
    ck_a = 0
    ck_b = 0
    for value in body:
        ck_a = (ck_a + value) & 0xFF
        ck_b = (ck_b + ck_a) & 0xFF
    return b"\xb5\x62" + body + bytes([ck_a, ck_b])


class DatasetProductTest(unittest.TestCase):
    """Check session scanning, Klobuchar extraction, cache reuse and GIM fallback."""

    def test_scan_rover_session_reads_nav_pvt_utc(self):
        with tempfile.TemporaryDirectory() as directory:
            rover = Path(directory) / "rover.ubx"
            rover.write_bytes(
                make_pvt_frame(2026, 12, 30, 7, 15, 51) + make_pvt_frame(2026, 12, 30, 7, 49, 34)
            )
            start, end = PRODUCTS.scan_rover_session(rover)
        self.assertEqual(start, datetime(2026, 12, 30, 7, 15, 51, tzinfo=timezone.utc))
        self.assertEqual(end, datetime(2026, 12, 30, 7, 49, 34, tzinfo=timezone.utc))

    def test_parse_rinex4_gps_lnav_klobuchar(self):
        parsed = PRODUCTS.parse_klobuchar_from_rinex(ION_NAV)
        self.assertIsNotNone(parsed)
        alpha, beta = parsed
        self.assertAlmostEqual(alpha[0], 8.381903171539e-09)
        self.assertAlmostEqual(beta[3], 8.519680000000e05)

    def test_prepare_navigation_inserts_leap_and_klobuchar(self):
        prepared = PRODUCTS.prepare_navigation_text(
            NAV_TEXT, ([1.0e-8, 2.0e-8, -6.0e-8, -1.2e-7], [1.0e5, 1.6e5, -6.5e4, -5.2e5])
        )
        self.assertTrue(PRODUCTS.header_has_leap_seconds(prepared))
        self.assertTrue(PRODUCTS.header_has_klobuchar(prepared))
        self.assertIn("IONOSPHERIC CORR", prepared.split("END OF HEADER", 1)[0])

    def test_gim_coverage_rejects_previous_day_map(self):
        start = datetime(2026, 12, 30, 7, 15, 51, tzinfo=timezone.utc)
        end = datetime(2026, 12, 30, 7, 49, 34, tzinfo=timezone.utc)
        self.assertTrue(PRODUCTS.gim_covers_session(GIM_TEXT, start, end))
        self.assertFalse(PRODUCTS.gim_covers_session(LATE_GIM, start, end))

    def test_ensure_products_falls_back_to_klobuchar_and_reuses_cache(self):
        downloads = {"count": 0}

        def downloader(url):
            downloads["count"] += 1
            if "GIM" in url or "IONEX" in url:
                return None
            if "BRD400DLR" in url and "2026363" in url:
                return gzip.compress(ION_NAV.encode("ascii"))
            if "BRDC00WRD_S" in url and "2026364" in url:
                return gzip.compress(NAV_TEXT.encode("ascii"))
            return None

        with tempfile.TemporaryDirectory() as directory:
            rover = Path(directory) / "rover.ubx"
            rover.write_bytes(
                make_pvt_frame(2026, 12, 30, 7, 15, 51) + make_pvt_frame(2026, 12, 30, 7, 49, 34)
            )
            first = PRODUCTS.ensure_dataset_products(rover, downloader=downloader, retry_gim=False)
            self.assertEqual(first.ionosphere, "klobuchar")
            self.assertIsNone(first.ionex)
            self.assertTrue(first.navigation.is_file())
            self.assertTrue(PRODUCTS.header_has_klobuchar(first.navigation.read_text()))
            cached_count = downloads["count"]
            second = PRODUCTS.ensure_dataset_products(rover, downloader=downloader, retry_gim=False)
            self.assertEqual(second.navigation, first.navigation)
            self.assertEqual(downloads["count"], cached_count)
            self.assertTrue(
                (Path(directory) / "products" / "rover.ubx" / "manifest.json").is_file()
            )

    def test_scan_rejects_bad_ubx_checksum(self):
        good = make_pvt_frame(2026, 12, 30, 7, 15, 51)
        bad = bytearray(make_pvt_frame(2026, 12, 15, 8, 0, 0))
        bad[-1] ^= 0xFF
        with tempfile.TemporaryDirectory() as directory:
            rover = Path(directory) / "rover.ubx"
            rover.write_bytes(bytes(bad) + good + make_pvt_frame(2026, 12, 30, 7, 49, 34))
            start, end = PRODUCTS.scan_rover_session(rover)
        self.assertEqual(start, datetime(2026, 12, 30, 7, 15, 51, tzinfo=timezone.utc))
        self.assertEqual(end, datetime(2026, 12, 30, 7, 49, 34, tzinfo=timezone.utc))

    def test_gps_week_uses_gpst_across_utc_saturday(self):
        stamp = datetime(2026, 12, 26, 23, 59, 50, tzinfo=timezone.utc)
        self.assertEqual(PRODUCTS.gps_week_from_utc(stamp), 2451)
        urls = PRODUCTS.gim_urls(stamp.date())
        self.assertTrue(any("/gnss-products/2450/" in url for url in urls))
        self.assertTrue(any("/gnss-products/2451/" in url for url in urls))

    def test_cache_is_bound_to_each_rover_in_one_directory(self):
        def downloader(url):
            if "GIM" in url:
                return None
            if "BRD400DLR" in url and "2026363" in url:
                return gzip.compress(ION_NAV.encode("ascii"))
            if "BRDC00WRD_S" in url and "2026364" in url:
                return gzip.compress(NAV_TEXT.encode("ascii"))
            if "BRD400DLR" in url and "2026348" in url:
                return gzip.compress(ION_NAV.encode("ascii"))
            if "BRDC00WRD_S" in url and "2026349" in url:
                return gzip.compress(
                    NAV_TEXT.replace("2026 12 30", "2026 12 15").encode("ascii")
                )
            return None

        with tempfile.TemporaryDirectory() as directory:
            first_rover = Path(directory) / "day364.ubx"
            second_rover = Path(directory) / "day349.ubx"
            first_rover.write_bytes(make_pvt_frame(2026, 12, 30, 7, 15, 51))
            second_rover.write_bytes(make_pvt_frame(2026, 12, 15, 8, 32, 1))
            first = PRODUCTS.ensure_dataset_products(
                first_rover, downloader=downloader, retry_gim=False
            )
            second = PRODUCTS.ensure_dataset_products(
                second_rover, downloader=downloader, retry_gim=False
            )
            self.assertNotEqual(first.navigation, second.navigation)
            first_manifest = json.loads(first.manifest.read_text())
            second_manifest = json.loads(second.manifest.read_text())
            self.assertEqual(first_manifest["utc_start"], "2026-12-30T07:15:51+00:00")
            self.assertEqual(second_manifest["utc_start"], "2026-12-15T08:32:01+00:00")
            self.assertNotEqual(first_manifest["rover_sha256"], second_manifest["rover_sha256"])

    def test_klobuchar_cache_retries_gim(self):
        state = {"gim": False}

        def downloader(url):
            if "GIM" in url:
                return gzip.compress(GIM_TEXT.encode("ascii")) if state["gim"] else None
            if "BRD400DLR" in url and "2026363" in url:
                return gzip.compress(ION_NAV.encode("ascii"))
            if "BRDC00WRD_S" in url and "2026364" in url:
                return gzip.compress(NAV_TEXT.encode("ascii"))
            return None

        with tempfile.TemporaryDirectory() as directory:
            rover = Path(directory) / "rover.ubx"
            rover.write_bytes(make_pvt_frame(2026, 12, 30, 7, 15, 51))
            first = PRODUCTS.ensure_dataset_products(rover, downloader=downloader, retry_gim=True)
            self.assertEqual(first.ionosphere, "klobuchar")
            state["gim"] = True
            second = PRODUCTS.ensure_dataset_products(rover, downloader=downloader, retry_gim=True)
            self.assertEqual(second.ionosphere, "gim")
            self.assertIsNotNone(second.ionex)
            self.assertTrue(second.ionex.is_file())

    def test_ensure_products_keeps_covering_gim(self):
        def downloader(url):
            if "GIM" in url:
                return gzip.compress(GIM_TEXT.encode("ascii"))
            if "BRDC00WRD_S" in url:
                return gzip.compress(NAV_TEXT.encode("ascii"))
            return None

        with tempfile.TemporaryDirectory() as directory:
            rover = Path(directory) / "rover.ubx"
            rover.write_bytes(make_pvt_frame(2026, 12, 30, 7, 15, 51))
            products = PRODUCTS.ensure_dataset_products(
                rover, downloader=downloader, retry_gim=False
            )
            self.assertEqual(products.ionosphere, "gim")
            self.assertIsNotNone(products.ionex)
            self.assertTrue(products.ionex.is_file())


if __name__ == "__main__":
    unittest.main()
