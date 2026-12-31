#!/usr/bin/env python3
"""Download and cache broadcast ephemeris and ionosphere products for one dataset.

Products are stored under the dataset directory, usually
`data/<dataset>/products/<rover-file>/`. A covering GIM is preferred. If no GIM
covers the rover session, the cached navigation file is prepared for Klobuchar.
A later run reuses the cache only when the rover hash and session UTC span still
match. A Klobuchar cache retries GIM on the next use.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import struct
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import date, datetime, timedelta, timezone
from pathlib import Path


GPS_EPOCH = date(1980, 1, 6)
GPS_MINUS_UTC_S = 18
USER_AGENT = "NavRef-product-fetch/1.0"
FLOAT_RE = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[DEde][+-]?\d+)?")
NAV_NAMES = (
    "BRD400DLR_S_{year}{doy:03d}0000_01D_MN.rnx.gz",
    "BRDM00DLR_S_{year}{doy:03d}0000_01D_MN.rnx.gz",
    "BRDC00IGS_R_{year}{doy:03d}0000_01D_MN.rnx.gz",
    "BRDC00WRD_S_{year}{doy:03d}0000_01D_MN.rnx.gz",
    "BRDC00WRD_R_{year}{doy:03d}0000_01D_MN.rnx.gz",
)
NAV_ROOTS = (
    "https://igs.bkg.bund.de/root_ftp/IGS/BRDC/{year}/{doy:03d}",
    "https://igs.bkg.bund.de/root_ftp/MGEX/BRDC/{year}/{doy:03d}",
)


@dataclass
class DatasetProducts:
    """Resolved navigation and ionosphere inputs for one rover log."""

    dataset_dir: Path
    navigation: Path
    ionex: Path | None
    ionosphere: str
    manifest: Path


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def dataset_dir_for_rover(rover: Path) -> Path:
    """Return the dataset directory that should hold cached products."""
    return rover.resolve().parent


def products_dir_for_rover(rover: Path) -> Path:
    """Return the per-rover product cache directory."""
    rover = rover.resolve()
    return rover.parent / "products" / rover.name


def gpst_from_utc(utc: datetime) -> datetime:
    """Return GPST for a UTC instant using the current constant leap offset."""
    return utc + timedelta(seconds=GPS_MINUS_UTC_S)


def gps_week_from_utc(utc: datetime) -> int:
    """Return the GPS week of the GPST instant that matches a UTC time."""
    return (gpst_from_utc(utc).date() - GPS_EPOCH).days // 7


def gps_weeks_for_utc_day(day: date) -> list[int]:
    """Return GPS weeks touched by one UTC calendar day, including the leap shift."""
    stamps = (
        datetime(day.year, day.month, day.day, 0, 0, 0, tzinfo=timezone.utc),
        datetime(day.year, day.month, day.day, 12, 0, 0, tzinfo=timezone.utc),
        datetime(day.year, day.month, day.day, 23, 59, 59, tzinfo=timezone.utc),
    )
    weeks: list[int] = []
    for stamp in stamps:
        week = gps_week_from_utc(stamp)
        if week not in weeks:
            weeks.append(week)
    return weeks


def day_of_year(day: date) -> int:
    """Return the day-of-year index."""
    return day.timetuple().tm_yday


def download_bytes(url: str, timeout_s: float = 30.0, attempts: int = 3) -> bytes | None:
    """Download one URL, returning None when the product is absent or unusable."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(request, timeout=timeout_s) as response:
                payload = response.read()
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
            time.sleep(1.0 + attempt)
            continue
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            time.sleep(1.0 + attempt)
            continue
        if not payload or payload.lstrip().startswith((b"<!DOCTYPE", b"<html", b"<HTML")):
            return None
        return payload
    return None


def decompress_if_needed(payload: bytes) -> bytes:
    """Return uncompressed product bytes."""
    if payload.startswith(b"\x1f\x8b"):
        return gzip.decompress(payload)
    return payload


def ubx_checksum_ok(frame: bytes) -> bool:
    """Return true when a complete UBX frame has a matching CK_A/CK_B pair."""
    if len(frame) < 8:
        return False
    ck_a = 0
    ck_b = 0
    for value in frame[2:-2]:
        ck_a = (ck_a + value) & 0xFF
        ck_b = (ck_b + ck_a) & 0xFF
    return ck_a == frame[-2] and ck_b == frame[-1]


def append_nav_pvt_utc(payload: bytes, times: list[datetime]) -> None:
    """Append a NAV-PVT UTC stamp when the payload carries a usable calendar."""
    if len(payload) < 92:
        return
    year, month, day, hour, minute, second = struct.unpack_from("<HBBBBB", payload, 4)
    valid = payload[11]
    if (valid & 0x03) != 0x03 or year < 1980 or not (1 <= month <= 12 and 1 <= day <= 31):
        return
    try:
        times.append(datetime(year, month, day, hour, minute, min(second, 59), tzinfo=timezone.utc))
    except ValueError:
        return


def consume_scan_buffer(buffer: bytearray, times: list[datetime], final: bool) -> None:
    """Parse complete UBX/NMEA records from a scan buffer and drop consumed bytes."""
    index = 0
    size = len(buffer)
    while index < size:
        if buffer[index] == 0xB5:
            if index + 1 >= size:
                break
            if buffer[index + 1] != 0x62:
                index += 1
                continue
            if index + 6 > size:
                break
            length = buffer[index + 4] | (buffer[index + 5] << 8)
            end = index + 6 + length + 2
            if end > size:
                if final:
                    index += 1
                    continue
                break
            frame = bytes(buffer[index:end])
            if not ubx_checksum_ok(frame):
                index += 1
                continue
            if buffer[index + 2] in (0x01, 0x29) and buffer[index + 3] == 0x07:
                append_nav_pvt_utc(frame[6 : 6 + length], times)
            index = end
            continue
        if buffer[index] == 0x24:
            newline = buffer.find(b"\n", index, min(size, index + 120))
            if newline == -1:
                if final or size - index >= 120:
                    index += 1
                    continue
                break
            parsed = parse_rmc_utc(bytes(buffer[index:newline]).decode("ascii", "replace").strip())
            if parsed is not None:
                times.append(parsed)
            index = newline + 1
            continue
        index += 1
    del buffer[:index]


def scan_rover_session(rover: Path) -> tuple[datetime, datetime]:
    """Return the UTC session start and end from checksum-valid NAV-PVT or NMEA RMC."""
    times: list[datetime] = []
    buffer = bytearray()
    with rover.open("rb") as stream:
        while True:
            chunk = stream.read(1024 * 1024)
            if chunk:
                buffer.extend(chunk)
                consume_scan_buffer(buffer, times, final=False)
                continue
            consume_scan_buffer(buffer, times, final=True)
            break
    if not times:
        raise RuntimeError(f"no UTC session time found in {rover}")
    return min(times), max(times)


def parse_rmc_utc(line: str) -> datetime | None:
    """Parse a GNRMC/GPRMC sentence into UTC, or return None."""
    if "RMC" not in line[:6] or "*" not in line:
        return None
    fields = line.split(",")
    if len(fields) < 10 or fields[2] != "A" or len(fields[1]) < 6 or len(fields[9]) != 6:
        return None
    try:
        hour = int(fields[1][0:2])
        minute = int(fields[1][2:4])
        second = int(float(fields[1][4:]))
        day = int(fields[9][0:2])
        month = int(fields[9][2:4])
        year = 2000 + int(fields[9][4:6])
        return datetime(year, month, day, hour, minute, min(second, 59), tzinfo=timezone.utc)
    except ValueError:
        return None


def utc_dates(start: datetime, end: datetime) -> list[date]:
    """Return every UTC calendar date touched by a session."""
    days = []
    current = start.date()
    while current <= end.date():
        days.append(current)
        current += timedelta(days=1)
    return days


def header_has_klobuchar(text: str) -> bool:
    """Return true when a RINEX header already contains GPSA and GPSB."""
    header = text.split("END OF HEADER", 1)[0]
    return "GPSA" in header and "GPSB" in header and "IONOSPHERIC CORR" in header


def header_has_leap_seconds(text: str) -> bool:
    """Return true when a RINEX header contains LEAP SECONDS."""
    return "LEAP SECONDS" in text.split("END OF HEADER", 1)[0]


def parse_klobuchar_from_rinex(text: str) -> tuple[list[float], list[float]] | None:
    """Read GPS Klobuchar coefficients from a RINEX header or RINEX 4 ION record."""
    header = text.split("END OF HEADER", 1)[0]
    alpha = beta = None
    for line in header.splitlines():
        if len(line) < 60 or line[60:80].strip() != "IONOSPHERIC CORR":
            continue
        body = line[:60].strip()
        if body.startswith("GPSA"):
            alpha = [float(token.replace("D", "E")) for token in body[4:].split()]
        elif body.startswith("GPSB"):
            beta = [float(token.replace("D", "E")) for token in body[4:].split()]
    if alpha and beta and len(alpha) == 4 and len(beta) == 4:
        return alpha, beta

    lines = text.splitlines()
    latest = None
    for index, line in enumerate(lines):
        if not line.startswith("> ION G") or "LNAV" not in line:
            continue
        block = lines[index + 1 : index + 4]
        if len(block) < 3:
            continue
        first = FLOAT_RE.findall(block[0])
        coeffs = [float(token.replace("D", "E").replace("d", "E")) for token in first[6:]]
        for raw in block[1:]:
            coeffs.extend(
                float(token.replace("D", "E").replace("d", "E")) for token in FLOAT_RE.findall(raw)
            )
        if len(coeffs) >= 8:
            latest = (coeffs[:4], coeffs[4:8])
    return latest


def format_klobuchar_header(alpha: list[float], beta: list[float]) -> list[str]:
    """Return RINEX 3/4 GPSA/GPSB header lines."""
    def line(kind: str, values: list[float]) -> str:
        body = kind + "".join(f"{value:12.4E}".replace("E", "D") for value in values)
        return f"{body:<60}IONOSPHERIC CORR"

    return [line("GPSA", alpha), line("GPSB", beta)]


def prepare_navigation_text(
    text: str,
    klobuchar: tuple[list[float], list[float]] | None,
    leap_seconds: int = GPS_MINUS_UTC_S,
) -> str:
    """Insert leap seconds and Klobuchar header lines when the source file lacks them."""
    lines = text.splitlines()
    end = next((i for i, line in enumerate(lines) if "END OF HEADER" in line), None)
    if end is None:
        raise RuntimeError("navigation file has no END OF HEADER")
    header = lines[:end]
    body = lines[end:]
    if not header_has_leap_seconds(text):
        header.append(f"{leap_seconds:6d}                                                      LEAP SECONDS")
    if klobuchar is not None and not header_has_klobuchar(text):
        header.extend(format_klobuchar_header(*klobuchar))
    return "\n".join(header + body) + "\n"


def parse_ionex_span(text: str) -> tuple[datetime, datetime] | None:
    """Return the first and last IONEX map epochs as naive UTC-like datetimes."""
    first = last = None
    for line in text.splitlines():
        if len(line) < 60:
            continue
        tag = line[60:80].strip()
        if tag not in ("EPOCH OF FIRST MAP", "EPOCH OF LAST MAP"):
            continue
        parts = line[:60].split()
        if len(parts) < 6:
            continue
        stamp = datetime(
            int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]), int(float(parts[5]))
        )
        if tag == "EPOCH OF FIRST MAP":
            first = stamp
        else:
            last = stamp
    if first is None or last is None:
        return None
    return first, last


def gim_covers_session(text: str, start: datetime, end: datetime) -> bool:
    """Return true when IONEX maps bracket the rover session."""
    span = parse_ionex_span(text)
    if span is None:
        return False
    first, last = span
    start_naive = start.replace(tzinfo=None)
    end_naive = end.replace(tzinfo=None)
    return first <= start_naive and end_naive <= last


def merge_navigation_texts(texts: list[str]) -> str:
    """Merge same-format RINEX navigation files, keeping the first header."""
    if not texts:
        raise RuntimeError("no navigation files to merge")
    if len(texts) == 1:
        return texts[0]
    first = texts[0].splitlines()
    end = next(i for i, line in enumerate(first) if "END OF HEADER" in line)
    merged = first[: end + 1]
    for text in texts:
        lines = text.splitlines()
        body_start = next(i for i, line in enumerate(lines) if "END OF HEADER" in line) + 1
        merged.extend(lines[body_start:])
    return "\n".join(merged) + "\n"


def merge_ionex_texts(texts: list[str]) -> str:
    """Merge daily IONEX files by appending TEC/RMS maps and updating the header span."""
    if not texts:
        raise RuntimeError("no IONEX files to merge")
    if len(texts) == 1:
        return texts[0]
    maps = []
    map_count = 0
    for text in texts:
        lines = text.splitlines()
        collecting = False
        current: list[str] = []
        for line in lines:
            tag = line[60:80].strip() if len(line) >= 60 else ""
            if tag == "START OF TEC MAP" or tag == "START OF RMS MAP":
                collecting = True
                current = [line]
                continue
            if collecting:
                current.append(line)
                if tag in ("END OF TEC MAP", "END OF RMS MAP"):
                    maps.extend(current)
                    if tag == "END OF TEC MAP":
                        map_count += 1
                    collecting = False
                    current = []
    first_span = parse_ionex_span(texts[0])
    last_span = parse_ionex_span(texts[-1])
    if first_span is None or last_span is None:
        raise RuntimeError("IONEX merge requires map epochs")
    header = []
    for line in texts[0].splitlines():
        tag = line[60:80].strip() if len(line) >= 60 else ""
        if tag == "EPOCH OF LAST MAP":
            stamp = last_span[1]
            line = (
                f"  {stamp.year:4d}    {stamp.month:02d}    {stamp.day:02d}"
                f"    {stamp.hour:02d}    {stamp.minute:02d}    {stamp.second:02d}"
                f"                        EPOCH OF LAST MAP"
            )
        elif tag == "# OF MAPS IN FILE":
            line = f"{map_count:6d}                                                      # OF MAPS IN FILE"
        if tag == "END OF HEADER":
            header.append(line)
            break
        header.append(line)
    return "\n".join(header + maps + ["                                                            END OF FILE"]) + "\n"


def nav_urls(day: date) -> list[str]:
    """Return candidate broadcast-navigation URLs for one UTC date."""
    year = day.year
    doy = day_of_year(day)
    urls = []
    for name in NAV_NAMES:
        filename = name.format(year=year, doy=doy)
        for root in NAV_ROOTS:
            urls.append(root.format(year=year, doy=doy) + "/" + filename)
    return urls


def gim_urls(day: date) -> list[str]:
    """Return candidate GIM URLs for one UTC date, best product first."""
    year = day.year
    doy = day_of_year(day)
    stamp = f"{year}{doy:03d}0000"
    urls = [
        f"https://zhw-b.s3.cloud.switch.ch/aiub/CODE/{year}/COD0OPSFIN_{stamp}_01D_01H_GIM.INX.gz",
        f"https://www.aiub.unibe.ch/download/CODE/{year}/COD0OPSFIN_{stamp}_01D_01H_GIM.INX.gz",
    ]
    for week in gps_weeks_for_utc_day(day):
        urls.append(
            f"http://navigation-office.esa.int/products/gnss-products/{week}/ESA0OPSRAP_{stamp}_01D_01H_GIM.INX.gz"
        )
        urls.append(
            f"http://navigation-office.esa.int/products/gnss-products/{week}/ESA0OPSRAP_{stamp}_01D_02H_GIM.INX.gz"
        )
    urls.extend(
        [
            f"https://zhw-b.s3.cloud.switch.ch/aiub/CODE/{year}/COD0OPSRAP_{stamp}_01D_01H_GIM.INX.gz",
            f"https://www.aiub.unibe.ch/download/CODE/{year}/COD0OPSRAP_{stamp}_01D_01H_GIM.INX.gz",
            f"https://zhw-b.s3.cloud.switch.ch/aiub/CODE/{year}/COD0OPSPRD_{stamp}_01D_01H_GIM.INX.gz",
            f"https://www.aiub.unibe.ch/download/CODE/{year}/COD0OPSPRD_{stamp}_01D_01H_GIM.INX.gz",
        ]
    )
    return urls


def fetch_first_text(urls: list[str], downloader) -> tuple[str, str] | None:
    """Download the first usable text product from a URL list."""
    for url in urls:
        print(f"trying {url}", flush=True)
        payload = downloader(url)
        if payload is None:
            continue
        try:
            text = decompress_if_needed(payload).decode("ascii", "replace")
        except OSError:
            continue
        if "RINEX VERSION" in text or "IONEX VERSION" in text or "EPOCH OF FIRST MAP" in text:
            return url, text
    return None


def find_klobuchar(days: list[date], nav_texts: list[str], downloader) -> tuple[tuple[list[float], list[float]], str]:
    """Find GPS Klobuchar coefficients from the session nav or a nearby day."""
    for text in nav_texts:
        parsed = parse_klobuchar_from_rinex(text)
        if parsed is not None:
            return parsed, "session-navigation"
    for offset in range(0, 4):
        for day in days:
            candidate = day - timedelta(days=offset)
            fetched = fetch_first_text(nav_urls(candidate), downloader)
            if fetched is None:
                continue
            parsed = parse_klobuchar_from_rinex(fetched[1])
            if parsed is not None:
                return parsed, fetched[0]
    raise RuntimeError("Klobuchar coefficients were not found in available navigation products")


def load_cached_products(rover: Path) -> DatasetProducts | None:
    """Return cached products when the rover hash, session span and files match."""
    rover = rover.resolve()
    products_dir = products_dir_for_rover(rover)
    manifest_path = products_dir / "manifest.json"
    if not manifest_path.is_file():
        return None
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("rover_sha256") != sha256_file(rover):
        return None
    start, end = scan_rover_session(rover)
    if manifest.get("utc_start") != start.isoformat() or manifest.get("utc_end") != end.isoformat():
        return None
    navigation = products_dir / manifest["navigation"]
    if not navigation.is_file() or sha256_file(navigation) != manifest["navigation_sha256"]:
        return None
    ionex = None
    if manifest.get("ionex"):
        ionex = products_dir / manifest["ionex"]
        if not ionex.is_file() or sha256_file(ionex) != manifest.get("ionex_sha256"):
            return None
    return DatasetProducts(
        dataset_dir=rover.parent,
        navigation=navigation,
        ionex=ionex,
        ionosphere=manifest["ionosphere"],
        manifest=manifest_path,
    )


def fetch_covering_gim(
    days: list[date], start: datetime, end: datetime, downloader
) -> tuple[str, list[str]] | None:
    """Download daily GIM files and return merged text when they cover the session."""
    gim_texts = []
    gim_sources = []
    for day in days:
        fetched = fetch_first_text(gim_urls(day), downloader)
        if fetched is None:
            return None
        gim_sources.append(fetched[0])
        gim_texts.append(fetched[1])
    merged_gim = merge_ionex_texts(gim_texts)
    if not gim_covers_session(merged_gim, start, end):
        return None
    return merged_gim, gim_sources


def write_manifest(products_dir: Path, manifest: dict) -> Path:
    """Write the product cache manifest."""
    manifest_path = products_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest_path


def upgrade_cached_gim(
    rover: Path, cached: DatasetProducts, downloader
) -> DatasetProducts | None:
    """Replace a Klobuchar cache with a covering GIM when one is now available."""
    start, end = scan_rover_session(rover)
    fetched = fetch_covering_gim(utc_dates(start, end), start, end, downloader)
    if fetched is None:
        return None
    merged_gim, gim_sources = fetched
    products_dir = products_dir_for_rover(rover)
    ionex_path = products_dir / "gim.inx"
    ionex_path.write_text(merged_gim)
    manifest = json.loads(cached.manifest.read_text())
    manifest["ionosphere"] = "gim"
    manifest["ionex"] = ionex_path.name
    manifest["ionex_sha256"] = sha256_file(ionex_path)
    manifest["ionex_sources"] = gim_sources
    manifest["klobuchar_source"] = None
    manifest_path = write_manifest(products_dir, manifest)
    return DatasetProducts(
        dataset_dir=rover.parent,
        navigation=cached.navigation,
        ionex=ionex_path,
        ionosphere="gim",
        manifest=manifest_path,
    )


def ensure_dataset_products(
    rover: Path,
    refresh: bool = False,
    downloader=download_bytes,
    retry_gim: bool = True,
) -> DatasetProducts:
    """Download or reuse dataset products, falling back from GIM to Klobuchar."""
    rover = rover.resolve()
    dataset_dir = dataset_dir_for_rover(rover)
    cached = None if refresh else load_cached_products(rover)
    if cached is not None:
        if cached.ionosphere == "gim" or not retry_gim:
            return cached
        upgraded = upgrade_cached_gim(rover, cached, downloader)
        return upgraded if upgraded is not None else cached

    start, end = scan_rover_session(rover)
    days = utc_dates(start, end)
    products_dir = products_dir_for_rover(rover)
    products_dir.mkdir(parents=True, exist_ok=True)

    nav_texts = []
    nav_sources = []
    for day in days:
        fetched = fetch_first_text(nav_urls(day), downloader)
        if fetched is None:
            raise RuntimeError(f"no broadcast navigation product found for {day.isoformat()}")
        nav_sources.append(fetched[0])
        nav_texts.append(fetched[1])
    merged_nav = merge_navigation_texts(nav_texts)

    ionex_path = None
    ionosphere = "klobuchar"
    klobuchar_source = None
    gim_sources: list[str] = []
    covering_gim = fetch_covering_gim(days, start, end, downloader)
    if covering_gim is not None:
        merged_gim, gim_sources = covering_gim
        ionex_path = products_dir / "gim.inx"
        ionex_path.write_text(merged_gim)
        ionosphere = "gim"
    coefficients = None
    if ionosphere == "klobuchar":
        coefficients, klobuchar_source = find_klobuchar(days, nav_texts, downloader)

    prepared = prepare_navigation_text(merged_nav, coefficients)
    if ionosphere == "klobuchar" and not header_has_klobuchar(prepared):
        raise RuntimeError("prepared navigation file still lacks Klobuchar coefficients")
    navigation = products_dir / "brdc.rnx"
    navigation.write_text(prepared)

    manifest = {
        "rover": rover.name,
        "rover_sha256": sha256_file(rover),
        "utc_start": start.isoformat(),
        "utc_end": end.isoformat(),
        "navigation": navigation.name,
        "navigation_sha256": sha256_file(navigation),
        "navigation_sources": nav_sources,
        "ionosphere": ionosphere,
        "ionex": ionex_path.name if ionex_path else None,
        "ionex_sha256": sha256_file(ionex_path) if ionex_path else None,
        "ionex_sources": gim_sources if ionosphere == "gim" else [],
        "klobuchar_source": klobuchar_source,
        "gps_minus_utc_s": GPS_MINUS_UTC_S,
    }
    manifest_path = write_manifest(products_dir, manifest)
    return DatasetProducts(
        dataset_dir=dataset_dir,
        navigation=navigation,
        ionex=ionex_path,
        ionosphere=ionosphere,
        manifest=manifest_path,
    )


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rover", type=Path, required=True)
    parser.add_argument("--refresh", action="store_true")
    return parser.parse_args()


def main():
    """Fetch products for one rover log and print the cache manifest."""
    args = parse_args()
    products = ensure_dataset_products(args.rover, refresh=args.refresh)
    print(f"navigation: {products.navigation}")
    print(f"ionosphere: {products.ionosphere}")
    if products.ionex:
        print(f"ionex: {products.ionex}")
    print(f"manifest: {products.manifest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
