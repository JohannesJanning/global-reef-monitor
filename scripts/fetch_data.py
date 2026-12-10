"""Fetch openly licensed historical SST, coral reef, and satellite datasets for Global Reef Monitor.

All sources are Public Domain (US Government / NOAA) or CC0 1.0:
  1. NOAA ERSSTv6 (1850-present, 2x2 deg monthly global SST) — Public Domain
  2. Global Coral Bleaching Database (GCBD, van Woesik & Kratochwill 2022) — CC0 1.0
  3. NOAA Coral Reef Watch (CRW) v3.1 Regional Virtual Stations (214 polygons + daily 1985-present .txt)
     and 5 km GHRSST climatology & annual peak DHW (2003-present) — Public Domain

Existing non-empty files are skipped so re-runs are fast and idempotent.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys
import time
import zipfile

import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
GCBD_DIR = RAW_DIR / "gcbd"
CRW_VS_DIR = RAW_DIR / "crw_vs"
CRW_ANNUAL_DIR = RAW_DIR / "crw_annual"

for _d in (RAW_DIR, GCBD_DIR, CRW_VS_DIR, CRW_ANNUAL_DIR):
    _d.mkdir(parents=True, exist_ok=True)

ERSST_V6_URL = "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v6/sst.mnmean.nc"
GCBD_FIGSHARE_URL = "https://ndownloader.figshare.com/files/31573496"
CRW_VS_POLYGONS_URL = "https://coralreefwatch.noaa.gov/product/vs/vs_polygons.json"
CRW_VS_DATA_INDEX_URL = "https://coralreefwatch.noaa.gov/product/vs/data.php"
CRW_VS_TXT_BASE = "https://coralreefwatch.noaa.gov/product/vs/data"
CRW_CLIM_URL = (
    "https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/"
    "v3.1_op/climatology/nc/ct5km_climatology_v3.1.nc"
)
CRW_ANNUAL_DHW_BASE = (
    "https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/"
    "v3.1_op/nc/v1.0/annual"
)


def download_file(
    url: str,
    dest: Path,
    *,
    session: requests.Session | None = None,
    min_bytes: int = 100,
    chunk_size: int = 1024 * 1024,
    timeout: int = 180,
) -> bool:
    """Download *url* to *dest* atomically, skipping if already present."""
    if dest.exists() and dest.stat().st_size >= min_bytes:
        print(f"[skip] {dest.relative_to(PROJECT_ROOT)} ({dest.stat().st_size / 1e6:.2f} MB)")
        return True

    sess = session or requests.Session()
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"[download] {url} -> {dest.relative_to(PROJECT_ROOT)}")
    for attempt in range(4):
        try:
            with sess.get(url, stream=True, timeout=timeout) as resp:
                if resp.status_code == 404:
                    print(f"  [404] Not available: {url}")
                    return False
                resp.raise_for_status()
                total = int(resp.headers.get("content-length", 0))
                downloaded = 0
                t0 = time.time()
                with open(tmp, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=chunk_size):
                        if chunk:
                            f.write(chunk)
                            downloaded += len(chunk)
                            if total and downloaded % (20 * 1024 * 1024) < chunk_size:
                                pct = 100.0 * downloaded / total
                                rate = downloaded / max(time.time() - t0, 0.1) / 1e6
                                print(
                                    f"  ... {downloaded / 1e6:.1f}/{total / 1e6:.1f} MB "
                                    f"({pct:.0f}%, {rate:.1f} MB/s)"
                                )
            tmp.rename(dest)
            print(f"[done] {dest.relative_to(PROJECT_ROOT)} ({dest.stat().st_size / 1e6:.2f} MB)")
            return True
        except Exception as exc:
            if tmp.exists():
                tmp.unlink()
            if attempt == 3:
                raise
            wait = 2 * (attempt + 1)
            print(f"  [retry {attempt + 1}] {dest.name}: {exc} (waiting {wait}s)")
            time.sleep(wait)
    return False


def fetch_gcbd(session: requests.Session) -> None:
    """Download CC0 1.0 Global Coral Bleaching Database SQLite archive."""
    db_dest = GCBD_DIR / "gcbd.db"
    if db_dest.exists() and db_dest.stat().st_size > 1_000_000:
        print(f"[skip] {db_dest.relative_to(PROJECT_ROOT)} ({db_dest.stat().st_size / 1e6:.2f} MB)")
        return

    raw_dl = GCBD_DIR / "gcbd_download.bin"
    download_file(GCBD_FIGSHARE_URL, raw_dl, session=session, min_bytes=1_000_000)

    if zipfile.is_zipfile(raw_dl):
        print("[extract] Extracting SQLite DB from GCBD Figshare archive...")
        with zipfile.ZipFile(raw_dl) as zf:
            db_members = [m for m in zf.namelist() if m.lower().endswith((".db", ".sqlite", ".sqlite3"))]
            if not db_members:
                raise RuntimeError(f"No SQLite database found inside GCBD zip: {zf.namelist()}")
            with zf.open(db_members[0]) as src, open(db_dest, "wb") as dst:
                dst.write(src.read())
        raw_dl.unlink()
    else:
        raw_dl.rename(db_dest)
    print(f"[done] {db_dest.relative_to(PROJECT_ROOT)} ({db_dest.stat().st_size / 1e6:.2f} MB)")


def build_or_load_crw_slug_map(polygons_path: Path, slug_map_path: Path) -> dict[str, dict]:
    """Ensure crw_vs_slug_map.json exists, deriving from vs_polygons.json when absent."""
    if slug_map_path.exists() and slug_map_path.stat().st_size > 1000:
        with open(slug_map_path, encoding="utf-8") as f:
            return json.load(f)

    with open(polygons_path, encoding="utf-8") as f:
        vs = json.load(f)

    slug_map: dict[str, dict] = {}
    for feat in vs.get("features", []):
        if (feat.get("geometry") or {}).get("type") != "Point":
            continue
        props = feat.get("properties") or {}
        ts_fig = str(props.get("ts_fig") or "")
        gauge_page = str(props.get("gauge_page") or "")
        if "#" in ts_fig:
            reg, slug = ts_fig.split("#", 1)
            reg = re.sub(r"\.php$", "", reg)
        else:
            reg = ""
            slug = re.sub(r"\.php$", "", gauge_page)
        slug = slug.strip()
        if not slug:
            continue
        slug_map[slug] = {
            "slug": slug,
            "name": str(props.get("name") or slug).strip(),
            "regions": [reg] if reg else [],
        }

    with open(slug_map_path, "w", encoding="utf-8") as f:
        json.dump(slug_map, f, indent=2)
    print(f"[done] Wrote {len(slug_map)} stations to {slug_map_path.relative_to(PROJECT_ROOT)}")
    return slug_map


def fetch_crw_virtual_stations(session: requests.Session) -> None:
    """Download NOAA CRW vs_polygons.json, data.php index, and all 214 daily .txt files."""
    polygons_path = RAW_DIR / "crw_vs_polygons.json"
    index_path = RAW_DIR / "crw_vs_data_index.html"
    slug_map_path = RAW_DIR / "crw_vs_slug_map.json"

    download_file(CRW_VS_POLYGONS_URL, polygons_path, session=session, min_bytes=10_000)
    download_file(CRW_VS_DATA_INDEX_URL, index_path, session=session, min_bytes=10_000)

    slug_map = build_or_load_crw_slug_map(polygons_path, slug_map_path)
    missing = [slug for slug in sorted(slug_map) if not (CRW_VS_DIR / f"{slug}.txt").exists()]
    if not missing:
        print(f"[skip] All {len(slug_map)} NOAA CRW Virtual Station .txt files already downloaded")
        return

    print(f"[download] Fetching {len(missing)} missing NOAA CRW Virtual Station .txt files...")
    for slug in missing:
        url = f"{CRW_VS_TXT_BASE}/{slug}.txt"
        download_file(url, CRW_VS_DIR / f"{slug}.txt", session=session, min_bytes=1000)
        time.sleep(0.15)


def fetch_crw_5km_annual(session: requests.Session, start_year: int = 2003) -> None:
    """Download NOAA CRW 5 km MMM climatology and annual peak DHW NetCDFs (2003-present)."""
    download_file(CRW_CLIM_URL, RAW_DIR / "ct5km_climatology_v3.1.nc", session=session, min_bytes=1_000_000)

    current_year = max(2026, datetime.now(timezone.utc).year)
    for yr in range(start_year, current_year):
        fname = f"ct5km_dhw-max_v3.1_{yr}.nc"
        download_file(f"{CRW_ANNUAL_DHW_BASE}/{fname}", CRW_ANNUAL_DIR / fname, session=session, min_bytes=1_000_000)

    ytd_fname = f"ct5km_dhw-max_v3.1_{current_year}_ytd.nc"
    ytd_dest = CRW_ANNUAL_DIR / ytd_fname
    if not download_file(f"{CRW_ANNUAL_DHW_BASE}/{ytd_fname}", ytd_dest, session=session, min_bytes=1_000_000):
        full_fname = f"ct5km_dhw-max_v3.1_{current_year}.nc"
        download_file(
            f"{CRW_ANNUAL_DHW_BASE}/{full_fname}",
            CRW_ANNUAL_DIR / full_fname,
            session=session,
            min_bytes=1_000_000,
        )


def main() -> int:
    session = requests.Session()
    session.headers["User-Agent"] = "GlobalReefMonitor/2.0 (open-science-pipeline)"

    download_file(ERSST_V6_URL, RAW_DIR / "ersst_v6_sst.mnmean.nc", session=session, min_bytes=10_000_000)
    fetch_gcbd(session)
    fetch_crw_virtual_stations(session)
    fetch_crw_5km_annual(session, start_year=2003)

    print("\nAll openly licensed raw datasets verified / downloaded successfully.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
