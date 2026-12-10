"""Ocean Temperature Anomaly & Global Coral Reef Thermal Risk Modeling Pipeline.

100% Openly Licensed Data Sources (Public Domain / CC0 1.0):
  1. NOAA ERSSTv6 (1850-01 to 2026-11, 2x2 deg monthly global SST) — Public Domain
  2. Global Coral Bleaching Database (GCBD, van Woesik & Kratochwill 2022) — CC0 1.0
  3. NOAA Coral Reef Watch (CRW) v3.1 Regional Virtual Stations (214 polygons + daily 1985-present .txt)
     and 5 km GHRSST climatology & annual peak DHW (2003-2026) — Public Domain

Outputs:
  - data/processed/meta.json
  - data/processed/sst_anom_grid.bin         (Int8,  0.05 C/step, -128=land/missing, 177x89x180)
  - data/processed/sst_abs_grid.bin          (Int8,  0.16 C/step offset 15C, -128=land/missing, 177x89x180)
  - data/processed/sst_dhw_grid.bin          (Uint8, 0.1 C-wk/step, 255=land/missing, 177x89x180)
  - data/processed/reefs_points.bin          (24 bytes/reef, struct <fffHBBBBBBBBH)
  - data/processed/reef_cell_dhw.bin         (Uint8, n_reef_cells x n_years, 0.1 C-wk, 255=missing)
  - data/processed/reef_crw_dhw.bin          (Uint8, n_reefs x 24 [2003-2026], 0.1 C-wk, 255=missing)
  - data/processed/reef_cell_anom.bin        (Int8,  n_reef_cells x n_years, 0.04 C, -128=missing)
  - data/processed/reef_cell_stats.json      (per-cell real ocean stats for individual reef inspection)
  - data/processed/stations.json             (214 official NOAA CRW Virtual Stations, 1850-2026)
  - data/processed/bleaching_surveys.json    (~450 globally representative GCBD CC0 field surveys)
  - data/processed/validation_summary.json   (temporal-split calibration, holdout validation, sensitivity)
  - data/processed/global_timeseries.json    (Global ocean vs GCBD equal-site & CRW zone-weighted series)
  - outputs/*.csv & outputs/global_coral_warming_and_risk.png
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import re
import sqlite3
import struct
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import xarray as xr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.geo_utils import (
    BASINS,
    BASIN_TO_ID,
    DHW_MISSING_U8,
    SSTA_MISSING_I8,
    SST_MISSING_I8,
    chord_to_gc_km,
    classify_basin_accurate,
    gc_km_to_chord,
    geodesic_polygon_area_km2,
    latlon_to_xyz,
    map_crw_region_to_basin,
    normalize_lon,
    sample_grid_5km,
    validate_reef_coordinates,
)
from scripts.risk_model import (
    ALERT1_DHW_THRESHOLD,
    ALERT2_DHW_THRESHOLD,
    FREQ_YEARS,
    PREINDUSTRIAL_END,
    PREINDUSTRIAL_START,
    RECENT_YEARS,
    TREND_START,
    WATCH_DHW_THRESHOLD,
    calibrate_dhm_to_dhw,
    compute_composite_risk,
    compute_crw_reference_mmm,
    compute_deseasonalized_annual_anomalies,
    compute_monthly_dhm_proxy,
    compute_preindustrial_climatology,
    evaluate_dhw_validation,
    linear_slope_per_decade,
    run_risk_sensitivity_analysis,
)

RAW_DIR = PROJECT_ROOT / "data" / "raw"
CRW_VS_DIR = RAW_DIR / "crw_vs"
CRW_ANNUAL_DIR = RAW_DIR / "crw_annual"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
OUT_DIR = PROJECT_ROOT / "outputs"
PROC_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

CRW_OFFICIAL_START_YEAR = 2003
CRW_ANNUAL_END_YEAR = 2026
CRW_ANNUAL_YEARS = list(range(CRW_OFFICIAL_START_YEAR, CRW_ANNUAL_END_YEAR + 1))  # 24 years
REEF_RECORD_FMT = "<fffHBBBBBBBBH"
REEF_RECORD_BYTES = struct.calcsize(REEF_RECORD_FMT)
assert REEF_RECORD_BYTES == 24
UNASSIGNED_COUNTRY_IDX = 65535

# Normalize ts_fig page prefixes from vs_polygons.json to geo_utils.CRW_REGION_TO_BASIN keys
_TS_FIG_REGION_NORMALIZE: dict[str, str] = {
    "atlantic_ocean": "other_atlantic",
    "australia": "other_australia",
    "southeast_asia": "other_southeast_asia",
    "us_pacific_remote_islands": "us_pacific_remote",
}

# Benchmark stations for detailed independent cross-validation (18 stations across all 7 basins,
# including all 4 Great Barrier Reef stations)
VALIDATION_BENCHMARK_SLUGS: list[str] = [
    "florida_keys",
    "fiji",
    "belize",
    "hawaii",
    "maldives",
    "seychelles",
    "galapagos",
    "hainan_island",
    "eastern_persian_gulf",
    "southern_ryukyu_islands",
    "gulf_of_aqaba",
    "gbr_far_northern",
    "gbr_northern",
    "gbr_central",
    "gbr_southern",
    "palau",
    "society_archipelago",
    "western_new_caledonia",
]


def _normalize_crw_region(region_slug: str) -> str:
    reg = (region_slug or "").strip().lower()
    if "/" in reg:
        reg = reg.split("/", 1)[0]
    reg = re.sub(r"\.php$", "", reg)
    return _TS_FIG_REGION_NORMALIZE.get(reg, reg)


def build_station_aliases(slug: str, name: str, crw_region: str) -> list[str]:
    """Generate helpful search aliases for NOAA CRW stations (GRM-16)."""
    s = slug.lower()
    n = name.lower()
    r = crw_region.lower()
    aliases: list[str] = []

    if s.startswith("gbr_") or r == "great_barrier_reef" or "gbr" in n:
        aliases.extend(["Great Barrier Reef", "GBR", "Australia"])
    if (
        "red_sea" in s
        or "red sea" in n
        or "aqaba" in s
        or "farasan" in s
        or "sinai" in s
        or "suez" in s
        or any(tok in s for tok in ("egypt", "sudan", "eritrea", "djibouti", "al_wajh", "jeddah", "yanbu"))
    ):
        aliases.append("Red Sea")
    if "ryukyu" in s or "ryukyu" in n:
        aliases.extend(["Okinawa", "Japan"])
    if "persian_gulf" in s or "persian gulf" in n or s in ("bahrain", "qatar", "kuwait", "uae", "hormuz"):
        aliases.extend(["Persian Gulf", "Arabian Gulf"])
    if "society" in s:
        aliases.extend(["Tahiti", "Moorea", "Bora Bora", "French Polynesia"])
    if s == "hawaii" or "hawaiian" in n:
        aliases.extend(["Hawaii", "Oahu", "Maui", "USA"])
    if "florida" in s:
        aliases.extend(["Florida", "USA"])
    if "galapagos" in s:
        aliases.extend(["Galápagos", "Ecuador"])
    if "belize" in s:
        aliases.extend(["Mesoamerican Reef", "Belize Barrier Reef"])
    if "maldives" in s:
        aliases.append("Indian Ocean Atolls")
    if "raja_ampat" in s or "papua" in s:
        aliases.append("Coral Triangle")
    if "bermuda" in s:
        aliases.append("North Atlantic")
    if "abrolhos" in s:
        aliases.append("South Atlantic")
    if "ningaloo" in s:
        aliases.extend(["Western Australia", "Australia"])
    if "okinawa" in n and "Okinawa" not in aliases:
        aliases.append("Okinawa")

    # Deduplicate preserving order
    seen: set[str] = set()
    out: list[str] = []
    for a in aliases:
        if a.lower() not in seen and a.lower() != n:
            seen.add(a.lower())
            out.append(a)
    return out


def parse_crw_vs_txt(path: Path) -> tuple[float | None, dict[int, float]]:
    """Parse an official NOAA CRW Virtual Station daily .txt file.

    Returns ``(mmm_noaa_official, {year: annual_peak_dhw})`` for all valid years (1985-present).
    """
    mmm_val: float | None = None
    annual_max_dhw: dict[int, float] = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    hdr_idx: int | None = None
    for idx, line in enumerate(lines[:35]):
        if "Averaged Maximum Monthly Mean:" in line and idx + 1 < len(lines):
            try:
                mmm_val = float(lines[idx + 1].strip())
            except ValueError:
                mmm_val = None
        if line.startswith("YYYY MM DD"):
            hdr_idx = idx
            break

    if hdr_idx is None:
        raise RuntimeError(f"Missing data header in NOAA CRW txt file: {path}")

    for line in lines[hdr_idx + 1 :]:
        parts = line.split()
        if len(parts) < 9:
            continue
        try:
            yr = int(parts[0])
            dhw = float(parts[8])
        except ValueError:
            continue
        if not math.isfinite(dhw) or dhw < 0.0:
            continue
        prev = annual_max_dhw.get(yr)
        if prev is None or dhw > prev:
            annual_max_dhw[yr] = dhw

    return mmm_val, annual_max_dhw


def sample_5km_array_for_points(
    arr: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    max_radius_px: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample a 5 km (3600x7200) grid for all points bit-for-bit identically to sample_grid_5km.

    Uses a vectorized fast path for exact finite pixels and invokes `sample_grid_5km`
    directly for every coastal/land pixel so antimeridian wrapping and nearest-neighbor
    great-circle distance matching are 100% authoritative.

    Returns ``(values_f32_nan_missing, src_codes_u8)`` where src_codes are:
      0 = exact 5 km pixel, 1 = coastal neighbor (<=15 km), 2 = missing.
    """
    n_lat, n_lon = arr.shape
    dlat = 180.0 / n_lat
    dlon = 360.0 / n_lon
    lat0 = 90.0 - 0.5 * dlat
    lon0 = -180.0 + 0.5 * dlon

    lats_c = np.clip(lats.astype(np.float64), -90.0, 90.0)
    lons_n = normalize_lon(lons.astype(np.float64))

    ii = np.clip(np.rint((lat0 - lats_c) / dlat).astype(np.int64), 0, n_lat - 1)
    jj = np.rint((lons_n - lon0) / dlon).astype(np.int64) % n_lon

    exact_vals = arr[ii, jj]
    exact_ok = np.isfinite(exact_vals)

    out_vals = np.full(len(lats), np.nan, dtype=np.float32)
    out_src = np.full(len(lats), 2, dtype=np.uint8)
    out_vals[exact_ok] = exact_vals[exact_ok].astype(np.float32)
    out_src[exact_ok] = 0

    # For coastal/land pixels, delegate directly to authoritative sample_grid_5km
    non_exact_idxs = np.flatnonzero(~exact_ok)
    for idx in non_exact_idxs:
        val, _dist_km, method = sample_grid_5km(
            arr, float(lats_c[idx]), float(lons_n[idx]), max_radius_px=max_radius_px
        )
        if val is not None and math.isfinite(val):
            out_vals[idx] = np.float32(val)
            out_src[idx] = 0 if method == "exact_5km" else 1
        else:
            out_vals[idx] = np.nan
            out_src[idx] = 2

    return out_vals, out_src


def downsample_crw_5km_to_ersst_2deg(arr_5km: np.ndarray) -> np.ndarray:
    """Downsample official NOAA CRW 5 km (3600x7200) DHW to ERSSTv6 2x2 deg (89x180).

    Rows 20..3580 (3560 rows = 89 * 40) align exact block centers to [88, 86, ..., -88].
    Rolling 20 columns east wraps [-181..-179] onto block 0, aligning exact centers to [-180, -178, ..., 178].
    Uses area-mean (`nanmean`) across ocean pixels within each 2-deg cell, leaving all-land cells NaN.
    """
    cropped = arr_5km[20:3580, :]
    rolled = np.roll(cropped, 20, axis=1)
    blocks = rolled.reshape(89, 40, 180, 40)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        out = np.nanmean(blocks, axis=(1, 3)).astype(np.float32)
    return out


def _clean_text(val: object) -> str:
    if val is None:
        return ""
    if isinstance(val, bytes):
        return val.decode("utf-8", errors="replace").strip()
    return str(val).strip()


def load_gcbd_reefs(db_path: Path) -> list[dict]:
    """Load, filter, and deduplicate warm-water coral reef sites from CC0 1.0 GCBD SQLite."""
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    rows = cur.execute(
        """
        SELECT
            s.Site_ID,
            s.Latitude_Degrees,
            s.Longitude_Degrees,
            s.Site_Name,
            c.Country_Name,
            o.Ocean_Name,
            r.Realm_Name,
            e.Ecoregion_Name,
            d.Data_Source,
            COUNT(DISTINCT se.Sample_ID) AS obs_count,
            MAX(CASE WHEN b.Percent_Bleached BETWEEN 0.0 AND 100.0 THEN b.Percent_Bleached END) AS max_bleach_pct
        FROM Site_Info_tbl s
        LEFT JOIN Sample_Event_tbl se ON se.Site_ID = s.Site_ID
        LEFT JOIN Bleaching_tbl b ON b.Sample_ID = se.Sample_ID
        LEFT JOIN Country_Name_LUT c ON c.Country_ID = s.Country_Name
        LEFT JOIN Ocean_Name_LUT o ON o.Ocean_ID = s.Ocean_Name
        LEFT JOIN Realm_Name_LUT r ON r.Realm_ID = s.Realm_Name
        LEFT JOIN Ecoregion_Name_LUT e ON e.Ecoregion_ID = s.Ecoregion_Name
        LEFT JOIN Data_Source_LUT d ON d.Data_Source_ID = s.Data_Source
        GROUP BY s.Site_ID
        ORDER BY s.Site_ID ASC
        """
    ).fetchall()
    conn.close()

    dedup: dict[tuple[float, float], dict] = {}
    n_filtered_range = 0
    n_merged_dups = 0

    for (
        site_id,
        lat_raw,
        lon_raw,
        site_name,
        country,
        ocean,
        realm,
        ecoregion,
        data_source,
        obs_count,
        max_bleach_pct,
    ) in rows:
        if lat_raw is None or lon_raw is None:
            n_filtered_range += 1
            continue
        lat_f = float(lat_raw)
        lon_f = float(lon_raw)
        if not (math.isfinite(lat_f) and math.isfinite(lon_f)):
            n_filtered_range += 1
            continue
        lon_f = float(normalize_lon(lon_f))
        if not (-36.0 <= lat_f <= 36.0 and -180.0 <= lon_f <= 180.0):
            n_filtered_range += 1
            continue

        # Key on exact float32 representation so reefs_points.bin has zero duplicates post-serialization
        lat_32 = float(np.float32(lat_f))
        lon_32 = float(np.float32(lon_f))
        key = (lat_32, lon_32)
        obs = max(1, int(obs_count or 0))
        mb = float(max_bleach_pct) if (max_bleach_pct is not None and math.isfinite(float(max_bleach_pct))) else None

        if key in dedup:
            n_merged_dups += 1
            rec = dedup[key]
            rec["obs_count"] += obs
            if mb is not None:
                rec["max_bleach_pct"] = mb if rec["max_bleach_pct"] is None else max(rec["max_bleach_pct"], mb)
            if not rec["country"] and country:
                rec["country"] = _clean_text(country)
            if not rec["site_name"] and site_name:
                rec["site_name"] = _clean_text(site_name)
        else:
            dedup[key] = {
                "site_id": int(site_id),
                "lat": lat_32,
                "lon": lon_32,
                "site_name": _clean_text(site_name),
                "country": _clean_text(country),
                "ocean": _clean_text(ocean),
                "realm": _clean_text(realm),
                "ecoregion": _clean_text(ecoregion),
                "data_source": _clean_text(data_source),
                "obs_count": obs,
                "max_bleach_pct": mb,
            }

    sites = list(dedup.values())
    print(
        f"   GCBD QC: {len(rows):,} raw sites -> filtered {n_filtered_range} outside [-36,36], "
        f"merged {n_merged_dups} exact coordinate duplicates -> {len(sites):,} unique warm-water reef sites"
    )
    return sites


def extract_gcbd_bleaching_surveys(db_path: Path, target_count: int = 450) -> dict:
    """Extract a rich, globally representative set of ~450 GCBD CC0 field bleaching surveys.

    Requires ``Percent_Bleached IS NOT NULL``, prefers the most recent survey per 0.05 deg
    grid cell, balances representation across all 7 coral provinces and severity tiers
    (severe, moderate, mild, healthy), and sorts newest-first.
    """
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    rows = cur.execute(
        """
        SELECT
            s.Latitude_Degrees,
            s.Longitude_Degrees,
            s.Site_Name,
            c.Country_Name,
            e.Ecoregion_Name,
            d.Data_Source,
            se.Date_Year,
            se.Date_Month,
            se.Date_Day,
            se.Depth_m,
            b.Percent_Bleached,
            b.Severity_Code,
            sv.Severity_Code AS Severity_Label
        FROM Bleaching_tbl b
        JOIN Sample_Event_tbl se ON se.Sample_ID = b.Sample_ID
        JOIN Site_Info_tbl s ON s.Site_ID = se.Site_ID
        LEFT JOIN Country_Name_LUT c ON c.Country_ID = s.Country_Name
        LEFT JOIN Ecoregion_Name_LUT e ON e.Ecoregion_ID = s.Ecoregion_Name
        LEFT JOIN Data_Source_LUT d ON d.Data_Source_ID = s.Data_Source
        LEFT JOIN Severity_Code_LUT sv ON sv.Severity_ID = b.Severity_Code
        WHERE b.Percent_Bleached IS NOT NULL
          AND b.Percent_Bleached BETWEEN 0.0 AND 100.0
          AND s.Latitude_Degrees BETWEEN -36.0 AND 36.0
          AND s.Longitude_Degrees IS NOT NULL
          AND se.Date_Year IS NOT NULL
        """
    ).fetchall()
    conn.close()

    total_records = len(rows)

    def _derive_severity(pct: float, sev_code: int | None, sev_label: str) -> tuple[int, str]:
        if sev_code is not None and sev_code >= 0:
            code = int(sev_code)
            if sev_label:
                return code, sev_label
        if pct <= 0.0:
            return 0, "No Bleaching"
        if pct <= 10.0:
            return 1, "Mild (1-10% Bleached)"
        if pct <= 50.0:
            return 2, "Moderate (11-50% Bleached)"
        return 3, "Severe (>50% Bleached)"

    # Keep most recent survey per 0.05 deg grid cell (tie-break: higher severity / non-empty name)
    by_cell: dict[tuple[int, int], tuple[tuple[int, int, int, float], dict]] = {}
    for (
        lat_raw,
        lon_raw,
        site_name,
        country,
        ecoregion,
        data_source,
        yr,
        mo,
        dy,
        depth_m,
        pct_b,
        sev_code,
        sev_label,
    ) in rows:
        lat_f = float(lat_raw)
        lon_f = float(normalize_lon(float(lon_raw)))
        if not (math.isfinite(lat_f) and math.isfinite(lon_f)):
            continue
        y_i = int(round(float(yr)))
        m_i = int(round(float(mo))) if mo is not None and math.isfinite(float(mo)) and 1 <= float(mo) <= 12 else 0
        d_i = int(round(float(dy))) if dy is not None and math.isfinite(float(dy)) and 1 <= float(dy) <= 31 else 0
        if m_i > 0 and d_i > 0:
            date_str = f"{y_i:04d}-{m_i:02d}-{d_i:02d}"
        elif m_i > 0:
            date_str = f"{y_i:04d}-{m_i:02d}"
        else:
            date_str = f"{y_i:04d}"

        pct_f = float(pct_b)
        sc, sl = _derive_severity(pct_f, int(sev_code) if sev_code is not None else None, _clean_text(sev_label))
        sn = _clean_text(site_name) or _clean_text(ecoregion) or _clean_text(country) or "GCBD Reef Site"
        depth_val = round(float(depth_m), 1) if (depth_m is not None and math.isfinite(float(depth_m))) else None
        basin = classify_basin_accurate(lat_f, lon_f)

        cell_key = (int(round(lat_f / 0.05)), int(round(lon_f / 0.05)))
        sort_key = (y_i, m_i, d_i, pct_f)
        rec = {
            "site_name": sn,
            "country": _clean_text(country) or "Unknown",
            "lat": round(lat_f, 5),
            "lon": round(lon_f, 5),
            "date": date_str,
            "percent_bleached": round(pct_f, 1),
            "severity_code": sc,
            "severity_label": sl,
            "depth_m": depth_val,
            "data_source": _clean_text(data_source) or "GCBD",
            "ecoregion": _clean_text(ecoregion) or "Unknown",
            "basin": basin,
            "_sort_key": sort_key,
        }
        prev = by_cell.get(cell_key)
        if prev is None or sort_key > prev[0]:
            by_cell[cell_key] = (sort_key, rec)

    unique_cells = [v[1] for v in by_cell.values()]

    # Stratify globally across all 7 basins so Atlantic/Florida surveys don't crowd out Indo-Pacific;
    # within each basin, round-robin across severity buckets (severe, moderate, mild, healthy) newest-first
    by_basin: dict[str, list[dict]] = {b: [] for b in BASINS}
    for rec in unique_cells:
        by_basin[rec["basin"]].append(rec)

    basin_queues: dict[str, list[dict]] = {}
    for b in BASINS:
        buckets: dict[int, list[dict]] = {3: [], 2: [], 1: [], 0: []}
        for rec in by_basin[b]:
            buckets[rec["severity_code"]].append(rec)
        for k in buckets:
            buckets[k].sort(key=lambda r: r["_sort_key"], reverse=True)
        # Interleave severe, moderate, healthy, mild within each basin
        interleaved: list[dict] = []
        order = [3, 2, 0, 1]
        while any(buckets[k] for k in order):
            for k in order:
                if buckets[k]:
                    interleaved.append(buckets[k].pop(0))
        basin_queues[b] = interleaved

    selected: list[dict] = []
    while len(selected) < target_count and any(basin_queues[b] for b in BASINS):
        for b in BASINS:
            if len(selected) >= target_count:
                break
            if basin_queues[b]:
                selected.append(basin_queues[b].pop(0))

    # Final ordering: newest-first
    selected.sort(key=lambda r: r["_sort_key"], reverse=True)
    for rec in selected:
        rec.pop("_sort_key", None)

    return {
        "source": "Global Coral Bleaching Database (GCBD v1.0, van Woesik & Kratochwill 2022)",
        "license": "CC0 1.0 Universal (Public Domain Dedication)",
        "citation": "van Woesik, R., & Kratochwill, C. (2022). A global coral-bleaching database, 1980–2020. Scientific Data, 9(1), 20.",
        "total_percent_bleached_records": total_records,
        "unique_005deg_cells": len(unique_cells),
        "survey_count": len(selected),
        "surveys": selected,
    }


def _round_or_none(val: float | None, ndigits: int = 2) -> float | None:
    if val is None or not math.isfinite(float(val)):
        return None
    return round(float(val), ndigits)


def main() -> int:
    print("1. Loading NOAA ERSSTv6 NetCDF (1850-2026)...")
    ds = xr.open_dataset(RAW_DIR / "ersst_v6_sst.mnmean.nc")
    sst_raw = ds["sst"].values.astype(np.float32)  # (T, 89, 180)
    lats = ds["lat"].values.astype(np.float32)     # 88 .. -88
    lons_raw = ds["lon"].values.astype(np.float32) # 0 .. 358
    times = pd.to_datetime(ds["time"].values)
    ds.close()

    lons_shifted = np.where(lons_raw >= 180.0, lons_raw - 360.0, lons_raw)
    lon_order = np.argsort(lons_shifted)
    lons = lons_shifted[lon_order]
    sst = sst_raw[:, :, lon_order]
    sst = np.where((sst < -5.0) | (sst > 45.0), np.nan, sst)

    months_arr = times.month.values
    years_of_months = times.year.values
    unique_years = np.unique(years_of_months)
    n_years = len(unique_years)
    n_lat, n_lon = len(lats), len(lons)
    last_date_str = times[-1].strftime("%Y-%m")
    print(
        f"   Loaded {len(times)} months ({times[0].strftime('%Y-%m')} to {last_date_str}), "
        f"{n_years} years, grid {n_lat}x{n_lon}"
    )

    # 2. Pre-industrial 1850-1900 climatology, deseasonalized anomalies, & CRW ref MMM (1985-1990+1993)
    print("2. Computing 1850-1900 pre-industrial climatology & NOAA CRW reference MMM (1985-1990 + 1993)...")
    preind_clim = compute_preindustrial_climatology(
        sst, years_of_months, months_arr, start_year=PREINDUSTRIAL_START, end_year=PREINDUSTRIAL_END
    )
    anom_res = compute_deseasonalized_annual_anomalies(
        sst, years_of_months, months_arr, preind_clim["monthly_climatology"], unique_years
    )
    crw_ref_clim = compute_crw_reference_mmm(sst, years_of_months, months_arr)

    base_annual_mean = preind_clim["annual_mean"].astype(np.float32)
    mmm_preind_grid = preind_clim["mmm"].astype(np.float32)
    mmm_crw_grid = crw_ref_clim["mmm"].astype(np.float32)
    monthly_anom = anom_res["monthly_anom"].astype(np.float32)
    ann_anom_grid = anom_res["ann_anom"].astype(np.float32)
    ann_abs_grid = anom_res["ann_abs"].astype(np.float32)

    valid_ocean = np.isfinite(base_annual_mean) & np.all(np.isfinite(ann_anom_grid), axis=0)
    print(f"   Valid ocean cells: {int(valid_ocean.sum())} / {n_lat * n_lon}")

    # Area-weighted global ocean and tropical ocean (30S-30N) SST time series
    lat_weights = np.cos(np.deg2rad(lats))[:, None] * np.ones((1, n_lon), dtype=np.float32)
    global_w = np.where(valid_ocean, lat_weights, 0.0)
    global_w /= global_w.sum()

    trop_mask = valid_ocean & (np.abs(lats)[:, None] <= 30.0)
    trop_w = np.where(trop_mask, lat_weights, 0.0)
    trop_w /= trop_w.sum()

    global_ocean_anom = np.nansum(ann_anom_grid * global_w[None, :, :], axis=(1, 2))
    global_ocean_sst = np.nansum(ann_abs_grid * global_w[None, :, :], axis=(1, 2))
    tropical_ocean_anom = np.nansum(ann_anom_grid * trop_w[None, :, :], axis=(1, 2))

    # Build 3D unit-sphere KDTree over valid ERSSTv6 ocean cells
    ocean_ij = np.argwhere(valid_ocean)
    ocean_lats = lats[ocean_ij[:, 0]]
    ocean_lons = lons[ocean_ij[:, 1]]
    ocean_xyz = latlon_to_xyz(ocean_lats, ocean_lons)
    ocean_tree = cKDTree(ocean_xyz)

    # 3. Parse 214 official NOAA CRW Virtual Stations + calibrate pre-2003 ERSSTv6 DHM proxy
    print("3. Parsing 214 official NOAA CRW Regional Virtual Stations & running temporal-split calibration...")
    with open(RAW_DIR / "crw_vs_polygons.json", encoding="utf-8") as f:
        vs_geo = json.load(f)
    with open(RAW_DIR / "crw_vs_slug_map.json", encoding="utf-8") as f:
        slug_map = json.load(f)

    point_by_slug: dict[str, dict] = {}
    poly_by_slug: dict[str, dict] = {}
    for feat in vs_geo.get("features", []):
        props = feat.get("properties") or {}
        ts_fig = str(props.get("ts_fig") or "")
        gauge_page = str(props.get("gauge_page") or "")
        if "#" in ts_fig:
            slug = ts_fig.split("#", 1)[1].strip()
        else:
            slug = re.sub(r"\.php$", "", gauge_page).strip()
        gtype = (feat.get("geometry") or {}).get("type")
        if gtype == "Point":
            point_by_slug[slug] = feat
        elif gtype in ("Polygon", "MultiPolygon"):
            poly_by_slug[slug] = feat

    assert len(point_by_slug) == 214, f"Expected 214 NOAA CRW station points, got {len(point_by_slug)}"
    assert len(poly_by_slug) == 214, f"Expected 214 NOAA CRW station polygons, got {len(poly_by_slug)}"

    # First pass: load ERSSTv6 monthly series, raw ERSSTv6 DHM, and official CRW VS daily DHW for all 214 stations
    station_drafts: list[dict] = []
    train_dhm_list: list[float] = []
    train_dhw_list: list[float] = []
    val_even_dhm_list: list[float] = []
    val_even_dhw_list: list[float] = []
    val_pre03_dhm_list: list[float] = []
    val_pre03_dhw_list: list[float] = []

    year_to_idx = {int(y): i for i, y in enumerate(unique_years)}
    radius_290_chord = float(gc_km_to_chord(290.0))

    for slug in sorted(point_by_slug.keys()):
        pt_feat = point_by_slug[slug]
        poly_feat = poly_by_slug[slug]
        props = pt_feat.get("properties") or {}
        name = str(props.get("name") or slug_map.get(slug, {}).get("name") or slug).strip()
        slon_raw, slat_raw = pt_feat["geometry"]["coordinates"][:2]
        slat = float(slat_raw)
        slon = float(normalize_lon(float(slon_raw)))

        ts_fig = str(props.get("ts_fig") or "")
        raw_reg = ts_fig.split(".php#", 1)[0] if ".php#" in ts_fig else (slug_map.get(slug, {}).get("regions") or [""])[0]
        norm_reg = _normalize_crw_region(raw_reg)
        basin = map_crw_region_to_basin(norm_reg, name)
        reef_zone_area_km2 = geodesic_polygon_area_km2(poly_feat.get("geometry"))
        aliases = build_station_aliases(slug, name, raw_reg)

        txt_path = CRW_VS_DIR / f"{slug}.txt"
        mmm_noaa_official, crw_ann_dhw_map = parse_crw_vs_txt(txt_path)

        # IDW blend of up to 4 nearest ERSSTv6 ocean cells within 290 km (great-circle chord)
        sxyz = latlon_to_xyz(slat, slon)
        d4, i4 = ocean_tree.query(sxyz, k=4)
        within = d4 <= radius_290_chord
        if not np.any(within):
            sel_idx = i4[:1]
            sel_w = np.array([1.0], dtype=np.float64)
        else:
            sel_idx = i4[within]
            sel_d = np.maximum(d4[within], 1e-6)
            sel_w = 1.0 / (sel_d ** 2)
            sel_w /= sel_w.sum()

        m_sst = np.zeros(len(times), dtype=np.float64)
        for oi, w in zip(sel_idx, sel_w):
            li, lj = ocean_ij[oi]
            m_sst += w * sst[:, li, lj]

        st_preind = compute_preindustrial_climatology(
            m_sst, years_of_months, months_arr, start_year=PREINDUSTRIAL_START, end_year=PREINDUSTRIAL_END
        )
        st_anom_res = compute_deseasonalized_annual_anomalies(
            m_sst, years_of_months, months_arr, st_preind["monthly_climatology"], unique_years
        )
        st_crw_ref = compute_crw_reference_mmm(m_sst, years_of_months, months_arr)

        # Raw monthly DHM (scale_to_dhw=1.0, hs_threshold=0.0 C, 3-month window) vs CRW reference MMM!
        dhm_raw_res = compute_monthly_dhm_proxy(
            m_sst,
            years_of_months,
            unique_years,
            st_crw_ref["mmm"],
            scale_to_dhw=1.0,
        )
        peak_dhm_raw = dhm_raw_res["peak_dhm"]

        # Build strict temporal split arrays for calibration & holdout validation
        for yr in range(2003, 2026):
            obs = crw_ann_dhw_map.get(yr)
            pred_dhm = float(peak_dhm_raw[year_to_idx[yr]])
            if obs is None or not math.isfinite(pred_dhm):
                continue
            if yr % 2 == 1:
                train_dhm_list.append(pred_dhm)
                train_dhw_list.append(obs)
            else:
                val_even_dhm_list.append(pred_dhm)
                val_even_dhw_list.append(obs)

        for yr in range(1985, 2003):
            obs = crw_ann_dhw_map.get(yr)
            pred_dhm = float(peak_dhm_raw[year_to_idx[yr]])
            if obs is None or not math.isfinite(pred_dhm):
                continue
            val_pre03_dhm_list.append(pred_dhm)
            val_pre03_dhw_list.append(obs)

        station_drafts.append(
            {
                "slug": slug,
                "name": name,
                "crw_region": raw_reg,
                "lat": slat,
                "lon": slon,
                "basin": basin,
                "aliases": aliases,
                "reef_zone_area_km2": reef_zone_area_km2,
                "mmm_noaa_official": mmm_noaa_official,
                "crw_ann_dhw_map": crw_ann_dhw_map,
                "base_sst_1850_1900": float(st_preind["annual_mean"]),
                "mmm_preind": float(st_preind["mmm"]),
                "mmm_crw_ersst_ref": float(st_crw_ref["mmm"]),
                "warmest_month": int(st_preind["warmest_month"]) if st_preind["warmest_month"] else None,
                "ann_anom": st_anom_res["ann_anom"].astype(np.float64),
                "ann_sst": st_anom_res["ann_abs"].astype(np.float64),
                "peak_dhm_raw": peak_dhm_raw.astype(np.float64),
            }
        )

    # Fit strict temporal-split DHM -> DHW_proxy calibration (train: odd years 2003-2025)
    cal_res = calibrate_dhm_to_dhw(
        train_dhm_list,
        train_dhw_list,
        fit_intercept=False,
        val_dhm=val_even_dhm_list,
        val_dhw=val_even_dhw_list,
    )
    cal_slope = float(cal_res["slope"])
    val_pre03_metrics = evaluate_dhw_validation(
        np.asarray(val_pre03_dhm_list) * cal_slope, val_pre03_dhw_list
    )
    val_combined_metrics = evaluate_dhw_validation(
        np.concatenate([np.asarray(val_pre03_dhm_list), np.asarray(val_even_dhm_list)]) * cal_slope,
        np.concatenate([np.asarray(val_pre03_dhw_list), np.asarray(val_even_dhw_list)]),
    )
    print(
        f"   DHM->DHW calibration (odd 2003-2025, n={cal_res['n_train']}): slope={cal_slope:.4f} | "
        f"Even 2003-2025 holdout MAE={cal_res['holdout_metrics']['mae']:.2f}, r={cal_res['holdout_metrics']['pearson_r']:.3f} | "
        f"1985-2002 holdout MAE={val_pre03_metrics['mae']:.2f}, r={val_pre03_metrics['pearson_r']:.3f}"
    )

    # 4. Load CC0 1.0 GCBD reef sites, run strict QC, match to ERSSTv6 & official NOAA CRW 5 km grids
    print("4. Loading CC0 1.0 GCBD coral reef sites & validating coordinates...")
    gcbd_sites = load_gcbd_reefs(RAW_DIR / "gcbd" / "gcbd.db")
    n_reefs = len(gcbd_sites)
    reef_lats = np.array([s["lat"] for s in gcbd_sites], dtype=np.float32)
    reef_lons = np.array([s["lon"] for s in gcbd_sites], dtype=np.float32)
    reef_obs = np.array([s["obs_count"] for s in gcbd_sites], dtype=np.float32)
    reef_max_bleach_u8 = np.array(
        [
            int(np.clip(round(s["max_bleach_pct"]), 0, 100)) if s["max_bleach_pct"] is not None else 255
            for s in gcbd_sites
        ],
        dtype=np.uint8,
    )

    qc = validate_reef_coordinates(reef_lats, reef_lons)
    assert qc["is_valid"], f"GCBD coordinate QC failed: {qc}"
    assert len(qc["south_atlantic_anomaly_indices"]) == 0, "Phantom South Atlantic reefs detected!"
    assert qc["duplicate_count"] == 0, f"Duplicate coordinates detected: {qc['duplicate_count']}"
    assert len(qc["cold_water_indices"]) == 0, "Cold-water (>36 deg) coordinates detected!"
    print(f"   Coordinate QC PASSED: {n_reefs:,} verified warm-water reef sites (0 anomalies, 0 duplicates)")

    reef_basins = [classify_basin_accurate(float(la), float(lo)) for la, lo in zip(reef_lats, reef_lons)]
    reef_basin_ids = np.array([BASIN_TO_ID[b] for b in reef_basins], dtype=np.uint8)

    reef_xyz = latlon_to_xyz(reef_lats.astype(np.float64), reef_lons.astype(np.float64))
    dists_chord, nearest_ocean_idx = ocean_tree.query(reef_xyz, k=1)
    dists_ersst_km = chord_to_gc_km(dists_chord)
    print(
        f"   Matched {n_reefs:,} GCBD reef sites to ERSSTv6: "
        f"median={float(np.median(dists_ersst_km)):.1f} km, max={float(np.max(dists_ersst_km)):.1f} km"
    )

    unique_ocean_ids, reef_cell_local_idx = np.unique(nearest_ocean_idx, return_inverse=True)
    n_reef_cells = len(unique_ocean_ids)
    print(f"   GCBD reef sites span {n_reef_cells} unique 2x2 deg ERSSTv6 ocean cells")

    # 5. Sample official NOAA CRW 5 km MMM & 2003-2026 annual peak DHW for EVERY GCBD reef site
    #    AND downsample official 5 km DHW to 2x2 deg for 2003-2026 globe & cell fallback
    print("5. Sampling official NOAA CRW 5 km MMM & 2003-2026 annual peak DHW across all reef sites...")
    with netCDF4.Dataset(RAW_DIR / "ct5km_climatology_v3.1.nc", "r") as nc:
        mmm_5km_grid = np.ma.filled(nc.variables["sst_clim_mmm"][0], np.nan).astype(np.float32)
    reef_mmm_5km, _ = sample_5km_array_for_points(mmm_5km_grid, reef_lats, reef_lons, max_radius_px=3)
    del mmm_5km_grid

    reef_crw_dhw = np.full((n_reefs, len(CRW_ANNUAL_YEARS)), np.nan, dtype=np.float32)
    reef_crw_src_best = np.full(n_reefs, 2, dtype=np.uint8)
    crw_2deg_annual = np.full((len(CRW_ANNUAL_YEARS), n_lat, n_lon), np.nan, dtype=np.float32)

    for yi, yr in enumerate(CRW_ANNUAL_YEARS):
        p_full = CRW_ANNUAL_DIR / f"ct5km_dhw-max_v3.1_{yr}.nc"
        p_ytd = CRW_ANNUAL_DIR / f"ct5km_dhw-max_v3.1_{yr}_ytd.nc"
        nc_path = p_full if p_full.exists() else p_ytd
        if not nc_path.exists():
            raise FileNotFoundError(f"Missing official NOAA CRW 5 km DHW file for {yr}")
        with netCDF4.Dataset(nc_path, "r") as nc:
            dhw_5km = np.ma.filled(nc.variables["degree_heating_week"][0], np.nan).astype(np.float32)
        vals_yr, src_yr = sample_5km_array_for_points(dhw_5km, reef_lats, reef_lons, max_radius_px=3)
        reef_crw_dhw[:, yi] = vals_yr
        reef_crw_src_best = np.minimum(reef_crw_src_best, src_yr)
        crw_2deg_annual[yi] = downsample_crw_5km_to_ersst_2deg(dhw_5km)

    n_exact_5km = int(np.sum(reef_crw_src_best == 0))
    n_coastal_5km = int(np.sum(reef_crw_src_best == 1))
    n_missing_5km = int(np.sum(reef_crw_src_best == 2))
    print(
        f"   5 km CRW coverage across {n_reefs:,} reefs: "
        f"exact_5km={n_exact_5km:,} ({100.0 * n_exact_5km / n_reefs:.1f}%), "
        f"coastal<=15km={n_coastal_5km:,} ({100.0 * n_coastal_5km / n_reefs:.1f}%), "
        f"missing={n_missing_5km:,} ({100.0 * n_missing_5km / n_reefs:.2f}%)"
    )

    # 6. Compute full-globe 1850-2026 stitched DHW & export binary globe grids
    print("6. Computing full-globe 1850-2026 grids (1850-2002 calibrated proxy + 2003-2026 official CRW)...")
    pre_2003_years = unique_years[unique_years < CRW_OFFICIAL_START_YEAR]
    pre_mask_m = years_of_months < CRW_OFFICIAL_START_YEAR
    globe_dhm_res = compute_monthly_dhm_proxy(
        sst[pre_mask_m],
        years_of_months[pre_mask_m],
        pre_2003_years,
        mmm_crw_grid,
        scale_to_dhw=cal_slope,
    )

    ann_max_dhw_grid = np.full((n_years, n_lat, n_lon), np.nan, dtype=np.float32)
    for pi, y in enumerate(pre_2003_years):
        ann_max_dhw_grid[year_to_idx[int(y)]] = globe_dhm_res["peak_dhw_proxy"][pi]
    for ci_y, y in enumerate(CRW_ANNUAL_YEARS):
        ann_max_dhw_grid[year_to_idx[int(y)]] = crw_2deg_annual[ci_y]

    # Export sst_anom_grid.bin, sst_abs_grid.bin, sst_dhw_grid.bin
    np.where(
        valid_ocean[None, :, :] & np.isfinite(ann_anom_grid),
        np.clip(np.rint(ann_anom_grid / 0.05), -127, 127),
        SSTA_MISSING_I8,
    ).astype(np.int8).tofile(PROC_DIR / "sst_anom_grid.bin")

    np.where(
        valid_ocean[None, :, :] & np.isfinite(ann_abs_grid),
        np.clip(np.rint((ann_abs_grid - 15.0) / 0.16), -127, 127),
        SST_MISSING_I8,
    ).astype(np.int8).tofile(PROC_DIR / "sst_abs_grid.bin")

    np.where(
        valid_ocean[None, :, :] & np.isfinite(ann_max_dhw_grid),
        np.clip(np.rint(ann_max_dhw_grid * 10.0), 0, 254),
        DHW_MISSING_U8,
    ).astype(np.uint8).tofile(PROC_DIR / "sst_dhw_grid.bin")

    # 7. Compute per-cell stats & individual reef-site composite risk (identical compute_composite_risk!)
    print("7. Computing per-cell ocean stats & individual composite risk for all GCBD reef sites...")
    cell_ann_anom = np.full((n_reef_cells, n_years), np.nan, dtype=np.float32)
    cell_ann_sst = np.full((n_reef_cells, n_years), np.nan, dtype=np.float32)
    cell_peak_dhw = np.full((n_reef_cells, n_years), np.nan, dtype=np.float32)
    reef_cell_stats: list[dict] = []

    trend_mask = unique_years >= TREND_START
    for ci, oidx in enumerate(unique_ocean_ids):
        li, lj = ocean_ij[oidx]
        c_anom = ann_anom_grid[:, li, lj]
        c_sst = ann_abs_grid[:, li, lj]
        c_dhw = ann_max_dhw_grid[:, li, lj]
        cell_ann_anom[ci] = c_anom
        cell_ann_sst[ci] = c_sst
        cell_peak_dhw[ci] = c_dhw

        tr = linear_slope_per_decade(unique_years[trend_mask], c_anom[trend_mask])
        reef_cell_stats.append(
            {
                "base_sst_1850_1900": _round_or_none(float(base_annual_mean[li, lj]), 2),
                "recent_sst_10y": _round_or_none(float(np.nanmean(c_sst[-RECENT_YEARS:])), 2),
                "delta_t_recent": _round_or_none(float(np.nanmean(c_anom[-RECENT_YEARS:])), 3),
                "trend_decade_modern": _round_or_none(tr[0], 3) if tr is not None else None,
                "trend_se_decade": _round_or_none(tr[1], 3) if tr is not None else None,
                "mmm_crw_ref": _round_or_none(float(mmm_crw_grid[li, lj]), 2),
                "lat": round(float(lats[li]), 2),
                "lon": round(float(lons[lj]), 2),
            }
        )

    # Stitch each individual reef site's 1850-2026 DHW & evaluate compute_composite_risk()
    split_idx = year_to_idx[CRW_OFFICIAL_START_YEAR]
    reef_risk_scores = np.full(n_reefs, np.nan, dtype=np.float32)
    reef_risk_u8 = np.full(n_reefs, 255, dtype=np.uint8)
    reef_sub_w_u8 = np.full(n_reefs, 255, dtype=np.uint8)
    reef_sub_v_u8 = np.full(n_reefs, 255, dtype=np.uint8)
    reef_sub_s_u8 = np.full(n_reefs, 255, dtype=np.uint8)
    reef_sub_f_u8 = np.full(n_reefs, 255, dtype=np.uint8)

    reef_dhw_buf = np.empty(n_years, dtype=np.float64)
    for r_i in range(n_reefs):
        ci = int(reef_cell_local_idx[r_i])
        reef_dhw_buf[:split_idx] = cell_peak_dhw[ci, :split_idx]
        reef_dhw_buf[split_idx:] = reef_crw_dhw[r_i]
        rc = compute_composite_risk(unique_years, cell_ann_anom[ci], reef_dhw_buf)
        if rc["risk_score"] is not None:
            reef_risk_scores[r_i] = float(rc["risk_score"])
            reef_risk_u8[r_i] = int(np.clip(round(rc["risk_score"]), 0, 100))
        if rc["sub_warming"] is not None:
            reef_sub_w_u8[r_i] = int(np.clip(round(rc["sub_warming"]), 0, 100))
        if rc["sub_velocity"] is not None:
            reef_sub_v_u8[r_i] = int(np.clip(round(rc["sub_velocity"]), 0, 100))
        if rc["sub_severity"] is not None:
            reef_sub_s_u8[r_i] = int(np.clip(round(rc["sub_severity"]), 0, 100))
        if rc["sub_frequency"] is not None:
            reef_sub_f_u8[r_i] = int(np.clip(round(rc["sub_frequency"]), 0, 100))

    # Write reefs_points.bin (EXACT 24-byte struct <fffHBBBBBBBBH)
    with open(PROC_DIR / "reefs_points.bin", "wb") as f:
        for i in range(n_reefs):
            f.write(
                struct.pack(
                    REEF_RECORD_FMT,
                    float(reef_lats[i]),
                    float(reef_lons[i]),
                    float(reef_obs[i]),
                    int(reef_cell_local_idx[i]),
                    int(reef_risk_u8[i]),
                    int(reef_basin_ids[i]),
                    int(reef_sub_w_u8[i]),
                    int(reef_sub_v_u8[i]),
                    int(reef_sub_s_u8[i]),
                    int(reef_sub_f_u8[i]),
                    int(reef_crw_src_best[i]),
                    int(reef_max_bleach_u8[i]),
                    UNASSIGNED_COUNTRY_IDX,
                )
            )

    # Write reef_cell_dhw.bin, reef_crw_dhw.bin, reef_cell_anom.bin, reef_cell_stats.json
    np.where(
        np.isfinite(cell_peak_dhw),
        np.clip(np.rint(cell_peak_dhw * 10.0), 0, 254),
        DHW_MISSING_U8,
    ).astype(np.uint8).tofile(PROC_DIR / "reef_cell_dhw.bin")

    np.where(
        np.isfinite(reef_crw_dhw),
        np.clip(np.rint(reef_crw_dhw * 10.0), 0, 254),
        DHW_MISSING_U8,
    ).astype(np.uint8).tofile(PROC_DIR / "reef_crw_dhw.bin")

    np.where(
        np.isfinite(cell_ann_anom),
        np.clip(np.rint(cell_ann_anom / 0.04), -127, 127),
        SSTA_MISSING_I8,
    ).astype(np.int8).tofile(PROC_DIR / "reef_cell_anom.bin")

    with open(PROC_DIR / "reef_cell_stats.json", "w", encoding="utf-8") as f:
        json.dump(reef_cell_stats, f)

    # 8. Finalize all 214 official NOAA CRW stations with stitched 1850-2026 DHW & GCBD site counts
    print("8. Finalizing 214 NOAA CRW Virtual Stations (stitched 1850-2002 proxy + 2003-2026 official CRW)...")
    reef_site_tree = cKDTree(reef_xyz)
    radius_250_chord = float(gc_km_to_chord(250.0))

    stations_out: list[dict] = []
    station_rows_csv: list[dict] = []
    draft_by_slug: dict[str, dict] = {}

    for d in station_drafts:
        stitched_dhw = np.full(n_years, np.nan, dtype=np.float64)
        for yi, y in enumerate(unique_years):
            y_int = int(y)
            if y_int < CRW_OFFICIAL_START_YEAR:
                v = d["peak_dhm_raw"][yi]
                stitched_dhw[yi] = v * cal_slope if math.isfinite(v) else np.nan
            else:
                obs = d["crw_ann_dhw_map"].get(y_int)
                stitched_dhw[yi] = float(obs) if (obs is not None and math.isfinite(obs)) else np.nan

        metrics = compute_composite_risk(unique_years, d["ann_anom"], stitched_dhw)
        sxyz = latlon_to_xyz(d["lat"], d["lon"])
        gcbd_nearby = reef_site_tree.query_ball_point(sxyz, r=radius_250_chord)

        rec = {
            "id": 0,  # Assigned deterministically after sorting by risk_score
            "risk_rank": 0,
            "name": d["name"],
            "crw_slug": d["slug"],
            "crw_region": d["crw_region"],
            "aliases": d["aliases"],
            "lat": round(d["lat"], 3),
            "lon": round(d["lon"], 3),
            "basin": d["basin"],
            "reef_zone_area_km2": round(float(d["reef_zone_area_km2"]), 1),
            "gcbd_site_count": len(gcbd_nearby),
            "base_sst_1850_1900": _round_or_none(d["base_sst_1850_1900"], 2),
            "recent_sst_10y": _round_or_none(float(np.nanmean(d["ann_sst"][-RECENT_YEARS:])), 2),
            "mmm_preind": _round_or_none(d["mmm_preind"], 2),
            "mmm_crw_ersst_ref": _round_or_none(d["mmm_crw_ersst_ref"], 2),
            "mmm_noaa_official": _round_or_none(d["mmm_noaa_official"], 2),
            "warmest_month": d["warmest_month"],
            "dhw_source_split_year": CRW_OFFICIAL_START_YEAR,
            "proxy_end_year": CRW_OFFICIAL_START_YEAR - 1,
            "official_crw_start_year": CRW_OFFICIAL_START_YEAR,
            "risk_score": metrics["risk_score"],
            "risk_tier": metrics["risk_tier"],
            "sub_warming": metrics["sub_warming"],
            "sub_velocity": metrics["sub_velocity"],
            "sub_severity": metrics["sub_severity"],
            "sub_frequency": metrics["sub_frequency"],
            "delta_t_recent": metrics["delta_t_recent"],
            "trend_decade_modern": metrics["trend_decade_modern"],
            "trend_se_decade": metrics["trend_se_decade"],
            "trend_century": metrics["trend_century"],
            "max_dhw_recent": metrics["max_dhw_recent"],
            "mean_dhw_recent": metrics["mean_dhw_recent"],
            "alert1_freq_15y": metrics["alert1_freq_15y"],
            "alert2_freq_15y": metrics["alert2_freq_15y"],
            "bleach_years_total": metrics["bleach_years_total"],
            "severe_years_total": metrics["severe_years_total"],
            "ann_anom": [_round_or_none(v, 2) for v in d["ann_anom"]],
            "ann_sst": [_round_or_none(v, 2) for v in d["ann_sst"]],
            "peak_dhw": [_round_or_none(v, 2) for v in stitched_dhw],
        }
        d["stitched_dhw"] = stitched_dhw
        draft_by_slug[d["slug"]] = d
        stations_out.append(rec)

    stations_out.sort(key=lambda r: (r["risk_score"] is not None, r["risk_score"] or -1.0), reverse=True)
    for idx, s in enumerate(stations_out):
        s["id"] = idx
        s["risk_rank"] = idx + 1
        station_rows_csv.append(
            {k: v for k, v in s.items() if not isinstance(v, list)}
        )

    # 9. Independent Cross-Validation & Risk Sensitivity Analysis Report
    print("9. Generating independent validation_summary.json (18 benchmark + all 214 stations + sensitivity)...")
    bench_off_pred, bench_off_obs = [], []
    bench_even_pred, bench_even_obs = [], []
    bench_pre03_pred, bench_pre03_obs = [], []
    bench_station_reports: list[dict] = []

    for slug in VALIDATION_BENCHMARK_SLUGS:
        d = draft_by_slug[slug]
        off_p, off_o = [], []
        ev_p, ev_o = [], []
        pr_p, pr_o = [], []
        for yr in range(2003, 2026):
            obs = d["crw_ann_dhw_map"].get(yr)
            yi = year_to_idx[yr]
            if obs is None:
                continue
            off_p.append(float(d["stitched_dhw"][yi]))
            off_o.append(obs)
            if yr % 2 == 0 and math.isfinite(d["peak_dhm_raw"][yi]):
                ev_p.append(float(d["peak_dhm_raw"][yi]) * cal_slope)
                ev_o.append(obs)
        for yr in range(1985, 2003):
            obs = d["crw_ann_dhw_map"].get(yr)
            yi = year_to_idx[yr]
            if obs is None or not math.isfinite(d["peak_dhm_raw"][yi]):
                continue
            pr_p.append(float(d["peak_dhm_raw"][yi]) * cal_slope)
            pr_o.append(obs)

        bench_off_pred.extend(off_p)
        bench_off_obs.extend(off_o)
        bench_even_pred.extend(ev_p)
        bench_even_obs.extend(ev_o)
        bench_pre03_pred.extend(pr_p)
        bench_pre03_obs.extend(pr_o)

        st_holdout = evaluate_dhw_validation(pr_p + ev_p, pr_o + ev_o)
        bench_station_reports.append(
            {
                "crw_slug": slug,
                "name": d["name"],
                "basin": d["basin"],
                "mmm_noaa_official": _round_or_none(d["mmm_noaa_official"], 2),
                "mmm_crw_ersst_ref": _round_or_none(d["mmm_crw_ersst_ref"], 2),
                "official_2003_2025_mae": _round_or_none(evaluate_dhw_validation(off_p, off_o)["mae"], 4),
                "holdout_1985_2002_plus_even": {
                    "n": st_holdout["n"],
                    "mae": _round_or_none(st_holdout["mae"], 3),
                    "rmse": _round_or_none(st_holdout["rmse"], 3),
                    "bias": _round_or_none(st_holdout["bias"], 3),
                    "pearson_r": _round_or_none(st_holdout["pearson_r"], 3),
                    "alert_agreement_pct": _round_or_none(st_holdout["alert_agreement_pct"], 1),
                    "fp": st_holdout["fp"],
                    "fn": st_holdout["fn"],
                },
            }
        )

    bench_official_metrics = evaluate_dhw_validation(bench_off_pred, bench_off_obs)
    bench_even_metrics = evaluate_dhw_validation(bench_even_pred, bench_even_obs)
    bench_pre03_metrics = evaluate_dhw_validation(bench_pre03_pred, bench_pre03_obs)
    bench_combined_metrics = evaluate_dhw_validation(
        bench_pre03_pred + bench_even_pred, bench_pre03_obs + bench_even_obs
    )

    all_off_pred, all_off_obs = [], []
    for d in station_drafts:
        for yr in range(2003, 2026):
            obs = d["crw_ann_dhw_map"].get(yr)
            if obs is not None:
                all_off_pred.append(float(d["stitched_dhw"][year_to_idx[yr]]))
                all_off_obs.append(obs)
    all_official_metrics = evaluate_dhw_validation(all_off_pred, all_off_obs)

    sensitivity = run_risk_sensitivity_analysis(stations_out)

    validation_summary = {
        "generated_for_ersst": f"NOAA ERSSTv6 ({int(unique_years[0])}-{last_date_str})",
        "dhw_source_split_year": CRW_OFFICIAL_START_YEAR,
        "proxy_years": f"{int(unique_years[0])}-{CRW_OFFICIAL_START_YEAR - 1}",
        "official_crw_years": f"{CRW_OFFICIAL_START_YEAR}-{CRW_ANNUAL_END_YEAR}",
        "official_2003_2025_vs_crw_vs": {
            "note": (
                "Identity verification check: GRM 2003-2026 station DHW is ingested directly from "
                "official NOAA CRW v3.1 Virtual Station daily 90th-percentile .txt series (MAE=0.00, r=1.000)."
            ),
            "all_214_stations": all_official_metrics,
            "benchmark_18_stations": bench_official_metrics,
        },
        "dhm_proxy_calibration": {
            "methodology": (
                "ERSSTv6 monthly DHM proxy (HS_m = max(0, SST_m - MMM_CRW_ref), 3-month trailing sum, "
                "MMM computed over NOAA CRW reference years 1985-1990 + 1993 excluding Pinatubo 1991-1992). "
                "Zero-origin linear slope fitted strictly on ODD years in 2003-2025 across all 214 stations; "
                "independently validated on held-out EVEN years in 2003-2025 AND pre-2003 1985-2002 holdout."
            ),
            "calibration_slope": round(cal_slope, 4),
            "fit_intercept": False,
            "train_odd_2003_2025_all_214": cal_res["train_metrics"],
            "holdout_even_2003_2025_all_214": cal_res["holdout_metrics"],
            "holdout_1985_2002_all_214": val_pre03_metrics,
            "holdout_combined_all_214": val_combined_metrics,
            "holdout_even_2003_2025_benchmark_18": bench_even_metrics,
            "holdout_1985_2002_benchmark_18": bench_pre03_metrics,
            "holdout_combined_benchmark_18": bench_combined_metrics,
            "benchmark_stations": bench_station_reports,
            "comparison_vs_original_audit_baseline": {
                "original_audit_baseline": {
                    "note": "Pre-remediation ERSSTv5 1854-1900 MMM + 1.0 C monthly threshold proxy",
                    "mae": 3.46,
                    "bias": -1.61,
                    "pearson_r": 0.648,
                    "fp": 42,
                    "fn": 86,
                },
                "remediated_official_2003_2025_benchmark_18": {
                    "mae": _round_or_none(bench_official_metrics["mae"], 4),
                    "bias": _round_or_none(bench_official_metrics["bias"], 4),
                    "pearson_r": _round_or_none(bench_official_metrics["pearson_r"], 4),
                    "fp": bench_official_metrics["fp"],
                    "fn": bench_official_metrics["fn"],
                },
                "remediated_proxy_strict_holdout_benchmark_18": {
                    "mae": _round_or_none(bench_combined_metrics["mae"], 3),
                    "rmse": _round_or_none(bench_combined_metrics["rmse"], 3),
                    "bias": _round_or_none(bench_combined_metrics["bias"], 3),
                    "pearson_r": _round_or_none(bench_combined_metrics["pearson_r"], 3),
                    "alert_agreement_pct": _round_or_none(bench_combined_metrics["alert_agreement_pct"], 1),
                    "fp": bench_combined_metrics["fp"],
                    "fn": bench_combined_metrics["fn"],
                    "sensitivity": _round_or_none(bench_combined_metrics["sensitivity"], 3),
                    "specificity": _round_or_none(bench_combined_metrics["specificity"], 3),
                },
            },
        },
        "risk_sensitivity_analysis": sensitivity,
    }
    with open(PROC_DIR / "validation_summary.json", "w", encoding="utf-8") as f:
        json.dump(validation_summary, f, indent=2)

    # 10. Extract GCBD CC0 field bleaching surveys (~450 sites, replacing CoralWatch)
    print("10. Extracting ~450 globally representative GCBD CC0 field bleaching surveys...")
    bleaching_surveys = extract_gcbd_bleaching_surveys(RAW_DIR / "gcbd" / "gcbd.db", target_count=450)
    with open(PROC_DIR / "bleaching_surveys.json", "w", encoding="utf-8") as f:
        json.dump(bleaching_surveys, f)
    print(
        f"   Saved {bleaching_surveys['survey_count']} GCBD field bleaching surveys "
        f"(from {bleaching_surveys['unique_005deg_cells']:,} unique 0.05 deg cells / "
        f"{bleaching_surveys['total_percent_bleached_records']:,} Percent_Bleached records)"
    )

    # 11. Compute Global & Basin Time Series:
    #     (A) Equal-site weighting across all verified GCBD reef sites (official 5km CRW DHW for 2003-2026!)
    #     (B) NOAA CRW 5 km reef-buffer zone polygon area-weighted across the 214 stations
    print("11. Computing equal-site (GCBD) & NOAA CRW reef-zone weighted global/basin summaries...")
    cell_site_counts = np.bincount(reef_cell_local_idx, minlength=n_reef_cells).astype(np.float64)
    w_site_norm = cell_site_counts / float(n_reefs)

    reef_mean_sst = (cell_ann_sst * w_site_norm[:, None]).sum(axis=0)
    reef_mean_anom = (cell_ann_anom * w_site_norm[:, None]).sum(axis=0)

    # Per-year bleaching percentages across GCBD reef sites (excluding missing 5 km pixels from denominator!)
    reef_mean_dhw = np.zeros(n_years, dtype=np.float32)
    pct_watch = np.zeros(n_years, dtype=np.float32)
    pct_alert1 = np.zeros(n_years, dtype=np.float32)
    pct_alert2 = np.zeros(n_years, dtype=np.float32)
    pct_any_bleach = np.zeros(n_years, dtype=np.float32)

    for yi, y in enumerate(unique_years):
        if int(y) < CRW_OFFICIAL_START_YEAR:
            d_sites = cell_peak_dhw[reef_cell_local_idx, yi]
        else:
            d_sites = reef_crw_dhw[:, int(y) - CRW_OFFICIAL_START_YEAR]
        fin = np.isfinite(d_sites)
        if np.any(fin):
            dv = d_sites[fin]
            reef_mean_dhw[yi] = float(np.mean(dv))
            pct_watch[yi] = float(np.mean((dv >= WATCH_DHW_THRESHOLD) & (dv < ALERT1_DHW_THRESHOLD)) * 100.0)
            pct_alert1[yi] = float(np.mean((dv >= ALERT1_DHW_THRESHOLD) & (dv < ALERT2_DHW_THRESHOLD)) * 100.0)
            pct_alert2[yi] = float(np.mean(dv >= ALERT2_DHW_THRESHOLD) * 100.0)
            pct_any_bleach[yi] = float(np.mean(dv >= ALERT1_DHW_THRESHOLD) * 100.0)

    # NOAA CRW 5 km reef-buffer zone polygon weighted series across all 214 official stations
    st_zone_areas = np.array([float(d["reef_zone_area_km2"]) for d in station_drafts], dtype=np.float64)
    total_reef_zone_area_km2 = float(np.sum(st_zone_areas))
    st_w = st_zone_areas / max(total_reef_zone_area_km2, 1.0)
    st_anom_mat = np.vstack([d["ann_anom"] for d in station_drafts])
    st_dhw_mat = np.vstack([d["stitched_dhw"] for d in station_drafts])

    crw_zone_anom = np.zeros(n_years, dtype=np.float64)
    crw_zone_dhw = np.zeros(n_years, dtype=np.float64)
    crw_zone_pct_bleach = np.zeros(n_years, dtype=np.float64)
    for yi in range(n_years):
        fa = np.isfinite(st_anom_mat[:, yi])
        if np.any(fa):
            crw_zone_anom[yi] = float(np.sum(st_anom_mat[fa, yi] * st_w[fa]) / np.sum(st_w[fa]))
        fd = np.isfinite(st_dhw_mat[:, yi])
        if np.any(fd):
            crw_zone_dhw[yi] = float(np.sum(st_dhw_mat[fd, yi] * st_w[fd]) / np.sum(st_w[fd]))
            crw_zone_pct_bleach[yi] = float(
                np.sum(st_w[fd & (st_dhw_mat[:, yi] >= ALERT1_DHW_THRESHOLD)]) / np.sum(st_w[fd]) * 100.0
            )

    # Basin summaries (equal-site GCBD + NOAA CRW reef-zone area)
    st_zone_by_basin: dict[str, float] = {b: 0.0 for b in BASINS}
    for s in stations_out:
        st_zone_by_basin[s["basin"]] = st_zone_by_basin.get(s["basin"], 0.0) + float(s["reef_zone_area_km2"])

    preind_len = int(np.sum((unique_years >= PREINDUSTRIAL_START) & (unique_years <= PREINDUSTRIAL_END)))
    basin_summary: list[dict] = []
    for b_idx, b_name in enumerate(BASINS):
        b_mask = reef_basin_ids == b_idx
        if not np.any(b_mask):
            continue
        b_sites = int(np.sum(b_mask))
        b_cells = reef_cell_local_idx[b_mask]
        b_cell_w = np.bincount(b_cells, minlength=n_reef_cells).astype(np.float64) / float(b_sites)
        b_anom_ts = (cell_ann_anom * b_cell_w[:, None]).sum(axis=0)
        b_sst_ts = (cell_ann_sst * b_cell_w[:, None]).sum(axis=0)

        b_risks = reef_risk_scores[b_mask]
        b_risks_fin = b_risks[np.isfinite(b_risks)]
        b_risk_mean = float(np.mean(b_risks_fin)) if len(b_risks_fin) else 0.0
        b_high_risk_pct = float(np.mean(b_risks_fin >= 65.0) * 100.0) if len(b_risks_fin) else 0.0
        b_crit_risk_pct = float(np.mean(b_risks_fin >= 80.0) * 100.0) if len(b_risks_fin) else 0.0

        b_tr = linear_slope_per_decade(unique_years[trend_mask], b_anom_ts[trend_mask])
        b_delta_t = float(np.mean(b_anom_ts[-RECENT_YEARS:]))
        b_dhw_23_26 = reef_crw_dhw[b_mask, -4:]
        b_any_fin = np.any(np.isfinite(b_dhw_23_26), axis=1)
        b_peak_23_26 = float(np.mean(np.nanmax(b_dhw_23_26[b_any_fin], axis=1))) if np.any(b_any_fin) else 0.0
        b_zone_area = st_zone_by_basin.get(b_name, 0.0)

        basin_summary.append(
            {
                "basin": b_name,
                "reef_sites": b_sites,
                "site_share_pct": round(100.0 * b_sites / float(n_reefs), 1),
                "reef_zone_area_km2": round(b_zone_area, 1),
                "zone_area_share_pct": round(100.0 * b_zone_area / max(total_reef_zone_area_km2, 1.0), 1),
                "base_sst": round(float(np.mean(b_sst_ts[:preind_len])), 2),
                "recent_sst": round(float(np.mean(b_sst_ts[-RECENT_YEARS:])), 2),
                "delta_t_recent": round(b_delta_t, 3),
                "trend_decade_modern": round(b_tr[0], 3) if b_tr is not None else None,
                "trend_se_decade": round(b_tr[1], 3) if b_tr is not None else None,
                "mean_risk_score": round(b_risk_mean, 1),
                "severe_or_critical_pct": round(b_high_risk_pct, 1),
                "critical_pct": round(b_crit_risk_pct, 1),
                "mean_peak_dhw_2023_2026": round(b_peak_23_26, 2),
                "anom_ts": [round(float(v), 2) for v in b_anom_ts],
            }
        )

    # Risk tier breakdown across verified GCBD reef sites
    tier_defs = [
        ("Critical", 80.0, 101.0),
        ("Severe", 65.0, 80.0),
        ("High", 45.0, 65.0),
        ("Moderate", 25.0, 45.0),
        ("Low", 0.0, 25.0),
    ]
    valid_risk_mask = np.isfinite(reef_risk_scores)
    n_valid_risk_sites = int(np.sum(valid_risk_mask))
    tier_breakdown: list[dict] = []
    for tname, lo, hi in tier_defs:
        m = valid_risk_mask & (reef_risk_scores >= lo) & (reef_risk_scores < hi)
        c = int(np.sum(m))
        tier_breakdown.append(
            {
                "tier": tname,
                "reef_sites": c,
                "site_pct": round(100.0 * c / max(n_valid_risk_sites, 1), 1),
            }
        )
    n_nodata_risk_sites = n_reefs - n_valid_risk_sites
    if n_nodata_risk_sites > 0:
        tier_breakdown.append(
            {
                "tier": "No Data",
                "reef_sites": n_nodata_risk_sites,
                "site_pct": round(100.0 * n_nodata_risk_sites / float(n_reefs), 1),
            }
        )

    reef_tr_modern = linear_slope_per_decade(unique_years[trend_mask], reef_mean_anom[trend_mask])

    # 12. Save JSON, CSV & static chart outputs
    print("12. Saving meta.json, global_timeseries.json, stations.json, CSVs & summary figure...")
    meta = {
        "ersst_version": f"NOAA ERSSTv6 ({int(unique_years[0])}-{int(unique_years[-1])})",
        "reef_dataset": "Global Coral Bleaching Database (GCBD, CC0 1.0)",
        "weighting_method": "equal-site (GCBD CC0 1.0) & NOAA CRW 5 km reef-buffer zone area",
        "years": [int(y) for y in unique_years],
        "start_year": int(unique_years[0]),
        "end_year": int(unique_years[-1]),
        "last_month": last_date_str,
        "baseline_period": f"{PREINDUSTRIAL_START}-{PREINDUSTRIAL_END}",
        "crw_climatology_years": "1985-1990 + 1993 (excl. 1991-1992 Pinatubo)",
        "dhw_official_start_year": CRW_OFFICIAL_START_YEAR,
        "dhw_proxy_years": f"{int(unique_years[0])}-{CRW_OFFICIAL_START_YEAR - 1}",
        "dhw_calibration_slope": round(cal_slope, 4),
        "crw_dhw_start_year": CRW_OFFICIAL_START_YEAR,
        "crw_dhw_end_year": CRW_ANNUAL_END_YEAR,
        "crw_dhw_n_years": len(CRW_ANNUAL_YEARS),
        "crw_dhw_scale": 0.1,
        "dhw_missing_sentinel": DHW_MISSING_U8,
        "anom_missing_sentinel": SSTA_MISSING_I8,
        "grid_n_lat": n_lat,
        "grid_n_lon": n_lon,
        "lats": [float(v) for v in lats],
        "lons": [float(v) for v in lons],
        "anom_scale": 0.05,
        "abs_scale": 0.16,
        "abs_offset": 15.0,
        "dhw_scale": 0.1,
        "reef_record_bytes": REEF_RECORD_BYTES,
        "reefs_points_format": REEF_RECORD_FMT,
        "n_reefs": n_reefs,
        "n_reefs_with_5km_crw": n_exact_5km + n_coastal_5km,
        "n_reefs_missing_5km_crw": n_missing_5km,
        "total_reef_zone_area_km2": round(total_reef_zone_area_km2, 1),
        "reef_zone_area_note": (
            "Geodesic area of official NOAA CRW 5 km Regional Virtual Station reef-buffer polygons "
            "(not benthic coral cover area)."
        ),
        "n_reef_cells": n_reef_cells,
        "n_stations": len(stations_out),
        "basins": BASINS,
        "tier_breakdown": tier_breakdown,
        "basin_summary": basin_summary,
        "headline_stats": {
            "global_ocean_warming_10y": round(float(np.mean(global_ocean_anom[-RECENT_YEARS:])), 2),
            "coral_reef_warming_10y": round(float(np.mean(reef_mean_anom[-RECENT_YEARS:])), 2),
            "coral_reef_warming_latest": round(float(reef_mean_anom[-1]), 2),
            "coral_reef_peak_year": int(unique_years[int(np.argmax(reef_mean_anom))]),
            "coral_reef_peak_anom": round(float(np.max(reef_mean_anom)), 2),
            "coral_reef_base_sst": round(float(np.mean(reef_mean_sst[:preind_len])), 2),
            "coral_reef_recent_sst": round(float(np.mean(reef_mean_sst[-RECENT_YEARS:])), 2),
            "coral_reef_trend_modern_decade": round(reef_tr_modern[0], 3) if reef_tr_modern else None,
            "coral_reef_trend_se_decade": round(reef_tr_modern[1], 3) if reef_tr_modern else None,
            "coral_sites_severe_critical_pct": round(
                float(np.mean(reef_risk_scores[valid_risk_mask] >= 65.0) * 100.0), 1
            ),
            "coral_sites_high_plus_pct": round(
                float(np.mean(reef_risk_scores[valid_risk_mask] >= 45.0) * 100.0), 1
            ),
            "peak_bleach_sites_year": int(unique_years[int(np.argmax(pct_any_bleach))]),
            "peak_bleach_sites_pct": round(float(np.max(pct_any_bleach)), 1),
            "crw_zone_warming_10y": round(float(np.mean(crw_zone_anom[-RECENT_YEARS:])), 2),
            "crw_zone_peak_bleach_year": int(unique_years[int(np.argmax(crw_zone_pct_bleach))]),
            "crw_zone_peak_bleach_pct": round(float(np.max(crw_zone_pct_bleach)), 1),
        },
    }
    with open(PROC_DIR / "meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f)

    global_ts = {
        "years": [int(y) for y in unique_years],
        "dhw_official_start_year": CRW_OFFICIAL_START_YEAR,
        "global_ocean_anom": [round(float(v), 3) for v in global_ocean_anom],
        "global_ocean_sst": [round(float(v), 3) for v in global_ocean_sst],
        "tropical_ocean_anom": [round(float(v), 3) for v in tropical_ocean_anom],
        "reef_mean_anom": [round(float(v), 3) for v in reef_mean_anom],
        "reef_mean_sst": [round(float(v), 3) for v in reef_mean_sst],
        "reef_mean_dhw": [round(float(v), 2) for v in reef_mean_dhw],
        "pct_watch": [round(float(v), 1) for v in pct_watch],
        "pct_alert1": [round(float(v), 1) for v in pct_alert1],
        "pct_alert2": [round(float(v), 1) for v in pct_alert2],
        "pct_any_bleach": [round(float(v), 1) for v in pct_any_bleach],
        "crw_zone_weighted_anom": [round(float(v), 3) for v in crw_zone_anom],
        "crw_zone_weighted_dhw": [round(float(v), 2) for v in crw_zone_dhw],
        "crw_zone_weighted_pct_bleach": [round(float(v), 1) for v in crw_zone_pct_bleach],
    }
    with open(PROC_DIR / "global_timeseries.json", "w", encoding="utf-8") as f:
        json.dump(global_ts, f)

    with open(PROC_DIR / "stations.json", "w", encoding="utf-8") as f:
        json.dump(stations_out, f)

    ts_csv_cols = {k: v for k, v in global_ts.items() if isinstance(v, list)}
    pd.DataFrame(ts_csv_cols).to_csv(OUT_DIR / "global_coral_sst_timeseries.csv", index=False)
    pd.DataFrame(station_rows_csv).sort_values("risk_score", ascending=False).to_csv(
        OUT_DIR / "reef_stations_risk_summary.csv", index=False
    )
    pd.DataFrame([{k: v for k, v in b.items() if k != "anom_ts"} for b in basin_summary]).to_csv(
        OUT_DIR / "basin_risk_summary.csv", index=False
    )

    make_summary_figures(unique_years, global_ts, basin_summary)

    # Diagnostic summary
    hs = meta["headline_stats"]
    print("\n================ MODEL SUMMARY (1850-2026) ================")
    print(f"Data coverage           : {unique_years[0]} to {last_date_str} ({n_years} years, NOAA ERSSTv6)")
    print(f"Verified GCBD sites     : {n_reefs:,} CC0 1.0 sites ({n_exact_5km:,} exact 5km, {n_coastal_5km:,} coastal, {n_missing_5km:,} missing)")
    print(f"NOAA CRW stations       : {len(stations_out)} official stations ({total_reef_zone_area_km2:,.0f} km2 reef-buffer zones)")
    print(f"Global ocean ΔT (10y)   : +{hs['global_ocean_warming_10y']:.2f} °C vs 1850-1900")
    print(f"GCBD reef ΔT (10y)      : +{hs['coral_reef_warming_10y']:.2f} °C ({hs['coral_reef_base_sst']:.2f}°C -> {hs['coral_reef_recent_sst']:.2f}°C)")
    print(f"Modern warming rate     : +{hs['coral_reef_trend_modern_decade']:.3f} ± {hs['coral_reef_trend_se_decade']:.3f} °C/decade (since 1981)")
    print(f"Peak global bleaching   : {hs['peak_bleach_sites_pct']:.1f}% of GCBD sites at Alert 1+ in {hs['peak_bleach_sites_year']}")
    print(f"CRW zone peak bleaching : {hs['crw_zone_peak_bleach_pct']:.1f}% of CRW reef-zone area at Alert 1+ in {hs['crw_zone_peak_bleach_year']}")
    print(f"GCBD sites Severe/Crit  : {hs['coral_sites_severe_critical_pct']:.1f}% (High+: {hs['coral_sites_high_plus_pct']:.1f}%)")
    print(f"Risk sensitivity min ρ  : {sensitivity['min_spearman_rho']:.4f} (mean shift max {sensitivity['max_mean_rank_shift']:.2f} ranks)")
    print("\nTop 10 Highest-Risk Official NOAA CRW Stations:")
    for s in stations_out[:10]:
        print(
            f"  #{s['risk_rank']:2d} {s['name']:36s} ({s['basin']:25s}) "
            f"Risk={s['risk_score']:4.1f} [{s['risk_tier']:8s}] "
            f"ΔT=+{s['delta_t_recent']:.2f}°C  MaxDHW={s['max_dhw_recent']:.1f}  Alert1={s['alert1_freq_15y']:.0f}%"
        )
    return 0


def make_summary_figures(
    years: np.ndarray,
    global_ts: dict,
    basin_summary: list[dict],
) -> None:
    plt.style.use("default")
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
    fig, axes = plt.subplots(3, 1, figsize=(13, 13), gridspec_kw={"height_ratios": [1.1, 1.0, 1.0]})
    fig.patch.set_facecolor("#f5f7fa")
    for ax in axes:
        ax.set_facecolor("#ffffff")
        ax.grid(color="#d6e2ef", alpha=0.8, linestyle="--", linewidth=0.7)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)
        for spine in ["left", "bottom"]:
            ax.spines[spine].set_color("#b8c9dc")
        ax.tick_params(colors="#334e6b")

    # Panel 1: Global Ocean vs Coral Reef SST Anomaly
    ax = axes[0]
    ax.axhline(0, color="#8fa5bd", linewidth=1.0)
    ax.plot(years, global_ts["global_ocean_anom"], color="#0074b2", lw=1.6, alpha=0.9, label="Global Ocean Mean SST Anomaly (ERSSTv6)")
    ax.plot(years, global_ts["reef_mean_anom"], color="#e05a2b", lw=1.9, label="GCBD Coral Reef Equal-Site SST Anomaly")
    s_reef = pd.Series(global_ts["reef_mean_anom"]).rolling(10, center=True, min_periods=3).mean()
    ax.plot(years, s_reef, color="#003882", lw=2.1, ls="--", label="Coral Reef 10-yr Moving Mean")
    ax.set_ylabel("SST Anomaly (°C vs 1850–1900)", fontsize=10, color="#011b37")
    ax.set_title(
        "Global Ocean vs. Warm-Water Coral Reef Sea Surface Temperature Anomalies (1850–2026)",
        fontsize=12, fontweight="bold", color="#003882", pad=10,
    )
    ax.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#d4e0ee", labelcolor="#011b37")

    # Panel 2: % of GCBD Coral Reef Sites Experiencing Bleaching Stress
    ax = axes[1]
    a1 = np.array(global_ts["pct_alert1"])
    a2 = np.array(global_ts["pct_alert2"])
    w = np.array(global_ts["pct_watch"])
    ax.axvline(CRW_OFFICIAL_START_YEAR - 0.5, color="#003882", lw=1.1, ls=":", alpha=0.8)
    ax.bar(years, a2, color="#be123c", width=1.0, label="Alert Level 2+ (DHW ≥ 8: Severe Bleaching / Mortality)")
    ax.bar(years, a1, bottom=a2, color="#e05a2b", width=1.0, label="Alert Level 1 (4 ≤ DHW < 8: Likely Bleaching)")
    ax.bar(years, w, bottom=a1 + a2, color="#eab308", alpha=0.65, width=1.0, label="Thermal Stress Watch (1 ≤ DHW < 4)")
    for yr_mark, lbl in [(1998, "1998"), (2016, "2016"), (2024, "2024")]:
        if yr_mark in years:
            idx = int(np.where(years == yr_mark)[0][0])
            tot = a1[idx] + a2[idx]
            ax.annotate(
                lbl, xy=(yr_mark, tot), xytext=(yr_mark - 8, min(95, tot + 12)),
                color="#011b37", fontsize=9, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#003882", lw=0.9),
            )
    ax.set_ylabel("% of GCBD Reef Sites", fontsize=10, color="#011b37")
    ax.set_ylim(0, 102)
    ax.set_title(
        "Coral Reef Bleaching Stress Exposure (1850–2002 Calibrated ERSSTv6 Proxy | 2003–2026 Official NOAA CRW 5 km)",
        fontsize=11.5, fontweight="bold", color="#003882", pad=10,
    )
    ax.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#d4e0ee", labelcolor="#011b37")

    # Panel 3: Basin Risk Comparison
    ax = axes[2]
    bs = sorted(basin_summary, key=lambda d: d["mean_risk_score"], reverse=True)
    names = [b["basin"] for b in bs]
    scores = [b["mean_risk_score"] for b in bs]
    colors = [
        "#be123c" if s >= 80 else "#e05a2b" if s >= 65 else "#d97706" if s >= 45 else "#0074b2"
        for s in scores
    ]
    bars = ax.barh(names[::-1], scores[::-1], color=colors[::-1], height=0.62)
    for bar, b in zip(bars, bs[::-1]):
        ax.text(
            bar.get_width() + 1.2,
            bar.get_y() + bar.get_height() / 2,
            f"{b['mean_risk_score']:.1f}  (ΔT +{b['delta_t_recent']:.2f}°C | {b['reef_sites']:,} GCBD sites)",
            va="center", fontsize=9, color="#011b37",
        )
    ax.set_xlim(0, 125)
    ax.set_xlabel("Equal-Site Mean Composite Coral Thermal Risk Score (0–100)", fontsize=10, color="#011b37")
    ax.set_title(
        "Composite Coral Bleaching Risk by Ocean Basin (2017–2026 vs 1850–1900 Baseline)",
        fontsize=12, fontweight="bold", color="#003882", pad=10,
    )

    plt.tight_layout(pad=2.0)
    fig.savefig(OUT_DIR / "global_coral_warming_and_risk.png", dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
