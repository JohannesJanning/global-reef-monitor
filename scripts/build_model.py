"""Ocean Temperature Anomaly & Global Coral Reef Thermal Risk Modeling Pipeline.

Data sources:
  1. NOAA ERSSTv5 (1854-01 to present, 2x2 deg monthly global SST)
  2. UNEP-WCMC Global Distribution of Coral Reefs v4.1 (2021) - 18,429 reef locations
  3. NOAA Coral Reef Watch 5-km Regional Virtual Stations (214 named reef systems)

Outputs:
  - data/processed/meta.json
  - data/processed/sst_anom_grid.bin         (Int8, 0.05 C/step, -128=land)
  - data/processed/sst_abs_grid.bin          (Int8, 0.16 C/step offset 15C, -128=land)
  - data/processed/sst_hotspot_grid.bin      (Int8, 0.04 C/step, annual max monthly HS)
  - data/processed/reefs_points.bin          (Float32 lat,lon,area + Uint16 cell_idx + Uint8 risk,basin)
  - data/processed/reef_cell_dhw.bin         (Uint8 DHW_eq*10 per unique reef cell x year)
  - data/processed/reef_cell_anom.bin        (Int8 annual anom/0.04 per unique reef cell x year)
  - data/processed/stations.json             (214 named NOAA CRW stations + full 1854-2026 series)
  - data/processed/global_timeseries.json    (Global ocean vs coral reef area-weighted time series)
  - outputs/*.csv & outputs/*.png            (Analytical summaries & static charts)
"""

from __future__ import annotations

import json
import math
import struct
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import xarray as xr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
OUT_DIR = PROJECT_ROOT / "outputs"
PROC_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

BASE_START = 1854
BASE_END = 1900
RECENT_YEARS = 10   # 2017-2026
FREQ_YEARS = 15     # 2012-2026
TREND_START = 1981  # Modern satellite-era warming velocity
DHM_TO_DHW = 4.345  # 30.4375 / 7 weeks per month


def classify_basin(lat: float, lon: float) -> str:
    """Assign a coral reef coordinate to a major global coral province/basin."""
    if -100 <= lon <= 20:
        return "Atlantic & Caribbean"
    if 30 <= lon <= 62 and lat >= 10:
        return "Red Sea & Middle East"
    if 20 < lon < 98:
        return "Indian Ocean"
    if 98 <= lon <= 141 and lat >= -11:
        return "Coral Triangle & SE Asia"
    if 110 <= lon <= 160 and lat < -11:
        return "Australia & GBR"
    if lon > 141 or lon < -120:
        return "Western & Central Pacific"
    return "Eastern Pacific"


BASINS = [
    "Coral Triangle & SE Asia",
    "Western & Central Pacific",
    "Australia & GBR",
    "Indian Ocean",
    "Atlantic & Caribbean",
    "Red Sea & Middle East",
    "Eastern Pacific",
]
BASIN_TO_ID = {b: i for i, b in enumerate(BASINS)}


def latlon_to_xyz(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    return np.column_stack([
        np.cos(lat) * np.cos(lon),
        np.cos(lat) * np.sin(lon),
        np.sin(lat),
    ])


def compute_dhm_dhw_series(
    monthly_sst: np.ndarray,
    years_of_months: np.ndarray,
    unique_years: np.ndarray,
    mmm: float,
    hs_threshold: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute annual peak monthly HotSpot and annual peak 3-month Degree Heating Weeks equivalent.

    Following Donner et al. (2005) & Logan et al. (2014) for monthly SST grids:
    HotSpot_m = max(0, SST_m - MMM) where SST_m - MMM >= hs_threshold
    DHM_3m = rolling 3-month sum of HotSpot_m (degC-months)
    DHW_eq = DHM_3m * 4.345 (degC-weeks)
    """
    hs = np.where((monthly_sst - mmm) >= hs_threshold, np.maximum(0.0, monthly_sst - mmm), 0.0)
    # 3-month trailing sum
    csum = np.cumsum(np.insert(hs, 0, 0.0))
    dhm3 = np.empty_like(hs)
    dhm3[0] = hs[0]
    dhm3[1] = hs[0] + hs[1]
    dhm3[2:] = csum[3:] - csum[:-3]
    dhw_monthly = dhm3 * DHM_TO_DHW

    n_years = len(unique_years)
    peak_hs = np.zeros(n_years, dtype=np.float32)
    peak_dhw = np.zeros(n_years, dtype=np.float32)
    y0 = int(unique_years[0])
    for yi in range(n_years):
        mask = years_of_months == (y0 + yi)
        if np.any(mask):
            peak_hs[yi] = float(np.nanmax(hs[mask]))
            peak_dhw[yi] = float(np.nanmax(dhw_monthly[mask]))
    return peak_hs, peak_dhw


def linear_slope_per_decade(years: np.ndarray, values: np.ndarray) -> float:
    mask = np.isfinite(values)
    if np.sum(mask) < 5:
        return 0.0
    x = years[mask].astype(np.float64)
    y = values[mask].astype(np.float64)
    x_mean = x.mean()
    y_mean = y.mean()
    denom = np.sum((x - x_mean) ** 2)
    if denom == 0:
        return 0.0
    slope_per_yr = np.sum((x - x_mean) * (y - y_mean)) / denom
    return float(slope_per_yr * 10.0)


def compute_risk_components(
    years: np.ndarray,
    ann_anom: np.ndarray,
    peak_dhw: np.ndarray,
) -> dict:
    """Compute composite 0-100 Coral Thermal Risk Index and 4 transparent sub-scores."""
    recent_mask = years >= (years[-1] - RECENT_YEARS + 1)
    freq_mask = years >= (years[-1] - FREQ_YEARS + 1)
    trend_mask = years >= TREND_START

    delta_t_recent = float(np.nanmean(ann_anom[recent_mask]))
    trend_decade = linear_slope_per_decade(years[trend_mask], ann_anom[trend_mask])
    trend_century = linear_slope_per_decade(years, ann_anom) * 10.0
    max_dhw_recent = float(np.nanmax(peak_dhw[recent_mask]))
    mean_dhw_recent = float(np.nanmean(peak_dhw[recent_mask]))
    # Alert Level 1 threshold: DHW_eq >= 4.0 degC-weeks
    alert1_freq = float(np.mean(peak_dhw[freq_mask] >= 4.0))
    alert2_freq = float(np.mean(peak_dhw[freq_mask] >= 8.0))
    total_bleach_yrs = int(np.sum(peak_dhw >= 4.0))
    severe_bleach_yrs = int(np.sum(peak_dhw >= 8.0))

    # Sub-scores (0-100), calibrated for NOAA CRW bleaching threshold (SST >= MMM + 1.0 C)
    s_warming = float(np.clip(delta_t_recent / 1.35, 0.0, 1.0) * 100.0)
    s_velocity = float(np.clip(trend_decade / 0.30, 0.0, 1.0) * 100.0)
    # Blend peak and mean recent DHW so both acute shock and persistent heat matter
    effective_dhw = 0.60 * max_dhw_recent + 0.40 * (mean_dhw_recent * 2.2)
    s_severity = float(np.clip(effective_dhw / 12.0, 0.0, 1.0) * 100.0)
    s_frequency = float(np.clip(alert1_freq / 0.55, 0.0, 1.0) * 100.0)

    risk_score = 0.28 * s_warming + 0.17 * s_velocity + 0.30 * s_severity + 0.25 * s_frequency
    risk_score = float(np.clip(risk_score, 0.0, 100.0))

    if risk_score >= 80:
        tier = "Critical"
    elif risk_score >= 65:
        tier = "Severe"
    elif risk_score >= 45:
        tier = "High"
    elif risk_score >= 25:
        tier = "Moderate"
    else:
        tier = "Low"

    return {
        "risk_score": round(risk_score, 1),
        "risk_tier": tier,
        "sub_warming": round(s_warming, 1),
        "sub_velocity": round(s_velocity, 1),
        "sub_severity": round(s_severity, 1),
        "sub_frequency": round(s_frequency, 1),
        "delta_t_recent": round(delta_t_recent, 3),
        "trend_decade_modern": round(trend_decade, 3),
        "trend_century": round(trend_century, 3),
        "max_dhw_recent": round(max_dhw_recent, 2),
        "mean_dhw_recent": round(mean_dhw_recent, 2),
        "alert1_freq_15y": round(alert1_freq * 100.0, 1),
        "alert2_freq_15y": round(alert2_freq * 100.0, 1),
        "bleach_years_total": total_bleach_yrs,
        "severe_years_total": severe_bleach_yrs,
    }


def main() -> None:
    print("1. Loading NOAA ERSSTv5 NetCDF...")
    ds = xr.open_dataset(RAW_DIR / "sst.mnmean.nc")
    sst_raw = ds["sst"].values.astype(np.float32)  # (T, 89, 180)
    lats = ds["lat"].values.astype(np.float32)     # 88 .. -88
    lons_raw = ds["lon"].values.astype(np.float32) # 0 .. 358
    times = pd.to_datetime(ds["time"].values)

    # Shift longitude to [-180, 178] so equirectangular map aligns with standard WebGL/GeoJSON
    lons_shifted = np.where(lons_raw >= 180.0, lons_raw - 360.0, lons_raw)
    lon_order = np.argsort(lons_shifted)
    lons = lons_shifted[lon_order]
    sst = sst_raw[:, :, lon_order]  # (T, 89, 180)
    ds.close()

    # Mask impossible values / land
    sst = np.where((sst < -5.0) | (sst > 45.0), np.nan, sst)

    months_arr = times.month.values
    years_of_months = times.year.values
    unique_years = np.unique(years_of_months)
    n_years = len(unique_years)
    n_lat, n_lon = len(lats), len(lons)
    last_date_str = times[-1].strftime("%Y-%m")
    print(f"   Loaded {len(times)} months ({times[0].strftime('%Y-%m')} to {last_date_str}), grid {n_lat}x{n_lon}")

    # 2. Compute 1854-1900 monthly climatology & MMM
    print("2. Computing 1854-1900 baseline climatology & anomalies...")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        base_mask = (years_of_months >= BASE_START) & (years_of_months <= BASE_END)
        clim_monthly = np.full((12, n_lat, n_lon), np.nan, dtype=np.float32)
        for m in range(1, 13):
            sel = base_mask & (months_arr == m)
            clim_monthly[m - 1] = np.nanmean(sst[sel], axis=0)

        # Also compute 1961-1990 baseline & 1985-1993 CRW MMM for reference
        base_6190_mask = (years_of_months >= 1961) & (years_of_months <= 1990)
        clim_6190 = np.nanmean(sst[base_6190_mask], axis=0)

        crw_mask = (years_of_months >= 1985) & (years_of_months <= 1993)
        clim_crw_monthly = np.full((12, n_lat, n_lon), np.nan, dtype=np.float32)
        for m in range(1, 13):
            sel = crw_mask & (months_arr == m)
            clim_crw_monthly[m - 1] = np.nanmean(sst[sel], axis=0)
        mmm_crw_grid = np.nanmax(clim_crw_monthly, axis=0)

        base_annual_mean = np.nanmean(clim_monthly, axis=0)  # (89, 180)
        mmm_preind_grid = np.nanmax(clim_monthly, axis=0)    # (89, 180)

        # Monthly anomalies relative to 1854-1900 monthly climatology
        monthly_anom = sst - clim_monthly[months_arr - 1]
        monthly_hotspot = sst - mmm_preind_grid[None, :, :]  # signed HotSpot vs pre-industrial MMM

        # Vectorized full-globe 3-month rolling DHW_eq (NOAA rule: accumulate when SST >= MMM + 1.0 C)
        hs_bleach = np.where(monthly_hotspot >= 1.0, monthly_hotspot, 0.0).astype(np.float32)
        hs_csum = np.cumsum(hs_bleach, axis=0)
        dhm3_globe = np.empty_like(hs_bleach)
        dhm3_globe[0] = hs_bleach[0]
        dhm3_globe[1] = hs_bleach[0] + hs_bleach[1]
        dhm3_globe[2:] = hs_csum[2:] - np.concatenate([np.zeros((1, n_lat, n_lon), dtype=np.float32), hs_csum[:-3]], axis=0)
        dhw_monthly_globe = dhm3_globe * DHM_TO_DHW

        # Annual grids (deseasonalized via monthly anomalies so partial 2026 has zero seasonal bias)
        ann_anom_grid = np.full((n_years, n_lat, n_lon), np.nan, dtype=np.float32)
        ann_abs_grid = np.full((n_years, n_lat, n_lon), np.nan, dtype=np.float32)
        ann_max_hs_grid = np.full((n_years, n_lat, n_lon), np.nan, dtype=np.float32)
        ann_max_dhw_grid = np.full((n_years, n_lat, n_lon), np.nan, dtype=np.float32)

        for yi, y in enumerate(unique_years):
            ym = years_of_months == y
            a_mean = np.nanmean(monthly_anom[ym], axis=0)
            ann_anom_grid[yi] = a_mean
            ann_abs_grid[yi] = base_annual_mean + a_mean
            ann_max_hs_grid[yi] = np.nanmax(monthly_hotspot[ym], axis=0)
            ann_max_dhw_grid[yi] = np.nanmax(dhw_monthly_globe[ym], axis=0)

    # Valid ocean mask: cells with valid climatology and full coverage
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
    tropical_ocean_sst = np.nansum(ann_abs_grid * trop_w[None, :, :], axis=(1, 2))

    # 3. Export compact binary globe grids
    print("3. Writing compact binary 3D globe SST grids...")
    # sst_anom_grid.bin: scale 0.05 C, -128 = land
    anom_q = np.where(
        valid_ocean[None, :, :],
        np.clip(np.rint(ann_anom_grid / 0.05), -127, 127),
        -128,
    ).astype(np.int8)
    anom_q.tofile(PROC_DIR / "sst_anom_grid.bin")

    # sst_abs_grid.bin: (sst - 15.0) / 0.16, -128 = land
    abs_q = np.where(
        valid_ocean[None, :, :],
        np.clip(np.rint((ann_abs_grid - 15.0) / 0.16), -127, 127),
        -128,
    ).astype(np.int8)
    abs_q.tofile(PROC_DIR / "sst_abs_grid.bin")

    # sst_hotspot_grid.bin: annual max monthly HotSpot vs pre-industrial MMM, scale 0.04 C
    hs_q = np.where(
        valid_ocean[None, :, :],
        np.clip(np.rint(ann_max_hs_grid / 0.04), -127, 127),
        -128,
    ).astype(np.int8)
    hs_q.tofile(PROC_DIR / "sst_hotspot_grid.bin")

    # sst_dhw_grid.bin: full-globe annual peak DHW_eq (0..25.4 C-weeks, scale 0.1, 255=land)
    dhw_globe_q = np.where(
        valid_ocean[None, :, :],
        np.clip(np.rint(ann_max_dhw_grid * 10.0), 0, 254),
        255,
    ).astype(np.uint8)
    dhw_globe_q.tofile(PROC_DIR / "sst_dhw_grid.bin")

    # 4. Build KDTree over valid ocean grid cells for coral reef spatial matching
    print("4. Loading UNEP-WCMC v4.1 global coral reefs & matching to ocean grid...")
    ocean_ij = np.argwhere(valid_ocean)  # (N_ocean, 2) -> (lat_idx, lon_idx)
    ocean_lats = lats[ocean_ij[:, 0]]
    ocean_lons = lons[ocean_ij[:, 1]]
    ocean_xyz = latlon_to_xyz(ocean_lats, ocean_lons)
    ocean_tree = cKDTree(ocean_xyz)

    with open(RAW_DIR / "unep_wcmc_reefs_polygons.json", encoding="utf-8") as f:
        reef_polys = json.load(f)
    with open(RAW_DIR / "unep_wcmc_reefs_points.json", encoding="utf-8") as f:
        reef_pts = json.load(f)

    all_reefs_raw = reef_polys + reef_pts
    rlats_raw = np.array([r["lat"] for r in all_reefs_raw], dtype=np.float32)
    rlons_raw = np.array([r["lon"] for r in all_reefs_raw], dtype=np.float32)
    rxyz_raw = latlon_to_xyz(rlats_raw, rlons_raw)
    dists_raw, nearest_raw = ocean_tree.query(rxyz_raw, k=1)

    # Filter out rare (>280 km inland) dateline/multipart Euclidean centroid artifacts
    keep_mask = (dists_raw * 6371.0) <= 280.0
    n_dropped = int((~keep_mask).sum())
    all_reefs = [r for r, k in zip(all_reefs_raw, keep_mask) if k]
    n_reefs = len(all_reefs)
    reef_lats = rlats_raw[keep_mask]
    reef_lons = rlons_raw[keep_mask]
    reef_areas_raw = np.array([r["area_km2"] for r in all_reefs], dtype=np.float32)
    # Use actual polygon area; assign 0.5 km2 nominal weight for point-only records when area is 0
    reef_weights = np.where(reef_areas_raw > 0, reef_areas_raw, 0.5).astype(np.float64)
    reef_basins = [classify_basin(float(la), float(lo)) for la, lo in zip(reef_lats, reef_lons)]
    reef_basin_ids = np.array([BASIN_TO_ID[b] for b in reef_basins], dtype=np.uint8)

    reef_xyz = rxyz_raw[keep_mask]
    dists = dists_raw[keep_mask]
    nearest_ocean_idx = nearest_raw[keep_mask]
    max_dist_km = float(np.max(dists) * 6371.0)
    median_dist_km = float(np.median(dists) * 6371.0)
    print(f"   Matched {n_reefs} reefs (filtered {n_dropped} inland multipart centroids; "
          f"polygon area {reef_areas_raw.sum():,.1f} km2); median grid match {median_dist_km:.1f} km, max {max_dist_km:.1f} km")

    # Map to unique reef-bearing ocean cells
    unique_ocean_ids, reef_cell_local_idx = np.unique(nearest_ocean_idx, return_inverse=True)
    n_reef_cells = len(unique_ocean_ids)
    print(f"   Reefs span {n_reef_cells} unique 2x2 deg ocean cells")

    # Compute full monthly DHM/DHW & risk model for each unique reef-bearing ocean cell
    # Uses NOAA CRW bleaching threshold: accumulate HotSpot only when SST >= MMM + 1.0 C
    cell_ann_anom = np.zeros((n_reef_cells, n_years), dtype=np.float32)
    cell_ann_sst = np.zeros((n_reef_cells, n_years), dtype=np.float32)
    cell_peak_hs = np.zeros((n_reef_cells, n_years), dtype=np.float32)
    cell_peak_dhw = np.zeros((n_reef_cells, n_years), dtype=np.float32)
    cell_risk_scores = np.zeros(n_reef_cells, dtype=np.float32)
    cell_mmm = np.zeros(n_reef_cells, dtype=np.float32)

    for ci, oidx in enumerate(unique_ocean_ids):
        li, lj = ocean_ij[oidx]
        m_sst = sst[:, li, lj]
        mmm_val = float(mmm_preind_grid[li, lj])
        cell_mmm[ci] = mmm_val
        cell_ann_anom[ci] = ann_anom_grid[:, li, lj]
        cell_ann_sst[ci] = ann_abs_grid[:, li, lj]
        phs, pdhw = compute_dhm_dhw_series(m_sst, years_of_months, unique_years, mmm_val, hs_threshold=1.0)
        cell_peak_hs[ci] = phs
        cell_peak_dhw[ci] = pdhw
        rc = compute_risk_components(unique_years, cell_ann_anom[ci], pdhw)
        cell_risk_scores[ci] = rc["risk_score"]

    # Area-weighted global coral reef time series!
    cell_area_sum = np.bincount(reef_cell_local_idx, weights=reef_weights, minlength=n_reef_cells)
    cell_count_sum = np.bincount(reef_cell_local_idx, minlength=n_reef_cells)
    w_norm = cell_area_sum / cell_area_sum.sum()

    reef_mean_sst = (cell_ann_sst * w_norm[:, None]).sum(axis=0)
    reef_mean_anom = (cell_ann_anom * w_norm[:, None]).sum(axis=0)
    reef_mean_dhw = (cell_peak_dhw * w_norm[:, None]).sum(axis=0)
    reef_mean_hs = (cell_peak_hs * w_norm[:, None]).sum(axis=0)

    # % of global coral reef area in each bleaching alert category each year
    pct_watch = np.zeros(n_years, dtype=np.float32)   # 0.5 <= DHW < 4
    pct_alert1 = np.zeros(n_years, dtype=np.float32)  # 4 <= DHW < 8
    pct_alert2 = np.zeros(n_years, dtype=np.float32)  # DHW >= 8
    pct_any_bleach = np.zeros(n_years, dtype=np.float32)  # DHW >= 4

    for yi in range(n_years):
        d = cell_peak_dhw[:, yi]
        pct_watch[yi] = float(w_norm[(d >= 1.0) & (d < 4.0)].sum() * 100.0)
        pct_alert1[yi] = float(w_norm[(d >= 4.0) & (d < 8.0)].sum() * 100.0)
        pct_alert2[yi] = float(w_norm[d >= 8.0].sum() * 100.0)
        pct_any_bleach[yi] = float(w_norm[d >= 4.0].sum() * 100.0)

    # Export reef binary assets for 3D WebGL rendering
    # reefs_points.bin: for each reef, pack <fffHBB (lat, lon, area_km2, cell_idx, risk_u8, basin_u8) = 16 bytes
    reef_risk_u8 = np.clip(np.rint(cell_risk_scores[reef_cell_local_idx]), 0, 100).astype(np.uint8)
    with open(PROC_DIR / "reefs_points.bin", "wb") as f:
        for i in range(n_reefs):
            f.write(
                struct.pack(
                    "<fffHBB",
                    float(reef_lats[i]),
                    float(reef_lons[i]),
                    float(reef_weights[i]),
                    int(reef_cell_local_idx[i]),
                    int(reef_risk_u8[i]),
                    int(reef_basin_ids[i]),
                )
            )

    # reef_cell_dhw.bin: (n_reef_cells, n_years) Uint8 = clip(round(dhw * 10), 0, 255) -> up to 25.5 DHW
    dhw_q = np.clip(np.rint(cell_peak_dhw * 10.0), 0, 255).astype(np.uint8)
    dhw_q.tofile(PROC_DIR / "reef_cell_dhw.bin")

    # reef_cell_anom.bin: (n_reef_cells, n_years) Int8 = clip(round(anom / 0.04), -127, 127)
    cell_anom_q = np.clip(np.rint(cell_ann_anom / 0.04), -127, 127).astype(np.int8)
    cell_anom_q.tofile(PROC_DIR / "reef_cell_anom.bin")

    # 5. Process 214 Named NOAA Coral Reef Watch Regional Virtual Stations
    print("5. Modeling 214 named NOAA Coral Reef Watch Regional Virtual Stations...")
    crw_df = pd.read_excel(RAW_DIR / "crw_virtual_stations.xlsx", skiprows=8)
    crw_df = crw_df.dropna(subset=["Regional Virtual Station Name", "Marker Longitude", "Marker Latitude"])

    # Also build KDTree over UNEP-WCMC reef sites to compute nearby mapped reef area for each station
    reef_site_tree = cKDTree(reef_xyz)

    stations_out = []
    station_rows_csv = []
    for idx, row in crw_df.iterrows():
        name = str(row["Regional Virtual Station Name"]).strip()
        slat = float(row["Marker Latitude"])
        slon = float(row["Marker Longitude"])
        if slon > 180:
            slon -= 360
        basin = classify_basin(slat, slon)

        # IDW blend of up to 4 nearest ocean cells within 2.6 deg (~290 km), fallback to nearest
        sxyz = latlon_to_xyz(np.array([slat]), np.array([slon]))[0]
        d4, i4 = ocean_tree.query(sxyz, k=4)
        within = d4 <= (290.0 / 6371.0)
        if not np.any(within):
            sel_idx = i4[:1]
            sel_w = np.array([1.0])
        else:
            sel_idx = i4[within]
            sel_d = np.maximum(d4[within], 1e-5)
            sel_w = 1.0 / (sel_d ** 2)
            sel_w /= sel_w.sum()

        # Weighted monthly SST series
        m_sst = np.zeros(len(times), dtype=np.float64)
        m_anom = np.zeros(len(times), dtype=np.float64)
        base_ann_val = 0.0
        mmm_val = 0.0
        mmm_crw_val = 0.0
        for oi, w in zip(sel_idx, sel_w):
            li, lj = ocean_ij[oi]
            m_sst += w * sst[:, li, lj]
            m_anom += w * monthly_anom[:, li, lj]
            base_ann_val += w * float(base_annual_mean[li, lj])
            mmm_val += w * float(mmm_preind_grid[li, lj])
            mmm_crw_val += w * float(mmm_crw_grid[li, lj])

        # Recompute station-specific MMM directly from blended monthly 1854-1900 series
        clim_m = np.array([np.mean(m_sst[base_mask & (months_arr == m)]) for m in range(1, 13)])
        mmm_preind = float(np.max(clim_m))
        warmest_month = int(np.argmax(clim_m)) + 1
        base_mean = float(np.mean(clim_m))

        clim_crw = np.array([np.mean(m_sst[crw_mask & (months_arr == m)]) for m in range(1, 13)])
        mmm_1985_93 = float(np.max(clim_crw))

        st_ann_anom = np.array([float(np.mean(m_anom[years_of_months == y])) for y in unique_years], dtype=np.float32)
        st_ann_sst = (base_mean + st_ann_anom).astype(np.float32)
        st_peak_hs, st_peak_dhw = compute_dhm_dhw_series(
            m_sst, years_of_months, unique_years, mmm_preind, hs_threshold=1.0
        )
        _, st_peak_dhw_crw = compute_dhm_dhw_series(
            m_sst, years_of_months, unique_years, mmm_1985_93, hs_threshold=1.0
        )

        metrics = compute_risk_components(unique_years, st_ann_anom, st_peak_dhw)

        # Nearby UNEP-WCMC mapped reef polygons within 250 km
        nearby_idxs = reef_site_tree.query_ball_point(sxyz, r=250.0 / 6371.0)
        nearby_area_km2 = float(reef_areas_raw[nearby_idxs].sum()) if nearby_idxs else 0.0
        nearby_count = len(nearby_idxs)

        rec = {
            "id": len(stations_out),
            "name": name,
            "lat": round(slat, 3),
            "lon": round(slon, 3),
            "basin": basin,
            "base_sst_1854_1900": round(base_mean, 2),
            "recent_sst_10y": round(float(np.mean(st_ann_sst[-RECENT_YEARS:])), 2),
            "mmm_preind": round(mmm_preind, 2),
            "mmm_crw_1985_1993": round(mmm_1985_93, 2),
            "warmest_month": warmest_month,
            "nearby_reef_area_km2": round(nearby_area_km2, 1),
            "nearby_reef_sites": nearby_count,
            "max_dhw_crw_recent": round(float(np.max(st_peak_dhw_crw[-RECENT_YEARS:])), 2),
            **metrics,
            "ann_anom": [round(float(v), 2) for v in st_ann_anom],
            "ann_sst": [round(float(v), 2) for v in st_ann_sst],
            "peak_dhw": [round(float(v), 1) for v in st_peak_dhw],
        }
        stations_out.append(rec)
        station_rows_csv.append({k: v for k, v in rec.items() if not isinstance(v, list)})

    # Sort stations by risk_score descending
    stations_out.sort(key=lambda r: r["risk_score"], reverse=True)
    for rank, s in enumerate(stations_out, start=1):
        s["risk_rank"] = rank

    # 6. Basin-level area-weighted summaries (using ALL 18,429 UNEP-WCMC reefs)
    print("6. Computing basin-level & risk-tier global coral summaries...")
    basin_summary = []
    for b_idx, b_name in enumerate(BASINS):
        b_mask = reef_basin_ids == b_idx
        if not np.any(b_mask):
            continue
        b_weights = reef_weights[b_mask]
        b_cells = reef_cell_local_idx[b_mask]
        b_area = float(reef_areas_raw[b_mask].sum())
        b_sites = int(b_mask.sum())

        # Area-weighted basin annual anomaly & DHW
        bw_norm = b_weights / b_weights.sum()
        # Aggregate per cell inside this basin for speed
        b_cell_w = np.bincount(b_cells, weights=bw_norm, minlength=n_reef_cells)
        b_anom_ts = (cell_ann_anom * b_cell_w[:, None]).sum(axis=0)
        b_sst_ts = (cell_ann_sst * b_cell_w[:, None]).sum(axis=0)
        b_dhw_ts = (cell_peak_dhw * b_cell_w[:, None]).sum(axis=0)
        b_risk_mean = float((cell_risk_scores * b_cell_w).sum())
        b_high_risk_pct = float(b_cell_w[cell_risk_scores >= 65.0].sum() * 100.0)
        b_crit_risk_pct = float(b_cell_w[cell_risk_scores >= 80.0].sum() * 100.0)
        b_trend_dec = linear_slope_per_decade(unique_years[unique_years >= TREND_START], b_anom_ts[unique_years >= TREND_START])
        b_delta_t = float(np.mean(b_anom_ts[-RECENT_YEARS:]))

        basin_summary.append({
            "basin": b_name,
            "reef_sites": b_sites,
            "reef_area_km2": round(b_area, 1),
            "area_share_pct": round(100.0 * b_area / float(reef_areas_raw.sum()), 1),
            "base_sst": round(float(np.mean(b_sst_ts[:47])), 2),
            "recent_sst": round(float(np.mean(b_sst_ts[-RECENT_YEARS:])), 2),
            "delta_t_recent": round(b_delta_t, 3),
            "trend_decade_modern": round(b_trend_dec, 3),
            "mean_risk_score": round(b_risk_mean, 1),
            "severe_or_critical_pct": round(b_high_risk_pct, 1),
            "critical_pct": round(b_crit_risk_pct, 1),
            "peak_dhw_2023_2026": round(float(np.max(b_dhw_ts[-4:])), 2),
            "anom_ts": [round(float(v), 2) for v in b_anom_ts],
        })

    # Global risk tier breakdown by mapped reef area
    tier_defs = [
        ("Critical", 80, 101),
        ("Severe", 65, 80),
        ("High", 45, 65),
        ("Moderate", 25, 45),
        ("Low", 0, 25),
    ]
    tier_breakdown = []
    total_area_all = float(cell_area_sum.sum())
    for tname, lo, hi in tier_defs:
        m = (cell_risk_scores >= lo) & (cell_risk_scores < hi)
        a = float(cell_area_sum[m].sum())
        c = int(cell_count_sum[m].sum())
        tier_breakdown.append({
            "tier": tname,
            "area_km2": round(a, 1),
            "area_pct": round(100.0 * a / total_area_all, 1),
            "reef_sites": c,
        })

    # 7. Save JSON & CSV outputs
    print("7. Saving processed JSONs and analytical CSVs...")
    meta = {
        "years": [int(y) for y in unique_years],
        "start_year": int(unique_years[0]),
        "end_year": int(unique_years[-1]),
        "last_month": last_date_str,
        "baseline_period": f"{BASE_START}-{BASE_END}",
        "grid_n_lat": n_lat,
        "grid_n_lon": n_lon,
        "lats": [float(v) for v in lats],
        "lons": [float(v) for v in lons],
        "anom_scale": 0.05,
        "abs_scale": 0.16,
        "abs_offset": 15.0,
        "hotspot_scale": 0.04,
        "n_reefs": n_reefs,
        "total_reef_area_km2": round(float(reef_areas_raw.sum()), 1),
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
            "coral_reef_base_sst": round(float(np.mean(reef_mean_sst[:47])), 2),
            "coral_reef_recent_sst": round(float(np.mean(reef_mean_sst[-RECENT_YEARS:])), 2),
            "coral_reef_trend_modern_decade": round(
                linear_slope_per_decade(unique_years[unique_years >= TREND_START], reef_mean_anom[unique_years >= TREND_START]), 3
            ),
            "coral_area_severe_critical_pct": round(
                float(cell_area_sum[cell_risk_scores >= 65.0].sum() / total_area_all * 100.0), 1
            ),
            "coral_area_high_plus_pct": round(
                float(cell_area_sum[cell_risk_scores >= 45.0].sum() / total_area_all * 100.0), 1
            ),
            "peak_bleach_area_year": int(unique_years[int(np.argmax(pct_any_bleach))]),
            "peak_bleach_area_pct": round(float(np.max(pct_any_bleach)), 1),
        },
    }

    with open(PROC_DIR / "meta.json", "w", encoding="utf-8") as f:
        json.dump(meta, f)

    global_ts = {
        "years": [int(y) for y in unique_years],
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
    }
    with open(PROC_DIR / "global_timeseries.json", "w", encoding="utf-8") as f:
        json.dump(global_ts, f)

    with open(PROC_DIR / "stations.json", "w", encoding="utf-8") as f:
        json.dump(stations_out, f)

    # Save analytical CSVs in outputs/
    pd.DataFrame(global_ts).to_csv(OUT_DIR / "global_coral_sst_timeseries.csv", index=False)
    pd.DataFrame(station_rows_csv).sort_values("risk_score", ascending=False).to_csv(
        OUT_DIR / "reef_stations_risk_summary.csv", index=False
    )
    pd.DataFrame([{k: v for k, v in b.items() if k != "anom_ts"} for b in basin_summary]).to_csv(
        OUT_DIR / "basin_risk_summary.csv", index=False
    )

    # 8. Generate static publication-quality overview plot
    print("8. Generating static summary visualizations...")
    make_summary_figures(unique_years, global_ts, basin_summary, stations_out)

    # Print key diagnostic summary
    hs = meta["headline_stats"]
    print("\n================ MODEL SUMMARY (1854-2026) ================")
    print(f"Data coverage         : {unique_years[0]} to {last_date_str} ({n_years} years)")
    print(f"Mapped coral reefs    : {n_reefs:,} UNEP-WCMC features ({meta['total_reef_area_km2']:,.0f} km2)")
    print(f"Named reef regions    : {len(stations_out)} NOAA CRW Regional Virtual Stations")
    print(f"Global ocean ΔT (10y) : +{hs['global_ocean_warming_10y']:.2f} °C vs 1854-1900")
    print(f"Coral reef ΔT (10y)   : +{hs['coral_reef_warming_10y']:.2f} °C (mean {hs['coral_reef_base_sst']:.2f}°C -> {hs['coral_reef_recent_sst']:.2f}°C)")
    print(f"Coral reef peak year  : {hs['coral_reef_peak_year']} (+{hs['coral_reef_peak_anom']:.2f} °C)")
    print(f"Modern warming rate   : +{hs['coral_reef_trend_modern_decade']:.3f} °C/decade (since 1981)")
    print(f"Peak global bleaching : {hs['peak_bleach_area_pct']:.1f}% of reef area at Alert 1+ in {hs['peak_bleach_area_year']}")
    print(f"Reef area Severe/Crit : {hs['coral_area_severe_critical_pct']:.1f}% (High+: {hs['coral_area_high_plus_pct']:.1f}%)")
    print("\nRisk Tier Breakdown (by global reef area):")
    for t in tier_breakdown:
        print(f"  {t['tier']:10s}: {t['area_pct']:5.1f}%  ({t['area_km2']:8,.1f} km2, {t['reef_sites']:,} sites)")
    print("\nTop 10 Highest-Risk Named Coral Reef Regions:")
    for s in stations_out[:10]:
        print(
            f"  #{s['risk_rank']:2d} {s['name']:36s} ({s['basin']:25s}) "
            f"Risk={s['risk_score']:4.1f} [{s['risk_tier']:8s}] "
            f"ΔT=+{s['delta_t_recent']:.2f}°C  MaxDHW={s['max_dhw_recent']:.1f}  Alert1={s['alert1_freq_15y']:.0f}%"
        )
    print("\nHistorical Bleaching Check (% global reef area at DHW_eq >= 4):")
    for check_yr in [1880, 1940, 1983, 1998, 2010, 2016, 2020, 2023, 2024, 2025, 2026]:
        if check_yr in unique_years:
            i = int(np.where(unique_years == check_yr)[0][0])
            print(
                f"  {check_yr}: Reef ΔT={reef_mean_anom[i]:+.2f}°C | "
                f"Alert1+={pct_any_bleach[i]:5.1f}% (Alert2+={pct_alert2[i]:5.1f}%)"
            )


def make_summary_figures(
    years: np.ndarray,
    global_ts: dict,
    basin_summary: list[dict],
    stations: list[dict],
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
    ax.plot(years, global_ts["global_ocean_anom"], color="#0074b2", lw=1.7, alpha=0.9, label="Global Ocean Mean SST Anomaly")
    ax.plot(years, global_ts["reef_mean_anom"], color="#e05a2b", lw=2.0, label="Coral Reef Area-Weighted SST Anomaly")
    s_reef = pd.Series(global_ts["reef_mean_anom"]).rolling(10, center=True, min_periods=3).mean()
    ax.plot(years, s_reef, color="#003882", lw=2.1, ls="--", label="Coral Reef 10-yr Moving Mean")
    ax.set_ylabel("SST Anomaly (°C vs 1854–1900)", fontsize=10, color="#011b37")
    ax.set_title("Global Ocean vs. Warm-Water Coral Reef Sea Surface Temperature Anomalies (1854–2026)",
                 fontsize=12, fontweight="bold", color="#003882", pad=10)
    ax.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#d4e0ee", labelcolor="#011b37")

    # Panel 2: % of Global Coral Reef Area Experiencing Bleaching Stress
    ax = axes[1]
    a1 = np.array(global_ts["pct_alert1"])
    a2 = np.array(global_ts["pct_alert2"])
    w = np.array(global_ts["pct_watch"])
    ax.bar(years, a2, color="#be123c", width=1.0, label="Alert Level 2+ (DHW ≥ 8: Severe Bleaching / Mortality)")
    ax.bar(years, a1, bottom=a2, color="#e05a2b", width=1.0, label="Alert Level 1 (4 ≤ DHW < 8: Likely Bleaching)")
    ax.bar(years, w, bottom=a1 + a2, color="#eab308", alpha=0.65, width=1.0, label="Thermal Stress Watch (1 ≤ DHW < 4)")
    for yr_mark, lbl in [(1998, "1998"), (2016, "2016"), (2024, "2024")]:
        if yr_mark in years:
            idx = int(np.where(years == yr_mark)[0][0])
            tot = a1[idx] + a2[idx]
            ax.annotate(lbl, xy=(yr_mark, tot), xytext=(yr_mark - 8, min(95, tot + 12)),
                        color="#011b37", fontsize=9, fontweight="bold",
                        arrowprops=dict(arrowstyle="->", color="#003882", lw=0.9))
    ax.set_ylabel("% of Global Reef Area", fontsize=10, color="#011b37")
    ax.set_ylim(0, 102)
    ax.set_title("Global Coral Reef Area Exposed to Thermal Bleaching Stress Each Year (1854–2026)",
                 fontsize=12, fontweight="bold", color="#003882", pad=10)
    ax.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor="#d4e0ee", labelcolor="#011b37")

    # Panel 3: Basin Risk Comparison
    ax = axes[2]
    bs = sorted(basin_summary, key=lambda d: d["mean_risk_score"], reverse=True)
    names = [b["basin"] for b in bs]
    scores = [b["mean_risk_score"] for b in bs]
    colors = ["#be123c" if s >= 80 else "#e05a2b" if s >= 65 else "#d97706" if s >= 45 else "#0074b2" for s in scores]
    bars = ax.barh(names[::-1], scores[::-1], color=colors[::-1], height=0.62)
    for bar, b in zip(bars, bs[::-1]):
        ax.text(
            bar.get_width() + 1.2,
            bar.get_y() + bar.get_height() / 2,
            f"{b['mean_risk_score']:.1f}  (ΔT +{b['delta_t_recent']:.2f}°C | {b['reef_area_km2']:,.0f} km²)",
            va="center", fontsize=9, color="#011b37",
        )
    ax.set_xlim(0, 120)
    ax.set_xlabel("Area-Weighted Composite Coral Thermal Risk Score (0–100)", fontsize=10, color="#011b37")
    ax.set_title("Composite Coral Bleaching Risk by Ocean Basin (2017–2026 vs 1854–1900 Baseline)",
                 fontsize=12, fontweight="bold", color="#003882", pad=10)

    plt.tight_layout(pad=2.0)
    fig.savefig(OUT_DIR / "global_coral_warming_and_risk.png", dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
