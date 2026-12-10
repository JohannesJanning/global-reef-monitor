"""Fetch & process Real-Time Satellite SST/DHW (NOAA CRW 5 km), Live Solar/UV/Clouds (Open-Meteo),
and Multi-Decade Global Surface Solar Irradiance (NOAA NCEP Reanalysis 1948-2026, W/m^2).

Outputs into data/processed/:
  - solar_meta.json         (1948-2026 solar years, scales, global reef solar time series)
  - solar_wm2_grid.bin      (Uint8, nYears x 89 x 180, scale 1.5 W/m^2 -> 0..382.5 W/m^2)
  - solar_cumul_grid.bin    (Uint16, 89 x 180, accumulated solar MWh/m^2 over 1948-2026, scale 0.1)
  - solar_stations.json     (per-station 1948-2026 annual W/m^2, recent 10y mean, cumulative MWh/m^2)
  - realtime_meta.json      (exact satellite date, UTC fetch timestamp, live global/reef KPIs)
  - rt_sst_grid.bin         (Int8, 360 x 720, 0.5 deg NOAA 5km CoralTemp SST, (sst-15)/0.16, -128=land)
  - rt_ssta_grid.bin        (Int8, 360 x 720, 0.5 deg NOAA 5km SST Anomaly, ssta/0.05, -128=land)
  - rt_dhw_grid.bin         (Uint8, 360 x 720, 0.5 deg NOAA 5km DHW, dhw*10, 255=land)
  - rt_reef_dhw.bin         (Uint8, n_reefs, exact 5km NOAA DHW * 10 for all 18,420 reefs)
  - rt_cloud_grid.bin       (Uint8, 36 x 72, live Open-Meteo global cloud cover 0..100%)
  - rt_stations.json        (live 5km NOAA SST/SSTA/DHW + live Open-Meteo W/m^2, UV, cloud, SST for 214 stations)
"""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import json
import struct
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.interpolate import RegularGridInterpolator
import xarray as xr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
RT_DIR = RAW_DIR / "realtime"
RAW_DIR.mkdir(parents=True, exist_ok=True)
PROC_DIR.mkdir(parents=True, exist_ok=True)
RT_DIR.mkdir(parents=True, exist_ok=True)

NCEP_SOLAR_URL = "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/surface_gauss/dswrf.sfc.mon.mean.nc"
CRW_BASE = "https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/v3.1_op/nc/v1.0/daily"
CLIMATE_PULSE_SST_URL = "https://sites.ecmwf.int/data/climatepulse/data/series/era5_daily_series_sst_60S-60N_ocean.csv"
OPEN_METEO_FORECAST = "https://api.open-meteo.com/v1/forecast"
OPEN_METEO_MARINE = "https://marine-api.open-meteo.com/v1/marine"


def download_file(url: str, dest: Path, force: bool = False, timeout: int = 90) -> bool:
    if not force and dest.exists() and dest.stat().st_size > 1000:
        print(f"[skip] {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
        return True
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with requests.get(url, stream=True, timeout=timeout) as resp:
            if resp.status_code != 200:
                return False
            print(f"[download] {dest.name} <- {url}")
            with open(tmp, "wb") as f:
                for chunk in resp.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        f.write(chunk)
        tmp.rename(dest)
        print(f"[done] {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
        return True
    except Exception as exc:
        print(f"[warn] Failed {url}: {exc}")
        if tmp.exists():
            tmp.unlink()
        return False


def build_historical_solar() -> None:
    """Download & process 1948-2026 monthly surface downward solar radiation (W/m^2)."""
    solar_nc = RAW_DIR / "dswrf.sfc.mon.mean.nc"
    if not download_file(NCEP_SOLAR_URL, solar_nc):
        raise RuntimeError("Could not download NOAA NCEP Reanalysis solar radiation file")

    print("Processing 1948-2026 global surface solar irradiance (W/m^2)...")
    with open(PROC_DIR / "meta.json", encoding="utf-8") as f:
        meta = json.load(f)
    with open(PROC_DIR / "stations.json", encoding="utf-8") as f:
        stations = json.load(f)

    target_lats = np.array(meta["lats"], dtype=np.float64)   # 88 .. -88 (89)
    target_lons = np.array(meta["lons"], dtype=np.float64)   # -180 .. 178 (180)
    ersst_years = meta["years"]

    ds = xr.open_dataset(solar_nc)
    dswrf = ds["dswrf"].values.astype(np.float32)  # (T, lat, lon) in W/m^2
    slats = ds["lat"].values.astype(np.float64)
    slons_raw = ds["lon"].values.astype(np.float64)
    stimes = pd.to_datetime(ds["time"].values)
    ds.close()

    # Ensure ascending latitude & [-180, 180) longitude with wrap column for clean interpolation
    if slats[0] > slats[-1]:
        slats = slats[::-1]
        dswrf = dswrf[:, ::-1, :]
    slons_shift = np.where(slons_raw >= 180.0, slons_raw - 360.0, slons_raw)
    lon_ord = np.argsort(slons_shift)
    slons = slons_shift[lon_ord]
    dswrf = dswrf[:, :, lon_ord]

    # Add periodic wrap columns at -180 and +180 for seamless interpolation
    slons_ext = np.concatenate([[slons[-1] - 360.0], slons, [slons[0] + 360.0]])
    dswrf_ext = np.concatenate([dswrf[:, :, -1:], dswrf, dswrf[:, :, :1]], axis=2)

    years_m = stimes.year.values
    months_m = stimes.month.values
    u_years = np.unique(years_m)
    n_sy = len(u_years)
    last_solar_month = stimes[-1].strftime("%Y-%m")
    print(f"   NCEP Solar: {len(stimes)} months ({stimes[0].strftime('%Y-%m')} to {last_solar_month}), {n_sy} years")

    # Compute 1951-1980 monthly climatology so partial final year is deseasonalized cleanly
    clim_mask = (years_m >= 1951) & (years_m <= 1980)
    clim_m = np.array([np.nanmean(dswrf_ext[clim_mask & (months_m == m)], axis=0) for m in range(1, 13)])
    clim_ann = np.nanmean(clim_m, axis=0)

    # Annual mean W/m^2 on native NCEP grid (deseasonalized)
    ann_native = np.zeros((n_sy, len(slats), len(slons_ext)), dtype=np.float32)
    for yi, y in enumerate(u_years):
        ym = years_m == y
        anom_m = dswrf_ext[ym] - clim_m[months_m[ym] - 1]
        ann_native[yi] = np.clip(clim_ann + np.nanmean(anom_m, axis=0), 0.0, 420.0)

    # Regrid to 89x180 ERSST grid so it overlays cleanly with ocean mask & timeline
    tgt_lat_grid, tgt_lon_grid = np.meshgrid(target_lats, target_lons, indexing="ij")
    pts_grid = np.column_stack([tgt_lat_grid.ravel(), tgt_lon_grid.ravel()])

    ann_89x180 = np.zeros((n_sy, len(target_lats), len(target_lons)), dtype=np.float32)
    for yi in range(n_sy):
        interp = RegularGridInterpolator((slats, slons_ext), ann_native[yi], bounds_error=False, fill_value=None)
        ann_89x180[yi] = np.clip(interp(pts_grid).reshape(len(target_lats), len(target_lons)), 0.0, 380.0)

    # Cumulative solar energy over all available years (1948-2026) in MWh/m^2:
    # 1 year at 1 W/m^2 = 8.766 kWh/m^2 = 0.008766 MWh/m^2
    cumul_mwh_89x180 = np.sum(ann_89x180 * 0.008766, axis=0)  # typically 60..200 MWh/m^2
    recent10_wm2_89x180 = np.mean(ann_89x180[-10:], axis=0)

    # Save binary grids
    # solar_wm2_grid.bin: Uint8, scale 1.5 W/m^2 (0..382.5 W/m^2)
    np.clip(np.rint(ann_89x180 / 1.5), 0, 255).astype(np.uint8).tofile(PROC_DIR / "solar_wm2_grid.bin")
    # solar_cumul_grid.bin: Uint16, scale 0.1 MWh/m^2
    np.clip(np.rint(cumul_mwh_89x180 * 10.0), 0, 65535).astype(np.uint16).tofile(PROC_DIR / "solar_cumul_grid.bin")

    # Compute area-weighted global coral reef solar time series (using reefs_points.bin)
    reefs_raw = (PROC_DIR / "reefs_points.bin").read_bytes()
    n_reefs = meta["n_reefs"]
    rlats = np.empty(n_reefs, dtype=np.float64)
    rlons = np.empty(n_reefs, dtype=np.float64)
    rareas = np.empty(n_reefs, dtype=np.float64)
    for i in range(n_reefs):
        la, lo, ar, _, _, _ = struct.unpack_from("<fffHBB", reefs_raw, i * 16)
        rlats[i] = la
        rlons[i] = lo
        rareas[i] = ar
    rw = rareas / rareas.sum()

    # Bilinearly sample solar at all reef locations using the 89x180 grid (fast!)
    lat_asc = target_lats[::-1]
    reef_pts = np.column_stack([rlats, rlons])
    reef_solar_ts = np.zeros(n_sy, dtype=np.float32)
    for yi in range(n_sy):
        interp = RegularGridInterpolator((lat_asc, target_lons), ann_89x180[yi, ::-1, :], bounds_error=False, fill_value=None)
        reef_solar_ts[yi] = float(np.sum(interp(reef_pts) * rw))

    # Per-station historical solar W/m^2 and accumulated MWh/m^2
    st_pts = np.array([[s["lat"], s["lon"]] for s in stations], dtype=np.float64)
    st_series = np.zeros((len(stations), n_sy), dtype=np.float32)
    for yi in range(n_sy):
        interp = RegularGridInterpolator((lat_asc, target_lons), ann_89x180[yi, ::-1, :], bounds_error=False, fill_value=None)
        st_series[:, yi] = interp(st_pts)

    solar_stations = {}
    for idx, s in enumerate(stations):
        ts = st_series[idx]
        cumul_mwh = float(np.sum(ts * 0.008766))
        cumul_10y_mwh = float(np.sum(ts[-10:] * 0.008766))
        mean_recent = float(np.mean(ts[-10:]))
        mean_base = float(np.mean(ts[(u_years >= 1951) & (u_years <= 1980)]))
        solar_stations[str(s["id"])] = {
            "mean_wm2_10y": round(mean_recent, 1),
            "delta_wm2_vs_1951_80": round(mean_recent - mean_base, 1),
            "cumul_mwh_1948_2026": round(cumul_mwh, 1),
            "cumul_mwh_10y": round(cumul_10y_mwh, 1),
            "est_peak_uv": round(float(np.clip(mean_recent / 21.5, 4.0, 13.5)), 1),
            "ann_wm2": [round(float(v), 1) for v in ts],
        }

    solar_meta = {
        "start_year": int(u_years[0]),
        "end_year": int(u_years[-1]),
        "last_month": last_solar_month,
        "years": [int(y) for y in u_years],
        "wm2_scale": 1.5,
        "cumul_scale": 0.1,
        "reef_mean_wm2_ts": [round(float(v), 1) for v in reef_solar_ts],
        "reef_mean_wm2_10y": round(float(np.mean(reef_solar_ts[-10:])), 1),
        "reef_cumul_mwh_total": round(float(np.sum(reef_solar_ts * 0.008766)), 1),
    }

    with open(PROC_DIR / "solar_meta.json", "w", encoding="utf-8") as f:
        json.dump(solar_meta, f)
    with open(PROC_DIR / "solar_stations.json", "w", encoding="utf-8") as f:
        json.dump(solar_stations, f)

    print(f"   Solar done! Reef 10y mean: {solar_meta['reef_mean_wm2_10y']} W/m^2 | "
          f"1948-2026 accumulated: {solar_meta['reef_cumul_mwh_total']} MWh/m^2")


def fetch_latest_crw_date() -> tuple[str, Path, Path, Path]:
    """Find and download the latest available daily NOAA CRW 5km SST, SSTA, and DHW files."""
    now_utc = datetime.now(timezone.utc)
    for lag in range(0, 6):
        dt = now_utc - timedelta(days=lag)
        ymd = dt.strftime("%Y%m%d")
        yr = dt.strftime("%Y")
        f_dhw = RT_DIR / f"ct5km_dhw_v3.1_{ymd}.nc"
        f_ssta = RT_DIR / f"ct5km_ssta_v3.1_{ymd}.nc"
        f_sst = RT_DIR / f"coraltemp_v3.1_{ymd}.nc"

        u_dhw = f"{CRW_BASE}/dhw/{yr}/ct5km_dhw_v3.1_{ymd}.nc"
        u_ssta = f"{CRW_BASE}/ssta/{yr}/ct5km_ssta_v3.1_{ymd}.nc"
        u_sst = f"{CRW_BASE}/sst/{yr}/coraltemp_v3.1_{ymd}.nc"

        if download_file(u_dhw, f_dhw) and download_file(u_ssta, f_ssta) and download_file(u_sst, f_sst):
            return dt.strftime("%Y-%m-%d"), f_sst, f_ssta, f_dhw
    raise RuntimeError("Could not download any recent NOAA CRW 5km daily satellite files")


def batch_open_meteo(lats: list[float], lons: list[float], url: str, current_vars: str, batch_size: int = 100) -> list[dict]:
    """Fetch batched current conditions from Open-Meteo (free, no API key) with gentle pacing."""
    out = []
    sess = requests.Session()
    for b_idx, start in enumerate(range(0, len(lats), batch_size)):
        if b_idx > 0:
            time.sleep(0.55)
        la_chunk = ",".join(f"{v:.3f}" for v in lats[start : start + batch_size])
        lo_chunk = ",".join(f"{v:.3f}" for v in lons[start : start + batch_size])
        for attempt in range(4):
            try:
                r = sess.get(
                    url,
                    params={
                        "latitude": la_chunk,
                        "longitude": lo_chunk,
                        "current": current_vars,
                        "timezone": "GMT",
                    },
                    timeout=25,
                )
                if r.status_code == 429:
                    time.sleep(2.5 * (attempt + 1))
                    continue
                r.raise_for_status()
                payload = r.json()
                if isinstance(payload, dict):
                    payload = [payload]
                out.extend(payload)
                break
            except Exception as exc:
                if attempt == 3:
                    print(f"[warn] Open-Meteo batch {start} failed: {exc}")
                    out.extend([{} for _ in range(min(batch_size, len(lats) - start))])
                else:
                    time.sleep(1.5 * (attempt + 1))
    return out


def build_climate_pulse_daily(force: bool = False) -> dict | None:
    """Download & summarize official Copernicus Climate Pulse ERA5 daily global SST (60S-60N, 1979-2026)."""
    csv_path = RAW_DIR / "era5_daily_series_sst_60S-60N_ocean.csv"
    if not download_file(CLIMATE_PULSE_SST_URL, csv_path, force=force):
        if not csv_path.exists():
            print("[warn] Could not fetch Copernicus Climate Pulse ERA5 daily SST CSV")
            return None

    df = pd.read_csv(csv_path, comment="#")
    df["date"] = pd.to_datetime(df["date"])
    df["year"] = df["date"].dt.year
    df["month"] = df["date"].dt.month
    df["day"] = df["date"].dt.day
    # Drop Feb 29 for clean 365-day year-over-year alignment
    df = df[~((df["month"] == 2) & (df["day"] == 29))].copy()
    # Canonical 1..365 index using non-leap reference year 2023
    df["doy"] = pd.to_datetime(
        {"year": 2023, "month": df["month"], "day": df["day"]}
    ).dt.dayofyear

    # Reference 1991-2020 daily climatology and 1979-2022 historical envelope
    hist = df[(df["year"] >= 1979) & (df["year"] <= 2022)]
    grp_sst = hist.groupby("doy")["sst"]
    grp_ano = hist.groupby("doy")["ano_91-20"]

    clim_by_doy = df.groupby("doy")["clim_91-20"].first().reindex(range(1, 366))
    doy_dates = pd.date_range("2023-01-01", "2023-12-31", freq="D")
    labels = [d.strftime("%b %d") for d in doy_dates]

    def series_for_year(yr: int, col: str) -> list[float | None]:
        sub = df[df["year"] == yr].set_index("doy")[col].reindex(range(1, 366))
        return [round(float(v), 3) if pd.notna(v) else None for v in sub.values]

    highlight_years = [1998, 2016, 2023, 2024, 2025, 2026]
    latest_row = df.iloc[-1]

    payload = {
        "source": "Copernicus Climate Pulse / ECMWF ERA5 (60°S–60°N Ocean)",
        "latest_date": latest_row["date"].strftime("%Y-%m-%d"),
        "latest_sst": round(float(latest_row["sst"]), 2),
        "latest_ano": round(float(latest_row["ano_91-20"]), 2),
        "labels": labels,
        "clim_91_20": [round(float(v), 3) for v in clim_by_doy.values],
        "hist_sst_min": [round(float(v), 3) for v in grp_sst.min().reindex(range(1, 366)).values],
        "hist_sst_max": [round(float(v), 3) for v in grp_sst.max().reindex(range(1, 366)).values],
        "hist_ano_min": [round(float(v), 3) for v in grp_ano.min().reindex(range(1, 366)).values],
        "hist_ano_max": [round(float(v), 3) for v in grp_ano.max().reindex(range(1, 366)).values],
        "years_sst": {str(y): series_for_year(y, "sst") for y in highlight_years},
        "years_ano": {str(y): series_for_year(y, "ano_91-20") for y in highlight_years},
    }

    with open(PROC_DIR / "climate_pulse_daily.json", "w", encoding="utf-8") as f:
        json.dump(payload, f)

    print(
        f"   Copernicus Climate Pulse ERA5 Daily SST: latest {payload['latest_date']} "
        f"= {payload['latest_sst']:.2f} °C ({payload['latest_ano']:+.2f} °C vs 1991-2020)"
    )
    return payload


def build_realtime_snapshot(force: bool = False) -> dict:
    """Fetch & process latest daily NOAA CRW 5km satellite grids (0.25 deg) + Climate Pulse + Open-Meteo."""
    print("\nFetching Real-Time Satellite SST/DHW (NOAA CRW 5km -> 0.25 deg), Climate Pulse ERA5 & Open-Meteo...")
    cp_info = build_climate_pulse_daily(force=force)
    sat_date, f_sst, f_ssta, f_dhw = fetch_latest_crw_date()
    print(f"   Latest NOAA CRW 5km satellite date: {sat_date}")

    with open(PROC_DIR / "meta.json", encoding="utf-8") as f:
        meta = json.load(f)
    with open(PROC_DIR / "stations.json", encoding="utf-8") as f:
        stations = json.load(f)

    # Read 5km (3600 x 7200) arrays & downsample via 10x10 block nanmean -> crisp 0.5 deg (360 x 720)
    def load_crw_var(nc_path: Path, candidates: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        ds = xr.open_dataset(nc_path)
        vname = next((c for c in candidates if c in ds.data_vars), list(ds.data_vars)[0])
        arr = ds[vname].values[0].astype(np.float32)  # (3600, 7200)
        lat = ds["lat"].values.astype(np.float64)
        lon = ds["lon"].values.astype(np.float64)
        ds.close()
        # Ensure north-to-south (lat descending: +90 -> -90) to match canvas Y
        if lat[0] < lat[-1]:
            lat = lat[::-1]
            arr = arr[::-1, :]
        return arr, lat, lon

    sst_5k, lat_5k, lon_5k = load_crw_var(f_sst, ["analysed_sst", "CRW_SST"])
    ssta_5k, _, _ = load_crw_var(f_ssta, ["sea_surface_temperature_anomaly", "CRW_SSTANOMALY"])
    dhw_5k, _, _ = load_crw_var(f_dhw, ["degree_heating_week", "CRW_DHW"])

    # Sanity mask
    sst_5k = np.where((sst_5k < -3.0) | (sst_5k > 42.0), np.nan, sst_5k)
    ssta_5k = np.where((ssta_5k < -15.0) | (ssta_5k > 15.0), np.nan, ssta_5k)
    dhw_5k = np.where((dhw_5k < 0.0) | (dhw_5k > 50.0), np.nan, dhw_5k)

    def downsample_5x(arr: np.ndarray, reducer: str = "mean") -> np.ndarray:
        """Downsample 5km (3600x7200) -> crisp 0.25 deg (720x1440, matching ERA5 resolution)."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            blocks = arr.reshape(720, 5, 1440, 5)
            if reducer == "max":
                return np.nanmax(blocks, axis=(1, 3))
            return np.nanmean(blocks, axis=(1, 3))

    sst_025 = downsample_5x(sst_5k, "mean")
    ssta_025 = downsample_5x(ssta_5k, "mean")
    dhw_025 = downsample_5x(dhw_5k, "max")  # preserve coastal reef bleaching peaks!

    # Export 0.25 deg (720x1440) binary grids (~1 MB each, fast & razor-sharp!)
    sst_q = np.where(np.isfinite(sst_025), np.clip(np.rint((sst_025 - 15.0) / 0.16), -127, 127), -128).astype(np.int8)
    ssta_q = np.where(np.isfinite(ssta_025), np.clip(np.rint(ssta_025 / 0.05), -127, 127), -128).astype(np.int8)
    dhw_q = np.where(np.isfinite(dhw_025), np.clip(np.rint(dhw_025 * 10.0), 0, 254), 255).astype(np.uint8)

    sst_q.tofile(PROC_DIR / "rt_sst_grid.bin")
    ssta_q.tofile(PROC_DIR / "rt_ssta_grid.bin")
    dhw_q.tofile(PROC_DIR / "rt_dhw_grid.bin")

    # Helper to sample exact 5km grid (with 3x3 coastal neighborhood fallback if centroid hits land pixel)
    def sample_5km(arr: np.ndarray, lat_deg: float, lon_deg: float, take_max: bool = False) -> float | None:
        i = int(np.clip(round((89.975 - lat_deg) / 0.05), 0, 3599))
        j = int(np.clip(round((lon_deg + 179.975) / 0.05), 0, 7199))
        val = arr[i, j]
        if np.isfinite(val):
            return float(val)
        # Search expanding small coastal neighborhood (up to +/- 5 pixels = 25 km)
        for rad in (1, 2, 4, 8):
            i0, i1 = max(0, i - rad), min(3600, i + rad + 1)
            j0, j1 = max(0, j - rad), min(7200, j + rad + 1)
            sub = arr[i0:i1, j0:j1]
            if np.any(np.isfinite(sub)):
                return float(np.nanmax(sub) if take_max else np.nanmean(sub))
        return None

    # Sample exact 5km live NOAA DHW, SST, and SSTA for ALL 18,420 coral reefs!
    reefs_raw = (PROC_DIR / "reefs_points.bin").read_bytes()
    n_reefs = meta["n_reefs"]
    rt_reef_dhw_u8 = np.zeros(n_reefs, dtype=np.uint8)
    reef_sst_sum = 0.0
    reef_ssta_sum = 0.0
    reef_w_sum = 0.0
    bleach_w_sum = 0.0
    severe_w_sum = 0.0

    for idx in range(n_reefs):
        la, lo, ar, _, _, _ = struct.unpack_from("<fffHBB", reefs_raw, idx * 16)
        d = sample_5km(dhw_5k, la, lo, take_max=True)
        s = sample_5km(sst_5k, la, lo, take_max=False)
        sa = sample_5km(ssta_5k, la, lo, take_max=False)
        d_val = d if d is not None else 0.0
        rt_reef_dhw_u8[idx] = int(np.clip(round(d_val * 10.0), 0, 254))
        if s is not None and sa is not None:
            reef_sst_sum += s * ar
            reef_ssta_sum += sa * ar
            reef_w_sum += ar
            if d_val >= 4.0:
                bleach_w_sum += ar
            if d_val >= 8.0:
                severe_w_sum += ar

    rt_reef_dhw_u8.tofile(PROC_DIR / "rt_reef_dhw.bin")

    # Compute area-weighted live global ocean SST anomaly from 0.25-deg grid
    lat_025 = np.linspace(89.875, -89.875, 720)
    cos_w = np.cos(np.deg2rad(lat_025))[:, None] * np.ones((1, 1440))
    valid_ssta = np.isfinite(ssta_025)
    global_rt_ssta = float(np.sum(ssta_025[valid_ssta] * cos_w[valid_ssta]) / np.sum(cos_w[valid_ssta]))
    valid_sst = np.isfinite(sst_025)
    global_rt_sst = float(np.sum(sst_025[valid_sst] * cos_w[valid_sst]) / np.sum(cos_w[valid_sst]))

    # Live Open-Meteo Solar/UV/Cloud & Marine SST for all 214 coral reef stations
    print("   Querying Open-Meteo live W/m^2, UV Index, clouds & SST for 214 coral stations...")
    st_lats = [s["lat"] for s in stations]
    st_lons = [s["lon"] for s in stations]
    om_solar = batch_open_meteo(
        st_lats, st_lons, OPEN_METEO_FORECAST,
        "shortwave_radiation,uv_index,cloud_cover,direct_radiation",
        batch_size=80,
    )
    om_marine = batch_open_meteo(
        st_lats, st_lons, OPEN_METEO_MARINE,
        "sea_surface_temperature",
        batch_size=80,
    )

    rt_stations = {}
    om_time_str = None
    for idx, s in enumerate(stations):
        c_sol = (om_solar[idx].get("current") or {}) if idx < len(om_solar) else {}
        c_mar = (om_marine[idx].get("current") or {}) if idx < len(om_marine) else {}
        if not om_time_str and c_sol.get("time"):
            om_time_str = c_sol["time"]

        sat_sst = sample_5km(sst_5k, s["lat"], s["lon"])
        sat_ssta = sample_5km(ssta_5k, s["lat"], s["lon"])
        sat_dhw = sample_5km(dhw_5k, s["lat"], s["lon"], take_max=True)

        rt_stations[str(s["id"])] = {
            "sat_sst": round(sat_sst, 2) if sat_sst is not None else None,
            "sat_ssta": round(sat_ssta, 2) if sat_ssta is not None else None,
            "sat_dhw": round(sat_dhw, 2) if sat_dhw is not None else 0.0,
            "live_sst": c_mar.get("sea_surface_temperature"),
            "live_wm2": c_sol.get("shortwave_radiation"),
            "live_direct_wm2": c_sol.get("direct_radiation"),
            "live_uv": c_sol.get("uv_index"),
            "live_cloud": c_sol.get("cloud_cover"),
        }

    # Live Open-Meteo Global Cloud Cover Grid (12 lat x 24 lon = 288 points -> 3 fast batch calls)
    # Used in WebGL to modulate real-time analytical solar irradiance (W/m^2) & UV Index by real live clouds!
    print("   Querying Open-Meteo live global cloud field (12x24 grid) for real-time solar W/m^2 & UV...")
    g_lats = np.linspace(78.0, -78.0, 12)
    g_lons = np.linspace(-172.5, 172.5, 24)
    gl_la, gl_lo = np.meshgrid(g_lats, g_lons, indexing="ij")
    om_clouds = batch_open_meteo(
        gl_la.ravel().tolist(),
        gl_lo.ravel().tolist(),
        OPEN_METEO_FORECAST,
        "cloud_cover,shortwave_radiation,uv_index",
        batch_size=96,
    )
    cloud_grid = np.zeros(len(om_clouds), dtype=np.uint8)
    live_wm2_grid = np.zeros(len(om_clouds), dtype=np.uint8)
    live_uv_grid = np.zeros(len(om_clouds), dtype=np.uint8)
    for k, rec in enumerate(om_clouds):
        cur = rec.get("current") or {}
        cc = cur.get("cloud_cover")
        sw = cur.get("shortwave_radiation")
        uv = cur.get("uv_index")
        cloud_grid[k] = int(np.clip(round(cc if cc is not None else 35.0), 0, 100))
        live_wm2_grid[k] = int(np.clip(round((sw if sw is not None else 0.0) / 5.0), 0, 255))
        live_uv_grid[k] = int(np.clip(round((uv if uv is not None else 0.0) * 15.0), 0, 255))

    cloud_grid.tofile(PROC_DIR / "rt_cloud_grid.bin")
    live_wm2_grid.tofile(PROC_DIR / "rt_live_wm2_grid.bin")
    live_uv_grid.tofile(PROC_DIR / "rt_live_uv_grid.bin")

    fetched_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rt_meta = {
        "satellite_date": sat_date,
        "fetched_utc": fetched_utc,
        "open_meteo_time_utc": om_time_str or fetched_utc,
        "grid_n_lat": 720,
        "grid_n_lon": 1440,
        "cloud_n_lat": 12,
        "cloud_n_lon": 24,
        "sst_scale": 0.16,
        "sst_offset": 15.0,
        "ssta_scale": 0.05,
        "dhw_scale": 0.1,
        "global_sst": round(global_rt_sst, 2),
        "global_ssta": round(global_rt_ssta, 2),
        "reef_sst": round(reef_sst_sum / max(reef_w_sum, 1.0), 2),
        "reef_ssta": round(reef_ssta_sum / max(reef_w_sum, 1.0), 2),
        "reef_bleach_alert1_pct": round(100.0 * bleach_w_sum / max(reef_w_sum, 1.0), 1),
        "reef_bleach_alert2_pct": round(100.0 * severe_w_sum / max(reef_w_sum, 1.0), 1),
    }

    with open(PROC_DIR / "realtime_meta.json", "w", encoding="utf-8") as f:
        json.dump(rt_meta, f)
    with open(PROC_DIR / "rt_stations.json", "w", encoding="utf-8") as f:
        json.dump(rt_stations, f)

    print(f"   Real-Time Satellite Summary ({sat_date} / Live {rt_meta['open_meteo_time_utc']}):")
    print(f"     Global Ocean Live SSTA : {rt_meta['global_ssta']:+.2f} °C (mean {rt_meta['global_sst']:.2f} °C)")
    print(f"     Coral Reefs Live SST   : {rt_meta['reef_sst']:.2f} °C ({rt_meta['reef_ssta']:+.2f} °C vs 1985-1993)")
    print(f"     Coral Area Live Alert1+: {rt_meta['reef_bleach_alert1_pct']:.1f}% (Alert2+: {rt_meta['reef_bleach_alert2_pct']:.1f}%)")
    return rt_meta


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--realtime-only", action="store_true", help="Only refresh live satellite + Open-Meteo data")
    parser.add_argument("--force", action="store_true", help="Force redownload")
    args = parser.parse_args()

    if not args.realtime_only:
        build_historical_solar()
    build_realtime_snapshot(force=args.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
