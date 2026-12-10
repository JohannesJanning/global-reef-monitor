"""Process downloaded Copernicus ECMWF ERA5 (0.25 deg, 1940-2026) SST & Solar Radiation (ssrd)
into fast-streaming WebGL globe binary grids:
  - data/processed/era5_meta.json
  - data/processed/era5_anom_grid.bin   (Int8,   nYears x 360 x 720, 0.5 deg SST anom vs 1854-1900)
  - data/processed/era5_abs_grid.bin    (Int8,   nYears x 360 x 720, 0.5 deg Absolute SST)
  - data/processed/era5_dhw_grid.bin    (Uint8,  nYears x 360 x 720, 0.5 deg Annual Peak DHW_eq)
  - data/processed/era5_solar_grid.bin  (Uint8,  nYears x 360 x 720, 0.5 deg Annual Solar W/m^2)
  - data/processed/era5_cumul_025.bin   (Uint16, 720 x 1440, FULL 0.25 deg 1940-2026 Accumulated MWh/m^2)
  - Updates data/processed/solar_stations.json with exact 0.25 deg ERA5 1940-2026 solar metrics.
"""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import sys
import warnings
import zipfile

import netCDF4
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
import xarray as xr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
ERA5_DIR = RAW_DIR / "era5"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)

DHM_TO_DHW = 4.345


def compute_ersst_baseline_offset_05deg() -> np.ndarray:
    """ERSSTv5 (1951-1980 mean minus 1854-1900 mean) interpolated to 0.5-deg (360x720)
    so ERA5 anomalies align seamlessly with the 1854-1900 pre-industrial baseline."""
    ds = xr.open_dataset(RAW_DIR / "sst.mnmean.nc")
    sst_raw = ds["sst"].values.astype(np.float32)
    lats = ds["lat"].values.astype(np.float64)
    lons_raw = ds["lon"].values.astype(np.float64)
    times = pd.to_datetime(ds["time"].values)
    ds.close()

    lons_s = np.where(lons_raw >= 180.0, lons_raw - 360.0, lons_raw)
    ord_lon = np.argsort(lons_s)
    lons = lons_s[ord_lon]
    sst = np.where((sst_raw[:, :, ord_lon] < -5) | (sst_raw[:, :, ord_lon] > 45), np.nan, sst_raw[:, :, ord_lon])
    yrs = times.year.values

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        m_pre = np.nanmean(sst[(yrs >= 1854) & (yrs <= 1900)], axis=0)
        m_5180 = np.nanmean(sst[(yrs >= 1951) & (yrs <= 1980)], axis=0)
        diff = m_5180 - m_pre

    global_shift = float(np.nanmean(diff))
    diff_filled = np.where(np.isfinite(diff), diff, global_shift)
    lat_asc = lats[::-1]
    diff_asc = diff_filled[::-1, :]
    lons_ext = np.concatenate([[lons[-1] - 360.0], lons, [lons[0] + 360.0]])
    diff_ext = np.concatenate([diff_asc[:, -1:], diff_asc, diff_asc[:, :1]], axis=1)

    interp = RegularGridInterpolator((lat_asc, lons_ext), diff_ext, bounds_error=False, fill_value=global_shift)
    tgt_lats = np.linspace(89.75, -89.75, 360)
    tgt_lons = np.linspace(-179.75, 179.75, 720)
    gl, go = np.meshgrid(tgt_lats, tgt_lons, indexing="ij")
    return interp(np.column_stack([gl.ravel(), go.ravel()])).reshape(360, 720).astype(np.float32)


def extract_and_read_archive(
    archive_path: Path,
    st_lat_idx: np.ndarray,
    st_lon_idx: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Read an ERA5 archive in fast vectorized 48-month netCDF4 blocks (~20s for 1940-2026)."""
    extract_dir = archive_path.with_suffix(".tmp_extract")
    need_extract = True
    if extract_dir.exists() and len(list(extract_dir.glob("*.nc"))) >= 2:
        need_extract = False

    try:
        if zipfile.is_zipfile(archive_path):
            if need_extract:
                extract_dir.mkdir(parents=True, exist_ok=True)
                print(f"   Unzipping {archive_path.name}...")
                with zipfile.ZipFile(archive_path) as zf:
                    zf.extractall(extract_dir)
            nc_files = sorted(extract_dir.glob("*.nc"))
        else:
            nc_files = [archive_path]

        sst_path = None
        ssrd_path = None
        for f in nc_files:
            with netCDF4.Dataset(f, "r") as ds_chk:
                if "sst" in ds_chk.variables:
                    sst_path = f
                if "ssrd" in ds_chk.variables:
                    ssrd_path = f

        if sst_path is None or ssrd_path is None:
            raise RuntimeError(f"Could not find both 'sst' and 'ssrd' in {archive_path}")

        nc_sst = netCDF4.Dataset(sst_path, "r")
        nc_ssrd = netCDF4.Dataset(ssrd_path, "r") if ssrd_path != sst_path else nc_sst

        time_var = nc_sst.variables["valid_time"] if "valid_time" in nc_sst.variables else nc_sst.variables["time"]
        t_raw = time_var[:]
        t_units = getattr(time_var, "units", "seconds since 1970-01-01")
        dt_objs = netCDF4.num2date(t_raw, units=t_units, only_use_cftime_datetimes=False)
        times = pd.to_datetime([pd.Timestamp(d.year, d.month, d.day) for d in dt_objs])
        n_t = len(times)
        print(f"   Fast block-reading {n_t} months ({times[0].strftime('%Y-%m')} to {times[-1].strftime('%Y-%m')}) at 0.25 deg...")

        sst_var = nc_sst.variables["sst"]
        ssrd_var = nc_ssrd.variables["ssrd"]

        sst_05 = np.empty((n_t, 360, 720), dtype=np.float32)
        wm2_05 = np.empty((n_t, 360, 720), dtype=np.float32)
        cumul_025_mwh = np.zeros((720, 1440), dtype=np.float64)
        st_wm2_mon = np.empty((n_t, len(st_lat_idx)), dtype=np.float32)

        block = 48
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            for t0 in range(0, n_t, block):
                t1 = min(n_t, t0 + block)
                b = t1 - t0
                print(f"     ... months {t0 + 1}-{t1}/{n_t}", flush=True)

                s_blk = np.ma.filled(sst_var[t0:t1, :720, :], np.nan).astype(np.float32) - 273.15
                s_roll = np.roll(s_blk, 720, axis=2)
                sst_05[t0:t1] = np.nanmean(s_roll.reshape(b, 360, 2, 720, 2), axis=(2, 4))

                r_blk = np.ma.filled(ssrd_var[t0:t1, :720, :], np.nan).astype(np.float32) / 86400.0
                r_roll = np.clip(np.roll(r_blk, 720, axis=2), 0.0, 450.0)
                wm2_05[t0:t1] = np.nanmean(r_roll.reshape(b, 360, 2, 720, 2), axis=(2, 4))
                cumul_025_mwh += np.nansum(r_roll, axis=0) * (8.766 / 12.0) / 1000.0
                st_wm2_mon[t0:t1] = r_roll[:, st_lat_idx, st_lon_idx]

        nc_sst.close()
        if nc_ssrd is not nc_sst:
            nc_ssrd.close()
        return times.values, sst_05, wm2_05, cumul_025_mwh, st_wm2_mon
    finally:
        if extract_dir.exists():
            shutil.rmtree(extract_dir)


def main() -> int:
    # Find downloaded ERA5 archive(s) in data/raw/era5/
    candidates = sorted(
        p for p in ERA5_DIR.iterdir()
        if p.is_file() and p.suffix in (".nc", ".zip") and p.stat().st_size > 1_000_000 and "test" not in p.name
    )
    if not candidates:
        print(f"No downloaded ERA5 archives found in {ERA5_DIR}")
        return 1

    with open(PROC_DIR / "stations.json", encoding="utf-8") as f:
        stations = json.load(f)

    st_lat_idx = np.array([int(np.clip(round((90.0 - s["lat"]) / 0.25), 0, 719)) for s in stations])
    st_lon_idx = np.array([int(np.clip(round((s["lon"] + 180.0) / 0.25), 0, 1439)) for s in stations])

    all_t, all_s, all_w, all_st = [], [], [], []
    cumul_025_mwh = np.zeros((720, 1440), dtype=np.float64)
    for p in candidates:
        print(f"Processing {p.name} ({p.stat().st_size / 1e6:.1f} MB)...")
        t_a, s_a, w_a, c_a, st_a = extract_and_read_archive(p, st_lat_idx, st_lon_idx)
        all_t.append(t_a)
        all_s.append(s_a)
        all_w.append(w_a)
        all_st.append(st_a)
        cumul_025_mwh += c_a

    times = pd.to_datetime(np.concatenate(all_t))
    sst_m = np.concatenate(all_s, axis=0)
    wm2_m = np.concatenate(all_w, axis=0)
    st_wm2_m = np.concatenate(all_st, axis=0)

    order = np.argsort(times.values)
    times = times[order]
    sst_m = sst_m[order]
    wm2_m = wm2_m[order]
    st_wm2_m = st_wm2_m[order]

    years_m = times.year.values
    months_m = times.month.values
    u_years = np.unique(years_m)
    n_years = len(u_years)
    last_month = times[-1].strftime("%Y-%m")
    print(f"Combined ERA5: {len(times)} months ({times[0].strftime('%Y-%m')} to {last_month}), {n_years} years")

    preind_shift = compute_ersst_baseline_offset_05deg()
    clim_mask = (years_m >= 1951) & (years_m <= 1980)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        clim_sst_m = np.full((12, 360, 720), np.nan, dtype=np.float32)
        clim_wm2_m = np.full((12, 360, 720), np.nan, dtype=np.float32)
        for m in range(1, 13):
            sel = clim_mask & (months_m == m)
            clim_sst_m[m - 1] = np.nanmean(sst_m[sel], axis=0)
            clim_wm2_m[m - 1] = np.nanmean(wm2_m[sel], axis=0)

        clim_sst_ann = np.nanmean(clim_sst_m, axis=0)
        clim_wm2_ann = np.nanmean(clim_wm2_m, axis=0)
        mmm_era5 = np.nanmax(clim_sst_m, axis=0) - preind_shift
        valid_ocean = np.isfinite(clim_sst_ann)

        anom_m = (sst_m - clim_sst_m[months_m - 1]) + preind_shift[None, :, :]
        hs_m = sst_m - mmm_era5[None, :, :]
        hs_bleach = np.where(hs_m >= 1.0, hs_m, 0.0).astype(np.float32)
        hs_csum = np.cumsum(hs_bleach, axis=0)
        dhm3 = np.empty_like(hs_bleach)
        dhm3[0] = hs_bleach[0]
        dhm3[1] = hs_bleach[0] + hs_bleach[1]
        dhm3[2:] = hs_csum[2:] - np.concatenate([np.zeros((1, 360, 720), dtype=np.float32), hs_csum[:-3]], axis=0)
        dhw_m = dhm3 * DHM_TO_DHW

        ann_anom = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_abs = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_dhw = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_wm2 = np.full((n_years, 360, 720), np.nan, dtype=np.float32)

        for yi, y in enumerate(u_years):
            ym = years_m == y
            a_mean = np.nanmean(anom_m[ym], axis=0)
            ann_anom[yi] = a_mean
            ann_abs[yi] = (clim_sst_ann - preind_shift) + a_mean
            ann_dhw[yi] = np.nanmax(dhw_m[ym], axis=0)
            w_anom = np.nanmean(wm2_m[ym] - clim_wm2_m[months_m[ym] - 1], axis=0)
            ann_wm2[yi] = np.clip(clim_wm2_ann + w_anom, 0.0, 380.0)

    print("Exporting fast-streaming ERA5 binary grids...")
    np.where(valid_ocean[None, :, :], np.clip(np.rint(ann_anom / 0.05), -127, 127), -128).astype(np.int8).tofile(
        PROC_DIR / "era5_anom_grid.bin"
    )
    np.where(valid_ocean[None, :, :], np.clip(np.rint((ann_abs - 15.0) / 0.16), -127, 127), -128).astype(np.int8).tofile(
        PROC_DIR / "era5_abs_grid.bin"
    )
    np.where(valid_ocean[None, :, :], np.clip(np.rint(ann_dhw * 10.0), 0, 254), 255).astype(np.uint8).tofile(
        PROC_DIR / "era5_dhw_grid.bin"
    )
    np.clip(np.rint(ann_wm2 / 1.5), 0, 255).astype(np.uint8).tofile(
        PROC_DIR / "era5_solar_grid.bin"
    )
    np.clip(np.rint(cumul_025_mwh * 10.0), 0, 65535).astype(np.uint16).tofile(
        PROC_DIR / "era5_cumul_025.bin"
    )

    # Upgrade solar_stations.json with exact 0.25-deg ERA5 1940-2026 solar metrics!
    clim_st_m = np.array([np.nanmean(st_wm2_m[clim_mask & (months_m == m)], axis=0) for m in range(1, 13)])
    clim_st_ann = np.nanmean(clim_st_m, axis=0)
    st_ann_wm2 = np.zeros((n_years, len(stations)), dtype=np.float32)
    for yi, y in enumerate(u_years):
        ym = years_m == y
        st_ann_wm2[yi] = np.clip(clim_st_ann + np.nanmean(st_wm2_m[ym] - clim_st_m[months_m[ym] - 1], axis=0), 0.0, 400.0)

    solar_stations = {}
    for idx, s in enumerate(stations):
        ts = st_ann_wm2[:, idx]
        cumul_mwh = float(np.sum(ts * 0.008766))
        cumul_10y = float(np.sum(ts[-10:] * 0.008766))
        mean_10y = float(np.mean(ts[-10:]))
        mean_base = float(np.mean(ts[(u_years >= 1951) & (u_years <= 1980)]))
        solar_stations[str(s["id"])] = {
            "source": "ECMWF ERA5 0.25°",
            "mean_wm2_10y": round(mean_10y, 1),
            "delta_wm2_vs_1951_80": round(mean_10y - mean_base, 1),
            "cumul_mwh_1948_2026": round(cumul_mwh, 1),
            "cumul_mwh_10y": round(cumul_10y, 1),
            "est_peak_uv": round(float(np.clip(mean_10y / 21.5, 4.0, 13.5)), 1),
            "ann_wm2": [round(float(v), 1) for v in ts],
        }
    with open(PROC_DIR / "solar_stations.json", "w", encoding="utf-8") as f:
        json.dump(solar_stations, f)

    era5_meta = {
        "source": "ECMWF ERA5 Reanalysis (Copernicus CDS)",
        "start_year": int(u_years[0]),
        "end_year": int(u_years[-1]),
        "last_month": last_month,
        "years": [int(y) for y in u_years],
        "grid_n_lat": 360,
        "grid_n_lon": 720,
        "cumul_n_lat": 720,
        "cumul_n_lon": 1440,
        "anom_scale": 0.05,
        "abs_scale": 0.16,
        "abs_offset": 15.0,
        "dhw_scale": 0.1,
        "solar_scale": 1.5,
        "cumul_scale": 0.1,
    }
    with open(PROC_DIR / "era5_meta.json", "w", encoding="utf-8") as f:
        json.dump(era5_meta, f)

    print(f"ERA5 grids ready! ({u_years[0]}-{last_month}: 0.5 deg series + 0.25 deg accumulated solar)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
