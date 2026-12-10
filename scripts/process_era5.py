"""Process downloaded Copernicus ECMWF ERA5 (0.25 deg, 1940-2026) SST & Solar Radiation (ssrd)
into fast-streaming WebGL globe binary grids:
  - data/processed/era5_meta.json
  - data/processed/era5_anom_grid.bin   (Int8,   nYears x 360 x 720, 0.5 deg SST anom vs 1850-1900)
  - data/processed/era5_abs_grid.bin    (Int8,   nYears x 360 x 720, 0.5 deg Absolute SST)
  - data/processed/era5_dhw_grid.bin    (Uint8,  nYears x 360 x 720, 0.5 deg Annual Peak DHW:
                                         1940-2002 calibrated DHM proxy; 2003-2026 official NOAA CRW 5km nanmax)
  - data/processed/era5_solar_grid.bin  (Uint8,  nYears x 360 x 720, 0.5 deg Annual Solar W/m^2)
  - data/processed/era5_cumul_025.bin   (Uint16, 720 x 1440, FULL 0.25 deg exact calendar-day MWh/m^2)
  - data/processed/solar_stations.json  (per-station 0.25 deg ERA5 1940-2026 solar metrics, exact calendar days)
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
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.geo_utils import DHW_MISSING_U8, SSTA_MISSING_I8, SST_MISSING_I8
from scripts.risk_model import (
    DEFAULT_DHM_TO_DHW,
    PREINDUSTRIAL_END,
    PREINDUSTRIAL_START,
    compute_crw_reference_mmm,
    compute_cumulative_solar_mwh,
    compute_monthly_dhm_proxy,
    compute_monthly_solar_mwh,
)

RAW_DIR = PROJECT_ROOT / "data" / "raw"
ERA5_DIR = RAW_DIR / "era5"
CRW_ANNUAL_DIR = RAW_DIR / "crw_annual"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)

# Exact 0.5-deg block centers resulting from 2x2 averaging of ERA5 native 0.25-deg rows [90..-89.75]
# and rolled longitudes [-180..179.75]
ERA5_05_LAT_NORTH = 89.875
ERA5_05_LAT_SOUTH = -89.625
ERA5_05_LON_WEST = -179.875
ERA5_05_LON_EAST = 179.625
CRW_OFFICIAL_START_YEAR = 2003


def compute_ersst_baseline_offset_05deg() -> np.ndarray:
    """Compute 12-month ERSSTv6 climatological shift (1951-1980 minus 1850-1900)
    interpolated to exact ERA5 0.5-deg pixel centers (12, 360, 720).

    Using month-by-month shifts (rather than an annual-mean scalar shift)
    preserves seasonal warming differences between 1850-1900 and 1951-1980.
    """
    ds = xr.open_dataset(RAW_DIR / "ersst_v6_sst.mnmean.nc")
    sst_raw = ds["sst"].values.astype(np.float32)
    lats = ds["lat"].values.astype(np.float64)
    lons_raw = ds["lon"].values.astype(np.float64)
    times = pd.to_datetime(ds["time"].values)
    ds.close()

    lons_s = np.where(lons_raw >= 180.0, lons_raw - 360.0, lons_raw)
    ord_lon = np.argsort(lons_s)
    lons = lons_s[ord_lon]
    sst = np.where(
        (sst_raw[:, :, ord_lon] < -5.0) | (sst_raw[:, :, ord_lon] > 45.0),
        np.nan,
        sst_raw[:, :, ord_lon],
    )
    yrs = times.year.values
    mons = times.month.values

    lat_asc = lats[::-1]
    lons_ext = np.concatenate([[lons[-1] - 360.0], lons, [lons[0] + 360.0]])
    tgt_lats = np.linspace(ERA5_05_LAT_NORTH, ERA5_05_LAT_SOUTH, 360)
    tgt_lons = np.linspace(ERA5_05_LON_WEST, ERA5_05_LON_EAST, 720)
    gl, go = np.meshgrid(tgt_lats, tgt_lons, indexing="ij")
    pts = np.column_stack([gl.ravel(), go.ravel()])

    shifts_12 = np.empty((12, 360, 720), dtype=np.float32)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        pre_mask = (yrs >= PREINDUSTRIAL_START) & (yrs <= PREINDUSTRIAL_END)
        ref_mask = (yrs >= 1951) & (yrs <= 1980)
        for m in range(1, 13):
            m_pre = np.nanmean(sst[pre_mask & (mons == m)], axis=0)
            m_5180 = np.nanmean(sst[ref_mask & (mons == m)], axis=0)
            diff = m_5180 - m_pre
            global_shift = float(np.nanmean(diff))
            diff_filled = np.where(np.isfinite(diff), diff, global_shift)
            diff_asc = diff_filled[::-1, :]
            diff_ext = np.concatenate([diff_asc[:, -1:], diff_asc, diff_asc[:, :1]], axis=1)
            interp = RegularGridInterpolator(
                (lat_asc, lons_ext), diff_ext, bounds_error=False, fill_value=global_shift
            )
            shifts_12[m - 1] = interp(pts).reshape(360, 720).astype(np.float32)

    return shifts_12


def downsample_crw_5km_to_era5_05deg(arr_5km: np.ndarray) -> np.ndarray:
    """Downsample official NOAA CRW 5 km (3600x7200) DHW grid to ERA5 0.5-deg (360x720) via nanmax.

    Aligns 5 km centers (89.975..-89.975, -179.975..179.975) within 0.025 deg of
    ERA5 0.5-deg block centers (89.875..-89.625, -179.875..179.625) by wrapping
    2 columns east and padding 2 rows at the North Pole.
    """
    rolled = np.roll(arr_5km, 2, axis=1)
    padded = np.vstack([np.full((2, rolled.shape[1]), np.nan, dtype=np.float32), rolled[:-2, :]])
    blocks = padded.reshape(360, 10, 720, 10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        out = np.nanmax(blocks, axis=(1, 3)).astype(np.float32)
    return out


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
        years_t = times.year.values
        months_t = times.month.values
        print(
            f"   Fast block-reading {n_t} months ({times[0].strftime('%Y-%m')} to "
            f"{times[-1].strftime('%Y-%m')}) at 0.25 deg..."
        )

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

                # Exact calendar-day integration (handles leap years and partial 2026!)
                blk_cumul = compute_cumulative_solar_mwh(r_roll, years_t[t0:t1], months_t[t0:t1])
                cumul_025_mwh += np.where(np.isfinite(blk_cumul), blk_cumul, 0.0)

                st_wm2_mon[t0:t1] = r_roll[:, st_lat_idx, st_lon_idx]

        nc_sst.close()
        if nc_ssrd is not nc_sst:
            nc_ssrd.close()
        return times.values, sst_05, wm2_05, cumul_025_mwh, st_wm2_mon
    finally:
        if extract_dir.exists():
            shutil.rmtree(extract_dir)


def main() -> int:
    candidates = sorted(
        p for p in ERA5_DIR.iterdir()
        if p.is_file() and p.suffix in (".nc", ".zip") and p.stat().st_size > 1_000_000 and "test" not in p.name
    )
    if not candidates:
        print(f"No downloaded ERA5 archives found in {ERA5_DIR}")
        return 1

    with open(PROC_DIR / "stations.json", encoding="utf-8") as f:
        stations = json.load(f)

    # Read calibrated DHM -> DHW slope from meta.json so ERA5 1940-2002 proxy aligns with ERSSTv6
    cal_slope = float(DEFAULT_DHM_TO_DHW)
    meta_path = PROC_DIR / "meta.json"
    if meta_path.exists():
        with open(meta_path, encoding="utf-8") as f:
            meta_info = json.load(f)
        if meta_info.get("dhw_calibration_slope") is not None:
            cal_slope = float(meta_info["dhw_calibration_slope"])

    st_lat_idx = np.array([int(np.clip(round((90.0 - s["lat"]) / 0.25), 0, 719)) for s in stations])
    st_lon_idx = np.array([int(round((s["lon"] + 180.0) / 0.25)) % 1440 for s in stations])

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

    # 12-month ERSSTv6 (1951-1980 minus 1850-1900) climatological shifts aligned to 89.875 / -179.875
    print("Computing 12-month ERSSTv6 pre-industrial shift (1951-1980 vs 1850-1900)...")
    preind_shift_12 = compute_ersst_baseline_offset_05deg()  # (12, 360, 720)
    preind_shift_ann = np.mean(preind_shift_12, axis=0)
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
        valid_ocean = np.isfinite(clim_sst_ann)

        # Monthly anomalies relative to 1850-1900 via 12-month ERSSTv6 shift
        anom_m = (sst_m - clim_sst_m[months_m - 1]) + preind_shift_12[months_m - 1]

        # Pre-2003 DHW proxy using NOAA CRW reference MMM (1985-1990 + 1993, excluding Pinatubo)
        print(f"Computing ERA5 1940-2002 calibrated DHM proxy (slope={cal_slope:.4f})...")
        crw_ref_era5 = compute_crw_reference_mmm(sst_m, years_m, months_m)
        mmm_crw_era5 = crw_ref_era5["mmm"].astype(np.float32)

        pre_2003_years = u_years[u_years < CRW_OFFICIAL_START_YEAR]
        pre_mask_m = years_m < CRW_OFFICIAL_START_YEAR
        dhm_res = compute_monthly_dhm_proxy(
            sst_m[pre_mask_m],
            years_m[pre_mask_m],
            pre_2003_years,
            mmm_crw_era5,
            scale_to_dhw=cal_slope,
        )

        ann_anom = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_abs = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_dhw = np.full((n_years, 360, 720), np.nan, dtype=np.float32)
        ann_wm2 = np.full((n_years, 360, 720), np.nan, dtype=np.float32)

        for yi, y in enumerate(u_years):
            ym = years_m == y
            a_mean = np.nanmean(anom_m[ym], axis=0)
            ann_anom[yi] = a_mean
            ann_abs[yi] = (clim_sst_ann - preind_shift_ann) + a_mean
            w_anom = np.nanmean(wm2_m[ym] - clim_wm2_m[months_m[ym] - 1], axis=0)
            ann_wm2[yi] = np.clip(clim_wm2_ann + w_anom, 0.0, 380.0)

        # Populate 1940-2002 DHW from calibrated ERA5 monthly DHM proxy
        for pi, y in enumerate(pre_2003_years):
            yi = int(np.where(u_years == y)[0][0])
            ann_dhw[yi] = dhm_res["peak_dhw_proxy"][pi]

    # Populate 2003-2026 DHW directly from official NOAA CRW 5 km ct5km_dhw-max (0.5 deg nanmax)
    print("Overlaying 2003-2026 official NOAA CRW 5 km ct5km_dhw-max (0.5 deg nanmax)...")
    crw_years_loaded = 0
    for yi, y in enumerate(u_years):
        if y < CRW_OFFICIAL_START_YEAR:
            continue
        p_full = CRW_ANNUAL_DIR / f"ct5km_dhw-max_v3.1_{int(y)}.nc"
        p_ytd = CRW_ANNUAL_DIR / f"ct5km_dhw-max_v3.1_{int(y)}_ytd.nc"
        nc_path = p_full if p_full.exists() else (p_ytd if p_ytd.exists() else None)
        if nc_path is None:
            print(f"   [warn] Missing CRW annual file for {int(y)}; leaving missing (255)")
            continue
        with netCDF4.Dataset(nc_path, "r") as nc:
            dhw_5km = np.ma.filled(nc.variables["degree_heating_week"][0], np.nan).astype(np.float32)
        ann_dhw[yi] = downsample_crw_5km_to_era5_05deg(dhw_5km)
        crw_years_loaded += 1
    print(f"   Loaded {crw_years_loaded} official NOAA CRW annual 5 km DHW grids onto 0.5 deg ERA5 grid")

    print("Exporting fast-streaming ERA5 binary grids...")
    np.where(
        valid_ocean[None, :, :] & np.isfinite(ann_anom),
        np.clip(np.rint(ann_anom / 0.05), -127, 127),
        SSTA_MISSING_I8,
    ).astype(np.int8).tofile(PROC_DIR / "era5_anom_grid.bin")

    np.where(
        valid_ocean[None, :, :] & np.isfinite(ann_abs),
        np.clip(np.rint((ann_abs - 15.0) / 0.16), -127, 127),
        SST_MISSING_I8,
    ).astype(np.int8).tofile(PROC_DIR / "era5_abs_grid.bin")

    np.where(
        np.isfinite(ann_dhw),
        np.clip(np.rint(ann_dhw * 10.0), 0, 254),
        DHW_MISSING_U8,
    ).astype(np.uint8).tofile(PROC_DIR / "era5_dhw_grid.bin")

    np.clip(np.rint(ann_wm2 / 1.5), 0, 255).astype(np.uint8).tofile(
        PROC_DIR / "era5_solar_grid.bin"
    )
    np.clip(np.rint(cumul_025_mwh * 10.0), 0, 65535).astype(np.uint16).tofile(
        PROC_DIR / "era5_cumul_025.bin"
    )

    # Compute exact calendar-day station solar metrics at native 0.25 deg ERA5
    clim_st_m = np.array([np.nanmean(st_wm2_m[clim_mask & (months_m == m)], axis=0) for m in range(1, 13)])
    clim_st_ann = np.nanmean(clim_st_m, axis=0)
    st_ann_wm2 = np.zeros((n_years, len(stations)), dtype=np.float32)
    for yi, y in enumerate(u_years):
        ym = years_m == y
        st_ann_wm2[yi] = np.clip(
            clim_st_ann + np.nanmean(st_wm2_m[ym] - clim_st_m[months_m[ym] - 1], axis=0),
            0.0,
            400.0,
        )

    # Exact calendar-day cumulative solar energy per station (total 1940-2026-11 and recent 10y)
    st_cumul_total = compute_cumulative_solar_mwh(st_wm2_m, years_m, months_m)
    recent_10y_start = int(u_years[-1]) - 9
    rec_mask_m = years_m >= recent_10y_start
    st_cumul_10y = compute_cumulative_solar_mwh(st_wm2_m[rec_mask_m], years_m[rec_mask_m], months_m[rec_mask_m])

    # Exact monthly MWh for sanity check on partial 2026
    _ = compute_monthly_solar_mwh(st_wm2_m[years_m == int(u_years[-1])], years_m[years_m == int(u_years[-1])], months_m[years_m == int(u_years[-1])])

    solar_stations: dict[str, dict] = {}
    for idx, s in enumerate(stations):
        ts = st_ann_wm2[:, idx]
        mean_10y = float(np.mean(ts[-10:]))
        mean_base = float(np.mean(ts[(u_years >= 1951) & (u_years <= 1980)]))
        solar_stations[str(s["id"])] = {
            "source": "ECMWF ERA5 0.25°",
            "start_year": int(u_years[0]),
            "end_year": int(u_years[-1]),
            "last_month": last_month,
            "mean_wm2_10y": round(mean_10y, 1),
            "delta_wm2_vs_1951_80": round(mean_10y - mean_base, 1),
            "cumul_mwh": round(float(st_cumul_total[idx]), 1),
            "cumul_mwh_10y": round(float(st_cumul_10y[idx]), 1),
            "ann_wm2": [round(float(v), 1) for v in ts],
        }
    with open(PROC_DIR / "solar_stations.json", "w", encoding="utf-8") as f:
        json.dump(solar_stations, f)

    era5_meta = {
        "source": "ECMWF ERA5 Reanalysis (Copernicus CDS) + Official NOAA CRW 5 km DHW (2003-2026)",
        "start_year": int(u_years[0]),
        "end_year": int(u_years[-1]),
        "last_month": last_month,
        "years": [int(y) for y in u_years],
        "baseline_period": f"{PREINDUSTRIAL_START}-{PREINDUSTRIAL_END}",
        "baseline_shift_method": "ERSSTv6 12-month climatology shift (1951-1980 minus 1850-1900)",
        "dhw_official_start_year": CRW_OFFICIAL_START_YEAR,
        "dhw_proxy_years": f"{int(u_years[0])}-{CRW_OFFICIAL_START_YEAR - 1}",
        "dhw_calibration_slope": round(cal_slope, 4),
        "grid_n_lat": 360,
        "grid_n_lon": 720,
        "lat_north": ERA5_05_LAT_NORTH,
        "lat_south": ERA5_05_LAT_SOUTH,
        "lon_west": ERA5_05_LON_WEST,
        "lon_east": ERA5_05_LON_EAST,
        "lat_step": -0.5,
        "lon_step": 0.5,
        "cumul_n_lat": 720,
        "cumul_n_lon": 1440,
        "cumul_lat_north": 90.0,
        "cumul_lon_west": -180.0,
        "cumul_integration": "exact_gregorian_calendar_days",
        "anom_scale": 0.05,
        "anom_missing_sentinel": SSTA_MISSING_I8,
        "abs_scale": 0.16,
        "abs_offset": 15.0,
        "abs_missing_sentinel": SST_MISSING_I8,
        "dhw_scale": 0.1,
        "dhw_missing_sentinel": DHW_MISSING_U8,
        "solar_scale": 1.5,
        "cumul_scale": 0.1,
    }
    with open(PROC_DIR / "era5_meta.json", "w", encoding="utf-8") as f:
        json.dump(era5_meta, f)

    print(
        f"ERA5 grids ready! ({u_years[0]}-{last_month}: 0.5 deg aligned to "
        f"({ERA5_05_LAT_NORTH}, {ERA5_05_LON_WEST}) + 0.25 deg exact calendar-day solar + "
        f"2003-2026 official CRW 5km DHW)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
