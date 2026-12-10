"""Fetch & process Real-Time Satellite SST/DHW (NOAA CRW 5 km), NOAA CRW Regional
Virtual Stations (90th-percentile official metrics), Copernicus Climate Pulse ERA5
Daily Global SST, and Open-Meteo 24-Hour Global Hourly Cloud/Solar/UV Grids +
Station Live Conditions.

Historical solar irradiance is provided exclusively by ERA5 (`scripts/process_era5.py`);
NOAA NCEP/NCAR Reanalysis 1 (retired 17 Mar 2026) has been completely removed.

Outputs into data/processed/ (published atomically via *.tmp -> os.replace):
  - realtime_meta.json      (observation dates per feed, fetched/processed UTC, feed_status, KPIs)
  - rt_sst_grid.bin         (Int8, 720 x 1440, 0.25 deg NOAA 5km CoralTemp SST, (sst-15)/0.16, -128=missing)
  - rt_ssta_grid.bin        (Int8, 720 x 1440, 0.25 deg NOAA 5km SST Anomaly, ssta/0.05, -128=missing)
  - rt_dhw_grid.bin         (Uint8, 720 x 1440, 0.25 deg NOAA 5km DHW 5x5 block max, dhw*10, 255=missing)
  - rt_reef_dhw.bin         (Uint8, n_reefs, 5km NOAA DHW * 10 for all reefs, 255=missing)
  - rt_reef_sampling.bin    (Uint8, n_reefs, 0=exact 5km, 1..15=coastal neighbor dist_km, 255=missing)
  - rt_hourly_cloud.bin     (Uint8, 24 x 18 x 36, Open-Meteo 24h cloud cover 0..100%, 255=missing)
  - rt_hourly_wm2.bin       (Uint8, 24 x 18 x 36, Open-Meteo 24h shortwave W/m^2 / 5.0, 255=missing)
  - rt_hourly_uv.bin        (Uint8, 24 x 18 x 36, Open-Meteo 24h UV index / 0.1, 255=missing)
  - rt_cloud_grid.bin       (Uint8, 18 x 36, current-hour cloud cover slice 0..100%, 255=missing)
  - rt_stations.json        (Official NOAA CRW Regional Virtual Station 90th-pct + Open-Meteo live)
  - climate_pulse_daily.json (Copernicus Climate Pulse ERA5 daily global SST with dynamic years)
"""

from __future__ import annotations

import argparse
from datetime import date, datetime, timedelta, timezone
import json
import math
import os
import re
import struct
import sys
import time
from typing import Any, Callable
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import xarray as xr

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from geo_utils import (  # noqa: E402
    CLOUD_MISSING_U8,
    DHW_MISSING_U8,
    SSTA_MISSING_I8,
    SST_MISSING_I8,
    UV_MISSING_U8,
    WM2_MISSING_U8,
    sample_grid_5km,
)
from risk_model import (  # noqa: E402
    ALERT1_DHW_THRESHOLD,
    ALERT2_DHW_THRESHOLD,
    BAA5_LABELS,
)

RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
RT_DIR = RAW_DIR / "realtime"

CRW_BASE = "https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/v3.1_op/nc/v1.0/daily"
CRW_VS_POLYGONS_URL = "https://coralreefwatch.noaa.gov/product/vs_v3/vs_polygons.json"
CLIMATE_PULSE_SST_URL = "https://sites.ecmwf.int/data/climatepulse/data/series/era5_daily_series_sst_60S-60N_ocean.csv"
OPEN_METEO_FORECAST = "https://api.open-meteo.com/v1/forecast"
OPEN_METEO_MARINE = "https://marine-api.open-meteo.com/v1/marine"

CRW_VS_SAT_SOURCE = "NOAA CRW Official Regional Virtual Station (90th pct)"
DHW_GRID_AGGREGATION = "5x5_block_max_0.25deg"

GRID_5KM_N_LAT = 3600
GRID_5KM_N_LON = 7200
GRID_025_N_LAT = 720
GRID_025_N_LON = 1440

HOURLY_N_HOURS = 24
HOURLY_N_LAT = 18
HOURLY_N_LON = 36
HOURLY_LAT_NORTH = 80.0
HOURLY_LAT_SOUTH = -80.0
HOURLY_LON_WEST = -175.0
HOURLY_LON_EAST = 175.0
HOURLY_WM2_SCALE = 5.0
HOURLY_UV_SCALE = 0.1

SAMPLING_EXACT_U8 = 0
SAMPLING_MAX_COASTAL_KM_U8 = 15
SAMPLING_MISSING_U8 = 255

DEFAULT_MAX_STALE_DAYS = 5
ISO_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
ISO_UTC_RE = re.compile(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}(:\d{2})?Z?$")


class FeedError(RuntimeError):
    """Raised when an upstream data feed fails to download or parse."""


class PhysicalConsistencyError(ValueError):
    """Raised when incoming or encoded geophysical values fail physical bounds."""


class RealtimePipelineError(RuntimeError):
    """Raised when a realtime snapshot run fails critical or required feeds."""


# ---------------------------------------------------------------------------
# Atomic staging and writing helpers (same-directory *.tmp -> os.replace)
# ---------------------------------------------------------------------------


def _make_tmp_path(dest: Path) -> Path:
    return dest.parent / f".{dest.name}.{os.getpid()}.tmp"


def atomic_write_bytes(dest: Path, data: bytes) -> None:
    """Write bytes to a sibling *.tmp file, validate length, and atomically replace."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = _make_tmp_path(dest)
    try:
        with open(tmp, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        if tmp.stat().st_size != len(data):
            raise IOError(f"Short write to {tmp}: expected {len(data)} bytes")
        os.replace(tmp, dest)
    except Exception:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
        raise


def atomic_write_json(dest: Path, payload: Any) -> None:
    """Serialize JSON (strictly forbidding NaN/Inf), validate round-trip, and replace."""
    encoded = json.dumps(payload, allow_nan=False).encode("utf-8")
    json.loads(encoded.decode("utf-8"))
    atomic_write_bytes(dest, encoded)


class StagingTransaction:
    """Stage multiple output files to *.tmp and commit atomically via os.replace."""

    def __init__(self, target_dir: Path) -> None:
        self.target_dir = Path(target_dir)
        self.target_dir.mkdir(parents=True, exist_ok=True)
        self._staged: list[tuple[Path, Path]] = []

    def stage_bytes(self, filename: str, data: bytes) -> Path:
        dest = self.target_dir / filename
        tmp = _make_tmp_path(dest)
        with open(tmp, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        if tmp.stat().st_size != len(data):
            raise IOError(f"Short staged write for {filename}: expected {len(data)} bytes")
        self._staged.append((tmp, dest))
        return tmp

    def stage_array(self, filename: str, arr: np.ndarray, expected_shape: tuple[int, ...], expected_dtype: Any) -> Path:
        arr_np = np.asarray(arr)
        if arr_np.shape != expected_shape:
            raise ValueError(f"{filename}: expected shape {expected_shape}, got {arr_np.shape}")
        if arr_np.dtype != np.dtype(expected_dtype):
            raise ValueError(f"{filename}: expected dtype {expected_dtype}, got {arr_np.dtype}")
        raw = arr_np.tobytes()
        expected_bytes = int(np.prod(expected_shape)) * np.dtype(expected_dtype).itemsize
        if len(raw) != expected_bytes:
            raise ValueError(f"{filename}: expected {expected_bytes} bytes, got {len(raw)}")
        return self.stage_bytes(filename, raw)

    def stage_json(self, filename: str, payload: Any) -> Path:
        encoded = json.dumps(payload, allow_nan=False).encode("utf-8")
        json.loads(encoded.decode("utf-8"))
        return self.stage_bytes(filename, encoded)

    def commit(self) -> None:
        # Commit realtime_meta.json last so metadata only updates after payloads exist
        ordered = sorted(self._staged, key=lambda pair: pair[1].name == "realtime_meta.json")
        committed: set[Path] = set()
        try:
            for tmp, dest in ordered:
                os.replace(tmp, dest)
                committed.add(tmp)
        finally:
            for tmp, _ in self._staged:
                if tmp not in committed and tmp.exists():
                    try:
                        tmp.unlink()
                    except OSError:
                        pass
            self._staged.clear()

    def rollback(self) -> None:
        for tmp, _ in self._staged:
            if tmp.exists():
                try:
                    tmp.unlink()
                except OSError:
                    pass
        self._staged.clear()


# ---------------------------------------------------------------------------
# Generic parsing, freshness, and download helpers
# ---------------------------------------------------------------------------


def _utc_now(now_utc: datetime | None = None) -> datetime:
    if now_utc is None:
        return datetime.now(timezone.utc)
    if now_utc.tzinfo is None:
        return now_utc.replace(tzinfo=timezone.utc)
    return now_utc.astimezone(timezone.utc)


def _format_utc(dt: datetime) -> str:
    return _utc_now(dt).strftime("%Y-%m-%dT%H:%M:%SZ")


def _parse_iso_date(date_str: str | None) -> date | None:
    if not isinstance(date_str, str) or not ISO_DATE_RE.match(date_str.strip()):
        return None
    try:
        return date.fromisoformat(date_str.strip())
    except ValueError:
        return None


def check_date_staleness(
    date_str: str | None,
    now_utc: datetime | None = None,
    max_stale_days: int = DEFAULT_MAX_STALE_DAYS,
) -> tuple[int | None, bool]:
    """Compute observation age in days and whether it exceeds max_stale_days."""
    obs = _parse_iso_date(date_str)
    if obs is None:
        return None, False
    age_days = (_utc_now(now_utc).date() - obs).days
    return age_days, age_days > max_stale_days


def _parse_optional_float(
    val: Any,
    min_val: float | None = None,
    max_val: float | None = None,
    *,
    strict_bounds: bool = False,
    field_name: str = "value",
) -> float | None:
    """Parse a nullable numeric value, never coercing missing values to 0.0."""
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, str):
        s = val.strip()
        if not s or s.lower() in {"nan", "null", "none", "n/a", "na", "--", "-999", "-999.0", "-9999"}:
            return None
        try:
            f = float(s)
        except ValueError:
            if strict_bounds:
                raise PhysicalConsistencyError(f"{field_name}: non-numeric value {val!r}")
            return None
    else:
        try:
            f = float(val)
        except (TypeError, ValueError):
            if strict_bounds:
                raise PhysicalConsistencyError(f"{field_name}: non-numeric value {val!r}")
            return None

    if not math.isfinite(f):
        if strict_bounds:
            raise PhysicalConsistencyError(f"{field_name}: non-finite value {val!r}")
        return None
    if min_val is not None and f < min_val:
        if strict_bounds:
            raise PhysicalConsistencyError(f"{field_name}={f} below minimum {min_val}")
        return None
    if max_val is not None and f > max_val:
        if strict_bounds:
            raise PhysicalConsistencyError(f"{field_name}={f} above maximum {max_val}")
        return None
    return f


def _parse_optional_alert(val: Any) -> int | None:
    """Parse NOAA CRW BAA5 alert code (integer 0..7); return None if missing/invalid."""
    f = _parse_optional_float(val, min_val=0.0, max_val=7.0)
    if f is None:
        return None
    code = int(round(f))
    if abs(f - code) > 1e-6 or code < 0 or code > 7:
        return None
    return code


def download_file(
    url: str,
    dest: Path,
    *,
    force: bool = False,
    timeout: int = 90,
    min_bytes: int = 1,
    session: requests.Session | None = None,
) -> bool:
    """Download a file atomically via *.tmp without destroying an existing valid file."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not force and dest.exists() and dest.stat().st_size >= min_bytes:
        print(f"[skip] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)")
        return True

    tmp = _make_tmp_path(dest)
    client = session if session is not None else requests
    try:
        with client.get(url, stream=True, timeout=timeout) as resp:
            if resp.status_code != 200:
                return False
            print(f"[download] {dest.name} <- {url}")
            written = 0
            with open(tmp, "wb") as f:
                for chunk in resp.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        f.write(chunk)
                        written += len(chunk)
                f.flush()
                os.fsync(f.fileno())
        if written < min_bytes:
            tmp.unlink(missing_ok=True)
            return False
        os.replace(tmp, dest)
        print(f"[done] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)")
        return True
    except Exception as exc:
        print(f"[warn] Failed {url}: {exc}")
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
        return False


def _load_existing_json(path: Path) -> Any | None:
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Feed 1: Official NOAA CRW 5 km Daily Grids (GRM-08, GRM-15)
# ---------------------------------------------------------------------------


def fetch_latest_crw_date(
    *,
    rt_dir: Path = RT_DIR,
    force: bool = False,
    now_utc: datetime | None = None,
    max_lag_days: int = 6,
    session: requests.Session | None = None,
) -> tuple[str, Path, Path, Path]:
    """Find and download the latest available daily NOAA CRW 5km SST, SSTA, and DHW files (lag 0..6)."""
    rt_dir.mkdir(parents=True, exist_ok=True)
    ref_utc = _utc_now(now_utc)
    for lag in range(0, max_lag_days + 1):
        dt = ref_utc - timedelta(days=lag)
        ymd = dt.strftime("%Y%m%d")
        yr = dt.strftime("%Y")
        f_dhw = rt_dir / f"ct5km_dhw_v3.1_{ymd}.nc"
        f_ssta = rt_dir / f"ct5km_ssta_v3.1_{ymd}.nc"
        f_sst = rt_dir / f"coraltemp_v3.1_{ymd}.nc"

        u_dhw = f"{CRW_BASE}/dhw/{yr}/ct5km_dhw_v3.1_{ymd}.nc"
        u_ssta = f"{CRW_BASE}/ssta/{yr}/ct5km_ssta_v3.1_{ymd}.nc"
        u_sst = f"{CRW_BASE}/sst/{yr}/coraltemp_v3.1_{ymd}.nc"

        if (
            download_file(u_dhw, f_dhw, force=force, min_bytes=100, session=session)
            and download_file(u_ssta, f_ssta, force=force, min_bytes=100, session=session)
            and download_file(u_sst, f_sst, force=force, min_bytes=100, session=session)
        ):
            return dt.strftime("%Y-%m-%d"), f_sst, f_ssta, f_dhw
    raise FeedError("Could not download any recent NOAA CRW 5km daily satellite files (lag 0..6 days)")


def load_crw_5km_var(nc_path: Path, candidates: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read a 5 km NOAA CRW NetCDF variable oriented north-to-south (3600 x 7200)."""
    try:
        with xr.open_dataset(nc_path) as ds:
            if not ds.data_vars:
                raise FeedError(f"Empty NetCDF dataset: {nc_path.name}")
            vname = next((c for c in candidates if c in ds.data_vars), list(ds.data_vars)[0])
            raw = ds[vname].values
            if raw.ndim == 3:
                arr = raw[0].astype(np.float32)
            elif raw.ndim == 2:
                arr = raw.astype(np.float32)
            else:
                raise FeedError(f"Unexpected dimensions {raw.shape} in {nc_path.name}")
            lat = ds["lat"].values.astype(np.float64)
            lon = ds["lon"].values.astype(np.float64)
    except FeedError:
        raise
    except Exception as exc:
        raise FeedError(f"Malformed NOAA CRW NetCDF {nc_path.name}: {exc}") from exc

    if arr.shape != (GRID_5KM_N_LAT, GRID_5KM_N_LON):
        raise FeedError(
            f"Unexpected CRW 5km grid shape {arr.shape} in {nc_path.name}; "
            f"expected {(GRID_5KM_N_LAT, GRID_5KM_N_LON)}"
        )

    if lat[0] < lat[-1]:
        lat = lat[::-1]
        arr = arr[::-1, :]
    return arr, lat, lon


def downsample_5x(arr: np.ndarray, reducer: str = "mean") -> np.ndarray:
    """Downsample 5km (3600x7200) -> 0.25 deg (720x1440) using block nanmean or nanmax."""
    if arr.shape != (GRID_5KM_N_LAT, GRID_5KM_N_LON):
        raise ValueError(f"Expected {(GRID_5KM_N_LAT, GRID_5KM_N_LON)}, got {arr.shape}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        blocks = arr.reshape(GRID_025_N_LAT, 5, GRID_025_N_LON, 5)
        if reducer == "max":
            return np.nanmax(blocks, axis=(1, 3))
        if reducer == "mean":
            return np.nanmean(blocks, axis=(1, 3))
        raise ValueError(f"Unsupported reducer {reducer!r}")


def _detect_reef_record_bytes(meta: dict[str, Any], raw_byte_len: int, n_reefs: int) -> int:
    """Resolve reef record byte width from meta.json (default 24-byte <fffHBBBBBBBBH)."""
    if n_reefs <= 0:
        raise ValueError(f"Invalid n_reefs={n_reefs}")
    if "reef_record_bytes" in meta:
        rec_bytes = int(meta["reef_record_bytes"])
        if raw_byte_len != n_reefs * rec_bytes:
            raise ValueError(
                f"reefs_points.bin byte length ({raw_byte_len}) != n_reefs ({n_reefs}) * "
                f"reef_record_bytes ({rec_bytes})"
            )
        return rec_bytes

    if raw_byte_len == n_reefs * 24:
        return 24
    if raw_byte_len == n_reefs * 16:
        return 16
    raise ValueError(
        f"reefs_points.bin byte length ({raw_byte_len}) incompatible with n_reefs={n_reefs} "
        f"(expected {n_reefs * 24} for 24-byte records)"
    )


def process_crw_5km_grids(
    f_sst: Path,
    f_ssta: Path,
    f_dhw: Path,
    meta: dict[str, Any],
    reefs_raw: bytes,
) -> dict[str, Any]:
    """Downsample CRW 5km grids to 0.25 deg and sample all coral reefs cleanly (no 0.0 coercion)."""
    sst_5k, _, _ = load_crw_5km_var(f_sst, ["analysed_sst", "CRW_SST"])
    ssta_5k, _, _ = load_crw_5km_var(f_ssta, ["sea_surface_temperature_anomaly", "CRW_SSTANOMALY"])
    dhw_5k, _, _ = load_crw_5km_var(f_dhw, ["degree_heating_week", "CRW_DHW"])

    # Physical sanity masks
    sst_5k = np.where((sst_5k < -3.0) | (sst_5k > 42.0), np.nan, sst_5k)
    ssta_5k = np.where((ssta_5k < -15.0) | (ssta_5k > 15.0), np.nan, ssta_5k)
    dhw_5k = np.where((dhw_5k < 0.0) | (dhw_5k > 50.0), np.nan, dhw_5k)

    sst_025 = downsample_5x(sst_5k, "mean")
    ssta_025 = downsample_5x(ssta_5k, "mean")
    dhw_025 = downsample_5x(dhw_5k, "max")

    if not np.any(np.isfinite(sst_025)) or not np.any(np.isfinite(ssta_025)):
        raise FeedError("NOAA CRW 5km SST/SSTA grids contain zero finite ocean pixels")

    sst_q = np.where(
        np.isfinite(sst_025),
        np.clip(np.rint((sst_025 - 15.0) / 0.16), -127, 127),
        SST_MISSING_I8,
    ).astype(np.int8)
    ssta_q = np.where(
        np.isfinite(ssta_025),
        np.clip(np.rint(ssta_025 / 0.05), -127, 127),
        SSTA_MISSING_I8,
    ).astype(np.int8)
    dhw_q = np.where(
        np.isfinite(dhw_025),
        np.clip(np.rint(dhw_025 * 10.0), 0, 254),
        DHW_MISSING_U8,
    ).astype(np.uint8)

    n_reefs = int(meta["n_reefs"])
    rec_bytes = _detect_reef_record_bytes(meta, len(reefs_raw), n_reefs)

    rt_reef_dhw_u8 = np.full(n_reefs, DHW_MISSING_U8, dtype=np.uint8)
    rt_reef_sampling_u8 = np.full(n_reefs, SAMPLING_MISSING_U8, dtype=np.uint8)

    reef_sst_sum = 0.0
    reef_ssta_sum = 0.0
    reef_sst_w_sum = 0.0
    bleach_valid_w_sum = 0.0
    bleach_w_sum = 0.0
    severe_w_sum = 0.0

    reef_missing_count = 0
    reef_coastal_fallback_count = 0
    reef_exact_count = 0

    for idx in range(n_reefs):
        la, lo, weight_raw = struct.unpack_from("<fff", reefs_raw, idx * rec_bytes)
        w = float(weight_raw) if (math.isfinite(weight_raw) and weight_raw > 0.0) else 1.0

        d_val, d_dist_km, d_flag = sample_grid_5km(dhw_5k, la, lo, max_radius_px=3, reducer="mean")
        s_val, _, _ = sample_grid_5km(sst_5k, la, lo, max_radius_px=3, reducer="mean")
        sa_val, _, _ = sample_grid_5km(ssta_5k, la, lo, max_radius_px=3, reducer="mean")

        if d_val is None:
            rt_reef_dhw_u8[idx] = DHW_MISSING_U8
            rt_reef_sampling_u8[idx] = SAMPLING_MISSING_U8
            reef_missing_count += 1
        else:
            rt_reef_dhw_u8[idx] = int(np.clip(round(d_val * 10.0), 0, 254))
            if d_flag == "exact_5km":
                rt_reef_sampling_u8[idx] = SAMPLING_EXACT_U8
                reef_exact_count += 1
            else:
                dist_code = int(np.clip(round(d_dist_km if d_dist_km is not None else 1.0), 1, SAMPLING_MAX_COASTAL_KM_U8))
                rt_reef_sampling_u8[idx] = dist_code
                reef_coastal_fallback_count += 1

            bleach_valid_w_sum += w
            if d_val >= ALERT1_DHW_THRESHOLD:
                bleach_w_sum += w
            if d_val >= ALERT2_DHW_THRESHOLD:
                severe_w_sum += w

        if s_val is not None and sa_val is not None:
            reef_sst_sum += s_val * w
            reef_ssta_sum += sa_val * w
            reef_sst_w_sum += w

    lat_025 = np.linspace(89.875, -89.875, GRID_025_N_LAT)
    cos_w = np.cos(np.deg2rad(lat_025))[:, None] * np.ones((1, GRID_025_N_LON))
    valid_ssta = np.isfinite(ssta_025)
    valid_sst = np.isfinite(sst_025)
    global_rt_ssta = float(np.sum(ssta_025[valid_ssta] * cos_w[valid_ssta]) / np.sum(cos_w[valid_ssta]))
    global_rt_sst = float(np.sum(sst_025[valid_sst] * cos_w[valid_sst]) / np.sum(cos_w[valid_sst]))

    return {
        "sst_q": sst_q,
        "ssta_q": ssta_q,
        "dhw_q": dhw_q,
        "rt_reef_dhw_u8": rt_reef_dhw_u8,
        "rt_reef_sampling_u8": rt_reef_sampling_u8,
        "reef_missing_count": reef_missing_count,
        "reef_coastal_fallback_count": reef_coastal_fallback_count,
        "reef_exact_count": reef_exact_count,
        "reef_sampled_count": reef_exact_count + reef_coastal_fallback_count,
        "global_sst": round(global_rt_sst, 2),
        "global_ssta": round(global_rt_ssta, 2),
        "reef_sst": round(reef_sst_sum / reef_sst_w_sum, 2) if reef_sst_w_sum > 0.0 else None,
        "reef_ssta": round(reef_ssta_sum / reef_sst_w_sum, 2) if reef_sst_w_sum > 0.0 else None,
        "reef_bleach_alert1_pct": round(100.0 * bleach_w_sum / bleach_valid_w_sum, 1) if bleach_valid_w_sum > 0.0 else None,
        "reef_bleach_alert2_pct": round(100.0 * severe_w_sum / bleach_valid_w_sum, 1) if bleach_valid_w_sum > 0.0 else None,
    }


# ---------------------------------------------------------------------------
# Feed 2: Official NOAA CRW Regional Virtual Stations (GRM-03A, GRM-08)
# ---------------------------------------------------------------------------


def _extract_vs_slug(props: dict[str, Any]) -> str | None:
    gauge_page = str(props.get("gauge_page") or "").strip()
    if gauge_page:
        slug = gauge_page.rsplit("/", 1)[-1]
        if slug.endswith(".php"):
            slug = slug[:-4]
        if slug:
            return slug.lower()
    ts_fig = str(props.get("ts_fig") or "").strip()
    if "#" in ts_fig:
        slug = ts_fig.split("#", 1)[1].strip()
        if slug:
            return slug.lower()
    return None


def parse_crw_vs_polygons(payload: dict[str, Any]) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]], str | None]:
    """Parse NOAA CRW vs_polygons.json into name- and slug-indexed official 90th-pct dicts."""
    if not isinstance(payload, dict) or not isinstance(payload.get("features"), list) or len(payload["features"]) == 0:
        raise FeedError("Malformed NOAA CRW vs_polygons.json payload (expected non-empty GeoJSON FeatureCollection)")

    by_name: dict[str, dict[str, Any]] = {}
    by_slug: dict[str, dict[str, Any]] = {}
    dates: list[str] = []

    for feat in payload["features"]:
        if not isinstance(feat, dict):
            continue
        props = feat.get("properties")
        if not isinstance(props, dict):
            continue
        name = str(props.get("name") or "").strip()
        slug = _extract_vs_slug(props)
        if not name and not slug:
            continue

        obs_date = str(props.get("date") or "").strip() or None
        if obs_date and _parse_iso_date(obs_date) is not None:
            dates.append(obs_date)
        else:
            obs_date = None

        sst = _parse_optional_float(props.get("sst"), -3.0, 42.0)
        ssta = _parse_optional_float(props.get("ssta"), -15.0, 15.0)
        hs = _parse_optional_float(props.get("hs"), -10.0, 20.0)
        dhw = _parse_optional_float(props.get("dhw"), 0.0, 50.0)
        alert = _parse_optional_alert(props.get("alert"))

        rec = {
            "name": name,
            "slug": slug,
            "date": obs_date,
            "sst": round(sst, 2) if sst is not None else None,
            "ssta": round(ssta, 2) if ssta is not None else None,
            "hs": round(hs, 2) if hs is not None else None,
            "dhw": round(dhw, 2) if dhw is not None else None,
            "alert": alert,
            "alert_label": BAA5_LABELS.get(alert) if alert is not None else None,
        }
        if name:
            by_name[name.lower()] = rec
        if slug:
            by_slug[slug] = rec

    if not by_name and not by_slug:
        raise FeedError("NOAA CRW vs_polygons.json contained no parseable station features")

    max_date = max(dates) if dates else None
    return by_name, by_slug, max_date


def fetch_crw_virtual_stations(
    *,
    rt_dir: Path = RT_DIR,
    force: bool = False,
    timeout: int = 60,
    session: requests.Session | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]], str | None]:
    """Fetch & parse official NOAA CRW Regional Virtual Stations live JSON."""
    rt_dir.mkdir(parents=True, exist_ok=True)
    cache_path = rt_dir / "crw_vs_polygons_live.json"
    client = session if session is not None else requests

    if not force and cache_path.exists() and cache_path.stat().st_size > 100:
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            return parse_crw_vs_polygons(cached)
        except Exception:
            pass

    try:
        resp = client.get(CRW_VS_POLYGONS_URL, timeout=timeout)
        if resp.status_code != 200:
            raise FeedError(f"HTTP {resp.status_code} fetching {CRW_VS_POLYGONS_URL}")
        payload = resp.json()
    except FeedError:
        raise
    except Exception as exc:
        raise FeedError(f"Failed fetching NOAA CRW vs_polygons.json: {exc}") from exc

    parsed = parse_crw_vs_polygons(payload)
    atomic_write_json(cache_path, payload)
    return parsed


# ---------------------------------------------------------------------------
# Feed 3: Copernicus Climate Pulse Dynamic Years (GRM-10)
# ---------------------------------------------------------------------------


def parse_climate_pulse_csv(csv_path: Path) -> dict[str, Any]:
    """Parse Copernicus Climate Pulse ERA5 daily SST CSV with dynamic highlight years."""
    try:
        df = pd.read_csv(csv_path, comment="#")
    except Exception as exc:
        raise FeedError(f"Malformed Climate Pulse CSV {csv_path.name}: {exc}") from exc

    required_cols = {"date", "sst", "clim_91-20", "ano_91-20"}
    missing_cols = required_cols - set(df.columns)
    if missing_cols or df.empty:
        raise FeedError(f"Climate Pulse CSV missing required columns {sorted(missing_cols)} or empty")

    df = df.copy()
    df["date"] = pd.to_datetime(df["date"], errors="coerce")
    if df["date"].isna().all():
        raise FeedError("Climate Pulse CSV contains no valid ISO dates")
    df = df.dropna(subset=["date"]).sort_values("date").reset_index(drop=True)

    for col in ("sst", "clim_91-20", "ano_91-20"):
        df[col] = pd.to_numeric(df[col], errors="coerce")

    valid_sst = df["sst"].dropna()
    if valid_sst.empty or (valid_sst < -5.0).any() or (valid_sst > 45.0).any():
        raise PhysicalConsistencyError("Climate Pulse SST values outside physical bounds [-5, 45] °C")

    df["year"] = df["date"].dt.year
    df["month"] = df["date"].dt.month
    df["day"] = df["date"].dt.day

    # Capture latest observation BEFORE excluding Feb 29 so leap days are never lost as latest_date
    latest_raw = df.iloc[-1]
    if pd.isna(latest_raw["sst"]) or pd.isna(latest_raw["ano_91-20"]):
        raise FeedError("Climate Pulse latest row has missing SST or anomaly")

    if "status" in df.columns:
        statuses = df["status"].fillna("").astype(str).str.strip().str.upper()
        latest_status = statuses.iloc[-1] or "UNKNOWN"
        has_preliminary = bool((statuses == "PRELIMINARY").any())
    else:
        latest_status = "UNKNOWN"
        has_preliminary = False

    latest_date_str = latest_raw["date"].strftime("%Y-%m-%d")
    latest_yr = int(df["year"].max())
    highlight_years = sorted(set([1998, 2016, latest_yr - 3, latest_yr - 2, latest_yr - 1, latest_yr]))

    # Handle leap years cleanly: exclude Feb 29 from 365-day year-over-year alignment and note explicitly
    feb29_mask = (df["month"] == 2) & (df["day"] == 29)
    n_feb29 = int(feb29_mask.sum())
    df_365 = df[~feb29_mask].copy()
    df_365["doy"] = pd.to_datetime(
        {"year": 2023, "month": df_365["month"], "day": df_365["day"]}
    ).dt.day_of_year

    # Reference 1991-2020 climatology and 1979-2022 historical envelope (fallback to pre-latest if subset)
    hist = df_365[(df_365["year"] >= 1979) & (df_365["year"] <= 2022)]
    if hist.empty:
        hist = df_365[df_365["year"] < latest_yr] if (df_365["year"] < latest_yr).any() else df_365

    grp_sst = hist.groupby("doy")["sst"]
    grp_ano = hist.groupby("doy")["ano_91-20"]
    clim_by_doy = df_365.groupby("doy")["clim_91-20"].first().reindex(range(1, 366))

    doy_dates = pd.date_range("2023-01-01", "2023-12-31", freq="D")
    labels = [d.strftime("%b %d") for d in doy_dates]

    def _round_series(series: pd.Series) -> list[float | None]:
        return [round(float(v), 3) if pd.notna(v) and math.isfinite(float(v)) else None for v in series.values]

    def series_for_year(yr: int, col: str) -> list[float | None]:
        sub = df_365[df_365["year"] == yr].drop_duplicates(subset=["doy"]).set_index("doy")[col].reindex(range(1, 366))
        return _round_series(sub)

    return {
        "source": "Copernicus Climate Pulse / ECMWF ERA5 (60°S–60°N Ocean)",
        "latest_date": latest_date_str,
        "latest_sst": round(float(latest_raw["sst"]), 2),
        "latest_ano": round(float(latest_raw["ano_91-20"]), 2),
        "latest_status": latest_status,
        "has_preliminary": has_preliminary,
        "highlight_years": highlight_years,
        "leap_day_handling": "Feb 29 excluded from 365-day DOY alignment; latest_date preserves exact calendar date including Feb 29",
        "leap_day_count_excluded": n_feb29,
        "labels": labels,
        "clim_91_20": _round_series(clim_by_doy),
        "hist_sst_min": _round_series(grp_sst.min().reindex(range(1, 366))),
        "hist_sst_max": _round_series(grp_sst.max().reindex(range(1, 366))),
        "hist_ano_min": _round_series(grp_ano.min().reindex(range(1, 366))),
        "hist_ano_max": _round_series(grp_ano.max().reindex(range(1, 366))),
        "years_sst": {str(y): series_for_year(y, "sst") for y in highlight_years},
        "years_ano": {str(y): series_for_year(y, "ano_91-20") for y in highlight_years},
    }


def build_climate_pulse_daily(
    *,
    raw_dir: Path = RAW_DIR,
    proc_dir: Path = PROC_DIR,
    force: bool = False,
    session: requests.Session | None = None,
    commit: bool = True,
) -> dict[str, Any]:
    """Download, validate & summarize Copernicus Climate Pulse ERA5 daily global SST."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    csv_path = raw_dir / "era5_daily_series_sst_60S-60N_ocean.csv"
    tmp_csv = _make_tmp_path(csv_path)

    need_download = force or not (csv_path.exists() and csv_path.stat().st_size > 100)
    if need_download:
        ok = download_file(CLIMATE_PULSE_SST_URL, tmp_csv, force=True, min_bytes=50, session=session)
        if not ok:
            tmp_csv.unlink(missing_ok=True)
            raise FeedError("Could not download Copernicus Climate Pulse ERA5 daily SST CSV")
        try:
            payload = parse_climate_pulse_csv(tmp_csv)
        except Exception:
            tmp_csv.unlink(missing_ok=True)
            raise
        os.replace(tmp_csv, csv_path)
    else:
        payload = parse_climate_pulse_csv(csv_path)

    if commit:
        atomic_write_json(proc_dir / "climate_pulse_daily.json", payload)

    print(
        f"   Copernicus Climate Pulse ERA5 Daily SST: latest {payload['latest_date']} ({payload['latest_status']}) "
        f"= {payload['latest_sst']:.2f} °C ({payload['latest_ano']:+.2f} °C vs 1991-2020) "
        f"| years={payload['highlight_years']}"
    )
    return payload


# ---------------------------------------------------------------------------
# Feed 4 & 5: Open-Meteo 24h Global Hourly Grids (GRM-13) + Station Live
# ---------------------------------------------------------------------------


def _request_open_meteo_batch(
    sess: requests.Session,
    url: str,
    params: dict[str, Any],
    *,
    expected_count: int,
    sleep_fn: Callable[[float], None] = time.sleep,
    timeout: int = 30,
    max_attempts: int = 4,
) -> list[dict[str, Any]]:
    """Fetch one Open-Meteo batch with 429 exponential backoff and strict error propagation."""
    last_exc: Exception | None = None
    for attempt in range(max_attempts):
        try:
            resp = sess.get(url, params=params, timeout=timeout)
            if resp.status_code == 429:
                backoff = 2.0 * (2 ** attempt)
                sleep_fn(backoff)
                last_exc = FeedError(f"Open-Meteo HTTP 429 rate limited on attempt {attempt + 1}")
                continue
            if resp.status_code != 200:
                raise FeedError(f"Open-Meteo HTTP {resp.status_code} from {url}")
            payload = resp.json()
            if isinstance(payload, dict):
                if payload.get("error"):
                    raise FeedError(f"Open-Meteo API error: {payload.get('reason', payload)}")
                payload = [payload]
            if not isinstance(payload, list) or len(payload) != expected_count:
                raise FeedError(
                    f"Open-Meteo batch length mismatch: expected {expected_count}, "
                    f"got {len(payload) if isinstance(payload, list) else type(payload).__name__}"
                )
            return payload
        except FeedError as exc:
            last_exc = exc
            if attempt + 1 < max_attempts:
                sleep_fn(1.5 * (2 ** attempt))
        except Exception as exc:
            last_exc = FeedError(f"Open-Meteo request failed: {exc}")
            if attempt + 1 < max_attempts:
                sleep_fn(1.5 * (2 ** attempt))
    raise last_exc if last_exc is not None else FeedError(f"Open-Meteo batch failed for {url}")


def batch_open_meteo_current(
    lats: list[float],
    lons: list[float],
    url: str,
    current_vars: str,
    *,
    batch_size: int = 80,
    pace_s: float = 0.6,
    session: requests.Session | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> list[dict[str, Any]]:
    """Fetch batched current conditions from Open-Meteo with polite pacing and failure tracking."""
    if len(lats) != len(lons):
        raise ValueError("lats and lons must have equal length")
    if not lats:
        return []

    sess = session if session is not None else requests.Session()
    out: list[dict[str, Any]] = []
    failed_batches = 0
    total_batches = (len(lats) + batch_size - 1) // batch_size

    for b_idx, start in enumerate(range(0, len(lats), batch_size)):
        if b_idx > 0 and pace_s > 0:
            sleep_fn(pace_s)
        chunk_lats = lats[start : start + batch_size]
        chunk_lons = lons[start : start + batch_size]
        la_chunk = ",".join(f"{v:.3f}" for v in chunk_lats)
        lo_chunk = ",".join(f"{v:.3f}" for v in chunk_lons)
        try:
            batch = _request_open_meteo_batch(
                sess,
                url,
                {
                    "latitude": la_chunk,
                    "longitude": lo_chunk,
                    "current": current_vars,
                    "timezone": "GMT",
                },
                expected_count=len(chunk_lats),
                sleep_fn=sleep_fn,
            )
            out.extend(batch)
        except Exception as exc:
            failed_batches += 1
            print(f"[warn] Open-Meteo current batch {b_idx + 1}/{total_batches} failed: {exc}")
            out.extend([{} for _ in range(len(chunk_lats))])

    if failed_batches == total_batches:
        raise FeedError(f"All {total_batches} Open-Meteo current batches failed for {url}")
    return out


def validate_hourly_binary_arrays(
    hourly_cloud: np.ndarray,
    hourly_wm2: np.ndarray,
    hourly_uv: np.ndarray,
) -> None:
    """Validate shapes, dtypes, and physical ranges of encoded 24 x 18 x 36 hourly arrays."""
    expected_shape = (HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON)
    for name, arr in (
        ("rt_hourly_cloud.bin", hourly_cloud),
        ("rt_hourly_wm2.bin", hourly_wm2),
        ("rt_hourly_uv.bin", hourly_uv),
    ):
        if arr.shape != expected_shape:
            raise PhysicalConsistencyError(f"{name}: expected shape {expected_shape}, got {arr.shape}")
        if arr.dtype != np.uint8:
            raise PhysicalConsistencyError(f"{name}: expected uint8, got {arr.dtype}")

    invalid_cloud = (hourly_cloud > 100) & (hourly_cloud != CLOUD_MISSING_U8)
    if np.any(invalid_cloud):
        bad_vals = np.unique(hourly_cloud[invalid_cloud])[:5].tolist()
        raise PhysicalConsistencyError(
            f"rt_hourly_cloud.bin has values outside 0..100 or {CLOUD_MISSING_U8}: {bad_vals}"
        )


def fetch_open_meteo_hourly_grid(
    *,
    now_utc: datetime | None = None,
    batch_size: int = 96,
    pace_s: float = 0.6,
    session: requests.Session | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> dict[str, Any]:
    """Fetch Open-Meteo 24h hourly shortwave_radiation, uv_index, cloud_cover on an 18x36 grid."""
    g_lats = np.linspace(HOURLY_LAT_NORTH, HOURLY_LAT_SOUTH, HOURLY_N_LAT)
    g_lons = np.linspace(HOURLY_LON_WEST, HOURLY_LON_EAST, HOURLY_N_LON)
    gl_la, gl_lo = np.meshgrid(g_lats, g_lons, indexing="ij")
    flat_lats = gl_la.ravel().tolist()
    flat_lons = gl_lo.ravel().tolist()
    n_pts = len(flat_lats)  # 648 pts -> 7 batches of 96

    sess = session if session is not None else requests.Session()
    records: list[dict[str, Any]] = []
    total_batches = (n_pts + batch_size - 1) // batch_size
    failed_batches = 0

    for b_idx, start in enumerate(range(0, n_pts, batch_size)):
        if b_idx > 0 and pace_s > 0:
            sleep_fn(pace_s)
        chunk_lats = flat_lats[start : start + batch_size]
        chunk_lons = flat_lons[start : start + batch_size]
        try:
            batch = _request_open_meteo_batch(
                sess,
                OPEN_METEO_FORECAST,
                {
                    "latitude": ",".join(f"{v:.3f}" for v in chunk_lats),
                    "longitude": ",".join(f"{v:.3f}" for v in chunk_lons),
                    "hourly": "shortwave_radiation,uv_index,cloud_cover",
                    "forecast_days": 1,
                    "timezone": "GMT",
                },
                expected_count=len(chunk_lats),
                sleep_fn=sleep_fn,
            )
            records.extend(batch)
        except Exception as exc:
            failed_batches += 1
            print(f"[warn] Open-Meteo hourly batch {b_idx + 1}/{total_batches} failed: {exc}")
            records.extend([{} for _ in range(len(chunk_lats))])

    if failed_batches > total_batches // 2:
        raise FeedError(f"Open-Meteo hourly grid failed ({failed_batches}/{total_batches} batches failed)")

    hourly_cloud = np.full((HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON), CLOUD_MISSING_U8, dtype=np.uint8)
    hourly_wm2 = np.full((HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON), WM2_MISSING_U8, dtype=np.uint8)
    hourly_uv = np.full((HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON), UV_MISSING_U8, dtype=np.uint8)

    hourly_times_utc: list[str] = []
    valid_cloud_cells = 0
    valid_wm2_cells = 0
    valid_uv_cells = 0

    for k, rec in enumerate(records):
        lat_i = k // HOURLY_N_LON
        lon_j = k % HOURLY_N_LON
        hourly = rec.get("hourly") if isinstance(rec, dict) else None
        if not isinstance(hourly, dict):
            continue

        times = hourly.get("time")
        if not hourly_times_utc and isinstance(times, list) and len(times) >= HOURLY_N_HOURS:
            hourly_times_utc = [str(t) for t in times[:HOURLY_N_HOURS]]

        cc_list = hourly.get("cloud_cover") or []
        sw_list = hourly.get("shortwave_radiation") or []
        uv_list = hourly.get("uv_index") or []

        for h in range(HOURLY_N_HOURS):
            if h < len(cc_list):
                cc = _parse_optional_float(
                    cc_list[h], 0.0, 100.0, strict_bounds=True, field_name="cloud_cover"
                )
                if cc is not None:
                    hourly_cloud[h, lat_i, lon_j] = int(np.clip(round(cc), 0, 100))
                    valid_cloud_cells += 1

            if h < len(sw_list):
                sw = _parse_optional_float(
                    sw_list[h], 0.0, 2000.0, strict_bounds=True, field_name="shortwave_radiation"
                )
                if sw is not None:
                    hourly_wm2[h, lat_i, lon_j] = int(np.clip(round(sw / HOURLY_WM2_SCALE), 0, 254))
                    valid_wm2_cells += 1

            if h < len(uv_list):
                uv = _parse_optional_float(
                    uv_list[h], 0.0, 30.0, strict_bounds=True, field_name="uv_index"
                )
                if uv is not None:
                    hourly_uv[h, lat_i, lon_j] = int(np.clip(round(uv / HOURLY_UV_SCALE), 0, 254))
                    valid_uv_cells += 1

    if not hourly_times_utc or (valid_cloud_cells == 0 and valid_wm2_cells == 0 and valid_uv_cells == 0):
        raise FeedError("Open-Meteo hourly grid returned no valid hourly timestamps or data")

    validate_hourly_binary_arrays(hourly_cloud, hourly_wm2, hourly_uv)

    ref_utc = _utc_now(now_utc)
    target_prefix = ref_utc.strftime("%Y-%m-%dT%H:")
    current_hour_idx = next(
        (idx for idx, ts in enumerate(hourly_times_utc) if ts.startswith(target_prefix)),
        min(ref_utc.hour, HOURLY_N_HOURS - 1),
    )
    current_cloud_slice = hourly_cloud[current_hour_idx].copy()

    return {
        "hourly_cloud": hourly_cloud,
        "hourly_wm2": hourly_wm2,
        "hourly_uv": hourly_uv,
        "current_cloud_slice": current_cloud_slice,
        "hourly_times_utc": hourly_times_utc,
        "hourly_current_hour_idx": int(current_hour_idx),
        "failed_batches": failed_batches,
        "total_batches": total_batches,
        "valid_cloud_cells": valid_cloud_cells,
        "valid_wm2_cells": valid_wm2_cells,
        "valid_uv_cells": valid_uv_cells,
    }


def fetch_open_meteo_stations(
    stations: list[dict[str, Any]],
    *,
    batch_size: int = 80,
    pace_s: float = 0.6,
    session: requests.Session | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> tuple[dict[str, dict[str, Any]], str | None]:
    """Fetch live Open-Meteo weather + marine SST for coral stations (None on missing, never 0.0)."""
    st_lats = [float(s["lat"]) for s in stations]
    st_lons = [float(s["lon"]) for s in stations]

    om_solar = batch_open_meteo_current(
        st_lats,
        st_lons,
        OPEN_METEO_FORECAST,
        "shortwave_radiation,uv_index,cloud_cover,direct_radiation",
        batch_size=batch_size,
        pace_s=pace_s,
        session=session,
        sleep_fn=sleep_fn,
    )
    try:
        om_marine = batch_open_meteo_current(
            st_lats,
            st_lons,
            OPEN_METEO_MARINE,
            "sea_surface_temperature",
            batch_size=batch_size,
            pace_s=pace_s,
            session=session,
            sleep_fn=sleep_fn,
        )
    except FeedError as exc:
        print(f"[warn] Open-Meteo marine endpoint failed (continuing with weather only): {exc}")
        om_marine = [{} for _ in stations]

    station_live: dict[str, dict[str, Any]] = {}
    om_time_str: str | None = None

    for idx, s in enumerate(stations):
        c_sol = (om_solar[idx].get("current") or {}) if idx < len(om_solar) and isinstance(om_solar[idx], dict) else {}
        c_mar = (om_marine[idx].get("current") or {}) if idx < len(om_marine) and isinstance(om_marine[idx], dict) else {}
        if not om_time_str and isinstance(c_sol.get("time"), str) and c_sol["time"].strip():
            om_time_str = c_sol["time"].strip()

        live_sst = _parse_optional_float(c_mar.get("sea_surface_temperature"), -3.0, 42.0)
        live_wm2 = _parse_optional_float(
            c_sol.get("shortwave_radiation"), 0.0, 2000.0, strict_bounds=True, field_name="shortwave_radiation"
        )
        live_direct = _parse_optional_float(
            c_sol.get("direct_radiation"), 0.0, 2000.0, strict_bounds=True, field_name="direct_radiation"
        )
        live_uv = _parse_optional_float(
            c_sol.get("uv_index"), 0.0, 30.0, strict_bounds=True, field_name="uv_index"
        )
        live_cloud = _parse_optional_float(
            c_sol.get("cloud_cover"), 0.0, 100.0, strict_bounds=True, field_name="cloud_cover"
        )

        station_live[str(s["id"])] = {
            "live_sst": round(live_sst, 2) if live_sst is not None else None,
            "live_wm2": round(live_wm2, 1) if live_wm2 is not None else None,
            "live_direct_wm2": round(live_direct, 1) if live_direct is not None else None,
            "live_uv": round(live_uv, 2) if live_uv is not None else None,
            "live_cloud": round(live_cloud, 1) if live_cloud is not None else None,
        }

    return station_live, om_time_str


# ---------------------------------------------------------------------------
# Master realtime snapshot orchestrator (atomic & last-known-good preserving)
# ---------------------------------------------------------------------------


def build_realtime_snapshot(
    *,
    force: bool = False,
    allow_partial: bool = False,
    raw_dir: Path = RAW_DIR,
    proc_dir: Path = PROC_DIR,
    now_utc: datetime | None = None,
    max_stale_days: int = DEFAULT_MAX_STALE_DAYS,
    session: requests.Session | None = None,
    sleep_fn: Callable[[float], None] = time.sleep,
) -> dict[str, Any]:
    """Fetch, validate, and atomically publish all realtime satellite & weather feeds."""
    raw_dir = Path(raw_dir)
    proc_dir = Path(proc_dir)
    rt_dir = raw_dir / "realtime"
    raw_dir.mkdir(parents=True, exist_ok=True)
    rt_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)

    ref_utc = _utc_now(now_utc)
    fetched_utc = _format_utc(ref_utc)

    print("\nFetching Real-Time Satellite SST/DHW (NOAA CRW 5km -> 0.25 deg), CRW Virtual Stations, Climate Pulse ERA5 & Open-Meteo...")

    meta = _load_existing_json(proc_dir / "meta.json")
    stations = _load_existing_json(proc_dir / "stations.json")
    reefs_path = proc_dir / "reefs_points.bin"
    if not isinstance(meta, dict) or not isinstance(stations, list) or not reefs_path.exists():
        raise RealtimePipelineError(
            f"Missing base model artifacts in {proc_dir} (meta.json, stations.json, reefs_points.bin)"
        )
    reefs_raw = reefs_path.read_bytes()

    prev_rt_meta = _load_existing_json(proc_dir / "realtime_meta.json")
    if not isinstance(prev_rt_meta, dict):
        prev_rt_meta = {}
    prev_rt_stations = _load_existing_json(proc_dir / "rt_stations.json")
    if not isinstance(prev_rt_stations, dict):
        prev_rt_stations = {}

    feed_status: dict[str, str] = {}
    feed_details: dict[str, dict[str, Any]] = {}
    stage = StagingTransaction(proc_dir)

    try:
        # 1. Feed: NOAA CRW 5 km Daily Grids (CRITICAL)
        crw_5km_res: dict[str, Any] | None = None
        sat_obs_date: str | None = prev_rt_meta.get("satellite_observation_date") or prev_rt_meta.get("satellite_date")
        try:
            sat_date, f_sst, f_ssta, f_dhw = fetch_latest_crw_date(
                rt_dir=rt_dir, force=force, now_utc=ref_utc, session=session
            )
            crw_5km_res = process_crw_5km_grids(f_sst, f_ssta, f_dhw, meta, reefs_raw)
            sat_obs_date = sat_date
            age_days, is_stale = check_date_staleness(sat_date, ref_utc, max_stale_days=max_stale_days)
            feed_status["crw_5km"] = "stale" if is_stale else "ok"
            feed_details["crw_5km"] = {
                "status": feed_status["crw_5km"],
                "observation_date": sat_date,
                "age_days": age_days,
                "reef_exact_count": crw_5km_res["reef_exact_count"],
                "reef_coastal_fallback_count": crw_5km_res["reef_coastal_fallback_count"],
                "reef_missing_count": crw_5km_res["reef_missing_count"],
            }
            stage.stage_array("rt_sst_grid.bin", crw_5km_res["sst_q"], (GRID_025_N_LAT, GRID_025_N_LON), np.int8)
            stage.stage_array("rt_ssta_grid.bin", crw_5km_res["ssta_q"], (GRID_025_N_LAT, GRID_025_N_LON), np.int8)
            stage.stage_array("rt_dhw_grid.bin", crw_5km_res["dhw_q"], (GRID_025_N_LAT, GRID_025_N_LON), np.uint8)
            stage.stage_array("rt_reef_dhw.bin", crw_5km_res["rt_reef_dhw_u8"], (int(meta["n_reefs"]),), np.uint8)
            stage.stage_array(
                "rt_reef_sampling.bin", crw_5km_res["rt_reef_sampling_u8"], (int(meta["n_reefs"]),), np.uint8
            )
            print(f"   Latest NOAA CRW 5km satellite date: {sat_date} (status={feed_status['crw_5km']})")
        except Exception as exc:
            feed_status["crw_5km"] = "failed"
            feed_details["crw_5km"] = {
                "status": "failed",
                "observation_date": sat_obs_date,
                "error": str(exc),
            }
            print(f"[error] NOAA CRW 5km feed failed: {exc}")
            if not allow_partial:
                stage.rollback()
                raise RealtimePipelineError(
                    f"Critical feed crw_5km failed (last-known-good snapshot preserved): {exc}"
                ) from exc

        # 2. Feed: NOAA CRW Regional Virtual Stations (official 90th-percentile metrics)
        vs_by_name: dict[str, dict[str, Any]] | None = None
        vs_by_slug: dict[str, dict[str, Any]] | None = None
        crw_vs_obs_date: str | None = prev_rt_meta.get("crw_vs_observation_date")
        try:
            vs_by_name, vs_by_slug, vs_date = fetch_crw_virtual_stations(
                rt_dir=rt_dir, force=force, session=session
            )
            crw_vs_obs_date = vs_date
            age_days, is_stale = check_date_staleness(vs_date, ref_utc, max_stale_days=max_stale_days)
            feed_status["crw_vs"] = "stale" if is_stale else "ok"
            feed_details["crw_vs"] = {
                "status": feed_status["crw_vs"],
                "observation_date": vs_date,
                "age_days": age_days,
                "stations_available": len(vs_by_name),
            }
        except Exception as exc:
            feed_status["crw_vs"] = "failed"
            feed_details["crw_vs"] = {
                "status": "failed",
                "observation_date": crw_vs_obs_date,
                "error": str(exc),
            }
            print(f"[warn] NOAA CRW Regional Virtual Stations feed failed: {exc}")

        # 3. Feed: Copernicus Climate Pulse Daily Global SST
        cp_obs_date: str | None = prev_rt_meta.get("climate_pulse_observation_date")
        try:
            cp_payload = build_climate_pulse_daily(
                raw_dir=raw_dir, proc_dir=proc_dir, force=force, session=session, commit=False
            )
            cp_obs_date = cp_payload["latest_date"]
            age_days, is_stale = check_date_staleness(cp_obs_date, ref_utc, max_stale_days=max_stale_days)
            feed_status["climate_pulse"] = "stale" if is_stale else "ok"
            feed_details["climate_pulse"] = {
                "status": feed_status["climate_pulse"],
                "observation_date": cp_obs_date,
                "age_days": age_days,
                "latest_status": cp_payload["latest_status"],
                "has_preliminary": cp_payload["has_preliminary"],
                "highlight_years": cp_payload["highlight_years"],
            }
            stage.stage_json("climate_pulse_daily.json", cp_payload)
        except Exception as exc:
            feed_status["climate_pulse"] = "failed"
            feed_details["climate_pulse"] = {
                "status": "failed",
                "observation_date": cp_obs_date,
                "error": str(exc),
            }
            print(f"[warn] Copernicus Climate Pulse feed failed: {exc}")

        # 4. Feed: Open-Meteo Live Station Conditions
        station_live: dict[str, dict[str, Any]] | None = None
        om_station_time: str | None = None
        try:
            print(f"   Querying Open-Meteo live W/m^2, UV Index, clouds & SST for {len(stations)} coral stations...")
            station_live, om_station_time = fetch_open_meteo_stations(
                stations, session=session, sleep_fn=sleep_fn
            )
            feed_status["open_meteo_stations"] = "ok"
            feed_details["open_meteo_stations"] = {
                "status": "ok",
                "forecast_utc": om_station_time,
                "station_count": len(station_live),
            }
        except Exception as exc:
            feed_status["open_meteo_stations"] = "failed"
            feed_details["open_meteo_stations"] = {
                "status": "failed",
                "error": str(exc),
            }
            print(f"[warn] Open-Meteo station live conditions failed: {exc}")

        # 5. Feed: Open-Meteo 24-Hour Global Hourly Cloud/Solar/UV Grid (18 x 36)
        hourly_res: dict[str, Any] | None = None
        try:
            print("   Querying Open-Meteo 24-hour global hourly grid (18x36 = 648 pts) for clouds, W/m^2 & UV...")
            hourly_res = fetch_open_meteo_hourly_grid(
                now_utc=ref_utc, session=session, sleep_fn=sleep_fn
            )
            feed_status["open_meteo_hourly_grid"] = "ok"
            feed_details["open_meteo_hourly_grid"] = {
                "status": "ok",
                "failed_batches": hourly_res["failed_batches"],
                "total_batches": hourly_res["total_batches"],
                "valid_cloud_cells": hourly_res["valid_cloud_cells"],
                "valid_wm2_cells": hourly_res["valid_wm2_cells"],
                "valid_uv_cells": hourly_res["valid_uv_cells"],
            }
            stage.stage_array(
                "rt_hourly_cloud.bin",
                hourly_res["hourly_cloud"],
                (HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON),
                np.uint8,
            )
            stage.stage_array(
                "rt_hourly_wm2.bin",
                hourly_res["hourly_wm2"],
                (HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON),
                np.uint8,
            )
            stage.stage_array(
                "rt_hourly_uv.bin",
                hourly_res["hourly_uv"],
                (HOURLY_N_HOURS, HOURLY_N_LAT, HOURLY_N_LON),
                np.uint8,
            )
            stage.stage_array(
                "rt_cloud_grid.bin",
                hourly_res["current_cloud_slice"],
                (HOURLY_N_LAT, HOURLY_N_LON),
                np.uint8,
            )
        except Exception as exc:
            feed_status["open_meteo_hourly_grid"] = "failed"
            feed_details["open_meteo_hourly_grid"] = {
                "status": "failed",
                "error": str(exc),
            }
            print(f"[warn] Open-Meteo 24-hour hourly grid failed: {exc}")

        # Check failure policy BEFORE committing anything!
        failed_feeds = [k for k, v in feed_status.items() if v == "failed"]
        if failed_feeds and not allow_partial:
            stage.rollback()
            raise RealtimePipelineError(
                f"Upstream feed(s) failed ({', '.join(failed_feeds)}); "
                f"last-known-good snapshot preserved untouched (pass --allow-partial to publish partial updates)"
            )

        # Assemble rt_stations.json only if crw_vs or open_meteo_stations succeeded
        if vs_by_name is not None or station_live is not None:
            rt_stations: dict[str, dict[str, Any]] = {}
            vs_matched = 0
            for s in stations:
                sid = str(s["id"])
                prev_st = prev_rt_stations.get(sid) if isinstance(prev_rt_stations.get(sid), dict) else {}

                # Official NOAA CRW Regional Virtual Station metrics (preserve previous if crw_vs failed)
                if vs_by_name is not None and vs_by_slug is not None:
                    slug_key = str(s.get("crw_slug") or "").strip().lower()
                    name_key = str(s.get("name") or "").strip().lower()
                    vs_rec = (vs_by_slug.get(slug_key) if slug_key else None) or vs_by_name.get(name_key)
                    if vs_rec is not None:
                        vs_matched += 1
                        sat_fields = {
                            "sat_sst": vs_rec["sst"],
                            "sat_ssta": vs_rec["ssta"],
                            "sat_hs": vs_rec["hs"],
                            "sat_dhw": vs_rec["dhw"],
                            "sat_alert": vs_rec["alert"],
                            "sat_alert_label": vs_rec["alert_label"],
                            "sat_date": vs_rec["date"],
                            "sat_source": CRW_VS_SAT_SOURCE,
                        }
                    else:
                        sat_fields = {
                            "sat_sst": None,
                            "sat_ssta": None,
                            "sat_hs": None,
                            "sat_dhw": None,
                            "sat_alert": None,
                            "sat_alert_label": None,
                            "sat_date": None,
                            "sat_source": CRW_VS_SAT_SOURCE,
                        }
                else:
                    sat_fields = {
                        "sat_sst": prev_st.get("sat_sst"),
                        "sat_ssta": prev_st.get("sat_ssta"),
                        "sat_hs": prev_st.get("sat_hs"),
                        "sat_dhw": prev_st.get("sat_dhw"),
                        "sat_alert": prev_st.get("sat_alert"),
                        "sat_alert_label": prev_st.get("sat_alert_label"),
                        "sat_date": prev_st.get("sat_date"),
                        "sat_source": prev_st.get("sat_source", CRW_VS_SAT_SOURCE),
                    }

                if station_live is not None:
                    live_fields = station_live.get(
                        sid,
                        {
                            "live_sst": None,
                            "live_wm2": None,
                            "live_direct_wm2": None,
                            "live_uv": None,
                            "live_cloud": None,
                        },
                    )
                else:
                    live_fields = {
                        "live_sst": prev_st.get("live_sst"),
                        "live_wm2": prev_st.get("live_wm2"),
                        "live_direct_wm2": prev_st.get("live_direct_wm2"),
                        "live_uv": prev_st.get("live_uv"),
                        "live_cloud": prev_st.get("live_cloud"),
                    }

                rt_stations[sid] = {**sat_fields, **live_fields}

            if "crw_vs" in feed_details and vs_by_name is not None:
                feed_details["crw_vs"]["matched_stations"] = vs_matched
            stage.stage_json("rt_stations.json", rt_stations)

        om_forecast_utc = (
            om_station_time
            or (hourly_res["hourly_times_utc"][hourly_res["hourly_current_hour_idx"]] if hourly_res else None)
            or prev_rt_meta.get("open_meteo_forecast_utc")
            or prev_rt_meta.get("open_meteo_time_utc")
        )

        processed_utc = _format_utc(now_utc)
        rt_meta: dict[str, Any] = {
            "satellite_observation_date": sat_obs_date,
            "satellite_date": sat_obs_date,
            "crw_vs_observation_date": crw_vs_obs_date,
            "climate_pulse_observation_date": cp_obs_date,
            "open_meteo_forecast_utc": om_forecast_utc,
            "open_meteo_time_utc": om_forecast_utc,
            "fetched_utc": fetched_utc,
            "processed_utc": processed_utc,
            "feed_status": feed_status,
            "feed_details": feed_details,
            "dhw_grid_aggregation": DHW_GRID_AGGREGATION,
            "grid_n_lat": GRID_025_N_LAT,
            "grid_n_lon": GRID_025_N_LON,
            "sst_scale": 0.16,
            "sst_offset": 15.0,
            "ssta_scale": 0.05,
            "dhw_scale": 0.1,
            "missing_sentinels": {
                "sst_i8": SST_MISSING_I8,
                "ssta_i8": SSTA_MISSING_I8,
                "dhw_u8": DHW_MISSING_U8,
                "sampling_u8": SAMPLING_MISSING_U8,
                "cloud_u8": CLOUD_MISSING_U8,
                "wm2_u8": WM2_MISSING_U8,
                "uv_u8": UV_MISSING_U8,
            },
            "reef_exact_count": (
                crw_5km_res["reef_exact_count"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_exact_count")
            ),
            "reef_coastal_fallback_count": (
                crw_5km_res["reef_coastal_fallback_count"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_coastal_fallback_count")
            ),
            "reef_missing_count": (
                crw_5km_res["reef_missing_count"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_missing_count")
            ),
            "reef_sampled_count": (
                crw_5km_res["reef_sampled_count"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_sampled_count")
            ),
            "global_sst": (
                crw_5km_res["global_sst"] if crw_5km_res is not None else prev_rt_meta.get("global_sst")
            ),
            "global_ssta": (
                crw_5km_res["global_ssta"] if crw_5km_res is not None else prev_rt_meta.get("global_ssta")
            ),
            "reef_sst": (
                crw_5km_res["reef_sst"] if crw_5km_res is not None else prev_rt_meta.get("reef_sst")
            ),
            "reef_ssta": (
                crw_5km_res["reef_ssta"] if crw_5km_res is not None else prev_rt_meta.get("reef_ssta")
            ),
            "reef_bleach_alert1_pct": (
                crw_5km_res["reef_bleach_alert1_pct"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_bleach_alert1_pct")
            ),
            "reef_bleach_alert2_pct": (
                crw_5km_res["reef_bleach_alert2_pct"]
                if crw_5km_res is not None
                else prev_rt_meta.get("reef_bleach_alert2_pct")
            ),
            "cloud_n_lat": HOURLY_N_LAT if hourly_res is not None else prev_rt_meta.get("cloud_n_lat", HOURLY_N_LAT),
            "cloud_n_lon": HOURLY_N_LON if hourly_res is not None else prev_rt_meta.get("cloud_n_lon", HOURLY_N_LON),
            "hourly_grid_n_hours": HOURLY_N_HOURS,
            "hourly_grid_n_lat": HOURLY_N_LAT,
            "hourly_grid_n_lon": HOURLY_N_LON,
            "hourly_lat_north": HOURLY_LAT_NORTH,
            "hourly_lat_south": HOURLY_LAT_SOUTH,
            "hourly_lon_west": HOURLY_LON_WEST,
            "hourly_lon_east": HOURLY_LON_EAST,
            "hourly_wm2_scale": HOURLY_WM2_SCALE,
            "hourly_uv_scale": HOURLY_UV_SCALE,
            "hourly_times_utc": (
                hourly_res["hourly_times_utc"]
                if hourly_res is not None
                else prev_rt_meta.get("hourly_times_utc", [])
            ),
            "hourly_current_hour_idx": (
                hourly_res["hourly_current_hour_idx"]
                if hourly_res is not None
                else prev_rt_meta.get("hourly_current_hour_idx", 0)
            ),
        }

        stage.stage_json("realtime_meta.json", rt_meta)
        stage.commit()
    except Exception:
        stage.rollback()
        raise

    print(
        f"   Real-Time Satellite Summary (Sat {rt_meta['satellite_observation_date']} | "
        f"CP {rt_meta['climate_pulse_observation_date']} | Weather {rt_meta['open_meteo_forecast_utc']}):"
    )
    if rt_meta["global_ssta"] is not None and rt_meta["global_sst"] is not None:
        print(f"     Global Ocean Live SSTA : {rt_meta['global_ssta']:+.2f} °C (mean {rt_meta['global_sst']:.2f} °C)")
    if rt_meta["reef_sst"] is not None and rt_meta["reef_ssta"] is not None:
        print(f"     Coral Reefs Live SST   : {rt_meta['reef_sst']:.2f} °C ({rt_meta['reef_ssta']:+.2f} °C)")
    if rt_meta["reef_bleach_alert1_pct"] is not None:
        print(
            f"     Coral Area Live Alert1+: {rt_meta['reef_bleach_alert1_pct']:.1f}% "
            f"(Alert2+: {rt_meta['reef_bleach_alert2_pct']:.1f}%) | "
            f"missing={rt_meta['reef_missing_count']}, coastal_fallback={rt_meta['reef_coastal_fallback_count']}"
        )
    return rt_meta


# ---------------------------------------------------------------------------
# Schema, Physical Consistency & Freshness Validator (--validate-only)
# ---------------------------------------------------------------------------


def validate_processed_bundle(
    proc_dir: Path = PROC_DIR,
    *,
    max_stale_days: int = DEFAULT_MAX_STALE_DAYS,
    now_utc: datetime | None = None,
) -> dict[str, Any]:
    """Validate required realtime & base processed files, byte lengths, ranges, and freshness."""
    proc_dir = Path(proc_dir)
    ref_utc = _utc_now(now_utc)
    errors: list[str] = []
    warnings_list: list[str] = []
    stale_feeds: dict[str, int] = {}
    checked_files: list[str] = []

    def _read_json(name: str) -> Any | None:
        p = proc_dir / name
        if not p.is_file():
            errors.append(f"Missing required JSON file: {name}")
            return None
        try:
            data = json.loads(p.read_text(encoding="utf-8"))
            checked_files.append(name)
            return data
        except Exception as exc:
            errors.append(f"Invalid JSON in {name}: {exc}")
            return None

    meta = _read_json("meta.json")
    stations = _read_json("stations.json")
    rt_meta = _read_json("realtime_meta.json")
    rt_stations = _read_json("rt_stations.json")
    cp_daily = _read_json("climate_pulse_daily.json")

    n_reefs: int | None = None
    if isinstance(meta, dict):
        if isinstance(meta.get("n_reefs"), int) and meta["n_reefs"] > 0:
            n_reefs = meta["n_reefs"]
        else:
            errors.append("meta.json missing positive integer n_reefs")
    elif meta is not None:
        errors.append("meta.json must be a JSON object")

    if isinstance(stations, list):
        if len(stations) == 0:
            errors.append("stations.json is empty")
    elif stations is not None:
        errors.append("stations.json must be a JSON array")

    # Validate realtime_meta.json schema & dates
    sat_age_days: int | None = None
    cp_age_days: int | None = None
    grid_n_lat = GRID_025_N_LAT
    grid_n_lon = GRID_025_N_LON
    h_hours = HOURLY_N_HOURS
    h_lat = HOURLY_N_LAT
    h_lon = HOURLY_N_LON
    cloud_n_lat = HOURLY_N_LAT
    cloud_n_lon = HOURLY_N_LON

    if isinstance(rt_meta, dict):
        grid_n_lat = int(rt_meta.get("grid_n_lat", GRID_025_N_LAT))
        grid_n_lon = int(rt_meta.get("grid_n_lon", GRID_025_N_LON))
        h_hours = int(rt_meta.get("hourly_grid_n_hours", HOURLY_N_HOURS))
        h_lat = int(rt_meta.get("hourly_grid_n_lat", HOURLY_N_LAT))
        h_lon = int(rt_meta.get("hourly_grid_n_lon", HOURLY_N_LON))
        cloud_n_lat = int(rt_meta.get("cloud_n_lat", h_lat))
        cloud_n_lon = int(rt_meta.get("cloud_n_lon", h_lon))

        sat_date_str = rt_meta.get("satellite_observation_date") or rt_meta.get("satellite_date")
        if _parse_iso_date(sat_date_str) is None:
            errors.append(f"realtime_meta.json has invalid satellite_observation_date: {sat_date_str!r}")
        else:
            sat_age_days, sat_stale = check_date_staleness(sat_date_str, ref_utc, max_stale_days=max_stale_days)
            if sat_age_days is not None and sat_age_days < -1:
                errors.append(f"satellite_observation_date {sat_date_str} is in the future")
            elif sat_stale and sat_age_days is not None:
                stale_feeds["crw_5km"] = sat_age_days
                warnings_list.append(
                    f"Stale satellite_observation_date {sat_date_str} ({sat_age_days} days old > {max_stale_days}d)"
                )

        if rt_meta.get("satellite_date") != rt_meta.get("satellite_observation_date"):
            errors.append("realtime_meta.json satellite_date must match satellite_observation_date")

        for ts_field in ("fetched_utc", "processed_utc"):
            ts_val = rt_meta.get(ts_field)
            if not isinstance(ts_val, str) or not ISO_UTC_RE.match(ts_val):
                errors.append(f"realtime_meta.json has invalid {ts_field}: {ts_val!r}")

        if rt_meta.get("dhw_grid_aggregation") != DHW_GRID_AGGREGATION:
            errors.append(
                f"realtime_meta.json dhw_grid_aggregation={rt_meta.get('dhw_grid_aggregation')!r} "
                f"(expected {DHW_GRID_AGGREGATION!r})"
            )

        fs = rt_meta.get("feed_status")
        expected_feeds = {"crw_5km", "crw_vs", "climate_pulse", "open_meteo_stations", "open_meteo_hourly_grid"}
        if not isinstance(fs, dict) or not expected_feeds.issubset(fs.keys()):
            errors.append(f"realtime_meta.json feed_status missing required feeds: {sorted(expected_feeds)}")
        else:
            for fk in expected_feeds:
                if fs[fk] not in {"ok", "stale", "failed"}:
                    errors.append(f"Invalid feed_status[{fk!r}] = {fs[fk]!r}")
                elif fs[fk] == "failed":
                    warnings_list.append(f"Feed {fk} recorded status 'failed'")

        htimes = rt_meta.get("hourly_times_utc")
        if not isinstance(htimes, list) or len(htimes) != h_hours:
            errors.append(f"realtime_meta.json hourly_times_utc expected length {h_hours}")
    elif rt_meta is not None:
        errors.append("realtime_meta.json must be a JSON object")

    if isinstance(cp_daily, dict):
        cp_date_str = cp_daily.get("latest_date")
        if _parse_iso_date(cp_date_str) is None:
            errors.append(f"climate_pulse_daily.json has invalid latest_date: {cp_date_str!r}")
        else:
            cp_age_days, cp_stale = check_date_staleness(cp_date_str, ref_utc, max_stale_days=max_stale_days)
            if cp_stale and cp_age_days is not None:
                stale_feeds["climate_pulse"] = cp_age_days
                warnings_list.append(
                    f"Stale climate_pulse latest_date {cp_date_str} ({cp_age_days} days old > {max_stale_days}d)"
                )
        hy = cp_daily.get("highlight_years")
        if not isinstance(hy, list) or not hy:
            errors.append("climate_pulse_daily.json missing non-empty highlight_years")
        if len(cp_daily.get("labels") or []) != 365:
            errors.append("climate_pulse_daily.json labels must have length 365")
    elif cp_daily is not None:
        errors.append("climate_pulse_daily.json must be a JSON object")

    if isinstance(rt_stations, dict) and isinstance(stations, list):
        if len(rt_stations) != len(stations):
            errors.append(f"rt_stations.json count ({len(rt_stations)}) != stations.json count ({len(stations)})")
    elif rt_stations is not None:
        errors.append("rt_stations.json must be a JSON object")

    # Validate binary file byte lengths & physical consistency
    def _check_bin(name: str, expected_bytes: int) -> bytes | None:
        p = proc_dir / name
        if not p.is_file():
            errors.append(f"Missing required binary file: {name}")
            return None
        actual = p.stat().st_size
        if actual != expected_bytes:
            errors.append(f"{name}: expected {expected_bytes} bytes, found {actual} bytes")
            return None
        checked_files.append(name)
        return p.read_bytes()

    if n_reefs is not None and isinstance(meta, dict):
        reefs_p = proc_dir / "reefs_points.bin"
        if not reefs_p.is_file():
            errors.append("Missing required binary file: reefs_points.bin")
        else:
            try:
                _detect_reef_record_bytes(meta, reefs_p.stat().st_size, n_reefs)
                checked_files.append("reefs_points.bin")
            except ValueError as exc:
                errors.append(str(exc))

        _check_bin("rt_reef_dhw.bin", n_reefs)
        samp_raw = _check_bin("rt_reef_sampling.bin", n_reefs)
        if samp_raw is not None:
            samp = np.frombuffer(samp_raw, dtype=np.uint8)
            bad_samp = (samp > SAMPLING_MAX_COASTAL_KM_U8) & (samp != SAMPLING_MISSING_U8)
            if np.any(bad_samp):
                errors.append("rt_reef_sampling.bin contains values outside {0, 1..15, 255}")

    grid_bytes = grid_n_lat * grid_n_lon
    _check_bin("rt_sst_grid.bin", grid_bytes)
    _check_bin("rt_ssta_grid.bin", grid_bytes)
    _check_bin("rt_dhw_grid.bin", grid_bytes)

    hourly_bytes = h_hours * h_lat * h_lon
    hc_raw = _check_bin("rt_hourly_cloud.bin", hourly_bytes)
    _check_bin("rt_hourly_wm2.bin", hourly_bytes)
    _check_bin("rt_hourly_uv.bin", hourly_bytes)
    cc_raw = _check_bin("rt_cloud_grid.bin", cloud_n_lat * cloud_n_lon)

    for bname, raw in (("rt_hourly_cloud.bin", hc_raw), ("rt_cloud_grid.bin", cc_raw)):
        if raw is not None:
            arr = np.frombuffer(raw, dtype=np.uint8)
            bad = (arr > 100) & (arr != CLOUD_MISSING_U8)
            if np.any(bad):
                errors.append(f"{bname} contains cloud values outside 0..100 or {CLOUD_MISSING_U8}")

    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings_list,
        "is_stale": bool(stale_feeds),
        "stale_feeds": stale_feeds,
        "checked_files": checked_files,
        "satellite_age_days": sat_age_days,
        "climate_pulse_age_days": cp_age_days,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Fetch realtime NOAA CRW 5km, Regional Virtual Stations, Climate Pulse ERA5 & Open-Meteo 24h grids."
    )
    parser.add_argument(
        "--realtime-only",
        action="store_true",
        help="Accepted for compatibility (historical NCEP R1 solar is retired; ERA5 is built by process_era5.py).",
    )
    parser.add_argument("--force", action="store_true", help="Force redownload of upstream feeds")
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="Publish succeeding feeds even if another feed fails, preserving failed feeds' last-known-good files.",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate schema, byte lengths, physical consistency & freshness of data/processed/ without fetching.",
    )
    parser.add_argument(
        "--fail-on-stale",
        action="store_true",
        help="With --validate-only, exit non-zero if observations are older than --max-stale-days.",
    )
    parser.add_argument(
        "--max-stale-days",
        type=int,
        default=DEFAULT_MAX_STALE_DAYS,
        help="Maximum acceptable age (days) before marking an observation stale (default: 5).",
    )
    parser.add_argument("--raw-dir", type=Path, default=RAW_DIR, help="Override raw data directory")
    parser.add_argument("--proc-dir", type=Path, default=PROC_DIR, help="Override processed data directory")
    args = parser.parse_args(argv)

    if args.validate_only:
        res = validate_processed_bundle(args.proc_dir, max_stale_days=args.max_stale_days)
        for w in res["warnings"]:
            print(f"[warn] {w}", file=sys.stderr)
        for e in res["errors"]:
            print(f"[error] {e}", file=sys.stderr)
        if not res["ok"]:
            print(f"[fail] Processed bundle validation failed with {len(res['errors'])} error(s).", file=sys.stderr)
            return 1
        if args.fail_on_stale and res["is_stale"]:
            print(f"[fail] Processed bundle is stale: {res['stale_feeds']}", file=sys.stderr)
            return 2
        print(
            f"[ok] Validated {len(res['checked_files'])} processed files "
            f"(sat_age={res['satellite_age_days']}d, cp_age={res['climate_pulse_age_days']}d, "
            f"warnings={len(res['warnings'])})"
        )
        return 0

    try:
        build_realtime_snapshot(
            force=args.force,
            allow_partial=args.allow_partial,
            raw_dir=args.raw_dir,
            proc_dir=args.proc_dir,
            max_stale_days=args.max_stale_days,
        )
    except RealtimePipelineError as exc:
        print(f"[error] {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

