"""Unit tests for the realtime satellite, Climate Pulse, Open-Meteo 24h pipeline,
bundle validator, and GitHub Pages CI/CD workflow.

All tests run completely offline using pytest ``tmp_path`` and mocked HTTP responses.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import struct
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import xarray as xr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import fetch_realtime_and_solar as pipeline  # noqa: E402
from geo_utils import (  # noqa: E402
    CLOUD_MISSING_U8,
    DHW_MISSING_U8,
    SSTA_MISSING_I8,
    SST_MISSING_I8,
    UV_MISSING_U8,
    WM2_MISSING_U8,
)


# ---------------------------------------------------------------------------
# Synthetic test fixtures & mocked HTTP session helpers
# ---------------------------------------------------------------------------


def _make_crw_netcdf_bytes(
    work_dir: Path,
    filename: str,
    var_name: str,
    arr_5km: np.ndarray,
) -> bytes:
    """Create a compressed valid NOAA CRW 5km (1 x 3600 x 7200) NetCDF4 byte blob."""
    lats = np.linspace(89.975, -89.975, pipeline.GRID_5KM_N_LAT, dtype=np.float32)
    lons = np.linspace(-179.975, 179.975, pipeline.GRID_5KM_N_LON, dtype=np.float32)
    ds = xr.Dataset(
        {var_name: (("time", "lat", "lon"), arr_5km[None, :, :].astype(np.float32))},
        coords={"time": [0], "lat": lats, "lon": lons},
    )
    out_path = work_dir / filename
    encoding = {var_name: {"zlib": True, "complevel": 1}}
    ds.to_netcdf(out_path, engine="netcdf4", encoding=encoding)
    ds.close()
    raw = out_path.read_bytes()
    out_path.unlink()
    return raw


@pytest.fixture(scope="module")
def synthetic_crw_blobs(tmp_path_factory) -> dict[str, bytes]:
    """Generate compact compressed 3600x7200 CRW NetCDF payloads once per module.

    Reef test coordinates:
      - Reef 0: exact ocean pixel at (0.025, 0.025) -> DHW=6.4, SST=29.5, SSTA=1.4
      - Reef 1: coastal land pixel at (10.025, 10.025) with ocean neighbor 1 px east
                (10.025, 10.075, ~5.5 km) -> DHW=9.2, SST=30.0, SSTA=1.8
      - Reef 2: deep inland / missing pixel at (30.025, 30.025) with >3 px NaN surrounding
                -> MUST encode as DHW_MISSING_U8 (255), NEVER 0!
    """
    scratch = tmp_path_factory.mktemp("crw_nc_blobs")
    sst = np.full((pipeline.GRID_5KM_N_LAT, pipeline.GRID_5KM_N_LON), np.nan, dtype=np.float32)
    ssta = np.full((pipeline.GRID_5KM_N_LAT, pipeline.GRID_5KM_N_LON), np.nan, dtype=np.float32)
    dhw = np.full((pipeline.GRID_5KM_N_LAT, pipeline.GRID_5KM_N_LON), np.nan, dtype=np.float32)

    # Background valid tropical ocean band at equator (lat idx 1795..1805, lon idx 3595..3605)
    # Pixel (i=1799, j=3600) corresponds to lat = 89.975 - 1799*0.05 = 0.025, lon = -179.975 + 3600*0.05 = 0.025
    sst[1795:1805, 3595:3605] = 29.5
    ssta[1795:1805, 3595:3605] = 1.4
    dhw[1795:1805, 3595:3605] = 6.4
    # Put a local peak (11.2) inside the same 5x5 block (1795..1799, 3600..3604) to verify block max!
    dhw[1796, 3601] = 11.2

    # Reef 1: (10.025, 10.025) -> i = round((89.975 - 10.025)/0.05) = 1599, j = round((10.025 + 179.975)/0.05) = 3800
    # Leave (1599, 3800) as NaN (land), set immediate neighbor (1599, 3801) to valid ocean!
    sst[1599, 3801] = 30.0
    ssta[1599, 3801] = 1.8
    dhw[1599, 3801] = 9.2

    # Reef 2: (30.025, 30.025) -> all NaN within +/-10 px (deep inland missing satellite data)

    return {
        "sst": _make_crw_netcdf_bytes(scratch, "sst.nc", "analysed_sst", sst),
        "ssta": _make_crw_netcdf_bytes(scratch, "ssta.nc", "sea_surface_temperature_anomaly", ssta),
        "dhw": _make_crw_netcdf_bytes(scratch, "dhw.nc", "degree_heating_week", dhw),
    }


def _seed_base_processed_dir(proc_dir: Path, *, record_bytes: int = 24) -> None:
    """Create minimal valid meta.json, stations.json, and 24-byte reefs_points.bin."""
    proc_dir.mkdir(parents=True, exist_ok=True)
    reefs = [
        (0.025, 0.025, 10.0),    # Reef 0: exact 5km ocean pixel
        (10.025, 10.025, 20.0),  # Reef 1: coastal 1-px neighbor fallback
        (30.025, 30.025, 15.0),  # Reef 2: missing satellite pixel
    ]
    buf = bytearray()
    for lat, lon, obs_count in reefs:
        if record_bytes == 24:
            # New 24-byte <fffHBBBBBBBBH format
            buf.extend(struct.pack("<fffHBBBBBBBBH", lat, lon, obs_count, 0, 50, 1, 0, 0, 0, 0, 0, 0, 0))
        else:
            buf.extend(struct.pack("<fffHBB", lat, lon, obs_count, 0, 50, 1))
    (proc_dir / "reefs_points.bin").write_bytes(bytes(buf))

    meta = {
        "n_reefs": len(reefs),
        "reef_record_bytes": record_bytes,
        "years": [2024, 2025, 2026],
        "n_stations": 3,
    }
    (proc_dir / "meta.json").write_text(json.dumps(meta), encoding="utf-8")

    stations = [
        {"id": 1, "name": "Aruba, Curacao, and Bonaire", "crw_slug": "abc_islands", "lat": 12.3, "lon": -69.125},
        {"id": 2, "name": "Slug Match Only Station", "crw_slug": "palau", "lat": 7.5, "lon": 134.5},
        {"id": 3, "name": "Missing From CRW VS", "crw_slug": "nonexistent_vs", "lat": -18.0, "lon": 178.0},
    ]
    (proc_dir / "stations.json").write_text(json.dumps(stations), encoding="utf-8")


def _sample_vs_polygons(obs_date: str = "2026-12-09") -> dict[str, Any]:
    return {
        "type": "FeatureCollection",
        "features": [
            {
                "type": "Feature",
                "properties": {
                    "name": "Aruba, Curacao, and Bonaire",
                    "date": obs_date,
                    "sst": "28.410",
                    "ssta": "1.249",
                    "hs": "1.350",
                    "dhw": "5.223",
                    "alert": "3",
                    "ts_fig": "caribbean.php#abc_islands",
                    "gauge_page": "abc_islands.php",
                },
                "geometry": {"type": "Point", "coordinates": [-69.125, 12.3]},
            },
            {
                "type": "Feature",
                "properties": {
                    "name": "Republic of Palau",
                    "date": obs_date,
                    "sst": "29.100",
                    "ssta": "0.800",
                    "hs": "0.000",
                    "dhw": None,  # Explicit null DHW -> MUST stay None, never 0.0!
                    "alert": "",
                    "ts_fig": "micronesia.php#palau",
                    "gauge_page": "palau.php",
                },
                "geometry": {"type": "Point", "coordinates": [134.5, 7.5]},
            },
        ],
    }


def _sample_climate_pulse_csv(
    end_date: str = "2026-12-09",
    *,
    extra_rows: list[tuple[str, float, float, float, str]] | None = None,
) -> str:
    lines = [
        "# Copernicus Climate Pulse ERA5 daily SST test fixture",
        "date,sst,clim_91-20,ano_91-20,status",
        "1998-01-01,20.400,20.238,0.162,FINAL",
        "1998-01-15,20.500,20.307,0.193,FINAL",
        "2016-01-01,20.550,20.238,0.312,FINAL",
        "2023-06-01,20.800,20.365,0.435,FINAL",
        "2024-02-28,21.050,20.513,0.537,FINAL",
        "2024-02-29,21.090,20.514,0.576,FINAL",
        "2024-03-01,21.080,20.515,0.565,FINAL",
        "2025-12-01,20.900,20.126,0.774,FINAL",
        f"{end_date},20.950,20.146,0.804,PRELIMINARY",
    ]
    if extra_rows:
        for d, sst, clim, ano, st in extra_rows:
            lines.append(f"{d},{sst:.3f},{clim:.3f},{ano:.3f},{st}")
    return "\n".join(lines) + "\n"


class _FakeResponse:
    def __init__(self, status_code: int = 200, *, content: bytes = b"", json_data: Any = None) -> None:
        self.status_code = status_code
        self._content = content
        self._json = json_data

    def __enter__(self) -> "_FakeResponse":
        return self

    def __exit__(self, *args: Any) -> None:
        return None

    def iter_content(self, chunk_size: int = 1024 * 1024):
        if self._content:
            yield self._content

    def json(self) -> Any:
        if self._json is not None:
            return self._json
        return json.loads(self._content.decode("utf-8"))

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")


class _MockSession:
    """Deterministic HTTP session mocking NOAA CRW, Climate Pulse, and Open-Meteo."""

    def __init__(
        self,
        *,
        crw_blobs: dict[str, bytes] | None = None,
        crw_ymd: str = "20261209",
        crw_status: int = 200,
        vs_payload: Any = None,
        vs_status: int = 200,
        cp_csv: str | None = None,
        cp_status: int = 200,
        om_current_status: int = 200,
        om_marine_status: int = 200,
        om_hourly_status: int = 200,
        om_missing_point_idx: int | None = None,
        om_bad_hourly_override: dict[str, Any] | None = None,
    ) -> None:
        self.crw_blobs = crw_blobs or {}
        self.crw_ymd = crw_ymd
        self.crw_status = crw_status
        self.vs_payload = vs_payload if vs_payload is not None else _sample_vs_polygons()
        self.vs_status = vs_status
        self.cp_csv = cp_csv if cp_csv is not None else _sample_climate_pulse_csv()
        self.cp_status = cp_status
        self.om_current_status = om_current_status
        self.om_marine_status = om_marine_status
        self.om_hourly_status = om_hourly_status
        self.om_missing_point_idx = om_missing_point_idx
        self.om_bad_hourly_override = om_bad_hourly_override
        self._hourly_offset = 0

    def get(self, url: str, params: dict[str, Any] | None = None, **kwargs: Any) -> _FakeResponse:
        # NOAA CRW 5km NetCDF downloads
        if url.startswith(pipeline.CRW_BASE):
            if self.crw_status != 200:
                return _FakeResponse(self.crw_status)
            if self.crw_ymd not in url:
                return _FakeResponse(404)
            if "ct5km_dhw" in url:
                return _FakeResponse(200, content=self.crw_blobs["dhw"])
            if "ct5km_ssta" in url:
                return _FakeResponse(200, content=self.crw_blobs["ssta"])
            if "coraltemp" in url:
                return _FakeResponse(200, content=self.crw_blobs["sst"])
            return _FakeResponse(404)

        # NOAA CRW Regional Virtual Stations JSON
        if url == pipeline.CRW_VS_POLYGONS_URL:
            if self.vs_status != 200:
                return _FakeResponse(self.vs_status)
            if isinstance(self.vs_payload, bytes):
                return _FakeResponse(200, content=self.vs_payload)
            return _FakeResponse(200, json_data=self.vs_payload)

        # Copernicus Climate Pulse CSV
        if url == pipeline.CLIMATE_PULSE_SST_URL:
            if self.cp_status != 200:
                return _FakeResponse(self.cp_status)
            return _FakeResponse(200, content=self.cp_csv.encode("utf-8"))

        # Open-Meteo Marine current
        if url == pipeline.OPEN_METEO_MARINE:
            if self.om_marine_status != 200:
                return _FakeResponse(self.om_marine_status)
            n = len(str((params or {}).get("latitude", "")).split(","))
            items = [
                {"current": {"time": "2026-12-10T14:00", "sea_surface_temperature": None if i == 2 else 28.5}}
                for i in range(n)
            ]
            return _FakeResponse(200, json_data=items)

        # Open-Meteo Forecast (hourly grid vs current stations)
        if url == pipeline.OPEN_METEO_FORECAST:
            p = params or {}
            n = len(str(p.get("latitude", "")).split(","))
            if "hourly" in p:
                if self.om_hourly_status != 200:
                    return _FakeResponse(self.om_hourly_status)
                times = [f"2026-12-10T{h:02d}:00" for h in range(24)]
                items = []
                for local_i in range(n):
                    global_k = self._hourly_offset + local_i
                    if self.om_missing_point_idx is not None and global_k == self.om_missing_point_idx:
                        items.append(
                            {
                                "hourly": {
                                    "time": times,
                                    "cloud_cover": [None] * 24,
                                    "shortwave_radiation": [None] * 24,
                                    "uv_index": [None] * 24,
                                }
                            }
                        )
                    elif self.om_bad_hourly_override is not None and global_k == 0:
                        items.append({"hourly": {"time": times, **self.om_bad_hourly_override}})
                    else:
                        items.append(
                            {
                                "hourly": {
                                    "time": times,
                                    "cloud_cover": [40.0 if h % 2 == 0 else 65.0 for h in range(24)],
                                    "shortwave_radiation": [0.0 if h < 6 or h > 18 else 500.0 for h in range(24)],
                                    "uv_index": [0.0 if h < 6 or h > 18 else 8.5 for h in range(24)],
                                }
                            }
                        )
                self._hourly_offset += n
                return _FakeResponse(200, json_data=items)

            # Current stations
            if self.om_current_status != 200:
                return _FakeResponse(self.om_current_status)
            items = [
                {
                    "current": {
                        "time": "2026-12-10T14:00",
                        "shortwave_radiation": None if i == 2 else 620.0,
                        "direct_radiation": None if i == 2 else 480.0,
                        "uv_index": None if i == 2 else 9.2,
                        "cloud_cover": None if i == 2 else 25.0,
                    }
                }
                for i in range(n)
            ]
            return _FakeResponse(200, json_data=items)

        return _FakeResponse(404)


# ---------------------------------------------------------------------------
# 1. End-to-end happy path, atomic writes, missing sentinels & clean env
# ---------------------------------------------------------------------------


def test_full_ingestion_atomic_write_and_clean_environment(tmp_path, synthetic_crw_blobs):
    """Verify full NOAA CRW + VS + Climate Pulse + Open-Meteo ingestion with clean missing data/raw/."""
    raw_dir = tmp_path / "nonexistent_raw"  # Clean-environment check: does NOT exist yet!
    proc_dir = tmp_path / "processed"
    _seed_base_processed_dir(proc_dir, record_bytes=24)

    assert not raw_dir.exists()

    now_utc = datetime(2026, 12, 10, 14, 0, 0, tzinfo=timezone.utc)
    sess = _MockSession(
        crw_blobs=synthetic_crw_blobs,
        crw_ymd="20261209",
        om_missing_point_idx=5,
    )

    rt_meta = pipeline.build_realtime_snapshot(
        force=True,
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        now_utc=now_utc,
        session=sess,
        sleep_fn=lambda _: None,
    )

    # Clean-environment check: raw_dir and raw_dir/realtime created automatically
    assert raw_dir.is_dir()
    assert (raw_dir / "realtime").is_dir()

    # No leftover *.tmp files after atomic commit
    leftover_tmps = list(proc_dir.glob("*.tmp"))
    assert leftover_tmps == [], f"Leftover temp files found: {leftover_tmps}"

    # Verify explicit per-feed timestamps and statuses
    assert rt_meta["satellite_observation_date"] == "2026-12-09"
    assert rt_meta["satellite_date"] == "2026-12-09"
    assert rt_meta["climate_pulse_observation_date"] == "2026-12-09"
    assert rt_meta["open_meteo_forecast_utc"] == "2026-12-10T14:00"
    assert rt_meta["open_meteo_time_utc"] == "2026-12-10T14:00"
    assert rt_meta["dhw_grid_aggregation"] == "5x5_block_max_0.25deg"
    assert rt_meta["feed_status"] == {
        "crw_5km": "ok",
        "crw_vs": "ok",
        "climate_pulse": "ok",
        "open_meteo_stations": "ok",
        "open_meteo_hourly_grid": "ok",
    }

    # Verify 0.25 deg grid binary shapes and block-max DHW peak preservation
    dhw_025 = np.frombuffer((proc_dir / "rt_dhw_grid.bin").read_bytes(), dtype=np.uint8).reshape(720, 1440)
    sst_025 = np.frombuffer((proc_dir / "rt_sst_grid.bin").read_bytes(), dtype=np.int8).reshape(720, 1440)
    ssta_025 = np.frombuffer((proc_dir / "rt_ssta_grid.bin").read_bytes(), dtype=np.int8).reshape(720, 1440)
    assert dhw_025[1796 // 5, 3601 // 5] == 112  # 11.2 * 10 preserved via 5x5 nanmax!
    assert dhw_025[0, 0] == DHW_MISSING_U8
    assert sst_025[0, 0] == SST_MISSING_I8
    assert ssta_025[0, 0] == SSTA_MISSING_I8

    # Verify reef 5km sampling: exact (0), coastal fallback (1..15), missing (255 -> NEVER 0!)
    reef_dhw = np.frombuffer((proc_dir / "rt_reef_dhw.bin").read_bytes(), dtype=np.uint8)
    reef_samp = np.frombuffer((proc_dir / "rt_reef_sampling.bin").read_bytes(), dtype=np.uint8)
    assert reef_dhw.tolist() == [64, 92, DHW_MISSING_U8]
    assert reef_samp[0] == 0
    assert 1 <= int(reef_samp[1]) <= 15
    assert reef_samp[2] == 255
    assert rt_meta["reef_exact_count"] == 1
    assert rt_meta["reef_coastal_fallback_count"] == 1
    assert rt_meta["reef_missing_count"] == 1
    # Alert1+ and Alert2+ denominators must exclude missing reef 2 (weights 10 + 20 = 30; both >=4, reef 1 >=8 -> 20/30=66.7%)
    assert rt_meta["reef_bleach_alert1_pct"] == 100.0
    assert rt_meta["reef_bleach_alert2_pct"] == 66.7

    # Verify official NOAA CRW Regional Virtual Stations (name match, slug match, missing -> None!)
    rt_stations = json.loads((proc_dir / "rt_stations.json").read_text(encoding="utf-8"))
    st1 = rt_stations["1"]
    assert st1["sat_sst"] == 28.41
    assert st1["sat_ssta"] == 1.25
    assert st1["sat_hs"] == 1.35
    assert st1["sat_dhw"] == 5.22
    assert st1["sat_alert"] == 3
    assert st1["sat_alert_label"] == "Alert Level 1"
    assert st1["sat_source"] == "NOAA CRW Official Regional Virtual Station (90th pct)"

    # Station 2 matched by crw_slug="palau" with null DHW -> MUST remain None, never 0.0
    st2 = rt_stations["2"]
    assert st2["sat_sst"] == 29.1
    assert st2["sat_dhw"] is None
    assert st2["sat_alert"] is None

    # Station 3 missing from vs_polygons.json + null Open-Meteo -> all None, never 0.0
    st3 = rt_stations["3"]
    assert st3["sat_sst"] is None
    assert st3["sat_dhw"] is None
    assert st3["sat_alert"] is None
    assert st3["live_sst"] is None
    assert st3["live_wm2"] is None
    assert st3["live_uv"] is None
    assert st3["live_cloud"] is None

    # Verify Open-Meteo 24h hourly grids (24 x 18 x 36 = 15,552 bytes) & missing -> 255 (NEVER 35% or 0!)
    h_cloud = np.frombuffer((proc_dir / "rt_hourly_cloud.bin").read_bytes(), dtype=np.uint8).reshape(24, 18, 36)
    h_wm2 = np.frombuffer((proc_dir / "rt_hourly_wm2.bin").read_bytes(), dtype=np.uint8).reshape(24, 18, 36)
    h_uv = np.frombuffer((proc_dir / "rt_hourly_uv.bin").read_bytes(), dtype=np.uint8).reshape(24, 18, 36)
    c_slice = np.frombuffer((proc_dir / "rt_cloud_grid.bin").read_bytes(), dtype=np.uint8).reshape(18, 36)

    # Point k=5 -> lat_i=0, lon_j=5 was all None -> MUST be 255 across all 24 hours & current slice
    assert np.all(h_cloud[:, 0, 5] == CLOUD_MISSING_U8)
    assert np.all(h_wm2[:, 0, 5] == WM2_MISSING_U8)
    assert np.all(h_uv[:, 0, 5] == UV_MISSING_U8)
    assert c_slice[0, 5] == CLOUD_MISSING_U8

    # Valid point k=0 -> hour 14 has cloud=40%, wm2=500/5=100, uv=8.5/0.1=85
    assert h_cloud[14, 0, 0] == 40
    assert h_wm2[14, 0, 0] == 100
    assert h_uv[14, 0, 0] == 85
    assert c_slice[0, 0] == 40

    assert rt_meta["hourly_grid_n_hours"] == 24
    assert rt_meta["hourly_grid_n_lat"] == 18
    assert rt_meta["hourly_grid_n_lon"] == 36
    assert rt_meta["hourly_lat_north"] == 80.0
    assert rt_meta["hourly_lat_south"] == -80.0
    assert rt_meta["hourly_lon_west"] == -175.0
    assert rt_meta["hourly_lon_east"] == 175.0
    assert rt_meta["hourly_wm2_scale"] == 5.0
    assert rt_meta["hourly_uv_scale"] == 0.1
    assert len(rt_meta["hourly_times_utc"]) == 24

    # Validate entire bundle with --validate-only validator
    val = pipeline.validate_processed_bundle(proc_dir, now_utc=now_utc)
    assert val["ok"] is True, f"Unexpected validation errors: {val['errors']}"
    assert val["is_stale"] is False
    assert val["satellite_age_days"] == 1


# ---------------------------------------------------------------------------
# 2. Upstream failure / malformed payload / 500 error preserves last-known-good
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "failure_kwargs",
    [
        {"crw_status": 500},
        {"crw_blobs": {"sst": b"NOT_A_NETCDF", "ssta": b"BAD", "dhw": b"BAD"}},
        {"vs_status": 500},
        {"vs_payload": {"type": "FeatureCollection", "features": []}},
        {"cp_status": 500},
        {"cp_csv": "broken_col_only\n123\n"},
        {"om_hourly_status": 500},
        {"om_current_status": 500},
    ],
)
def test_upstream_failure_preserves_last_known_good_snapshot(tmp_path, synthetic_crw_blobs, failure_kwargs):
    """Any upstream 500 or malformed payload must leave last-known-good files 100% untouched."""
    raw_dir = tmp_path / "raw"
    proc_dir = tmp_path / "processed"
    _seed_base_processed_dir(proc_dir)

    now_day1 = datetime(2026, 12, 10, 14, 0, 0, tzinfo=timezone.utc)
    good_sess = _MockSession(crw_blobs=synthetic_crw_blobs, crw_ymd="20261209")
    pipeline.build_realtime_snapshot(
        force=True, raw_dir=raw_dir, proc_dir=proc_dir, now_utc=now_day1, session=good_sess, sleep_fn=lambda _: None
    )

    # Record exact byte snapshots of every processed file
    tracked_files = [
        "realtime_meta.json",
        "rt_sst_grid.bin",
        "rt_ssta_grid.bin",
        "rt_dhw_grid.bin",
        "rt_reef_dhw.bin",
        "rt_reef_sampling.bin",
        "rt_hourly_cloud.bin",
        "rt_hourly_wm2.bin",
        "rt_hourly_uv.bin",
        "rt_cloud_grid.bin",
        "rt_stations.json",
        "climate_pulse_daily.json",
    ]
    before = {name: (proc_dir / name).read_bytes() for name in tracked_files}

    # Attempt a new refresh on next day with an upstream failure
    now_day2 = datetime(2026, 12, 11, 14, 0, 0, tzinfo=timezone.utc)
    bad_kwargs = {"crw_blobs": synthetic_crw_blobs, "crw_ymd": "20261210", **failure_kwargs}
    bad_sess = _MockSession(**bad_kwargs)

    with pytest.raises(pipeline.RealtimePipelineError):
        pipeline.build_realtime_snapshot(
            force=True,
            allow_partial=False,
            raw_dir=raw_dir,
            proc_dir=proc_dir,
            now_utc=now_day2,
            session=bad_sess,
            sleep_fn=lambda _: None,
        )

    # Every single last-known-good file must be byte-for-byte identical, and zero *.tmp left behind
    after = {name: (proc_dir / name).read_bytes() for name in tracked_files}
    assert after == before
    assert list(proc_dir.glob("*.tmp")) == []


def test_allow_partial_records_failure_without_fabricating_dates(tmp_path, synthetic_crw_blobs):
    """With allow_partial=True, a failed feed keeps its previous valid files & date and marks 'failed'."""
    raw_dir = tmp_path / "raw"
    proc_dir = tmp_path / "processed"
    _seed_base_processed_dir(proc_dir)

    now_day1 = datetime(2026, 12, 10, 14, 0, 0, tzinfo=timezone.utc)
    pipeline.build_realtime_snapshot(
        force=True,
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        now_utc=now_day1,
        session=_MockSession(crw_blobs=synthetic_crw_blobs, crw_ymd="20261209"),
        sleep_fn=lambda _: None,
    )
    prev_cp_bytes = (proc_dir / "climate_pulse_daily.json").read_bytes()
    prev_dhw_bytes = (proc_dir / "rt_dhw_grid.bin").read_bytes()

    # Next day: CRW 5km and Climate Pulse fail (500), Open-Meteo succeeds
    now_day2 = datetime(2026, 12, 11, 14, 0, 0, tzinfo=timezone.utc)
    partial_sess = _MockSession(
        crw_blobs=synthetic_crw_blobs,
        crw_status=500,
        cp_status=500,
        vs_payload=_sample_vs_polygons("2026-12-10"),
    )
    rt_meta = pipeline.build_realtime_snapshot(
        force=True,
        allow_partial=True,
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        now_utc=now_day2,
        session=partial_sess,
        sleep_fn=lambda _: None,
    )

    assert rt_meta["feed_status"]["crw_5km"] == "failed"
    assert rt_meta["feed_status"]["climate_pulse"] == "failed"
    assert rt_meta["feed_status"]["crw_vs"] == "ok"
    assert rt_meta["feed_status"]["open_meteo_hourly_grid"] == "ok"
    # Previous observation dates preserved, NEVER fabricated to 2026-12-11
    assert rt_meta["satellite_observation_date"] == "2026-12-09"
    assert rt_meta["climate_pulse_observation_date"] == "2026-12-09"
    # Previous valid binary/JSON payloads for failed feeds preserved byte-for-byte
    assert (proc_dir / "climate_pulse_daily.json").read_bytes() == prev_cp_bytes
    assert (proc_dir / "rt_dhw_grid.bin").read_bytes() == prev_dhw_bytes


# ---------------------------------------------------------------------------
# 3. Year rollover & leap year test for Copernicus Climate Pulse (2027 & 2028-02-29)
# ---------------------------------------------------------------------------


def test_climate_pulse_year_rollover_2027_and_2028_leap_day(tmp_path):
    """Dynamic highlight_years rolls over cleanly to 2027 and 2028-02-29 leap year."""
    raw_dir = tmp_path / "raw"
    proc_dir = tmp_path / "processed"

    # Case 1: Rollover to 2027-01-15
    csv_2027 = _sample_climate_pulse_csv(
        end_date="2026-12-31",
        extra_rows=[("2027-01-15", 20.820, 20.307, 0.513, "FINAL")],
    )
    payload_2027 = pipeline.build_climate_pulse_daily(
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        force=True,
        session=_MockSession(cp_csv=csv_2027),
    )
    assert payload_2027["latest_date"] == "2027-01-15"
    assert payload_2027["highlight_years"] == [1998, 2016, 2024, 2025, 2026, 2027]
    assert "2027" in payload_2027["years_sst"]
    assert payload_2027["latest_status"] == "FINAL"
    assert payload_2027["has_preliminary"] is True  # 2026-12-31 row was PRELIMINARY

    # Case 2: Leap year rollover ending directly on 2028-02-29!
    csv_2028 = _sample_climate_pulse_csv(
        end_date="2026-12-31",
        extra_rows=[
            ("2027-06-15", 20.750, 20.349, 0.401, "FINAL"),
            ("2028-02-28", 21.120, 20.513, 0.607, "FINAL"),
            ("2028-02-29", 21.160, 20.514, 0.646, "PRELIMINARY"),
        ],
    )
    payload_2028 = pipeline.build_climate_pulse_daily(
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        force=True,
        session=_MockSession(cp_csv=csv_2028),
    )
    assert payload_2028["latest_date"] == "2028-02-29"
    assert payload_2028["latest_sst"] == 21.16
    assert payload_2028["latest_status"] == "PRELIMINARY"
    assert payload_2028["has_preliminary"] is True
    assert payload_2028["highlight_years"] == [1998, 2016, 2025, 2026, 2027, 2028]
    assert "2028" in payload_2028["years_sst"]
    assert len(payload_2028["labels"]) == 365
    assert payload_2028["leap_day_count_excluded"] >= 2  # 2024-02-29 and 2028-02-29


# ---------------------------------------------------------------------------
# 4. Stale observation detection (> 5 days old flagged)
# ---------------------------------------------------------------------------


def test_stale_observation_detection_in_pipeline_and_validator(tmp_path, synthetic_crw_blobs):
    """Observations older than 5 days are flagged as 'stale' in feed_status and validate_processed_bundle."""
    raw_dir = tmp_path / "raw"
    proc_dir = tmp_path / "processed"
    _seed_base_processed_dir(proc_dir)

    # CRW observation is 6 days old (lag=6 -> 2026-12-04 vs now 2026-12-10)
    now_utc = datetime(2026, 12, 10, 14, 0, 0, tzinfo=timezone.utc)
    sess = _MockSession(
        crw_blobs=synthetic_crw_blobs,
        crw_ymd="20261204",
        vs_payload=_sample_vs_polygons("2026-12-03"),
        cp_csv=_sample_climate_pulse_csv("2026-12-02"),
    )
    rt_meta = pipeline.build_realtime_snapshot(
        force=True,
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        now_utc=now_utc,
        max_stale_days=5,
        session=sess,
        sleep_fn=lambda _: None,
    )

    assert rt_meta["feed_status"]["crw_5km"] == "stale"
    assert rt_meta["feed_status"]["crw_vs"] == "stale"
    assert rt_meta["feed_status"]["climate_pulse"] == "stale"

    val = pipeline.validate_processed_bundle(proc_dir, max_stale_days=5, now_utc=now_utc)
    assert val["ok"] is True
    assert val["is_stale"] is True
    assert val["stale_feeds"]["crw_5km"] == 6
    assert val["stale_feeds"]["climate_pulse"] == 8
    assert any("Stale satellite_observation_date" in w for w in val["warnings"])

    # CLI --validate-only --fail-on-stale returns exit code 2
    rc = pipeline.main(["--validate-only", "--fail-on-stale", "--proc-dir", str(proc_dir)])
    assert rc == 2


# ---------------------------------------------------------------------------
# 5. Physical consistency checks (wm2 >= 0, uv >= 0, 0 <= cloud <= 100)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_hourly",
    [
        {"cloud_cover": [105.0] * 24, "shortwave_radiation": [100.0] * 24, "uv_index": [2.0] * 24},
        {"cloud_cover": [-5.0] * 24, "shortwave_radiation": [100.0] * 24, "uv_index": [2.0] * 24},
        {"cloud_cover": [50.0] * 24, "shortwave_radiation": [-10.0] * 24, "uv_index": [2.0] * 24},
        {"cloud_cover": [50.0] * 24, "shortwave_radiation": [100.0] * 24, "uv_index": [-0.5] * 24},
    ],
)
def test_physical_consistency_rejects_impossible_hourly_values(bad_hourly):
    """Negative shortwave/UV or cloud cover outside [0, 100] raises PhysicalConsistencyError."""
    sess = _MockSession(om_bad_hourly_override=bad_hourly)
    with pytest.raises(pipeline.PhysicalConsistencyError):
        pipeline.fetch_open_meteo_hourly_grid(session=sess, sleep_fn=lambda _: None)


def test_validator_rejects_corrupted_binary_cloud_and_sampling_bytes(tmp_path, synthetic_crw_blobs):
    """Validator catches out-of-range cloud bytes (101..254) and sampling bytes (16..254)."""
    raw_dir = tmp_path / "raw"
    proc_dir = tmp_path / "processed"
    _seed_base_processed_dir(proc_dir)
    now_utc = datetime(2026, 12, 10, 14, 0, 0, tzinfo=timezone.utc)

    pipeline.build_realtime_snapshot(
        force=True,
        raw_dir=raw_dir,
        proc_dir=proc_dir,
        now_utc=now_utc,
        session=_MockSession(crw_blobs=synthetic_crw_blobs, crw_ymd="20261209"),
        sleep_fn=lambda _: None,
    )

    # Corrupt one byte of rt_hourly_cloud.bin to 150 (neither 0..100 nor 255)
    corrupt_cloud = bytearray((proc_dir / "rt_hourly_cloud.bin").read_bytes())
    corrupt_cloud[0] = 150
    (proc_dir / "rt_hourly_cloud.bin").write_bytes(bytes(corrupt_cloud))

    # Corrupt one byte of rt_reef_sampling.bin to 42 (neither 0, 1..15, nor 255)
    corrupt_samp = bytearray((proc_dir / "rt_reef_sampling.bin").read_bytes())
    corrupt_samp[0] = 42
    (proc_dir / "rt_reef_sampling.bin").write_bytes(bytes(corrupt_samp))

    val = pipeline.validate_processed_bundle(proc_dir, now_utc=now_utc)
    assert val["ok"] is False
    assert any("rt_hourly_cloud.bin" in e for e in val["errors"])
    assert any("rt_reef_sampling.bin" in e for e in val["errors"])


# ---------------------------------------------------------------------------
# 6. Retirement of NCEP R1 & GitHub Actions workflow hardening checks
# ---------------------------------------------------------------------------


def test_open_meteo_429_exponential_backoff_retries_and_succeeds():
    """Verify HTTP 429 triggers exponential backoff and succeeds once upstream recovers."""
    sleep_calls: list[float] = []
    attempts = {"count": 0}

    class _RateLimitedSession:
        def get(self, url: str, params: dict[str, Any] | None = None, **kwargs: Any) -> _FakeResponse:
            attempts["count"] += 1
            if attempts["count"] <= 2:
                return _FakeResponse(429)
            return _FakeResponse(
                200,
                json_data=[
                    {
                        "current": {
                            "time": "2026-12-10T14:00",
                            "shortwave_radiation": 400.0,
                            "direct_radiation": 300.0,
                            "uv_index": 6.5,
                            "cloud_cover": 20.0,
                        }
                    }
                ],
            )

    res = pipeline.batch_open_meteo_current(
        [12.3],
        [-69.1],
        pipeline.OPEN_METEO_FORECAST,
        "shortwave_radiation,uv_index,cloud_cover,direct_radiation",
        session=_RateLimitedSession(),
        sleep_fn=sleep_calls.append,
    )
    assert len(res) == 1
    assert res[0]["current"]["cloud_cover"] == 20.0
    assert attempts["count"] == 3
    assert sleep_calls == [2.0, 4.0]


def test_ncep_r1_completely_retired():
    """Verify build_historical_solar and NOAA NCEP R1 dswrf URL are fully removed."""
    assert not hasattr(pipeline, "build_historical_solar")
    assert not hasattr(pipeline, "NCEP_SOLAR_URL")
    src = (SCRIPTS_DIR / "fetch_realtime_and_solar.py").read_text(encoding="utf-8")
    assert "dswrf.sfc.mon.mean.nc" not in src
    assert "downloads.psl.noaa.gov" not in src
    assert "def build_historical_solar" not in src


def test_pages_workflow_hardened():
    """Verify .github/workflows/pages.yml uses uv sync --frozen, no || echo, no fetch_coralwatch.py."""
    wf_path = PROJECT_ROOT / ".github" / "workflows" / "pages.yml"
    assert wf_path.is_file(), "Missing .github/workflows/pages.yml"
    text = wf_path.read_text(encoding="utf-8")

    # Pinned uv setup and lockfile sync; zero unpinned pip installs
    assert "astral-sh/setup-uv@v5" in text
    assert "uv sync --frozen --no-dev" in text
    assert "pip install" not in text

    # No silent failure masking and no unlicensed CoralWatch scraper
    assert "|| echo" not in text
    assert "fetch_coralwatch.py" not in text

    # Mandatory pre-deploy pytest gate & bundle validation gate
    assert "pytest tests/test_science.py tests/test_geospatial.py tests/test_pipeline.py tests/test_security.py" in text
    assert "scripts/fetch_realtime_and_solar.py --realtime-only --force" in text
    assert "scripts/fetch_realtime_and_solar.py --validate-only" in text

    # Prohibited redistribution files blocked before Pages artifact upload
    assert "coralwatch_surveys.json" in text
    assert "unep_wcmc*" in text
    assert "THIRD_PARTY_NOTICES.md" in text
