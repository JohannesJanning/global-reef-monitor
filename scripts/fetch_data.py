"""Fetch real historical SST (NOAA ERSSTv5) and global coral reef datasets (UNEP-WCMC + NOAA CRW)."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)

ERSST_URL = "https://downloads.psl.noaa.gov/pub/Datasets/noaa.ersst.v5/sst.mnmean.nc"
CRW_STATIONS_URL = "https://coralreefwatch.noaa.gov/product/vs/CRW_RVS_Name_and_Marker_Location.xlsx"
UNEP_BASE = (
    "https://data-gis.unep-wcmc.org/server/rest/services/"
    "HabitatsAndBiotopes/Global_Distribution_of_Coral_Reefs/FeatureServer"
)


def download_file(url: str, dest: Path, chunk_size: int = 1024 * 1024) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[skip] {dest.name} already exists ({dest.stat().st_size / 1e6:.1f} MB)")
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"[download] {url} -> {dest.name}")
    with requests.get(url, stream=True, timeout=120) as resp:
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
                        print(f"  ... {downloaded / 1e6:.1f}/{total / 1e6:.1f} MB ({pct:.0f}%, {rate:.1f} MB/s)")
    tmp.rename(dest)
    print(f"[done] {dest.name} ({dest.stat().st_size / 1e6:.1f} MB in {time.time() - t0:.1f}s)")


def fetch_unep_layer(layer_id: int, dest: Path, is_polygon: bool) -> None:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"[skip] {dest.name} already exists ({dest.stat().st_size / 1e6:.2f} MB)")
        return

    session = requests.Session()
    count_resp = session.get(
        f"{UNEP_BASE}/{layer_id}/query",
        params={"where": "1=1", "returnCountOnly": "true", "f": "json"},
        timeout=60,
    )
    count_resp.raise_for_status()
    total_count = int(count_resp.json()["count"])
    print(f"[api] UNEP-WCMC Layer {layer_id} ({'polygons->centroids' if is_polygon else 'points'}): {total_count} records")

    records = []
    batch_size = 2000
    offset = 0
    while offset < total_count:
        params = {
            "where": "1=1",
            "outFields": "objectid,name,orig_name,gis_area_k,verif",
            "outSR": "4326",
            "orderByFields": "objectid ASC",
            "resultOffset": offset,
            "resultRecordCount": batch_size,
            "f": "json",
        }
        if is_polygon:
            params["returnGeometry"] = "false"
            params["returnCentroid"] = "true"
        else:
            params["returnGeometry"] = "true"

        for attempt in range(4):
            try:
                r = session.get(f"{UNEP_BASE}/{layer_id}/query", params=params, timeout=90)
                r.raise_for_status()
                payload = r.json()
                if "error" in payload:
                    raise RuntimeError(f"ArcGIS API error: {payload['error']}")
                break
            except Exception as exc:
                if attempt == 3:
                    raise
                wait = 2 * (attempt + 1)
                print(f"  [retry {attempt + 1}] offset={offset}: {exc} (waiting {wait}s)")
                time.sleep(wait)

        feats = payload.get("features", [])
        if not feats:
            break
        for feat in feats:
            attrs = feat.get("attributes") or {}
            geom = feat.get("centroid") if is_polygon else feat.get("geometry")
            if not geom or geom.get("x") is None or geom.get("y") is None:
                continue
            lon = float(geom["x"])
            lat = float(geom["y"])
            # Normalize longitude to [-180, 180]
            if lon > 180:
                lon -= 360
            elif lon < -180:
                lon += 360
            if not (-90 <= lat <= 90):
                continue
            records.append(
                {
                    "id": attrs.get("objectid"),
                    "lat": round(lat, 5),
                    "lon": round(lon, 5),
                    "name": attrs.get("name") or "",
                    "orig_name": attrs.get("orig_name") or "",
                    "area_km2": float(attrs.get("gis_area_k") or 0.0),
                    "source_layer": "polygon" if is_polygon else "point",
                }
            )
        offset += len(feats)
        print(f"  ... fetched {offset}/{total_count} (valid={len(records)})")
        if len(feats) < batch_size and not payload.get("exceededTransferLimit"):
            break

    with open(dest, "w", encoding="utf-8") as f:
        json.dump(records, f)
    print(f"[done] Saved {len(records)} records to {dest.name}")


def main() -> int:
    download_file(ERSST_URL, RAW_DIR / "sst.mnmean.nc")
    download_file(CRW_STATIONS_URL, RAW_DIR / "crw_virtual_stations.xlsx")
    fetch_unep_layer(0, RAW_DIR / "unep_wcmc_reefs_points.json", is_polygon=False)
    fetch_unep_layer(1, RAW_DIR / "unep_wcmc_reefs_polygons.json", is_polygon=True)
    print("\nAll raw datasets downloaded successfully.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
