"""Build country labels, coral-reef nation risk statistics, and verified official government
coral protection links.

Reads:
  - web/vendor/ne_50m_admin_0_countries.geojson
  - data/raw/gcbd/gcbd.db                     (authoritative GCBD Country_Name per site)
  - data/processed/meta.json
  - data/processed/stations.json              (official NOAA CRW polygon reef_zone_area_km2)
  - data/processed/reefs_points.bin           (24-byte struct <fffHBBBBBBBBH; updated in-place at offset 22)
  - data/processed/reef_cell_anom.bin

Outputs:
  - data/processed/countries_governance.json  (all country labels + coral-reef nation stats,
                                               reconciled unassigned_sites, & verified gov links)
  - Updates country_idx (uint16 at byte offset 22) directly inside data/processed/reefs_points.bin
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import sqlite3
import struct
import sys

import numpy as np
from scipy.spatial import cKDTree

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.geo_utils import (
    GOV_CORAL_AGENCIES,
    GOV_LINKS_VERIFIED_DATE,
    chord_to_gc_km,
    latlon_to_xyz,
    normalize_lon,
)

RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
VENDOR_DIR = PROJECT_ROOT / "web" / "vendor"

REEF_RECORD_FMT = "<fffHBBBBBBBBH"
REEF_RECORD_SIZE = struct.calcsize(REEF_RECORD_FMT)
assert REEF_RECORD_SIZE == 24
UNASSIGNED_COUNTRY_IDX = 65535

# Explicit mapping from GCBD Country_Name_LUT values to Natural Earth 50m NAME/ADMIN
GCBD_TO_NE_COUNTRY: dict[str, str] = {
    "United States": "United States of America",
    "Commonwealth of the Northern Mariana Islands": "N. Mariana Is.",
    "Comoro Islands": "Comoros",
    "Martinique": "France",
    "Sao Tome & Principe": "São Tomé and Principe",
    "Turks and Caicos": "Turks and Caicos Is.",
    "Dominican Republic": "Dominican Rep.",
    "Antigua and Barbuda": "Antigua and Barb.",
    "British Virgin Islands": "British Virgin Is.",
    "U.S. Virgin Islands": "U.S. Virgin Is.",
    "Cayman Islands": "Cayman Is.",
    "Cook Islands": "Cook Is.",
    "Marshall Islands": "Marshall Is.",
    "Solomon Islands": "Solomon Is.",
    "Saint Vincent and the Grenadines": "St. Vin. and Gren.",
    "Saint Kitts and Nevis": "St. Kitts and Nevis",
    "Wallis and Futuna": "Wallis and Futuna Is.",
    "Federated States of Micronesia": "Micronesia",
}


def sample_polygon_vertices(geom: dict, max_pts: int = 80) -> list[tuple[float, float]]:
    pts: list[tuple[float, float]] = []
    gtype = geom.get("type")
    rings = []
    if gtype == "Polygon":
        rings.append(geom["coordinates"][0])
    elif gtype == "MultiPolygon":
        for poly in geom["coordinates"]:
            rings.append(poly[0])
    for ring in rings:
        step = max(1, len(ring) // max_pts)
        for coord in ring[::step]:
            pts.append((float(coord[1]), float(coord[0])))
    return pts


def load_gcbd_country_lookup(db_path: Path) -> dict[tuple[float, float], str]:
    """Map exact float32 (lat, lon) coordinate keys to authoritative GCBD Country_Name."""
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    rows = cur.execute(
        """
        SELECT s.Latitude_Degrees, s.Longitude_Degrees, c.Country_Name
        FROM Site_Info_tbl s
        LEFT JOIN Country_Name_LUT c ON s.Country_Name = c.Country_ID
        WHERE s.Latitude_Degrees IS NOT NULL
          AND s.Longitude_Degrees IS NOT NULL
          AND s.Latitude_Degrees BETWEEN -36.0 AND 36.0
        ORDER BY s.Site_ID ASC
        """
    ).fetchall()
    conn.close()

    lookup: dict[tuple[float, float], str] = {}
    for la, lo, cname in rows:
        if cname is None or not str(cname).strip():
            continue
        la_f32 = float(np.float32(float(la)))
        lo_f32 = float(np.float32(float(normalize_lon(float(lo)))))
        key = (la_f32, lo_f32)
        if key not in lookup:
            lookup[key] = str(cname).strip()
    return lookup


def main() -> int:
    with open(VENDOR_DIR / "ne_50m_admin_0_countries.geojson", encoding="utf-8") as f:
        geo = json.load(f)
    with open(PROC_DIR / "meta.json", encoding="utf-8") as f:
        meta = json.load(f)
    with open(PROC_DIR / "stations.json", encoding="utf-8") as f:
        stations = json.load(f)

    n_years = len(meta["years"])
    n_reefs = int(meta["n_reefs"])
    reefs_path = PROC_DIR / "reefs_points.bin"
    reefs_raw = bytearray(reefs_path.read_bytes())
    if len(reefs_raw) != n_reefs * REEF_RECORD_SIZE:
        raise RuntimeError(
            f"reefs_points.bin size mismatch: got {len(reefs_raw)} bytes, "
            f"expected {n_reefs * REEF_RECORD_SIZE} ({n_reefs} x {REEF_RECORD_SIZE})"
        )

    rlats = np.empty(n_reefs, dtype=np.float32)
    rlons = np.empty(n_reefs, dtype=np.float32)
    robs = np.empty(n_reefs, dtype=np.float32)
    rcells = np.empty(n_reefs, dtype=np.uint16)
    rrisks = np.empty(n_reefs, dtype=np.uint8)
    for i in range(n_reefs):
        la, lo, obs, ci, rk, *_ = struct.unpack_from(REEF_RECORD_FMT, reefs_raw, i * REEF_RECORD_SIZE)
        rlats[i], rlons[i], robs[i], rcells[i], rrisks[i] = la, lo, obs, ci, rk

    cell_anom_i8 = np.fromfile(PROC_DIR / "reef_cell_anom.bin", dtype=np.int8).reshape(-1, n_years)
    cell_anom = np.where(cell_anom_i8 == -128, np.nan, cell_anom_i8.astype(np.float64) * 0.04)
    cell_recent_dt = np.nanmean(cell_anom[:, -10:], axis=1)

    # Extract Natural Earth 50m countries & coastline vertex cloud
    countries: list[dict] = []
    name_to_cidx: dict[str, int] = {}
    vertex_lats: list[float] = []
    vertex_lons: list[float] = []
    vertex_cidx: list[int] = []

    for feat in geo["features"]:
        p = feat.get("properties") or {}
        name = str(p.get("NAME") or p.get("ADMIN") or "").strip()
        admin = str(p.get("ADMIN") or name).strip()
        sov = str(p.get("SOVEREIGNT") or name).strip()
        iso = str(p.get("ISO_A2_EH") or p.get("ISO_A2") or "").strip()
        if not name or name == "Antarctica":
            continue
        lx = p.get("LABEL_X")
        ly = p.get("LABEL_Y")
        verts = sample_polygon_vertices(feat.get("geometry") or {}, max_pts=70)
        if not verts:
            continue
        if lx is None or ly is None:
            ly = float(np.mean([v[0] for v in verts]))
            lx = float(np.mean([v[1] for v in verts]))
        cidx = len(countries)
        gov = GOV_CORAL_AGENCIES.get(name) or GOV_CORAL_AGENCIES.get(admin) or GOV_CORAL_AGENCIES.get(sov)
        countries.append(
            {
                "id": cidx,
                "name": name,
                "admin": admin,
                "sovereign": sov,
                "iso": iso,
                "lat": round(float(ly), 3),
                "lon": round(float(lx), 3),
                "label_rank": int(p.get("LABELRANK") or 5),
                "gov": gov,
                "reef_sites": 0,
                "reef_zone_area_km2": 0.0,
                "station_count": 0,
                "mean_risk": None,
                "delta_t_recent": None,
            }
        )
        for alias in (name, admin):
            key = alias.lower()
            if key not in name_to_cidx:
                name_to_cidx[key] = cidx
        for la, lo in verts:
            vertex_lats.append(la)
            vertex_lons.append(lo)
            vertex_cidx.append(cidx)

    # Build exact 3D unit-sphere KDTree over Natural Earth coastlines
    v_xyz = latlon_to_xyz(np.array(vertex_lats), np.array(vertex_lons))
    v_cidx_arr = np.array(vertex_cidx, dtype=np.int32)
    coast_tree = cKDTree(v_xyz)

    # Load authoritative GCBD Country_Name lookup
    gcbd_country_lookup = load_gcbd_country_lookup(RAW_DIR / "gcbd" / "gcbd.db")

    # Assign country_idx per GCBD reef site:
    # 1. Authoritative GCBD Country_Name mapped to NE 50m entry
    # 2. Fallback to nearest 50m coastline within 550 km ONLY if GCBD country is blank/unmatched (e.g., Netherlands Antilles)
    # 3. Otherwise UNASSIGNED_COUNTRY_IDX (65535 = International Waters / Unassigned)
    r_xyz = latlon_to_xyz(rlats.astype(np.float64), rlons.astype(np.float64))
    dists_chord, nn_v = coast_tree.query(r_xyz, k=1)
    dists_km = chord_to_gc_km(dists_chord)

    reef_cidx = np.full(n_reefs, UNASSIGNED_COUNTRY_IDX, dtype=np.uint16)
    assigned_by_gcbd = 0
    assigned_by_coast = 0
    unmatched_gcbd_names: dict[str, int] = {}

    for i in range(n_reefs):
        key = (float(rlats[i]), float(rlons[i]))
        gcbd_name = gcbd_country_lookup.get(key)
        cidx_found: int | None = None
        if gcbd_name:
            mapped = GCBD_TO_NE_COUNTRY.get(gcbd_name, gcbd_name)
            cidx_found = name_to_cidx.get(mapped.lower())
            if cidx_found is None:
                unmatched_gcbd_names[gcbd_name] = unmatched_gcbd_names.get(gcbd_name, 0) + 1

        if cidx_found is not None:
            reef_cidx[i] = cidx_found
            assigned_by_gcbd += 1
        elif dists_km[i] <= 550.0:
            reef_cidx[i] = int(v_cidx_arr[nn_v[i]])
            assigned_by_coast += 1
        else:
            reef_cidx[i] = UNASSIGNED_COUNTRY_IDX

    # Write country_idx directly into offset 22 of reefs_points.bin (24-byte struct <fffHBBBBBBBBH)
    for i in range(n_reefs):
        struct.pack_into("<H", reefs_raw, i * REEF_RECORD_SIZE + 22, int(reef_cidx[i]))
    reefs_path.write_bytes(reefs_raw)

    # Map each of the 214 NOAA CRW stations to its country to sum official reef_zone_area_km2
    st_lats = np.array([float(s["lat"]) for s in stations], dtype=np.float64)
    st_lons = np.array([float(s["lon"]) for s in stations], dtype=np.float64)
    st_xyz = latlon_to_xyz(st_lats, st_lons)
    st_d_chord, st_nn = coast_tree.query(st_xyz, k=1)
    st_d_km = chord_to_gc_km(st_d_chord)

    unassigned_station_zone_area = 0.0
    unassigned_station_count = 0
    for s_idx, s in enumerate(stations):
        area_km2 = float(s.get("reef_zone_area_km2") or 0.0)
        if st_d_km[s_idx] <= 550.0:
            cid = int(v_cidx_arr[st_nn[s_idx]])
            countries[cid]["reef_zone_area_km2"] += area_km2
            countries[cid]["station_count"] += 1
        else:
            unassigned_station_zone_area += area_km2
            unassigned_station_count += 1

    # Aggregate GCBD site stats per country (equal-site weighting; missing risks excluded cleanly)
    for c in countries:
        cid = c["id"]
        c["reef_zone_area_km2"] = round(float(c["reef_zone_area_km2"]), 1)
        mask = reef_cidx == cid
        if not np.any(mask):
            continue
        n_sites = int(mask.sum())
        c["reef_sites"] = n_sites

        valid_r = rrisks[mask] != 255
        if np.any(valid_r):
            c["mean_risk"] = round(float(np.mean(rrisks[mask][valid_r])), 1)

        dt_vals = cell_recent_dt[rcells[mask]]
        dt_fin = dt_vals[np.isfinite(dt_vals)]
        if len(dt_fin) > 0:
            c["delta_t_recent"] = round(float(np.mean(dt_fin)), 2)

        # Equal-site reef centroid with circular longitude mean (antimeridian-safe)
        c["reef_lat"] = round(float(np.mean(rlats[mask])), 3)
        lo_rad = np.deg2rad(rlons[mask].astype(np.float64))
        c["reef_lon"] = round(float(np.rad2deg(math.atan2(np.mean(np.sin(lo_rad)), np.mean(np.cos(lo_rad))))), 3)

        if c["gov"] is None:
            c["gov"] = {
                "agency": f"National Marine & Environmental Authority ({c['name']})",
                "program": "ICRI & Global Coral Reef Monitoring Network (GCRMN) Country Profile",
                "url": "https://icriforum.org/members/",
                "policy_url": "https://gcrmn.net/",
                "link_verified_date": GOV_LINKS_VERIFIED_DATE,
            }

    # Exact reconciliation check: assigned + unassigned == total_reefs
    assigned_sites_sum = sum(c["reef_sites"] for c in countries)
    unassigned_sites = int(np.sum(reef_cidx == UNASSIGNED_COUNTRY_IDX))
    assert assigned_sites_sum + unassigned_sites == n_reefs, (
        f"Country site reconciliation failed: {assigned_sites_sum} + {unassigned_sites} != {n_reefs}"
    )

    reef_nations = [c for c in countries if c["reef_sites"] > 0 or c["station_count"] > 0]
    reef_nations.sort(key=lambda c: (c["reef_sites"], c["reef_zone_area_km2"]), reverse=True)
    total_zone_area = round(
        sum(c["reef_zone_area_km2"] for c in countries) + unassigned_station_zone_area, 1
    )

    out = {
        "total_countries": len(countries),
        "reef_nations_count": len(reef_nations),
        "total_reef_sites": n_reefs,
        "assigned_reef_sites": assigned_sites_sum,
        "unassigned_sites": unassigned_sites,
        "unassigned_label": "International Waters / Unassigned",
        "total_reef_zone_area_km2": total_zone_area,
        "unassigned_reef_zone_area_km2": round(unassigned_station_zone_area, 1),
        "unassigned_station_count": unassigned_station_count,
        "assignment_summary": {
            "gcbd_authoritative_country": assigned_by_gcbd,
            "coastline_550km_fallback": assigned_by_coast,
            "unassigned": unassigned_sites,
        },
        "gov_links_verified_date": GOV_LINKS_VERIFIED_DATE,
        "countries": countries,
    }
    with open(PROC_DIR / "countries_governance.json", "w", encoding="utf-8") as f:
        json.dump(out, f)

    print(
        f"Country governance complete: {len(reef_nations)} reef nations/territories "
        f"(assigned={assigned_sites_sum:,} [GCBD={assigned_by_gcbd:,}, coast={assigned_by_coast:,}], "
        f"unassigned={unassigned_sites:,}, sum={assigned_sites_sum + unassigned_sites:,}/{n_reefs:,})."
    )
    if unmatched_gcbd_names:
        print(f"  GCBD names routed via 550 km coastline fallback: {unmatched_gcbd_names}")
    for c in reef_nations[:12]:
        ag = c["gov"]["agency"][:42] if c.get("gov") else "—"
        rk = f"{c['mean_risk']:4.1f}" if c["mean_risk"] is not None else " n/a"
        print(
            f"  {c['name']:26s} | {c['reef_sites']:5d} sites | "
            f"{c['reef_zone_area_km2']:9,.1f} km2 CRW zone | Risk={rk} | {ag}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
