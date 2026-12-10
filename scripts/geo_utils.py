"""Authoritative geospatial utilities, coral province classification, 5 km satellite
sampling, coordinate QC, and verified government coral protection links.

All data-processing scripts in `scripts/` should import shared spherical geometry,
basin classification, satellite sampling, and governance metadata from this single
authoritative module.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# Constants: Earth geometry & binary missing-data sentinels
# ---------------------------------------------------------------------------

# IUGG mean Earth radius (km)
EARTH_RADIUS_KM: float = 6371.0088

# WGS84 ellipsoid constants for exact equal-area authalic latitude projection
_WGS84_A_KM: float = 6378.137
_WGS84_F: float = 1.0 / 298.257223563
_WGS84_E2: float = _WGS84_F * (2.0 - _WGS84_F)
_WGS84_E: float = math.sqrt(_WGS84_E2)


def _authalic_q(phi_rad: float) -> float:
    """Compute WGS84 authalic latitude helper q(phi)."""
    s = math.sin(phi_rad)
    return (1.0 - _WGS84_E2) * (
        s / (1.0 - _WGS84_E2 * s * s)
        - (1.0 / (2.0 * _WGS84_E)) * math.log((1.0 - _WGS84_E * s) / (1.0 + _WGS84_E * s))
    )


_WGS84_QP: float = _authalic_q(math.pi / 2.0)
# WGS84 authalic sphere radius (~6371.007181 km) whose surface area equals WGS84 ellipsoid
WGS84_AUTHALIC_RADIUS_KM: float = _WGS84_A_KM * math.sqrt(_WGS84_QP / 2.0)

# Explicit binary missing-data sentinels (never coerce missing ocean/reef pixels to 0.0)
DHW_MISSING_U8: int = 255
SSTA_MISSING_I8: int = -128
SST_MISSING_I8: int = -128
CLOUD_MISSING_U8: int = 255
UV_MISSING_U8: int = 255
WM2_MISSING_U8: int = 255

# ---------------------------------------------------------------------------
# 1. Spherical Geometry & Antimeridian-Safe Distances (GRM-09, GRM-05)
# ---------------------------------------------------------------------------


def normalize_lon(lon: float | np.ndarray) -> float | np.ndarray:
    """Normalize longitude(s) in degrees to the half-open interval [-180.0, 180.0)."""
    if np.ndim(lon) == 0:
        val = ((float(lon) + 180.0) % 360.0) - 180.0
        # Avoid IEEE -0.0
        return 0.0 if val == 0.0 else val
    arr = np.asarray(lon, dtype=np.float64)
    out = ((arr + 180.0) % 360.0) - 180.0
    out = np.where(out == 0.0, 0.0, out)
    return out


def haversine_km(
    lat1: float | np.ndarray,
    lon1: float | np.ndarray,
    lat2: float | np.ndarray,
    lon2: float | np.ndarray,
) -> float | np.ndarray:
    """Great-circle distance in km via the haversine formula.

    Supports both Python scalars and broadcasted NumPy arrays. Exact across the
    antimeridian (±180°) because longitude differences are explicitly wrapped to
    [-180°, 180°).
    """
    is_scalar = (
        np.ndim(lat1) == 0
        and np.ndim(lon1) == 0
        and np.ndim(lat2) == 0
        and np.ndim(lon2) == 0
    )

    la1 = np.deg2rad(np.asarray(lat1, dtype=np.float64))
    la2 = np.deg2rad(np.asarray(lat2, dtype=np.float64))
    dlon_deg = ((np.asarray(lon2, dtype=np.float64) - np.asarray(lon1, dtype=np.float64) + 180.0) % 360.0) - 180.0
    dlat = la2 - la1
    dlon = np.deg2rad(dlon_deg)

    a = np.sin(dlat / 2.0) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(dlon / 2.0) ** 2
    c = 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    dist = EARTH_RADIUS_KM * c
    return float(dist) if is_scalar else dist


def latlon_to_xyz(lat_deg: float | np.ndarray, lon_deg: float | np.ndarray) -> np.ndarray:
    """Convert geographic (lat, lon) in degrees to 3D unit-sphere Cartesian vectors.

    Using unit-sphere 3D vectors with `scipy.spatial.cKDTree` yields exact
    great-circle nearest-neighbor lookups (including across ±180° and all latitudes),
    avoiding flat-Earth Euclidean distortion in lat/lon space.

    Returns shape `(3,)` for scalar inputs, `(N, 3)` for 1D arrays, or `(..., 3)` in general.
    """
    la = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    lo = np.deg2rad(np.asarray(lon_deg, dtype=np.float64))
    cos_la = np.cos(la)
    x = cos_la * np.cos(lo)
    y = cos_la * np.sin(lo)
    z = np.sin(la)
    return np.stack([x, y, z], axis=-1)


def chord_to_gc_km(chord_dist: float | np.ndarray) -> float | np.ndarray:
    """Convert Euclidean chord distance on the unit sphere to great-circle distance in km."""
    is_scalar = np.ndim(chord_dist) == 0
    half = np.clip(np.asarray(chord_dist, dtype=np.float64) * 0.5, 0.0, 1.0)
    dist = 2.0 * EARTH_RADIUS_KM * np.arcsin(half)
    return float(dist) if is_scalar else dist


def gc_km_to_chord(dist_km: float | np.ndarray) -> float | np.ndarray:
    """Convert great-circle distance in km to unit-sphere chord distance (for cKDTree radii)."""
    is_scalar = np.ndim(dist_km) == 0
    ang = np.clip(np.asarray(dist_km, dtype=np.float64) / (2.0 * EARTH_RADIUS_KM), 0.0, math.pi / 2.0)
    chord = 2.0 * np.sin(ang)
    return float(chord) if is_scalar else chord


def _geodetic_to_authalic_rad(lat_deg: float) -> float:
    """Convert geodetic latitude (degrees) to WGS84 authalic latitude (radians)."""
    phi = math.radians(max(-90.0, min(90.0, float(lat_deg))))
    sin_beta = max(-1.0, min(1.0, _authalic_q(phi) / _WGS84_QP))
    return math.asin(sin_beta)


def _ring_geodesic_area_km2(ring: list[list[float]] | list[tuple[float, ...]]) -> float:
    """Compute unsigned geodesic area (km²) of a single GeoJSON linear ring.

    Projects vertices to the equal-area WGS84 authalic sphere and integrates
    exact spherical excess of each edge relative to the equator using symmetric
    North/South polar triangles (van Oosterom & Strackee solid-angle formula).
    Each edge delta-longitude is wrapped to [-180°, 180°), making antimeridian
    crossings exact without splitting polygons.
    """
    if len(ring) < 3:
        return 0.0

    pts = list(ring)
    if pts[0][0] != pts[-1][0] or pts[0][1] != pts[-1][1]:
        pts.append(pts[0])

    total_sr = 0.0
    for k in range(len(pts) - 1):
        lon1, lat1 = float(pts[k][0]), float(pts[k][1])
        lon2, lat2 = float(pts[k + 1][0]), float(pts[k + 1][1])

        b1 = _geodetic_to_authalic_rad(lat1)
        b2 = _geodetic_to_authalic_rad(lat2)
        dlon = math.radians(((lon2 - lon1 + 180.0) % 360.0) - 180.0)
        if dlon == 0.0:
            continue

        x1, z1 = math.cos(b1), math.sin(b1)
        x2 = math.cos(b2) * math.cos(dlon)
        y2 = math.cos(b2) * math.sin(dlon)
        z2 = math.sin(b2)
        dot12 = x1 * x2 + z1 * z2
        num = x1 * y2  # cos(b1) * cos(b2) * sin(dlon)

        if b1 + b2 >= 0.0:
            den_n = 1.0 + dot12 + z1 + z2
            omega_n = 2.0 * math.atan2(num, den_n) if den_n > 1e-15 else 0.0
            total_sr += dlon - omega_n
        else:
            den_s = 1.0 + dot12 - z1 - z2
            omega_s = 2.0 * math.atan2(num, den_s) if den_s > 1e-15 else 0.0
            total_sr += omega_s - dlon

    area_sr = abs(total_sr) % (4.0 * math.pi)
    if area_sr > 2.0 * math.pi:
        area_sr = 4.0 * math.pi - area_sr
    return area_sr * WGS84_AUTHALIC_RADIUS_KM * WGS84_AUTHALIC_RADIUS_KM


def geodesic_polygon_area_km2(geojson_geom: dict[str, Any] | None) -> float:
    """Compute equal-area geodesic surface area in km² for a GeoJSON Polygon or MultiPolygon.

    Supports exterior rings minus interior holes, clockwise or counter-clockwise
    winding, 2D or 3D coordinates, GeoJSON Feature wrappers, and antimeridian-crossing
    rings.
    """
    if not geojson_geom:
        return 0.0

    geom = geojson_geom
    if geom.get("type") == "Feature":
        geom = geom.get("geometry") or {}

    gtype = geom.get("type")
    coords = geom.get("coordinates")
    if not coords:
        return 0.0

    if gtype == "Polygon":
        outer = _ring_geodesic_area_km2(coords[0])
        holes = sum(_ring_geodesic_area_km2(hole) for hole in coords[1:])
        return max(0.0, outer - holes)

    if gtype == "MultiPolygon":
        total = 0.0
        for poly in coords:
            if not poly:
                continue
            outer = _ring_geodesic_area_km2(poly[0])
            holes = sum(_ring_geodesic_area_km2(hole) for hole in poly[1:])
            total += max(0.0, outer - holes)
        return total

    raise ValueError(f"Unsupported GeoJSON geometry type for geodesic area: {gtype!r}")


# ---------------------------------------------------------------------------
# 2. Authoritative Ocean Basin / Coral Province Classification (GRM-04)
# ---------------------------------------------------------------------------

BASINS: list[str] = [
    "Coral Triangle & SE Asia",
    "Western & Central Pacific",
    "Australia & GBR",
    "Indian Ocean",
    "Atlantic & Caribbean",
    "Red Sea & Middle East",
    "Eastern Pacific",
]
BASIN_TO_ID: dict[str, int] = {b: i for i, b in enumerate(BASINS)}

# Official NOAA CRW `vs_polygons.json` `ts_fig` region slug -> canonical coral province.
# Note on overlapping Coral Triangle / Melanesia stations in NOAA CRW:
#   - `West Papua` and `Papua New Guinea` appear in NOAA's Coral Triangle / Melanesia
#     overlap; both are founding CTI-CFF members within the Veron et al. (2009) Coral
#     Triangle boundary and are deterministically assigned to "Coral Triangle & SE Asia".
#   - `Solomon Islands` is assigned to "Western & Central Pacific" when routed via the
#     Melanesia slug (consistent with its Melanesian archipelago coordinates >156°E) and
#     documented explicitly below.
#   - `Torres Strait` is deterministically assigned to "Australia & GBR" regardless of
#     upstream slug.
CRW_REGION_TO_BASIN: dict[str, str] = {
    "eastern_pacific": "Eastern Pacific",
    "caribbean": "Atlantic & Caribbean",
    "florida": "Atlantic & Caribbean",
    "gulf_of_america": "Atlantic & Caribbean",
    "gulf_of_mexico": "Atlantic & Caribbean",
    "brazil": "Atlantic & Caribbean",
    "other_atlantic": "Atlantic & Caribbean",
    "eastern_atlantic": "Atlantic & Caribbean",
    "great_barrier_reef": "Australia & GBR",
    "other_australia": "Australia & GBR",
    "coral_triangle": "Coral Triangle & SE Asia",
    "east_asia": "Coral Triangle & SE Asia",
    "other_southeast_asia": "Coral Triangle & SE Asia",
    "melanesia": "Western & Central Pacific",
    "micronesia": "Western & Central Pacific",
    "polynesia": "Western & Central Pacific",
    "us_pacific_remote": "Western & Central Pacific",
    "middle_east": "Red Sea & Middle East",
    "south_asia": "Indian Ocean",
    "western_indian_ocean": "Indian Ocean",
}

# Explicit station-level overrides for NOAA CRW cross-boundary / overlapping stations:
#   - West Papua & Papua New Guinea: CTI-CFF & Coral Triangle scientific definition.
#   - Torres Strait: Australian marine jurisdiction / Northern GBR transition.
_CRW_STATION_OVERRIDES: dict[str, str] = {
    "west papua": "Coral Triangle & SE Asia",
    "papua new guinea": "Coral Triangle & SE Asia",
    "torres strait": "Australia & GBR",
}


def map_crw_region_to_basin(crw_region_slug: str, station_name: str = "") -> str:
    """Map an official NOAA CRW `vs_polygons.json` `ts_fig` region slug to a canonical basin.

    Accepts either a bare slug (e.g. `"eastern_pacific"`) or a full `ts_fig` relative
    path (e.g. `"eastern_pacific/galapagos.png"`).

    Overlapping Coral Triangle / Melanesia rule:
      - `West Papua` and `Papua New Guinea` always map to `"Coral Triangle & SE Asia"`
        per CTI-CFF and Veron et al. (2009) Coral Triangle boundaries.
      - `Solomon Islands` follows its NOAA slug (`"melanesia"` -> `"Western & Central Pacific"`,
        `"coral_triangle"` -> `"Coral Triangle & SE Asia"`).
      - `Torres Strait` always maps to `"Australia & GBR"`.
      - All `eastern_pacific` stations map to `"Eastern Pacific"`.
    """
    slug = (crw_region_slug or "").strip().lower()
    if "/" in slug:
        slug = slug.split("/", 1)[0]

    sname = (station_name or "").strip().lower()
    if sname in _CRW_STATION_OVERRIDES:
        return _CRW_STATION_OVERRIDES[sname]

    if slug in CRW_REGION_TO_BASIN:
        return CRW_REGION_TO_BASIN[slug]

    raise ValueError(f"Unknown NOAA CRW region slug: {crw_region_slug!r} (station={station_name!r})")


# Exact piecewise North / Central / Isthmus of Panama / South America Continental Divide
# polyline as (lat_deg, lon_deg) ordered from North to South.
# Captures both N-S cordilleras (Sierra Madre, Andes) and W-E isthmuses (Tehuantepec, Panama)
# so Pacific reefs (Galápagos, Panama Pacific, Costa Rica Pacific, Isla del Coco, Colombia
# Pacific, Ecuador Pacific, Baja/Mexico Pacific, El Salvador) separate cleanly from Atlantic
# & Caribbean reefs (Panama Atlantic, Costa Rica Atlantic, Belize, Quintana Roo, Veracruz,
# Colombia Atlantic).
AMERICAS_CONTINENTAL_DIVIDE: tuple[tuple[float, float], ...] = (
    (60.0, -135.0),
    (50.0, -115.0),
    (31.5, -108.5),   # Chihuahua / Sonora border
    (28.0, -107.0),   # Sierra Madre Occidental
    (24.0, -104.5),   # Durango
    (20.5, -100.5),   # Central Mexican Plateau
    (19.0, -98.0),    # Pico de Orizaba / Puebla ridge (west of Veracruz)
    (17.0, -94.8),    # Isthmus of Tehuantepec (north of Huatulco, south of Gulf of Mexico)
    (15.5, -92.2),    # Sierra Madre de Chiapas
    (14.8, -90.5),    # Guatemala Highlands (south of Belize / Gulf of Honduras)
    (14.2, -88.0),    # Honduras / El Salvador divide
    (13.2, -86.2),    # Nicaragua Highlands
    (11.5, -85.3),    # Rivas Isthmus / Lake Nicaragua
    (10.2, -84.1),    # Cordillera Central, Costa Rica
    (9.4, -83.1),     # Cordillera de Talamanca, Costa Rica
    (8.85, -82.4),    # Chiriquí / Bocas del Toro divide, Panama
    (8.65, -80.8),    # Veraguas Central Cordillera, Panama
    (9.05, -79.6),    # Panama Canal / Gatún divide
    (9.05, -78.7),    # Cordillera de San Blas (south of Panama Atlantic East 9.20°N, north of Gulf of Panama 8.18°N)
    (8.65, -77.6),    # Serranía del Darién (west of Gulf of Urabá)
    (8.0, -77.1),     # Atrato / Chocó divide, Colombia
    (5.5, -76.2),     # Western Cordillera, Colombia
    (1.5, -77.0),     # Southern Colombia Andes (east of Gorgona / Tumaco)
    (-1.5, -78.5),    # Ecuador Andes (east of Ecuador Pacific & Galápagos)
    (-6.0, -78.5),    # Northern Peru Andes
    (-15.0, -71.0),   # Southern Peru / Altiplano
    (-25.0, -68.5),   # Chile / Argentina Andes
    (-56.0, -68.0),   # Cape Horn
    (-90.0, -68.0),
)

# Closed Eastern Pacific polygon in (lon, lat) space bounded east by the Continental Divide
# and west by the Eastern / Central Pacific meridian (-120°W).
_EASTERN_PACIFIC_POLYGON: tuple[tuple[float, float], ...] = tuple(
    [(lon, lat) for lat, lon in AMERICAS_CONTINENTAL_DIVIDE]
    + [(-120.0, -90.0), (-120.0, 60.0)]
)


def _point_in_polygon(x: float, y: float, polygon: tuple[tuple[float, float], ...]) -> bool:
    """Ray-casting point-in-polygon test in 2D (lon, lat) coordinates."""
    inside = False
    n = len(polygon)
    j = n - 1
    for i in range(n):
        xi, yi = polygon[i]
        xj, yj = polygon[j]
        if ((yi > y) != (yj > y)) and (x < (xj - xi) * (y - yi) / (yj - yi) + xi):
            inside = not inside
        j = i
    return inside


def classify_basin_accurate(lat: float, lon: float) -> str:
    """Classify an arbitrary (lat, lon) coordinate into one of the 7 canonical coral provinces.

    Uses the exact piecewise Americas Continental Divide polyline to separate Eastern
    Pacific from Atlantic & Caribbean across Mexico, Central America, the Isthmus of
    Panama, and South America, and accurately resolves Torres Strait, Papua New Guinea,
    Coral Triangle, Red Sea & Middle East, Indian Ocean, Australia & GBR, and Western &
    Central Pacific boundaries.
    """
    lat_f = float(lat)
    lon_f = float(normalize_lon(float(lon)))

    # Central Pacific west of -120°W (Hawaii, Tahiti, Pitcairn, Samoa, Line Islands)
    if lon_f < -120.0:
        return "Western & Central Pacific"

    # Americas, Eastern Pacific, and Atlantic & Caribbean (-120°W to +20°E)
    if -120.0 <= lon_f <= 20.0:
        if _point_in_polygon(lon_f, lat_f, _EASTERN_PACIFIC_POLYGON):
            return "Eastern Pacific"
        return "Atlantic & Caribbean"

    # Red Sea, Gulf of Aden, Persian Gulf & Arabian Sea (Oman/Yemen/Djibouti)
    if 30.0 <= lon_f <= 62.0 and lat_f >= 10.5:
        return "Red Sea & Middle East"

    # Indian Ocean (East Africa, Madagascar, Seychelles, Maldives, Chagos, Sri Lanka, Andaman)
    if 20.0 < lon_f < 98.0:
        return "Indian Ocean"

    # Open eastern Indian Ocean south of Java / west of Australia
    if 98.0 <= lon_f < 110.0 and lat_f < -11.0:
        return "Indian Ocean"

    # Torres Strait (explicitly Australia & GBR; checked before PNG & Coral Triangle)
    if -11.5 <= lat_f <= -9.0 and 141.0 <= lon_f <= 145.0:
        return "Australia & GBR"

    # Papua New Guinea (CTI-CFF Coral Triangle; bounded north at equator so Guam/FSM stay W&C Pacific)
    if -11.5 <= lat_f <= 0.0 and 140.0 <= lon_f <= 156.0:
        return "Coral Triangle & SE Asia"

    # Core Coral Triangle & SE/East Asia (Indonesia, Philippines, Malaysia, Ryukyu, Taiwan, Vietnam)
    if 98.0 <= lon_f <= 141.0 and lat_f >= -11.0:
        return "Coral Triangle & SE Asia"

    # Australia, Great Barrier Reef, Ningaloo, Coral Sea & Lord Howe Island
    if 110.0 <= lon_f <= 161.0 and lat_f < -11.0:
        return "Australia & GBR"

    # Remaining Western & Central Pacific (Fiji, Solomon Islands, Vanuatu, New Caledonia, Micronesia, Polynesia)
    return "Western & Central Pacific"


# ---------------------------------------------------------------------------
# 3. Antimeridian-Safe 5 km Satellite Sampling (GRM-08)
# ---------------------------------------------------------------------------


def sample_grid_5km(
    arr: np.ndarray,
    lat_deg: float,
    lon_deg: float,
    max_radius_px: int = 3,
    reducer: str = "mean",
) -> tuple[float | None, float | None, str]:
    """Sample a global NOAA CRW 5 km (3600 x 7200) north-to-south satellite grid.

    - Longitude indices wrap modulo `n_lon` (`7200`) across the antimeridian (±180°);
      never clips at column `0` or `7199`.
    - Checks the exact 5 km pixel `(i, j)` first -> returns `(val, 0.0, "exact_5km")`.
    - If `(i, j)` is land/NaN, searches up to `max_radius_px` (default `3`, ±15 km)
      and selects ONLY the nearest valid ocean pixel(s) by great-circle distance,
      returning `(val, dist_km, f"coastal_neighbor_{dist_km:.0f}km")`.
    - If no valid ocean pixel exists within `max_radius_px`, returns
      `(None, None, "missing")` — never coerces missing data to `0.0`.
    """
    if arr.ndim != 2:
        raise ValueError(f"Expected 2D satellite grid array, got shape {arr.shape}")
    if max_radius_px < 0:
        raise ValueError(f"max_radius_px must be >= 0, got {max_radius_px}")
    if reducer not in ("mean", "max", "min", "median"):
        raise ValueError(f"Unsupported reducer {reducer!r}; expected one of 'mean', 'max', 'min', 'median'")

    n_lat, n_lon = arr.shape
    dlat = 180.0 / n_lat   # 0.05 deg for 3600 rows
    dlon = 360.0 / n_lon   # 0.05 deg for 7200 cols
    lat0 = 90.0 - 0.5 * dlat    # 89.975
    lon0 = -180.0 + 0.5 * dlon  # -179.975

    lat_f = float(np.clip(lat_deg, -90.0, 90.0))
    lon_f = float(normalize_lon(float(lon_deg)))

    i = int(np.clip(round((lat0 - lat_f) / dlat), 0, n_lat - 1))
    j = int(round((lon_f - lon0) / dlon)) % n_lon

    exact_val = arr[i, j]
    if np.isfinite(exact_val):
        return float(exact_val), 0.0, "exact_5km"

    if max_radius_px == 0:
        return None, None, "missing"

    # Collect all finite water pixels within the ±max_radius_px window, wrapping longitude modulo n_lon
    candidates: list[tuple[float, float]] = []
    for di in range(-max_radius_px, max_radius_px + 1):
        ni = i + di
        if ni < 0 or ni >= n_lat:
            continue
        pix_lat = lat0 - ni * dlat
        for dj in range(-max_radius_px, max_radius_px + 1):
            if di == 0 and dj == 0:
                continue
            nj = (j + dj) % n_lon
            v = arr[ni, nj]
            if not np.isfinite(v):
                continue
            pix_lon = lon0 + nj * dlon
            dist_km = float(haversine_km(lat_f, lon_f, pix_lat, pix_lon))
            candidates.append((dist_km, float(v)))

    if not candidates:
        return None, None, "missing"

    min_dist = min(d for d, _ in candidates)
    # Retain only the nearest valid pixel(s) (allowing floating-point tie tolerance of 1e-6 km)
    nearest_vals = [v for d, v in candidates if d <= min_dist + 1e-6]

    if reducer == "mean":
        val = float(np.mean(nearest_vals))
    elif reducer == "max":
        val = float(np.max(nearest_vals))
    elif reducer == "min":
        val = float(np.min(nearest_vals))
    else:
        val = float(np.median(nearest_vals))

    return val, min_dist, f"coastal_neighbor_{min_dist:.0f}km"


# ---------------------------------------------------------------------------
# 4. Reef Spatial Quality Control & Duplicate Detection (GRM-05, GRM-18)
# ---------------------------------------------------------------------------


def validate_reef_coordinates(
    lats: list[float] | np.ndarray,
    lons: list[float] | np.ndarray,
) -> dict[str, Any]:
    """Validate warm-water coral reef coordinates for range, anomalies, and duplicates.

    Checks:
      1. Finite numeric coordinates.
      2. Valid geographic range: latitude in [-90, 90], longitude in [-180, 180].
      3. Warm-water coral belt: |lat| <= 36.0° (flags cold-water anomalies).
      4. Suspect mid-ocean South Atlantic region: -35.0 <= lat <= 0.0 and -25.0 <= lon <= 15.0
         (catches known UNEP-WCMC v4.1 centroid artifacts such as (-17.36, -12.39)).
      5. Exact coordinate duplicate detection.
    """
    lat_arr = np.asarray(lats, dtype=np.float64)
    lon_arr = np.asarray(lons, dtype=np.float64)
    if lat_arr.ndim != 1 or lon_arr.ndim != 1 or len(lat_arr) != len(lon_arr):
        raise ValueError("lats and lons must be 1D sequences of equal length")

    n = len(lat_arr)
    non_finite_indices: list[int] = []
    out_of_range_indices: list[int] = []
    cold_water_indices: list[int] = []
    south_atlantic_anomaly_indices: list[int] = []
    duplicate_indices: list[int] = []

    seen: dict[tuple[float, float], int] = {}
    for idx in range(n):
        la = float(lat_arr[idx])
        lo = float(lon_arr[idx])

        if not (math.isfinite(la) and math.isfinite(lo)):
            non_finite_indices.append(idx)
            continue

        if la < -90.0 or la > 90.0 or lo < -180.0 or lo > 180.0:
            out_of_range_indices.append(idx)
            continue

        if abs(la) > 36.0:
            cold_water_indices.append(idx)

        if -35.0 <= la <= 0.0 and -25.0 <= lo <= 15.0:
            south_atlantic_anomaly_indices.append(idx)

        key = (la, lo)
        if key in seen:
            duplicate_indices.append(idx)
        else:
            seen[key] = idx

    suspect_set = (
        set(non_finite_indices)
        | set(out_of_range_indices)
        | set(cold_water_indices)
        | set(south_atlantic_anomaly_indices)
    )
    suspect_indices = sorted(suspect_set)
    invalid_or_dup = suspect_set | set(duplicate_indices)

    return {
        "total": n,
        "valid_count": n - len(invalid_or_dup),
        "is_valid": len(invalid_or_dup) == 0,
        "non_finite_indices": non_finite_indices,
        "out_of_range_indices": out_of_range_indices,
        "cold_water_indices": cold_water_indices,
        "south_atlantic_anomaly_indices": south_atlantic_anomaly_indices,
        "duplicate_indices": duplicate_indices,
        "duplicate_count": len(duplicate_indices),
        "suspect_indices": suspect_indices,
    }


# ---------------------------------------------------------------------------
# 5. Verified Government Coral Protection URLs (GRM-16)
# ---------------------------------------------------------------------------

GOV_LINKS_VERIFIED_DATE: str = "2026-12-10"

# Authoritative official government & national coral reef protection agencies / policies.
# All confirmed broken URLs from the 2026-12 audit (Vanuatu, Puerto Rico, Japan,
# United States of America, New Caledonia, Sri Lanka) have been replaced with live
# HTTP-200 verified official URLs.
GOV_CORAL_AGENCIES: dict[str, dict[str, str]] = {
    "Australia": {
        "agency": "Great Barrier Reef Marine Park Authority (Reef Authority)",
        "program": "Reef 2050 Long-Term Sustainability Plan",
        "url": "https://www2.gbrmpa.gov.au/",
        "policy_url": "https://www.dcceew.gov.au/parks-heritage/great-barrier-reef/reef-2050",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Indonesia": {
        "agency": "Ministry of Marine Affairs and Fisheries (KKP)",
        "program": "Coral Triangle Initiative (CTI-CFF) & National MPA Network",
        "url": "https://kkp.go.id/",
        "policy_url": "https://coraltriangleinitiative.org/country/indonesia",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Philippines": {
        "agency": "DENR Biodiversity Management Bureau (BMB) & BFAR",
        "program": "National Coral Reef Conservation & CTI-CFF Philippines",
        "url": "https://bmb.gov.ph/",
        "policy_url": "https://coraltriangleinitiative.org/country/philippines",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "United States of America": {
        "agency": "NOAA Coral Reef Conservation Program (CRCP)",
        "program": "U.S. Coral Reef Task Force & Mission: Iconic Reefs",
        "url": "https://coralreef.noaa.gov/",
        "policy_url": "https://taskforce.coralreef.noaa.gov/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Papua New Guinea": {
        "agency": "Conservation and Environment Protection Authority (CEPA)",
        "program": "Coral Triangle Initiative PNG National Plan of Action",
        "url": "https://www.pngcepa.com/",
        "policy_url": "https://coraltriangleinitiative.org/country/papua-new-guinea",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Fiji": {
        "agency": "Ministry of Fisheries & Ministry of Environment, Fiji",
        "program": "Fiji Locally Managed Marine Areas (FLMMA) & 30% MPA Target",
        "url": "https://www.fisheries.gov.fj/",
        "policy_url": "https://icriforum.org/members/fiji/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Maldives": {
        "agency": "Maldives Marine Research Institute (MMRI) & EPA",
        "program": "National Coral Reef Monitoring & Protected Areas Network",
        "url": "https://www.mmri.gov.mv/",
        "policy_url": "https://www.epa.gov.mv/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Saudi Arabia": {
        "agency": "SHAMS — General Organization for Conservation of Coral Reefs & Turtles in the Red Sea",
        "program": "Saudi Green Initiative & Red Sea Coral Conservation Strategy",
        "url": "https://shams.gov.sa/",
        "policy_url": "https://www.mewa.gov.sa/en/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Egypt": {
        "agency": "Egyptian Environmental Affairs Agency (EEAA)",
        "program": "Red Sea Marine Parks & Ras Mohammed National Park",
        "url": "https://www.eeaa.gov.eg/",
        "policy_url": "https://icriforum.org/members/egypt/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "France": {
        "agency": "IFRECOR (French Initiative for Coral Reefs) & OFB",
        "program": "National Action Plan for Overseas Coral Reefs (New Caledonia, French Polynesia, Réunion, Antilles)",
        "url": "https://ifrecor.fr/",
        "policy_url": "https://www.ofb.gouv.fr/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "New Caledonia": {
        "agency": "Natural Park of the Coral Sea & IFRECOR New Caledonia",
        "program": "UNESCO Lagoons of New Caledonia Management Plan",
        "url": "https://mer-de-corail.gouv.nc/",
        "policy_url": "https://ifrecor.fr/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "French Polynesia": {
        "agency": "Direction de l'Environnement (DIREN) & IFRECOR Polynesia",
        "program": "Tainui Atea Managed Marine Area & Reef Monitoring",
        "url": "https://www.service-public.pf/diren/",
        "policy_url": "https://ifrecor.fr/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Mexico": {
        "agency": "CONANP (National Commission of Natural Protected Areas)",
        "program": "Mesoamerican Barrier Reef System (MAR) & Reef National Parks",
        "url": "https://www.gob.mx/conanp",
        "policy_url": "https://icriforum.org/members/mexico/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Belize": {
        "agency": "Belize Fisheries Department & Coastal Zone Management Authority",
        "program": "Belize Barrier Reef Reserve System (UNESCO) Conservation",
        "url": "https://fisheries.gov.bz/",
        "policy_url": "https://www.coastalzonebelize.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Bahamas": {
        "agency": "Department of Marine Resources & Bahamas National Trust",
        "program": "Bahamas Protected Marine Parks Network",
        "url": "https://bnt.bs/",
        "policy_url": "https://www.bahamas.gov.bs/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Cuba": {
        "agency": "National Center of Protected Areas (CNAP) — CITMA",
        "program": "Jardines de la Reina & National Coral Reef Conservation",
        "url": "https://www.snap.cu/",
        "policy_url": "https://icriforum.org/members/cuba/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Japan": {
        "agency": "Ministry of the Environment — International Coral Reef Research & Monitoring Center",
        "program": "Coral Reef Ecosystem Conservation Action Plan (Okinawa / Sekisei Lagoon)",
        "url": "https://www.env.go.jp/en/nature/",
        "policy_url": "https://icriforum.org/members/japan/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Malaysia": {
        "agency": "Department of Fisheries Malaysia (Marine Park & Resource Management)",
        "program": "Coral Triangle Initiative Malaysia & Marine Parks Network",
        "url": "https://www.dof.gov.my/",
        "policy_url": "https://coraltriangleinitiative.org/country/malaysia",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Thailand": {
        "agency": "Department of Marine and Coastal Resources (DMCR)",
        "program": "Andaman & Gulf of Thailand Coral Reef Restoration & Bleaching Response",
        "url": "https://www.dmcr.go.th/",
        "policy_url": "https://icriforum.org/members/thailand/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "India": {
        "agency": "National Centre for Sustainable Coastal Management (NCSCM / MoEFCC)",
        "program": "Gulf of Mannar, Lakshadweep, Andaman & Kutch Coral Conservation",
        "url": "https://ncscm.res.in/",
        "policy_url": "https://moef.gov.in/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Seychelles": {
        "agency": "Seychelles Parks and Gardens Authority (SPGA) & SeyCCAT",
        "program": "Seychelles Marine Spatial Plan (30% Ocean Protection)",
        "url": "https://www.spga.gov.sc/",
        "policy_url": "https://seyccat.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Tanzania": {
        "agency": "Marine Parks and Reserves Unit (MPRU) & Zanzibar Dept. of Marine Conservation",
        "program": "Mafia Island, Mnazi Bay & Pemba Coral Reef Protection",
        "url": "https://www.marineparks.go.tz/",
        "policy_url": "https://icriforum.org/members/tanzania/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Kenya": {
        "agency": "Kenya Wildlife Service (KWS) & KMFRI",
        "program": "Watamu, Malindi, Kisite-Mpunguti Marine National Parks",
        "url": "https://www.kws.go.ke/",
        "policy_url": "https://www.kmfri.go.ke/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Madagascar": {
        "agency": "Ministry of Environment & Sustainable Development (MEDD)",
        "program": "Western Indian Ocean Coral Reef Conservation & LMMAs",
        "url": "https://www.environnement.mg/",
        "policy_url": "https://icriforum.org/members/madagascar/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Mozambique": {
        "agency": "National Administration of Conservation Areas (ANAC)",
        "program": "Bazaruto & Quirimbas Marine National Parks",
        "url": "https://www.anac.gov.mz/",
        "policy_url": "https://gcrmn.net/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Mauritius": {
        "agency": "Mauritius Oceanography Institute (MOI) & Ministry of Blue Economy",
        "program": "Coral Farming & Lagoon Marine Protected Areas",
        "url": "https://moi.govmu.org/",
        "policy_url": "https://blueconomy.govmu.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Palau": {
        "agency": "Palau International Coral Reef Center (PICRC) & MNRET",
        "program": "Palau National Marine Sanctuary (80% EEZ No-Take)",
        "url": "https://picrc.org/",
        "policy_url": "https://www.palaugov.pw/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Solomon Islands": {
        "agency": "Ministry of Environment, Climate Change, Disaster Management & Meteorology",
        "program": "Coral Triangle Initiative Solomon Islands National Plan",
        "url": "https://www.mecdm.gov.sb/",
        "policy_url": "https://coraltriangleinitiative.org/country/solomon-islands",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Vanuatu": {
        "agency": "Department of Environmental Protection & Conservation (DEPC)",
        "program": "Vanuatu National Ocean Policy & Community Marine Reserves",
        "url": "https://environment.gov.vu/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Micronesia": {
        "agency": "FSM Department of Resources & Development",
        "program": "Micronesia Challenge 2030 (50% Marine Conservation)",
        "url": "https://rd.gov.fm/",
        "policy_url": "https://www.micronesiachallenge.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Marshall Islands": {
        "agency": "Marshall Islands Marine Resources Authority (MIMRA)",
        "program": "Reimaanlok National Conservation Area Plan",
        "url": "https://www.rmimimra.com/",
        "policy_url": "https://www.micronesiachallenge.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Kiribati": {
        "agency": "Ministry of Environment, Lands & Agricultural Development (MELAD)",
        "program": "Phoenix Islands Protected Area (PIPA) & Marine Conservation",
        "url": "https://www.melad.gov.ki/",
        "policy_url": "https://www.phoenixislands.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Tonga": {
        "agency": "Department of Environment (MEIDECC) & Ministry of Fisheries",
        "program": "Tonga Special Management Areas (SMAs) & Marine Spatial Plan",
        "url": "https://www.tongafish.gov.to/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Brazil": {
        "agency": "ICMBio — Chico Mendes Institute for Biodiversity Conservation",
        "program": "National Action Plan for Coral Environments (PAN Corais) & Abrolhos Park",
        "url": "https://www.gov.br/icmbio/",
        "policy_url": "https://icriforum.org/members/brazil/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Colombia": {
        "agency": "Parques Nacionales Naturales de Colombia & INVEMAR",
        "program": "Seaflower Biosphere Reserve & One Million Corals Program",
        "url": "https://www.parquesnacionales.gov.co/",
        "policy_url": "https://www.invemar.org.co/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Jamaica": {
        "agency": "National Environment and Planning Agency (NEPA)",
        "program": "Jamaica Coral Reef Monitoring & Fish Sanctuaries",
        "url": "https://www.nepa.gov.jm/",
        "policy_url": "https://icriforum.org/members/jamaica/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Dominican Rep.": {
        "agency": "Ministerio de Medio Ambiente y Recursos Naturales",
        "program": "National Coral Reef Conservation & Marine Sanctuaries",
        "url": "https://ambiente.gob.do/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "United Arab Emirates": {
        "agency": "Environment Agency – Abu Dhabi (EAD) & MOCCAE",
        "program": "Abu Dhabi Coral Restoration & Arabian Gulf Reef Protection",
        "url": "https://www.ead.gov.ae/",
        "policy_url": "https://www.moccae.gov.ae/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Oman": {
        "agency": "Environment Authority of Oman",
        "program": "Daymaniyat Islands Nature Reserve & Coral Monitoring",
        "url": "https://ea.gov.om/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Taiwan": {
        "agency": "Ocean Conservation Administration (OCA)",
        "program": "Taiwan Coral Reef Ecosystem Conservation & Kenting Monitoring",
        "url": "https://www.oca.gov.tw/en/",
        "policy_url": "https://www.gcrmn.net/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Vietnam": {
        "agency": "Vietnam Administration of Seas and Islands (VASI / MONRE)",
        "program": "National Marine Protected Areas & Nha Trang / Con Dao Reefs",
        "url": "https://vasi.gov.vn/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Sri Lanka": {
        "agency": "Department of Wildlife Conservation & NARA",
        "program": "Pigeon Island, Hikkaduwa & Bar Reef Marine Sanctuaries",
        "url": "https://www.dwc.gov.lk/",
        "policy_url": "https://icriforum.org/members/sri-lanka/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Panama": {
        "agency": "Ministerio de Ambiente de Panamá (MiAMBIENTE)",
        "program": "Coiba National Park & 30x30 Marine Corridor Protection",
        "url": "https://www.miambiente.gob.pa/",
        "policy_url": "https://icriforum.org/members/panama/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Costa Rica": {
        "agency": "SINAC — National System of Conservation Areas (MINAE)",
        "program": "Cocos Island & Pacific/Caribbean Reef Conservation",
        "url": "https://www.sinac.go.cr/",
        "policy_url": "https://icriforum.org/members/costa-rica/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Ecuador": {
        "agency": "Dirección del Parque Nacional Galápagos (MAATE)",
        "program": "Galápagos Marine Reserve & Hermandad Marine Reserve",
        "url": "https://www.galapagos.gob.ec/",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Timor-Leste": {
        "agency": "Ministry of Agriculture, Livestock, Fisheries & Forestry (MALFF)",
        "program": "Coral Triangle Initiative Timor-Leste & Nino Konis Santana Park",
        "url": "https://coraltriangleinitiative.org/country/timor-leste",
        "policy_url": "https://icriforum.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Honduras": {
        "agency": "Instituto de Conservación Forestal (ICF) & MiAmbiente",
        "program": "Bay Islands National Marine Park (Mesoamerican Reef)",
        "url": "https://icf.gob.hn/",
        "policy_url": "https://www.healthyreefs.org/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "Puerto Rico": {
        "agency": "DRNA (Dept. of Natural & Environmental Resources) & NOAA CRCP",
        "program": "Puerto Rico Coral Reef Conservation & Management Program",
        "url": "https://www.drna.pr.gov/",
        "policy_url": "https://coralreef.noaa.gov/about/where-we-work",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
    "United Kingdom": {
        "agency": "UK Blue Belt Programme (Cefas & MMO)",
        "program": "UK Overseas Territories Coral Protection (Chagos, Cayman, Turks & Caicos, Bermuda, BVI)",
        "url": "https://www.gov.uk/government/publications/the-blue-belt-programme",
        "policy_url": "https://icriforum.org/members/united-kingdom/",
        "link_verified_date": GOV_LINKS_VERIFIED_DATE,
    },
}
