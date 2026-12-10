"""Comprehensive geospatial regression tests for scripts/geo_utils.py."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts import geo_utils  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Spherical Geometry & Antimeridian-Safe Distances
# ---------------------------------------------------------------------------


def test_haversine_antimeridian_exact():
    """179.5°E to -179.5°W at the equator is 1° (~111.2 km), NEVER ~39,900 km."""
    d_km = geo_utils.haversine_km(0.0, 179.5, 0.0, -179.5)
    assert isinstance(d_km, float)
    assert d_km == pytest.approx(111.195, rel=1e-3)
    assert d_km < 120.0

    # Symmetry across the antimeridian
    d_rev = geo_utils.haversine_km(0.0, -179.5, 0.0, 179.5)
    assert d_rev == pytest.approx(d_km, abs=1e-9)


def test_haversine_vectorized_and_special_cases():
    # Zero distance & antipodal distance
    assert geo_utils.haversine_km(-16.775, 179.35, -16.775, 179.35) == pytest.approx(0.0, abs=1e-12)
    antipodal = geo_utils.haversine_km(0.0, 0.0, 0.0, 180.0)
    assert antipodal == pytest.approx(math.pi * geo_utils.EARTH_RADIUS_KM, rel=1e-9)

    # Vectorized NumPy array broadcasting across ±180°
    lats1 = np.array([0.0, -18.0, 20.0])
    lons1 = np.array([179.5, 179.9, -179.8])
    lats2 = np.array([0.0, -18.0, 20.0])
    lons2 = np.array([-179.5, -179.9, 179.8])
    dists = geo_utils.haversine_km(lats1, lons1, lats2, lons2)
    assert isinstance(dists, np.ndarray)
    assert dists.shape == (3,)
    assert dists[0] == pytest.approx(111.195, rel=1e-3)
    assert dists[1] < 25.0
    assert dists[2] < 45.0


def test_normalize_lon():
    assert geo_utils.normalize_lon(0.0) == 0.0
    assert geo_utils.normalize_lon(-180.0) == -180.0
    assert geo_utils.normalize_lon(180.0) == -180.0
    assert geo_utils.normalize_lon(360.0) == 0.0
    assert geo_utils.normalize_lon(181.5) == pytest.approx(-178.5)
    assert geo_utils.normalize_lon(-181.5) == pytest.approx(178.5)
    assert geo_utils.normalize_lon(540.0) == -180.0

    arr = geo_utils.normalize_lon(np.array([-185.0, 180.0, 359.5, 0.0]))
    np.testing.assert_allclose(arr, np.array([175.0, -180.0, -0.5, 0.0]))


def test_latlon_to_xyz_unit_vectors_and_antimeridian_kdtree():
    # Scalar shape (3,) and unit norm
    v = geo_utils.latlon_to_xyz(-16.775, 179.35)
    assert v.shape == (3,)
    assert np.linalg.norm(v) == pytest.approx(1.0, abs=1e-12)

    # cKDTree nearest-neighbor lookup across ±180°
    ref_lats = np.array([0.0, 0.0, 0.0])
    ref_lons = np.array([-179.9, 175.0, -170.0])
    tree = cKDTree(geo_utils.latlon_to_xyz(ref_lats, ref_lons))

    query_xyz = geo_utils.latlon_to_xyz(0.0, 179.9)
    chord_dist, idx = tree.query(query_xyz, k=1)
    assert int(idx) == 0  # -179.9°W is 0.2° (~22.2 km) away, NOT 175.0°E (4.9° away)
    gc_km = geo_utils.chord_to_gc_km(chord_dist)
    expected_km = geo_utils.haversine_km(0.0, 179.9, 0.0, -179.9)
    assert gc_km == pytest.approx(expected_km, abs=1e-6)


# ---------------------------------------------------------------------------
# 2. Geodesic Polygon Area (WGS84 Equal-Area Authalic Sphere)
# ---------------------------------------------------------------------------


def test_geodesic_polygon_area_equatorial_1x1_and_antimeridian():
    """1° x 1° equatorial square ≈ 12,308 km² (within 1%), identical across ±180°."""
    eq_square = {
        "type": "Polygon",
        "coordinates": [[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]],
    }
    area = geo_utils.geodesic_polygon_area_km2(eq_square)
    assert area == pytest.approx(12308.8, rel=0.01)

    # Identical 1° x 1° equatorial square straddling the antimeridian (±180°)
    antimeridian_square = {
        "type": "Polygon",
        "coordinates": [
            [[179.5, 0.0], [-179.5, 0.0], [-179.5, 1.0], [179.5, 1.0], [179.5, 0.0]]
        ],
    }
    area_anti = geo_utils.geodesic_polygon_area_km2(antimeridian_square)
    assert area_anti == pytest.approx(area, rel=1e-9)

    # Winding direction invariance (clockwise vs counter-clockwise)
    cw_square = {
        "type": "Polygon",
        "coordinates": [[[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]]],
    }
    assert geo_utils.geodesic_polygon_area_km2(cw_square) == pytest.approx(area, rel=1e-9)


def test_geodesic_polygon_area_holes_multipolygon_and_latitude_scaling():
    # Polygon with a 0.5° x 0.5° hole inside a 1° x 1° equatorial square (~75% remaining)
    donut = {
        "type": "Polygon",
        "coordinates": [
            [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]],
            [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75], [0.25, 0.25]],
        ],
    }
    donut_area = geo_utils.geodesic_polygon_area_km2(donut)
    assert donut_area == pytest.approx(12308.8 * 0.75, rel=0.01)

    # MultiPolygon combining two 1° x 1° equatorial squares (one crossing ±180°)
    mp = {
        "type": "MultiPolygon",
        "coordinates": [
            [[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]],
            [[[179.5, 0.0], [-179.5, 0.0], [-179.5, 1.0], [179.5, 1.0], [179.5, 0.0]]],
        ],
    }
    assert geo_utils.geodesic_polygon_area_km2(mp) == pytest.approx(2.0 * 12308.8, rel=0.01)

    # High-latitude square shrinks with cos(lat)
    mid_lat = {
        "type": "Polygon",
        "coordinates": [[[0.0, 45.0], [1.0, 45.0], [1.0, 46.0], [0.0, 46.0], [0.0, 45.0]]],
    }
    assert geo_utils.geodesic_polygon_area_km2(mid_lat) == pytest.approx(8686.4, rel=0.01)

    with pytest.raises(ValueError, match="Unsupported GeoJSON geometry type"):
        geo_utils.geodesic_polygon_area_km2({"type": "Point", "coordinates": [0.0, 0.0]})


# ---------------------------------------------------------------------------
# 3. Ocean Basin / Coral Province Classification
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "lat", "lon", "expected_basin"),
    [
        # Eastern Pacific (all audit points)
        ("Galapagos, Ecuador", 0.15, -90.62, "Eastern Pacific"),
        ("Panama Pacific East", 8.175, -79.325, "Eastern Pacific"),
        ("Panama Pacific West", 7.725, -82.25, "Eastern Pacific"),
        ("Costa Rica Pacific", 9.50, -84.425, "Eastern Pacific"),
        ("Isla del Coco, Costa Rica", 5.55, -87.075, "Eastern Pacific"),
        ("Gorgona, Colombia Pacific", 2.97, -78.18, "Eastern Pacific"),
        ("Ecuador Pacific", -1.50, -81.00, "Eastern Pacific"),
        ("Clipperton Island, France", 10.30, -109.20, "Eastern Pacific"),
        ("Baja California / Cabo Pulmo", 23.50, -109.46, "Eastern Pacific"),
        ("Huatulco, Mexico Pacific", 15.70, -96.22, "Eastern Pacific"),
        ("El Salvador", 13.175, -87.75, "Eastern Pacific"),
        # Atlantic & Caribbean (all audit points)
        ("Panama Atlantic East", 9.20, -78.70, "Atlantic & Caribbean"),
        ("Panama Atlantic West", 9.20, -81.65, "Atlantic & Caribbean"),
        ("Costa Rica Atlantic", 9.90, -82.85, "Atlantic & Caribbean"),
        ("Belize", 17.025, -88.075, "Atlantic & Caribbean"),
        ("Quintana Roo, Mexico Caribbean", 19.925, -87.40, "Atlantic & Caribbean"),
        ("Veracruz, Mexico Gulf", 20.35, -96.075, "Atlantic & Caribbean"),
        ("Colombia Atlantic", 9.925, -75.525, "Atlantic & Caribbean"),
        ("Florida Keys", 24.75, -81.625, "Atlantic & Caribbean"),
        ("Bermuda", 32.35, -64.825, "Atlantic & Caribbean"),
        # Coral Triangle & SE Asia
        ("Papua New Guinea", -6.425, 151.15, "Coral Triangle & SE Asia"),
        ("Raja Ampat", -0.50, 130.50, "Coral Triangle & SE Asia"),
        ("Philippines", 10.50, 119.225, "Coral Triangle & SE Asia"),
        # Australia & GBR
        ("Torres Strait", -9.95, 143.65, "Australia & GBR"),
        ("Northern GBR", -16.10, 145.975, "Australia & GBR"),
        ("Central GBR", -19.225, 148.275, "Australia & GBR"),
        ("Southern GBR", -22.625, 151.125, "Australia & GBR"),
        ("Ningaloo", -23.225, 113.90, "Australia & GBR"),
        ("Lord Howe Island", -31.275, 159.225, "Australia & GBR"),
        # Western & Central Pacific
        ("Fiji", -16.775, 179.35, "Western & Central Pacific"),
        ("Hawaii", 20.575, -157.70, "Western & Central Pacific"),
        ("Tahiti", -17.65, -149.45, "Western & Central Pacific"),
        ("Guam", 13.15, 144.625, "Western & Central Pacific"),
        # Indian Ocean
        ("Maldives", 3.30, 72.95, "Indian Ocean"),
        ("Seychelles", -7.00, 51.325, "Indian Ocean"),
        ("Chagos Archipelago", -6.20, 71.75, "Indian Ocean"),
        # Red Sea & Middle East
        ("Gulf of Aqaba", 28.60, 34.625, "Red Sea & Middle East"),
        ("Persian Gulf", 25.925, 54.05, "Red Sea & Middle East"),
        ("Oman", 19.625, 57.90, "Red Sea & Middle East"),
    ],
)
def test_classify_basin_accurate_audit_points(name, lat, lon, expected_basin):
    assert geo_utils.classify_basin_accurate(lat, lon) == expected_basin, f"Misclassified {name}"


def test_classify_basin_unnormalized_lon():
    # Hawaii expressed in 0..360° convention (202.3°E == -157.7°W)
    assert geo_utils.classify_basin_accurate(20.575, 202.3) == "Western & Central Pacific"


def test_map_crw_region_to_basin():
    expected_slugs = {
        "eastern_pacific": "Eastern Pacific",
        "caribbean": "Atlantic & Caribbean",
        "florida": "Atlantic & Caribbean",
        "gulf_of_america": "Atlantic & Caribbean",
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
    for slug, basin in expected_slugs.items():
        assert geo_utils.map_crw_region_to_basin(slug) == basin
        assert basin in geo_utils.BASINS

    # Full ts_fig path extraction
    assert geo_utils.map_crw_region_to_basin("eastern_pacific/galapagos.png", "Galapagos, Ecuador") == "Eastern Pacific"

    # Explicit Coral Triangle / Melanesia overlap & Torres Strait overrides
    assert geo_utils.map_crw_region_to_basin("melanesia", "West Papua") == "Coral Triangle & SE Asia"
    assert geo_utils.map_crw_region_to_basin("melanesia", "Papua New Guinea") == "Coral Triangle & SE Asia"
    assert geo_utils.map_crw_region_to_basin("melanesia", "Solomon Islands") == "Western & Central Pacific"
    assert geo_utils.map_crw_region_to_basin("melanesia", "Torres Strait") == "Australia & GBR"

    with pytest.raises(ValueError, match="Unknown NOAA CRW region slug"):
        geo_utils.map_crw_region_to_basin("nonexistent_ocean")


# ---------------------------------------------------------------------------
# 4. Antimeridian-Safe 5 km Satellite Sampling & Missing Sentinels
# ---------------------------------------------------------------------------


def test_sample_grid_5km_exact_neighbor_antimeridian_and_missing():
    # Allocate synthetic 5 km (3600 x 7200) grid filled with NaN (land/missing)
    grid = np.full((3600, 7200), np.nan, dtype=np.float32)

    # Row 1799 -> lat = 89.975 - 1799 * 0.05 = +0.025°
    # Col 3600 -> lon = -179.975 + 3600 * 0.05 = +0.025°
    # 1) Exact 5 km hit
    grid[1799, 3600] = 29.4
    val, dist, source = geo_utils.sample_grid_5km(grid, 0.025, 0.025)
    assert val == pytest.approx(29.4, abs=1e-5)
    assert dist == 0.0
    assert source == "exact_5km"

    # 2) Coastal neighbor within ±15 km (picks nearest pixel, ignores farther higher value)
    # Query at (0.025, 10.025) -> col 3800 is NaN
    # Col 3801 (+1 px east, ~5.56 km) = 4.2; Col 3803 (+3 px east, ~16.68 km) = 19.9
    grid[1799, 3801] = 4.2
    grid[1799, 3803] = 19.9
    val, dist, source = geo_utils.sample_grid_5km(grid, 0.025, 10.025, max_radius_px=3, reducer="max")
    assert val == pytest.approx(4.2, abs=1e-5)
    assert dist == pytest.approx(5.56, abs=0.1)
    assert source == "coastal_neighbor_6km"

    # 3) Antimeridian wrap: query at col 7199 (lon=+179.975°, NaN) wraps to col 0 (lon=-179.975°)
    grid[1799, 0] = 8.75
    val, dist, source = geo_utils.sample_grid_5km(grid, 0.025, 179.975, max_radius_px=3)
    assert val == pytest.approx(8.75, abs=1e-5)
    assert dist == pytest.approx(5.56, abs=0.1)
    assert source == "coastal_neighbor_6km"

    # Reverse antimeridian wrap: query at col 0 (row 1810 -> lat=-0.525°, NaN) wraps to col 7199
    grid[1810, 7199] = 6.25
    val, dist, source = geo_utils.sample_grid_5km(grid, -0.525, -179.975, max_radius_px=3)
    assert val == pytest.approx(6.25, abs=1e-5)
    assert dist == pytest.approx(5.56, abs=0.1)
    assert source == "coastal_neighbor_6km"

    # Equidistant tied neighbors (north=8.75 & west across antimeridian=6.25 from row 1800, col 0)
    grid[1800, 7199] = 6.25
    val_mean, _, _ = geo_utils.sample_grid_5km(grid, -0.025, -179.975, max_radius_px=3, reducer="mean")
    val_max, _, _ = geo_utils.sample_grid_5km(grid, -0.025, -179.975, max_radius_px=3, reducer="max")
    assert val_mean == pytest.approx(7.5, abs=1e-5)
    assert val_max == pytest.approx(8.75, abs=1e-5)

    # 4) Missing pixel: valid pixel 5 px (~28 km) away exceeds max_radius_px=3 -> MUST return None, NEVER 0.0
    grid[1799, 5005] = 12.0
    val, dist, source = geo_utils.sample_grid_5km(grid, 0.025, 70.025, max_radius_px=3)
    assert val is None
    assert dist is None
    assert source == "missing"


def test_binary_missing_sentinels():
    assert geo_utils.DHW_MISSING_U8 == 255
    assert geo_utils.SSTA_MISSING_I8 == -128
    assert geo_utils.SST_MISSING_I8 == -128
    assert geo_utils.CLOUD_MISSING_U8 == 255
    assert geo_utils.UV_MISSING_U8 == 255
    assert geo_utils.WM2_MISSING_U8 == 255


# ---------------------------------------------------------------------------
# 5. Reef Coordinate Quality Control & Duplicate Detection
# ---------------------------------------------------------------------------


def test_validate_reef_coordinates_catches_phantom_sa_duplicates_and_cold_water():
    lats = [
        -16.10,   # 0: valid Northern GBR
        -17.36,   # 1: phantom mid-ocean South Atlantic reef
        -16.10,   # 2: exact duplicate of index 0
        58.50,    # 3: cold-water anomaly (|lat| > 36)
        12.00,    # 4: out-of-range longitude (205.0)
        float("nan"),  # 5: non-finite
    ]
    lons = [
        145.975,
        -12.39,
        145.975,
        5.20,
        205.0,
        120.0,
    ]
    report = geo_utils.validate_reef_coordinates(lats, lons)
    assert report["total"] == 6
    assert report["is_valid"] is False
    assert report["valid_count"] == 1
    assert report["south_atlantic_anomaly_indices"] == [1]
    assert report["duplicate_indices"] == [2]
    assert report["duplicate_count"] == 1
    assert report["cold_water_indices"] == [3]
    assert report["out_of_range_indices"] == [4]
    assert report["non_finite_indices"] == [5]
    assert report["suspect_indices"] == [1, 3, 4, 5]


def test_validate_reef_coordinates_clean():
    report = geo_utils.validate_reef_coordinates(
        [-16.10, 0.15, 24.75, 28.60],
        [145.975, -90.62, -81.625, 34.625],
    )
    assert report["is_valid"] is True
    assert report["valid_count"] == 4
    assert report["suspect_indices"] == []
    assert report["duplicate_indices"] == []


# ---------------------------------------------------------------------------
# 6. Verified Government Coral Protection URLs
# ---------------------------------------------------------------------------


def test_gov_coral_agencies_broken_urls_removed_and_metadata_present():
    known_broken = {
        "https://icriforum.org/members/vanuatu/",
        "https://coralreef.noaa.gov/aboutcrcp/workplaces/pr.html",
        "https://www.env.go.jp/en/nature/coral/",
        "https://www.coralreef.gov/",
        "https://parc-corail.gouv.nc/",
        "https://www.nara.ac.lk/",
    }
    assert len(geo_utils.GOV_CORAL_AGENCIES) >= 45
    for country, rec in geo_utils.GOV_CORAL_AGENCIES.items():
        assert rec["url"].startswith("https://"), f"{country} url not https"
        assert rec["policy_url"].startswith("https://"), f"{country} policy_url not https"
        assert rec["url"] not in known_broken, f"{country} still has broken url"
        assert rec["policy_url"] not in known_broken, f"{country} still has broken policy_url"
        assert rec["link_verified_date"] == "2026-12-10"
