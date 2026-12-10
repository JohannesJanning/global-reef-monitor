<p align="left">
  <img src="./web/logo-wave.svg" alt="Global Reef Monitor (GRM) Logo" width="58" align="left" style="margin-right: 14px;" />
  <strong>Global Reef Monitor (GRM) — Ocean &amp; Coral Reef Observatory (1850–2026)</strong>
  <br />
  <img src="https://img.shields.io/badge/status-beta-0074b2?style=flat-square" alt="Beta" />
  <img src="https://img.shields.io/badge/live%20data-daily%20NOAA%205km%20%2B%20ERA5-003882?style=flat-square" alt="Live Data" />
</p>

<br clear="left" />

> **Beta Version:** Global Reef Monitor (GRM) is currently in active beta. Ocean temperature, thermal stress, and composite reef exposure models are built strictly from openly licensed scientific datasets and are continuously refined — see the full [Model Guide & Documentation](https://reef-monitor.app/model-info.html) for methodology, holdout validation, assumptions, and limitations.

- **Live 3D Globe:** https://reef-monitor.app/
- **Model Guide & Documentation:** https://reef-monitor.app/model-info.html
- **Third-Party Licenses & Data Provenance:** [`THIRD_PARTY_NOTICES.md`](./THIRD_PARTY_NOTICES.md)
- **Binary Data Schema Reference:** [`docs/BINARY_FORMATS.md`](./docs/BINARY_FORMATS.md)

An interactive 3D globe and reproducible scientific modeling pipeline quantifying 177 years of ocean surface warming (`1850–2026`), official `2003–2026` satellite coral bleaching heat stress across `14,289` warm-water reef sites and `214` NOAA Coral Reef Watch Regional Virtual Stations, calibrated `1850–2002` pre-satellite monthly thermal stress reconstructions, and a transparent 4-factor heuristic thermal exposure index (`0–100`).

## Open Scientific Data Sources

1. **NOAA ERSSTv6 (Extended Reconstructed Sea Surface Temperature v6)** — *U.S. Public Domain*
   - Source: `https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v6/sst.mnmean.nc`
   - Coverage: Monthly global `2°×2°` SST (`1850-01` through `2026-11`, `177` years; pre-industrial baseline `1850–1900`). Replaces superseded ERSSTv5.
2. **ECMWF ERA5 Monthly Reanalysis (Copernicus CDS)** — *CC BY 4.0 / Copernicus License*
   - Source: `reanalysis-era5-single-levels-monthly-means` (`sst` + `ssrd`; `doi:10.24381/cds.f17050d7`)
   - Coverage: `1940-01` through `2026-11` (`87` years); `0.5°` historical SST & solar irradiance (`W/m²`, aligned to `1850–1900` via 12-month ERSSTv6 climatology shift) plus native `0.25°` cumulative solar energy (`MWh/m²`) integrated over exact Gregorian calendar days.
3. **Copernicus Climate Pulse Daily SST (ERA5)** — *CC BY 4.0 (inferred from ERA5)*
   - Source: `https://sites.ecmwf.int/data/climatepulse/data/series/era5_daily_series_sst_60S-60N_ocean.csv`
   - Coverage: Daily global ocean SST (`60°S–60°N`, `1979–present`, anomalies vs. `1991–2020`).
4. **NOAA Coral Reef Watch (CRW) v3.1 (`2003–2026` GHRSST Official 5 km & 214 Regional Virtual Stations)** — *U.S. Public Domain (`2003–present`)*
   - Source: `https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/v3.1_op/` & `https://coralreefwatch.noaa.gov/product/vs/`
   - Coverage: Official `2003–2026` 5 km annual peak DHW, daily 5 km SST/SSTA/DHW (`0.25°` globe grids using `5×5` block maximum for DHW + native 5 km sampling across all `14,289` sites), and `214` Regional Virtual Stations (daily 90th-percentile DHW, BAA5 Alerts 1–5, `8,621,938.5 km²` geodesic 5 km reef-buffer zone area). Pre-2003 (`1985–2002`) UK Met Office OSTIA Crown Copyright 2010 CRW records are **excluded** from redistribution.
5. **Global Coral Bleaching Database (GCBD v1.0, van Woesik & Kratochwill 2022)** — *CC0 1.0 Public Domain*
   - Source: Figshare `doi:10.6084/m9.figshare.17076290` / *Scientific Data* `doi:10.1038/s41597-022-01121-y`
   - Coverage: `14,289` coordinate-QC-verified warm-water coral reef sites across `443` `2°×2°` ocean cells and `108` coral reef nations/territories, plus `450` globally representative field bleaching survey pins (`1980–2020`, `% Bleached`, sampled from `8,961` records).
6. **Satellite Earth Basemap (3-Tier Compliant Imagery Stack)**
   - **Primary (production with scoped `ARCGIS_API_KEY` secret injected into gitignored `_site/config.js`):** Authenticated **Esri World Imagery** (`ibasemaps-api.arcgis.com`, `z0–z17`, sub-meter coastal zoom, Esri Location Platform Basemaps Terms, visible on-map attribution).
   - **Keyless Default / Fallback:** **EOX Sentinel-2 Cloudless 2024** (`https://s2maps.eu`, `10 m` native `z0–z14`, CC BY-NC-SA 4.0 non-commercial) layered over **NASA GIBS Blue Marble Next Generation** (`https://gibs.earthdata.nasa.gov/`, `500 m` native `z0–z8`, U.S. Public Domain / NASA Open Data Policy).
7. **Open-Meteo 24-Hour Hourly Weather & Marine Forecasts** — *CC BY 4.0 data; Free Tier API strictly non-commercial (`<10,000` calls/day)*
   - Source: `https://api.open-meteo.com/v1/forecast` & `https://marine-api.open-meteo.com/v1/marine`
   - Coverage: 24-hour UTC hourly NWP forecasts (`shortwave_radiation`, `uv_index`, `cloud_cover`) on an `18×36` global grid plus station live conditions for all `214` Virtual Stations.
8. **Natural Earth Vector Assets** — *Public Domain*
   - Coverage: `50m` countries (`241` features) & coastlines + `10m` coral reefs (vendored in `web/vendor/`).

> **Retired & Unavailable Data Notes:**
> - **NOAA NCEP/NCAR Reanalysis 1** was discontinued on **17 March 2026** and completely removed; all historical solar irradiance (`1940–2026-11`) now comes exclusively from ECMWF ERA5 (`ssrd / 86400`), and pre-1940 (`1850–1939`) solar data are marked unavailable.
> - **Historical UV Index (`1850–2026`)** is **not** derived from broadband shortwave solar irradiance (`W/m²`); UV Index is displayed only in **Live Satellite** mode using Open-Meteo 24-hour NWP forecasts.
> - Restrictively licensed or unverified sources from earlier prototypes (UNEP-WCMC v4.1, CoralWatch live scraping, unauthenticated `server.arcgisonline.com` Esri tile access without attribution, and `1985–2002` OSTIA-derived CRW data) have been removed from redistribution (see [`THIRD_PARTY_NOTICES.md`](./THIRD_PARTY_NOTICES.md)).

## Reproducible Build, Live Refresh, Validation & Testing

Requires Python `>= 3.11` and [`uv`](https://docs.astral.sh/uv/).

```bash
# 0. Install pinned environment (including pytest)
uv sync --frozen

# 1. Fetch open historical datasets (NOAA ERSSTv6, GCBD CC0, NOAA CRW 2003-2026 5 km & 214 Virtual Stations)
uv run python scripts/fetch_data.py

# 2. Build the 1850-2026 warming model, 1850-2002 calibrated DHM proxy, 2003-2026 official CRW stitch,
#    validation_summary.json, binary globe grids, CSVs, and summary plot
uv run python scripts/build_model.py

# 3. Assign coral reef sites to Natural Earth nations & attach verified government protection links
uv run python scripts/build_countries_and_governance.py

# 4. (Optional — requires free Copernicus CDS token in ~/.cdsapirc) Fetch & process 1940-2026 ERA5 SST + solar
uv run python scripts/fetch_era5_cds.py
uv run python scripts/process_era5.py

# 5. Fetch & atomically publish the daily live snapshot (NOAA CRW 5 km daily, 214 VS, Climate Pulse, Open-Meteo 24h)
uv run python scripts/fetch_realtime_and_solar.py --realtime-only --force

# 6. Validate all processed binary byte lengths, sentinels, JSON schemas & freshness
uv run python scripts/fetch_realtime_and_solar.py --validate-only

# 7. Run the full scientific, geospatial, pipeline & security test suite
uv run pytest tests/test_science.py tests/test_geospatial.py tests/test_pipeline.py tests/test_security.py -v

# 8. Launch the interactive 3D Globe locally (loopback-only server with optional live refresh)
uv run python serve.py --open
```

Then open **http://127.0.0.1:8765/** in your browser. Automated GitHub Actions (`.github/workflows/pages.yml`) runs the test suite, refreshes live feeds daily at `07:00 UTC`, validates all artifacts, and publishes the static site.

## Project Layout

- `scripts/risk_model.py` — Authoritative scientific library: NOAA CRW v3.1 BAA5 (`Alerts 1–5`), `1985–1990 + 1993` CRW reference MMM, Donner et al. (2005) monthly DHM proxy & temporal-holdout calibration (`slope = 4.464`), exact Gregorian calendar-day solar integration, OLS warming trends, and 4-factor Composite Risk + sensitivity analysis.
- `scripts/geo_utils.py` — Spherical geometry (`haversine`, unit-sphere `cKDTree`, WGS84 authalic geodesic polygon area), antimeridian-safe 5 km satellite sampling, canonical 7-basin classification, coordinate QC, and verified government protection directory.
- `scripts/fetch_data.py`, `scripts/build_model.py`, `scripts/build_countries_and_governance.py`, `scripts/fetch_era5_cds.py`, `scripts/process_era5.py`, `scripts/fetch_realtime_and_solar.py` — End-to-end data acquisition, modeling, validation, and atomic live snapshot pipeline.
- `serve.py` — Hardened loopback-only HTTP server for local exploration and snapshot refresh.
- `web/` — Self-contained **MapLibre GL JS v5.2.0 (native 3D globe) + Chart.js v4.4.3** web application (`web/index.html`, `web/model-info.html`, `web/app.js`, `web/styles.css`, `web/THIRD_PARTY_NOTICES.md`, and vendored JS/CSS/Natural Earth GeoJSON assets in `web/vendor/`).
- `docs/BINARY_FORMATS.md` — Exact binary schema specification (endianness, shapes, scales, offsets, missing sentinels, and 24-byte `reefs_points.bin` struct).
- `outputs/` — Exported analytical CSVs (`global_coral_sst_timeseries.csv`, `reef_stations_risk_summary.csv`, `basin_risk_summary.csv`) and summary figure (`global_coral_warming_and_risk.png`).
- `tests/` — Automated unit and integration tests covering scientific math, geospatial accuracy, binary/pipeline integrity, and web/server security.

## License & Third-Party Notices

- **Original Software Only (`scripts/`, `web/*.html`, `web/*.css`, `web/app.js`, `serve.py`, `tests/`):** Licensed under the **[Apache License 2.0](./LICENSE)** (Copyright © 2026 Johannes Janning). The Apache 2.0 license covers Global Reef Monitor's own original source code **only**; it does **not** apply to, override, or sublicense any third-party datasets, satellite imagery, external APIs, or vendored libraries (`MapLibre GL JS v5.2.0` BSD-3-Clause; `Chart.js v4.4.3` MIT), nor does it grant trademark rights to the **Global Reef Monitor (GRM)** name or wave logo.
- **Full Third-Party Licenses, Verbatim Notices & Provenance:** See [`THIRD_PARTY_NOTICES.md`](./THIRD_PARTY_NOTICES.md) (also deployed with the web app at `web/THIRD_PARTY_NOTICES.md`).
- **Mandatory Attribution & Disclaimer Statements:**
  - **Copernicus C3S / ECMWF ERA5 & Climate Pulse:** *Contains modified Copernicus Climate Change Service information [2026]. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.* (`doi:10.1002/qj.3803`; `doi:10.24381/cds.f17050d7`)
  - **Satellite Imagery (3-Tier Stack):**
    - *Authenticated Esri World Imagery (when `ARCGIS_API_KEY` is configured):* Powered by Esri | Source: Esri, Maxar, Earthstar Geographics, and the GIS User Community.
    - *EOX Sentinel-2 Cloudless 2024 (keyless default/fallback, CC BY-NC-SA 4.0 non-commercial):* Sentinel-2 cloudless - https://s2maps.eu by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2024).
    - *NASA GIBS Blue Marble Next Generation (Public Domain base):* We acknowledge the use of imagery provided by services from NASA's Global Imagery Browse Services (GIBS), part of NASA's Earth Science Data and Information System (ESDIS).
  - **Open-Meteo & Underlying Marine/Climate Services:** [Weather data by Open-Meteo.com](https://open-meteo.com/) (`doi:10.5281/ZENODO.7970649`, CC BY 4.0 data; **Free Tier API strictly non-commercial, `<10,000` calls/day** — commercial deployments must obtain an Open-Meteo commercial license, self-host, or disable the feed). *Generated using E.U. Copernicus Marine Service Information (`https://doi.org/10.48670/moi-00017`, `https://doi.org/10.48670/moi-00016`) and Copernicus Climate Change Service information (`https://doi.org/10.24381/cds.adbb2d47`).*
  - **NOAA ERSSTv6 & NOAA CRW v3.1 (`2003–present`), GCBD (CC0 1.0), Natural Earth (`50m`/`10m`):** Public Domain / CC0 1.0; see [`THIRD_PARTY_NOTICES.md`](./THIRD_PARTY_NOTICES.md) and **[Model Guide & Documentation](https://reef-monitor.app/model-info.html)** for full DOIs and academic citations.

## AI Assistance Disclosure

*Built together with Gemini 4 Neon in GitHub Copilot. All scientific datasets, calculations, tests, and licensing terms were independently audited and verified against their original authoritative sources.*


