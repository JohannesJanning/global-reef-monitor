<p align="left">
  <img src="./web/logo-wave.svg" alt="Global Reef Monitor (GRM) Logo" width="58" align="left" style="margin-right: 14px;" />
  <strong>Global Reef Monitor (GRM) — Ocean &amp; Coral Reef Observatory (1854–2026)</strong>
  <br />
  <img src="https://img.shields.io/badge/status-beta-0074b2?style=flat-square" alt="Beta" />
  <img src="https://img.shields.io/badge/live%20data-daily%20NOAA%205km%20%2B%20ERA5-003882?style=flat-square" alt="Live Data" />
</p>

<br clear="left" />

> **Beta Version:** Global Reef Monitor (GRM) is currently in active beta. Ocean temperature, bleaching stress, and thermal risk models are built from open scientific datasets and are continuously refined — see the full [Model Guide & Documentation](https://johannesjanning.github.io/global-reef-monitor/model-info.html) for methodology, assumptions, and limitations.

- **Live 3D Globe:** https://johannesjanning.github.io/global-reef-monitor/
- **Model Guide & Documentation:** https://johannesjanning.github.io/global-reef-monitor/model-info.html

An interactive 3D globe and scientific modeling pipeline quantifying how global ocean temperatures have changed over the past 173 years (1854–2026), how warm-water coral reef environments have shifted, and which coral reef regions face the highest thermal bleaching and mortality risk.

## Authoritative Open Data Sources

1. **NOAA ERSSTv5 (Extended Reconstructed Sea Surface Temperature v5)**
   - Source: `https://downloads.psl.noaa.gov/pub/Datasets/noaa.ersst.v5/sst.mnmean.nc`
   - Coverage: 2,075 monthly global grids (`1854-01` through `2026-11`), 2°×2° spatial resolution.
2. **ECMWF ERA5 Monthly Reanalysis (Copernicus CDS)**
   - Source: `reanalysis-era5-single-levels-monthly-means` (`sst` + `ssrd`)
   - Coverage: `1940-01` through `2026-11`, 0.5° historical ocean/solar series + 0.25° 87-year accumulated solar irradiance (`MWh/m²`).
3. **Copernicus Climate Pulse Daily SST (ERA5)**
   - Source: `https://sites.ecmwf.int/data/climatepulse/data/series/era5_daily_series_sst_60S-60N_ocean.csv`
   - Coverage: Daily global ocean SST (`60°S–60°N`, 1979–present).
4. **UNEP-WCMC Global Distribution of Coral Reefs v4.1 (2021)**
   - Source: Live ArcGIS FeatureServer REST API
   - Coverage: 18,420 mapped warm-water coral reef locations (150,252 km² mapped reef area).
5. **NOAA Coral Reef Watch 5 km Daily Satellite Grids & 214 Regional Virtual Stations**
   - Source: `https://www.star.nesdis.noaa.gov/pub/socd/mecb/crw/data/5km/v3.1_op/nc/v1.0/daily/`
   - Coverage: Daily near-real-time 5 km SST, SSTA, and DHW (`0.25°` globe grids + native 5 km sampling on all 18,420 reefs).
6. **CoralWatch Diver Field Surveys (University of Queensland / ALA BioCollect)**
   - Coverage: Live global diver bleaching surveys (Coral Health Chart scores 1–6).
7. **Open-Meteo Real-Time Solar Irradiance (`W/m²`), UV Index & Cloud Cover**
   - Coverage: Real-time hourly atmospheric and marine observations.

## Quick Start

```bash
# 1. Fetch historical SST & global coral reef datasets (skips files already downloaded)
uv run python scripts/fetch_data.py

# 2. Run the ocean warming, full-globe DHW & coral bleaching risk model
uv run python scripts/build_model.py

# 3. Fetch 1948–2026 solar irradiance + latest live NOAA 5 km satellite & Open-Meteo data
uv run python scripts/fetch_realtime_and_solar.py

# 4. Launch the interactive 3D Globe web application (includes live "↻ Refresh" button)
uv run python serve.py --open
```

Then open **http://127.0.0.1:8765/** in your browser.

## Project Layout

- `scripts/fetch_data.py` — Downloads NOAA ERSSTv5, NOAA CRW Virtual Stations, and paginates the UNEP-WCMC ArcGIS REST API.
- `scripts/build_model.py` — Computes 1854–1900 baseline climatology, deseasonalized annual SST anomalies, pre-industrial Maximum Monthly Mean (MMM), Degree Heating Months / equivalent DHW (`DHW_eq`), 4-factor Composite Coral Risk Index (0–100), area-weighted global & basin summaries, compact binary 3D globe grids, CSVs, and static matplotlib overview chart.
- `serve.py` — Lightweight local HTTP server for the 3D WebGL Globe.
- `web/` — Self-contained Three.js + Chart.js 3D interactive visualization (all JS & Natural Earth vector assets vendored locally in `web/vendor/`).
- `outputs/` — Exported analytical CSVs (`global_coral_sst_timeseries.csv`, `reef_stations_risk_summary.csv`, `basin_risk_summary.csv`) and static summary plot (`global_coral_warming_and_risk.png`).

## License & Third-Party Data Notice

- **Source Code & Web Application (`scripts/`, `web/`, `serve.py`):** Licensed under the **[Apache License 2.0](./LICENSE)** (Copyright © 2026 Johannes Janning). The Apache 2.0 license does not grant trademark rights to the **Global Reef Monitor (GRM)** name or wave logo.
- **Third-Party Scientific Datasets (`data/processed/`, `outputs/`):** This repository includes processed subsets derived from public scientific datasets that remain subject to their respective providers' licenses and terms of use:
  - **NOAA ERSSTv5**, **NOAA Coral Reef Watch 5 km**, and **Natural Earth 50m** — Public Domain
  - **Copernicus ECMWF ERA5** & **Climate Pulse** — [CC BY 4.0 / Copernicus License](https://cds.climate.copernicus.eu/) (contains modified Copernicus Climate Change Service information)
  - **UNEP-WCMC Global Distribution of Coral Reefs v4.1** — [UNEP-WCMC General Data License](https://data.unep-wcmc.org/datasets/1) (non-commercial / attribution)
  - **CoralWatch Diver Surveys** — University of Queensland / ALA BioCollect (Siebeck et al., 2006)
  - **Open-Meteo** — [CC BY 4.0](https://open-meteo.com/en/terms) (free non-commercial tier)
  - **Esri World Imagery** — Esri Terms of Use

For full citations and model documentation, see **[Model Guide & Documentation](https://johannesjanning.github.io/global-reef-monitor/model-info.html)**.
