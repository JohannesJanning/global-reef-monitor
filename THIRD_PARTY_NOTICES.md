# Third-Party Notices, Software Licenses & Data Provenance

## License Scope & Non-Sublicensing Notice

**Global Reef Monitor (GRM)**'s own original source code — specifically `scripts/`, `web/*.html`, `web/*.css`, `web/app.js`, `serve.py`, and `tests/` — is copyright © 2026 Johannes Janning and licensed under the **Apache License, Version 2.0** (see [`LICENSE`](./LICENSE) in the repository root).

**Important:** The Apache License 2.0 applies **only** to Global Reef Monitor's own original source code. It does **NOT** apply to, override, or sublicense any third-party scientific datasets, satellite imagery, basemap services, or vendored third-party software libraries distributed with, processed by, or accessed by this project. Each third-party software library, dataset, and live service listed below remains governed by its own copyright notices, license terms, attribution requirements, and usage restrictions.

In addition, per Apache License 2.0 Section 6, no trademark rights are granted to the **Global Reef Monitor (GRM)** name, wave logo (`web/logo-wave.svg`), or any third-party agency name, emblem, or insignia.

> **Web Distribution Copy:** An identical copy of this file is maintained at `web/THIRD_PARTY_NOTICES.md` so that all required verbatim software license texts, copyright notices, and scientific data attributions ship directly with the deployed static web application (`https://reef-monitor.app/THIRD_PARTY_NOTICES.md`).

---

## Table of Contents

1. [Vendored Third-Party Software Libraries](#1-vendored-third-party-software-libraries)
   - [MapLibre GL JS v5.2.0](#11-maplibre-gl-js-v520)
   - [Chart.js v4.4.3](#12-chartjs-v443)
2. [Third-Party Scientific Datasets, Imagery & External Services](#2-third-party-scientific-datasets-imagery--external-services)
   - [Summary Matrix](#summary-matrix)
   - [2.1 Global Coral Bleaching Database (GCBD)](#21-global-coral-bleaching-database-gcbd)
   - [2.2 NOAA ERSSTv6](#22-noaa-ersstv6)
   - [2.3 NOAA Coral Reef Watch (CRW) v3.1 5 km Satellite Products & Regional Virtual Stations](#23-noaa-coral-reef-watch-crw-v31-5-km-satellite-products--regional-virtual-stations)
   - [2.4 Copernicus Climate Change Service (C3S) ECMWF ERA5 Monthly Reanalysis & Climate Pulse Daily SST](#24-copernicus-climate-change-service-c3s-ecmwf-era5-monthly-reanalysis--climate-pulse-daily-sst)
   - [2.5 NASA Global Imagery Browse Services (GIBS) — Blue Marble Next Generation](#25-nasa-global-imagery-browse-services-gibs--blue-marble-next-generation)
   - [2.6 Open-Meteo Weather & Marine APIs](#26-open-meteo-weather--marine-apis)
   - [2.7 Natural Earth Vector Assets](#27-natural-earth-vector-assets)
   - [2.8 Marine Regions World EEZ / Land Union (VLIZ WFS — Optional Build-Time Lookup)](#28-marine-regions-world-eez--land-union-vliz-wfs--optional-build-time-lookup)
3. [Excluded / Removed Third-Party Sources](#3-excluded--removed-third-party-sources)

---

## 1. Vendored Third-Party Software Libraries

The following third-party JavaScript and CSS libraries are vendored under `web/vendor/` and redistributed with the Global Reef Monitor web application. Their complete, verbatim copyright notices and license texts are reproduced below.

### 1.1 MapLibre GL JS v5.2.0

- **Vendored Files:** `web/vendor/maplibre-gl.js`, `web/vendor/maplibre-gl.css`
- **Upstream Repository:** `https://github.com/maplibre/maplibre-gl-js` (release tag `v5.2.0`)
- **Upstream License Source:** `https://raw.githubusercontent.com/maplibre/maplibre-gl-js/v5.2.0/LICENSE.txt`
- **Licenses Covered:** BSD-3-Clause (MapLibre contributors © 2023), BSD-3-Clause (`mapbox-gl-js` v1.13 and earlier © 2020 Mapbox), MIT (`glfx.js` © 2011 Evan Wallace), and BSD-3-Clause (`d3-color` © 2010–2016 Mike Bostock).

```text
Copyright (c) 2023, MapLibre contributors

All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright notice,
      this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright notice,
      this list of conditions and the following disclaimer in the documentation
      and/or other materials provided with the distribution.
    * Neither the name of MapLibre GL JS nor the names of its contributors
      may be used to endorse or promote products derived from this software
      without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


-------------------------------------------------------------------------------

Contains code from mapbox-gl-js v1.13 and earlier

Version v1.13 of mapbox-gl-js and earlier are licensed under a BSD-3-Clause license

Copyright (c) 2020, Mapbox
Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice,
  this list of conditions and the following disclaimer.
* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.
* Neither the name of Mapbox GL JS nor the names of its contributors
  may be used to endorse or promote products derived from this software
  without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


-------------------------------------------------------------------------------

Contains code from glfx.js

Copyright (C) 2011 by Evan Wallace

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.

--------------------------------------------------------------------------------

Contains a portion of d3-color https://github.com/d3/d3-color

Copyright 2010-2016 Mike Bostock
All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the author nor the names of contributors may be used to
  endorse or promote products derived from this software without specific prior
  written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

---

### 1.2 Chart.js v4.4.3

- **Vendored File:** `web/vendor/chart.umd.min.js`
- **Upstream Repository:** `https://github.com/chartjs/Chart.js` (release tag `v4.4.3`)
- **Upstream License Source:** `https://raw.githubusercontent.com/chartjs/Chart.js/v4.4.3/LICENSE.md`
- **License Covered:** MIT License (© 2014–2024 Chart.js Contributors).

```text
The MIT License (MIT)

Copyright (c) 2014-2024 Chart.js Contributors

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
```

---

## 2. Third-Party Scientific Datasets, Imagery & External Services

### Summary Matrix

| # | Dataset / Service | License / Legal Status | Redistributed by GRM? | Commercial Use Permitted? | Key Obligations |
|---|---|---|---|---|---|
| 2.1 | Global Coral Bleaching Database (GCBD) | CC0 1.0 Public Domain Waiver | Yes (processed derivatives) | Yes | None legally (academic citation provided) |
| 2.2 | NOAA ERSSTv6 | U.S. Gov. Public Domain | Yes (processed derivatives) | Yes | None legally (scientific citation provided; no NOAA endorsement) |
| 2.3 | NOAA Coral Reef Watch (CRW) v3.1 (`2003–present` only) | U.S. Gov. Public Domain / GHRSST Free & Open (`2003–present`) | Yes (`2003–present` derivatives only; `1985–2002` excluded) | Yes (for `2003–present` only) | Exclude `1985–2002` UK Met Office OSTIA Crown Copyright 2010 records |
| 2.4 | C3S ECMWF ERA5 Monthly & Climate Pulse Daily SST | CC BY 4.0 (Climate Pulse inferred from ERA5) | Yes (processed derivatives) | Yes (with attribution) | Preserve exact C3S attribution & EC/ECMWF liability disclaimer |
| 2.5 | NASA GIBS — Blue Marble Next Generation | U.S. Public Domain / NASA Open Data Policy | No (fetched live by browser) | Yes (subject to NASA terms) | Include exact NASA GIBS/ESDIS acknowledgement; no NASA logo/endorsement |
| 2.6 | Open-Meteo Weather & Marine APIs | CC BY 4.0 data; **Free Tier API strictly non-commercial (<10,000 calls/day)** | Derived snapshots / live calls | **NO on Free Tier API** (commercial license or replacement required) | Preserve Open-Meteo link + Copernicus Marine & C3S DOI credits; respect Free Tier limit |
| 2.7 | Natural Earth (`50m` countries/coastline, `10m` reefs) | Public Domain | Yes (`web/vendor/` & processed) | Yes | None legally (attribution appreciated) |
| 2.8 | Marine Regions World EEZ / Land Union (VLIZ WFS) | CC BY 4.0 | **No raw polygons** (optional build-time lookup only) | Yes (with attribution) | Preserve VLIZ citation & DOI `10.14284/632` |

---

### 2.1 Global Coral Bleaching Database (GCBD)

- **Authors & Publication:** van Woesik, R., & Kratochwill, C. (2022). *A global coral-bleaching database, 1980–2020*. *Scientific Data*, 9, 20.
- **DOIs:**
  - Journal Article: `doi:10.1038/s41597-022-01121-y` (`https://doi.org/10.1038/s41597-022-01121-y`)
  - Figshare Collection: `doi:10.6084/m9.figshare.c.5314466` (`https://doi.org/10.6084/m9.figshare.c.5314466`)
  - SQLite Database Release: `doi:10.6084/m9.figshare.17076290` (`https://doi.org/10.6084/m9.figshare.17076290`)
- **License:** **CC0 1.0 Universal (Public Domain Dedication / Waiver)** (`https://creativecommons.org/publicdomain/zero/1.0/`, SPDX: `CC0-1.0`).
- **Redistribution Rights:** Unrestricted worldwide reproduction, modification, aggregation, and redistribution in both raw and derived forms.
- **Commercial-Use Notes:** Unrestricted commercial and non-commercial use permitted under CC0 1.0. Although CC0 waives legal attribution requirements, full scientific citation to van Woesik & Kratochwill (2022) is preserved as scholarly best practice.

---

### 2.2 NOAA ERSSTv6

- **Dataset:** Extended Reconstructed Sea Surface Temperature, Version 6 (ERSSTv6).
- **Authors & Publications:** Huang, B., Yin, X., Menne, M. J., Vose, R., & Zhang, H.-M. (2025). *Journal of Climate*.
  - `doi:10.1175/JCLI-D-23-0707.1` (`https://doi.org/10.1175/JCLI-D-23-0707.1`)
  - `doi:10.1175/JCLI-D-24-0185.1` (`https://doi.org/10.1175/JCLI-D-24-0185.1`)
- **Provider:** National Oceanic and Atmospheric Administration (NOAA) — National Centers for Environmental Information (NCEI) / Physical Sciences Laboratory (PSL).
- **License:** **U.S. Government Public Domain** ("No constraints on data access or use").
- **Redistribution Rights:** Unrestricted redistribution, processing, and derivative publishing.
- **Commercial-Use Notes:** Unrestricted commercial and non-commercial use. Data are provided as-is without warranty, and use does not imply endorsement by NOAA or the U.S. Government.

---

### 2.3 NOAA Coral Reef Watch (CRW) v3.1 5 km Satellite Products & Regional Virtual Stations

- **Authors & Publications:**
  - Liu, G., Heron, S. F., Eakin, C. M., Muller-Karger, F. E., Vega-Rodriguez, M., Guild, L. S., De La Cour, J. L., Geiger, E. F., Skirving, W. J., Burgess, T. F. R., Strong, A. E., Harris, A., Maturi, E., Ignatov, A., Sapper, J., Li, J., & Lynds, S. (2014). *Reef-Scale Thermal Stress Monitoring of Coral Ecosystems: New 5-km Global Products from NOAA Coral Reef Watch*. *Remote Sensing*, 6(11), 11579–11606.
  - Skirving, W., Marsh, B., De La Cour, J., Liu, G., Harris, A., Maturi, E., Geiger, E., & Eakin, C. M. (2020). *CoralTemp and the Coral Reef Watch Coral Bleaching Heat Stress Product Suite Version 3.1*. *Remote Sensing*, 12(23), 3856 (`doi:10.3390/rs12233856`, `https://doi.org/10.3390/rs12233856`).
- **NCEI Archive DOIs:**
  - `doi:10.25921/nabc-kh20` (`https://doi.org/10.25921/nabc-kh20`)
  - `doi:10.25921/6jgr-pt28` (`https://doi.org/10.25921/6jgr-pt28`)
- **Provider:** NOAA Satellite and Information Service (NESDIS) Coral Reef Watch (CRW).
- **License & Temporal Provenance Restriction:**
  - **`2003–present`:** **U.S. Government Public Domain** (built on GHRSST free and open satellite inputs with unrestricted access and redistribution).
  - **`1985–2002` Restriction (EXCLUDED):** The historical `1985–2002` segment of NOAA CRW CoralTemp / v3.1 incorporates UK Met Office OSTIA reanalysis data subject to **Crown Copyright 2010** under an **academic-only / non-commercial restriction** that prohibits unrestricted public or commercial redistribution.
  - **GRM Compliance Statement:** **Global Reef Monitor (GRM) redistributes ONLY `2003–present` NOAA CRW outputs** (daily 5 km grids and Regional Virtual Station records from 2003 onward). No `1985–2002` UK Met Office OSTIA-derived CRW data are redistributed by GRM.
- **Redistribution & Commercial-Use Notes:** Unrestricted redistribution and commercial or non-commercial use apply to the `2003–present` NOAA CRW outputs included in GRM. Anyone independently downloading `1985–2002` CRW files from NOAA archives must separately comply with the UK Met Office OSTIA Crown Copyright 2010 academic-only restriction.

---

### 2.4 Copernicus Climate Change Service (C3S) ECMWF ERA5 Monthly Reanalysis & Climate Pulse Daily SST

- **Authors & Publication:** Hersbach, H., Bell, B., Berrisford, P., Hirahara, S., Horányi, A., Muñoz-Sabater, J., Nicolas, J., Peubey, C., Radu, R., Schepers, D., Simmons, A., Soci, C., Abdalla, S., Abellan, X., Balsamo, G., Bechtold, P., Biavati, G., Bidlot, J., Bonavita, M., De Chiara, G., Dahlgren, P., Dee, D., Diamantakis, M., Dragani, R., Flemming, J., Forbes, R., Fuentes, M., Geer, A., Haimberger, L., Healy, S., Hogan, R. J., Hólm, E., Janisková, M., Keeley, S., Laloyaux, P., Lopez, P., Lupu, C., Radnoti, G., de Rosnay, P., Rozum, I., Vamborg, F., Villaume, S., & Thépaut, J.-N. (2020). *The ERA5 global reanalysis*. *Quarterly Journal of the Royal Meteorological Society*, 146(730), 1999–2049 (`doi:10.1002/qj.3803`, `https://doi.org/10.1002/qj.3803`).
- **Copernicus Climate Data Store (CDS) DOI:** `doi:10.24381/cds.f17050d7` (`https://doi.org/10.24381/cds.f17050d7`).
- **Provider:** Copernicus Climate Change Service (C3S), implemented by the European Centre for Medium-Range Weather Forecasts (ECMWF) on behalf of the European Commission.
- **License:** **Creative Commons Attribution 4.0 International (CC BY 4.0)** (`https://spdx.org/licenses/CC-BY-4.0`) / Licence to Use Copernicus Products.
- **Required Attribution & Disclaimer Statement:**
  > Contains modified Copernicus Climate Change Service information [2026]. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.
- **Climate Pulse Daily SST Provenance Note:** The ECMWF Copernicus Climate Pulse daily global ocean SST CSV series (`era5_daily_series_sst_60S-60N_ocean.csv`) does not include an explicit license header inside the downloaded CSV file. Because it is an ECMWF/C3S product derived directly from ERA5, its licensing is **inferred as CC BY 4.0** consistent with the underlying ERA5 dataset, and the exact C3S attribution and liability disclaimer above are applied to all derived Climate Pulse outputs.
- **Redistribution & Commercial-Use Notes:** Redistribution, modification, and commercial use are permitted under CC BY 4.0 / the Copernicus Products Licence, provided the exact attribution and non-liability statement above is retained and modifications are indicated.

---

### 2.5 NASA Global Imagery Browse Services (GIBS) — Blue Marble Next Generation

- **Service & Imagery Product:** NASA Global Imagery Browse Services (GIBS) — Blue Marble Next Generation (BMNG) basemap tiles (`https://gibs.earthdata.nasa.gov/`).
- **Provider:** NASA Earth Science Data and Information System (ESDIS).
- **License:** **U.S. Government Public Domain / NASA Open Data Policy** (NASA Earth Science Data and Information Policy).
- **Required Acknowledgement Statement:**
  > We acknowledge the use of imagery provided by services from NASA's Global Imagery Browse Services (GIBS), part of NASA's Earth Science Data and Information System (ESDIS).
- **Trademarks & Non-Endorsement Notice:** **NASA logos, insignia, seals, and identifiers are NOT in the public domain** and may not be reproduced without NASA's explicit written permission. Use of NASA GIBS imagery does not imply endorsement by NASA or the U.S. Government.
- **Redistribution & Commercial-Use Notes:** GIBS tiles are streamed directly in the user's browser from NASA servers and are not stored or redistributed inside this repository. Public, educational, and commercial visualization of Blue Marble imagery is permitted under NASA's Open Data Policy subject to the acknowledgement and non-endorsement terms above.

---

### 2.5a EOX Sentinel-2 Cloudless 2024 (`s2cloudless-2024_3857`)

- **Service & Imagery Product:** Sentinel-2 cloudless 2024 global 10 m mosaic (`https://tiles.maps.eox.at/wmts/1.0.0/s2cloudless-2024_3857/default/g/{z}/{y}/{x}.jpg`, `z0–z14`), used as the keyless default/fallback satellite layer when no ArcGIS Location Platform key is configured.
- **Provider:** EOX IT Services GmbH (`https://s2maps.eu`).
- **License:** **Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0)** (`https://creativecommons.org/licenses/by-nc-sa/4.0/`). *(Note: For commercial deployments without an ArcGIS key, switch the layer identifier to the CC BY 4.0 2016 release `s2cloudless_3857` or purchase a commercial license from EOX.)*
- **Required Visible Attribution:**
  > Sentinel-2 cloudless - https://s2maps.eu by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2024)
- **Redistribution & Commercial-Use Notes:** Tiles are streamed directly in the browser and not stored in this repository. Non-commercial use is permitted with the exact attribution string above; commercial deployments require either the CC BY 4.0 `s2cloudless_3857` layer or an EOX commercial agreement.

---

### 2.5b Esri World Imagery (Authenticated ArcGIS Location Platform — Production Secret Only)

- **Service & Imagery Product:** Esri World Imagery (`https://ibasemaps-api.arcgis.com/arcgis/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}?token=<ARCGIS_API_KEY>`, `z0–z17`), enabled **only** when a scoped ArcGIS Location Platform Basemaps API key (`ARCGIS_API_KEY`) is injected into gitignored `_site/config.js` at build time (or local gitignored `web/config.js`). No API key is committed to Git.
- **Provider:** Esri, Maxar, Earthstar Geographics, and the GIS User Community (`https://location.arcgis.com/help/licensing-and-attribution/`).
- **License:** **Esri Master Agreement (E204) / ArcGIS Location Platform Basemap Services Terms** (free developer tier restricted to Basemaps scope and authorized referrers).
- **Required Visible On-Map Attribution:**
  > Powered by Esri | Source: Esri, Maxar, Earthstar Geographics, and the GIS User Community
- **Redistribution & Commercial-Use Notes:** Tiles are streamed directly from Esri's authenticated Location Platform endpoint and are never cached offline, downloaded, or redistributed in this repository. Commercial deployment or Living Atlas usage requires an appropriate Esri commercial subscription/agreement. Forks or deployments without a valid `ARCGIS_API_KEY` automatically fall back to EOX Sentinel-2 Cloudless 2024 + NASA GIBS Blue Marble.

---

### 2.6 Open-Meteo Weather & Marine APIs

- **Author & Software/API Citation:** Zippenfenig, P. (2023). *Open-Meteo.com Weather API*. Zenodo (`doi:10.5281/ZENODO.7970649`, `https://doi.org/10.5281/ZENODO.7970649`).
- **License & API Terms of Use:**
  - **Data License:** **Creative Commons Attribution 4.0 International (CC BY 4.0)** (`https://spdx.org/licenses/CC-BY-4.0`).
  - **API Access Terms:** Accessed under the **Open-Meteo Free Tier Terms** (`https://open-meteo.com/en/terms`), which permit **strictly non-commercial use only** and enforce a usage cap of **fewer than 10,000 API calls per day**.
- **Required Open-Meteo Attribution (HTML Credit):**
  - Rendered: [Weather data by Open-Meteo.com](https://open-meteo.com/)
  - Raw HTML: `<a href="https://open-meteo.com/">Weather data by Open-Meteo.com</a>`
- **Required Underlying Marine & Climate Model Credits:**
  > Generated using E.U. Copernicus Marine Service Information (https://doi.org/10.48670/moi-00017, https://doi.org/10.48670/moi-00016) and Copernicus Climate Change Service information (https://doi.org/10.24381/cds.adbb2d47).
- **Redistribution & Commercial-Use Notes (IMPORTANT):**
  - Data retrieved from Open-Meteo are licensed under CC BY 4.0 and must retain both the Open-Meteo link credit and the Copernicus Marine Service / C3S DOI credits above.
  - **Commercial Restriction:** The Open-Meteo **Free Tier API** is **strictly non-commercial (<10,000 calls/day)**. Any downstream user deploying Global Reef Monitor for **commercial purposes** (or exceeding 10,000 API calls/day) **MUST NOT** call the Open-Meteo free endpoints; instead, they must purchase an Open-Meteo Commercial API plan (`https://open-meteo.com/en/pricing`), self-host Open-Meteo, or disable/replace the Open-Meteo integration.

---

### 2.7 Natural Earth Vector Assets

- **Datasets Used:**
  - `ne_50m_admin_0_countries` (1:50m Admin 0 — Countries)
  - `ne_50m_coastline` (1:50m Coastline)
  - `ne_10m_reefs` (1:10m Coral Reefs)
- **Source:** Natural Earth (`https://www.naturalearthdata.com/`).
- **License:** **Public Domain** (`https://www.naturalearthdata.com/about/terms-of-use/`).
- **Redistribution & Commercial-Use Notes:** All Natural Earth vector map datasets are dedicated to the public domain. Unrestricted copying, modification, redistribution, and commercial or non-commercial use are permitted without legal obligation, though credit to Natural Earth is appreciated.

---

### 2.8 Marine Regions World EEZ / Land Union (VLIZ WFS — Optional Build-Time Lookup)

- **Citation & Provider:** Flanders Marine Institute (VLIZ) (2023). *Maritime Boundaries Geodatabase / Union of the ESRI Country shapefile and the Exclusive Economic Zones (World EEZ / Land Union)*. Available online at `https://www.marineregions.org/`.
- **DOI:** `doi:10.14284/632` (`https://doi.org/10.14284/632`).
- **License:** **Creative Commons Attribution 4.0 International (CC BY 4.0)** (`https://spdx.org/licenses/CC-BY-4.0`).
- **Redistribution & Commercial-Use Notes:** Used optionally at build time via the VLIZ Web Feature Service (WFS) exclusively for point-in-polygon EEZ/territory metadata lookup. **Raw Marine Regions boundary polygons are NOT redistributed** in this repository or in the web bundle. Derivative territory classifications and metadata retain the CC BY 4.0 citation to Flanders Marine Institute (2023, `doi:10.14284/632`). Commercial and non-commercial use of compliant derivatives are permitted under CC BY 4.0 with attribution.

---

## 3. Excluded / Removed Third-Party Sources

During the December 2026 licensing and provenance remediation, the following previously referenced third-party sources were **removed from the active codebase and published distribution** because their license terms restrict public redistribution, restrict commercial/downstream use without written permission, or lack explicit open-redistribution licensing:

- **UNEP-WCMC Global Distribution of Coral Reefs v4.1 (2021)** — replaced by open public-domain / CC0 reef datasets (`GCBD` CC0 1.0 and `Natural Earth ne_10m_reefs` Public Domain).
- **CoralWatch Diver Field Surveys (University of Queensland / ALA BioCollect)** — removed pending written confirmation of an open redistribution license and authorized structured API access.
- **Unauthenticated Esri World Imagery (`server.arcgisonline.com`)** — removed unauthenticated ArcGIS Online tile access and suppressed attribution; replaced by a compliant 3-tier satellite stack (token-authenticated ArcGIS Location Platform `ibasemaps-api.arcgis.com` via `ARCGIS_API_KEY` secret when configured, with automatic fallback to EOX Sentinel-2 Cloudless 2024 + NASA GIBS Blue Marble Next Generation, all with mandatory visible on-map attribution).

For draft permission inquiries and historical Git remediation options regarding previously committed artifacts, see `docs/PERMISSION_REQUEST_DRAFTS.md` in the source repository.
