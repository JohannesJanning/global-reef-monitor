/* ============================================================================
   Global Ocean Warming & Coral Reef Risk Monitor (1854–2026)
   Native 3D WebGL Globe powered by MapLibre GL JS v5 (projection: 'globe')
   ============================================================================ */

const TIER_COLORS = {
  Critical: '#be123c',
  Severe:   '#e05a2b',
  High:     '#d97706',
  Moderate: '#0074b2',
  Low:      '#0d9488',
};

const BASIN_VIEWS = {
  'Coral Triangle & SE Asia':  { lat: 2,   lon: 122, zoom: 3.6 },
  'Western & Central Pacific': { lat: -5,  lon: 170, zoom: 3.1 },
  'Australia & GBR':           { lat: -19, lon: 145, zoom: 4.1 },
  'Indian Ocean':              { lat: -6,  lon: 68,  zoom: 3.3 },
  'Atlantic & Caribbean':      { lat: 17,  lon: -72, zoom: 3.8 },
  'Red Sea & Middle East':     { lat: 22,  lon: 43,  zoom: 4.4 },
  'Eastern Pacific':           { lat: 4,   lon: -95, zoom: 3.6 },
};

const ACA_LEGENDS = {
  benthic: [
    ['#ff6161', 'Coral / Algae'],
    ['#668438', 'Seagrass'],
    ['#fff3a1', 'Sand'],
    ['#e0c05e', 'Rubble'],
    ['#b19c3a', 'Rock'],
    ['#9bcc4f', 'Microalgal Mats'],
  ],
  geomorphic: [
    ['#cd6812', 'Reef Crest'],
    ['#288471', 'Reef Slope'],
    ['#77d0fc', 'Outer Reef Flat'],
    ['#c5a7cb', 'Inner Reef Flat'],
    ['#2ca2f9', 'Shallow Lagoon'],
    ['#2c5fa8', 'Deep Lagoon'],
    ['#d4a373', 'Plateau'],
  ],
};

const ACA_CLASS_COLORS = {
  'Coral/Algae':           '#ff6161',
  'Seagrass':              '#668438',
  'Sand':                  '#fff3a1',
  'Rubble':                '#e0c05e',
  'Rock':                  '#b19c3a',
  'Microalgal Mats':       '#9bcc4f',
  'Reef Crest':            '#cd6812',
  'Reef Slope':            '#288471',
  'Outer Reef Flat':       '#77d0fc',
  'Inner Reef Flat':       '#c5a7cb',
  'Terrestrial Reef Flat': '#92739d',
  'Back Reef Slope':       '#4ea8de',
  'Sheltered Reef Slope':  '#614272',
  'Shallow Lagoon':        '#2ca2f9',
  'Deep Lagoon':           '#2c5fa8',
  'Plateau':               '#d4a373',
  'Small Reef':            '#f48c06',
  'Patch Reefs':           '#f48c06',
};

// ============================================================================
// Scientific Colormap LUTs (256-entry RGB tables)
// ============================================================================
function buildLUT(stops) {
  const lut = new Uint8Array(256 * 3);
  for (let i = 0; i < 256; i++) {
    const t = i / 255;
    let s0 = stops[0];
    let s1 = stops[stops.length - 1];
    for (let k = 0; k < stops.length - 1; k++) {
      if (t >= stops[k][0] && t <= stops[k + 1][0]) {
        s0 = stops[k];
        s1 = stops[k + 1];
        break;
      }
    }
    const f = s1[0] === s0[0] ? 0 : (t - s0[0]) / (s1[0] - s0[0]);
    lut[i * 3]     = Math.round(s0[1] + (s1[1] - s0[1]) * f);
    lut[i * 3 + 1] = Math.round(s0[2] + (s1[2] - s0[2]) * f);
    lut[i * 3 + 2] = Math.round(s0[3] + (s1[3] - s0[3]) * f);
  }
  return lut;
}

const LUT_ANOM = buildLUT([
  [0.00,   0,  56, 130],
  [0.18,   0, 116, 178],
  [0.36,  92, 180, 218],
  [0.48, 198, 226, 240],
  [0.50, 222, 238, 246],
  [0.54, 245, 224, 198],
  [0.67, 242, 174, 102],
  [0.80, 230, 108,  68],
  [0.91, 198,  46,  72],
  [1.00, 142,  22,  58],
]);

const LUT_DHW = buildLUT([
  [0.00, 218, 235, 245],
  [0.04, 152, 204, 230],
  [0.12,  52, 138, 188],
  [0.20,  34, 168, 154],
  [0.25, 246, 214,  64],
  [0.38, 245, 148,  38],
  [0.50, 232,  66,  38],
  [0.72, 184,  18,  52],
  [0.88, 128,  16,  86],
  [1.00,  78,  14, 108],
]);

const LUT_ABS = buildLUT([
  [0.00,   0,  56, 130],
  [0.20,   0, 116, 178],
  [0.40,  54, 168, 194],
  [0.58, 122, 204, 182],
  [0.74, 242, 198,  94],
  [0.88, 230, 106,  62],
  [1.00, 186,  34,  64],
]);

const LUT_SOLAR = buildLUT([
  [0.00,  16,  38,  72],
  [0.12,  36,  86, 138],
  [0.28, 128, 184, 214],
  [0.46, 246, 232, 162],
  [0.66, 250, 194,  74],
  [0.84, 238, 124,  44],
  [1.00, 196,  48,  66],
]);

const LUT_UV = buildLUT([
  [0.00,  22,  44,  78],
  [0.08, 194, 224, 240],
  [0.23,  56, 178, 134],
  [0.44, 246, 214,  74],
  [0.62, 242, 134,  44],
  [0.80, 214,  44,  74],
  [1.00, 132,  46, 168],
]);

// ============================================================================
// Application State
// ============================================================================
const state = {
  meta: null,
  globalTs: null,
  stations: [],
  anomGrid: null,
  absGrid: null,
  dhwGrid: null,
  reefCellDhw: null,
  reefCellAnom: null,
  reefs: null,

  solarMeta: null,
  solarWm2Grid: null,
  solarCumulGrid: null,
  solarStations: {},

  era5Meta: null,
  era5Grids: {},
  era5Loading: {},

  rtMeta: null,
  rtSstGrid: null,
  rtSstaGrid: null,
  rtDhwGrid: null,
  rtReefDhw: null,
  rtCloudGrid: null,
  rtCloudSmooth: null,  // Spatially smoothed live cloud field (zero sharp creases!)
  rtStations: {},
  climatePulse: null,
  cpMode: 'sst',

  countriesData: null,
  reefCountryIdx: null,
  coralwatch: [],

  feedMode: 'historical', // 'historical' | 'realtime'
  baseMap: 'atlas',       // 'atlas' | 'satellite'
  oceanOpacity: 0.88,
  yearIdx: 0,
  oceanMode: 'anom',      // 'anom' | 'dhw' | 'abs' | 'solar' | 'solar_cumul' | 'uv'
  reefMode: 'risk',       // 'risk' (default, matches Inspector 10y Risk) | 'live' (active Bleaching DHW) | 'off'
  showCountries: true,
  showStations: true,
  showCoastlines: true,
  showCoralWatch: true,
  showDayNight: false,
  utcCustomMinutes: null,
  activeBasin: 'ALL',
  selectedStation: null,

  playing: false,
  speedIdx: 1,
  speeds: [1, 2, 4, 8],
  lastPlayTime: 0,
  autoRotate: false,
};

// MapLibre & Canvas references
let map = null;
let oceanCanvas = null;
let oceanCtx = null;
let oceanImgData = null;
let mercRowLats = null; // Precomputed exact Web Mercator latitude per canvas row!
let reefGeoJSON = null;
let stationGeoJSON = null;
let countryLabelItems = [];

// Chart.js instances
let chartClimatePulse = null;
let chartGlobalTemp = null;
let chartGlobalBleach = null;
let chartStationHistory = null;

const yearCursorPlugin = {
  id: 'yearCursor',
  afterDatasetsDraw(chart) {
    if (!state.meta) return;
    const xScale = chart.scales.x;
    const yScale = chart.scales.y;
    if (!xScale || !yScale) return;
    const x = xScale.getPixelForValue(state.yearIdx);
    if (!Number.isFinite(x)) return;
    const ctx = chart.ctx;
    ctx.save();
    ctx.beginPath();
    ctx.moveTo(x, yScale.top);
    ctx.lineTo(x, yScale.bottom);
    ctx.lineWidth = 1.6;
    ctx.strokeStyle = 'rgba(0, 116, 178, 0.85)';
    ctx.setLineDash([4, 3]);
    ctx.stroke();
    ctx.restore();
  },
};

// ============================================================================
// Solar Astronomy Helpers
// ============================================================================
function degToRad(d) { return d * (Math.PI / 180); }
function radToDeg(r) { return r * (180 / Math.PI); }

function getSolarDate() {
  const now = new Date();
  if (state.utcCustomMinutes === null) return now;
  return new Date(Date.UTC(now.getUTCFullYear(), now.getUTCMonth(), now.getUTCDate(), 0, state.utcCustomMinutes, 0));
}

function getSubsolarLatLon(dateObj) {
  const startOfYear = Date.UTC(dateObj.getUTCFullYear(), 0, 0);
  const dayOfYear = (dateObj.getTime() - startOfYear) / 86400000;
  const utcHours = dateObj.getUTCHours() + dateObj.getUTCMinutes() / 60 + dateObj.getUTCSeconds() / 3600;
  const gamma = (2 * Math.PI / 365) * (dayOfYear - 1 + (utcHours - 12) / 24);
  const declRad =
    0.006918 - 0.399912 * Math.cos(gamma) + 0.070257 * Math.sin(gamma) -
    0.006758 * Math.cos(2 * gamma) + 0.000907 * Math.sin(2 * gamma) -
    0.002697 * Math.cos(3 * gamma) + 0.00148 * Math.sin(3 * gamma);
  const eqTimeMin =
    229.18 * (0.000075 + 0.001868 * Math.cos(gamma) - 0.032077 * Math.sin(gamma) -
      0.014615 * Math.cos(2 * gamma) - 0.040849 * Math.sin(2 * gamma));
  const subLat = radToDeg(declRad);
  let subLon = 180.0 - (utcHours * 15.0 + eqTimeMin * 0.25);
  while (subLon > 180) subLon -= 360;
  while (subLon < -180) subLon += 360;
  return { lat: subLat, lon: subLon };
}

// Compute exact night-hemisphere polygon ring for MapLibre Globe (antipodal 90 deg spherical cap)
function buildNightHemisphereGeoJSON(dateObj) {
  const { lat: sLat, lon: sLon } = getSubsolarLatLon(dateObj);
  const declRad = degToRad(sLat);
  const tanDecl = Math.tan(declRad);
  const poleLat = sLat >= 0 ? -89.9 : 89.9;

  // Build smooth terminator curve across -180..+180 (split cleanly at antimeridian)
  const makeBand = (altDegOffset) => {
    const ring = [];
    const sinOff = Math.sin(degToRad(altDegOffset));
    for (let lon = -180; lon <= 180; lon += 3) {
      const h = degToRad(lon - sLon);
      // Approximate solar terminator latitude for elevation = altDegOffset
      let latDeg;
      if (Math.abs(tanDecl) < 1e-4) {
        latDeg = Math.cos(h) < 0 ? poleLat : -poleLat;
      } else {
        const baseLat = radToDeg(Math.atan(-Math.cos(h) / tanDecl));
        latDeg = Math.max(-89.5, Math.min(89.5, baseLat + (sLat >= 0 ? -altDegOffset : altDegOffset)));
      }
      ring.push([lon, latDeg]);
    }
    ring.push([180, poleLat]);
    ring.push([-180, poleLat]);
    ring.push(ring[0]);
    return {
      type: 'Feature',
      properties: { band: altDegOffset },
      geometry: { type: 'Polygon', coordinates: [ring] },
    };
  };

  return {
    type: 'FeatureCollection',
    features: [
      makeBand(0),   // Civil twilight edge
      makeBand(-6),  // Deep night core
    ],
  };
}

// ============================================================================
// Startup & Data Loading
// ============================================================================
async function loadAllData() {
  const setStatus = (msg) => {
    const el = document.getElementById('loading-status');
    if (el) el.textContent = msg;
  };

  setStatus('Fetching metadata, 214 coral regions, 107 reef nations, Climate Pulse ERA5 & 50m borders…');
  const [
    meta, globalTs, stations, solarMeta, solarStations, rtMeta, rtStations,
    climatePulse, era5Meta, countriesData, coralwatchData, countriesGeo, coastGeo,
  ] = await Promise.all([
    fetch('./data/meta.json').then((r) => r.json()),
    fetch('./data/global_timeseries.json').then((r) => r.json()),
    fetch('./data/stations.json').then((r) => r.json()),
    fetch('./data/solar_meta.json').then((r) => r.json()).catch(() => null),
    fetch('./data/solar_stations.json').then((r) => r.json()).catch(() => ({})),
    fetch('./data/realtime_meta.json').then((r) => r.json()).catch(() => null),
    fetch('./data/rt_stations.json').then((r) => r.json()).catch(() => ({})),
    fetch('./data/climate_pulse_daily.json').then((r) => r.json()).catch(() => null),
    fetch('./data/era5_meta.json').then((r) => r.json()).catch(() => null),
    fetch('./data/countries_governance.json').then((r) => r.json()).catch(() => null),
    fetch('./data/coralwatch_surveys.json').then((r) => r.json()).catch(() => null),
    fetch('./vendor/ne_50m_admin_0_countries.geojson').then((r) => r.json()),
    fetch('./vendor/ne_50m_coastline.geojson').then((r) => r.json()),
  ]);

  state.meta = meta;
  state.globalTs = globalTs;
  state.stations = stations;
  state.solarMeta = solarMeta;
  state.solarStations = solarStations || {};
  state.rtMeta = rtMeta;
  state.rtStations = rtStations || {};
  state.climatePulse = climatePulse;
  state.era5Meta = era5Meta;
  state.countriesData = countriesData;
  state.coralwatch = (coralwatchData && coralwatchData.surveys) ? coralwatchData.surveys : [];

  const idx2024 = meta.years.indexOf(2024);
  state.yearIdx = idx2024 >= 0 ? idx2024 : meta.years.length - 1;

  setStatus('Streaming 173-year SST, 1948–2026 solar, live 5 km satellite grids & 18,420 reefs…');
  const [
    anomBuf, absBuf, dhwGlobeBuf, reefsBuf, dhwBuf, cellAnomBuf, reefCountryBuf,
    solarWm2Buf, solarCumulBuf, rtSstBuf, rtSstaBuf, rtDhwBuf, rtReefDhwBuf, rtCloudBuf,
  ] = await Promise.all([
    fetch('./data/sst_anom_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/sst_abs_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/sst_dhw_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reefs_points.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reef_cell_dhw.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reef_cell_anom.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reef_country_idx.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/solar_wm2_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/solar_cumul_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/rt_sst_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/rt_ssta_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/rt_dhw_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/rt_reef_dhw.bin').then((r) => r.arrayBuffer()).catch(() => null),
    fetch('./data/rt_cloud_grid.bin').then((r) => r.arrayBuffer()).catch(() => null),
  ]);

  state.anomGrid = new Int8Array(anomBuf);
  state.absGrid = new Int8Array(absBuf);
  state.dhwGrid = new Uint8Array(dhwGlobeBuf);
  state.reefCellDhw = new Uint8Array(dhwBuf);
  state.reefCellAnom = new Int8Array(cellAnomBuf);
  if (reefCountryBuf) state.reefCountryIdx = new Uint16Array(reefCountryBuf);
  if (solarWm2Buf) state.solarWm2Grid = new Uint8Array(solarWm2Buf);
  if (solarCumulBuf) state.solarCumulGrid = new Uint16Array(solarCumulBuf);
  if (rtSstBuf) state.rtSstGrid = new Int8Array(rtSstBuf);
  if (rtSstaBuf) state.rtSstaGrid = new Int8Array(rtSstaBuf);
  if (rtDhwBuf) state.rtDhwGrid = new Uint8Array(rtDhwBuf);
  if (rtReefDhwBuf) state.rtReefDhw = new Uint8Array(rtReefDhwBuf);
  if (rtCloudBuf) {
    state.rtCloudGrid = new Uint8Array(rtCloudBuf);
    state.rtCloudSmooth = buildSmoothedCloudField(state.rtCloudGrid);
  }

  // Unpack all 18,420 UNEP-WCMC coral reef sites
  const nReefs = meta.n_reefs;
  const dv = new DataView(reefsBuf);
  const lats = new Float32Array(nReefs);
  const lons = new Float32Array(nReefs);
  const areas = new Float32Array(nReefs);
  const cellIdxs = new Uint16Array(nReefs);
  const risks = new Uint8Array(nReefs);
  const basins = new Uint8Array(nReefs);
  for (let i = 0; i < nReefs; i++) {
    const off = i * 16;
    lats[i] = dv.getFloat32(off, true);
    lons[i] = dv.getFloat32(off + 4, true);
    areas[i] = dv.getFloat32(off + 8, true);
    cellIdxs[i] = dv.getUint16(off + 12, true);
    risks[i] = dv.getUint8(off + 14);
    basins[i] = dv.getUint8(off + 15);
  }
  state.reefs = { count: nReefs, lats, lons, areas, cellIdxs, risks, basins };

  setStatus('Initializing native 3D WebGL Globe & layered coral reef engine…');
  initOceanCanvas();
  await initMapLibreGlobe(countriesGeo, coastGeo);
  initUI();
  initCharts();
  updateYear(state.yearIdx, true);
  updateCountryLabels();

  const overlay = document.getElementById('loading-overlay');
  overlay.classList.add('fade-out');
  setTimeout(() => overlay.remove(), 450);

  // Silently preload high-res ERA5 0.5-deg anomaly grid in background after instant startup
  if (state.era5Meta) {
    ensureEra5Layer('anom');
  }
}

// Lazy-load high-resolution Copernicus ERA5 binary grid on demand
async function ensureEra5Layer(modeKey) {
  if (!state.era5Meta) return;
  const key = modeKey === 'uv' ? 'solar' : modeKey;
  if (state.era5Grids[key] || state.era5Loading[key]) return;
  const fileMap = {
    anom: { url: './data/era5_anom_grid.bin', Ctor: Int8Array },
    abs: { url: './data/era5_abs_grid.bin', Ctor: Int8Array },
    dhw: { url: './data/era5_dhw_grid.bin', Ctor: Uint8Array },
    solar: { url: './data/era5_solar_grid.bin', Ctor: Uint8Array },
    solar_cumul: { url: './data/era5_cumul_025.bin', Ctor: Uint16Array },
  };
  const spec = fileMap[key];
  if (!spec) return;
  state.era5Loading[key] = true;
  try {
    const buf = await fetch(spec.url).then((r) => {
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      return r.arrayBuffer();
    });
    state.era5Grids[key] = new spec.Ctor(buf);
    if (state.feedMode === 'historical') {
      renderOceanCanvas(state.yearIdx);
      updateLegends();
    }
  } catch (_e) {
    // Stay on ERSSTv5 / NCEP fallback
  } finally {
    state.era5Loading[key] = false;
  }
}

// ============================================================================
// Exact Web Mercator 2K Canvas Initialization (2048x1024 -> 4x finer SST/DHW/Solar/UV!)
// ============================================================================
function initOceanCanvas() {
  const W = 2048;
  const H = 1024;
  oceanCanvas = document.createElement('canvas');
  oceanCanvas.id = 'ocean-data-canvas';
  oceanCanvas.width = W;
  oceanCanvas.height = H;
  oceanCanvas.style.display = 'none';
  document.body.appendChild(oceanCanvas);
  oceanCtx = oceanCanvas.getContext('2d');
  oceanImgData = oceanCtx.createImageData(W, H);

  // Precompute exact Web Mercator latitude (deg) for each pixel row 0..H-1
  mercRowLats = new Float32Array(H);
  for (let py = 0; py < H; py++) {
    const mercY = Math.PI * (1.0 - 2.0 * ((py + 0.5) / H));
    mercRowLats[py] = radToDeg(2.0 * Math.atan(Math.exp(mercY)) - Math.PI * 0.5);
  }
}

// Smooth coarse 12x24 live cloud grid with 3-pass periodic 3x3 Gaussian filter so Live Solar/UV has fluid weather fronts & ZERO sharp cracks!
function buildSmoothedCloudField(rawGrid) {
  if (!rawGrid || !state.rtMeta) return null;
  const nLat = state.rtMeta.cloud_n_lat || 12;
  const nLon = state.rtMeta.cloud_n_lon || 24;
  let cur = new Float32Array(nLat * nLon);
  for (let i = 0; i < cur.length; i++) cur[i] = rawGrid[i] * 0.01;
  let nxt = new Float32Array(nLat * nLon);
  for (let pass = 0; pass < 3; pass++) {
    for (let r = 0; r < nLat; r++) {
      const rUp = Math.max(0, r - 1);
      const rDn = Math.min(nLat - 1, r + 1);
      for (let c = 0; c < nLon; c++) {
        const cL = (c - 1 + nLon) % nLon;
        const cR = (c + 1) % nLon;
        nxt[r * nLon + c] =
          (cur[r * nLon + c] * 4.0 +
            (cur[rUp * nLon + c] + cur[rDn * nLon + c] + cur[r * nLon + cL] + cur[r * nLon + cR]) * 2.0 +
            (cur[rUp * nLon + cL] + cur[rUp * nLon + cR] + cur[rDn * nLon + cL] + cur[rDn * nLon + cR])) / 16.0;
      }
    }
    const tmp = cur; cur = nxt; nxt = tmp;
  }
  return cur;
}

// ============================================================================
// Native MapLibre GL JS v5 3D Globe Initialization
// ============================================================================
function buildReefsGeoJSON(yearIdx) {
  const { count, lats, lons, areas, cellIdxs, risks, basins } = state.reefs;
  const nYears = state.meta.years.length;
  const dhwArr = state.reefCellDhw;
  const useLive5km = state.feedMode === 'realtime' && !!state.rtReefDhw;
  const filterBasinId = state.activeBasin === 'ALL' ? -1 : state.meta.basins.indexOf(state.activeBasin);

  if (!reefGeoJSON) {
    const features = new Array(count);
    for (let i = 0; i < count; i++) {
      features[i] = {
        type: 'Feature',
        properties: {
          idx: i,
          area: areas[i],
          rk: risks[i],
          col: '#0d9488',
          op: 0.92,
        },
        geometry: { type: 'Point', coordinates: [lons[i], lats[i]] },
      };
    }
    reefGeoJSON = { type: 'FeatureCollection', features };
  }

  const feats = reefGeoJSON.features;
  for (let i = 0; i < count; i++) {
    let col;
    if (state.reefMode === 'live') {
      const dhw = useLive5km ? state.rtReefDhw[i] * 0.1 : dhwArr[cellIdxs[i] * nYears + yearIdx] * 0.1;
      col = dhw >= 8.0 ? '#be123c' : dhw >= 4.0 ? '#e05a2b' : dhw >= 1.0 ? '#d99b06' : '#0d9488';
    } else {
      const rk = risks[i];
      col = rk >= 80 ? '#be123c' : rk >= 65 ? '#e05a2b' : rk >= 45 ? '#d97706' : rk >= 25 ? '#0074b2' : '#0d9488';
    }
    const p = feats[i].properties;
    p.col = col;
    p.op = (filterBasinId < 0 || basins[i] === filterBasinId) ? 0.94 : 0.10;
  }
  return reefGeoJSON;
}

function getDhwColorAndLabel(dhw) {
  if (dhw >= 8.0) return { col: '#be123c', label: 'Alert 2+ (Severe)', bg: '#ffe4e8', fg: '#9f1239' };
  if (dhw >= 4.0) return { col: '#e05a2b', label: 'Alert 1 (Bleaching)', bg: '#ffedd5', fg: '#c2410c' };
  if (dhw >= 1.0) return { col: '#d99b06', label: 'Thermal Watch', bg: '#fef3c7', fg: '#b45309' };
  return { col: '#0d9488', label: 'No Stress', bg: '#ccfbf1', fg: '#0f766e' };
}

function buildStationsGeoJSON(yearIdx) {
  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  if (!stationGeoJSON) {
    stationGeoJSON = {
      type: 'FeatureCollection',
      features: state.stations.map((s) => ({
        type: 'Feature',
        properties: { id: s.id, name: s.name, col: '#0d9488' },
        geometry: { type: 'Point', coordinates: [s.lon, s.lat] },
      })),
    };
  }
  const feats = stationGeoJSON.features;
  for (let i = 0; i < state.stations.length; i++) {
    const s = state.stations[i];
    if (state.reefMode === 'live') {
      const rt = state.rtStations[String(s.id)];
      const dhw = (isRt && rt && rt.sat_dhw != null) ? rt.sat_dhw : (s.peak_dhw[yearIdx] ?? 0);
      feats[i].properties.col = getDhwColorAndLabel(dhw).col;
    } else {
      feats[i].properties.col = TIER_COLORS[s.risk_tier] || '#0074b2';
    }
  }
  return stationGeoJSON;
}

function buildCoralWatchGeoJSON() {
  return {
    type: 'FeatureCollection',
    features: state.coralwatch.map((s, idx) => {
      const sc = s.avg_score ?? 3.5;
      const col = sc <= 2.5 ? '#be123c' : sc < 3.5 ? '#d97706' : '#059669';
      return {
        type: 'Feature',
        properties: { cwIdx: idx, col, site: s.site_name, score: sc },
        geometry: { type: 'Point', coordinates: [s.lon, s.lat] },
      };
    }),
  };
}

function initMapLibreGlobe(countriesGeo, coastGeo) {
  return new Promise((resolve) => {
    // Pre-paint ocean canvas before map creates WebGL texture
    renderOceanCanvas(state.yearIdx, false);

    map = new maplibregl.Map({
      container: 'globe-map',
      center: [128, 3],
      zoom: 2.05,
      minZoom: 1.2,
      maxZoom: 16.5,
      pitch: 0,
      bearing: 0,
      antialias: true,
      renderWorldCopies: false,
      attributionControl: false,
      style: {
        version: 8,
        projection: { type: 'globe' },
        sky: {
          'sky-color': '#ebf1f7',
          'horizon-color': '#d2e4f4',
          'fog-color': '#e8eff6',
          'sky-horizon-blend': 0.55,
          'horizon-fog-blend': 0.7,
          'fog-ground-blend': 0.0,
          'atmosphere-blend': ['interpolate', ['linear'], ['zoom'], 0, 0.85, 5, 0.55, 7, 0],
        },
        sources: {
          'esri-satellite': {
            type: 'raster',
            tiles: [
              'https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}',
            ],
            tileSize: 256,
            maxzoom: 17,
          },
          'ocean-canvas': {
            type: 'canvas',
            canvas: 'ocean-data-canvas',
            animate: false,
            coordinates: [
              [-180, 85.051129],
              [180, 85.051129],
              [180, -85.051129],
              [-180, -85.051129],
            ],
          },
          'countries-geo': {
            type: 'geojson',
            data: countriesGeo,
          },
          'coastline-geo': {
            type: 'geojson',
            data: coastGeo,
          },
          'daynight-geo': {
            type: 'geojson',
            data: buildNightHemisphereGeoJSON(getSolarDate()),
          },
          'reefs-geo': {
            type: 'geojson',
            data: buildReefsGeoJSON(state.yearIdx),
          },
          'stations-geo': {
            type: 'geojson',
            data: buildStationsGeoJSON(state.yearIdx),
          },
          'coralwatch-geo': {
            type: 'geojson',
            data: buildCoralWatchGeoJSON(),
          },
          'beacon-geo': {
            type: 'geojson',
            data: { type: 'FeatureCollection', features: [] },
          },
        },
        layers: [
          // 1. Calm ocean base fallback
          {
            id: 'bg-ocean',
            type: 'background',
            paint: { 'background-color': '#d7e7f2' },
          },
          // 2. Full-Earth Esri World Imagery Satellite tiles (available seamlessly z0..z17!)
          {
            id: 'satellite-base',
            type: 'raster',
            source: 'esri-satellite',
            layout: { visibility: 'none' },
            paint: { 'raster-opacity': 1.0 },
          },
          // 3. Dynamic Climate / Ocean / Solar / UV Web Mercator Canvas Layer
          {
            id: 'ocean-data-layer',
            type: 'raster',
            source: 'ocean-canvas',
            paint: {
              'raster-opacity': state.oceanOpacity,
              'raster-resampling': 'linear',
              'raster-fade-duration': 0,
            },
          },
          // 4. Clean Environmental Land Polygons (visible in Atlas mode; translucent on Solar/UV; hidden in Satellite mode)
          {
            id: 'land-fill',
            type: 'fill',
            source: 'countries-geo',
            paint: {
              'fill-color': '#edf1ec',
              'fill-opacity': 1.0,
            },
          },
          // 5. Crisp Vector Country Borders & 50m Charcoal Coastlines (auto-fade on high-zoom Satellite!)
          {
            id: 'country-borders',
            type: 'line',
            source: 'countries-geo',
            paint: {
              'line-color': '#2c3e55',
              'line-width': ['interpolate', ['linear'], ['zoom'], 1, 0.55, 5, 1.0, 10, 1.2],
              'line-opacity': ['interpolate', ['linear'], ['zoom'], 1, 0.48, 8, 0.45, 10.5, 0.12],
            },
          },
          {
            id: 'coastlines-line',
            type: 'line',
            source: 'coastline-geo',
            paint: {
              'line-color': '#111b27',
              'line-width': ['interpolate', ['linear'], ['zoom'], 1, 0.75, 5, 1.1, 9, 1.3],
              'line-opacity': ['interpolate', ['linear'], ['zoom'], 1, 0.82, 7.5, 0.78, 10, 0.18],
            },
          },
          // 7. Optional Real-Time Astronomical Day / Night Terminator
          {
            id: 'daynight-twilight',
            type: 'fill',
            source: 'daynight-geo',
            filter: ['==', ['get', 'band'], 0],
            layout: { visibility: 'none' },
            paint: { 'fill-color': '#0b2545', 'fill-opacity': 0.24 },
          },
          {
            id: 'daynight-night',
            type: 'fill',
            source: 'daynight-geo',
            filter: ['==', ['get', 'band'], -6],
            layout: { visibility: 'none' },
            paint: { 'fill-color': '#05152b', 'fill-opacity': 0.36 },
          },
          // 8. ALL 18,420 Clickable Coral Reef Dots (ALWAYS ON TOP — never overwritten!)
          {
            id: 'reefs-layer',
            type: 'circle',
            source: 'reefs-geo',
            paint: {
              'circle-radius': [
                'interpolate', ['linear'], ['zoom'],
                1.5, 2.2,
                4,   3.4,
                7,   4.8,
                11,  6.2,
                14,  7.5,
              ],
              'circle-color': ['get', 'col'],
              'circle-opacity': ['get', 'op'],
              'circle-stroke-color': '#ffffff',
              'circle-stroke-width': ['interpolate', ['linear'], ['zoom'], 1.5, 0.65, 6, 1.15, 11, 1.6],
              'circle-stroke-opacity': ['get', 'op'],
            },
          },
          // 9. 214 Named NOAA CRW Regional Virtual Stations
          {
            id: 'stations-layer',
            type: 'circle',
            source: 'stations-geo',
            paint: {
              'circle-radius': ['interpolate', ['linear'], ['zoom'], 1.5, 3.8, 5, 5.5, 9, 7.0],
              'circle-color': ['get', 'col'],
              'circle-stroke-color': '#ffffff',
              'circle-stroke-width': 2.0,
              'circle-opacity': 0.96,
            },
          },
          // 10. 125 Live CoralWatch Diver Bleaching Surveys (distinct bright ring)
          {
            id: 'coralwatch-layer',
            type: 'circle',
            source: 'coralwatch-geo',
            paint: {
              'circle-radius': ['interpolate', ['linear'], ['zoom'], 1.5, 4.2, 5, 6.0, 9, 7.5],
              'circle-color': ['get', 'col'],
              'circle-stroke-color': '#011b37',
              'circle-stroke-width': 2.2,
              'circle-opacity': 0.98,
            },
          },
          // 11. Selection Highlight Ring
          {
            id: 'beacon-layer',
            type: 'circle',
            source: 'beacon-geo',
            paint: {
              'circle-radius': 13,
              'circle-color': 'rgba(0, 116, 178, 0.14)',
              'circle-stroke-color': '#003882',
              'circle-stroke-width': 3.0,
            },
          },
        ],
      },
    });

    map.on('load', () => {
      initCountryLabels();
      setupMapInteractions();
      map.on('render', updateCountryLabels);
      map.on('moveend', updateCountryLabels);
      requestAnimationFrame(animateLoop);
      resolve();
    });
  });
}

// ============================================================================
// Dynamic Ocean / Solar / UV Web Mercator 2K Canvas Renderer (Smooth Hermite Interpolation!)
// ============================================================================
function sampleLiveCloud(latDeg, lonDeg) {
  const g = state.rtCloudSmooth;
  if (!g || !state.rtMeta) return 0.30;
  const nLat = state.rtMeta.cloud_n_lat || 12;
  const nLon = state.rtMeta.cloud_n_lon || 24;
  // g_lats: +78 -> -78; g_lons: -172.5 -> +172.5 (15 deg periodic wrap)
  let fi = ((78.0 - latDeg) / 156.0) * (nLat - 1);
  fi = Math.max(0, Math.min(nLat - 1.0001, fi));
  let fj = ((lonDeg + 172.5) / 360.0) * nLon;
  if (fj < 0) fj += nLon;
  else if (fj >= nLon) fj -= nLon;

  const i0 = fi | 0;
  const i1 = i0 + 1 < nLat ? i0 + 1 : i0;
  const j0 = (fj | 0) % nLon;
  const j1 = (j0 + 1) % nLon;
  // Smoothstep cubic Hermite weights eliminate cell-boundary creases completely!
  const ty = fi - i0;
  const tx = fj - (fj | 0);
  const wy = ty * ty * (3.0 - 2.0 * ty);
  const wx = tx * tx * (3.0 - 2.0 * tx);
  const cc = g[i0 * nLon + j0] * (1 - wx) * (1 - wy) + g[i0 * nLon + j1] * wx * (1 - wy) +
             g[i1 * nLon + j0] * (1 - wx) * wy       + g[i1 * nLon + j1] * wx * wy;
  return Math.max(0, Math.min(1, cc));
}

function flushCanvasToMapLibre() {
  if (!map) return;
  const src = map.getSource('ocean-canvas');
  if (!src) return;
  if (typeof src.play === 'function') {
    src.play();
    map.once('render', () => {
      if (typeof src.pause === 'function') src.pause();
    });
  }
  map.triggerRepaint();
}

function syncLandFillVisibility() {
  if (!map || !map.getLayer('land-fill')) return;
  const isSolar = state.oceanMode === 'solar' || state.oceanMode === 'solar_cumul' || state.oceanMode === 'uv';
  if (state.baseMap === 'satellite') {
    map.setLayoutProperty('satellite-base', 'visibility', 'visible');
    map.setLayoutProperty('land-fill', 'visibility', 'none');
    // Fade out coarse 50m black coastline polygons cleanly at z >= 7.5 so real sub-meter satellite island coasts shine!
    map.setPaintProperty('coastlines-line', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.72, 6, 0.50, 8.2, 0.0]);
    map.setPaintProperty('country-borders', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.45, 7, 0.35, 9.5, 0.0]);
  } else {
    map.setLayoutProperty('satellite-base', 'visibility', 'none');
    map.setLayoutProperty('land-fill', 'visibility', 'visible');
    map.setPaintProperty('land-fill', 'fill-opacity', isSolar ? 0.20 : 1.0);
    map.setPaintProperty('coastlines-line', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.82, 8, 0.78, 12, 0.35]);
    map.setPaintProperty('country-borders', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.48, 8, 0.44, 12, 0.20]);
  }
  map.setPaintProperty('ocean-data-layer', 'raster-opacity', state.oceanOpacity);
}

function renderOceanCanvas(yearIdx, upload = true) {
  if (!oceanCtx || !mercRowLats) return;
  const W = oceanCanvas.width;  // 2048
  const H = oceanCanvas.height; // 1024
  const data = oceanImgData.data;

  const isRealtime = state.feedMode === 'realtime' && !!state.rtMeta;
  const mode = state.oceanMode;
  const isSolarLayer = mode === 'solar' || mode === 'solar_cumul' || mode === 'uv';

  // --- CASE A: Real-Time Instantaneous Solar Irradiance (W/m^2) or UV Index ---
  if (isRealtime && (mode === 'solar' || mode === 'uv')) {
    const d = getSolarDate();
    const { lat: sLat, lon: sLon } = getSubsolarLatLon(d);
    const sLatRad = degToRad(sLat);
    const sLonRad = degToRad(sLon);
    const sinSLat = Math.sin(sLatRad);
    const cosSLat = Math.cos(sLatRad);
    const lut = mode === 'uv' ? LUT_UV : LUT_SOLAR;
    const maxVal = mode === 'uv' ? 13.0 : 1050.0;
    const invRange = 255.0 / maxVal;

    for (let py = 0; py < H; py++) {
      const lat = mercRowLats[py];
      const latRad = degToRad(lat);
      const sinLat = Math.sin(latRad);
      const cosLat = Math.cos(latRad);
      const ozoneBoost = 1.0 + 0.14 * Math.cos(latRad * 2.0);
      for (let px = 0; px < W; px++) {
        const lon = -180.0 + ((px + 0.5) / W) * 360.0;
        const cosZ = sinLat * sinSLat + cosLat * cosSLat * Math.cos(degToRad(lon) - sLonRad);
        let val = 0.0;
        if (cosZ > 0.0) {
          const clearSky = 1361.0 * cosZ * Math.pow(0.76, Math.pow(Math.max(cosZ, 0.05), -0.678));
          const cc = sampleLiveCloud(lat, lon);
          // Smooth, natural cloud transmittance (no artificial jagged creases!)
          const cloudTrans = 1.0 - 0.50 * Math.pow(cc, 1.75);
          val = mode === 'solar'
            ? clearSky * cloudTrans
            : 12.6 * Math.pow(cosZ, 1.32) * ozoneBoost * (1.0 - 0.46 * Math.pow(cc, 1.75));
        }
        let ci = Math.round(val * invRange);
        if (ci < 0) ci = 0; else if (ci > 255) ci = 255;
        const c3 = ci * 3;
        const idx4 = (py * W + px) * 4;
        data[idx4] = lut[c3]; data[idx4 + 1] = lut[c3 + 1]; data[idx4 + 2] = lut[c3 + 2]; data[idx4 + 3] = 255;
      }
    }
    oceanCtx.putImageData(oceanImgData, 0, 0);
    if (upload) { syncLandFillVisibility(); flushCanvasToMapLibre(); }
    return;
  }

  // Choose active grid: Live 0.25-deg NOAA CRW -> ERA5 0.5/0.25-deg -> ERSSTv5 / NCEP 2-deg
  let grid, nLat, nLon, latNorth, latStep, lonWest, lonStep, lut, minVal, maxVal, scale, valOffset, offset, sentinel;
  let handled = false;

  if (isRealtime && !isSolarLayer && state.rtSstGrid) {
    nLat = state.rtMeta.grid_n_lat; // 720
    nLon = state.rtMeta.grid_n_lon; // 1440
    latNorth = 90.0 - (90.0 / nLat);
    latStep = 180.0 / nLat;
    lonWest = -180.0 + (180.0 / nLon);
    lonStep = 360.0 / nLon;
    offset = 0;
    if (mode === 'anom') {
      grid = state.rtSstaGrid; lut = LUT_ANOM; minVal = -2.5; maxVal = 2.5;
      scale = state.rtMeta.ssta_scale; valOffset = 0; sentinel = -128;
    } else if (mode === 'dhw') {
      grid = state.rtDhwGrid; lut = LUT_DHW; minVal = 0.0; maxVal = 16.0;
      scale = state.rtMeta.dhw_scale; valOffset = 0; sentinel = 255;
    } else {
      grid = state.rtSstGrid; lut = LUT_ABS; minVal = -2.0; maxVal = 31.5;
      scale = state.rtMeta.sst_scale; valOffset = state.rtMeta.sst_offset; sentinel = -128;
    }
    handled = true;
  }

  if (!handled && !isRealtime && state.era5Meta) {
    const yr = state.meta.years[yearIdx];
    const eraKey = mode === 'uv' ? 'solar' : mode;
    if (eraKey === 'solar_cumul' || (yr >= state.era5Meta.start_year && yr <= state.era5Meta.end_year)) {
      if (!state.era5Grids[eraKey]) {
        ensureEra5Layer(eraKey);
      } else {
        const em = state.era5Meta;
        const isCumul = mode === 'solar_cumul';
        nLat = isCumul ? em.cumul_n_lat : em.grid_n_lat;
        nLon = isCumul ? em.cumul_n_lon : em.grid_n_lon;
        latNorth = 90.0 - (90.0 / nLat);
        latStep = 180.0 / nLat;
        lonWest = -180.0 + (180.0 / nLon);
        lonStep = 360.0 / nLon;
        const eIdx = Math.max(0, Math.min(em.years.length - 1, yr - em.start_year));
        grid = state.era5Grids[eraKey];
        if (isCumul) {
          lut = LUT_SOLAR; minVal = 60.0; maxVal = 225.0;
          scale = em.cumul_scale; valOffset = 0; offset = 0; sentinel = -99999;
        } else if (mode === 'solar' || mode === 'uv') {
          lut = mode === 'uv' ? LUT_UV : LUT_SOLAR;
          minVal = mode === 'uv' ? 0.5 : 50.0; maxVal = mode === 'uv' ? 13.0 : 300.0;
          scale = mode === 'uv' ? (em.solar_scale / 21.5) : em.solar_scale;
          valOffset = 0; offset = eIdx * nLat * nLon; sentinel = -99999;
        } else if (mode === 'dhw') {
          lut = LUT_DHW; minVal = 0.0; maxVal = 16.0;
          scale = em.dhw_scale; valOffset = 0; offset = eIdx * nLat * nLon; sentinel = 255;
        } else if (mode === 'abs') {
          lut = LUT_ABS; minVal = -2.0; maxVal = 31.5;
          scale = em.abs_scale; valOffset = em.abs_offset; offset = eIdx * nLat * nLon; sentinel = -128;
        } else {
          lut = LUT_ANOM; minVal = -2.5; maxVal = 2.5;
          scale = em.anom_scale; valOffset = 0; offset = eIdx * nLat * nLon; sentinel = -128;
        }
        handled = true;
      }
    }
  }

  if (!handled) {
    nLat = state.meta.grid_n_lat; // 89 (88..-88 step 2)
    nLon = state.meta.grid_n_lon; // 180 (-180..178 step 2)
    latNorth = 88.0;
    latStep = 2.0;
    lonWest = -180.0;
    lonStep = 2.0;
    const stride = nLat * nLon;
    if (mode === 'solar_cumul' && state.solarCumulGrid) {
      grid = state.solarCumulGrid; lut = LUT_SOLAR; minVal = 55.0; maxVal = 205.0;
      scale = state.solarMeta.cumul_scale; valOffset = 0; offset = 0; sentinel = -99999;
    } else if ((mode === 'solar' || mode === 'uv') && state.solarWm2Grid && state.solarMeta) {
      const yr = state.meta.years[yearIdx];
      const sIdx = Math.max(0, Math.min(state.solarMeta.years.length - 1, yr - state.solarMeta.start_year));
      grid = state.solarWm2Grid; lut = mode === 'uv' ? LUT_UV : LUT_SOLAR;
      minVal = mode === 'uv' ? 0.5 : 50.0; maxVal = mode === 'uv' ? 13.0 : 300.0;
      scale = mode === 'uv' ? (state.solarMeta.wm2_scale / 21.5) : state.solarMeta.wm2_scale;
      valOffset = 0; offset = sIdx * stride; sentinel = -99999;
    } else if (mode === 'dhw') {
      grid = state.dhwGrid; lut = LUT_DHW; minVal = 0.0; maxVal = 16.0;
      scale = 0.1; valOffset = 0; offset = yearIdx * stride; sentinel = 255;
    } else if (mode === 'abs') {
      grid = state.absGrid; lut = LUT_ABS; minVal = -2.0; maxVal = 31.5;
      scale = state.meta.abs_scale; valOffset = state.meta.abs_offset; offset = yearIdx * stride; sentinel = -128;
    } else {
      grid = state.anomGrid; lut = LUT_ANOM; minVal = -2.5; maxVal = 2.5;
      scale = state.meta.anom_scale; valOffset = 0; offset = yearIdx * stride; sentinel = -128;
    }
  }

  const invRange = 255.0 / (maxVal - minVal);
  const invLatStep = 1.0 / latStep;
  const invLonStep = 1.0 / lonStep;

  for (let py = 0; py < H; py++) {
    const lat = mercRowLats[py];
    let fi = (latNorth - lat) * invLatStep;
    if (fi < 0) fi = 0;
    else if (fi > nLat - 1.0001) fi = nLat - 1.0001;
    const i0 = fi | 0;
    const i1 = i0 + 1 < nLat ? i0 + 1 : i0;
    // Smooth cubic Hermite weights eliminate coarse grid-cell blockiness on SST, DHW, Solar & UV!
    const ty = fi - i0;
    const wy = ty * ty * (3.0 - 2.0 * ty);
    const wy0 = 1.0 - wy;
    const row0 = offset + i0 * nLon;
    const row1 = offset + i1 * nLon;

    for (let px = 0; px < W; px++) {
      const lon = -180.0 + ((px + 0.5) / W) * 360.0;
      let fj = (lon - lonWest) * invLonStep;
      if (fj < 0) fj += nLon;
      else if (fj >= nLon) fj -= nLon;
      const j0 = (fj | 0) % nLon;
      const j1 = (j0 + 1) % nLon;
      const tx = fj - (fj | 0);
      const wx = tx * tx * (3.0 - 2.0 * tx);
      const wx0 = 1.0 - wx;

      const v00 = grid[row0 + j0];
      const v01 = grid[row0 + j1];
      const v10 = grid[row1 + j0];
      const v11 = grid[row1 + j1];

      let sum = 0.0, wsum = 0.0;
      if (v00 !== sentinel) { const w = wx0 * wy0; sum += v00 * w; wsum += w; }
      if (v01 !== sentinel) { const w = wx  * wy0; sum += v01 * w; wsum += w; }
      if (v10 !== sentinel) { const w = wx0 * wy;  sum += v10 * w; wsum += w; }
      if (v11 !== sentinel) { const w = wx  * wy;  sum += v11 * w; wsum += w; }

      const idx4 = (py * W + px) * 4;
      if (wsum === 0.0) {
        // Transparent over land so Satellite Earth shines through cleanly when Base Map = Satellite!
        data[idx4] = 222; data[idx4 + 1] = 236; data[idx4 + 2] = 245; data[idx4 + 3] = 0;
      } else {
        const rawVal = (sum / wsum) * scale + valOffset;
        let ci = Math.round((rawVal - minVal) * invRange);
        if (ci < 0) ci = 0; else if (ci > 255) ci = 255;
        const c3 = ci * 3;
        data[idx4] = lut[c3]; data[idx4 + 1] = lut[c3 + 1]; data[idx4 + 2] = lut[c3 + 2]; data[idx4 + 3] = 255;
      }
    }
  }

  oceanCtx.putImageData(oceanImgData, 0, 0);
  if (upload) {
    syncLandFillVisibility();
    flushCanvasToMapLibre();
  }
}

function updateReefColors(yearIdx) {
  if (!map) return;
  if (state.reefMode === 'off') {
    map.setLayoutProperty('reefs-layer', 'visibility', 'none');
  } else {
    map.setLayoutProperty('reefs-layer', 'visibility', 'visible');
    const src = map.getSource('reefs-geo');
    if (src) src.setData(buildReefsGeoJSON(yearIdx));
  }
  // Keep 214 Named Regions synchronized with the same Bleaching vs Risk Index color logic!
  const stSrc = map.getSource('stations-geo');
  if (stSrc) stSrc.setData(buildStationsGeoJSON(yearIdx));
}

function updateYear(yearIdx, forceCharts = false) {
  state.yearIdx = Math.max(0, Math.min(state.meta.years.length - 1, yearIdx));
  const yr = state.meta.years[state.yearIdx];

  renderOceanCanvas(state.yearIdx, true);
  updateReefColors(state.yearIdx);
  updateLegends();

  const fmtSigned = (v) => `${v >= 0 ? '+' : ''}${v.toFixed(2)}°C`;
  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  const ts = state.globalTs;
  const gAnom = isRt ? state.rtMeta.global_ssta : ts.global_ocean_anom[state.yearIdx];
  const rAnom = isRt ? state.rtMeta.reef_ssta : ts.reef_mean_anom[state.yearIdx];
  const rSst = isRt ? state.rtMeta.reef_sst : ts.reef_mean_sst[state.yearIdx];
  const bleachPct = isRt ? state.rtMeta.reef_bleach_alert1_pct : ts.pct_any_bleach[state.yearIdx];

  document.getElementById('kpi-year').textContent = isRt ? 'LIVE' : (yr === 2026 ? '2026*' : String(yr));
  const elGA = document.getElementById('kpi-global-anom');
  elGA.textContent = fmtSigned(gAnom);
  elGA.style.color = gAnom >= 0.6 ? '#be123c' : gAnom >= 0.2 ? '#c2410c' : '#0074b2';

  document.getElementById('kpi-reef-sst').textContent = `${rSst.toFixed(2)}°C`;

  const elRA = document.getElementById('kpi-reef-anom');
  elRA.textContent = fmtSigned(rAnom);
  elRA.style.color = rAnom >= 0.6 ? '#be123c' : rAnom >= 0.2 ? '#c2410c' : '#0074b2';

  const elBP = document.getElementById('kpi-bleach-pct');
  elBP.textContent = `${bleachPct.toFixed(1)}%`;
  elBP.style.color = bleachPct >= 50 ? '#be123c' : bleachPct >= 20 ? '#d9571e' : '#0d9488';

  document.getElementById('year-slider').value = String(yr);
  document.getElementById('slider-year-label').textContent = String(yr);
  document.querySelectorAll('.era-chips button').forEach((btn) => {
    btn.classList.toggle('active', Number(btn.dataset.year) === yr);
  });

  if (chartGlobalTemp) chartGlobalTemp.draw();
  if (chartGlobalBleach) chartGlobalBleach.draw();
  if (chartStationHistory) chartStationHistory.draw();
  if (forceCharts) {
    if (chartGlobalTemp) chartGlobalTemp.update('none');
    if (chartGlobalBleach) chartGlobalBleach.update('none');
  }
}

// ============================================================================
// Sun Position & Day/Night Update
// ============================================================================
function updateSunPosition() {
  const d = getSolarDate();
  const el = document.getElementById('utc-time-readout');
  if (el) {
    const hh = String(d.getUTCHours()).padStart(2, '0');
    const mm = String(d.getUTCMinutes()).padStart(2, '0');
    el.textContent = state.utcCustomMinutes === null ? `LIVE ${hh}:${mm} UTC` : `${hh}:${mm} UTC`;
  }
  if (map && state.showDayNight) {
    const src = map.getSource('daynight-geo');
    if (src) src.setData(buildNightHemisphereGeoJSON(d));
  }
}

// ============================================================================
// Floating Arial Country Labels (with Spherical Front-Hemisphere Culling)
// ============================================================================
function initCountryLabels() {
  const container = document.getElementById('country-labels-layer');
  if (!container || !state.countriesData) return;
  container.innerHTML = '';
  countryLabelItems = [];
  for (const c of state.countriesData.countries) {
    const el = document.createElement('div');
    el.className = `country-label${c.reef_sites > 0 ? ' has-reefs' : ''}`;
    el.textContent = c.name;
    if (c.reef_sites > 0) {
      el.title = `${c.name}: ${Math.round(c.reef_area_km2).toLocaleString()} km² coral reefs · Click for government protection & risk`;
      el.addEventListener('click', (e) => {
        e.stopPropagation();
        selectCountry(c);
      });
    }
    el.style.display = 'none';
    container.appendChild(el);
    const la = degToRad(c.lat), lo = degToRad(c.lon);
    countryLabelItems.push({
      c, el,
      ux: Math.cos(la) * Math.cos(lo),
      uy: Math.cos(la) * Math.sin(lo),
      uz: Math.sin(la),
    });
  }
}

function updateCountryLabels() {
  if (!map || !state.showCountries || !countryLabelItems.length) return;
  const z = map.getZoom();
  const center = map.getCenter();
  const cLa = degToRad(center.lat), cLo = degToRad(center.lng);
  const cx = Math.cos(cLa) * Math.cos(cLo);
  const cy = Math.cos(cLa) * Math.sin(cLo);
  const cz = Math.sin(cLa);

  const w = window.innerWidth;
  const h = window.innerHeight;
  const bounds = map.getBounds();
  const maxRank = z < 2.3 ? 2 : z < 3.4 ? 3 : z < 5.0 ? 5 : 9;
  const minReefArea = z < 2.3 ? 2500 : z < 3.4 ? 450 : 0;
  // Hide country labels when zoomed into individual reef crests
  const tooClose = z > 9.2;

  for (let i = 0; i < countryLabelItems.length; i++) {
    const item = countryLabelItems[i];
    const { c, el, ux, uy, uz } = item;
    if (tooClose) { el.style.display = 'none'; continue; }
    const isImportantReef = c.reef_area_km2 >= minReefArea && c.reef_sites > 0;
    if (c.label_rank > maxRank && !isImportantReef) { el.style.display = 'none'; continue; }

    // Front-hemisphere visibility check (globe mode) + strict viewport bounds check (regional mode)
    const dot = ux * cx + uy * cy + uz * cz;
    if (dot < 0.26) { el.style.display = 'none'; continue; }
    if (z >= 4.5 && !bounds.contains([c.lon, c.lat])) { el.style.display = 'none'; continue; }

    const pt = map.project([c.lon, c.lat]);
    if (!pt || pt.x < 12 || pt.x > w - 12 || pt.y < 68 || pt.y > h - 98) {
      el.style.display = 'none';
      continue;
    }
    el.style.display = 'block';
    el.style.left = `${pt.x.toFixed(1)}px`;
    el.style.top = `${pt.y.toFixed(1)}px`;
    el.style.opacity = z < 5.5 ? String(Math.min(0.95, (dot - 0.22) * 2.5)) : '0.92';
  }
}

// ============================================================================
// Map Interactions (Hover & Click across 18,420 Reefs, 214 Regions, CoralWatch & 5m Habitats!)
// ============================================================================
function flyToLatLon(lat, lon, zoom = 4.6) {
  if (!map) return;
  map.flyTo({ center: [lon, lat], zoom, duration: 950, essential: true });
}

function setupMapInteractions() {
  const tooltip = document.getElementById('hover-tooltip');
  const interactiveLayers = ['coralwatch-layer', 'stations-layer', 'reefs-layer'];

  // Generous 20x20 px hit-box search picking the closest visible point so dots are effortless to hover & click!
  function queryNearestFeature(pt) {
    const pad = 10;
    const bbox = [[pt.x - pad, pt.y - pad], [pt.x + pad, pt.y + pad]];
    const feats = map.queryRenderedFeatures(bbox, { layers: interactiveLayers });
    if (!feats.length) return null;

    // Slight priority bonus for diver surveys & named stations when directly overlapping a reef dot
    const priorityBonus = { 'coralwatch-layer': 3.5, 'stations-layer': 2.0, 'reefs-layer': 0.0 };
    let best = null;
    let bestScore = Infinity;
    for (let i = 0; i < feats.length; i++) {
      const f = feats[i];
      const coords = f.geometry && f.geometry.coordinates;
      if (!coords) continue;
      const proj = map.project(coords);
      const dist = Math.hypot(proj.x - pt.x, proj.y - pt.y);
      const score = dist - (priorityBonus[f.layer.id] || 0);
      if (score < bestScore) {
        bestScore = score;
        best = f;
      }
    }
    return best;
  }

  map.on('mousemove', (e) => {
    const f = queryNearestFeature(e.point);
    if (!f) {
      map.getCanvas().style.cursor = '';
      tooltip.classList.add('hidden');
      return;
    }
    const layerId = f.layer.id;
    map.getCanvas().style.cursor = 'pointer';

    const yr = state.meta.years[state.yearIdx];
    const isRt = state.feedMode === 'realtime' && !!state.rtMeta;

    if (layerId === 'coralwatch-layer') {
      const s = state.coralwatch[f.properties.cwIdx];
      if (!s) return;
      const scCol = s.avg_score <= 2.5 ? '#be123c' : s.avg_score < 3.5 ? '#d97706' : '#059669';
      tooltip.innerHTML = `
        <div class="tt-title">CoralWatch Diver Survey</div>
        <div class="tt-sub">${s.site_name} · ${s.date}</div>
        <div class="tt-grid">
          <span class="tt-k">Health Chart Score</span><span class="tt-v" style="color:${scCol}">${s.avg_score.toFixed(1)} / 6.0</span>
          <span class="tt-k">Corals Surveyed</span><span class="tt-v">${s.coral_count}</span>
          ${s.water_temp_c != null ? `<span class="tt-k">In-Situ Water Temp</span><span class="tt-v">${s.water_temp_c}°C</span>` : ''}
        </div>
      `;
    } else if (layerId === 'stations-layer') {
      const st = state.stations.find((x) => x.id === f.properties.id);
      if (!st) return;
      const anom = st.ann_anom[state.yearIdx];
      const dhw = st.peak_dhw[state.yearIdx];
      const rtSt = state.rtStations[String(st.id)];
      const rowsHtml = (isRt && rtSt)
        ? `
          <span class="tt-k">Live 5km SST</span><span class="tt-v">${rtSt.sat_sst != null ? rtSt.sat_sst.toFixed(1) + '°C' : '—'}</span>
          <span class="tt-k">Live 5km DHW</span><span class="tt-v">${rtSt.sat_dhw != null ? rtSt.sat_dhw.toFixed(1) : '0.0'} °C-wks</span>
          <span class="tt-k">Solar / UV Now</span><span class="tt-v">${rtSt.live_wm2 != null ? Math.round(rtSt.live_wm2) + ' W/m²' : '—'} · UV ${rtSt.live_uv != null ? rtSt.live_uv.toFixed(1) : '—'}</span>
          <span class="tt-k">Risk Score</span><span class="tt-v" style="color:${TIER_COLORS[st.risk_tier]}">${st.risk_score} (${st.risk_tier})</span>
        `
        : `
          <span class="tt-k">${yr} SST ΔT</span><span class="tt-v">${anom >= 0 ? '+' : ''}${anom.toFixed(2)}°C</span>
          <span class="tt-k">${yr} Peak DHW</span><span class="tt-v">${dhw.toFixed(1)} °C-wks</span>
          <span class="tt-k">Risk Score</span><span class="tt-v" style="color:${TIER_COLORS[st.risk_tier]}">${st.risk_score} (${st.risk_tier})</span>
        `;
      tooltip.innerHTML = `
        <div class="tt-title">${st.name}</div>
        <div class="tt-sub">${st.basin} · Click to inspect</div>
        <div class="tt-grid">${rowsHtml}</div>
      `;
    } else if (layerId === 'reefs-layer') {
      const i = f.properties.idx;
      const { areas, cellIdxs, risks, basins } = state.reefs;
      const nYears = state.meta.years.length;
      const cid = cellIdxs[i];
      const anom = state.reefCellAnom[cid * nYears + state.yearIdx] * 0.04;
      const dhw = (isRt && state.rtReefDhw) ? state.rtReefDhw[i] * 0.1 : state.reefCellDhw[cid * nYears + state.yearIdx] * 0.1;
      const rk = risks[i];
      const tier = rk >= 80 ? 'Critical' : rk >= 65 ? 'Severe' : rk >= 45 ? 'High' : rk >= 25 ? 'Moderate' : 'Low';
      const countryObj = getCountryForReefIndex(i);
      tooltip.innerHTML = `
        <div class="tt-title">${countryObj ? `${countryObj.name} Coral Reef #${i + 1}` : `Coral Reef #${i + 1}`}</div>
        <div class="tt-sub">${state.meta.basins[basins[i]]} · ${areas[i].toFixed(1)} km² · Click to inspect</div>
        <div class="tt-grid">
          <span class="tt-k">${isRt ? 'Live 5km DHW' : yr + ' Peak DHW'}</span><span class="tt-v">${dhw.toFixed(1)} °C-wks</span>
          <span class="tt-k">${yr} SST ΔT</span><span class="tt-v">${anom >= 0 ? '+' : ''}${anom.toFixed(2)}°C</span>
          <span class="tt-k">Risk Score</span><span class="tt-v" style="color:${TIER_COLORS[tier]}">${rk} (${tier})</span>
        </div>
      `;
    } else if (layerId === 'aca-habitats-fill') {
      const cls = f.properties.class_name || 'Coral Habitat';
      const a = f.properties.area_sqkm;
      const areaTxt = typeof a === 'number'
        ? (a >= 0.01 ? `${a.toFixed(2)} km²` : `${Math.round(a * 1e6).toLocaleString()} m²`)
        : '';
      tooltip.innerHTML = `
        <div class="tt-title">${cls}</div>
        <div class="tt-sub">5m Allen Coral Atlas${areaTxt ? ' · ' + areaTxt : ''}</div>
      `;
    }

    const pt = e.originalEvent;
    tooltip.style.left = `${Math.min(window.innerWidth - 235, pt.clientX + 16)}px`;
    tooltip.style.top = `${Math.min(window.innerHeight - 145, pt.clientY + 14)}px`;
    tooltip.classList.remove('hidden');
  });

  map.on('mouseout', () => tooltip.classList.add('hidden'));

  map.on('click', (e) => {
    const f = queryNearestFeature(e.point);
    if (!f) return;
    if (f.layer.id === 'coralwatch-layer') {
      const s = state.coralwatch[f.properties.cwIdx];
      if (s) selectCoralWatchSurvey(s);
    } else if (f.layer.id === 'stations-layer') {
      const st = state.stations.find((x) => x.id === f.properties.id);
      if (st) selectStation(st, true);
    } else if (f.layer.id === 'reefs-layer') {
      selectReefDot(f.properties.idx, true);
    }
  });
}

// ============================================================================
// Station, Individual Reef, Diver Survey & Country Selection
// ============================================================================
function setBeacon(lat, lon) {
  if (!map) return;
  const src = map.getSource('beacon-geo');
  if (!src) return;
  src.setData(
    lat == null
      ? { type: 'FeatureCollection', features: [] }
      : { type: 'FeatureCollection', features: [{ type: 'Feature', geometry: { type: 'Point', coordinates: [lon, lat] } }] }
  );
}

function getCountryForReefIndex(reefIdx) {
  if (!state.countriesData || !state.reefCountryIdx) return null;
  const cid = state.reefCountryIdx[reefIdx];
  if (cid === 65535 || cid >= state.countriesData.countries.length) return null;
  return state.countriesData.countries[cid];
}

function findNearestCountry(lat, lon) {
  if (!state.countriesData) return null;
  if (state.reefs && state.reefCountryIdx) {
    let bestD2 = 4.0, bestReef = -1;
    const { count, lats, lons } = state.reefs;
    for (let i = 0; i < count; i++) {
      const d2 = (lats[i] - lat) ** 2 + (lons[i] - lon) ** 2;
      if (d2 < bestD2) { bestD2 = d2; bestReef = i; }
    }
    if (bestReef >= 0) {
      const c = getCountryForReefIndex(bestReef);
      if (c) return c;
    }
  }
  let best = null, bestD2 = 999999;
  for (const c of state.countriesData.countries) {
    if (!c.reef_sites) continue;
    const d2 = ((c.reef_lat ?? c.lat) - lat) ** 2 + ((c.reef_lon ?? c.lon) - lon) ** 2;
    if (d2 < bestD2) { bestD2 = d2; best = c; }
  }
  return best;
}

function findNearestStation(lat, lon) {
  let best = state.stations[0], bestD2 = 999999;
  for (const s of state.stations) {
    const d2 = (s.lat - lat) ** 2 + (s.lon - lon) ** 2;
    if (d2 < bestD2) { bestD2 = d2; best = s; }
  }
  return best;
}

function populateGovAndCoralWatch(lat, lon, countryObj) {
  const govCard = document.getElementById('insp-gov-card');
  if (countryObj && countryObj.gov) {
    govCard.classList.remove('hidden');
    document.getElementById('insp-gov-country').textContent = `${countryObj.name} · Coral Reef Protection`;
    document.getElementById('insp-gov-agency').textContent = countryObj.gov.agency;
    document.getElementById('insp-gov-program').textContent = countryObj.gov.program;
    const links = [];
    if (countryObj.gov.url) links.push(`<a class="gov-link-btn" href="${countryObj.gov.url}" target="_blank" rel="noopener">Official Agency Website ↗</a>`);
    if (countryObj.gov.policy_url && countryObj.gov.policy_url !== countryObj.gov.url) {
      links.push(`<a class="gov-link-btn" href="${countryObj.gov.policy_url}" target="_blank" rel="noopener">Conservation Program ↗</a>`);
    }
    document.getElementById('insp-gov-links').innerHTML = links.join('');
  } else {
    govCard.classList.add('hidden');
  }

  const cwCard = document.getElementById('insp-cw-card');
  if (state.coralwatch.length) {
    const nearby = state.coralwatch
      .map((s) => ({ s, distDeg: Math.hypot(s.lat - lat, s.lon - lon) }))
      .filter((x) => x.distDeg <= 2.4)
      .sort((a, b) => a.distDeg - b.distDeg)
      .slice(0, 4);
    if (nearby.length) {
      cwCard.classList.remove('hidden');
      document.getElementById('insp-cw-body').innerHTML = nearby
        .map(({ s }) => {
          const scCol = s.avg_score <= 2.5 ? '#be123c' : s.avg_score < 3.5 ? '#d97706' : '#059669';
          const types = Object.entries(s.coral_types || {}).slice(0, 3).map(([k, v]) => `${k}: ${v}`).join(', ');
          return `
            <div class="cw-row">
              <div class="cw-row-top">
                <span>${s.site_name}</span>
                <span style="color:${scCol}">Score ${s.avg_score.toFixed(1)}/6</span>
              </div>
              <div class="cw-row-sub">${s.date} · ${s.coral_count} corals${s.water_temp_c != null ? ` · ${s.water_temp_c}°C` : ''}${types ? ` · ${types}` : ''}</div>
            </div>`;
        })
        .join('');
    } else {
      cwCard.classList.add('hidden');
    }
  } else {
    cwCard.classList.add('hidden');
  }
}

function selectStation(station, fly = true) {
  state.selectedStation = station;
  document.body.classList.add('inspector-open');
  document.getElementById('inspector-panel').classList.remove('hidden');
  setBeacon(station.lat, station.lon);

  if (fly) {
    flyToLatLon(station.lat, station.lon, Math.max(map.getZoom(), 5.6));
  }

  document.querySelectorAll('.station-row').forEach((row) => {
    row.classList.toggle('selected', Number(row.dataset.id) === station.id);
  });

  document.getElementById('insp-basin').textContent = station.basin;
  document.getElementById('insp-name').textContent = station.name;
  const latStr = `${Math.abs(station.lat).toFixed(2)}°${station.lat >= 0 ? 'N' : 'S'}`;
  const lonStr = `${Math.abs(station.lon).toFixed(2)}°${station.lon >= 0 ? 'E' : 'W'}`;
  document.getElementById('insp-coords').textContent = `${latStr}, ${lonStr}`;

  const tierCol = TIER_COLORS[station.risk_tier] || '#0074b2';
  document.getElementById('insp-risk-score').textContent = station.risk_score.toFixed(1);
  document.getElementById('insp-risk-dial').style.borderColor = tierCol;
  const tierEl = document.getElementById('insp-risk-tier');
  tierEl.textContent = `10y: ${station.risk_tier} Risk`;
  tierEl.className = `tier-badge tier-${station.risk_tier}`;

  // Show exact active bleaching badge (matches the globe dot color in Bleaching mode!)
  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  const rtSt0 = state.rtStations[String(station.id)];
  const activeDhw = station.isIndividualReef
    ? ((isRt && state.rtReefDhw) ? state.rtReefDhw[station.reefIdx] * 0.1 : (station.peak_dhw[state.yearIdx] ?? 0))
    : ((isRt && rtSt0 && rtSt0.sat_dhw != null) ? rtSt0.sat_dhw : (station.peak_dhw[state.yearIdx] ?? 0));
  const dhwStyle = getDhwColorAndLabel(activeDhw);
  const actEl = document.getElementById('insp-active-bleach');
  if (actEl) {
    const prefix = isRt ? 'Now' : String(state.meta.years[state.yearIdx]);
    actEl.textContent = `${prefix}: ${dhwStyle.label} (${activeDhw.toFixed(1)} DHW)`;
    actEl.style.background = dhwStyle.bg;
    actEl.style.color = dhwStyle.fg;
    actEl.style.borderColor = dhwStyle.col;
  }
  document.getElementById('insp-rank').textContent = `Rank #${station.risk_rank} of ${state.stations.length} global reef regions`;
  document.getElementById('insp-area').textContent =
    `${station.nearby_reef_area_km2.toLocaleString()} km² mapped reefs (${station.nearby_reef_sites} sites within 250 km)`;

  document.getElementById('insp-base-sst').textContent = `${station.base_sst_1854_1900.toFixed(2)}°C`;
  document.getElementById('insp-recent-sst').textContent = `${station.recent_sst_10y.toFixed(2)}°C`;
  document.getElementById('insp-delta-t').textContent = `+${station.delta_t_recent.toFixed(2)}°C`;
  document.getElementById('insp-delta-t').style.color = station.delta_t_recent >= 0.9 ? '#be123c' : '#c2410c';
  document.getElementById('insp-trend').textContent = `+${station.trend_decade_modern.toFixed(2)}°C/dec`;
  document.getElementById('insp-mmm').textContent = `${station.mmm_preind.toFixed(1)}° / ${(station.mmm_preind + 1).toFixed(1)}°C`;
  document.getElementById('insp-dhw').textContent = `${station.max_dhw_recent.toFixed(1)} DHW · ${station.alert1_freq_15y.toFixed(0)}% yrs`;

  const solSt = state.solarStations[String(station.id)];
  document.getElementById('insp-solar-mean').textContent = solSt ? `${solSt.mean_wm2_10y.toFixed(0)} W/m²` : '—';
  document.getElementById('insp-solar-cumul').textContent = solSt ? `${solSt.cumul_mwh_1948_2026.toFixed(0)} MWh/m²` : '—';

  const rtSt = state.rtStations[String(station.id)];
  const liveCard = document.getElementById('insp-live-card');
  if (rtSt && state.rtMeta) {
    liveCard.classList.remove('hidden');
    document.getElementById('insp-live-stamp').textContent = `Sat ${state.rtMeta.satellite_date}`;
    const sTxt = rtSt.sat_sst != null ? `${rtSt.sat_sst.toFixed(1)}°C` : (rtSt.live_sst != null ? `${rtSt.live_sst.toFixed(1)}°C` : '—');
    const aTxt = rtSt.sat_ssta != null ? ` (${rtSt.sat_ssta >= 0 ? '+' : ''}${rtSt.sat_ssta.toFixed(1)}°)` : '';
    document.getElementById('insp-rt-sst').textContent = `${sTxt}${aTxt}`;
    document.getElementById('insp-rt-dhw').textContent = `${(rtSt.sat_dhw ?? 0).toFixed(1)} °C-wks`;
    document.getElementById('insp-rt-wm2').textContent = rtSt.live_wm2 != null ? `${Math.round(rtSt.live_wm2)} W/m²` : '—';
    const uvStr = rtSt.live_uv != null ? `UV ${rtSt.live_uv.toFixed(1)}` : 'UV —';
    const ccStr = rtSt.live_cloud != null ? `${Math.round(rtSt.live_cloud)}% cld` : '';
    document.getElementById('insp-rt-uv').textContent = `${uvStr} · ${ccStr}`;
  } else {
    liveCard.classList.add('hidden');
  }

  const factors = [
    { label: 'Warming Burden (28%)', val: station.sub_warming, color: '#0074b2' },
    { label: 'Modern Warming Velocity (17%)', val: station.sub_velocity, color: '#d97706' },
    { label: 'Acute Bleaching Severity (30%)', val: station.sub_severity, color: '#e05a2b' },
    { label: 'Chronic Bleaching Frequency (25%)', val: station.sub_frequency, color: '#be123c' },
  ];
  document.getElementById('insp-subscores').innerHTML = factors
    .map(
      (f) => `
      <div class="sub-row">
        <div class="sub-row-head">
          <span>${f.label}</span>
          <strong style="color:#011b37">${f.val.toFixed(0)}/100</strong>
        </div>
        <div class="sub-track">
          <div class="sub-fill" style="width:${f.val}%; background:${f.color}"></div>
        </div>
      </div>`
    )
    .join('');

  renderStationChart(station);
  populateGovAndCoralWatch(station.lat, station.lon, findNearestCountry(station.lat, station.lon));
}

function selectReefDot(reefIdx, fly = true) {
  const { lats, lons, areas, cellIdxs, risks, basins } = state.reefs;
  const lat = lats[reefIdx], lon = lons[reefIdx], area = areas[reefIdx];
  const cid = cellIdxs[reefIdx], rk = risks[reefIdx];
  const basin = state.meta.basins[basins[reefIdx]];
  const tier = rk >= 80 ? 'Critical' : rk >= 65 ? 'Severe' : rk >= 45 ? 'High' : rk >= 25 ? 'Moderate' : 'Low';
  const nYears = state.meta.years.length;

  const annAnom = [], peakDhw = [];
  for (let y = 0; y < nYears; y++) {
    annAnom.push(Number((state.reefCellAnom[cid * nYears + y] * 0.04).toFixed(2)));
    peakDhw.push(Number((state.reefCellDhw[cid * nYears + y] * 0.1).toFixed(1)));
  }
  const recent10Anom = annAnom.slice(-10).reduce((a, b) => a + b, 0) / 10;
  const maxDhw10 = Math.max(...peakDhw.slice(-10));
  const alertFreq15 = (peakDhw.slice(-15).filter((v) => v >= 4.0).length / 15) * 100;
  const nearSt = findNearestStation(lat, lon);
  const countryObj = getCountryForReefIndex(reefIdx);

  const synthetic = {
    id: nearSt ? nearSt.id : -1,
    isIndividualReef: true,
    reefIdx,
    name: countryObj ? `${countryObj.name} · Reef Site #${reefIdx + 1}` : `Coral Reef Site #${reefIdx + 1}`,
    lat, lon, basin,
    risk_score: rk,
    risk_tier: tier,
    risk_rank: nearSt ? nearSt.risk_rank : 1,
    nearby_reef_area_km2: Number(area.toFixed(2)),
    nearby_reef_sites: 1,
    base_sst_1854_1900: nearSt ? nearSt.base_sst_1854_1900 : 27.4,
    recent_sst_10y: Number(((nearSt ? nearSt.base_sst_1854_1900 : 27.4) + recent10Anom).toFixed(2)),
    delta_t_recent: Number(recent10Anom.toFixed(2)),
    trend_decade_modern: nearSt ? nearSt.trend_decade_modern : 0.16,
    mmm_preind: nearSt ? nearSt.mmm_preind : 28.8,
    max_dhw_recent: maxDhw10,
    alert1_freq_15y: alertFreq15,
    sub_warming: Math.min(100, Math.max(0, (recent10Anom / 1.35) * 100)),
    sub_velocity: nearSt ? nearSt.sub_velocity : 55,
    sub_severity: Math.min(100, (maxDhw10 / 12.0) * 100),
    sub_frequency: Math.min(100, (alertFreq15 / 55) * 100),
    ann_anom: annAnom,
    peak_dhw: peakDhw,
  };

  selectStation(synthetic, false);
  document.getElementById('insp-rank').textContent = `Mapped UNEP-WCMC Coral Reef (${area.toFixed(2)} km²)`;
  document.getElementById('insp-area').textContent = nearSt ? `Nearest NOAA Region: ${nearSt.name}` : basin;
  if (state.rtReefDhw) {
    document.getElementById('insp-rt-dhw').textContent = `${(state.rtReefDhw[reefIdx] * 0.1).toFixed(1)} °C-wks (exact 5km)`;
  }
  populateGovAndCoralWatch(lat, lon, countryObj);
  if (fly) flyToLatLon(lat, lon, Math.max(map.getZoom(), 9.8));
}

function selectCoralWatchSurvey(survey) {
  const nearSt = findNearestStation(survey.lat, survey.lon);
  const countryObj = findNearestCountry(survey.lat, survey.lon);
  if (nearSt) selectStation(nearSt, false);
  document.getElementById('insp-name').textContent = survey.site_name;
  document.getElementById('insp-basin').textContent = `CoralWatch Diver Survey · ${survey.date}`;
  populateGovAndCoralWatch(survey.lat, survey.lon, countryObj);
  setBeacon(survey.lat, survey.lon);
  flyToLatLon(survey.lat, survey.lon, Math.max(map.getZoom(), 10.2));
}

function selectCountry(country) {
  const lat = country.reef_lat ?? country.lat;
  const lon = country.reef_lon ?? country.lon;
  const nearSt = findNearestStation(lat, lon);
  if (nearSt) selectStation(nearSt, false);
  document.getElementById('insp-basin').textContent = `Coral Reef Nation · ${country.reef_sites.toLocaleString()} mapped sites`;
  document.getElementById('insp-name').textContent = country.name;
  document.getElementById('insp-area').textContent = `${country.reef_area_km2.toLocaleString()} km² national coral reef area · Avg Risk ${country.mean_risk}/100`;
  populateGovAndCoralWatch(lat, lon, country);
  setBeacon(lat, lon);
  flyToLatLon(lat, lon, 5.2);
}

function closeInspector() {
  state.selectedStation = null;
  document.body.classList.remove('inspector-open');
  document.getElementById('inspector-panel').classList.add('hidden');
  setBeacon(null, null);
  document.querySelectorAll('.station-row.selected').forEach((r) => r.classList.remove('selected'));
}

// ============================================================================
// Charts (Chart.js, 100% Arial)
// ============================================================================
function initCharts() {
  Chart.defaults.color = '#4b6480';
  Chart.defaults.font.family = 'Arial, "Helvetica Neue", Helvetica, sans-serif';
  Chart.defaults.font.size = 10;

  const years = state.meta.years;
  const ts = state.globalTs;
  const handleChartClick = (evt, _els, chart) => {
    const xVal = chart.scales.x.getValueForPixel(evt.x);
    if (Number.isFinite(xVal)) {
      updateYear(Math.max(0, Math.min(years.length - 1, Math.round(xVal))));
    }
  };

  renderClimatePulseChart();

  chartGlobalTemp = new Chart(document.getElementById('chart-global-temp'), {
    type: 'line',
    plugins: [yearCursorPlugin],
    data: {
      labels: years,
      datasets: [
        {
          label: 'Coral Reef Avg ΔT',
          data: ts.reef_mean_anom,
          borderColor: '#e05a2b',
          backgroundColor: 'rgba(224, 90, 43, 0.12)',
          borderWidth: 1.8,
          pointRadius: 0,
          tension: 0.25,
          fill: true,
        },
        {
          label: 'Global Ocean ΔT',
          data: ts.global_ocean_anom,
          borderColor: '#0074b2',
          borderWidth: 1.5,
          pointRadius: 0,
          tension: 0.25,
        },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      onClick: handleChartClick,
      interaction: { mode: 'index', intersect: false },
      plugins: {
        legend: { labels: { boxWidth: 10, padding: 8, color: '#011b37' } },
        tooltip: {
          backgroundColor: 'rgba(1, 27, 55, 0.92)',
          titleColor: '#ffffff',
          bodyColor: '#e6eff8',
          callbacks: { label: (c) => `${c.dataset.label}: ${c.parsed.y >= 0 ? '+' : ''}${c.parsed.y.toFixed(2)}°C` },
        },
      },
      scales: {
        x: { grid: { color: 'rgba(0, 56, 130, 0.06)' }, ticks: { maxTicksLimit: 7 } },
        y: { grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => `${v >= 0 ? '+' : ''}${v.toFixed(1)}°` } },
      },
    },
  });

  chartGlobalBleach = new Chart(document.getElementById('chart-global-bleach'), {
    type: 'bar',
    plugins: [yearCursorPlugin],
    data: {
      labels: years,
      datasets: [
        { label: 'Alert 2+ (Severe)', data: ts.pct_alert2, backgroundColor: '#be123c', barPercentage: 1.0, categoryPercentage: 1.0 },
        { label: 'Alert 1 (Bleaching)', data: ts.pct_alert1, backgroundColor: '#e05a2b', barPercentage: 1.0, categoryPercentage: 1.0 },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      onClick: handleChartClick,
      interaction: { mode: 'index', intersect: false },
      plugins: {
        legend: { labels: { boxWidth: 10, padding: 8, color: '#011b37' } },
        tooltip: {
          backgroundColor: 'rgba(1, 27, 55, 0.92)',
          titleColor: '#ffffff',
          bodyColor: '#e6eff8',
          callbacks: { label: (c) => `${c.dataset.label}: ${c.parsed.y.toFixed(1)}% of global reef area` },
        },
      },
      scales: {
        x: { stacked: true, grid: { display: false }, ticks: { maxTicksLimit: 7 } },
        y: { stacked: true, min: 0, max: 100, grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => `${v}%` } },
      },
    },
  });
}

function renderClimatePulseChart() {
  const cp = state.climatePulse;
  const noteEl = document.getElementById('cp-latest-note');
  if (!cp) {
    if (noteEl) noteEl.textContent = 'Climate Pulse ERA5 daily series unavailable';
    return;
  }
  const isAno = state.cpMode === 'ano';
  if (noteEl) {
    noteEl.textContent = `ERA5 60°S–60°N · Latest ${cp.latest_date}: ${cp.latest_sst.toFixed(2)}°C (${cp.latest_ano >= 0 ? '+' : ''}${cp.latest_ano.toFixed(2)}°C vs 1991–2020)`;
  }
  if (chartClimatePulse) chartClimatePulse.destroy();

  const src = isAno ? cp.years_ano : cp.years_sst;
  const envMin = isAno ? cp.hist_ano_min : cp.hist_sst_min;
  const envMax = isAno ? cp.hist_ano_max : cp.hist_sst_max;
  const baseline = isAno ? cp.labels.map(() => 0) : cp.clim_91_20;

  chartClimatePulse = new Chart(document.getElementById('chart-climate-pulse'), {
    type: 'line',
    data: {
      labels: cp.labels,
      datasets: [
        { label: '1979–2022 max', data: envMax, borderColor: 'transparent', backgroundColor: 'rgba(161, 182, 209, 0.28)', pointRadius: 0, fill: '+1' },
        { label: '1979–2022 range', data: envMin, borderColor: 'transparent', pointRadius: 0, fill: false },
        { label: '1991–2020 mean', data: baseline, borderColor: '#556f8c', borderWidth: 1.2, borderDash: [4, 3], pointRadius: 0 },
        { label: '2023', data: src['2023'], borderColor: '#f59e0b', borderWidth: 1.35, pointRadius: 0 },
        { label: '2024', data: src['2024'], borderColor: '#be123c', borderWidth: 1.65, pointRadius: 0 },
        { label: '2025', data: src['2025'], borderColor: '#0d9488', borderWidth: 1.5, pointRadius: 0 },
        { label: '2026', data: src['2026'], borderColor: '#003882', borderWidth: 2.2, pointRadius: 0 },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      interaction: { mode: 'index', intersect: false },
      plugins: {
        legend: { labels: { boxWidth: 9, padding: 6, color: '#011b37', filter: (item) => !item.text.includes('max') } },
        tooltip: {
          backgroundColor: 'rgba(1, 27, 55, 0.92)',
          titleColor: '#ffffff',
          bodyColor: '#e6eff8',
          filter: (item) => !item.dataset.label.includes('1979–2022'),
          callbacks: {
            label: (c) => {
              const v = c.parsed.y;
              if (v == null) return '';
              return isAno ? `${c.dataset.label}: ${v >= 0 ? '+' : ''}${v.toFixed(2)}°C` : `${c.dataset.label}: ${v.toFixed(2)}°C`;
            },
          },
        },
      },
      scales: {
        x: { grid: { color: 'rgba(0, 56, 130, 0.05)' }, ticks: { maxTicksLimit: 6 } },
        y: { grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => (isAno ? `${v >= 0 ? '+' : ''}${v.toFixed(1)}°` : `${v.toFixed(1)}°`) } },
      },
    },
  });
}

function renderStationChart(station) {
  const years = state.meta.years;
  if (chartStationHistory) chartStationHistory.destroy();
  chartStationHistory = new Chart(document.getElementById('chart-station-history'), {
    type: 'bar',
    plugins: [yearCursorPlugin],
    data: {
      labels: years,
      datasets: [
        { type: 'line', label: 'SST Anomaly (°C)', data: station.ann_anom, yAxisID: 'yTemp', borderColor: '#0074b2', borderWidth: 1.7, pointRadius: 0, tension: 0.2, order: 1 },
        {
          type: 'bar',
          label: 'Peak DHW (°C-wks)',
          data: station.peak_dhw,
          yAxisID: 'yDhw',
          backgroundColor: station.peak_dhw.map((v) =>
            v >= 8 ? 'rgba(190, 18, 60, 0.85)' : v >= 4 ? 'rgba(224, 90, 43, 0.82)' : 'rgba(217, 155, 6, 0.45)'
          ),
          barPercentage: 1.0,
          categoryPercentage: 1.0,
          order: 2,
        },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      onClick: (evt, _els, chart) => {
        const xVal = chart.scales.x.getValueForPixel(evt.x);
        if (Number.isFinite(xVal)) updateYear(Math.max(0, Math.min(years.length - 1, Math.round(xVal))));
      },
      interaction: { mode: 'index', intersect: false },
      plugins: {
        legend: { labels: { boxWidth: 10, padding: 8, color: '#011b37' } },
        tooltip: { backgroundColor: 'rgba(1, 27, 55, 0.92)', titleColor: '#ffffff', bodyColor: '#e6eff8' },
      },
      scales: {
        x: { grid: { display: false }, ticks: { maxTicksLimit: 6 } },
        yTemp: { position: 'left', grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => `${v >= 0 ? '+' : ''}${v.toFixed(1)}°` } },
        yDhw: { position: 'right', min: 0, grid: { drawOnChartArea: false }, ticks: { callback: (v) => `${v}w` } },
      },
    },
  });
}

// ============================================================================
// UI Initialization & Event Handlers
// ============================================================================
function initUI() {
  const { meta } = state;

  document.getElementById('total-reef-area-label').textContent =
    `${Math.round(meta.total_reef_area_km2).toLocaleString()} km²`;
  document.getElementById('tier-bar').innerHTML = meta.tier_breakdown
    .map((t) => `<div class="tier-seg" style="width:${t.area_pct}%; background:${TIER_COLORS[t.tier]}" title="${t.tier}: ${t.area_pct}%"></div>`)
    .join('');
  document.getElementById('tier-legend').innerHTML = meta.tier_breakdown
    .map((t) => `<div class="tier-leg-item"><span class="tier-leg-left"><span class="swatch" style="background:${TIER_COLORS[t.tier]}"></span>${t.tier}</span><strong>${t.area_pct.toFixed(1)}%</strong></div>`)
    .join('');

  const basinSel = document.getElementById('filter-basin');
  meta.basins.forEach((b) => {
    const opt = document.createElement('option');
    opt.value = b; opt.textContent = b;
    basinSel.appendChild(opt);
  });

  renderBasinCards();
  renderNationList();
  renderStationList();
  updateLegends();

  document.getElementById('nation-search').addEventListener('input', renderNationList);

  document.querySelectorAll('#cp-mode-seg button').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#cp-mode-seg button').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.cpMode = btn.dataset.mode;
      renderClimatePulseChart();
    });
  });

  document.querySelectorAll('.tab-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.tab-btn').forEach((b) => b.classList.remove('active'));
      document.querySelectorAll('.tab-pane').forEach((p) => p.classList.remove('active'));
      btn.classList.add('active');
      document.getElementById(`tab-${btn.dataset.tab}`).classList.add('active');
    });
  });

  const syncFeedAndClockUI = () => {
    const isRt = state.feedMode === 'realtime';
    document.getElementById('btn-live-mode').classList.toggle('active', isRt);
    document.querySelectorAll('#feed-mode-seg button').forEach((b) => b.classList.toggle('active', b.dataset.feed === state.feedMode));
    const btnRefresh = document.getElementById('btn-refresh-live');
    const liveNote = document.getElementById('live-badge-info');
    if (isRt && state.rtMeta) {
      btnRefresh.classList.remove('hidden');
      liveNote.classList.remove('hidden');
      liveNote.textContent = `NOAA 5km Sat: ${state.rtMeta.satellite_date} · Live Weather: ${state.rtMeta.open_meteo_time_utc.replace('T', ' ')} UTC`;
    } else {
      btnRefresh.classList.add('hidden');
      liveNote.classList.add('hidden');
    }
    const needSolarClock = state.showDayNight || (isRt && (state.oceanMode === 'solar' || state.oceanMode === 'uv'));
    document.getElementById('solar-clock-box').classList.toggle('hidden', !needSolarClock);
    const tlPlayer = document.querySelector('.player-row');
    if (tlPlayer) tlPlayer.style.opacity = isRt ? '0.6' : '1';
  };

  const setFeedMode = (mode) => {
    if (mode === 'realtime' && !state.rtMeta) return;
    state.feedMode = mode;
    if (mode === 'realtime' && state.playing) {
      state.playing = false;
      document.getElementById('btn-play').textContent = '▶ Play';
    }
    syncFeedAndClockUI();
    updateSunPosition();
    updateYear(state.yearIdx);
    updateLegends();
  };

  document.getElementById('btn-live-mode').addEventListener('click', () => {
    setFeedMode(state.feedMode === 'realtime' ? 'historical' : 'realtime');
  });
  document.querySelectorAll('#feed-mode-seg button').forEach((btn) => {
    btn.addEventListener('click', () => setFeedMode(btn.dataset.feed));
  });

  document.getElementById('btn-refresh-live').addEventListener('click', async () => {
    const btn = document.getElementById('btn-refresh-live');
    const orig = btn.textContent;
    btn.disabled = true; btn.textContent = '↻ Updating…';
    try {
      const isLocal = ['127.0.0.1', 'localhost'].includes(window.location.hostname);
      if (isLocal) {
        const resp = await fetch('./api/refresh-realtime', { method: 'POST' });
        const res = await resp.json();
        if (!resp.ok || !res.ok) throw new Error(res.error || 'Refresh failed');
      }
      const q = `?t=${Date.now()}`;
      const [rtMeta, rtStations, climatePulse, rtSstBuf, rtSstaBuf, rtDhwBuf, rtReefDhwBuf, rtCloudBuf] = await Promise.all([
        fetch(`./data/realtime_meta.json${q}`).then((r) => r.json()),
        fetch(`./data/rt_stations.json${q}`).then((r) => r.json()),
        fetch(`./data/climate_pulse_daily.json${q}`).then((r) => r.json()).catch(() => state.climatePulse),
        fetch(`./data/rt_sst_grid.bin${q}`).then((r) => r.arrayBuffer()),
        fetch(`./data/rt_ssta_grid.bin${q}`).then((r) => r.arrayBuffer()),
        fetch(`./data/rt_dhw_grid.bin${q}`).then((r) => r.arrayBuffer()),
        fetch(`./data/rt_reef_dhw.bin${q}`).then((r) => r.arrayBuffer()),
        fetch(`./data/rt_cloud_grid.bin${q}`).then((r) => r.arrayBuffer()),
      ]);
      state.rtMeta = rtMeta; state.rtStations = rtStations; state.climatePulse = climatePulse;
      state.rtSstGrid = new Int8Array(rtSstBuf); state.rtSstaGrid = new Int8Array(rtSstaBuf);
      state.rtDhwGrid = new Uint8Array(rtDhwBuf); state.rtReefDhw = new Uint8Array(rtReefDhwBuf);
      state.rtCloudGrid = new Uint8Array(rtCloudBuf);
      state.rtCloudSmooth = buildSmoothedCloudField(state.rtCloudGrid);
      updateSunPosition();
      renderClimatePulseChart(); syncFeedAndClockUI(); updateYear(state.yearIdx);
      if (state.selectedStation) selectStation(state.selectedStation, false);
    } catch (err) {
      alert(`Live refresh failed: ${err.message}`);
    } finally {
      btn.disabled = false; btn.textContent = orig;
    }
  });

  // Base Map (Environmental Atlas vs Full-Earth Satellite) & Ocean Opacity Slider
  const opSlider = document.getElementById('ocean-opacity-slider');
  const opVal = document.getElementById('ocean-opacity-val');
  const setOceanOpacity = (pct) => {
    state.oceanOpacity = pct / 100;
    opSlider.value = String(pct);
    opVal.textContent = `${pct}%`;
    syncLandFillVisibility();
  };
  opSlider.addEventListener('input', () => setOceanOpacity(Number(opSlider.value)));

  document.querySelectorAll('#basemap-mode-seg button').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#basemap-mode-seg button').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.baseMap = btn.dataset.base;
      // Gently default to translucent ocean overlay in Satellite Earth so underwater reefs shine right through!
      setOceanOpacity(state.baseMap === 'satellite' ? 58 : 88);
    });
  });

  // Day / Night Terminator
  const setDayNight = (enabled) => {
    state.showDayNight = enabled;
    const vis = enabled ? 'visible' : 'none';
    if (map) {
      map.setLayoutProperty('daynight-twilight', 'visibility', vis);
      map.setLayoutProperty('daynight-night', 'visibility', vis);
    }
    document.getElementById('btn-daynight').classList.toggle('active', enabled);
    document.getElementById('chk-daynight').checked = enabled;
    syncFeedAndClockUI();
    updateSunPosition();
  };
  document.getElementById('btn-daynight').addEventListener('click', () => setDayNight(!state.showDayNight));
  document.getElementById('chk-daynight').addEventListener('change', (e) => setDayNight(e.target.checked));

  // UTC Solar Clock Scrubber
  const utcSlider = document.getElementById('utc-slider');
  const nowInit = new Date();
  utcSlider.value = String(nowInit.getUTCHours() * 60 + nowInit.getUTCMinutes());
  utcSlider.addEventListener('input', () => {
    state.utcCustomMinutes = Number(utcSlider.value);
    updateSunPosition();
    if (state.feedMode === 'realtime' && (state.oceanMode === 'solar' || state.oceanMode === 'uv')) {
      renderOceanCanvas(state.yearIdx, true);
    }
  });
  document.getElementById('btn-utc-now').addEventListener('click', () => {
    state.utcCustomMinutes = null;
    const n = new Date();
    utcSlider.value = String(n.getUTCHours() * 60 + n.getUTCMinutes());
    updateSunPosition();
    if (state.feedMode === 'realtime' && (state.oceanMode === 'solar' || state.oceanMode === 'uv')) {
      renderOceanCanvas(state.yearIdx, true);
    }
  });

  // Ocean & Solar Layer Switcher
  document.querySelectorAll('#ocean-mode-seg button').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#ocean-mode-seg button').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.oceanMode = btn.dataset.mode;
      syncFeedAndClockUI();
      renderOceanCanvas(state.yearIdx, true);
      updateLegends();
    });
  });

  // Coral Reefs Mode Switcher
  document.querySelectorAll('#reef-mode-seg button').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#reef-mode-seg button').forEach((b) => b.classList.remove('active'));
      btn.classList.add('active');
      state.reefMode = btn.dataset.mode;
      updateReefColors(state.yearIdx);
      updateLegends();
    });
  });

  // Layer Visibility Checkboxes
  document.getElementById('chk-countries').addEventListener('change', (e) => {
    state.showCountries = e.target.checked;
    document.getElementById('country-labels-layer').style.display = state.showCountries ? '' : 'none';
    if (state.showCountries) updateCountryLabels();
  });
  document.getElementById('chk-stations').addEventListener('change', (e) => {
    state.showStations = e.target.checked;
    if (map) map.setLayoutProperty('stations-layer', 'visibility', state.showStations ? 'visible' : 'none');
  });
  document.getElementById('chk-coastlines').addEventListener('change', (e) => {
    state.showCoastlines = e.target.checked;
    const vis = state.showCoastlines ? 'visible' : 'none';
    if (map) {
      map.setLayoutProperty('coastlines-line', 'visibility', vis);
      map.setLayoutProperty('country-borders', 'visibility', vis);
    }
  });
  document.getElementById('chk-coralwatch').addEventListener('change', (e) => {
    state.showCoralWatch = e.target.checked;
    if (map) map.setLayoutProperty('coralwatch-layer', 'visibility', state.showCoralWatch ? 'visible' : 'none');
    updateLegends();
  });

  // Top Header Buttons
  const btnSidebar = document.getElementById('btn-toggle-sidebar');
  btnSidebar.addEventListener('click', () => {
    const lp = document.getElementById('left-panel');
    lp.classList.toggle('collapsed');
    const isCollapsed = lp.classList.contains('collapsed');
    document.body.classList.toggle('sidebar-collapsed', isCollapsed);
    btnSidebar.classList.toggle('active', !isCollapsed);
  });

  const btnSpin = document.getElementById('btn-autorotate');
  btnSpin.addEventListener('click', () => {
    state.autoRotate = !state.autoRotate;
    btnSpin.classList.toggle('active', state.autoRotate);
  });

  document.getElementById('btn-reset-view').addEventListener('click', () => {
    state.activeBasin = 'ALL';
    document.getElementById('filter-basin').value = 'ALL';
    updateReefColors(state.yearIdx);
    renderBasinCards();
    flyToLatLon(3, 128, 2.05);
  });

  const modal = document.getElementById('method-modal');
  // Open full standalone Model Documentation & Plain-English Guide in a new window/tab
  document.getElementById('btn-methodology').addEventListener('click', () => {
    window.open('./model-info.html', 'reef-model-docs', 'width=1020,height=860,noopener');
  });
  document.getElementById('btn-close-modal').addEventListener('click', () => modal.classList.add('hidden'));
  modal.addEventListener('click', (e) => { if (e.target === modal) modal.classList.add('hidden'); });
  document.getElementById('btn-close-inspector').addEventListener('click', closeInspector);

  ['reef-search', 'filter-basin', 'filter-tier', 'sort-reefs'].forEach((id) => {
    document.getElementById(id).addEventListener('input', () => {
      if (id === 'filter-basin') {
        state.activeBasin = document.getElementById('filter-basin').value;
        updateReefColors(state.yearIdx);
        renderBasinCards();
      }
      renderStationList();
    });
  });

  const slider = document.getElementById('year-slider');
  slider.min = String(meta.start_year);
  slider.max = String(meta.end_year);
  slider.addEventListener('input', () => {
    if (state.feedMode === 'realtime') setFeedMode('historical');
    updateYear(Number(slider.value) - meta.start_year);
  });

  const btnPlay = document.getElementById('btn-play');
  const togglePlay = () => {
    if (state.feedMode === 'realtime') setFeedMode('historical');
    state.playing = !state.playing;
    if (state.playing && state.yearIdx >= meta.years.length - 1) updateYear(0);
    state.lastPlayTime = performance.now();
    btnPlay.textContent = state.playing ? '❚❚ Pause' : '▶ Play';
  };
  btnPlay.addEventListener('click', togglePlay);

  const btnSpeed = document.getElementById('btn-speed');
  btnSpeed.addEventListener('click', () => {
    state.speedIdx = (state.speedIdx + 1) % state.speeds.length;
    btnSpeed.textContent = `${state.speeds[state.speedIdx]}× yr/s`;
  });

  document.querySelectorAll('.era-chips button').forEach((btn) => {
    btn.addEventListener('click', () => {
      if (state.feedMode === 'realtime') setFeedMode('historical');
      const idx = meta.years.indexOf(Number(btn.dataset.year));
      if (idx >= 0) updateYear(idx);
    });
  });

  window.addEventListener('keydown', (e) => {
    if (document.activeElement && ['INPUT', 'SELECT', 'TEXTAREA'].includes(document.activeElement.tagName)) return;
    if (e.code === 'Space') { e.preventDefault(); togglePlay(); }
    else if (e.code === 'ArrowRight') updateYear(state.yearIdx + 1);
    else if (e.code === 'ArrowLeft') updateYear(state.yearIdx - 1);
    else if (e.code === 'Escape') { closeInspector(); modal.classList.add('hidden'); }
  });

  syncFeedAndClockUI();
}

function renderStationList() {
  const query = document.getElementById('reef-search').value.trim().toLowerCase();
  const basin = document.getElementById('filter-basin').value;
  const tier = document.getElementById('filter-tier').value;
  const sortKey = document.getElementById('sort-reefs').value;

  const filtered = state.stations
    .filter((s) => {
      if (basin !== 'ALL' && s.basin !== basin) return false;
      if (tier !== 'ALL' && s.risk_tier !== tier) return false;
      if (query && !s.name.toLowerCase().includes(query) && !s.basin.toLowerCase().includes(query)) return false;
      return true;
    })
    .sort((a, b) => b[sortKey] - a[sortKey]);

  document.getElementById('station-count-note').textContent =
    `Showing ${filtered.length} of ${state.stations.length} coral reef regions`;

  const listEl = document.getElementById('station-list');
  listEl.innerHTML = filtered
    .map((s) => {
      const sel = state.selectedStation && state.selectedStation.id === s.id ? 'selected' : '';
      return `
        <div class="station-row ${sel}" data-id="${s.id}">
          <div class="st-main">
            <div class="st-name">#${s.risk_rank} ${s.name}</div>
            <div class="st-sub">${s.basin} · ΔT +${s.delta_t_recent.toFixed(2)}°C · MaxDHW ${s.max_dhw_recent.toFixed(1)}</div>
          </div>
          <div class="st-score-box">
            <span class="st-score" style="color:${TIER_COLORS[s.risk_tier]}">${s.risk_score.toFixed(1)}</span>
            <span class="tier-badge tier-${s.risk_tier}">${s.risk_tier}</span>
          </div>
        </div>`;
    })
    .join('');

  listEl.querySelectorAll('.station-row').forEach((row) => {
    row.addEventListener('click', () => {
      const st = state.stations.find((s) => s.id === Number(row.dataset.id));
      if (st) selectStation(st, true);
    });
  });
}

function renderNationList() {
  const listEl = document.getElementById('nation-list');
  const noteEl = document.getElementById('nation-count-note');
  if (!listEl || !state.countriesData) return;
  const q = (document.getElementById('nation-search')?.value || '').trim().toLowerCase();
  const nations = state.countriesData.countries
    .filter((c) => c.reef_sites > 0)
    .filter((c) => !q || c.name.toLowerCase().includes(q) || (c.gov?.agency || '').toLowerCase().includes(q))
    .sort((a, b) => b.reef_area_km2 - a.reef_area_km2);

  if (noteEl) noteEl.textContent = `Showing ${nations.length} coral-reef nations · Click to fly & open official government protection`;

  listEl.innerHTML = nations
    .map((c) => {
      const rk = c.mean_risk;
      const tier = rk >= 80 ? 'Critical' : rk >= 65 ? 'Severe' : rk >= 45 ? 'High' : rk >= 25 ? 'Moderate' : 'Low';
      const gov = c.gov || {};
      return `
        <div class="nation-card" data-cid="${c.id}">
          <div class="nation-top">
            <span class="nation-name">${c.name}</span>
            <span class="tier-badge tier-${tier}">Risk ${rk.toFixed(1)}</span>
          </div>
          <div class="nation-stats">${Math.round(c.reef_area_km2).toLocaleString()} km² · ${c.reef_sites.toLocaleString()} reef sites · ΔT +${c.delta_t_recent.toFixed(2)}°C</div>
          <div class="nation-gov-line">${gov.agency || 'National Marine Authority'}</div>
          <div class="gov-links">
            ${gov.url ? `<a class="gov-link-btn" href="${gov.url}" target="_blank" rel="noopener" onclick="event.stopPropagation()">Gov Agency ↗</a>` : ''}
            ${gov.policy_url && gov.policy_url !== gov.url ? `<a class="gov-link-btn" href="${gov.policy_url}" target="_blank" rel="noopener" onclick="event.stopPropagation()">Coral Plan ↗</a>` : ''}
          </div>
        </div>`;
    })
    .join('');

  listEl.querySelectorAll('.nation-card').forEach((card) => {
    card.addEventListener('click', () => {
      const c = state.countriesData.countries[Number(card.dataset.cid)];
      if (c) selectCountry(c);
    });
  });
}

function renderBasinCards() {
  const container = document.getElementById('basin-cards');
  const sorted = [...state.meta.basin_summary].sort((a, b) => b.mean_risk_score - a.mean_risk_score);
  container.innerHTML = sorted
    .map((b) => {
      const isActive = state.activeBasin === b.basin;
      const tier = b.mean_risk_score >= 80 ? 'Critical' : b.mean_risk_score >= 65 ? 'Severe' : b.mean_risk_score >= 45 ? 'High' : b.mean_risk_score >= 25 ? 'Moderate' : 'Low';
      return `
        <div class="basin-card ${isActive ? 'active' : ''}" data-basin="${b.basin}">
          <div class="basin-top">
            <span class="basin-name">${b.basin}</span>
            <span class="tier-badge tier-${tier}">Risk ${b.mean_risk_score.toFixed(1)}</span>
          </div>
          <div class="basin-stats">
            <div class="basin-stat"><span>Reef Area</span><strong>${Math.round(b.reef_area_km2).toLocaleString()} km²</strong></div>
            <div class="basin-stat"><span>10y Warming</span><strong>+${b.delta_t_recent.toFixed(2)}°C</strong></div>
            <div class="basin-stat"><span>Severe/Crit</span><strong>${b.severe_or_critical_pct.toFixed(0)}%</strong></div>
          </div>
        </div>`;
    })
    .join('');

  container.querySelectorAll('.basin-card').forEach((card) => {
    card.addEventListener('click', () => {
      const bName = card.dataset.basin;
      state.activeBasin = state.activeBasin === bName ? 'ALL' : bName;
      document.getElementById('filter-basin').value = state.activeBasin;
      updateReefColors(state.yearIdx);
      renderBasinCards();
      renderStationList();
      if (state.activeBasin !== 'ALL' && BASIN_VIEWS[bName]) {
        const v = BASIN_VIEWS[bName];
        flyToLatLon(v.lat, v.lon, v.zoom);
      }
    });
  });
}

function updateLegends() {
  const cb = document.getElementById('ocean-colorbar');
  const title = document.getElementById('ocean-legend-title');
  const cbMin = document.getElementById('cb-min');
  const cbMid = document.getElementById('cb-mid');
  const cbMax = document.getElementById('cb-max');

  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  const satTag = state.rtMeta ? ` (${state.rtMeta.satellite_date})` : '';
  const yr = state.meta.years[state.yearIdx];
  const eraKey = state.oceanMode === 'uv' ? 'solar' : state.oceanMode;
  const usingEra5 = !isRt && !!state.era5Meta && !!state.era5Grids[eraKey] &&
    (state.oceanMode === 'solar_cumul' || (yr >= state.era5Meta.start_year && yr <= state.era5Meta.end_year));
  const srcTag = usingEra5 ? ' · ERA5 0.5°' : '';

  if (state.oceanMode === 'anom') {
    title.textContent = isRt ? `Live 0.25° Satellite SST Anomaly (°C vs 1985–93)${satTag}` : `Ocean SST Anomaly (°C vs 1854–1900)${srcTag}`;
    cbMin.textContent = '-2.5°'; cbMid.textContent = '0°'; cbMax.textContent = '+2.5°';
    cb.style.background = 'linear-gradient(90deg, #003882 0%, #0074b2 20%, #5cb4da 36%, #deedf6 50%, #f2ae66 68%, #e66c44 82%, #c62e48 92%, #8e163a 100%)';
  } else if (state.oceanMode === 'dhw') {
    title.textContent = isRt ? `Live NOAA 5km Degree Heating Weeks (°C-weeks)${satTag}` : `Annual Peak Degree Heating Weeks (DHW · °C-weeks)${srcTag}`;
    cbMin.textContent = '0'; cbMid.textContent = '4 (A1) · 8 (A2)'; cbMax.textContent = '16+ DHW';
    cb.style.background = 'linear-gradient(90deg, #daebf5 0%, #348abc 12%, #22a89a 20%, #f6d640 25%, #f59426 38%, #e84226 50%, #b81234 72%, #801056 88%, #4e0e6c 100%)';
  } else if (state.oceanMode === 'abs') {
    title.textContent = isRt ? `Live 0.25° Satellite Sea Surface Temperature (°C)${satTag}` : `Annual Mean Sea Surface Temperature (°C)${srcTag}`;
    cbMin.textContent = '-2°C'; cbMid.textContent = '15°C'; cbMax.textContent = '31.5°C';
    cb.style.background = 'linear-gradient(90deg, #003882 0%, #0074b2 20%, #36a8c2 40%, #7accb6 58%, #f2c65e 74%, #e66a3e 88%, #ba2240 100%)';
  } else if (state.oceanMode === 'solar') {
    title.textContent = isRt ? 'Real-Time Surface Solar Irradiance (W/m² · Live Clouds)' : `Annual Mean Surface Solar Irradiance (W/m²)${usingEra5 ? ' · ERA5 0.5°' : ' · 1948–2026'}`;
    cbMin.textContent = isRt ? '0 W/m²' : '50 W/m²'; cbMid.textContent = isRt ? '525 W/m²' : '175 W/m²'; cbMax.textContent = isRt ? '1050 W/m²' : '300 W/m²';
    cb.style.background = 'linear-gradient(90deg, #102648 0%, #24568a 14%, #80b8d6 30%, #f6e8a2 48%, #fac24a 68%, #ee7c2c 85%, #c43042 100%)';
  } else if (state.oceanMode === 'solar_cumul') {
    title.textContent = usingEra5 ? 'Accumulated Solar Irradiance (1940–2026 · MWh/m² · ERA5 0.25°)' : 'Accumulated Solar Irradiance (1948–2026 · MWh/m²)';
    cbMin.textContent = usingEra5 ? '60 MWh/m²' : '55 MWh/m²'; cbMid.textContent = usingEra5 ? '142' : '130'; cbMax.textContent = usingEra5 ? '225 MWh/m²' : '205 MWh/m²';
    cb.style.background = 'linear-gradient(90deg, #102648 0%, #24568a 14%, #80b8d6 30%, #f6e8a2 48%, #fac24a 68%, #ee7c2c 85%, #c43042 100%)';
  } else {
    title.textContent = isRt ? 'Real-Time Solar UV Index (Astronomical × Live Clouds)' : `Estimated Peak Solar UV Index${usingEra5 ? ' · ERA5 0.5°' : ' · 1948–2026'}`;
    cbMin.textContent = '0 (Night)'; cbMid.textContent = '6 (High)'; cbMax.textContent = '13+ (Ext.)';
    cb.style.background = 'linear-gradient(90deg, #162c4e 0%, #c2e0f0 10%, #38b286 25%, #f6d64a 45%, #f2862c 64%, #d62c4a 82%, #842ea8 100%)';
  }

  const reefBlock = document.getElementById('reef-legend-block');
  const reefTitle = document.getElementById('reef-legend-title');
  const reefDots = document.getElementById('reef-dot-legend');
  reefBlock.style.opacity = state.reefMode === 'off' ? '0.35' : '1';

  const diverKey = state.showCoralWatch
    ? `<span class="dot-item"><span class="dot-swatch diver-ring" style="background:#d97706"></span>Diver Survey (1–6)</span>`
    : '';
  if (state.reefMode === 'live') {
    reefTitle.textContent = isRt ? `Reef Dots: Live 5km Bleaching${satTag}` : `Reef Dots: ${yr} Bleaching Stress`;
    reefDots.innerHTML = [
      ['#0d9488', 'No Stress'], ['#d99b06', 'Watch (1–4)'], ['#e05a2b', 'Alert 1 (4–8)'], ['#be123c', 'Alert 2+ (≥8)'],
    ].map(([c, lbl]) => `<span class="dot-item"><span class="dot-swatch" style="background:${c}"></span>${lbl}</span>`).join('') + diverKey;
  } else {
    reefTitle.textContent = 'Reef Dots: 10-Yr Composite Risk (0–100)';
    reefDots.innerHTML = [
      ['#0d9488', 'Low'], ['#0074b2', 'Moderate'], ['#d97706', 'High'], ['#e05a2b', 'Severe'], ['#be123c', 'Critical'],
    ].map(([c, lbl]) => `<span class="dot-item"><span class="dot-swatch" style="background:${c}"></span>${lbl}</span>`).join('') + diverKey;
  }
}

// ============================================================================
// Main Animation Loop (Timeline Playback + Gentle Globe Spin)
// ============================================================================
function animateLoop(now) {
  requestAnimationFrame(animateLoop);

  if (state.playing && state.meta) {
    const intervalMs = 1000 / state.speeds[state.speedIdx];
    if (now - state.lastPlayTime >= intervalMs) {
      state.lastPlayTime = now;
      if (state.yearIdx + 1 < state.meta.years.length) {
        updateYear(state.yearIdx + 1);
      } else {
        state.playing = false;
        document.getElementById('btn-play').textContent = '▶ Play';
      }
    }
  }

  if (state.autoRotate && map && !map.isMoving()) {
    const c = map.getCenter();
    map.jumpTo({ center: [c.lng + 0.14, c.lat] });
  }
}

// Launch!
loadAllData().catch((err) => {
  console.error(err);
  const el = document.getElementById('loading-status');
  if (el) el.textContent = `Error loading data: ${err.message}`;
});
