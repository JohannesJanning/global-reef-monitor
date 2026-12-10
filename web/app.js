/* ============================================================================
   Global Ocean Warming & Coral Reef Risk Monitor (1850–2026)
   Native 3D WebGL Globe powered by MapLibre GL JS v5 (projection: 'globe')
   ============================================================================ */

const TIER_COLORS = {
  Critical: '#be123c',
  Severe:   '#e05a2b',
  High:     '#d97706',
  Moderate: '#0074b2',
  Low:      '#0d9488',
  NoData:   '#94a3b8',
};

const VALID_TIERS = new Set(['Critical', 'Severe', 'High', 'Moderate', 'Low', 'NoData']);

const BASIN_VIEWS = {
  'Coral Triangle & SE Asia':  { lat: 2,   lon: 122, zoom: 3.6 },
  'Western & Central Pacific': { lat: -5,  lon: 170, zoom: 3.1 },
  'Australia & GBR':           { lat: -19, lon: 145, zoom: 4.1 },
  'Indian Ocean':              { lat: -6,  lon: 68,  zoom: 3.3 },
  'Atlantic & Caribbean':      { lat: 17,  lon: -72, zoom: 3.8 },
  'Red Sea & Middle East':     { lat: 22,  lon: 43,  zoom: 4.4 },
  'Eastern Pacific':           { lat: 4,   lon: -95, zoom: 3.6 },
};

// ============================================================================
// Security, Formatting & Geodesic Helpers
// ============================================================================
function escapeHtml(val) {
  return String(val ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

function safeHref(url) {
  if (typeof url !== 'string') return '';
  const trimmed = url.trim();
  if (!trimmed) return '';
  if (trimmed.startsWith('./') || trimmed.startsWith('../')) {
    return trimmed;
  }
  try {
    const parsed = new URL(trimmed, window.location.origin);
    if (parsed.protocol === 'https:' || parsed.protocol === 'http:') {
      return parsed.href;
    }
  } catch (_e) {
    return '';
  }
  return '';
}

function safeTierClass(tier) {
  return VALID_TIERS.has(tier) ? tier : 'NoData';
}

function fmtSigned(v, decimals = 2, suffix = '') {
  if (v == null || !Number.isFinite(Number(v))) return 'No Data';
  const num = Number(v);
  let fixed = num.toFixed(decimals);
  const rounded = Number(fixed);
  if (rounded === 0) fixed = (0).toFixed(decimals);
  const sign = rounded > 0 ? '+' : '';
  return `${sign}${fixed}${suffix}`;
}

function fmtNum(v, decimals = 1, suffix = '') {
  if (v == null || !Number.isFinite(Number(v))) return 'No Data';
  return `${Number(v).toFixed(decimals)}${suffix}`;
}

function degToRad(d) { return d * (Math.PI / 180); }
function radToDeg(r) { return r * (180 / Math.PI); }

function wrapLon(lon) {
  let x = lon;
  while (x > 180) x -= 360;
  while (x < -180) x += 360;
  return x;
}

function haversineKm(lat1, lon1, lat2, lon2) {
  const R = 6371.0;
  const dLat = degToRad(lat2 - lat1);
  const dLon = degToRad(wrapLon(lon2 - lon1));
  const a =
    Math.sin(dLat / 2) * Math.sin(dLat / 2) +
    Math.cos(degToRad(lat1)) * Math.cos(degToRad(lat2)) *
    Math.sin(dLon / 2) * Math.sin(dLon / 2);
  return 2 * R * Math.atan2(Math.sqrt(a), Math.sqrt(Math.max(0, 1 - a)));
}

function getRiskTier(rk) {
  if (rk == null || rk === 255 || !Number.isFinite(Number(rk))) return 'NoData';
  const v = Number(rk);
  return v >= 80 ? 'Critical' : v >= 65 ? 'Severe' : v >= 45 ? 'High' : v >= 25 ? 'Moderate' : 'Low';
}

function getTierDisplayLabel(tier) {
  return tier === 'NoData' ? 'No Data' : tier;
}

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
  reefCellStats: null,
  reefCrwDhw: null,
  reefCrwDhwYears: 24,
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
  rtReefSampling: null,
  rtHourlyWm2: null,
  rtHourlyUv: null,
  rtHourlyCloud: null,
  rtStations: {},
  climatePulse: null,
  cpMode: 'sst',

  countriesData: null,
  reefCountryIdx: null,
  bleachingSurveys: [],
  bleachingSurveysMeta: null,

  feedMode: 'historical', // 'historical' | 'realtime'
  baseMap: 'atlas',       // 'atlas' | 'satellite'
  oceanOpacity: 0.88,
  yearIdx: 0,
  oceanMode: 'anom',      // 'anom' | 'dhw' | 'abs' | 'solar' | 'solar_cumul' | 'uv'
  reefMode: 'risk',       // 'risk' | 'live' | 'off'
  showCountries: true,
  showStations: true,
  showCoastlines: true,
  showBleachingSurveys: true,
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
let mercRowLats = null; // Precomputed exact Web Mercator latitude per canvas row
let canvasFlushRaf = null;
let oceanRenderRaf = null;
let pendingOceanYearIdx = null;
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
// Solar Astronomy Helpers & Exact Spherical Small-Circle Terminator
// ============================================================================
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
  const subLon = wrapLon(180.0 - (utcHours * 15.0 + eqTimeMin * 0.25));
  return { lat: subLat, lon: subLon };
}

// Exact spherical small-circle boundary around antisolar point (-sLat, sLon + 180°).
// Handles equinoxes, solstices, high latitudes, and antimeridian splits cleanly in GeoJSON.
function buildSphericalCapFeature(centerLatDeg, centerLonDeg, radiusDeg, bandProp) {
  const aLat = degToRad(centerLatDeg);
  const aLon = degToRad(centerLonDeg);
  const rho = degToRad(radiusDeg);
  const sinA = Math.sin(aLat);
  const cosA = Math.cos(aLat);
  const sinR = Math.sin(rho);
  const cosR = Math.cos(rho);

  // Sample exact small circle on unit sphere
  const steps = 360;
  const pts = [];
  for (let i = 0; i < steps; i++) {
    const theta = (i / steps) * 2 * Math.PI;
    const sinLat = Math.max(-1, Math.min(1, sinA * cosR + cosA * sinR * Math.cos(theta)));
    const lat = radToDeg(Math.asin(sinLat));
    const lon = wrapLon(radToDeg(aLon + Math.atan2(Math.sin(theta) * sinR * cosA, cosR - sinA * sinLat)));
    pts.push([lon, Math.max(-89.95, Math.min(89.95, lat))]);
  }

  const enclosesNorth = centerLatDeg + radiusDeg >= 90.0 - 1e-4;
  const enclosesSouth = centerLatDeg - radiusDeg <= -90.0 + 1e-4;

  // Case 1: Cap encloses exactly one pole (winds monotonically across -180..+180)
  if (enclosesNorth !== enclosesSouth) {
    const poleLat = enclosesNorth ? 89.95 : -89.95;
    const sorted = pts.slice().sort((p, q) => p[0] - q[0]);
    // Interpolate exact boundary latitude at ±180° from the wrapped pair (last -> first)
    const first = sorted[0];
    const last = sorted[sorted.length - 1];
    const span = (first[0] + 360) - last[0];
    const t = span > 1e-6 ? (180 - last[0]) / span : 0.5;
    const edgeLat = last[1] + (first[1] - last[1]) * t;

    const ring = [[-180, edgeLat], ...sorted, [180, edgeLat], [180, poleLat], [-180, poleLat], [-180, edgeLat]];
    return {
      type: 'Feature',
      properties: { band: bandProp },
      geometry: { type: 'Polygon', coordinates: [ring] },
    };
  }

  // Case 2: Exact equinox (encloses both poles, radiusDeg === 90, centerLatDeg ~ 0)
  if (enclosesNorth && enclosesSouth) {
    const lonW = wrapLon(centerLonDeg - 90);
    const lonE = wrapLon(centerLonDeg + 90);
    const makeRect = (w, e) => [
      [w, -89.95], [e, -89.95], [e, 89.95], [w, 89.95], [w, -89.95],
    ];
    if (lonW < lonE) {
      return {
        type: 'Feature',
        properties: { band: bandProp },
        geometry: { type: 'Polygon', coordinates: [makeRect(lonW, lonE)] },
      };
    }
    return {
      type: 'Feature',
      properties: { band: bandProp },
      geometry: {
        type: 'MultiPolygon',
        coordinates: [[makeRect(lonW, 180)], [makeRect(-180, lonE)]],
      },
    };
  }

  // Case 3: Cap encloses neither pole (e.g. -6° civil twilight near equinox)
  // Check whether the closed oval crosses the antimeridian ±180°
  let crosses = false;
  for (let i = 0; i < pts.length; i++) {
    const a = pts[i];
    const b = pts[(i + 1) % pts.length];
    if (Math.abs(b[0] - a[0]) > 180) {
      crosses = true;
      break;
    }
  }
  if (!crosses) {
    const ring = [...pts, pts[0]];
    return {
      type: 'Feature',
      properties: { band: bandProp },
      geometry: { type: 'Polygon', coordinates: [ring] },
    };
  }

  // Split closed oval cleanly at ±180° into eastern (+180 side) and western (-180 side) polygons
  const eastRing = [];
  const westRing = [];
  for (let i = 0; i < pts.length; i++) {
    const a = pts[i];
    const b = pts[(i + 1) % pts.length];
    const targetA = a[0] >= 0 ? eastRing : westRing;
    targetA.push(a);
    const diff = b[0] - a[0];
    if (Math.abs(diff) > 180) {
      const bLonUnwrapped = diff > 0 ? b[0] - 360 : b[0] + 360;
      const seamLon = a[0] >= 0 ? 180 : -180;
      const frac = (seamLon - a[0]) / (bLonUnwrapped - a[0]);
      const seamLat = a[1] + (b[1] - a[1]) * frac;
      targetA.push([seamLon, seamLat]);
      const targetB = b[0] >= 0 ? eastRing : westRing;
      targetB.push([-seamLon, seamLat]);
    }
  }
  const polys = [];
  if (eastRing.length >= 3) polys.push([[...eastRing, eastRing[0]]]);
  if (westRing.length >= 3) polys.push([[...westRing, westRing[0]]]);
  return {
    type: 'Feature',
    properties: { band: bandProp },
    geometry: polys.length === 1
      ? { type: 'Polygon', coordinates: polys[0] }
      : { type: 'MultiPolygon', coordinates: polys },
  };
}

function buildNightHemisphereGeoJSON(dateObj) {
  const { lat: sLat, lon: sLon } = getSubsolarLatLon(dateObj);
  const antiLat = -sLat;
  const antiLon = wrapLon(sLon + 180.0);
  return {
    type: 'FeatureCollection',
    features: [
      buildSphericalCapFeature(antiLat, antiLon, 90.0, 0),   // 0° solar horizon
      buildSphericalCapFeature(antiLat, antiLon, 84.0, -6),  // -6° civil twilight core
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

  setStatus('Fetching metadata, 214 coral regions, reef nations, Climate Pulse ERA5 & borders…');
  const [
    meta, globalTs, stations, solarStations, rtMeta, rtStations,
    climatePulse, era5Meta, countriesData, bleachingSurveysData, reefCellStats,
    countriesGeo, coastGeo, neReefsGeo,
  ] = await Promise.all([
    fetch('./data/meta.json').then((r) => r.json()),
    fetch('./data/global_timeseries.json').then((r) => r.json()),
    fetch('./data/stations.json').then((r) => r.json()),
    fetch('./data/solar_stations.json').then((r) => r.json()).catch(() => ({})),
    fetch('./data/realtime_meta.json').then((r) => r.json()).catch(() => null),
    fetch('./data/rt_stations.json').then((r) => r.json()).catch(() => ({})),
    fetch('./data/climate_pulse_daily.json').then((r) => r.json()).catch(() => null),
    fetch('./data/era5_meta.json').then((r) => r.json()).catch(() => null),
    fetch('./data/countries_governance.json').then((r) => r.json()).catch(() => null),
    fetch('./data/bleaching_surveys.json').then((r) => (r.ok ? r.json() : null)).catch(() => null),
    fetch('./data/reef_cell_stats.json').then((r) => (r.ok ? r.json() : null)).catch(() => null),
    fetch('./vendor/ne_50m_admin_0_countries.geojson').then((r) => r.json()),
    fetch('./vendor/ne_50m_coastline.geojson').then((r) => r.json()),
    fetch('./vendor/ne_10m_reefs.geojson').then((r) => (r.ok ? r.json() : null)).catch(() => null),
  ]);

  state.meta = meta;
  state.globalTs = globalTs;
  state.stations = stations;
  state.solarMeta = null;
  state.solarStations = solarStations || {};
  state.rtMeta = rtMeta;
  state.rtStations = rtStations || {};
  state.climatePulse = climatePulse;
  state.era5Meta = era5Meta;
  state.countriesData = countriesData;
  state.reefCellStats = Array.isArray(reefCellStats) ? reefCellStats : null;
  state.bleachingSurveysMeta = bleachingSurveysData;
  state.bleachingSurveys = (bleachingSurveysData && Array.isArray(bleachingSurveysData.surveys))
    ? bleachingSurveysData.surveys
    : [];

  const idx2024 = meta.years.indexOf(2024);
  state.yearIdx = idx2024 >= 0 ? idx2024 : meta.years.length - 1;

  const nYearsSpan = meta.years.length;
  const nReefsTxt = Number(meta.n_reefs || 0).toLocaleString();
  setStatus(`Streaming ${nYearsSpan}-year SST, ERA5 solar, live 5 km satellite grids & ${nReefsTxt} reef sites…`);

  const fetchBin = (url) => fetch(url).then((r) => (r.ok ? r.arrayBuffer() : null)).catch(() => null);
  const [
    anomBuf, absBuf, dhwGlobeBuf, reefsBuf, dhwBuf, cellAnomBuf, reefCrwDhwBuf,
    rtSstBuf, rtSstaBuf, rtDhwBuf, rtReefDhwBuf, rtReefSamplingBuf,
    rtHourlyWm2Buf, rtHourlyUvBuf, rtHourlyCloudBuf,
  ] = await Promise.all([
    fetch('./data/sst_anom_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/sst_abs_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/sst_dhw_grid.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reefs_points.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reef_cell_dhw.bin').then((r) => r.arrayBuffer()),
    fetch('./data/reef_cell_anom.bin').then((r) => r.arrayBuffer()),
    fetchBin('./data/reef_crw_dhw.bin'),
    fetchBin('./data/rt_sst_grid.bin'),
    fetchBin('./data/rt_ssta_grid.bin'),
    fetchBin('./data/rt_dhw_grid.bin'),
    fetchBin('./data/rt_reef_dhw.bin'),
    fetchBin('./data/rt_reef_sampling.bin'),
    fetchBin('./data/rt_hourly_wm2.bin'),
    fetchBin('./data/rt_hourly_uv.bin'),
    fetchBin('./data/rt_hourly_cloud.bin'),
  ]);

  state.anomGrid = new Int8Array(anomBuf);
  state.absGrid = new Int8Array(absBuf);
  state.dhwGrid = new Uint8Array(dhwGlobeBuf);
  state.reefCellDhw = new Uint8Array(dhwBuf);
  state.reefCellAnom = new Int8Array(cellAnomBuf);
  if (reefCrwDhwBuf && meta.n_reefs > 0) {
    state.reefCrwDhw = new Uint8Array(reefCrwDhwBuf);
    state.reefCrwDhwYears = Math.max(1, Math.floor(state.reefCrwDhw.length / meta.n_reefs));
  }
  if (rtSstBuf) state.rtSstGrid = new Int8Array(rtSstBuf);
  if (rtSstaBuf) state.rtSstaGrid = new Int8Array(rtSstaBuf);
  if (rtDhwBuf) state.rtDhwGrid = new Uint8Array(rtDhwBuf);
  if (rtReefDhwBuf) state.rtReefDhw = new Uint8Array(rtReefDhwBuf);
  if (rtReefSamplingBuf) state.rtReefSampling = new Uint8Array(rtReefSamplingBuf);
  if (rtHourlyWm2Buf) state.rtHourlyWm2 = new Uint8Array(rtHourlyWm2Buf);
  if (rtHourlyUvBuf) state.rtHourlyUv = new Uint8Array(rtHourlyUvBuf);
  if (rtHourlyCloudBuf) state.rtHourlyCloud = new Uint8Array(rtHourlyCloudBuf);

  // Unpack reef sites (24-byte <fffHBBBBBBBBH contract, with 16-byte fallback)
  const nReefs = meta.n_reefs;
  const recBytes = meta.reef_record_bytes || (nReefs > 0 && reefsBuf.byteLength === nReefs * 24 ? 24 : 16);
  const dv = new DataView(reefsBuf);
  const lats = new Float32Array(nReefs);
  const lons = new Float32Array(nReefs);
  const obsCounts = new Float32Array(nReefs);
  const cellIdxs = new Uint16Array(nReefs);
  const risks = new Uint8Array(nReefs);
  const basins = new Uint8Array(nReefs);
  const subW = new Uint8Array(nReefs);
  const subV = new Uint8Array(nReefs);
  const subS = new Uint8Array(nReefs);
  const subF = new Uint8Array(nReefs);
  const dhwSrc = new Uint8Array(nReefs);
  const maxBleachPct = new Uint8Array(nReefs);
  const countryIdxs = new Uint16Array(nReefs);

  for (let i = 0; i < nReefs; i++) {
    const off = i * recBytes;
    lats[i] = dv.getFloat32(off, true);
    lons[i] = dv.getFloat32(off + 4, true);
    obsCounts[i] = dv.getFloat32(off + 8, true);
    cellIdxs[i] = dv.getUint16(off + 12, true);
    risks[i] = dv.getUint8(off + 14);
    basins[i] = dv.getUint8(off + 15);
    if (recBytes >= 24) {
      subW[i] = dv.getUint8(off + 16);
      subV[i] = dv.getUint8(off + 17);
      subS[i] = dv.getUint8(off + 18);
      subF[i] = dv.getUint8(off + 19);
      dhwSrc[i] = dv.getUint8(off + 20);
      maxBleachPct[i] = dv.getUint8(off + 21);
      countryIdxs[i] = dv.getUint16(off + 22, true);
    } else {
      subW[i] = 255;
      subV[i] = 255;
      subS[i] = 255;
      subF[i] = 255;
      dhwSrc[i] = 2;
      maxBleachPct[i] = 255;
      countryIdxs[i] = state.reefCountryIdx ? state.reefCountryIdx[i] : 65535;
    }
  }
  state.reefs = {
    count: nReefs,
    recBytes,
    lats,
    lons,
    obsCounts,
    cellIdxs,
    risks,
    basins,
    subW,
    subV,
    subS,
    subF,
    dhwSrc,
    maxBleachPct,
    countryIdxs,
  };
  state.reefCountryIdx = countryIdxs;

  setStatus('Initializing native 3D WebGL Globe & layered coral reef engine…');
  initOceanCanvas();
  await initMapLibreGlobe(
    countriesGeo,
    coastGeo,
    neReefsGeo || { type: 'FeatureCollection', features: [] }
  );
  initUI();
  initCharts();
  updateYear(state.yearIdx, true);
  updateCountryLabels();

  const overlay = document.getElementById('loading-overlay');
  overlay.classList.add('fade-out');
  setTimeout(() => overlay.remove(), 450);

  if (state.era5Meta) {
    ensureEra5Layer('anom');
  }
}

// Lazy-load high-resolution Copernicus ERA5 binary grid on demand
async function ensureEra5Layer(modeKey) {
  if (!state.era5Meta) return;
  if (modeKey === 'uv') return; // Never use ERA5 solar to fabricate historical UV!
  const key = modeKey;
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
      renderOceanCanvas(state.yearIdx, true);
      updateLegends();
    }
  } catch (_e) {
    // Stay on ERSST / fallback
  } finally {
    state.era5Loading[key] = false;
  }
}

// ============================================================================
// Exact Web Mercator 2K Canvas Initialization (2048x1024)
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

  mercRowLats = new Float32Array(H);
  for (let py = 0; py < H; py++) {
    const mercY = Math.PI * (1.0 - 2.0 * ((py + 0.5) / H));
    mercRowLats[py] = radToDeg(2.0 * Math.atan(Math.exp(mercY)) - Math.PI * 0.5);
  }
}

// ============================================================================
// Reef Missing-Data-Aware Accessors
// ============================================================================
function getReefYearDhw(reefIdx, yearIdx, useLive = false) {
  if (useLive && state.rtReefDhw) {
    const raw = state.rtReefDhw[reefIdx];
    return (raw == null || raw === 255) ? null : raw * 0.1;
  }
  const yr = state.meta.years[yearIdx];
  const crwStart = state.meta.dhw_official_start_year ?? 2003;
  if (state.reefCrwDhw && yr >= crwStart) {
    const cOff = yr - crwStart;
    if (cOff >= 0 && cOff < state.reefCrwDhwYears) {
      const raw = state.reefCrwDhw[reefIdx * state.reefCrwDhwYears + cOff];
      return (raw == null || raw === 255) ? null : raw * 0.1;
    }
  }
  const nYears = state.meta.years.length;
  const cid = state.reefs.cellIdxs[reefIdx];
  const raw = state.reefCellDhw[cid * nYears + yearIdx];
  return (raw == null || raw === 255) ? null : raw * 0.1;
}

function getReefYearAnom(reefIdx, yearIdx) {
  const nYears = state.meta.years.length;
  const cid = state.reefs.cellIdxs[reefIdx];
  const raw = state.reefCellAnom[cid * nYears + yearIdx];
  return (raw == null || raw === -128) ? null : raw * 0.04;
}

function getReefSamplingLabel(reefIdx, isRealtime) {
  if (isRealtime && state.rtReefSampling) {
    const s = state.rtReefSampling[reefIdx];
    if (s === 0) return 'Exact 5 km';
    if (s > 0 && s < 255) return `Coastal fallback (${s} km)`;
    return 'No Data';
  }
  if (state.reefs && state.reefs.dhwSrc) {
    const src = state.reefs.dhwSrc[reefIdx];
    if (src === 0) return 'Exact 5 km';
    if (src === 1) return 'Coastal fallback (≤15 km)';
    return 'No Data / ERSST 2°';
  }
  return 'ERSST 2°';
}

// ============================================================================
// Native MapLibre GL JS v5 3D Globe Initialization
// ============================================================================
function getDhwColorAndLabel(dhw) {
  if (dhw == null || !Number.isFinite(Number(dhw))) {
    return { col: '#94a3b8', label: 'No Data', bg: '#f1f5f9', fg: '#475569' };
  }
  const v = Number(dhw);
  if (v >= 8.0) return { col: '#be123c', label: 'Alert 2+ (Severe)', bg: '#ffe4e8', fg: '#9f1239' };
  if (v >= 4.0) return { col: '#e05a2b', label: 'Alert 1 (Bleaching)', bg: '#ffedd5', fg: '#c2410c' };
  if (v >= 1.0) return { col: '#d99b06', label: 'Thermal Watch', bg: '#fef3c7', fg: '#b45309' };
  return { col: '#0d9488', label: 'No Stress', bg: '#ccfbf1', fg: '#0f766e' };
}

function getSurveyColorAndLabel(survey) {
  const pct = survey.percent_bleached;
  if (pct != null && Number.isFinite(Number(pct))) {
    const v = Number(pct);
    if (v >= 50) return { col: '#be123c', label: `${v.toFixed(0)}% Bleached (Severe)` };
    if (v >= 10) return { col: '#e05a2b', label: `${v.toFixed(0)}% Bleached (Moderate)` };
    if (v >= 1) return { col: '#d97706', label: `${v.toFixed(0)}% Bleached (Low)` };
    return { col: '#059669', label: '0% Bleached' };
  }
  const sev = survey.severity_code;
  if (sev != null && Number.isFinite(Number(sev))) {
    if (sev >= 3) return { col: '#be123c', label: 'Severe Bleaching' };
    if (sev === 2) return { col: '#e05a2b', label: 'Moderate Bleaching' };
    if (sev === 1) return { col: '#d97706', label: 'Low Bleaching' };
    if (sev === 0) return { col: '#059669', label: 'No Bleaching' };
  }
  return { col: '#94a3b8', label: 'No Data' };
}

function buildReefsGeoJSON(yearIdx) {
  const { count, lats, lons, obsCounts, risks, basins } = state.reefs;
  const useLive5km = state.feedMode === 'realtime' && !!state.rtReefDhw;
  const filterBasinId = state.activeBasin === 'ALL' ? -1 : state.meta.basins.indexOf(state.activeBasin);

  if (!reefGeoJSON) {
    const features = new Array(count);
    for (let i = 0; i < count; i++) {
      features[i] = {
        type: 'Feature',
        properties: {
          idx: i,
          obs: obsCounts[i],
          rk: risks[i],
          col: '#94a3b8',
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
      const dhw = getReefYearDhw(i, yearIdx, useLive5km);
      col = getDhwColorAndLabel(dhw).col;
    } else {
      const tier = getRiskTier(risks[i]);
      col = TIER_COLORS[tier] || '#94a3b8';
    }
    const p = feats[i].properties;
    p.col = col;
    p.op = (filterBasinId < 0 || basins[i] === filterBasinId) ? 0.94 : 0.10;
  }
  return reefGeoJSON;
}

function buildStationsGeoJSON(yearIdx) {
  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  if (!stationGeoJSON) {
    stationGeoJSON = {
      type: 'FeatureCollection',
      features: state.stations.map((s) => ({
        type: 'Feature',
        properties: { id: s.id, name: s.name, col: '#94a3b8' },
        geometry: { type: 'Point', coordinates: [s.lon, s.lat] },
      })),
    };
  }
  const feats = stationGeoJSON.features;
  for (let i = 0; i < state.stations.length; i++) {
    const s = state.stations[i];
    if (state.reefMode === 'live') {
      const rt = state.rtStations[String(s.id)];
      const dhw = isRt
        ? (rt && rt.sat_dhw != null ? rt.sat_dhw : null)
        : (Array.isArray(s.peak_dhw) ? s.peak_dhw[yearIdx] : null);
      feats[i].properties.col = getDhwColorAndLabel(dhw).col;
    } else {
      const tier = s.risk_score == null ? 'NoData' : safeTierClass(s.risk_tier);
      feats[i].properties.col = TIER_COLORS[tier] || '#94a3b8';
    }
  }
  return stationGeoJSON;
}

function buildBleachingSurveysGeoJSON() {
  return {
    type: 'FeatureCollection',
    features: state.bleachingSurveys
      .filter((s) => s && Number.isFinite(Number(s.lat)) && Number.isFinite(Number(s.lon)))
      .map((s, idx) => {
        const { col } = getSurveyColorAndLabel(s);
        return {
          type: 'Feature',
          properties: { svIdx: idx, col, site: s.site_name || 'Survey Site' },
          geometry: { type: 'Point', coordinates: [Number(s.lon), Number(s.lat)] },
        };
      }),
  };
}

function getArcgisApiKey() {
  const cfg = (typeof window !== 'undefined' && window.GRM_CONFIG) ? window.GRM_CONFIG : null;
  return (cfg && typeof cfg.arcgisApiKey === 'string') ? cfg.arcgisApiKey.trim() : '';
}

function usesAuthenticatedArcgisImagery() {
  return getArcgisApiKey().length > 0;
}

function updateImageryAttribution() {
  const el = document.getElementById('attrib-imagery');
  if (!el) return;
  if (usesAuthenticatedArcgisImagery()) {
    el.innerHTML = 'Imagery: Powered by Esri (Source: Esri, Maxar, Earthstar Geographics, and the GIS User Community)';
  } else {
    el.innerHTML = 'Imagery: <a href="https://s2maps.eu" target="_blank" rel="noopener noreferrer">Sentinel-2 cloudless</a> by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2024) &amp; NASA GIBS (ESDIS)';
  }
}

function updateSatelliteZoomNote() {
  const noteEl = document.getElementById('satellite-zoom-note');
  if (!noteEl || !map) return;
  // Authenticated Esri World Imagery is native up to z17; EOX Sentinel-2 Cloudless 2024 is 10 m native (z14)
  const show = !usesAuthenticatedArcgisImagery() && state.baseMap === 'satellite' && map.getZoom() > 14.1;
  noteEl.classList.toggle('hidden', !show);
}

function initMapLibreGlobe(countriesGeo, coastGeo, neReefsGeo) {
  return new Promise((resolve) => {
    // Pre-paint ocean canvas before map creates WebGL texture
    renderOceanCanvas(state.yearIdx, false);
    const arcgisKey = getArcgisApiKey();
    const useEsriAuth = arcgisKey.length > 0;
    const satelliteSource = useEsriAuth
      ? {
          type: 'raster',
          tiles: [
            `https://ibasemaps-api.arcgis.com/arcgis/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}?token=${encodeURIComponent(arcgisKey)}`,
          ],
          tileSize: 256,
          maxzoom: 17,
          attribution: 'Powered by Esri | Source: Esri, Maxar, Earthstar Geographics, and the GIS User Community',
        }
      : {
          type: 'raster',
          tiles: [
            'https://tiles.maps.eox.at/wmts/1.0.0/s2cloudless-2024_3857/default/g/{z}/{y}/{x}.jpg',
          ],
          tileSize: 256,
          maxzoom: 14,
          attribution: 'Sentinel-2 cloudless - https://s2maps.eu by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2024)',
        };
    updateImageryAttribution();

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
      attributionControl: true,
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
          'nasa-gibs-base': {
            type: 'raster',
            tiles: [
              'https://gibs.earthdata.nasa.gov/wmts/epsg3857/best/BlueMarble_NextGeneration/default/GoogleMapsCompatible_Level8/{z}/{y}/{x}.jpeg',
            ],
            tileSize: 256,
            maxzoom: 8,
            attribution: 'NASA GIBS Blue Marble (ESDIS, Public Domain)',
          },
          'satellite-imagery': satelliteSource,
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
          'ne-reefs-geo': {
            type: 'geojson',
            data: neReefsGeo,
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
          'bleaching-surveys-geo': {
            type: 'geojson',
            data: buildBleachingSurveysGeoJSON(),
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
          // 2a. NASA GIBS Blue Marble Next Generation base layer (Public Domain, 500 m native z8)
          {
            id: 'satellite-base-gibs',
            type: 'raster',
            source: 'nasa-gibs-base',
            layout: { visibility: 'none' },
            paint: { 'raster-opacity': 1.0 },
          },
          // 2b. Primary Satellite Layer: Authenticated Esri World Imagery (when ARCGIS_API_KEY configured) or EOX Sentinel-2 Cloudless 2024 (10 m native)
          {
            id: 'satellite-base',
            type: 'raster',
            source: 'satellite-imagery',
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
          // 4. Clean Environmental Land Polygons
          {
            id: 'land-fill',
            type: 'fill',
            source: 'countries-geo',
            paint: {
              'fill-color': '#edf1ec',
              'fill-opacity': 1.0,
            },
          },
          // 5. Crisp Vector Country Borders & 50m Charcoal Coastlines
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
          // 6. Natural Earth 10m Coral Reef Cartographic Ridges (Public Domain, subtle teal/cerulean below dots)
          {
            id: 'ne-reefs-line',
            type: 'line',
            source: 'ne-reefs-geo',
            paint: {
              'line-color': '#0d9488',
              'line-width': ['interpolate', ['linear'], ['zoom'], 1, 0.9, 5, 1.7, 10, 2.5],
              'line-opacity': ['interpolate', ['linear'], ['zoom'], 1, 0.35, 5, 0.52, 10, 0.68],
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
          // 8. Clickable GCBD Coral Reef Sites (ALWAYS ON TOP)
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
          // 10. CC0 GCBD Field Bleaching Surveys (distinct dark ring)
          {
            id: 'bleaching-surveys-layer',
            type: 'circle',
            source: 'bleaching-surveys-geo',
            paint: {
              'circle-radius': ['interpolate', ['linear'], ['zoom'], 1.5, 4.0, 5, 5.8, 9, 7.2],
              'circle-color': ['get', 'col'],
              'circle-stroke-color': '#011b37',
              'circle-stroke-width': 2.0,
              'circle-opacity': 0.96,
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
      map.on('zoom', updateSatelliteZoomNote);
      updateSatelliteZoomNote();
      requestAnimationFrame(animateLoop);
      resolve();
    });
  });
}

// ============================================================================
// Dynamic Ocean / Solar / UV Web Mercator 2K Canvas Renderer
// ============================================================================
function setLayerAvailabilityBanner(msg) {
  const el = document.getElementById('layer-availability-banner');
  if (!el) return;
  if (msg) {
    el.textContent = msg;
    el.classList.remove('hidden');
  } else {
    el.textContent = '';
    el.classList.add('hidden');
  }
}

function flushCanvasToMapLibre() {
  if (!map) return;
  if (canvasFlushRaf !== null) return;
  canvasFlushRaf = requestAnimationFrame(() => {
    canvasFlushRaf = null;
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
  });
}

function scheduleOceanRender(yearIdx) {
  pendingOceanYearIdx = yearIdx;
  if (oceanRenderRaf !== null) return;
  oceanRenderRaf = requestAnimationFrame(() => {
    oceanRenderRaf = null;
    if (pendingOceanYearIdx !== null) {
      const idx = pendingOceanYearIdx;
      pendingOceanYearIdx = null;
      renderOceanCanvas(idx, true);
    }
  });
}

function syncLandFillVisibility() {
  if (!map || !map.getLayer('land-fill')) return;
  const isSolar = state.oceanMode === 'solar' || state.oceanMode === 'solar_cumul' || state.oceanMode === 'uv';
  if (state.baseMap === 'satellite') {
    map.setLayoutProperty('satellite-base-gibs', 'visibility', 'visible');
    map.setLayoutProperty('satellite-base', 'visibility', 'visible');
    map.setLayoutProperty('land-fill', 'visibility', 'none');
    map.setPaintProperty('coastlines-line', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.72, 6, 0.50, 8.2, 0.0]);
    map.setPaintProperty('country-borders', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.45, 7, 0.35, 9.5, 0.0]);
  } else {
    map.setLayoutProperty('satellite-base-gibs', 'visibility', 'none');
    map.setLayoutProperty('satellite-base', 'visibility', 'none');
    map.setLayoutProperty('land-fill', 'visibility', 'visible');
    map.setPaintProperty('land-fill', 'fill-opacity', isSolar ? 0.20 : 1.0);
    map.setPaintProperty('coastlines-line', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.82, 8, 0.78, 12, 0.35]);
    map.setPaintProperty('country-borders', 'line-opacity', ['interpolate', ['linear'], ['zoom'], 1, 0.48, 8, 0.44, 12, 0.20]);
  }
  map.setPaintProperty('ocean-data-layer', 'raster-opacity', state.oceanOpacity);
  updateSatelliteZoomNote();
}

function clearOceanCanvasTransparent(upload) {
  oceanCtx.clearRect(0, 0, oceanCanvas.width, oceanCanvas.height);
  if (upload) {
    syncLandFillVisibility();
    flushCanvasToMapLibre();
  }
}

function renderOceanCanvas(yearIdx, upload = true) {
  if (!oceanCtx || !mercRowLats) return;
  const W = oceanCanvas.width;  // 2048
  const H = oceanCanvas.height; // 1024
  const data = oceanImgData.data;

  const isRealtime = state.feedMode === 'realtime' && !!state.rtMeta;
  const mode = state.oceanMode;
  const isSolarLayer = mode === 'solar' || mode === 'solar_cumul' || mode === 'uv';
  const yr = state.meta.years[yearIdx];
  const eraStart = state.era5Meta?.start_year ?? 1940;
  const eraEnd = state.era5Meta?.end_year ?? 2026;

  // --- HONESTY GUARDS (GRM-12): Never draw fabricated historical UV or pre-1940 solar ---
  if (!isRealtime && mode === 'uv') {
    setLayerAvailabilityBanner(
      'Historical UV Index unavailable — ERA5 broadband solar irradiance cannot derive UV Index reliably. Switch to Live Satellite mode for Open-Meteo 24-hour hourly UV forecasts.'
    );
    clearOceanCanvasTransparent(upload);
    return;
  }

  if (!isRealtime && mode === 'solar' && yr < eraStart) {
    setLayerAvailabilityBanner(
      `Historical Solar Irradiance unavailable before ${eraStart} (ECMWF ERA5 coverage: ${eraStart}–${eraEnd}). Scrub timeline to ${eraStart}+ or switch to Live Satellite.`
    );
    clearOceanCanvasTransparent(upload);
    return;
  }

  // --- CASE A: Real-Time Open-Meteo 24-Hour Hourly Solar (W/m²) or UV Index Grid ---
  if (isRealtime && (mode === 'solar' || mode === 'uv')) {
    const hourlyGrid = mode === 'uv' ? state.rtHourlyUv : state.rtHourlyWm2;
    if (!hourlyGrid || !state.rtMeta) {
      setLayerAvailabilityBanner(
        `Live Open-Meteo 24-hour hourly ${mode === 'uv' ? 'UV Index' : 'Solar Irradiance'} grid unavailable in current snapshot.`
      );
      clearOceanCanvasTransparent(upload);
      return;
    }
    setLayerAvailabilityBanner(null);

    const rm = state.rtMeta;
    const nHours = rm.hourly_grid_n_hours ?? 24;
    const nLat = rm.hourly_grid_n_lat ?? 18;
    const nLon = rm.hourly_grid_n_lon ?? 36;
    const latNorth = rm.hourly_lat_north ?? 80.0;
    const latSouth = rm.hourly_lat_south ?? -80.0;
    const lonWest = rm.hourly_lon_west ?? -175.0;
    const latStep = (latNorth - latSouth) / Math.max(1, nLat - 1);
    const lonStep = 360.0 / nLon;
    const scale = mode === 'uv' ? (rm.hourly_uv_scale ?? 0.1) : (rm.hourly_wm2_scale ?? 5.0);
    const lut = mode === 'uv' ? LUT_UV : LUT_SOLAR;
    const maxVal = mode === 'uv' ? 13.0 : 1050.0;
    const invRange = 255.0 / maxVal;
    const invLatStep = 1.0 / latStep;
    const invLonStep = 1.0 / lonStep;

    const d = getSolarDate();
    const hourIdx = Math.max(0, Math.min(nHours - 1, d.getUTCHours()));
    const offset = hourIdx * nLat * nLon;

    for (let py = 0; py < H; py++) {
      const lat = mercRowLats[py];
      if (lat > latNorth || lat < latSouth) {
        const rowOff = py * W * 4;
        for (let px = 0; px < W; px++) {
          data[rowOff + px * 4 + 3] = 0;
        }
        continue;
      }
      let fi = (latNorth - lat) * invLatStep;
      if (fi < 0) fi = 0;
      else if (fi > nLat - 1.0001) fi = nLat - 1.0001;
      const i0 = fi | 0;
      const i1 = i0 + 1 < nLat ? i0 + 1 : i0;
      const wy = fi - i0;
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
        const wx = fj - (fj | 0);
        const wx0 = 1.0 - wx;

        const v00 = hourlyGrid[row0 + j0];
        const v01 = hourlyGrid[row0 + j1];
        const v10 = hourlyGrid[row1 + j0];
        const v11 = hourlyGrid[row1 + j1];

        let sum = 0.0, wsum = 0.0;
        if (v00 !== 255) { const w = wx0 * wy0; sum += v00 * w; wsum += w; }
        if (v01 !== 255) { const w = wx  * wy0; sum += v01 * w; wsum += w; }
        if (v10 !== 255) { const w = wx0 * wy;  sum += v10 * w; wsum += w; }
        if (v11 !== 255) { const w = wx  * wy;  sum += v11 * w; wsum += w; }

        const idx4 = (py * W + px) * 4;
        if (wsum === 0.0) {
          data[idx4] = 0; data[idx4 + 1] = 0; data[idx4 + 2] = 0; data[idx4 + 3] = 0;
        } else {
          const val = (sum / wsum) * scale;
          let ci = Math.round(val * invRange);
          if (ci < 0) ci = 0; else if (ci > 255) ci = 255;
          const c3 = ci * 3;
          data[idx4] = lut[c3]; data[idx4 + 1] = lut[c3 + 1]; data[idx4 + 2] = lut[c3 + 2]; data[idx4 + 3] = 255;
        }
      }
    }
    oceanCtx.putImageData(oceanImgData, 0, 0);
    if (upload) { syncLandFillVisibility(); flushCanvasToMapLibre(); }
    return;
  }

  setLayerAvailabilityBanner(null);

  // Choose active grid: Live 0.25-deg NOAA CRW -> ERA5 0.5/0.25-deg -> ERSSTv6 2-deg
  let grid, nLat, nLon, latNorth, latStep, lonWest, lonStep, lut, minVal, maxVal, scale, valOffset, offset, sentinel;
  let handled = false;

  if (isRealtime && !isSolarLayer && state.rtSstGrid) {
    nLat = state.rtMeta.grid_n_lat; // 720
    nLon = state.rtMeta.grid_n_lon; // 1440
    latNorth = state.rtMeta.lat_north ?? (90.0 - (90.0 / nLat));
    latStep = 180.0 / nLat;
    lonWest = state.rtMeta.lon_west ?? (-180.0 + (180.0 / nLon));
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
    const eraKey = mode;
    if (eraKey === 'solar_cumul' || (yr >= eraStart && yr <= eraEnd)) {
      if (!state.era5Grids[eraKey]) {
        ensureEra5Layer(eraKey);
      } else {
        const em = state.era5Meta;
        const isCumul = mode === 'solar_cumul';
        nLat = isCumul ? em.cumul_n_lat : em.grid_n_lat;
        nLon = isCumul ? em.cumul_n_lon : em.grid_n_lon;
        // Exact ERA5 grid-cell center coordinates (fixes 0.125° shift!)
        latNorth = isCumul ? (em.cumul_lat_north ?? 89.875) : (em.lat_north ?? 89.875);
        lonWest = isCumul ? (em.cumul_lon_west ?? -179.875) : (em.lon_west ?? -179.875);
        latStep = 180.0 / nLat;
        lonStep = 360.0 / nLon;
        const eIdx = Math.max(0, Math.min(em.years.length - 1, yr - em.start_year));
        grid = state.era5Grids[eraKey];
        if (isCumul) {
          lut = LUT_SOLAR; minVal = 60.0; maxVal = 225.0;
          scale = em.cumul_scale; valOffset = 0; offset = 0; sentinel = 65535;
        } else if (mode === 'solar') {
          lut = LUT_SOLAR; minVal = 50.0; maxVal = 300.0;
          scale = em.solar_scale; valOffset = 0; offset = eIdx * nLat * nLon; sentinel = 255;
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
    if (mode === 'solar_cumul' && state.solarCumulGrid && state.solarMeta) {
      grid = state.solarCumulGrid; lut = LUT_SOLAR; minVal = 55.0; maxVal = 205.0;
      scale = state.solarMeta.cumul_scale; valOffset = 0; offset = 0; sentinel = 65535;
    } else if (mode === 'solar' && state.solarWm2Grid && state.solarMeta) {
      const sIdx = Math.max(0, Math.min(state.solarMeta.years.length - 1, yr - state.solarMeta.start_year));
      grid = state.solarWm2Grid; lut = LUT_SOLAR; minVal = 50.0; maxVal = 300.0;
      scale = state.solarMeta.wm2_scale; valOffset = 0; offset = sIdx * stride; sentinel = 255;
    } else if (mode === 'solar' || mode === 'solar_cumul') {
      // Waiting for ERA5 solar grid to stream
      clearOceanCanvasTransparent(upload);
      return;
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
  const stSrc = map.getSource('stations-geo');
  if (stSrc) stSrc.setData(buildStationsGeoJSON(yearIdx));
}

function updateInspectorActiveBleach() {
  const station = state.selectedStation;
  const actEl = document.getElementById('insp-active-bleach');
  if (!station || !actEl) return;
  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  const rtSt0 = state.rtStations[String(station.id)];
  let activeDhw = null;
  if (station.isIndividualReef) {
    activeDhw = getReefYearDhw(station.reefIdx, state.yearIdx, isRt && !!state.rtReefDhw);
  } else if (isRt) {
    activeDhw = (rtSt0 && rtSt0.sat_dhw != null) ? rtSt0.sat_dhw : null;
  } else {
    activeDhw = Array.isArray(station.peak_dhw) ? station.peak_dhw[state.yearIdx] : null;
  }
  const dhwStyle = getDhwColorAndLabel(activeDhw);
  const prefix = isRt ? 'Now' : String(state.meta.years[state.yearIdx]);
  actEl.textContent = activeDhw != null
    ? `${prefix}: ${dhwStyle.label} (${activeDhw.toFixed(1)} DHW)`
    : `${prefix}: No Data`;
  actEl.style.background = dhwStyle.bg;
  actEl.style.color = dhwStyle.fg;
  actEl.style.borderColor = dhwStyle.col;
}

function updateYear(yearIdx, forceCharts = false) {
  state.yearIdx = Math.max(0, Math.min(state.meta.years.length - 1, yearIdx));
  const yr = state.meta.years[state.yearIdx];

  scheduleOceanRender(state.yearIdx);
  updateReefColors(state.yearIdx);
  updateLegends();
  updateInspectorActiveBleach();

  const isRt = state.feedMode === 'realtime' && !!state.rtMeta;
  const ts = state.globalTs;
  const gAnom = isRt ? state.rtMeta.global_ssta : ts.global_ocean_anom[state.yearIdx];
  const rAnom = isRt ? state.rtMeta.reef_ssta : ts.reef_mean_anom[state.yearIdx];
  const rSst = isRt ? state.rtMeta.reef_sst : ts.reef_mean_sst[state.yearIdx];
  const bleachPct = isRt ? state.rtMeta.reef_bleach_alert1_pct : ts.pct_any_bleach[state.yearIdx];
  const crwStart = state.meta.dhw_official_start_year ?? 2003;
  const basePeriod = state.meta.baseline_period || `${state.meta.start_year}-1900`;
  const ersstVer = state.meta.ersst_version || 'ERSSTv6';

  const yrLbl = document.getElementById('kpi-year-label');
  if (yrLbl) yrLbl.textContent = isRt ? 'Live Snapshot' : 'Active Year';
  const gAnomLbl = document.getElementById('kpi-global-anom-label');
  if (gAnomLbl) gAnomLbl.textContent = isRt ? 'Global ΔT (vs 1985–93)' : `Global ΔT (vs ${basePeriod})`;
  const rAnomLbl = document.getElementById('kpi-reef-anom-label');
  if (rAnomLbl) rAnomLbl.textContent = isRt ? 'Reef ΔT (vs 1985–93)' : `Reef ΔT (vs ${basePeriod})`;
  const bLbl = document.getElementById('kpi-bleach-label');
  if (bLbl) {
    bLbl.textContent = isRt
      ? 'Reef Zone Bleaching (CRW 5 km)'
      : (yr >= crwStart ? 'Reef Zone Bleaching (CRW 5 km)' : `Reef Stress Proxy (${ersstVer} 2°)`);
  }

  document.getElementById('kpi-year').textContent = isRt
    ? 'LIVE'
    : (yr === state.meta.end_year && state.meta.last_month && !state.meta.last_month.endsWith('-12') ? `${yr}*` : String(yr));

  const elGA = document.getElementById('kpi-global-anom');
  elGA.textContent = fmtSigned(gAnom, 2, '°C');
  elGA.style.color = gAnom == null ? '#64748b' : gAnom >= 0.6 ? '#be123c' : gAnom >= 0.2 ? '#c2410c' : '#0074b2';

  document.getElementById('kpi-reef-sst').textContent = fmtNum(rSst, 2, '°C');

  const elRA = document.getElementById('kpi-reef-anom');
  elRA.textContent = fmtSigned(rAnom, 2, '°C');
  elRA.style.color = rAnom == null ? '#64748b' : rAnom >= 0.6 ? '#be123c' : rAnom >= 0.2 ? '#c2410c' : '#0074b2';

  const elBP = document.getElementById('kpi-bleach-pct');
  elBP.textContent = fmtNum(bleachPct, 1, '%');
  elBP.style.color = bleachPct == null ? '#64748b' : bleachPct >= 50 ? '#be123c' : bleachPct >= 20 ? '#d9571e' : '#0d9488';

  // Keep seamless running KPI ticker clone synchronized without duplicating DOM IDs
  const primaryStrip = document.getElementById('kpi-strip-primary');
  const cloneStrip = document.getElementById('kpi-strip-clone');
  if (primaryStrip && cloneStrip) {
    cloneStrip.replaceChildren();
    Array.from(primaryStrip.children).forEach((pill) => {
      const copy = pill.cloneNode(true);
      copy.removeAttribute('id');
      copy.querySelectorAll('[id]').forEach((node) => node.removeAttribute('id'));
      cloneStrip.appendChild(copy);
    });
  }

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
function getCountryAreaKm2(c) {
  return Number(c.reef_zone_area_km2 ?? c.reef_area_km2 ?? 0);
}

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
      const areaKm2 = getCountryAreaKm2(c);
      el.title = `${c.name}: ${Math.round(areaKm2).toLocaleString()} km² reef zones (${c.reef_sites} sites) · Click for government protection & risk`;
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
  const tooClose = z > 9.2;

  for (let i = 0; i < countryLabelItems.length; i++) {
    const item = countryLabelItems[i];
    const { c, el, ux, uy, uz } = item;
    if (tooClose) { el.style.display = 'none'; continue; }
    const isImportantReef = getCountryAreaKm2(c) >= minReefArea && c.reef_sites > 0;
    if (c.label_rank > maxRank && !isImportantReef) { el.style.display = 'none'; continue; }

    const dot = ux * cx + uy * cy + uz * cz;
    if (dot < 0.26) { el.style.display = 'none'; continue; }
    if (z >= 4.5 && !bounds.contains([c.lon, c.lat])) { el.style.display = 'none'; continue; }

    const pt = map.project([c.lon, c.lat]);
    if (!pt || pt.x < 12 || pt.x > w - 12 || pt.y < 68 || pt.y > h - 125) {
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
// Map Interactions (Hover & Click across Reefs, 214 Regions & Field Surveys)
// ============================================================================
function flyToLatLon(lat, lon, zoom = 4.6) {
  if (!map) return;
  map.flyTo({ center: [lon, lat], zoom, duration: 950, essential: true });
}

function setupMapInteractions() {
  const tooltip = document.getElementById('hover-tooltip');
  const interactiveLayers = ['bleaching-surveys-layer', 'stations-layer', 'reefs-layer'];

  function queryNearestFeature(pt) {
    const pad = 10;
    const bbox = [[pt.x - pad, pt.y - pad], [pt.x + pad, pt.y + pad]];
    const feats = map.queryRenderedFeatures(bbox, { layers: interactiveLayers });
    if (!feats.length) return null;

    const priorityBonus = { 'bleaching-surveys-layer': 3.5, 'stations-layer': 2.0, 'reefs-layer': 0.0 };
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

    if (layerId === 'bleaching-surveys-layer') {
      const s = state.bleachingSurveys[f.properties.svIdx];
      if (!s) return;
      const { col, label } = getSurveyColorAndLabel(s);
      const depthRow = s.depth_m != null && Number.isFinite(Number(s.depth_m))
        ? `<span class="tt-k">Depth</span><span class="tt-v">${escapeHtml(Number(s.depth_m).toFixed(1))} m</span>`
        : '';
      const srcRow = s.data_source
        ? `<span class="tt-k">Source</span><span class="tt-v">${escapeHtml(s.data_source)}</span>`
        : '';
      tooltip.innerHTML = `
        <div class="tt-title">GCBD Field Bleaching Survey</div>
        <div class="tt-sub">${escapeHtml(s.site_name || 'Survey Site')}${s.country ? ` · ${escapeHtml(s.country)}` : ''}${s.date ? ` · ${escapeHtml(s.date)}` : ''}</div>
        <div class="tt-grid">
          <span class="tt-k">Bleaching</span><span class="tt-v" style="color:${col}">${escapeHtml(label)}</span>
          ${depthRow}
          ${srcRow}
        </div>
      `;
    } else if (layerId === 'stations-layer') {
      const st = state.stations.find((x) => x.id === f.properties.id);
      if (!st) return;
      const anom = Array.isArray(st.ann_anom) ? st.ann_anom[state.yearIdx] : null;
      const dhw = Array.isArray(st.peak_dhw) ? st.peak_dhw[state.yearIdx] : null;
      const rtSt = state.rtStations[String(st.id)];
      const tier = st.risk_score == null ? 'NoData' : safeTierClass(st.risk_tier);
      const tierCol = TIER_COLORS[tier] || '#94a3b8';
      const riskTxt = st.risk_score != null
        ? `${Number(st.risk_score).toFixed(1)} (${getTierDisplayLabel(tier)})`
        : 'No Data';
      const rowsHtml = (isRt && rtSt)
        ? `
          <span class="tt-k">Live 5km SST</span><span class="tt-v">${escapeHtml(fmtNum(rtSt.sat_sst, 1, '°C'))}</span>
          <span class="tt-k">Live 5km DHW</span><span class="tt-v">${escapeHtml(rtSt.sat_dhw != null ? `${Number(rtSt.sat_dhw).toFixed(1)} °C-wks` : 'No Data')}</span>
          <span class="tt-k">Solar / UV Now</span><span class="tt-v">${escapeHtml(rtSt.live_wm2 != null ? `${Math.round(rtSt.live_wm2)} W/m²` : 'No Data')} · UV ${escapeHtml(rtSt.live_uv != null ? Number(rtSt.live_uv).toFixed(1) : 'No Data')}</span>
          <span class="tt-k">Custom Score</span><span class="tt-v" style="color:${tierCol}">${escapeHtml(riskTxt)}</span>
        `
        : `
          <span class="tt-k">${escapeHtml(yr)} SST ΔT</span><span class="tt-v">${escapeHtml(fmtSigned(anom, 2, '°C'))}</span>
          <span class="tt-k">${escapeHtml(yr)} Peak DHW</span><span class="tt-v">${escapeHtml(dhw != null ? `${Number(dhw).toFixed(1)} °C-wks` : 'No Data')}</span>
          <span class="tt-k">Custom Score</span><span class="tt-v" style="color:${tierCol}">${escapeHtml(riskTxt)}</span>
        `;
      tooltip.innerHTML = `
        <div class="tt-title">${escapeHtml(st.name)}</div>
        <div class="tt-sub">${escapeHtml(st.basin)} · Click to inspect</div>
        <div class="tt-grid">${rowsHtml}</div>
      `;
    } else if (layerId === 'reefs-layer') {
      const i = f.properties.idx;
      const { obsCounts, risks, basins, maxBleachPct } = state.reefs;
      const anom = getReefYearAnom(i, state.yearIdx);
      const dhw = getReefYearDhw(i, state.yearIdx, isRt && !!state.rtReefDhw);
      const rk = risks[i];
      const tier = getRiskTier(rk);
      const tierCol = TIER_COLORS[tier] || '#94a3b8';
      const countryObj = getCountryForReefIndex(i);
      const prov = getReefSamplingLabel(i, isRt);
      const obsVal = obsCounts[i];
      const obsTxt = Number.isFinite(obsVal) && obsVal > 0 ? `${Math.round(obsVal)} obs` : 'GCBD site';
      const bleachRow = (maxBleachPct && maxBleachPct[i] !== 255)
        ? `<span class="tt-k">Max Observed Bleaching</span><span class="tt-v">${escapeHtml(maxBleachPct[i])}%</span>`
        : '';
      tooltip.innerHTML = `
        <div class="tt-title">${escapeHtml(countryObj ? `${countryObj.name} Coral Reef #${i + 1}` : `Coral Reef #${i + 1}`)}</div>
        <div class="tt-sub">${escapeHtml(state.meta.basins[basins[i]] || 'Ocean')} · ${escapeHtml(obsTxt)} · Click to inspect</div>
        <div class="tt-grid">
          <span class="tt-k">${escapeHtml(isRt ? 'Live 5km DHW' : `${yr} Peak DHW`)}</span><span class="tt-v">${escapeHtml(dhw != null ? `${dhw.toFixed(1)} °C-wks` : 'No Data')}</span>
          <span class="tt-k">DHW Provenance</span><span class="tt-v">${escapeHtml(prov)}</span>
          <span class="tt-k">${escapeHtml(yr)} Cell SST ΔT</span><span class="tt-v">${escapeHtml(fmtSigned(anom, 2, '°C'))}</span>
          ${bleachRow}
          <span class="tt-k">Custom Score</span><span class="tt-v" style="color:${tierCol}">${escapeHtml(rk === 255 ? 'No Data' : `${rk} (${getTierDisplayLabel(tier)})`)}</span>
        </div>
      `;
    }

    const pt = e.originalEvent;
    tooltip.style.left = `${Math.min(window.innerWidth - 250, pt.clientX + 16)}px`;
    tooltip.style.top = `${Math.min(window.innerHeight - 165, pt.clientY + 14)}px`;
    tooltip.classList.remove('hidden');
  });

  map.on('mouseout', () => tooltip.classList.add('hidden'));

  map.on('click', (e) => {
    const f = queryNearestFeature(e.point);
    if (!f) return;
    if (f.layer.id === 'bleaching-surveys-layer') {
      const s = state.bleachingSurveys[f.properties.svIdx];
      if (s) selectBleachingSurvey(s);
    } else if (f.layer.id === 'stations-layer') {
      const st = state.stations.find((x) => x.id === f.properties.id);
      if (st) selectStation(st, true);
    } else if (f.layer.id === 'reefs-layer') {
      selectReefDot(f.properties.idx, true);
    }
  });
}

// ============================================================================
// Station, Individual Reef, Field Survey & Country Selection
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
    let bestKm = 220.0, bestReef = -1;
    const { count, lats, lons } = state.reefs;
    for (let i = 0; i < count; i++) {
      const dKm = haversineKm(lat, lon, lats[i], lons[i]);
      if (dKm < bestKm) { bestKm = dKm; bestReef = i; }
    }
    if (bestReef >= 0) {
      const c = getCountryForReefIndex(bestReef);
      if (c) return c;
    }
  }
  let best = null, bestKm = Infinity;
  for (const c of state.countriesData.countries) {
    if (!c.reef_sites) continue;
    const dKm = haversineKm(lat, lon, c.reef_lat ?? c.lat, c.reef_lon ?? c.lon);
    if (dKm < bestKm) { bestKm = dKm; best = c; }
  }
  return best;
}

function findNearestStation(lat, lon) {
  let best = null, bestKm = Infinity;
  for (const s of state.stations) {
    const dKm = haversineKm(lat, lon, s.lat, s.lon);
    if (dKm < bestKm) { bestKm = dKm; best = s; }
  }
  return best ? { station: best, distKm: bestKm } : { station: null, distKm: null };
}

function populateGovAndBleachingSurveys(lat, lon, countryObj) {
  const govCard = document.getElementById('insp-gov-card');
  if (countryObj && countryObj.gov) {
    govCard.classList.remove('hidden');
    document.getElementById('insp-gov-country').textContent = `${countryObj.name} · Coral Reef Protection`;
    document.getElementById('insp-gov-agency').textContent = countryObj.gov.agency || '—';
    document.getElementById('insp-gov-program').textContent = countryObj.gov.program || '—';
    const links = [];
    const u1 = safeHref(countryObj.gov.url);
    const u2 = safeHref(countryObj.gov.policy_url);
    if (u1) {
      links.push(`<a class="gov-link-btn" href="${escapeHtml(u1)}" target="_blank" rel="noopener noreferrer">Official Agency Website ↗</a>`);
    }
    if (u2 && u2 !== u1) {
      links.push(`<a class="gov-link-btn" href="${escapeHtml(u2)}" target="_blank" rel="noopener noreferrer">Conservation Program ↗</a>`);
    }
    document.getElementById('insp-gov-links').innerHTML = links.join('');
  } else {
    govCard.classList.add('hidden');
  }

  const cwCard = document.getElementById('insp-cw-card');
  if (state.bleachingSurveys.length) {
    const nearby = state.bleachingSurveys
      .map((s) => ({ s, distKm: haversineKm(lat, lon, Number(s.lat), Number(s.lon)) }))
      .filter((x) => Number.isFinite(x.distKm) && x.distKm <= 250)
      .sort((a, b) => a.distKm - b.distKm)
      .slice(0, 4);
    if (nearby.length) {
      cwCard.classList.remove('hidden');
      document.getElementById('insp-cw-body').innerHTML = nearby
        .map(({ s, distKm }) => {
          const { col, label } = getSurveyColorAndLabel(s);
          const metaParts = [
            s.date || null,
            s.depth_m != null && Number.isFinite(Number(s.depth_m)) ? `${Number(s.depth_m).toFixed(1)} m depth` : null,
            s.data_source || null,
            s.ecoregion || null,
            `${Math.round(distKm)} km`,
          ].filter(Boolean);
          return `
            <div class="cw-row">
              <div class="cw-row-top">
                <span>${escapeHtml(s.site_name || 'Reef Survey')}</span>
                <span style="color:${col}">${escapeHtml(label)}</span>
              </div>
              <div class="cw-row-sub">${escapeHtml(metaParts.join(' · '))}</div>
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

function renderSubscores(factors) {
  document.getElementById('insp-subscores').innerHTML = factors
    .map((f) => {
      const hasVal = f.val != null && Number.isFinite(Number(f.val));
      const clamped = hasVal ? Math.max(0, Math.min(100, Number(f.val))) : 0;
      const valTxt = hasVal ? `${Math.round(clamped)}/100` : 'No Data';
      return `
        <div class="sub-row">
          <div class="sub-row-head">
            <span>${escapeHtml(f.label)}</span>
            <strong style="color:#011b37">${escapeHtml(valTxt)}</strong>
          </div>
          <div class="sub-track">
            <div class="sub-fill" style="width:${clamped.toFixed(1)}%; background:${hasVal ? f.color : '#94a3b8'}"></div>
          </div>
        </div>`;
    })
    .join('');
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
    row.classList.toggle('selected', !station.isIndividualReef && Number(row.dataset.id) === station.id);
  });

  document.getElementById('insp-basin').textContent = station.basin || '—';
  document.getElementById('insp-name').textContent = station.name || 'Reef Station';
  const latStr = `${Math.abs(station.lat).toFixed(2)}°${station.lat >= 0 ? 'N' : 'S'}`;
  const lonStr = `${Math.abs(station.lon).toFixed(2)}°${station.lon >= 0 ? 'E' : 'W'}`;
  document.getElementById('insp-coords').textContent = `${latStr}, ${lonStr}`;

  const hasRisk = station.risk_score != null && Number.isFinite(Number(station.risk_score));
  const tier = hasRisk ? safeTierClass(station.risk_tier || getRiskTier(station.risk_score)) : 'NoData';
  const tierCol = TIER_COLORS[tier] || '#94a3b8';
  document.getElementById('insp-risk-score').textContent = hasRisk ? Number(station.risk_score).toFixed(1) : '—';
  document.getElementById('insp-risk-dial').style.borderColor = tierCol;
  const tierEl = document.getElementById('insp-risk-tier');
  tierEl.textContent = hasRisk ? `${getTierDisplayLabel(tier)} Tier` : 'No Data';
  tierEl.className = `tier-badge tier-${tier}`;

  updateInspectorActiveBleach();

  const areaKm2 = station.reef_zone_area_km2 ?? station.nearby_reef_area_km2;
  const siteCnt = station.gcbd_site_count ?? station.nearby_reef_sites;
  document.getElementById('insp-rank').textContent = station.risk_rank != null
    ? `Rank #${station.risk_rank} of ${state.stations.length} NOAA CRW virtual stations`
    : 'NOAA CRW Regional Virtual Station';
  const areaEl = document.getElementById('insp-area');
  areaEl.textContent = areaKm2 != null
    ? `${Math.round(areaKm2).toLocaleString()} km² NOAA 5 km reef zone${siteCnt != null ? ` (${Number(siteCnt).toLocaleString()} GCBD sites)` : ''}`
    : 'Regional station aggregate';

  const baseSst = station.base_sst_1850_1900 ?? station.base_sst_1854_1900;
  document.getElementById('insp-base-sst').textContent = fmtNum(baseSst, 2, '°C');
  document.getElementById('insp-recent-sst').textContent = fmtNum(station.recent_sst_10y, 2, '°C');

  const elDt = document.getElementById('insp-delta-t');
  elDt.textContent = fmtSigned(station.delta_t_recent, 2, '°C');
  elDt.style.color = station.delta_t_recent == null ? '#64748b' : station.delta_t_recent >= 0.9 ? '#be123c' : '#c2410c';

  const trendTxt = station.trend_decade_modern != null
    ? `${fmtSigned(station.trend_decade_modern, 2, '')}${station.trend_se_decade != null ? ` ± ${Number(station.trend_se_decade).toFixed(2)}` : ''}°C/dec`
    : 'No Data';
  document.getElementById('insp-trend').textContent = trendTxt;

  const mmmVal = station.mmm_noaa_official ?? station.mmm_crw_ref ?? station.mmm_crw_ersst_ref ?? station.mmm_preind;
  const mmmLabelEl = document.getElementById('insp-mmm-label');
  if (mmmLabelEl) {
    mmmLabelEl.textContent = station.mmm_noaa_official != null ? 'NOAA Official MMM / Bleach' : 'CRW Ref MMM / Bleach';
  }
  document.getElementById('insp-mmm').textContent = mmmVal != null
    ? `${Number(mmmVal).toFixed(1)}° / ${(Number(mmmVal) + 1).toFixed(1)}°C`
    : 'No Data';

  const dhwMaxTxt = station.max_dhw_recent != null ? `${Number(station.max_dhw_recent).toFixed(1)} DHW` : 'No Data';
  const freqTxt = station.alert1_freq_15y != null ? `${Number(station.alert1_freq_15y).toFixed(0)}% yrs` : 'No Data';
  document.getElementById('insp-dhw').textContent = `${dhwMaxTxt} · ${freqTxt}`;

  const solSt = state.solarStations[String(station.id)];
  const cumulVal = solSt ? (solSt.cumul_mwh ?? solSt.cumul_mwh_1948_2026) : null;
  document.getElementById('insp-solar-mean').textContent =
    solSt && solSt.mean_wm2_10y != null ? `${Number(solSt.mean_wm2_10y).toFixed(0)} W/m²` : 'No Data';
  document.getElementById('insp-solar-cumul').textContent =
    cumulVal != null ? `${Number(cumulVal).toFixed(0)} MWh/m²` : 'No Data';

  const rtSt = state.rtStations[String(station.id)];
  const liveCard = document.getElementById('insp-live-card');
  if (rtSt && state.rtMeta) {
    liveCard.classList.remove('hidden');
    const satDate = state.rtMeta.satellite_date || state.rtMeta.satellite_observation_date || '—';
    document.getElementById('insp-live-stamp').textContent = `Sat ${satDate}`;
    const sstNum = rtSt.sat_sst ?? rtSt.live_sst;
    const sTxt = sstNum != null ? `${Number(sstNum).toFixed(1)}°C` : 'No Data';
    const aTxt = rtSt.sat_ssta != null ? ` (${fmtSigned(rtSt.sat_ssta, 1, '°')})` : '';
    document.getElementById('insp-rt-sst').textContent = `${sTxt}${aTxt}`;
    document.getElementById('insp-rt-dhw').textContent = rtSt.sat_dhw != null
      ? `${Number(rtSt.sat_dhw).toFixed(1)} °C-wks`
      : 'No Data';
    document.getElementById('insp-rt-wm2').textContent = rtSt.live_wm2 != null
      ? `${Math.round(rtSt.live_wm2)} W/m²`
      : 'No Data';
    const uvStr = rtSt.live_uv != null ? `UV ${Number(rtSt.live_uv).toFixed(1)}` : 'UV No Data';
    const ccStr = rtSt.live_cloud != null ? `${Math.round(rtSt.live_cloud)}% cld` : '—';
    document.getElementById('insp-rt-uv').textContent = `${uvStr} · ${ccStr}`;
  } else {
    liveCard.classList.add('hidden');
  }

  renderSubscores([
    { label: 'Warming Burden (28%)', val: station.sub_warming, color: '#0074b2' },
    { label: 'Modern Warming Velocity (17%)', val: station.sub_velocity, color: '#d97706' },
    { label: 'Acute Bleaching Severity (30%)', val: station.sub_severity, color: '#e05a2b' },
    { label: 'Chronic Bleaching Frequency (25%)', val: station.sub_frequency, color: '#be123c' },
  ]);

  renderStationChart(station);
  populateGovAndBleachingSurveys(station.lat, station.lon, findNearestCountry(station.lat, station.lon));
}

function selectReefDot(reefIdx, fly = true) {
  const {
    lats, lons, obsCounts, cellIdxs, risks, basins,
    subW, subV, subS, subF, maxBleachPct,
  } = state.reefs;
  const lat = lats[reefIdx];
  const lon = lons[reefIdx];
  const obsCount = obsCounts[reefIdx];
  const cid = cellIdxs[reefIdx];
  const rk = risks[reefIdx];
  const hasRisk = rk !== 255;
  const basin = state.meta.basins[basins[reefIdx]] || 'Ocean';
  const tier = getRiskTier(rk);
  const nYears = state.meta.years.length;

  const annAnom = new Array(nYears);
  const peakDhw = new Array(nYears);
  for (let y = 0; y < nYears; y++) {
    const a = getReefYearAnom(reefIdx, y);
    const d = getReefYearDhw(reefIdx, y, false);
    annAnom[y] = a != null ? Number(a.toFixed(2)) : null;
    peakDhw[y] = d != null ? Number(d.toFixed(1)) : null;
  }

  const recentDhw10 = peakDhw.slice(-10).filter((v) => v != null);
  const maxDhw10 = recentDhw10.length ? Math.max(...recentDhw10) : null;
  const recentDhw15 = peakDhw.slice(-15).filter((v) => v != null);
  const alertFreq15 = recentDhw15.length
    ? (recentDhw15.filter((v) => v >= 4.0).length / recentDhw15.length) * 100
    : null;

  // Use ONLY this reef's own cell stats (NEVER borrow nearest station telemetry!)
  const cellStats = (state.reefCellStats && state.reefCellStats[cid]) ? state.reefCellStats[cid] : null;
  const cellDistKm = (cellStats && cellStats.lat != null && cellStats.lon != null)
    ? haversineKm(lat, lon, cellStats.lat, cellStats.lon)
    : null;

  const validAnom10 = annAnom.slice(-10).filter((v) => v != null);
  const derivedDeltaT = validAnom10.length
    ? validAnom10.reduce((a, b) => a + b, 0) / validAnom10.length
    : null;

  const { station: nearSt, distKm: nearDistKm } = findNearestStation(lat, lon);
  const countryObj = getCountryForReefIndex(reefIdx);

  const synthetic = {
    id: -1,
    isIndividualReef: true,
    reefIdx,
    name: countryObj ? `${countryObj.name} · Reef Site #${reefIdx + 1}` : `Coral Reef Site #${reefIdx + 1}`,
    lat,
    lon,
    basin,
    risk_score: hasRisk ? rk : null,
    risk_tier: tier,
    risk_rank: null,
    base_sst_1850_1900: cellStats ? cellStats.base_sst_1850_1900 : null,
    recent_sst_10y: cellStats ? cellStats.recent_sst_10y : null,
    delta_t_recent: cellStats && cellStats.delta_t_recent != null ? cellStats.delta_t_recent : derivedDeltaT,
    trend_decade_modern: cellStats ? cellStats.trend_decade_modern : null,
    trend_se_decade: cellStats ? cellStats.trend_se_decade : null,
    mmm_crw_ref: cellStats ? cellStats.mmm_crw_ref : null,
    max_dhw_recent: maxDhw10,
    alert1_freq_15y: alertFreq15,
    sub_warming: (subW && subW[reefIdx] !== 255) ? subW[reefIdx] : null,
    sub_velocity: (subV && subV[reefIdx] !== 255) ? subV[reefIdx] : null,
    sub_severity: (subS && subS[reefIdx] !== 255) ? subS[reefIdx] : null,
    sub_frequency: (subF && subF[reefIdx] !== 255) ? subF[reefIdx] : null,
    ann_anom: annAnom,
    peak_dhw: peakDhw,
  };

  state.selectedStation = synthetic;
  document.body.classList.add('inspector-open');
  document.getElementById('inspector-panel').classList.remove('hidden');
  setBeacon(lat, lon);
  document.querySelectorAll('.station-row.selected').forEach((r) => r.classList.remove('selected'));

  document.getElementById('insp-basin').textContent = basin;
  document.getElementById('insp-name').textContent = synthetic.name;
  const latStr = `${Math.abs(lat).toFixed(2)}°${lat >= 0 ? 'N' : 'S'}`;
  const lonStr = `${Math.abs(lon).toFixed(2)}°${lon >= 0 ? 'E' : 'W'}`;
  document.getElementById('insp-coords').textContent = `${latStr}, ${lonStr}`;

  const tierCol = TIER_COLORS[tier] || '#94a3b8';
  document.getElementById('insp-risk-score').textContent = hasRisk ? String(rk) : '—';
  document.getElementById('insp-risk-dial').style.borderColor = tierCol;
  const tierEl = document.getElementById('insp-risk-tier');
  tierEl.textContent = hasRisk ? `${getTierDisplayLabel(tier)} Tier` : 'No Data';
  tierEl.className = `tier-badge tier-${tier}`;

  updateInspectorActiveBleach();

  // Reef-specific GCBD provenance & cell distance
  const obsPart = Number.isFinite(obsCount) && obsCount > 0
    ? `${Math.round(obsCount).toLocaleString()} GCBD survey obs`
    : 'GCBD reef site';
  const bleachPart = (maxBleachPct && maxBleachPct[reefIdx] !== 255)
    ? ` · Max ${maxBleachPct[reefIdx]}% bleached`
    : '';
  const cellPart = cellDistKm != null ? ` · ERSST cell ${Math.round(cellDistKm)} km` : '';
  const histProv = getReefSamplingLabel(reefIdx, false);
  document.getElementById('insp-rank').textContent = `${obsPart}${bleachPart}${cellPart} · DHW: ${histProv}`;

  // Explicit nearest virtual station note with jump button (zero borrowed telemetry!)
  const areaEl = document.getElementById('insp-area');
  areaEl.innerHTML = '';
  if (nearSt) {
    const noteSpan = document.createElement('span');
    noteSpan.textContent = `Nearest NOAA Virtual Station: ${nearSt.name} (${Math.round(nearDistKm)} km away — regional aggregate)`;
    areaEl.appendChild(noteSpan);
    const jumpBtn = document.createElement('button');
    jumpBtn.type = 'button';
    jumpBtn.className = 'jump-station-btn';
    jumpBtn.textContent = `Open ${nearSt.name} →`;
    jumpBtn.addEventListener('click', () => selectStation(nearSt, true));
    areaEl.appendChild(document.createElement('br'));
    areaEl.appendChild(jumpBtn);
  } else {
    areaEl.textContent = basin;
  }

  // Own cell metrics only (no borrowed station metrics!)
  document.getElementById('insp-base-sst').textContent = fmtNum(synthetic.base_sst_1850_1900, 2, '°C');
  document.getElementById('insp-recent-sst').textContent = fmtNum(synthetic.recent_sst_10y, 2, '°C');
  const elDt = document.getElementById('insp-delta-t');
  elDt.textContent = fmtSigned(synthetic.delta_t_recent, 2, '°C');
  elDt.style.color = synthetic.delta_t_recent == null ? '#64748b' : synthetic.delta_t_recent >= 0.9 ? '#be123c' : '#c2410c';

  document.getElementById('insp-trend').textContent = synthetic.trend_decade_modern != null
    ? `${fmtSigned(synthetic.trend_decade_modern, 2, '')}${synthetic.trend_se_decade != null ? ` ± ${Number(synthetic.trend_se_decade).toFixed(2)}` : ''}°C/dec`
    : 'No Data';

  const mmmLabelEl = document.getElementById('insp-mmm-label');
  if (mmmLabelEl) mmmLabelEl.textContent = 'CRW Ref MMM / Bleach';
  document.getElementById('insp-mmm').textContent = synthetic.mmm_crw_ref != null
    ? `${Number(synthetic.mmm_crw_ref).toFixed(1)}° / ${(Number(synthetic.mmm_crw_ref) + 1).toFixed(1)}°C`
    : 'No Data';

  const dhwMaxTxt = synthetic.max_dhw_recent != null ? `${synthetic.max_dhw_recent.toFixed(1)} DHW` : 'No Data';
  const freqTxt = synthetic.alert1_freq_15y != null ? `${synthetic.alert1_freq_15y.toFixed(0)}% yrs` : 'No Data';
  document.getElementById('insp-dhw').textContent = `${dhwMaxTxt} · ${freqTxt}`;
  document.getElementById('insp-solar-mean').textContent = '— (station-level only)';
  document.getElementById('insp-solar-cumul').textContent = '— (station-level only)';

  // Live card: show ONLY reef's own 5km DHW + sampling provenance; never borrow station SST/Solar/UV!
  const liveCard = document.getElementById('insp-live-card');
  if (state.rtMeta) {
    liveCard.classList.remove('hidden');
    const satDate = state.rtMeta.satellite_date || state.rtMeta.satellite_observation_date || '—';
    document.getElementById('insp-live-stamp').textContent = `Sat ${satDate}`;
    const rtDhwVal = getReefYearDhw(reefIdx, state.yearIdx, true);
    const rtProv = getReefSamplingLabel(reefIdx, true);
    document.getElementById('insp-rt-sst').textContent = '— (station-level only)';
    document.getElementById('insp-rt-dhw').textContent = rtDhwVal != null
      ? `${rtDhwVal.toFixed(1)} °C-wks (${rtProv})`
      : 'No Data';
    document.getElementById('insp-rt-wm2').textContent = '— (station-level only)';
    document.getElementById('insp-rt-uv').textContent = '— (station-level only)';
  } else {
    liveCard.classList.add('hidden');
  }

  renderSubscores([
    { label: 'Warming Burden (28%)', val: synthetic.sub_warming, color: '#0074b2' },
    { label: 'Modern Warming Velocity (17%)', val: synthetic.sub_velocity, color: '#d97706' },
    { label: 'Acute Bleaching Severity (30%)', val: synthetic.sub_severity, color: '#e05a2b' },
    { label: 'Chronic Bleaching Frequency (25%)', val: synthetic.sub_frequency, color: '#be123c' },
  ]);

  renderStationChart(synthetic);
  populateGovAndBleachingSurveys(lat, lon, countryObj);
  if (fly) flyToLatLon(lat, lon, Math.max(map.getZoom(), 9.2));
}

function selectBleachingSurvey(survey) {
  const lat = Number(survey.lat);
  const lon = Number(survey.lon);
  const { station: nearSt, distKm } = findNearestStation(lat, lon);
  const countryObj = findNearestCountry(lat, lon);
  if (nearSt) selectStation(nearSt, false);
  document.getElementById('insp-name').textContent = survey.site_name || 'Field Survey Site';
  const { label } = getSurveyColorAndLabel(survey);
  document.getElementById('insp-basin').textContent =
    `GCBD Field Survey · ${survey.date || 'Date N/A'} · ${label}`;
  if (nearSt) {
    document.getElementById('insp-area').textContent =
      `Telemetry from nearest NOAA Virtual Station: ${nearSt.name} (${Math.round(distKm)} km away)`;
  }
  populateGovAndBleachingSurveys(lat, lon, countryObj);
  setBeacon(lat, lon);
  flyToLatLon(lat, lon, Math.max(map.getZoom(), 9.8));
}

function selectCountry(country) {
  const lat = country.reef_lat ?? country.lat;
  const lon = country.reef_lon ?? country.lon;
  const { station: nearSt, distKm } = findNearestStation(lat, lon);
  if (nearSt) selectStation(nearSt, false);
  document.getElementById('insp-basin').textContent =
    `Coral Reef Nation · ${Number(country.reef_sites || 0).toLocaleString()} GCBD reef sites`;
  document.getElementById('insp-name').textContent = country.name;
  const areaKm2 = getCountryAreaKm2(country);
  const rkTxt = country.mean_risk != null ? `${Number(country.mean_risk).toFixed(1)}/100` : 'No Data';
  document.getElementById('insp-area').textContent =
    `${Math.round(areaKm2).toLocaleString()} km² reef zones · Mean Custom Score ${rkTxt}` +
    (nearSt ? ` · Nearest station: ${nearSt.name} (${Math.round(distKm)} km)` : '');
  populateGovAndBleachingSurveys(lat, lon, country);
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
          callbacks: { label: (c) => `${c.dataset.label}: ${fmtSigned(c.parsed.y, 2, '°C')}` },
        },
      },
      scales: {
        x: { grid: { color: 'rgba(0, 56, 130, 0.06)' }, ticks: { maxTicksLimit: 7 } },
        y: { grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => fmtSigned(v, 1, '°') } },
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
          callbacks: { label: (c) => `${c.dataset.label}: ${fmtNum(c.parsed.y, 1, '%')} of global reef zone` },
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
    const prelimNote = (cp.has_preliminary || cp.latest_status === 'preliminary')
      ? ' · Preliminary (ERA5T)'
      : (cp.latest_status ? ` · ${cp.latest_status}` : '');
    const latestSstTxt = cp.latest_sst != null ? `${Number(cp.latest_sst).toFixed(2)}°C` : 'No Data';
    const latestAnoTxt = fmtSigned(cp.latest_ano, 2, '°C');
    noteEl.textContent = `ERA5 60°S–60°N · Latest ${cp.latest_date || '—'}: ${latestSstTxt} (${latestAnoTxt} vs 1991–2020)${prelimNote}`;
  }
  if (chartClimatePulse) chartClimatePulse.destroy();

  const src = isAno ? cp.years_ano : cp.years_sst;
  const envMin = isAno ? cp.hist_ano_min : cp.hist_sst_min;
  const envMax = isAno ? cp.hist_ano_max : cp.hist_sst_max;
  const baseline = isAno ? cp.labels.map(() => 0) : cp.clim_91_20;

  // Dynamic highlight_years (works seamlessly in 2027+!)
  const rawYears = Array.isArray(cp.highlight_years) && cp.highlight_years.length
    ? cp.highlight_years.map(String)
    : Object.keys(src || {}).sort();
  const validYears = rawYears.filter((y) => src && Array.isArray(src[y]));
  const yearPalette = ['#94a3b8', '#f59e0b', '#be123c', '#0d9488', '#003882'];
  const yearDatasets = validYears.map((yrKey, idx) => {
    const isLatest = idx === validYears.length - 1;
    const colorIdx = isLatest
      ? yearPalette.length - 1
      : Math.max(0, yearPalette.length - 1 - (validYears.length - 1 - idx));
    return {
      label: yrKey,
      data: src[yrKey],
      borderColor: yearPalette[colorIdx] || '#0074b2',
      borderWidth: isLatest ? 2.2 : 1.45,
      pointRadius: 0,
    };
  });

  chartClimatePulse = new Chart(document.getElementById('chart-climate-pulse'), {
    type: 'line',
    data: {
      labels: cp.labels,
      datasets: [
        { label: '1979–2022 max', data: envMax, borderColor: 'transparent', backgroundColor: 'rgba(161, 182, 209, 0.28)', pointRadius: 0, fill: '+1' },
        { label: '1979–2022 range', data: envMin, borderColor: 'transparent', pointRadius: 0, fill: false },
        { label: '1991–2020 mean', data: baseline, borderColor: '#556f8c', borderWidth: 1.2, borderDash: [4, 3], pointRadius: 0 },
        ...yearDatasets,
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
              return isAno ? `${c.dataset.label}: ${fmtSigned(v, 2, '°C')}` : `${c.dataset.label}: ${v.toFixed(2)}°C`;
            },
          },
        },
      },
      scales: {
        x: { grid: { color: 'rgba(0, 56, 130, 0.05)' }, ticks: { maxTicksLimit: 6 } },
        y: { grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => (isAno ? `${fmtSigned(v, 1, '°')}` : `${v.toFixed(1)}°`) } },
      },
    },
  });
}

function renderStationChart(station) {
  const years = state.meta.years;
  if (chartStationHistory) chartStationHistory.destroy();
  const dhwVals = Array.isArray(station.peak_dhw) ? station.peak_dhw : [];
  chartStationHistory = new Chart(document.getElementById('chart-station-history'), {
    type: 'bar',
    plugins: [yearCursorPlugin],
    data: {
      labels: years,
      datasets: [
        { type: 'line', label: 'SST Anomaly (°C)', data: station.ann_anom || [], yAxisID: 'yTemp', borderColor: '#0074b2', borderWidth: 1.7, pointRadius: 0, tension: 0.2, spanGaps: false, order: 1 },
        {
          type: 'bar',
          label: 'Peak DHW (°C-wks)',
          data: dhwVals,
          yAxisID: 'yDhw',
          backgroundColor: dhwVals.map((v) =>
            v == null ? 'rgba(148, 163, 184, 0.35)' : v >= 8 ? 'rgba(190, 18, 60, 0.85)' : v >= 4 ? 'rgba(224, 90, 43, 0.82)' : 'rgba(217, 155, 6, 0.45)'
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
        tooltip: {
          backgroundColor: 'rgba(1, 27, 55, 0.92)',
          titleColor: '#ffffff',
          bodyColor: '#e6eff8',
          callbacks: {
            label: (c) => {
              const v = c.parsed.y;
              if (v == null) return `${c.dataset.label}: No Data`;
              return c.dataset.yAxisID === 'yTemp'
                ? `${c.dataset.label}: ${fmtSigned(v, 2, '°C')}`
                : `${c.dataset.label}: ${v.toFixed(1)} °C-wks`;
            },
          },
        },
      },
      scales: {
        x: { grid: { display: false }, ticks: { maxTicksLimit: 6 } },
        yTemp: { position: 'left', grid: { color: 'rgba(0, 56, 130, 0.08)' }, ticks: { callback: (v) => fmtSigned(v, 1, '°') } },
        yDhw: { position: 'right', min: 0, grid: { drawOnChartArea: false }, ticks: { callback: (v) => `${v}w` } },
      },
    },
  });
}

// ============================================================================
// Data Freshness & Feed Health Helpers
// ============================================================================
function evaluateRealtimeFreshness() {
  const rm = state.rtMeta;
  if (!rm) return { text: '', isWarning: false };
  const satDate = rm.satellite_date || rm.satellite_observation_date || '';
  const omTime = (rm.open_meteo_time_utc || '').replace('T', ' ');
  const warnings = [];

  if (satDate) {
    const satMs = Date.parse(`${satDate}T00:00:00Z`);
    if (Number.isFinite(satMs)) {
      const ageDays = Math.floor((Date.now() - satMs) / 86400000);
      if (ageDays > 5) {
        warnings.push(`Snapshot is ${ageDays} days old`);
      }
    }
  }

  if (rm.feed_status && typeof rm.feed_status === 'object') {
    const failedFeeds = [];
    for (const [k, v] of Object.entries(rm.feed_status)) {
      if (v === false) {
        failedFeeds.push(k);
      } else if (typeof v === 'string' && /fail|error|stale|unavailable|missing/i.test(v)) {
        failedFeeds.push(k);
      } else if (v && typeof v === 'object' && (v.ok === false || /fail|error|stale/i.test(String(v.status || '')))) {
        failedFeeds.push(k);
      }
    }
    if (failedFeeds.length) {
      warnings.push(`Degraded feed: ${failedFeeds.join(', ')}`);
    }
  }

  const baseInfo = `NOAA 5km Sat: ${satDate || '—'} · Weather: ${omTime ? `${omTime} UTC` : '—'}`;
  if (warnings.length) {
    return { text: `⚠ ${warnings.join(' · ')} · ${baseInfo}`, isWarning: true };
  }
  return { text: baseInfo, isWarning: false };
}

// ============================================================================
// UI Initialization & Event Handlers
// ============================================================================
function initUI() {
  const { meta, era5Meta } = state;
  const startYr = meta.start_year;
  const endYr = meta.end_year;
  const nYears = meta.years.length;
  const nReefsStr = Number(meta.n_reefs || 0).toLocaleString();
  const nStations = meta.n_stations || state.stations.length;
  const basePeriod = meta.baseline_period || `${startYr}-1900`;
  const ersstVer = meta.ersst_version || 'ERSSTv6';
  const crwStart = meta.dhw_official_start_year ?? 2003;
  const eraStart = era5Meta?.start_year ?? 1940;
  const eraEnd = era5Meta?.end_year ?? endYr;

  // Dynamic titles, subtitles, counts & labels from meta.json / era5_meta.json
  document.title = `Global Reef Monitor (GRM) · Ocean & Coral Reef Observatory (${startYr}–${endYr})`;
  const subEl = document.getElementById('brand-subtitle');
  if (subEl) {
    const ersstShort = ersstVer.replace(/^NOAA\s+/i, '').replace(/\s*\([^)]*\)/g, '');
    subEl.textContent = `Ocean Temperature & Coral Reef Observatory · ${startYr}–${endYr} (${nReefsStr} GCBD Reef Sites · ERA5 · NOAA ${ersstShort} & CRW 5 km)`;
  }
  const feedHistBtn = document.getElementById('feed-hist-btn');
  if (feedHistBtn) feedHistBtn.textContent = `Historical (${startYr}–${endYr})`;
  const reefCountLbl = document.getElementById('reef-count-label');
  if (reefCountLbl) reefCountLbl.textContent = `Coral Reef Sites (${nReefsStr})`;
  const stationTabBtn = document.getElementById('station-tab-btn');
  if (stationTabBtn) stationTabBtn.textContent = `Reefs (${nStations})`;
  const inspBaseLbl = document.getElementById('insp-base-label');
  if (inspBaseLbl) inspBaseLbl.textContent = `${basePeriod} Avg SST`;
  const inspRecentLbl = document.getElementById('insp-recent-label');
  if (inspRecentLbl) inspRecentLbl.textContent = `${endYr - 9}–${endYr} Avg SST`;
  const inspSolCumulLbl = document.getElementById('insp-solar-cumul-label');
  if (inspSolCumulLbl) inspSolCumulLbl.textContent = `Solar Accum. (${eraStart}–${String(eraEnd).slice(-2)})`;
  const inspHistTitle = document.getElementById('insp-history-title');
  if (inspHistTitle) inspHistTitle.textContent = `${nYears}-Year Temperature Anomaly & Bleaching (DHW)`;
  const inspHistHint = document.getElementById('insp-history-hint');
  if (inspHistHint) inspHistHint.textContent = `Proxy ${startYr}–${crwStart - 1} · CRW 5 km ${crwStart}–${endYr}`;

  // Configure truthful Refresh / Reload Snapshot button label & tooltip
  const isLocalHost = ['127.0.0.1', 'localhost'].includes(window.location.hostname);
  const btnRefreshEl = document.getElementById('btn-refresh-live');
  if (btnRefreshEl) {
    if (isLocalHost) {
      btnRefreshEl.textContent = '↻ Refresh';
      btnRefreshEl.title = 'Fetch latest NOAA 5 km satellite & Open-Meteo data via local server';
    } else {
      btnRefreshEl.textContent = '↻ Reload Snapshot';
      btnRefreshEl.title = 'Reloads the latest published daily snapshot (GitHub Actions 07:00 UTC); does not query upstream APIs directly';
    }
  }

  // Mobile: start left sidebar collapsed so users immediately see the 3D globe!
  const btnSidebar = document.getElementById('btn-toggle-sidebar');
  if (window.innerWidth <= 900) {
    const lp = document.getElementById('left-panel');
    if (lp) lp.classList.add('collapsed');
    document.body.classList.add('sidebar-collapsed');
    if (btnSidebar) btnSidebar.classList.remove('active');
  }

  const totalZoneKm2 = meta.total_reef_zone_area_km2 ?? meta.total_reef_area_km2 ?? 0;
  document.getElementById('total-reef-area-label').textContent =
    `${Math.round(totalZoneKm2).toLocaleString()} km² reef zones`;

  const tierItems = Array.isArray(meta.tier_breakdown) ? meta.tier_breakdown : [];
  document.getElementById('tier-bar').innerHTML = tierItems
    .map((t) => {
      const pct = Number(t.area_pct ?? t.site_pct ?? 0);
      const tCls = safeTierClass(t.tier);
      const col = TIER_COLORS[tCls] || '#94a3b8';
      return `<div class="tier-seg" style="width:${pct}%; background:${col}" title="${escapeHtml(t.tier)}: ${escapeHtml(pct.toFixed(1))}%"></div>`;
    })
    .join('');
  document.getElementById('tier-legend').innerHTML = tierItems
    .map((t) => {
      const pct = Number(t.area_pct ?? t.site_pct ?? 0);
      const tCls = safeTierClass(t.tier);
      const col = TIER_COLORS[tCls] || '#94a3b8';
      return `<div class="tier-leg-item"><span class="tier-leg-left"><span class="swatch" style="background:${col}"></span>${escapeHtml(getTierDisplayLabel(tCls))}</span><strong>${escapeHtml(pct.toFixed(1))}%</strong></div>`;
    })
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
      const freshness = evaluateRealtimeFreshness();
      liveNote.textContent = freshness.text;
      liveNote.classList.toggle('stale-warn', freshness.isWarning);
    } else {
      btnRefresh.classList.add('hidden');
      liveNote.classList.add('hidden');
      liveNote.classList.remove('stale-warn');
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
    btn.disabled = true; btn.textContent = isLocalHost ? '↻ Updating…' : '↻ Reloading…';
    try {
      if (isLocalHost) {
        const resp = await fetch('./api/refresh-realtime', { method: 'POST' });
        const res = await resp.json();
        if (!resp.ok || !res.ok) throw new Error(res.error || 'Refresh failed');
      }
      const q = `?t=${Date.now()}`;
      const fetchOptBin = (url) => fetch(url).then((r) => (r.ok ? r.arrayBuffer() : null)).catch(() => null);
      const [
        rtMeta, rtStations, climatePulse, rtSstBuf, rtSstaBuf, rtDhwBuf, rtReefDhwBuf,
        rtReefSamplingBuf, rtHourlyWm2Buf, rtHourlyUvBuf, rtHourlyCloudBuf,
      ] = await Promise.all([
        fetch(`./data/realtime_meta.json${q}`).then((r) => r.json()),
        fetch(`./data/rt_stations.json${q}`).then((r) => r.json()),
        fetch(`./data/climate_pulse_daily.json${q}`).then((r) => r.json()).catch(() => state.climatePulse),
        fetchOptBin(`./data/rt_sst_grid.bin${q}`),
        fetchOptBin(`./data/rt_ssta_grid.bin${q}`),
        fetchOptBin(`./data/rt_dhw_grid.bin${q}`),
        fetchOptBin(`./data/rt_reef_dhw.bin${q}`),
        fetchOptBin(`./data/rt_reef_sampling.bin${q}`),
        fetchOptBin(`./data/rt_hourly_wm2.bin${q}`),
        fetchOptBin(`./data/rt_hourly_uv.bin${q}`),
        fetchOptBin(`./data/rt_hourly_cloud.bin${q}`),
      ]);
      state.rtMeta = rtMeta;
      state.rtStations = rtStations;
      state.climatePulse = climatePulse;
      if (rtSstBuf) state.rtSstGrid = new Int8Array(rtSstBuf);
      if (rtSstaBuf) state.rtSstaGrid = new Int8Array(rtSstaBuf);
      if (rtDhwBuf) state.rtDhwGrid = new Uint8Array(rtDhwBuf);
      if (rtReefDhwBuf) state.rtReefDhw = new Uint8Array(rtReefDhwBuf);
      if (rtReefSamplingBuf) state.rtReefSampling = new Uint8Array(rtReefSamplingBuf);
      if (rtHourlyWm2Buf) state.rtHourlyWm2 = new Uint8Array(rtHourlyWm2Buf);
      if (rtHourlyUvBuf) state.rtHourlyUv = new Uint8Array(rtHourlyUvBuf);
      if (rtHourlyCloudBuf) state.rtHourlyCloud = new Uint8Array(rtHourlyCloudBuf);
      updateSunPosition();
      renderClimatePulseChart();
      syncFeedAndClockUI();
      updateYear(state.yearIdx);
      if (state.selectedStation) {
        if (state.selectedStation.isIndividualReef) selectReefDot(state.selectedStation.reefIdx, false);
        else selectStation(state.selectedStation, false);
      }
    } catch (err) {
      alert(`Snapshot reload failed: ${err.message}`);
    } finally {
      btn.disabled = false; btn.textContent = orig;
    }
  });

  // Base Map (Environmental Atlas vs Satellite Earth) & Ocean Opacity Slider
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
      scheduleOceanRender(state.yearIdx);
      updateLegends();
    }
  });
  document.getElementById('btn-utc-now').addEventListener('click', () => {
    state.utcCustomMinutes = null;
    const n = new Date();
    utcSlider.value = String(n.getUTCHours() * 60 + n.getUTCMinutes());
    updateSunPosition();
    if (state.feedMode === 'realtime' && (state.oceanMode === 'solar' || state.oceanMode === 'uv')) {
      scheduleOceanRender(state.yearIdx);
      updateLegends();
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
    state.showBleachingSurveys = e.target.checked;
    if (map) map.setLayoutProperty('bleaching-surveys-layer', 'visibility', state.showBleachingSurveys ? 'visible' : 'none');
    updateLegends();
  });

  // Top Header Buttons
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

  // Update era chips to only enable chips within meta.years range
  document.querySelectorAll('.era-chips button').forEach((btn) => {
    const chipYr = Number(btn.dataset.year);
    if (!meta.years.includes(chipYr)) {
      btn.style.display = 'none';
      return;
    }
    btn.addEventListener('click', () => {
      if (state.feedMode === 'realtime') setFeedMode('historical');
      const idx = meta.years.indexOf(chipYr);
      if (idx >= 0) updateYear(idx);
    });
  });

  window.addEventListener('keydown', (e) => {
    if (document.activeElement && ['INPUT', 'SELECT', 'TEXTAREA'].includes(document.activeElement.tagName)) return;
    if (e.code === 'Space') { e.preventDefault(); togglePlay(); }
    else if (e.code === 'ArrowRight') updateYear(state.yearIdx + 1);
    else if (e.code === 'ArrowLeft') updateYear(state.yearIdx - 1);
    else if (e.code === 'Escape') closeInspector();
  });

  syncFeedAndClockUI();
}

function getStationSortValue(s, sortKey) {
  if (sortKey === 'reef_zone_area_km2') {
    return Number(s.reef_zone_area_km2 ?? s.nearby_reef_area_km2 ?? -Infinity);
  }
  const v = s[sortKey];
  return v == null || !Number.isFinite(Number(v)) ? -Infinity : Number(v);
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
      if (query) {
        const hay = `${s.name || ''} ${s.basin || ''} ${(s.aliases || []).join(' ')} ${s.crw_region || ''}`.toLowerCase();
        if (!hay.includes(query)) return false;
      }
      return true;
    })
    .sort((a, b) => getStationSortValue(b, sortKey) - getStationSortValue(a, sortKey));

  document.getElementById('station-count-note').textContent =
    `Showing ${filtered.length} of ${state.stations.length} coral reef regions`;

  const listEl = document.getElementById('station-list');
  listEl.innerHTML = filtered
    .map((s) => {
      const sel = state.selectedStation && !state.selectedStation.isIndividualReef && state.selectedStation.id === s.id ? 'selected' : '';
      const tCls = s.risk_score == null ? 'NoData' : safeTierClass(s.risk_tier);
      const tCol = TIER_COLORS[tCls] || '#94a3b8';
      const scoreTxt = s.risk_score != null ? Number(s.risk_score).toFixed(1) : '—';
      const dtTxt = fmtSigned(s.delta_t_recent, 2, '°C');
      const dhwTxt = s.max_dhw_recent != null ? Number(s.max_dhw_recent).toFixed(1) : 'No Data';
      return `
        <div class="station-row ${sel}" data-id="${escapeHtml(s.id)}">
          <div class="st-main">
            <div class="st-name">#${escapeHtml(s.risk_rank ?? '—')} ${escapeHtml(s.name)}</div>
            <div class="st-sub">${escapeHtml(s.basin)} · ΔT ${escapeHtml(dtTxt)} · MaxDHW ${escapeHtml(dhwTxt)}</div>
          </div>
          <div class="st-score-box">
            <span class="st-score" style="color:${tCol}">${escapeHtml(scoreTxt)}</span>
            <span class="tier-badge tier-${tCls}">${escapeHtml(getTierDisplayLabel(tCls))}</span>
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
    .sort((a, b) => getCountryAreaKm2(b) - getCountryAreaKm2(a));

  if (noteEl) {
    const unassigned = state.countriesData.unassigned_sites;
    const unNote = unassigned ? ` · ${Number(unassigned).toLocaleString()} offshore/unassigned sites` : '';
    noteEl.textContent = `Showing ${nations.length} coral-reef nations${unNote} · Click to fly & open official protection`;
  }

  listEl.innerHTML = nations
    .map((c) => {
      const rk = c.mean_risk;
      const tier = getRiskTier(rk);
      const gov = c.gov || {};
      const areaKm2 = getCountryAreaKm2(c);
      const u1 = safeHref(gov.url);
      const u2 = safeHref(gov.policy_url);
      return `
        <div class="nation-card" data-cid="${escapeHtml(c.id)}">
          <div class="nation-top">
            <span class="nation-name">${escapeHtml(c.name)}</span>
            <span class="tier-badge tier-${tier}">${escapeHtml(rk != null ? `Score ${Number(rk).toFixed(1)}` : 'No Data')}</span>
          </div>
          <div class="nation-stats">${escapeHtml(Math.round(areaKm2).toLocaleString())} km² · ${escapeHtml(Number(c.reef_sites || 0).toLocaleString())} sites · ΔT ${escapeHtml(fmtSigned(c.delta_t_recent, 2, '°C'))}</div>
          <div class="nation-gov-line">${escapeHtml(gov.agency || 'National Marine Authority')}</div>
          <div class="gov-links">
            ${u1 ? `<a class="gov-link-btn" href="${escapeHtml(u1)}" target="_blank" rel="noopener noreferrer">Gov Agency ↗</a>` : ''}
            ${u2 && u2 !== u1 ? `<a class="gov-link-btn" href="${escapeHtml(u2)}" target="_blank" rel="noopener noreferrer">Coral Plan ↗</a>` : ''}
          </div>
        </div>`;
    })
    .join('');

  listEl.querySelectorAll('.gov-link-btn').forEach((link) => {
    link.addEventListener('click', (e) => e.stopPropagation());
  });

  listEl.querySelectorAll('.nation-card').forEach((card) => {
    card.addEventListener('click', () => {
      const c = state.countriesData.countries.find((x) => x.id === Number(card.dataset.cid))
        || state.countriesData.countries[Number(card.dataset.cid)];
      if (c) selectCountry(c);
    });
  });
}

function renderBasinCards() {
  const container = document.getElementById('basin-cards');
  const sorted = [...state.meta.basin_summary].sort((a, b) => (b.mean_risk_score ?? -1) - (a.mean_risk_score ?? -1));
  container.innerHTML = sorted
    .map((b) => {
      const isActive = state.activeBasin === b.basin;
      const tier = getRiskTier(b.mean_risk_score);
      const areaKm2 = Number(b.reef_zone_area_km2 ?? b.reef_area_km2 ?? 0);
      return `
        <div class="basin-card ${isActive ? 'active' : ''}" data-basin="${escapeHtml(b.basin)}">
          <div class="basin-top">
            <span class="basin-name">${escapeHtml(b.basin)}</span>
            <span class="tier-badge tier-${tier}">${escapeHtml(b.mean_risk_score != null ? `Score ${Number(b.mean_risk_score).toFixed(1)}` : 'No Data')}</span>
          </div>
          <div class="basin-stats">
            <div class="basin-stat"><span>Reef Zone</span><strong>${escapeHtml(Math.round(areaKm2).toLocaleString())} km²</strong></div>
            <div class="basin-stat"><span>10y Warming</span><strong>${escapeHtml(fmtSigned(b.delta_t_recent, 2, '°C'))}</strong></div>
            <div class="basin-stat"><span>Severe/Crit</span><strong>${escapeHtml(fmtNum(b.severe_or_critical_pct, 0, '%'))}</strong></div>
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
  const satDate = state.rtMeta ? (state.rtMeta.satellite_date || state.rtMeta.satellite_observation_date || '') : '';
  const satTag = satDate ? ` (${satDate})` : '';
  const yr = state.meta.years[state.yearIdx];
  const basePeriod = state.meta.baseline_period || `${state.meta.start_year}-1900`;
  const ersstVer = state.meta.ersst_version || 'ERSSTv6';
  const crwStart = state.meta.dhw_official_start_year ?? 2003;
  const eraStart = state.era5Meta?.start_year ?? 1940;
  const eraEnd = state.era5Meta?.end_year ?? state.meta.end_year;
  const eraKey = state.oceanMode;
  const usingEra5 = !isRt && state.oceanMode !== 'uv' && !!state.era5Meta && !!state.era5Grids[eraKey] &&
    (state.oceanMode === 'solar_cumul' || (yr >= eraStart && yr <= eraEnd));
  const srcTag = usingEra5 ? ' · ERA5 0.5°' : ` · ${ersstVer} 2°`;

  const dSolar = getSolarDate();
  const hhStr = String(dSolar.getUTCHours()).padStart(2, '0');
  const hourlyStamp = (state.rtMeta && Array.isArray(state.rtMeta.hourly_times_utc) && state.rtMeta.hourly_times_utc[dSolar.getUTCHours()])
    ? `${state.rtMeta.hourly_times_utc[dSolar.getUTCHours()].slice(-5)} UTC`
    : `${hhStr}:00 UTC`;

  if (state.oceanMode === 'anom') {
    title.textContent = isRt
      ? `Live 0.25° Satellite SST Anomaly (°C vs 1985–93)${satTag}`
      : `Ocean SST Anomaly (°C vs ${basePeriod})${srcTag}`;
    cbMin.textContent = '-2.5°'; cbMid.textContent = '0°'; cbMax.textContent = '+2.5°';
    cb.style.background = 'linear-gradient(90deg, #003882 0%, #0074b2 20%, #5cb4da 36%, #deedf6 50%, #f2ae66 68%, #e66c44 82%, #c62e48 92%, #8e163a 100%)';
  } else if (state.oceanMode === 'dhw') {
    title.textContent = isRt
      ? `Live 0.25° Peak DHW (5×5 max from NOAA 5 km)${satTag}`
      : (yr >= crwStart
        ? `Annual Peak DHW (°C-weeks)${usingEra5 ? ' · ERA5 0.5°' : ` · ${ersstVer} 2°`}`
        : `Estimated Monthly Thermal Stress Proxy (${ersstVer} 2° · °C-wks)`);
    cbMin.textContent = '0'; cbMid.textContent = '4 (A1) · 8 (A2)'; cbMax.textContent = '16+ DHW';
    cb.style.background = 'linear-gradient(90deg, #daebf5 0%, #348abc 12%, #22a89a 20%, #f6d640 25%, #f59426 38%, #e84226 50%, #b81234 72%, #801056 88%, #4e0e6c 100%)';
  } else if (state.oceanMode === 'abs') {
    title.textContent = isRt
      ? `Live 0.25° Satellite Sea Surface Temperature (°C)${satTag}`
      : `Annual Mean Sea Surface Temperature (°C)${srcTag}`;
    cbMin.textContent = '-2°C'; cbMid.textContent = '15°C'; cbMax.textContent = '31.5°C';
    cb.style.background = 'linear-gradient(90deg, #003882 0%, #0074b2 20%, #36a8c2 40%, #7accb6 58%, #f2c65e 74%, #e66a3e 88%, #ba2240 100%)';
  } else if (state.oceanMode === 'solar') {
    title.textContent = isRt
      ? `Open-Meteo 24h Hourly Forecast (~10° grid, ${hourlyStamp}) · Solar W/m²`
      : (yr < eraStart
        ? `Historical Solar Irradiance unavailable before ${eraStart}`
        : `Annual Mean Surface Solar Irradiance (W/m²) · ERA5 ${eraStart}–${eraEnd}`);
    cbMin.textContent = isRt ? '0 W/m²' : '50 W/m²'; cbMid.textContent = isRt ? '525 W/m²' : '175 W/m²'; cbMax.textContent = isRt ? '1050 W/m²' : '300 W/m²';
    cb.style.background = 'linear-gradient(90deg, #102648 0%, #24568a 14%, #80b8d6 30%, #f6e8a2 48%, #fac24a 68%, #ee7c2c 85%, #c43042 100%)';
  } else if (state.oceanMode === 'solar_cumul') {
    title.textContent = usingEra5
      ? `Accumulated Solar Irradiance (${eraStart}–${eraEnd} · MWh/m² · ERA5 0.25°)`
      : `Accumulated Solar Irradiance (${eraStart}–${eraEnd} · MWh/m²)`;
    cbMin.textContent = usingEra5 ? '60 MWh/m²' : '55 MWh/m²'; cbMid.textContent = usingEra5 ? '142' : '130'; cbMax.textContent = usingEra5 ? '225 MWh/m²' : '205 MWh/m²';
    cb.style.background = 'linear-gradient(90deg, #102648 0%, #24568a 14%, #80b8d6 30%, #f6e8a2 48%, #fac24a 68%, #ee7c2c 85%, #c43042 100%)';
  } else {
    title.textContent = isRt
      ? `Open-Meteo 24h Hourly Forecast (~10° grid, ${hourlyStamp}) · UV Index`
      : 'Historical UV Index Unavailable (Switch to Live Satellite)';
    cbMin.textContent = '0 (Night)'; cbMid.textContent = '6 (High)'; cbMax.textContent = '13+ (Ext.)';
    cb.style.background = 'linear-gradient(90deg, #162c4e 0%, #c2e0f0 10%, #38b286 25%, #f6d64a 45%, #f2862c 64%, #d62c4a 82%, #842ea8 100%)';
  }

  const reefBlock = document.getElementById('reef-legend-block');
  const reefTitle = document.getElementById('reef-legend-title');
  const reefDots = document.getElementById('reef-dot-legend');
  reefBlock.style.opacity = state.reefMode === 'off' ? '0.35' : '1';

  const surveyKey = state.showBleachingSurveys
    ? `<span class="dot-item"><span class="dot-swatch diver-ring" style="background:#e05a2b"></span>Field Survey (% Bleached)</span>`
    : '';
  if (state.reefMode === 'live') {
    reefTitle.textContent = isRt
      ? `Reef Dots: Official NOAA CRW 5 km DHW${satTag}`
      : (yr >= crwStart
        ? `Reef Dots: ${yr} Official NOAA CRW 5 km DHW`
        : `Reef Dots: ${yr} Estimated Monthly Thermal Stress Proxy (${ersstVer} 2°)`);
    reefDots.innerHTML = [
      ['#0d9488', 'No Stress'], ['#d99b06', 'Watch (1–4)'], ['#e05a2b', 'Alert 1 (4–8)'], ['#be123c', 'Alert 2+ (≥8)'], ['#94a3b8', 'No Data'],
    ].map(([c, lbl]) => `<span class="dot-item"><span class="dot-swatch" style="background:${c}"></span>${escapeHtml(lbl)}</span>`).join('') + surveyKey;
  } else {
    reefTitle.textContent = 'Reef Dots: Custom Score (0–100 · Heuristic)';
    reefDots.innerHTML = [
      ['#0d9488', 'Low'], ['#0074b2', 'Moderate'], ['#d97706', 'High'], ['#e05a2b', 'Severe'], ['#be123c', 'Critical'], ['#94a3b8', 'No Data'],
    ].map(([c, lbl]) => `<span class="dot-item"><span class="dot-swatch" style="background:${c}"></span>${escapeHtml(lbl)}</span>`).join('') + surveyKey;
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
