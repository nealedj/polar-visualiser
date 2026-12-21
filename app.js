// === CONSTANTS & CONFIG ===

const POLAR_URL =
  'https://raw.githubusercontent.com/XCSoar/XCSoar/master/src/Polar/PolarStore.cpp';

const byId = id => document.getElementById(id);
const clamp = (value, min, max) => Math.max(min, Math.min(max, value));

// Conversion factors from internal units (km/h, m/s) to display units
const SPEED_UNITS = {
  kts: { label: 'kt',  factor: 1 / 1.852 },
  kmh: { label: 'km/h', factor: 1 },
  mph: { label: 'mph',  factor: 1 / 1.60934 },
};

const SINK_UNITS = {
  kts: { label: 'kt',   factor: 1 / 0.51444 },
  fts: { label: 'ft/min', factor: 60 / 0.3048 },
  ms:  { label: 'm/s',   factor: 1 },
};

// Slider config per sink unit: step, airmass range, MacCready max
const SINK_SLIDER = {
  kts: { step: 0.5,  airmassMin: -10,   airmassMax: 10,   mcMax: 10,   decimals: 1 },
  fts: { step: 100,  airmassMin: -2000,  airmassMax: 2000, mcMax: 2000, decimals: 0 },
  // Ranges must be multiples of step so 0 sits on the slider's step grid
  ms:  { step: 0.2,  airmassMin: -5.6,   airmassMax: 5.6,  mcMax: 5.6,  decimals: 1 },
};

const C = {}; // chart colours resolved from the active theme

// === APPLICATION STATE ===

const state = {
  polars: [],
  selectedIndex: 0,
  ballast_kg: 0,
  airmass_ms: 0,       // m/s, positive = lift
  mc_ms: 0,            // m/s, MacCready setting (positive)
  speedUnit: 'kts',
  sinkUnit: 'kts',
  speedKmh: 70 * 1.852, // persistent selection, independent of display units
  hoverKmh: null,
  curves: [],
  ranges: null,        // cached axis ranges
  canvasW: 0,
  canvasH: 0,
  // comparison mode
  compareMode: false,
  compareIndex: 0,
  compareBallast_kg: 0,
};

// === UNIT CONVERSION ===

function convertSpeed(v_kmh, unit) {
  return v_kmh * SPEED_UNITS[unit].factor;
}

// Signed vertical rate: negative = sink, positive = lift/climb
function convertRate(w_ms, unit) {
  return w_ms * SINK_UNITS[unit].factor;
}

function speedLabel() { return SPEED_UNITS[state.speedUnit].label; }
function sinkLabel()  { return SINK_UNITS[state.sinkUnit].label; }

function msToSinkDisp(ms) { return ms * SINK_UNITS[state.sinkUnit].factor; }
function sinkDispToMs(val) { return val / SINK_UNITS[state.sinkUnit].factor; }

// === DATA FETCHING & PARSING ===

const POLAR_CACHE_KEY = 'polarStore.v1';
const POLAR_CACHE_TTL = 7 * 24 * 3600 * 1000; // 1 week

function readPolarCache(maxAge) {
  try {
    const raw = localStorage.getItem(POLAR_CACHE_KEY);
    if (!raw) return null;
    const { ts, polars } = JSON.parse(raw);
    if (!Array.isArray(polars) || polars.length === 0) return null;
    if (maxAge !== Infinity && Date.now() - ts > maxAge) return null;
    return polars;
  } catch {
    return null;
  }
}

function writePolarCache(polars) {
  try {
    localStorage.setItem(POLAR_CACHE_KEY, JSON.stringify({ ts: Date.now(), polars }));
  } catch { /* storage full or unavailable — cache is best-effort */ }
}

async function fetchPolars() {
  const resp = await fetch(POLAR_URL);
  if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
  const text = await resp.text();
  return parsePolars(text);
}

// Fresh cache → instant load. Otherwise fetch and cache; if the fetch
// fails, fall back to a stale cache rather than showing an error.
async function loadPolars() {
  const fresh = readPolarCache(POLAR_CACHE_TTL);
  if (fresh) return fresh;
  try {
    const polars = await fetchPolars();
    if (polars.length > 0) writePolarCache(polars);
    return polars;
  } catch (err) {
    const stale = readPolarCache(Infinity);
    if (stale) {
      console.warn('Using stale polar cache:', err);
      return stale;
    }
    throw err;
  }
}

function parsePolars(cpp) {
  const results = [];

  // Match each { "Name" [optional /* comment */], num x12 }
  const BLOCK_RE =
    /\{\s*"([^"]+)"\s*(?:\/\*[^*]*\*+(?:[^/*][^*]*\*+)*\/)?\s*,([^}]+)\}/g;

  let m;
  while ((m = BLOCK_RE.exec(cpp)) !== null) {
    const name = m[1].trim();
    const nums = m[2].match(/-?[\d]+\.?[\d]*/g);
    if (!nums || nums.length < 12) continue;

    // Struct order: reference_mass, max_ballast, v1,w1,v2,w2,v3,w3,
    //               wing_area, v_no_ms (m/s, 0=unknown), contest_handicap, empty_mass
    const [reference_mass, max_ballast, v1, w1, v2, w2, v3, w3,
           wing_area, v_no_ms, contest_handicap, empty_mass]
      = nums.map(Number);

    // Sanity: speeds positive, sink negative
    if (v1 <= 0 || v2 <= 0 || v3 <= 0) continue;
    if (w1 >= 0 || w2 >= 0 || w3 >= 0) continue;

    // v_no is stored in m/s; convert to km/h for the chart upper bound.
    // If unknown (0), extend 50% beyond the last measured point.
    const v_max_kmh = v_no_ms > 0 ? v_no_ms * 3.6 : v3 * 1.5;

    results.push({ name, reference_mass, max_ballast, v1, w1, v2, w2, v3, w3,
                   wing_area, v_max_kmh });
  }

  results.sort((a, b) => a.name.localeCompare(b.name));

  const seen = new Set();
  return results.filter(p => {
    if (seen.has(p.name)) return false;
    seen.add(p.name);
    return true;
  });
}

// === POLAR MATH ===

// Fit quadratic w = a*v^2 + b*v + c through 3 points using Cramer's rule.
// For real polars a < 0 (parabola opens downward — sink worsens at both speed extremes).
function fitPolar(entry) {
  const { v1, w1, v2, w2, v3, w3 } = entry;

  function det3(M) {
    return (
      M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
      M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    );
  }

  function replaceCol(rows, col, vec) {
    return rows.map((row, i) => row.map((v, j) => j === col ? vec[i] : v));
  }

  const A = [
    [v1 * v1, v1, 1],
    [v2 * v2, v2, 1],
    [v3 * v3, v3, 1],
  ];
  const rhs = [w1, w2, w3];
  const detA = det3(A);
  if (Math.abs(detA) < 1e-12) return null;

  const a = det3(replaceCol(A, 0, rhs)) / detA;
  const b = det3(replaceCol(A, 1, rhs)) / detA;
  const c = det3(replaceCol(A, 2, rhs)) / detA;

  if (a >= 0) return null;
  return { a, b, c };
}

// Scale polar coefficients for added ballast (wing-loading scaling).
// Both axes scale by k = sqrt((ref_mass + ballast) / ref_mass):
//   a_new = a/k,  b_new = b,  c_new = c*k
function applyBallast(coeffs, ref_mass, ballast_kg) {
  if (ballast_kg <= 0 || !ref_mass) return coeffs;
  const k = Math.sqrt((ref_mass + ballast_kg) / ref_mass);
  return { a: coeffs.a / k, b: coeffs.b, c: coeffs.c * k };
}

// Estimate stall speed in km/h from wing loading, with a fallback based on v1.
// CLmax ≈ 2.0 matches published stall speeds for typical competition gliders.
function computeStallSpeed(entry, ballast_kg) {
  const g = 9.81, rho = 1.225, CLmax = 2.0;
  const mass = entry.reference_mass + ballast_kg;
  if (entry.wing_area > 0) {
    return Math.sqrt(2 * mass * g / (rho * entry.wing_area * CLmax)) * 3.6;
  }
  // No wing area recorded: ~48% of first measured speed, scaled for mass
  const k = Math.sqrt(mass / entry.reference_mass);
  return entry.v1 * 0.48 * k;
}

function polarSink(coeffs, v_kmh) {
  return coeffs.a * v_kmh * v_kmh + coeffs.b * v_kmh + coeffs.c;
}

// MacCready optimal speed: tangent from (v=0, w=mc_ms) to the shifted polar.
// v_opt = sqrt((c + airmass_ms - mc_ms) / a)
function computeMcOptimal(coeffs, mc_ms, airmass_ms) {
  const discriminant = (coeffs.c + airmass_ms - mc_ms) / coeffs.a;
  if (discriminant <= 0) return null;

  // Never draw STF below min-sink speed — clamp to the vertex of the parabola
  const v_opt = Math.max(Math.sqrt(discriminant), minSinkSpeed(coeffs));
  const w_opt = polarSink(coeffs, v_opt) + airmass_ms;

  return { v_opt, w_opt };
}

// Min-sink speed: vertex of parabola at dw/dv = 0 → v = -b/(2a)
function minSinkSpeed(coeffs) {
  return -coeffs.b / (2 * coeffs.a);
}

// === CHART GEOMETRY ===
// X axis = speed (left → right, increasing)
// Y axis = vertical rate (bottom → top, negative sink below 0, positive lift above 0)

function chartArea() {
  const left = state.sinkUnit === 'fts' ? 54 : 40;
  return { left, right: state.canvasW - 20, top: 35, bottom: state.canvasH - 32 };
}

function makeCurve(index, ballast, secondary) {
  const entry = state.polars[index];
  const coeffs = applyBallast(fitPolar(entry), entry.reference_mass, ballast);
  const stall = computeStallSpeed(entry, ballast);
  const curve = { entry, coeffs, stall, secondary, color: secondary ? C.compare : C.polar };
  const optimum = computeMcOptimal(coeffs, state.mc_ms, state.airmass_ms);
  curve.optimum = optimum && onCurve(curve, optimum.v_opt) ? optimum : null;
  // Cross-country speed is where the MacCready line meets the zero-rate axis.
  if (curve.optimum && state.mc_ms > 0 && optimum.w_opt < state.mc_ms) {
    curve.xc = state.mc_ms * optimum.v_opt / (state.mc_ms - optimum.w_opt);
  }
  return curve;
}

function onCurve(curve, v) {
  return v >= curve.stall && v <= curve.entry.v_max_kmh;
}

function computeRanges(curves) {
  const v_max_kmh = Math.max(...curves.map(c => c.entry.v_max_kmh));
  const slowest = Math.min(...curves.map(c => c.stall));
  // The endpoints and vertex bound each quadratic exactly. Include the
  // zero line in strong lift so a rising polar is still visible in full.
  const rates = curves.flatMap(({ coeffs, stall, entry }) => {
    const max = entry.v_max_kmh;
    return [stall, clamp(minSinkSpeed(coeffs), stall, max), max]
      .map(v => msToSinkDisp(polarSink(coeffs, v) + state.airmass_ms));
  });
  const w_min_disp = Math.min(0, ...rates) * 1.15;
  return {
    v_min_kmh: 0, v_max_kmh, slowest,
    v_min_disp: 0, v_max_disp: convertSpeed(v_max_kmh, state.speedUnit),
    w_min_disp, w_max_disp: Math.max(-w_min_disp * 0.15, Math.max(...rates) * 1.15),
  };
}

// Speed → canvas X
function toCanvasX(speedDisp, ranges) {
  const { left, right } = chartArea();
  return left + (speedDisp - ranges.v_min_disp) /
    (ranges.v_max_disp - ranges.v_min_disp) * (right - left);
}

// Signed vertical rate → canvas Y (positive rate = up = lower pixel Y)
function toCanvasY(rateDisp, ranges) {
  const { top, bottom } = chartArea();
  return bottom - (rateDisp - ranges.w_min_disp) /
    (ranges.w_max_disp - ranges.w_min_disp) * (bottom - top);
}

// Canvas X → speed in display units
function fromCanvasX(px, ranges) {
  const { left, right } = chartArea();
  return ranges.v_min_disp + (px - left) /
    (right - left) * (ranges.v_max_disp - ranges.v_min_disp);
}

// === CANVAS SETUP ===

const canvas = document.getElementById('polar-canvas');
const ctx = canvas.getContext('2d');

function resizeCanvas() {
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.parentElement.getBoundingClientRect();
  state.canvasW = rect.width;
  state.canvasH = rect.height;
  canvas.width  = rect.width  * dpr;
  canvas.height = rect.height * dpr;

  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
}

function resolveColours() {
  const s = getComputedStyle(document.documentElement);
  for (const [key, token] of Object.entries({
    polar: 'primary', compare: 'secondary', surface: 'surface', text: 'text',
    zeroline: 'zero', grid: 'grid', axis: 'muted', mc: 'mc', minsink: 'min', stall: 'stall',
  })) C[key] = s.getPropertyValue('--' + token).trim();
}

// === DRAWING ===

function niceTickInterval(range, targetTicks) {
  const rough = range / targetTicks;
  const mag = Math.pow(10, Math.floor(Math.log10(Math.abs(rough))));
  const normalised = rough / mag;
  let nice;
  if (normalised < 1.5)      nice = 1;
  else if (normalised < 3.5) nice = 2;
  else if (normalised < 7.5) nice = 5;
  else                       nice = 10;
  return nice * mag;
}

function drawGrid(ranges) {
  const { left, right, top, bottom } = chartArea();
  ctx.save();
  ctx.font = '12px -apple-system, BlinkMacSystemFont, sans-serif';

  // --- Vertical grid lines: speed ticks ---
  const speedTick = niceTickInterval(ranges.v_max_disp - ranges.v_min_disp, Math.min(10, (right - left) / 52));
  const speedStart = Math.ceil(ranges.v_min_disp / speedTick) * speedTick;

  ctx.strokeStyle = C.grid;
  ctx.lineWidth = 1;
  ctx.setLineDash([3, 4]);
  ctx.fillStyle = C.axis;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';

  for (let v = speedStart; v <= ranges.v_max_disp + speedTick * 0.01; v += speedTick) {
    const px = toCanvasX(v, ranges);
    if (px < left - 1 || px > right + 1) continue;
    ctx.beginPath();
    ctx.moveTo(px, top);
    ctx.lineTo(px, bottom);
    ctx.stroke();
    ctx.fillText(v.toFixed(speedTick < 1 ? 1 : 0), px, bottom + 4);
  }

  // --- Horizontal grid lines: rate ticks ---
  const rateRange = ranges.w_max_disp - ranges.w_min_disp;
  const rateTick  = niceTickInterval(rateRange, Math.min(8, (bottom - top) / 34));
  const rateStart = Math.ceil(ranges.w_min_disp / rateTick) * rateTick;

  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';

  for (let w = rateStart; w <= ranges.w_max_disp + rateTick * 0.01; w += rateTick) {
    if (Math.abs(w) < rateTick * 0.01) continue; // skip 0 — drawn separately
    const py = toCanvasY(w, ranges);
    if (py < top - 1 || py > bottom + 1) continue;
    ctx.strokeStyle = C.grid;
    ctx.setLineDash([3, 4]);
    ctx.beginPath();
    ctx.moveTo(left, py);
    ctx.lineTo(right, py);
    ctx.stroke();
    ctx.fillText(w.toFixed(rateTick < 0.1 ? 2 : rateTick < 1 ? 1 : 0), left - 6, py);
  }

  ctx.restore();
}

function drawAxes(ranges) {
  const { left, right, top, bottom } = chartArea();
  ctx.save();
  ctx.setLineDash([]);
  ctx.fillStyle = C.axis;
  ctx.font = '12px -apple-system, BlinkMacSystemFont, sans-serif';

  // Border axes
  ctx.strokeStyle = C.axis;
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(left, top);
  ctx.lineTo(left, bottom);
  ctx.lineTo(right, bottom);
  ctx.stroke();

  // Zero-rate line — prominent horizontal line at w=0
  const py0 = toCanvasY(0, ranges);
  if (py0 >= top && py0 <= bottom) {
    ctx.strokeStyle = C.zeroline;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([]);
    ctx.beginPath();
    ctx.moveTo(left, py0);
    ctx.lineTo(right, py0);
    ctx.stroke();
    // "0" label
    ctx.fillStyle = C.zeroline;
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    ctx.fillText('0', left - 6, py0);
  }


  ctx.font = '600 12px -apple-system, BlinkMacSystemFont, sans-serif';
  ctx.fillStyle = C.axis;
  ctx.textAlign = 'left';
  ctx.textBaseline = 'middle';
  ctx.fillText(`Climb / sink (${sinkLabel()})`, 14, 14);
  ctx.textAlign = 'right';
  ctx.fillText(`Speed (${speedLabel()})`, state.canvasW - 14, 14);
  ctx.restore();
}

function drawPolarCurve(ranges, coeffs, color, stallKmh, curveVmax) {
  const { left, right, top, bottom } = chartArea();

  ctx.save();
  ctx.beginPath();
  ctx.rect(left, top, right - left, bottom - top);
  ctx.clip();

  ctx.beginPath();
  ctx.strokeStyle = color;
  ctx.lineWidth = 2.5;
  ctx.setLineDash([]);
  ctx.lineJoin = 'round';

  // Start curve at estimated stall speed — leave a gap to the left axis
  const v_start = Math.max(stallKmh, ranges.v_min_kmh);
  const steps = 300;
  const dv = (curveVmax - v_start) / steps;
  let started = false;

  for (let i = 0; i <= steps; i++) {
    const v_kmh = v_start + i * dv;
    const w_ms  = polarSink(coeffs, v_kmh) + state.airmass_ms;

    const px = toCanvasX(convertSpeed(v_kmh, state.speedUnit), ranges);
    const py = toCanvasY(convertRate(w_ms,   state.sinkUnit),  ranges);

    if (!started) { ctx.moveTo(px, py); started = true; }
    else ctx.lineTo(px, py);
  }
  ctx.stroke();

  ctx.restore();
}

// Best glide ratio in still air: tangent from origin → v = sqrt(c/a)
function bestGlideRatio(coeffs) {
  const disc = coeffs.c / coeffs.a;
  if (disc <= 0) return null;
  const v_kmh = Math.sqrt(disc);
  const w_ms = polarSink(coeffs, v_kmh);
  if (w_ms >= -1e-9) return null;
  return (v_kmh / 3.6) / Math.abs(w_ms);
}

function speedText(kmh, digits = 1) {
  return convertSpeed(kmh, state.speedUnit).toFixed(digits) + ' ' + speedLabel();
}

function xAt(kmh) {
  return toCanvasX(convertSpeed(kmh, state.speedUnit), state.ranges);
}

function yAt(ms) {
  return toCanvasY(msToSinkDisp(ms), state.ranges);
}

function showGuide(x, y, color) {
  ctx.save();
  ctx.strokeStyle = color;
  ctx.globalAlpha = 0.55;
  ctx.setLineDash([3, 4]);
  ctx.beginPath();
  ctx.moveTo(x, y);
  ctx.lineTo(x, chartArea().bottom);
  ctx.stroke();
  ctx.restore();
}

// Labels stay in the aircraft controls on small screens. A circle and a
// square identify the aircraft even where their tangent lines coincide.
function drawTangent(curve) {
  const { optimum, color, secondary } = curve;
  if (!optimum) return;
  const { v_opt, w_opt } = optimum;
  const { left, top, right, bottom } = chartArea();
  const slope = (w_opt - state.mc_ms) / v_opt;
  const ink = state.compareMode ? color : C.mc;
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, top, right - left, bottom - top);
  ctx.clip();
  ctx.setLineDash([6, 5]);
  ctx.strokeStyle = ink;
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(left, yAt(state.mc_ms));
  ctx.lineTo(right, yAt(state.mc_ms + slope * state.ranges.v_max_kmh));
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle = ink;
  const x = xAt(v_opt), y = yAt(w_opt);
  ctx.beginPath();
  if (secondary) ctx.rect(x - 4, y - 4, 8, 8);
  else ctx.arc(x, y, 4.5, 0, 2 * Math.PI);
  ctx.fill();
  if (state.canvasW >= 720 && state.canvasH >= 350) {
    ctx.font = 'bold 12px sans-serif';
    const label = (state.mc_ms ? 'STF ' : 'Best glide ') + speedText(v_opt);
    const width = ctx.measureText(label).width;
    const lx = clamp(secondary ? x - width - 9 : x + 9, left + 2, right - width - 2);
    ctx.fillText(label, lx, clamp(y + (secondary ? 19 : -10), top + 13, bottom - 3));
  }
  if (curve.xc) {
    ctx.translate(xAt(curve.xc), yAt(0));
    ctx.rotate(Math.PI / 4);
    ctx.fillRect(-4, -4, 8, 8);
  }
  ctx.restore();
}

function drawSingleGuides(curve) {
  const { coeffs, stall } = curve;
  showGuide(xAt(stall), chartArea().top, C.stall);
  const v = minSinkSpeed(coeffs);
  if (!onCurve(curve, v)) return;
  const x = xAt(v), y = yAt(polarSink(coeffs, v) + state.airmass_ms);
  showGuide(x, y, C.minsink);
  ctx.save();
  ctx.beginPath();
  ctx.arc(x, y, 4, 0, 2 * Math.PI);
  ctx.strokeStyle = C.minsink;
  ctx.lineWidth = 2;
  ctx.stroke();
  ctx.restore();
}

function readingAt(curve, kmh) {
  if (!onCurve(curve, kmh)) return null;
  const rate = polarSink(curve.coeffs, kmh) + state.airmass_ms;
  const ratio = rate < -0.01 ? (kmh / 3.6 / -rate).toFixed(1) : '—';
  return { rate, ratio };
}

function drawSelection(kmh, readings) {
  const { left, top, right, bottom } = chartArea();
  const x = xAt(kmh);
  ctx.save();
  ctx.strokeStyle = C.text;
  ctx.setLineDash([4, 4]);
  ctx.lineWidth = 1.25;
  ctx.beginPath();
  ctx.moveTo(x, top);
  ctx.lineTo(x, bottom);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.lineWidth = 2;
  ctx.fillStyle = C.surface;
  for (const reading of readings) {
    if (!reading) continue;
    ctx.beginPath();
    ctx.arc(x, yAt(reading.rate), 5, 0, 2 * Math.PI);
    ctx.fill();
    ctx.stroke();
  }
  // Put the badge on the end of the guide furthest from the readings.
  const nearBottom = readings.some(r => r && yAt(r.rate) > bottom - 40);
  const y = nearBottom ? top + 3 : bottom - 26;
  const label = selectedSpeedText(kmh);
  ctx.font = 'bold 12px sans-serif';
  const width = ctx.measureText(label).width + 16;
  const bx = clamp(x - width / 2, left, right - width);
  ctx.fillStyle = C.text;
  ctx.beginPath();
  if (ctx.roundRect) ctx.roundRect(bx, y, width, 23, 6);
  else ctx.rect(bx, y, width, 23);
  ctx.fill();
  ctx.fillStyle = C.surface;
  ctx.textBaseline = 'middle';
  ctx.textAlign = 'center';
  ctx.fillText(label, bx + width / 2, y + 12);
  ctx.restore();
}

function selectedSpeedText(kmh) {
  return speedText(kmh).replace(/\.0 /, ' ');
}

function updateReadout(kmh, readings) {
  byId('speed').textContent = selectedSpeedText(kmh);
  byId('speed-down').disabled = state.speedKmh <= state.ranges.slowest;
  byId('speed-up').disabled = state.speedKmh >= state.ranges.v_max_kmh;
  readings.forEach((reading, i) => {
    const row = byId(i ? 'secondary-row' : 'primary-row');
    const rate = row.cells[1], ratio = row.cells[2];
    rate.classList.toggle('outside', !reading);
    if (reading) {
      const value = msToSinkDisp(reading.rate);
      rate.textContent = (value > 0 ? '+' : '') + value.toFixed(state.sinkUnit === 'fts' ? 0 : 2) + ' ' + sinkLabel();
      ratio.textContent = reading.ratio;
    } else {
      rate.textContent = 'Outside curve';
      ratio.textContent = '—';
    }
  });
}

function redraw() {
  if (!state.ranges) return;
  const kmh = state.hoverKmh ?? state.speedKmh;
  const readings = state.curves.map(c => readingAt(c, kmh));
  updateReadout(kmh, readings);
  if (state.canvasW < 120 || state.canvasH < 100) return;
  ctx.clearRect(0, 0, state.canvasW, state.canvasH);
  drawGrid(state.ranges);
  drawAxes(state.ranges);
  for (const c of state.curves) {
    drawPolarCurve(state.ranges, c.coeffs, c.color, c.stall, c.entry.v_max_kmh);
    drawTangent(c);
  }
  if (!state.compareMode) drawSingleGuides(state.curves[0]);
  drawSelection(kmh, readings);
}

// Track a speed, never a cached sink value. A change of aircraft, ballast,
// air mass or display unit always recomputes both rows from that speed.
function selectSpeed(kmh) {
  state.hoverKmh = null;
  state.speedKmh = clamp(kmh, state.ranges.slowest, state.ranges.v_max_kmh);
  redraw();
  scheduleHashUpdate();
}

function stepSpeed(direction) {
  selectSpeed(state.speedKmh + direction / SPEED_UNITS[state.speedUnit].factor);
}

function initChart() {
  byId('speed-down').addEventListener('click', () => stepSpeed(-1));
  byId('speed-up').addEventListener('click', () => stepSpeed(1));

  function locate(event, drag) {
    const x = event.clientX - canvas.getBoundingClientRect().left;
    const displaySpeed = fromCanvasX(x, state.ranges);
    // Touch snaps to whole units. Mouse hover retains sub-unit precision.
    const kmh = (drag ? Math.round(displaySpeed) : displaySpeed) / SPEED_UNITS[state.speedUnit].factor;
    if (drag) selectSpeed(kmh);
    else {
      state.hoverKmh = clamp(kmh, state.ranges.slowest, state.ranges.v_max_kmh);
      redraw();
    }
  }

  canvas.addEventListener('pointerdown', event => {
    if (!event.isPrimary || event.button !== 0) return;
    canvas.setPointerCapture(event.pointerId);
    locate(event, true);
  });
  canvas.addEventListener('pointermove', event => {
    if (!event.isPrimary) return;
    if (canvas.hasPointerCapture(event.pointerId)) locate(event, true);
    else if (event.pointerType === 'mouse') locate(event, false);
  });
  canvas.addEventListener('pointerleave', () => {
    if (state.hoverKmh != null) {
      state.hoverKmh = null;
      redraw();
    }
  });
}

// === AIRCRAFT AND UNIT SHEETS ===
function searchKey(text) {
  return text.toLowerCase().replace(/[\s\u2010-\u2015-]/g, '');
}

function gliderIndexByName(name) {
  // Preserve an exact match in old shared URLs before relaxing separators.
  const exact = state.polars.findIndex(p => p.name === name);
  if (exact >= 0) return exact;
  const key = searchKey(name);
  return state.polars.findIndex(p => searchKey(p.name) === key);
}

function initPicker() {
  const dialog = byId('picker');
  const input = byId('search');
  const results = byId('results');
  let secondary = false;
  let options = [];

  function choose(index) {
    if (secondary) {
      if (state.compareIndex !== index) state.compareBallast_kg = 0;
      state.compareIndex = index;
      state.compareMode = true;
    } else {
      if (state.selectedIndex !== index) state.ballast_kg = 0;
      state.selectedIndex = index;
    }
    dialog.close();
    refresh();
  }

  function render() {
    const key = searchKey(input.value);
    const current = secondary ? state.compareIndex : state.selectedIndex;
    const fragment = document.createDocumentFragment();
    options = [];
    state.polars.forEach((entry, index) => {
      if (!searchKey(entry.name).includes(key)) return;
      const button = document.createElement('button');
      button.textContent = entry.name;
      if (index === current && (!secondary || state.compareMode)) button.setAttribute('aria-current', 'true');
      button.addEventListener('click', () => choose(index));
      options.push(button);
      fragment.append(button);
    });
    results.replaceChildren(fragment);
    results.scrollTop = 0;
    byId('no-match').hidden = options.length !== 0;
  }

  function open(compare) {
    closeEditor();
    secondary = compare;
    byId('picker-title').textContent = compare ? 'Compare with' : 'Choose glider';
    input.value = '';
    render();
    dialog.showModal();
    // On phones allow browsing before the virtual keyboard takes up space.
    if (window.matchMedia('(pointer: fine)').matches) input.focus();
    results.querySelector('[aria-current]')?.scrollIntoView({ block: 'center' });
  }

  input.addEventListener('input', render);
  input.addEventListener('keydown', e => {
    if (e.isComposing) return;
    if (e.key === 'Enter' && input.value.trim()) {
      e.preventDefault();
      const exact = options.find(b => searchKey(b.textContent) === searchKey(input.value));
      (exact || options[0])?.click();
    } else if (e.key === 'ArrowDown') {
      e.preventDefault();
      options[0]?.focus();
    }
  });
  results.addEventListener('keydown', e => {
    if (!['ArrowDown', 'ArrowUp'].includes(e.key)) return;
    e.preventDefault();
    const next = options.indexOf(e.target) + (e.key === 'ArrowDown' ? 1 : -1);
    if (next < 0) input.focus();
    else options[next]?.focus();
  });

  byId('primary').addEventListener('click', () => open(false));
  byId('secondary').addEventListener('click', () => open(true));
  byId('compare-toggle').addEventListener('click', () => {
    if (!state.compareMode) return open(true);
    closeEditor();
    state.compareMode = false;
    refresh();
  });
}

function initUnits() {
  byId('units').addEventListener('click', () => {
    closeEditor();
    byId('unit-sheet').showModal();
  });
  for (const radio of document.querySelectorAll('input[type="radio"]')) {
    const key = radio.name === 'speed-unit' ? 'speedUnit' : 'sinkUnit';
    radio.checked = radio.value === state[key];
    radio.addEventListener('change', () => {
      if (!radio.checked) return;
      state[key] = radio.value;
      refresh();
    });
  }
  for (const dialog of document.querySelectorAll('dialog')) {
    dialog.addEventListener('click', e => {
      if (e.target !== dialog) return;
      const r = dialog.getBoundingClientRect();
      if (e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom) {
        dialog.close();
      }
    });
  }
}

// === FLIGHT SETTINGS ===
// Each range lives in just one place. Narrow screens expand one editor
// in the bottom row while desktop shows the same sliders side by side.
const adjustments = [];
const adjustmentBar = byId('adjustments');

function closeEditor(restoreFocus = false) {
  adjustmentBar.classList.remove('editing');
  for (const { root, summary } of adjustments) {
    if (!root.classList.contains('open')) continue;
    root.classList.remove('open');
    summary.setAttribute('aria-expanded', 'false');
    if (restoreFocus) summary.focus();
  }
}

function addAdjustment(id, key, name, aircraft = null) {
  const root = byId('adjustment').content.firstElementChild.cloneNode(true);
  const summary = root.querySelector('.summary');
  const editor = root.querySelector('.editor');
  const slider = root.querySelector('input');
  const label = root.querySelector('label');
  const [minus, plus] = root.querySelectorAll('.step');
  if (aircraft !== null) root.classList.add(aircraft ? 'second' : 'first');
  slider.id = id + '-slider';
  label.htmlFor = slider.id;
  editor.id = id + '-editor';
  summary.setAttribute('aria-controls', editor.id);
  summary.addEventListener('click', () => {
    adjustmentBar.classList.add('editing');
    root.classList.add('open');
    summary.setAttribute('aria-expanded', 'true');
    slider.focus({ preventScroll: true });
  });
  root.querySelector('.done').addEventListener('click', () => closeEditor(true));

  function applyValue() {
    const value = slider.valueAsNumber;
    state[key] = aircraft === null ? sinkDispToMs(value) : value;
    refresh();
  }
  slider.addEventListener('input', applyValue);
  minus.addEventListener('click', () => { slider.stepDown(); applyValue(); });
  plus.addEventListener('click', () => { slider.stepUp(); applyValue(); });
  adjustmentBar.append(root);

  function update() {
    const isRate = aircraft === null;
    const entry = state.curves[aircraft]?.entry;
    root.hidden = !isRate && !entry?.max_ballast;
    if (root.hidden) return;
    const air = id === 'airmass';
    const cfg = SINK_SLIDER[state.sinkUnit];
    const unit = isRate ? sinkLabel() : 'kg';
    const display = isRate ? msToSinkDisp(state[key]) : state[key];
    // A rate selected in ft/min can exceed the usual scale in kt or m/s.
    // Keep it reachable until the pilot returns to the standard range.
    const step = isRate ? cfg.step : 1;
    const extent = Math.ceil(Math.abs(display) / step - 1e-6) * step;
    slider.min = air ? Math.min(cfg.airmassMin, -extent) : 0;
    slider.max = isRate ? Math.max(air ? cfg.airmassMax : cfg.mcMax, extent) : entry.max_ballast;
    slider.step = step;
    slider.value = display;
    // Switching units moves the thumb to the nearest tick, without
    // changing the actual air mass or MacCready setting.
    const decimals = isRate ? cfg.decimals : 0;
    const value = (air && display > 0 ? '+' : '') + display.toFixed(decimals) + ' ' + unit;
    const fullName = isRate ? name : entry.name + ' ballast';
    root.querySelector('.caption').textContent = name;
    root.querySelector('strong').textContent = value;
    summary.setAttribute('aria-label', fullName + ' ' + value);
    summary.title = fullName;
    const hint = isRate ? (air ? ' (+ lift)' : '') : ' / ' + entry.max_ballast + ' kg';
    label.textContent = fullName + ' ' + value + hint;
    slider.setAttribute('aria-valuetext', value);
    minus.setAttribute('aria-label', 'Decrease ' + fullName);
    plus.setAttribute('aria-label', 'Increase ' + fullName);
    minus.disabled = slider.valueAsNumber <= Number(slider.min);
    plus.disabled = slider.valueAsNumber >= Number(slider.max);
  }
  adjustments.push({ root, summary, update });
}

function initAdjustments() {
  addAdjustment('airmass', 'airmass_ms', 'Air mass');
  addAdjustment('mc', 'mc_ms', 'MacCready');
  addAdjustment('ballast', 'ballast_kg', 'Ballast', 0);
  addAdjustment('compare-ballast', 'compareBallast_kg', 'Ballast', 1);
  adjustmentBar.addEventListener('keydown', e => {
    if (e.key === 'Escape') closeEditor(true);
  });
  window.matchMedia('(min-width: 1100px) and (min-height: 541px)')
    .addEventListener('change', () => closeEditor());
}

function updateAircraft(curve) {
  const { entry, secondary, optimum, coeffs, stall } = curve;
  const id = secondary ? 'secondary' : 'primary';
  const button = byId(id);
  const row = byId(id + '-row');
  button.querySelector('.name').textContent = entry.name;
  row.querySelector('.name').textContent = entry.name;
  row.title = entry.name;
  const [speed, detail] = button.querySelectorAll('.metric');
  function metric(row, label, value) {
    const strong = document.createElement('strong');
    strong.textContent = value;
    row.replaceChildren(label, strong);
  }
  metric(speed, state.mc_ms ? 'Speed to fly' : 'Best glide', optimum ? speedText(optimum.v_opt) : '—');
  const ld = bestGlideRatio(coeffs);
  if (state.mc_ms) {
    metric(detail, 'XC speed', curve.xc ? speedText(curve.xc) : '—');
  } else {
    metric(detail, state.airmass_ms ? 'Still-air L/D' : 'Best L/D', ld ? ld.toFixed(1) : '—');
  }
  button.title = entry.name + (ld ? ' · Best L/D ' + ld.toFixed(1) : '');
  if (!secondary) {
    const v = minSinkSpeed(coeffs);
    byId('min-sink').textContent = onCurve(curve, v) ? speedText(v) : '—';
    byId('stall').textContent = speedText(stall, 0);
  }
}

function refresh(save = true) {
  state.hoverKmh = null;
  state.curves = [makeCurve(state.selectedIndex, state.ballast_kg, false)];
  if (state.compareMode) state.curves.push(makeCurve(state.compareIndex, state.compareBallast_kg, true));
  state.ranges = computeRanges(state.curves);
  state.speedKmh = clamp(state.speedKmh, state.ranges.slowest, state.ranges.v_max_kmh);
  byId('compare-toggle').textContent = state.compareMode ? 'End compare' : 'Compare';
  byId('secondary').hidden = byId('secondary-row').hidden = !state.compareMode;
  byId('single-details').hidden = state.compareMode;
  state.curves.forEach(updateAircraft);
  adjustments.forEach(a => a.update());
  redraw();
  if (save) scheduleHashUpdate();
}

// === URL STATE ===
// The full configuration lives in the hash so any view can be shared as a
// link, e.g. #g=Discus&su=kts&zu=ms&mc=1.5&b=50&cmp=1&cg=LS-4

function applyHashState() {
  const params = new URLSearchParams(location.hash.slice(1));

  const su = params.get('su');
  if (Object.hasOwn(SPEED_UNITS, su)) state.speedUnit = su;
  const zu = params.get('zu');
  if (Object.hasOwn(SINK_UNITS, zu)) state.sinkUnit = zu;

  const v = parseFloat(params.get('v'));
  if (Number.isFinite(v)) state.speedKmh = v;

  const g = params.get('g');
  if (g) {
    const idx = gliderIndexByName(g);
    if (idx >= 0) state.selectedIndex = idx;
  }

  // Links store rates in m/s regardless of which unit was used to set them.
  const maxRate = Math.max(...Object.entries(SINK_SLIDER).map(
    ([unit, cfg]) => cfg.airmassMax / SINK_UNITS[unit].factor));
  const am = parseFloat(params.get('am'));
  if (Number.isFinite(am)) state.airmass_ms = clamp(am, -maxRate, maxRate);
  const mc = parseFloat(params.get('mc'));
  if (Number.isFinite(mc)) state.mc_ms = clamp(mc, 0, maxRate);

  const b = parseInt(params.get('b'), 10);
  if (Number.isFinite(b)) {
    const max = state.polars[state.selectedIndex].max_ballast || 0;
    state.ballast_kg = Math.max(0, Math.min(max, b));
  }

  if (params.get('cmp') === '1') {
    state.compareMode = true;
    const cg = params.get('cg');
    if (cg) {
      const idx = gliderIndexByName(cg);
      if (idx >= 0) state.compareIndex = idx;
    }
    const cb = parseInt(params.get('cb'), 10);
    if (Number.isFinite(cb)) {
      const max = state.polars[state.compareIndex].max_ballast || 0;
      state.compareBallast_kg = Math.max(0, Math.min(max, cb));
    }
  }
}

function updateHash() {
  const p = new URLSearchParams();
  p.set('g', state.polars[state.selectedIndex].name);
  p.set('v', state.speedKmh.toFixed(5)); // km/h in every unit system
  p.set('su', state.speedUnit);
  p.set('zu', state.sinkUnit);
  if (state.airmass_ms !== 0) p.set('am', state.airmass_ms.toFixed(7));
  if (state.mc_ms > 0)        p.set('mc', state.mc_ms.toFixed(7));
  if (state.ballast_kg > 0)   p.set('b', String(state.ballast_kg));
  if (state.compareMode) {
    p.set('cmp', '1');
    p.set('cg', state.polars[state.compareIndex].name);
    if (state.compareBallast_kg > 0) p.set('cb', String(state.compareBallast_kg));
  }
  history.replaceState(null, '', '#' + p.toString());
}

// === INITIALISATION ===

function debounce(fn, ms) {
  let timer;
  return (...args) => { clearTimeout(timer); timer = setTimeout(() => fn(...args), ms); };
}

const scheduleHashUpdate = debounce(updateHash, 250);

const chartStatus = document.getElementById('chart-status');

function setStatus(text) {
  chartStatus.textContent = text;
  chartStatus.removeAttribute('hidden');
}

function clearStatus() {
  chartStatus.setAttribute('hidden', '');
}

async function init() {
  resolveColours();
  resizeCanvas();

  const ro = new ResizeObserver(() => { resizeCanvas(); redraw(); });
  ro.observe(canvas.parentElement);

  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => {
    resolveColours();
    if (state.ranges) refresh(false);
  });

  try {
    state.polars = (await loadPolars()).filter(p => fitPolar(p));
    if (!state.polars.length) throw new Error('No valid polars');
    state.selectedIndex = Math.max(0, gliderIndexByName('Discus'));
    state.compareIndex = state.polars.length > 1 ? 1 : 0;
    applyHashState();

    initPicker();
    initUnits();
    initAdjustments();
    initChart();
    byId('readout').hidden = adjustmentBar.hidden = false;
    byId('primary').disabled = byId('units').disabled = byId('compare-toggle').disabled = false;
    refresh(false);
    clearStatus();
  } catch (err) {
    console.error('Failed to load polar data:', err);
    setStatus('Could not load polar data. Check your connection and reload the page.');
    byId('primary').querySelector('.name').textContent = 'Gliders unavailable';
  }
}

init();
