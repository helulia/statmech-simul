// Ising page: UI wiring. The physics lives in ising-model.js; the sweeps run
// in ising-worker.js (one worker for the live lattice, a fresh one per scan).

import { parseSeed } from '../../engine/rng.js';
import { createPlot } from '../../engine/plot.js';
import { initTheme } from '../../assets/js/theme.js';
import { typeset, loadMarkdown } from '../../assets/js/md.js';
import { cssColor } from './chainview.js';
import {
  GEOMETRIES, observableMode, ORDER_LABEL, ORDER_TEX, CHI_LABEL,
  analyzeSeries, exactReferences, groundStateEnergy, orderedInit,
  RNG_DRAW_CAP, RNG_NAME,
} from './ising-model.js?v=20261211d'; // version tag: see ising.html

const $ = (id) => document.getElementById(id);
const fmtInt = (n) => n.toLocaleString('en-US');

const SIZES_2D = [8, 12, 16, 24, 32, 48, 64, 96, 128];
const SIZES_1D = [16, 32, 64, 128, 256, 512, 1024, 2048, 4096];
const SIZES_3D = [4, 6, 8, 10, 12, 16, 20, 24, 32]; // 16³ = 4096 spins, as many as 64²
// Slider index remembered per lattice. Defaults: L = 64 (2D), N = 1024 (1D),
// L = 16 (3D); scan: L = 32 (2D), N = 256 (1D), L = 8 (3D, keeps a scan to seconds).
const DEFAULT_LIDX = { chain: 6, square: 6, triangular: 6, cubic: 5 };
const DEFAULT_SCAN_LIDX = { chain: 4, square: 4, triangular: 4, cubic: 2 };
// Scan T range per dimension (3D T_c ≈ 4.51 lies outside the 2D range).
const DEFAULT_TRANGE = { 1: [1.0, 4.0], 2: [1.0, 4.0], 3: [3.0, 6.0] };
const QUENCH_T = 1.0;           // quench target temperature [|J|]
const MAX_SERIES = 200000;      // sweeps kept in the live time series
// Scan run-length caps (per temperature). nMeas ≤ MAX_SERIES keeps a point's
// series the same size as the live one; with the largest lattice (32³) a
// capped point draws ≤ 2N(nEq+nMeas) ≈ 8e10 random numbers, far below the
// per-run cap RNG_DRAW_CAP = 2^50 (checked again in the worker).
const MAX_NEQ = 1000000;
const MAX_NMEAS = MAX_SERIES;
const KYMO_ROWS = 300;          // rows of the 1D space-time picture
const MAX_RUNS = 4;             // scan runs kept for comparison

// ---------------- formatting ----------------
function fmt(x, sig = 4) {
  if (x === null || x === undefined || Number.isNaN(x)) return '—';
  if (!isFinite(x)) return x > 0 ? '∞' : '−∞';
  if (x === 0) return '0';
  const s = x.toPrecision(sig);
  return Math.abs(x) >= 1e5 || Math.abs(x) < 1e-4 ? Number(s).toExponential(2) : String(Number(s));
}
// value ± error, rounded to the error's 2nd significant digit
function fmtErr(r) {
  if (!r || !isFinite(r.value)) return '—';
  const v = r.value, e = r.err;
  if (!(e > 0)) return fmt(v);
  const d = Math.max(0, Math.min(8, 1 - Math.floor(Math.log10(e))));
  return `${v.toFixed(d)} ± ${e.toFixed(d)}`;
}

// ---------------- state ----------------
const state = {
  geom: 'square', J: 1, h: 0, T: 2.3, Lidx: 6, speed: 2,
  init: 'random', seed: 20261209, cut: 500,
  scanInit: 'ordered',
  zs: 0, // z-slice shown for the cubic lattice
  LidxBy: { ...DEFAULT_LIDX },
  sLidxBy: { ...DEFAULT_SCAN_LIDX },
};
const sizes = () => SIZES_FOR(state.geom);
const sizeL = (idx = state.Lidx) => sizes()[idx];
const nSpins = (L, geom = state.geom) => L ** GEOMETRIES[geom].dim;
const latInfo = () => ({ geom: state.geom, N: nSpins(sizeL()) });

// ---------------- live worker ----------------
const WORKER_URL = new URL('./ising-worker.js?v=20261211d', import.meta.url); // version tag: see ising.html
const worker = new Worker(WORKER_URL, { type: 'module' });

// A failing worker used to be silent (no frames, so no values ever appear).
// Surface it instead, and unblock the request/response loop.
function workerFailed(where, message) {
  stopPlay();
  pending = 0;
  const msg = `⚠ The simulation ${where} failed: ${message || 'unknown error'}. ` +
    'If the page was just updated, do a hard refresh (Ctrl+F5) so all files are the same version.';
  $('lattice-note').textContent = msg;
  $('rd-note').textContent = msg;
  console.error(msg);
}
worker.onerror = (e) => { e.preventDefault?.(); workerFailed('worker', e.message); };
worker.onmessageerror = () => workerFailed('worker', 'message could not be read');
let simId = 0;   // changes on reset (new lattice): stale frames ignored entirely
let epoch = 0;   // changes on reset or parameter change: stale series ignored
let pending = 0; // outstanding requests to the worker
let playing = false;
let spins = null;
let lastAcc = NaN;
let lastTrackedM = null; // worker's incrementally tracked M for the current spins
let rngInfo = null;      // { draws, stream, capped } of the live run's random-number stream
const CAP_NOTE = `Random-number cap reached: this run has used its budget of 2^50 ≈ ${(RNG_DRAW_CAP).toExponential(2)} draws ` +
  'from its own stream, so it stops here rather than risk reusing numbers. Change the seed for a statistically new run ' +
  '(reset with the same seed replays this run exactly).';

const series = {
  cap: 0, k: 0, B: null, M: null, Ms: null, A: null,
  params: null, // { J, h, T } the series was recorded at
  clear(params) { this.k = 0; this.params = { ...params }; },
  push(rec) {
    const n = rec.B.length;
    if (this.k + n > this.cap) {
      const cap = Math.min(MAX_SERIES, Math.max(4096, 2 * (this.k + n)));
      for (const f of ['B', 'M', 'Ms', 'A']) {
        const a = new Int32Array(cap);
        if (this[f]) a.set(this[f].subarray(0, this.k));
        this[f] = a;
      }
      this.cap = cap;
    }
    const m = Math.min(n, this.cap - this.k);
    for (const f of ['B', 'M', 'Ms', 'A']) this[f].set(rec[f].subarray(0, m), this.k);
    this.k += m;
    return m === n;
  },
};

function reset() {
  simId++; epoch++;
  pending++;
  series.clear(state);
  worker.postMessage({
    type: 'init', tag: { simId, epoch },
    geom: state.geom, L: sizeL(), J: state.J, h: state.h, T: state.T,
    init: state.init, seed: state.seed,
  });
  kymoReset();
}

// J, h, T changed: keep the configuration, restart the series.
function paramsChanged() {
  epoch++;
  worker.postMessage({ type: 'params', J: state.J, h: state.h, T: state.T });
  series.clear(state);
  scheduleAnalysis(true);
  renderTimeSeries();
  renderScan();
}

function requestSweeps(n) {
  pending++;
  worker.postMessage({ type: 'advance', tag: { simId, epoch }, sweeps: n });
}

worker.onmessage = (ev) => {
  const msg = ev.data;
  if (msg.type !== 'frame') return;
  pending--;
  if (msg.tag.simId !== simId) { if (playing) requestAnimationFrame(tick); return; }
  spins = msg.spins;
  rngInfo = { draws: msg.draws, stream: msg.stream, capped: msg.capped };
  // M tracked by the worker at the moment of this snapshot (any epoch: the
  // last recorded sweep ends exactly at the snapshot). None for a fresh init.
  lastTrackedM = msg.rec && msg.rec.M.length ? msg.rec.M[msg.rec.M.length - 1] : null;
  if (msg.rec && msg.tag.epoch === epoch) {
    const n = msg.rec.B.length;
    let a = 0;
    for (let i = 0; i < n; i++) a += msg.rec.A[i];
    if (n > 0) lastAcc = a / (n * spins.length);
    if (!series.push(msg.rec)) {
      stopPlay();
      $('rd-note').textContent = `Series full (${fmtInt(MAX_SERIES)} sweeps): reset or change a parameter to continue.`;
    }
  }
  if (msg.capped) { stopPlay(); $('rd-note').textContent = CAP_NOTE; }
  renderLattice(true);
  renderStrip();
  renderTimeSeries();
  scheduleAnalysis();
  if (playing) requestAnimationFrame(tick);
};

function tick() {
  if (!playing || pending > 0) return;
  requestSweeps(state.speed);
}
function startPlay() {
  if (rngInfo?.capped) { $('rd-note').textContent = CAP_NOTE; return; }
  playing = true;
  $('btn-play').textContent = '⏸ pause';
  requestAnimationFrame(tick);
}
function stopPlay() {
  playing = false;
  $('btn-play').textContent = '▶ play';
}

// ---------------- lattice rendering ----------------
const canvas = $('lattice');
const ctx = canvas.getContext('2d');
let colors = null;
function rgb(name) {
  const c = document.createElement('canvas');
  c.width = c.height = 1;
  const x = c.getContext('2d');
  x.fillStyle = cssColor(name);
  x.fillRect(0, 0, 1, 1);
  return Array.from(x.getImageData(0, 0, 1, 1).data.slice(0, 3));
}
function readColors() {
  colors = { up: rgb('--up'), down: rgb('--down'), bg: rgb('--surface') };
}

// 1D: space-time picture, newest row at the bottom.
let kymo = { N: 0, rows: null, head: 0, filled: 0 };
function kymoReset() {
  kymo = { N: 0, rows: null, head: 0, filled: 0 };
}

function paint(img, p, c) { img.data[p] = c[0]; img.data[p + 1] = c[1]; img.data[p + 2] = c[2]; img.data[p + 3] = 255; }

function renderLattice(newFrame = false) {
  if (!spins) return;
  if (!colors) readColors();
  const L = sizeL();
  const geom = state.geom;
  if (geom === 'chain') {
    const N = spins.length;
    canvas.classList.add('kymo');
    canvas.style.aspectRatio = '';
    if (kymo.N !== N) {
      kymo = { N, rows: new Int8Array(N * KYMO_ROWS), head: 0, filled: 0 };
      canvas.width = N; canvas.height = KYMO_ROWS;
      newFrame = true;
    }
    if (newFrame) {
      kymo.rows.set(spins, kymo.head * N);
      kymo.head = (kymo.head + 1) % KYMO_ROWS;
      kymo.filled = Math.min(KYMO_ROWS, kymo.filled + 1);
    }
    const img = ctx.createImageData(N, KYMO_ROWS);
    for (let r = 0; r < KYMO_ROWS; r++) {
      // row r on screen shows history entry (filled - KYMO_ROWS + r) from the oldest
      const age = KYMO_ROWS - 1 - r; // 0 = newest (bottom)
      for (let x = 0; x < N; x++) {
        const p = 4 * (r * N + x);
        if (age >= kymo.filled) { paint(img, p, colors.bg); continue; }
        const slot = (kymo.head - 1 - age + KYMO_ROWS) % KYMO_ROWS;
        paint(img, p, kymo.rows[slot * N + x] > 0 ? colors.up : colors.down);
      }
    }
    ctx.putImageData(img, 0, 0);
    $('lattice-note').textContent = `— ring of N = ${fmtInt(N)} spins; space →, time ↓ (one row per frame = ${state.speed} sweep${state.speed > 1 ? 's' : ''})`;
    return;
  }
  canvas.classList.remove('kymo');
  if (spins.length !== nSpins(L)) return; // stale frame from the previous lattice
  if (geom === 'square' || geom === 'cubic') {
    // cubic: show z-slice zs, the contiguous block [zs·L², (zs+1)·L²)
    const cubic = geom === 'cubic';
    const zs = cubic ? Math.min(state.zs, L - 1) : 0;
    const off = zs * L * L;
    if (canvas.width !== L || canvas.height !== L) { canvas.width = L; canvas.height = L; }
    canvas.style.aspectRatio = '1 / 1';
    const img = ctx.createImageData(L, L);
    let mSlice = 0;
    for (let i = 0; i < L * L; i++) {
      const s = spins[off + i];
      mSlice += s;
      paint(img, 4 * i, s > 0 ? colors.up : colors.down);
    }
    ctx.putImageData(img, 0, 0);
    $('lattice-note').textContent = cubic
      ? `— ${L} × ${L} × ${L} = ${fmtInt(L ** 3)} spins, periodic; showing slice z = ${zs} (slice m = ${(mSlice / (L * L)).toFixed(3)})`
      : `— ${L} × ${L} = ${fmtInt(L * L)} spins, periodic`;
  } else {
    // triangular: odd rows shifted by half a site; each site 2 px wide
    const W = 2 * L + 1;
    if (canvas.width !== W || canvas.height !== L) { canvas.width = W; canvas.height = L; }
    canvas.style.aspectRatio = `${W} / ${(L * Math.sqrt(3)).toFixed(3)}`;
    const img = ctx.createImageData(W, L);
    for (let y = 0; y < L; y++) {
      const off = y % 2;
      for (let px = 0; px < W; px++) paint(img, 4 * (y * W + px), colors.bg);
      for (let x = 0; x < L; x++) {
        const c = spins[y * L + x] > 0 ? colors.up : colors.down;
        paint(img, 4 * (y * W + 2 * x + off), c);
        paint(img, 4 * (y * W + 2 * x + off + 1), c);
      }
    }
    ctx.putImageData(img, 0, 0);
    $('lattice-note').textContent = `— ${L} × ${L} = ${fmtInt(L * L)} spins, periodic (odd rows offset)`;
  }
}

new MutationObserver(() => { readColors(); renderLattice(false); renderTimeSeries(); renderScan(); })
  .observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });

// ---------------- live readouts ----------------
function currentMode() { return observableMode(state.geom, state.J, state.h); }

function renderStrip() {
  if (!spins) return;
  const N = spins.length;
  const k = series.k;
  $('ro-t').textContent = fmtInt(k);
  const mode = currentMode();
  if (k > 0) {
    const i = k - 1;
    const stag = mode.order === 'ams';
    $('ro-o-name').textContent = stag ? 'm_s' : 'm';
    $('ro-o').textContent = ((stag ? series.Ms[i] : series.M[i]) / N).toFixed(4);
    $('ro-e').textContent = ((-state.J * series.B[i] - state.h * series.M[i]) / N).toFixed(4);
    $('ro-acc').textContent = isFinite(lastAcc) ? lastAcc.toFixed(3) : '–';
  } else {
    $('ro-o').textContent = '–'; $('ro-e').textContent = '–'; $('ro-acc').textContent = '–';
  }
  renderAbsM();
  renderRng();
}

// Random numbers drawn by the live run so far, against its cap.
function renderRng() {
  if (!rngInfo) return;
  const { draws, stream, capped } = rngInfo;
  const frac = draws / RNG_DRAW_CAP;
  $('rd-rng').textContent = `${draws < 1e6 ? fmtInt(draws) : draws.toExponential(2)} (stream ${stream})` +
    (capped ? ' — cap reached' : frac >= 1e-4 ? ` — ${(100 * frac).toPrecision(2)}% of cap` : '');
  $('rd-rng').className = capped ? 'warn' : '';
}

// |M| = |Σ s_i| as an independent sanity check: recounted from the spins of
// this frame and compared with the M the worker tracks incrementally (±2 per
// accepted flip). With s_i = ±1 it must also obey |M| ≤ N and M ≡ N (mod 2).
function renderAbsM() {
  const N = spins.length;
  let M = 0;
  for (let i = 0; i < N; i++) M += spins[i];
  const absM = Math.abs(M);
  $('ro-absM').textContent = `${fmtInt(absM)} / ${fmtInt(N)}`;
  const problems = [];
  if (absM > N) problems.push('|M| > N');
  if ((((M - N) % 2) + 2) % 2 !== 0) problems.push('parity of M ≠ parity of N');
  if (lastTrackedM !== null && lastTrackedM !== M) problems.push(`recount ${M} ≠ tracked ${lastTrackedM}`);
  const chk = $('ro-absM-chk');
  if (problems.length) {
    chk.textContent = `⚠ ${problems.join('; ')}`;
    chk.className = 'warn';
  } else {
    chk.textContent = lastTrackedM === null ? '(recount)' : '✓ recount = tracked';
    chk.className = 'muted';
  }
}

let analysisTimer = null, analysisCost = 0, lastAnalysis = 0;
function scheduleAnalysis(now = false) {
  const wait = Math.max(250, 8 * analysisCost);
  if (now) { clearTimeout(analysisTimer); analysisTimer = null; runAnalysis(); return; }
  if (analysisTimer) return;
  const dt = Math.max(0, wait - (performance.now() - lastAnalysis));
  analysisTimer = setTimeout(() => { analysisTimer = null; runAnalysis(); }, dt);
}

function runAnalysis() {
  const t0 = performance.now();
  lastAnalysis = t0;
  const mode = currentMode();
  $('rd-o-name').textContent = ORDER_LABEL[mode.order];
  $('rd-chi-name').textContent = CHI_LABEL[mode.chi];
  const { N } = latInfo();
  const refs = exactReferences(state.geom, N, state.J, state.h);
  const T = state.T;
  const exNote = refs.kind && refs.kind.startsWith('Onsager') ? ' (L=∞)' : '';
  const zeroT = !(T > 0);
  if (zeroT) {
    // T = 0: only the ground-state energy is a meaningful reference
    const e0 = groundStateEnergy(state.geom, state.J, state.h);
    $('rd-o-x').textContent = '—';
    $('rd-e-x').textContent = e0 === null ? '—' : `${fmt(e0, 5)} (ground state)`;
    $('rd-c-x').textContent = 'undefined (β = ∞)';
    $('rd-chi-x').textContent = 'undefined (β = ∞)';
  } else {
    const ox = refs.order ? refs.order(T) : null;
    $('rd-o-x').textContent = ox === null ? '—'
      : ox === 0 && exNote ? '0 (L = ∞ only; finite L > 0)' : fmt(ox, 5) + exNote;
    $('rd-e-x').textContent = refs.e ? fmt(refs.e(T), 5) + exNote : '—';
    $('rd-c-x').textContent = refs.c ? fmt(refs.c(T), 5) + exNote : '—';
    $('rd-chi-x').textContent = refs.chi ? fmt(refs.chi(T), 5) : '—';
  }

  const start = Math.min(state.cut, series.k);
  const lat = { geom: state.geom, N };
  const r = series.k - start >= 16 && series.params
    ? analyzeSeries(series, lat, series.params, start, series.k) : null;
  if (!r || !r.ok) {
    for (const id of ['rd-n', 'rd-acc', 'rd-taue', 'rd-tauo', 'rd-neff', 'rd-o', 'rd-e', 'rd-c', 'rd-chi']) $(id).textContent = '–';
    $('rd-n').textContent = fmtInt(Math.max(0, series.k - start));
    $('rd-note').textContent = series.k <= state.cut
      ? `Still inside the equilibration window (${fmtInt(series.k)} of ${fmtInt(state.cut)} sweeps). Press play.`
      : 'Need at least 16 sweeps after the cutoff.';
  } else {
    $('rd-n').textContent = fmtInt(r.n);
    $('rd-acc').textContent = r.acc.toFixed(4);
    $('rd-taue').textContent = fmt(r.tauE, 3);
    $('rd-tauo').textContent = fmt(r.tauO, 3);
    $('rd-neff').textContent = fmt(r.nEff, 3);
    $('rd-o').textContent = fmtErr(r.order);
    $('rd-e').textContent = fmtErr(r.e);
    $('rd-c').textContent = r.zeroT ? '— (T = 0)' : fmtErr(r.c);
    $('rd-chi').textContent = r.zeroT ? '— (T = 0)' : fmtErr(r.chi);
    $('rd-note').textContent = r.zeroT
      ? 'Zero-temperature mode: a quench, not an equilibrium average. τ_int and errors describe the relaxation only.'
      : r.reliable
      ? `Errors: binned jackknife, ${r.nBins} bins of ${fmtInt(r.binLen)} sweeps (≥ 5 τ_int).`
      : `⚠ Run too short for its autocorrelation time (τ ≈ ${fmt(r.tauMax, 3)} sweeps): only ${r.nBins} bins, so the error bars are unreliable. Keep running.`;
  }
  if (rngInfo?.capped) $('rd-note').textContent = `${CAP_NOTE} ${$('rd-note').textContent}`;
  analysisCost = performance.now() - t0;
}

// ---------------- time-series plots ----------------
const plotTsO = createPlot($('plotTs-o'), { height: 170, margin: { b: 26 } });
const plotTsE = createPlot($('plotTs-e'), { height: 170, margin: { b: 26 } });

function renderTimeSeries() {
  const mode = currentMode();
  const stag = mode.order === 'ams';
  plotTsO.setLabels('', stag ? '$m_s(t)$' : '$m(t)$');
  plotTsE.setLabels('$t$ [sweeps]', '$E(t)/N$');
  const k = series.k;
  const N = spins ? spins.length : 1;
  const tMax = Math.max(100, k, state.cut * 1.1);
  const stride = Math.max(1, Math.ceil(k / 1200));
  const xs = [], ys = [], es = [];
  const J = series.params?.J ?? state.J, h = series.params?.h ?? state.h;
  for (let i = 0; i < k; i += stride) {
    xs.push(i + 1);
    ys.push((stag ? series.Ms[i] : series.M[i]) / N);
    es.push((-J * series.B[i] - h * series.M[i]) / N);
  }
  const refs = exactReferences(state.geom, N, state.J, state.h);

  plotTsO.setDomain(0, tMax, -1.05, 1.05);
  plotTsO.axes({ yTicks: [-1, -0.5, 0, 0.5, 1] });
  plotTsO.rect('cut', 0, Math.min(state.cut, tMax), -1.05, 1.05, { fill: 'var(--grid)' });
  plotTsO.line('zero', [0, tMax], [0, 0], { width: 1, color: 'var(--grid)' });
  const vOrd = refs.order ? refs.order(state.T) : NaN; // NaN at T = 0
  if (isFinite(vOrd)) {
    const v = vOrd;
    plotTsO.line('ex+', [0, tMax], [v, v], { dash: '5 4', width: 1, color: 'var(--muted)' });
    if (mode.order !== 'm') plotTsO.line('ex-', [0, tMax], [-v, -v], { dash: '5 4', width: 1, color: 'var(--muted)' });
    else plotTsO.remove('ex-');
  } else { plotTsO.remove('ex+'); plotTsO.remove('ex-'); }
  if (xs.length > 1) plotTsO.line('o', xs, ys, { width: 1.25 }); else plotTsO.remove('o');

  let lo = Infinity, hi = -Infinity;
  for (const v of es) { if (v < lo) lo = v; if (v > hi) hi = v; }
  let exE = refs.e ? refs.e(state.T) : NaN;
  if (!(state.T > 0)) exE = groundStateEnergy(state.geom, state.J, state.h) ?? NaN; // T = 0: ground state
  if (!isFinite(exE)) exE = null;
  if (exE !== null) { lo = Math.min(lo, exE); hi = Math.max(hi, exE); }
  if (!isFinite(lo)) { lo = -2; hi = 0; }
  const pad = Math.max(0.02, 0.08 * (hi - lo));
  plotTsE.setDomain(0, tMax, lo - pad, hi + pad);
  plotTsE.axes({});
  plotTsE.rect('cut', 0, Math.min(state.cut, tMax), lo - pad, hi + pad, { fill: 'var(--grid)' });
  if (exE !== null) plotTsE.line('ex', [0, tMax], [exE, exE], { dash: '5 4', width: 1, color: 'var(--muted)' });
  else plotTsE.remove('ex');
  if (xs.length > 1) plotTsE.line('e', xs, es, { width: 1.25 }); else plotTsE.remove('e');
}

// ---------------- temperature scan ----------------
const plotSO = createPlot($('plotS-o'), { height: 230 });
const plotSE = createPlot($('plotS-e'), { height: 230 });
const plotSC = createPlot($('plotS-c'), { height: 230 });
const plotSX = createPlot($('plotS-chi'), { height: 230 });
let runs = [];
let scanWorker = null, runCounter = 0, scanT0 = 0;

function scanSettings() {
  const sL = SIZES_FOR(state.geom)[+$('ctl-sL').value];
  let tmin = +$('ctl-tmin').value, tmax = +$('ctl-tmax').value;
  if (!(tmin > 0)) tmin = 0.05;
  if (!(tmax > tmin)) tmax = tmin + 1;
  const npts = Math.max(2, Math.min(200, Math.round(+$('ctl-npts').value) || 31));
  // Run-length caps: clamp and write the value actually used back into the box.
  const nEq = Math.min(MAX_NEQ, Math.max(0, Math.round(+$('ctl-neq').value) || 0));
  const nMeas = Math.min(MAX_NMEAS, Math.max(100, Math.round(+$('ctl-nmeas').value) || 5000));
  $('ctl-neq').value = nEq;
  $('ctl-nmeas').value = nMeas;
  const Ts = [];
  for (let i = 0; i < npts; i++) Ts.push(+(tmin + ((tmax - tmin) * i) / (npts - 1)).toFixed(6));
  const init = state.scanInit === 'ordered' ? orderedInit(state.geom, state.J, state.h) : 'random';
  return { L: sL, N: nSpins(sL), Ts, nEq, nMeas, init };
}
function SIZES_FOR(geom) {
  const d = GEOMETRIES[geom].dim;
  return d === 1 ? SIZES_1D : d === 3 ? SIZES_3D : SIZES_2D;
}

function startScan() {
  stopScan();
  const s = scanSettings();
  // runs are only comparable at the same model: drop runs of another model
  runs = runs.filter((r) => r.geom === state.geom && r.J === state.J && r.h === state.h);
  while (runs.length >= MAX_RUNS) runs.shift();
  const run = {
    id: ++runCounter, geom: state.geom, J: state.J, h: state.h,
    L: s.L, N: s.N, init: s.init, Ts: s.Ts, nEq: s.nEq, nMeas: s.nMeas,
    seed: state.seed, points: [], status: 'running',
  };
  runs.push(run);
  scanWorker = new Worker(WORKER_URL, { type: 'module' });
  scanWorker.onerror = (e) => {
    e.preventDefault?.();
    run.status = 'failed';
    $('scan-progress').textContent = `⚠ scan worker failed: ${e.message || 'unknown error'} (hard refresh with Ctrl+F5 if the page was just updated)`;
    finishScanWorker();
  };
  scanWorker.onmessage = (ev) => {
    const m = ev.data;
    if (m.runId !== run.id) return;
    if (m.type === 'point') {
      run.points[m.index] = m.res;
      const done = run.points.filter(Boolean).length;
      $('scan-progress').textContent =
        `run ${run.id}: ${GEOMETRIES[run.geom].label}, ${sizeLabel(run)}, start ${run.init}: ${done}/${run.Ts.length} temperatures, ${((performance.now() - scanT0) / 1000).toFixed(1)} s`;
      renderScan();
    } else if (m.type === 'scan-error') {
      run.status = 'failed';
      $('scan-progress').textContent = `⚠ scan refused: ${m.message}. Use fewer sweeps or a smaller lattice.`;
      finishScanWorker();
    } else if (m.type === 'scan-done') {
      run.status = 'done';
      $('scan-progress').textContent += ' — done';
      finishScanWorker();
      renderChecks();
    }
  };
  scanT0 = performance.now();
  $('btn-scan-stop').disabled = false;
  $('scan-progress').textContent = `run ${run.id}: starting…`;
  scanWorker.postMessage({
    type: 'scan', runId: run.id, geom: run.geom, L: run.L, J: run.J, h: run.h,
    Ts: run.Ts, nEq: run.nEq, nMeas: run.nMeas, seed: run.seed, init: run.init,
  });
  renderScan();
}
function finishScanWorker() {
  scanWorker?.terminate();
  scanWorker = null;
  $('btn-scan-stop').disabled = true;
}
function stopScan() {
  if (!scanWorker) return;
  finishScanWorker();
  const r = runs[runs.length - 1];
  if (r && r.status === 'running') {
    r.status = 'stopped';
    $('scan-progress').textContent += ' — stopped';
  }
  renderChecks();
}
function sizeLabel(run) {
  return GEOMETRIES[run.geom].dim === 1 ? `N = ${run.N}` : `L = ${run.L}`;
}

function curve(f, x0, x1, n = 240) {
  const xs = [], ys = [];
  for (let i = 0; i < n; i++) {
    const x = x0 + ((x1 - x0) * i) / (n - 1);
    const y = f(x);
    if (isFinite(y)) { xs.push(x); ys.push(y); }
  }
  return { xs, ys };
}

const SCAN_PLOTS = [
  { plot: plotSO, key: 'order' },
  { plot: plotSE, key: 'e' },
  { plot: plotSC, key: 'c' },
  { plot: plotSX, key: 'chi' },
];

function renderScan() {
  const mode = currentMode();
  plotSO.setLabels('$T$', `$${ORDER_TEX[mode.order]}$`);
  plotSE.setLabels('$T$', '$\\langle E\\rangle/N$');
  plotSC.setLabels('$T$ [$|J|/k_B$]', '$C/N$');
  plotSX.setLabels('$T$ [$|J|/k_B$]', mode.chi === 'connAbs' ? "$\\chi'/N$" : '$\\chi/N$');

  const shown = runs.filter((r) => r.geom === state.geom && r.J === state.J && r.h === state.h);
  let x0 = +$('ctl-tmin').value || 0.5, x1 = +$('ctl-tmax').value || 4;
  for (const r of shown) { x0 = Math.min(x0, r.Ts[0]); x1 = Math.max(x1, r.Ts[r.Ts.length - 1]); }
  if (!(x1 > x0)) x1 = x0 + 1;
  const span = x1 - x0;
  x0 -= 0.03 * span; x1 += 0.03 * span;
  const latest = shown[shown.length - 1];
  const refs = exactReferences(state.geom, latest ? latest.N : nSpins(SIZES_FOR(state.geom)[+$('ctl-sL').value]), state.J, state.h);

  for (const { plot, key } of SCAN_PLOTS) {
    // y-range from data and the exact curve
    let lo = Infinity, hi = -Infinity;
    for (const r of shown) {
      for (const p of r.points) {
        if (!p || !p.ok) continue;
        const v = p[key].value, e = p[key].err > 0 ? p[key].err : 0;
        lo = Math.min(lo, v - e); hi = Math.max(hi, v + e);
      }
    }
    const exf = refs[key];
    const ex = exf ? curve(exf, Math.max(x0, 0.02), x1) : null;
    if (ex) for (const y of ex.ys) { lo = Math.min(lo, y); hi = Math.max(hi, y); }
    if (key === 'order' || key === 'c' || key === 'chi') lo = Math.min(lo, 0);
    if (key === 'order' && mode.order !== 'm') hi = Math.max(hi, 1);
    if (key === 'e' && !isFinite(lo)) { lo = -2; hi = 0; }
    if (!isFinite(lo) || !isFinite(hi)) { lo = 0; hi = 1; }
    if (key === 'c' || key === 'chi') {
      // a log-divergent exact C near T_c must not flatten the data
      let dhi = -Infinity;
      for (const r of shown) for (const p of r.points) if (p && p.ok) dhi = Math.max(dhi, p[key].value + (p[key].err || 0));
      if (isFinite(dhi)) hi = Math.min(hi, dhi * 1.6);
    }
    const pad = 0.06 * (hi - lo || 1);
    plot.setDomain(x0, x1, lo - (key === 'e' ? pad : 0), hi + pad);
    plot.axes({});

    const hairX = state.T;
    plot.line('liveT', [hairX, hairX], [lo - pad, hi + pad], { width: 1, color: 'var(--muted)', opacity: 0.6 });
    if (refs.Tc) plot.line('Tc', [refs.Tc, refs.Tc], [lo - pad, hi + pad], { width: 1, dash: '2 3', color: 'var(--muted)' });
    else plot.remove('Tc');
    if (ex && ex.xs.length > 1) plot.line('exact', ex.xs, ex.ys, { dash: '5 4', width: 1.25, color: 'var(--muted)' });
    else plot.remove('exact');

    for (let ri = 0; ri < MAX_RUNS; ri++) {
      const r = shown[ri];
      const ids = [`run${ri}-line`, `run${ri}-err`, `run${ri}-dots`, `run${ri}-unrel`];
      if (!r) { ids.forEach((id) => plot.remove(id)); plot.remove(`run${ri}-lab`); continue; }
      const isLatest = r === latest;
      const col = isLatest ? 'var(--fg)' : `color-mix(in srgb, var(--fg) ${40 + 15 * ri}%, var(--bg))`;
      const xs = [], ys = [], es = [], ux = [], uy = [];
      r.points.forEach((p, i) => {
        if (!p || !p.ok) return;
        const v = p[key].value;
        xs.push(r.Ts[i]); ys.push(v); es.push(p[key].err);
        if (!p.reliable) { ux.push(r.Ts[i]); uy.push(v); }
      });
      plot.line(ids[0], xs, ys, { width: 1, color: col, opacity: 0.35 });
      plot.errorbars(ids[1], xs, ys, es, { color: col, opacity: 0.8 });
      plot.dots(ids[2], xs, ys, { color: col, hollow: !isLatest, r: isLatest ? 2.6 : 2.4 });
      plot.dots(ids[3], ux, uy, { color: 'var(--muted)', hollow: true, r: 4.5 });
      if (key === 'order' && xs.length) {
        const j = Math.min(xs.length - 1, Math.floor(xs.length * 0.12));
        plot.label(`run${ri}-lab`, `${sizeLabel(r)}${r.init === 'random' ? ' (rand.)' : ''}`, xs[j] + 0.01 * span,
          ys[j] + 0.06 * (hi - lo) * (ri + 1), { color: col });
      } else plot.remove(`run${ri}-lab`);
    }
  }
  const rk = refs.kind ? `Exact reference: ${refs.kind}.` : 'No exact reference for this model.';
  $('scan-caption').innerHTML =
    `Dots: Monte Carlo, error bars ±1σ (binned jackknife). Filled: latest run; hollow: earlier runs. ` +
    `Large grey rings: points whose run was too short for their autocorrelation time (fewer than 8 bins of ≥ 5 τ_int); trust those error bars less. ` +
    `Dashed curve: ${rk.replace('Exact reference: ', '').replace(/\.$/, '')}${refs.Tc ? (refs.TcExact ? '; dotted vertical: exact T_c' : '; dotted vertical: reference T_c (high-precision Monte Carlo, L = ∞)') : ''}. Thin vertical line: the live T. ` +
    `Susceptibility shown: ${CHI_LABEL[mode.chi]}.`;
}

// ---------------- checks ----------------
function verdict(ok, okText = '✓ consistent', badText = '✗ inconsistent') {
  return ok === null ? '<span class="muted">info</span>'
    : ok ? `<span class="ok">${okText}</span>` : `<span class="warn">${badText}</span>`;
}

function maxZ(run, key, f, exclude = () => false) {
  let zmax = 0, n = 0, Tat = NaN;
  run.points.forEach((p, i) => {
    if (!p || !p.ok || !(p[key].err > 0) || exclude(run.Ts[i])) return;
    const z = Math.abs(p[key].value - f(run.Ts[i])) / p[key].err;
    n++;
    if (z > zmax) { zmax = z; Tat = run.Ts[i]; }
  });
  return { zmax, n, Tat };
}

// peak of a scan quantity, refined by a parabola through the top 3 points
// (points flagged too short for their τ_int are ignored). Returns { T, edge }.
function peakT(run, key) {
  const pts = run.points.map((p, i) => (p && p.ok && p.reliable ? { T: run.Ts[i], y: p[key].value } : null)).filter(Boolean);
  if (pts.length < 3) return { T: NaN, edge: false };
  let j = 0;
  for (let i = 1; i < pts.length; i++) if (pts[i].y > pts[j].y) j = i;
  if (j === 0 || j === pts.length - 1) return { T: pts[j].T, edge: true };
  const [a, b, c] = [pts[j - 1], pts[j], pts[j + 1]];
  const den = (a.T - b.T) * (a.T - c.T) * (b.T - c.T);
  const A = (c.T * (b.y - a.y) + b.T * (a.y - c.y) + a.T * (c.y - b.y)) / den;
  const B = (c.T * c.T * (a.y - b.y) + b.T * b.T * (c.y - a.y) + a.T * a.T * (b.y - c.y)) / den;
  return { T: A < 0 ? -B / (2 * A) : b.T, edge: false };
}

function renderChecks() {
  const body = $('checks-body');
  const shown = runs.filter((r) => r.geom === state.geom && r.J === state.J && r.h === state.h);
  const run = shown[shown.length - 1];
  const okPts = run ? run.points.map((p, i) => (p && p.ok ? { p, T: run.Ts[i] } : null)).filter(Boolean) : [];
  if (!run || okPts.length < 3) {
    body.innerHTML = '<tr><td colspan="4" class="muted">run a temperature scan to fill this table</td></tr>';
    return;
  }
  const rows = [];
  const add = (a, b, c, d) => rows.push(`<tr><td>${a}</td><td>${b}</td><td>${c}</td><td>${d}</td></tr>`);
  const lo = okPts[0], hiP = okPts[okPts.length - 1];
  const refs = exactReferences(run.geom, run.N, run.J, run.h);

  // T → 0
  const e0 = groundStateEnergy(run.geom, run.J, run.h);
  // A T → 0 test needs T_min well below the coupling scale: T_cold = z|J|/4
  // (1.0 square, 1.5 cubic/triangular, 0.5 chain), or |h|/2 when J = 0.
  const Tcold = run.J !== 0 ? (GEOMETRIES[run.geom].z * Math.abs(run.J)) / 4 : Math.abs(run.h) / 2;
  if (e0 !== null && lo.T > Tcold) {
    add(`T → 0: E/N at the lowest T = ${fmt(lo.T, 3)}`, fmt(e0, 4) + ' (ground state)', fmtErr(lo.p.e),
      `<span class="muted">info: lowest T too warm for a T → 0 test (scan down to T ≤ ${fmt(Tcold, 2)})</span>`);
  } else if (e0 !== null) {
    const d = lo.p.e.value - e0;
    const within1 = Math.abs(d) < 0.01 * Math.max(1, Math.abs(e0));
    const within3s = Math.abs(d) < 3 * (lo.p.e.err || 0);
    add(`T → 0: E/N at the lowest T = ${fmt(lo.T, 3)}`, fmt(e0, 4) + ' (ground state)', fmtErr(lo.p.e),
      verdict(within1 || within3s, within1 ? '✓ within 1%' : '✓ within 3σ (large σ: slow run?)',
        '✗ not cold enough, or stuck (domain wall / stripe?)'));
  }
  // T → ∞
  add(`T → ∞: acceptance at T = ${fmt(hiP.T, 3)}`, '→ 1', fmt(hiP.p.acc, 4), verdict(null));
  if (run.J !== 0) {
    const z = GEOMETRIES[run.geom].z;
    const lead = -(z / 2) * run.J * run.J / hiP.T - run.h * run.h / hiP.T;
    add(`T → ∞: E/N at T = ${fmt(hiP.T, 3)}`, `≈ ${fmt(lead, 3)} (leading high-T term)`, fmtErr(hiP.p.e), verdict(null));
  }

  // exact references
  const Tc = refs.Tc;
  const nearTc = (T) => Tc && Math.abs(T - Tc) < 0.1 * Tc;
  const names = { e: 'E/N', c: 'C/N', order: ORDER_LABEL[observableMode(run.geom, run.J, run.h).order], chi: 'χ/N' };
  const onsager = refs.kind && refs.kind.startsWith('Onsager');
  for (const key of ['order', 'e', 'c', 'chi']) {
    if (!refs[key]) continue;
    // Infinite-lattice references: skip the critical region; for the order
    // parameter also skip T > T_c, where a finite lattice always has <|m|> > 0.
    const orderOnsager = onsager && key === 'order';
    const excl = orderOnsager ? (T) => T > 0.9 * Tc : onsager ? nearTc : () => false;
    const r = maxZ(run, key, refs[key], excl);
    if (!r.n) continue;
    add(`${names[key]} vs ${refs.kind}${orderOnsager ? ' (T < 0.9 T_c)' : onsager ? ' (|T−T_c| > 0.1 T_c)' : ''}`,
      '|z| ≲ 3', `max |z| = ${fmt(r.zmax, 3)} over ${r.n} T (worst at T = ${fmt(r.Tat, 3)})`,
      verdict(r.zmax < 4));
  }
  // T_c estimate
  if (Tc) {
    const mode = observableMode(run.geom, run.J, run.h);
    const keyPk = mode.chi === 'connAbs' ? 'chi' : 'c';
    const { T: Tp, edge } = peakT(run, keyPk);
    add(`T_c from the ${keyPk === 'chi' ? "χ'" : 'C'} peak (${sizeLabel(run)}; reliable points only)`, `${fmt(Tc, 5)} (L = ∞${refs.TcExact ? '' : ', MC estimate'})`,
      isFinite(Tp) ? `${fmt(Tp, 4)} (shift ${Tp >= Tc ? '+' : ''}${fmt(Tp - Tc, 2)})${edge ? ', at the edge of the T range' : ''}` : '—',
      edge ? verdict(false, '', '✗ peak at the range edge: widen the T range')
        : verdict(Math.abs(Tp - Tc) < 0.1 * Tc, '✓ finite-size shift (∝ 1/L)', '✗ far off: refine the T grid or lengthen runs'));
  }
  // fluctuation–dissipation: C from <δE²> vs dU/dT
  {
    const zs = [];
    for (let i = 1; i < okPts.length - 1; i++) {
      const a = okPts[i - 1], b = okPts[i], c = okPts[i + 1];
      const dT = c.T - a.T;
      const fd = (c.p.e.value - a.p.e.value) / dT;
      const sfd = Math.hypot(c.p.e.err || 0, a.p.e.err || 0) / dT;
      const s = Math.hypot(sfd, b.p.c.err || 0);
      if (s > 0) zs.push(Math.abs(b.p.c.value - fd) / s);
    }
    if (zs.length) {
      zs.sort((x, y) => x - y);
      const med = zs[Math.floor(zs.length / 2)];
      add('C/N = β²⟨δE²⟩/N vs dU/dT (finite differences of the scan)', 'equal; median |z| ≲ 1',
        `median |z| = ${fmt(med, 3)} over ${zs.length} T`, verdict(med < 2));
    }
  }
  // high-T susceptibility
  {
    const mode = observableMode(run.geom, run.J, run.h);
    const target = mode.chi === 'connAbs' ? 1 - 2 / Math.PI : 1;
    add(`χ·T at the highest T (Curie law of free spins${mode.chi === 'connAbs' ? ", for χ' times 1 − 2/π" : ''})`,
      `→ ${fmt(target, 3)} as T → ∞`, fmtErr({ value: hiP.p.chi.value * hiP.T, err: hiP.p.chi.err * hiP.T }), verdict(null));
  }
  // critical slowing down
  {
    let worst = okPts[0];
    for (const q of okPts) if (q.p.tauMax > worst.p.tauMax) worst = q;
    const nUnrel = okPts.filter((q) => !q.p.reliable).length;
    add('largest autocorrelation time τ_int (critical slowing down)', 'peaks near T_c',
      `${fmt(worst.p.tauMax, 3)} sweeps at T = ${fmt(worst.T, 3)}; ${nUnrel} point${nUnrel === 1 ? '' : 's'} flagged too short`,
      verdict(nUnrel === 0, '✓ all runs ≫ τ', '⚠ lengthen the measurement'));
  }
  // ordered vs random start at the same size
  {
    const other = shown.slice(0, -1).reverse().find((r) => r.L === run.L && r.init !== run.init);
    if (other) {
      let zmax = 0, n = 0;
      run.points.forEach((p, i) => {
        const j = other.Ts.indexOf(run.Ts[i]);
        const q = j >= 0 ? other.points[j] : null;
        if (!p || !q || !p.ok || !q.ok) return;
        const s = Math.hypot(p.e.err || 0, q.e.err || 0);
        if (s > 0) { zmax = Math.max(zmax, Math.abs(p.e.value - q.e.value) / s); n++; }
      });
      if (n) add(`E/N: start ${run.init} vs start ${other.init} (${sizeLabel(run)})`, 'same within errors',
        `max |z| = ${fmt(zmax, 3)} over ${n} T`, verdict(zmax < 4, '✓ equilibrated', '✗ not equilibrated somewhere'));
    } else {
      add('ordered vs random start', 'same averages', '<span class="muted">run the same L with the other start to compare</span>', verdict(null));
    }
  }
  body.innerHTML = rows.join('');
}

// ---------------- controls ----------------
function bindGroup(id, onPick) {
  const g = $(id);
  g.addEventListener('click', (ev) => {
    const b = ev.target.closest('button');
    if (!b || b.disabled) return;
    for (const x of g.querySelectorAll('button')) x.setAttribute('aria-pressed', String(x === b));
    onPick(b.dataset.v);
  });
}
function setGroup(id, v) {
  for (const x of $(id).querySelectorAll('button')) x.setAttribute('aria-pressed', String(x.dataset.v === v));
}

function updateLabels() {
  const L = sizeL();
  const chain = state.geom === 'chain';
  const cubic = state.geom === 'cubic';
  $('lab-L').textContent = chain ? 'N — spins in the ring' : cubic ? 'L — linear size (N = L³)' : 'L — linear size (N = L²)';
  $('out-L').textContent = chain ? fmtInt(L) : `${L}`;
  const sL = SIZES_FOR(state.geom)[+$('ctl-sL').value];
  $('lab-sL').textContent = chain ? 'N — spins (scan)' : 'L — linear size (scan)';
  $('out-sL').textContent = fmtInt(sL);
  // z-slice viewer (cubic only)
  $('slice-wrap').hidden = !cubic;
  if (cubic) {
    state.zs = Math.min(state.zs, L - 1);
    $('ctl-zs').max = String(L - 1);
    $('ctl-zs').value = String(state.zs);
    $('out-zs').textContent = `${state.zs} / ${L - 1}`;
  }
  // zero-temperature mode label
  const zeroT = !(state.T > 0);
  $('out-T').textContent = zeroT ? '0 (T=0 mode)' : state.T.toFixed(2);
  $('t0-note').hidden = !zeroT;
  $('out-h').textContent = state.h.toFixed(2);
  $('out-speed').textContent = state.speed;
  $('out-cut').textContent = fmtInt(state.cut);
  const neel = $('grp-init').querySelector('[data-v="neel"]');
  neel.disabled = !GEOMETRIES[state.geom].bipartite;
}

bindGroup('grp-geom', (v) => {
  if (v === state.geom) return;
  // remember slider positions per lattice; restore (or default) for the new one
  state.LidxBy[state.geom] = state.Lidx;
  state.sLidxBy[state.geom] = +$('ctl-sL').value;
  const dOld = GEOMETRIES[state.geom].dim, dNew = GEOMETRIES[v].dim;
  state.geom = v;
  state.Lidx = state.LidxBy[v];
  $('ctl-L').value = String(state.Lidx);
  $('ctl-sL').value = String(state.sLidxBy[v]);
  // move the scan T range only if it still sits at the old default
  const [a0, b0] = DEFAULT_TRANGE[dOld], [a1, b1] = DEFAULT_TRANGE[dNew];
  if (+$('ctl-tmin').value === a0 && +$('ctl-tmax').value === b0) {
    $('ctl-tmin').value = a1.toFixed(1); $('ctl-tmax').value = b1.toFixed(1);
  }
  if (v === 'cubic') state.zs = Math.floor(sizeL() / 2);
  if (state.init === 'neel' && !GEOMETRIES[v].bipartite) { state.init = 'random'; setGroup('grp-init', 'random'); }
  updateLabels(); reset(); renderScan(); renderChecks(); scheduleAnalysis(true);
});
bindGroup('grp-J', (v) => { state.J = +v; updateLabels(); paramsChanged(); renderChecks(); });
bindGroup('grp-init', (v) => { state.init = v; reset(); scheduleAnalysis(true); });
bindGroup('grp-sinit', (v) => { state.scanInit = v; });

$('ctl-L').addEventListener('input', () => { state.Lidx = +$('ctl-L').value; updateLabels(); reset(); scheduleAnalysis(true); });
$('ctl-sL').addEventListener('input', () => { updateLabels(); renderScan(); });
$('ctl-zs').addEventListener('input', () => { state.zs = +$('ctl-zs').value; updateLabels(); renderLattice(false); });
$('ctl-T').addEventListener('input', () => { state.T = +$('ctl-T').value; updateLabels(); paramsChanged(); });
$('ctl-h').addEventListener('input', () => { state.h = +$('ctl-h').value; updateLabels(); paramsChanged(); renderChecks(); });
$('ctl-speed').addEventListener('input', () => { state.speed = +$('ctl-speed').value; updateLabels(); });
$('ctl-cut').addEventListener('input', () => { state.cut = +$('ctl-cut').value; updateLabels(); renderTimeSeries(); scheduleAnalysis(true); });
$('ctl-seed').addEventListener('change', () => { state.seed = parseSeed($('ctl-seed').value); reset(); scheduleAnalysis(true); });
for (const id of ['ctl-tmin', 'ctl-tmax']) $(id).addEventListener('change', renderScan);

$('btn-play').addEventListener('click', () => (playing ? stopPlay() : startPlay()));
$('btn-step').addEventListener('click', () => { stopPlay(); if (pending === 0) requestSweeps(1); });
$('btn-reset').addEventListener('click', () => { stopPlay(); reset(); scheduleAnalysis(true); });
$('btn-quench').addEventListener('click', () => {
  stopPlay();
  state.init = 'random'; setGroup('grp-init', 'random');
  state.T = QUENCH_T; $('ctl-T').value = String(QUENCH_T);
  updateLabels(); reset(); renderScan(); scheduleAnalysis(true);
  startPlay();
});
$('btn-scan').addEventListener('click', startScan);
$('btn-scan-stop').addEventListener('click', stopScan);
$('btn-scan-clear').addEventListener('click', () => {
  stopScan(); runs = [];
  $('scan-progress').textContent = 'no scan yet';
  renderScan(); renderChecks();
});

// ---------------- boot ----------------
initTheme($('theme-toggle'));
state.seed = parseSeed($('ctl-seed').value);
state.T = +$('ctl-T').value;
state.h = +$('ctl-h').value;
state.Lidx = +$('ctl-L').value;
state.speed = +$('ctl-speed').value;
state.cut = +$('ctl-cut').value;
updateLabels();
reset();
renderTimeSeries();
renderScan();
scheduleAnalysis(true);
loadMarkdown($('explain'), './ising.md');
typeset(document.body);

// test / screenshot hooks: ?autoplay=1, ?scan=1
{
  const q = new URLSearchParams(location.search);
  if (q.get('autoplay')) startPlay();
  if (q.get('scan')) startScan();
}
