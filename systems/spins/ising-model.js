// Ising model core: lattices, single-spin-flip Metropolis dynamics, exact
// reference results and the analysis of a measured time series. Pure
// functions on typed arrays, so the same code runs in the page, in the Web
// Worker (ising-worker.js) and under node --test.
//
// Model (course form, w4.pdf p.1):
//     H = -J sum_<ij> s_i s_j  -  h sum_i s_i ,   s_i = ±1,  k_B = 1.
// Field sign as on the other spin pages (E = -h·M): h > 0 favors ↑.
// J > 0 ferromagnet, J < 0 antiferromagnet, J = 0 free spins. Energies (J, h,
// T) are in units of J0 = |J| (or of the same unit when J = 0).
// Boundary conditions: periodic in every direction.
//
// NOTE the spin magnitude: ±1 here, ±½ on the CLT / Ensembles / Entropy pages.

import { xoshiro128ss, XOSHIRO_STREAM_LENGTH } from '../../engine/rng.js';
import { autocorrTime, binnedJackknife } from '../../engine/mcstats.js';
import { binomialPmf } from '../../engine/stats.js';

export const SPIN = 1;

// z = coordination number. Triangular = 2D lattice with 6 neighbors, stored
// as rows of length L with odd rows shifted half a spacing ("offset rows"):
//   even y: neighbors (x±1,y), (x-1,y±1), (x,y±1)
//   odd  y: neighbors (x±1,y), (x,y±1),   (x+1,y±1)
// It is not bipartite, so an antiferromagnet on it is frustrated (w4.pdf p.1).
// Simple cubic: L×L×L, 6 neighbours (±x, ±y, ±z), bipartite; site index
// i = (z·L + y)·L + x, so z-slice k is the contiguous block [k L², (k+1) L²).
export const GEOMETRIES = {
  chain:      { z: 2, dim: 1, bipartite: true,  label: '1D chain' },
  square:     { z: 4, dim: 2, bipartite: true,  label: '2D square' },
  triangular: { z: 6, dim: 2, bipartite: false, label: '2D triangular' },
  cubic:      { z: 6, dim: 3, bipartite: true,  label: '3D simple cubic' },
};

// L = linear size (chain: L spins; 2D: L×L; 3D: L×L×L). L must be even so
// that the periodic Néel state exists and the triangular row parity wraps.
export function buildLattice(geom, L) {
  const g = GEOMETRIES[geom];
  if (!g) throw new Error(`unknown geometry ${geom}`);
  if (L % 2 || L < 4) throw new Error('L must be even and >= 4');
  const W = L, H = g.dim === 1 ? 1 : L, D = g.dim === 3 ? L : 1;
  const N = W * H * D, z = g.z;
  const nbr = new Int32Array(N * z);
  const sub = g.bipartite ? new Int8Array(N) : null; // sublattice sign ±1
  const wrap = (a, n) => ((a % n) + n) % n;
  const id = (x, y, zc = 0) => (wrap(zc, D) * H + wrap(y, H)) * W + wrap(x, W);
  for (let zc = 0; zc < D; zc++) {
    for (let y = 0; y < H; y++) {
      for (let x = 0; x < W; x++) {
        const i = (zc * H + y) * W + x, o = i * z;
        if (geom === 'cubic') {
          nbr[o] = id(x - 1, y, zc); nbr[o + 1] = id(x + 1, y, zc);
          nbr[o + 2] = id(x, y - 1, zc); nbr[o + 3] = id(x, y + 1, zc);
          nbr[o + 4] = id(x, y, zc - 1); nbr[o + 5] = id(x, y, zc + 1);
          sub[i] = (x + y + zc) % 2 ? -1 : 1;
        } else {
          fill2D(i, o, x, y);
        }
      }
    }
  }
  return { geom, L, W, H, D, N, z, nbr, sub, nBonds: (N * z) / 2 };

  // chain / square / triangular (D = 1)
  function fill2D(i, o, x, y) {
    if (geom === 'chain') {
      nbr[o] = id(x - 1, 0); nbr[o + 1] = id(x + 1, 0);
    } else if (geom === 'square') {
      nbr[o] = id(x - 1, y); nbr[o + 1] = id(x + 1, y);
      nbr[o + 2] = id(x, y - 1); nbr[o + 3] = id(x, y + 1);
    } else {
      const dx = y % 2 ? 0 : -1;
      nbr[o] = id(x - 1, y); nbr[o + 1] = id(x + 1, y);
      nbr[o + 2] = id(x + dx, y - 1); nbr[o + 3] = id(x + dx + 1, y - 1);
      nbr[o + 4] = id(x + dx, y + 1); nbr[o + 5] = id(x + dx + 1, y + 1);
    }
    if (sub) sub[i] = (x + y) % 2 ? -1 : 1;
  }
}

// init: 'up' | 'down' | 'random' | 'neel' (checkerboard; bipartite only)
export function initSpins(lat, init, rng) {
  const s = new Int8Array(lat.N);
  for (let i = 0; i < lat.N; i++) {
    if (init === 'up') s[i] = 1;
    else if (init === 'down') s[i] = -1;
    else if (init === 'neel' && lat.sub) s[i] = lat.sub[i];
    else s[i] = rng() < 0.5 ? 1 : -1;
  }
  return s;
}

// The "ordered" start for a scan: the T = 0 state of the chosen model where
// it is simple (all aligned with the field for J >= 0, Néel for a bipartite
// antiferromagnet); random for the frustrated triangular antiferromagnet.
export function orderedInit(geom, J, h) {
  if (J < 0) return GEOMETRIES[geom].bipartite ? 'neel' : 'random';
  return h < 0 ? 'down' : 'up';
}

// B = sum over bonds of s_i s_j (integer), so E = -J B - h M.
export function bondSum(lat, s) {
  const { N, z, nbr } = lat;
  let b = 0;
  for (let i = 0; i < N; i++) {
    let t = 0;
    for (let k = 0; k < z; k++) t += s[nbr[i * z + k]];
    b += s[i] * t;
  }
  return b / 2;
}
export function magnetization(s) {
  let m = 0;
  for (let i = 0; i < s.length; i++) m += s[i];
  return m;
}
export function staggeredMagnetization(lat, s) {
  if (!lat.sub) return 0;
  let m = 0;
  for (let i = 0; i < s.length; i++) m += lat.sub[i] * s[i];
  return m;
}
export function energyOf(lat, s, J, h) {
  return -J * bondSum(lat, s) - h * magnetization(s);
}

// ΔE of flipping spin i, the slow way (for tests): E(after) - E(before).
export function deltaEBrute(lat, s, i, J, h) {
  const e0 = energyOf(lat, s, J, h);
  s[i] = -s[i];
  const e1 = energyOf(lat, s, J, h);
  s[i] = -s[i];
  return e1 - e0;
}

// Flipping s_i changes the energy by ΔE = 2 s_i (J Σ_j s_j + h), and the
// neighbor sum Σ_j s_j takes only z+1 values (-z, -z+2, …, z). So ΔE, and the
// Metropolis acceptance min(1, e^{-βΔE}), take 2(z+1) values: precompute.
// Index: (s_i > 0 ? z+1 : 0) + (Σ_j s_j + z)/2.
export function deltaETable(z, J, h) {
  const t = new Float64Array(2 * (z + 1));
  for (const si of [-1, 1]) {
    for (let k = 0; k <= z; k++) {
      t[(si > 0 ? z + 1 : 0) + k] = 2 * si * (J * (2 * k - z) + h);
    }
  }
  return t;
}
// Degenerate case J = h = 0: every ΔE is 0, so plain Metropolis accepts every
// move and the chain becomes periodic (each flip changes M by exactly ±2;
// samples taken once per sweep of an even number N of attempts see only half
// of the allowed M values). There we accept with probability 1/2 instead —
// the heat-bath rule at ΔE = 0 — which keeps detailed balance and makes the
// chain aperiodic. Whenever some ΔE ≠ 0, rejections already break the period.
//
// T = 0 (zero-temperature mode): β = ∞, so min(1, e^{-βΔE}) is taken as its
// limit: 1 for ΔE ≤ 0 (ΔE = 0 moves included, the usual convention), 0 for
// ΔE > 0. No exp(-ΔE/0) is ever evaluated, so the table has no NaN. This is a
// quench toward a (possibly local) energy minimum, not equilibrium sampling.
// T < 0 or a non-number is treated as T = 0 (negative temperatures are not
// offered on this page).
export function acceptanceTable(z, J, h, T) {
  const dE = deltaETable(z, J, h);
  const a = new Float64Array(dE.length);
  const allZero = dE.every((d) => d === 0);
  for (let i = 0; i < dE.length; i++) {
    a[i] = allZero ? 0.5 : dE[i] <= 0 ? 1 : T > 0 ? Math.exp(-dE[i] / T) : 0;
  }
  return a;
}

// ---------------------------------------------------------------------------
// Random numbers. Every run owns one xoshiro128** stream (engine/rng.js): the
// live lattice is stream 0 of the seed, scan point i is stream i + 1. Streams
// of one seed are disjoint blocks of 2^64 outputs, so two runs can only share
// random numbers if one of them draws ≥ 2^64. Each run is therefore capped at
// RNG_DRAW_CAP draws, far below 2^64 (and below 2^53, where the draw counter
// stops being exact). One sweep draws at most 2N numbers (site + accept), the
// random start N more; runSweeps stops before a sweep could cross the cap.
// Different seeds start at unrelated points of the 2^128 − 1 cycle; K such
// runs of ≤ RNG_DRAW_CAP draws overlap with probability < K²·2^50 / 2^127.
export const RNG_DRAW_CAP = 2 ** 50; // ≈ 1.13e15 random numbers per run
if (!(RNG_DRAW_CAP < XOSHIRO_STREAM_LENGTH && RNG_DRAW_CAP <= 2 ** 53)) throw new Error('RNG_DRAW_CAP too large');
export const RNG_NAME = 'xoshiro128**';
export const maxDrawsPerSweep = (lat) => 2 * lat.N;
// Sweeps this run may still do without risking the cap.
export function sweepsLeft(sim) {
  return Math.max(0, Math.floor((RNG_DRAW_CAP - sim.rng.draws()) / maxDrawsPerSweep(sim.lat)));
}
// stream: live run 0, scan point i → i + 1 (see above).
export function createSim(lat, { J, h, T, init = 'random', seed = 1, stream = 0 }) {
  const rng = xoshiro128ss(seed, stream);
  const s = initSpins(lat, init, rng);
  const sim = {
    lat, s, rng, J, h, T,
    B: bondSum(lat, s), M: magnetization(s), Ms: staggeredMagnetization(lat, s),
    sweeps: 0, accepted: 0, acc: null, capped: false,
  };
  setParams(sim, { J, h, T });
  return sim;
}

// Change J, h or T in place, keeping the current configuration.
export function setParams(sim, { J = sim.J, h = sim.h, T = sim.T }) {
  T = T > 0 ? T : 0; // clamp: negative / NaN → zero-temperature mode
  sim.J = J; sim.h = h; sim.T = T;
  sim.acc = acceptanceTable(sim.lat.z, J, h, T);
}

export const simEnergy = (sim) => -sim.J * sim.B - sim.h * sim.M;

// One sweep = N attempted single-spin flips at uniformly random sites
// (random-site updating satisfies detailed balance step by step). B, M and Ms
// are integers updated incrementally, so the running energy cannot drift.
// Returns the number of accepted flips.
export function sweep(sim) {
  const { s, rng, acc } = sim;
  const { N, z, nbr, sub } = sim.lat;
  const up = z + 1;
  let B = sim.B, M = sim.M, Ms = sim.Ms, a = 0;
  for (let n = 0; n < N; n++) {
    const i = (rng() * N) | 0;
    const o = i * z;
    let sum = 0;
    for (let k = 0; k < z; k++) sum += s[nbr[o + k]];
    const si = s[i];
    const p = acc[(si > 0 ? up : 0) + ((sum + z) >> 1)];
    if (p >= 1 || rng() < p) {
      s[i] = -si;
      B -= 2 * si * sum;
      M -= 2 * si;
      if (sub) Ms -= 2 * si * sub[i];
      a++;
    }
  }
  sim.B = B; sim.M = M; sim.Ms = Ms;
  sim.sweeps++;
  sim.accepted += a;
  return a;
}

// Run up to n sweeps; if rec is given, store per-sweep B, M, Ms, accepted
// flips. Never crosses the random-number cap: if fewer than n sweeps are
// left, it does those, sets sim.capped and returns the number done.
export function newRecord(n) {
  return { B: new Int32Array(n), M: new Int32Array(n), Ms: new Int32Array(n), A: new Int32Array(n), k: 0 };
}
export function runSweeps(sim, n, rec = null) {
  const left = sweepsLeft(sim);
  if (n > left) { n = left; sim.capped = true; }
  for (let t = 0; t < n; t++) {
    const a = sweep(sim);
    if (rec) {
      const k = rec.k++;
      rec.B[k] = sim.B; rec.M[k] = sim.M; rec.Ms[k] = sim.Ms; rec.A[k] = a;
    }
  }
  return n;
}

// ---------------------------------------------------------------------------
// Which order parameter / susceptibility to show.
//  * h = 0 ferromagnet: <|m|>, not <m>. A finite lattice at h = 0 tunnels
//    between +m and -m, so <m> -> 0 at every T given enough time.
//    Susceptibility: χ' = βN(<m²> - <|m|>²), the standard finite-size
//    estimator (its peak locates T_c; it stays finite below T_c).
//  * Bipartite antiferromagnet: staggered <|m_s|> (sublattice sign (-1)^{x+y});
//    uniform χ = βN<m²> at h = 0 (⟨m⟩ = 0 by symmetry).
//  * h ≠ 0 or J = 0: the field fixes the sign: <m>, and χ = βN(<m²> - <m>²).
// ---------------------------------------------------------------------------
export function observableMode(geom, J, h) {
  const bip = GEOMETRIES[geom].bipartite;
  let order;
  if (J < 0 && bip) order = 'ams';
  else if (h === 0) order = 'am';
  else order = 'm';
  let chi;
  if (h !== 0) chi = 'conn';
  else if (J > 0) chi = 'connAbs';
  else chi = 'full';
  return { order, chi };
}
export const ORDER_LABEL = { am: '⟨|m|⟩', m: '⟨m⟩', ams: '⟨|m_s|⟩' };
export const ORDER_TEX = { am: '\\langle|m|\\rangle', m: '\\langle m\\rangle', ams: '\\langle|m_s|\\rangle' };
export const CHI_LABEL = {
  connAbs: "χ'/N = β(⟨M²⟩−⟨|M|⟩²)/N",
  full: 'χ/N = β⟨M²⟩/N',
  conn: 'χ/N = β(⟨M²⟩−⟨M⟩²)/N',
};

// Analyse a recorded series (from index `start` on). Error bars: binned
// jackknife with bins >= 5 tau_int long (at most 50 bins); flagged unreliable
// if that leaves fewer than 8 bins or the tau window did not converge.
export function analyzeSeries(rec, lat, { J, h, T }, start = 0, end = rec.k ?? rec.B.length) {
  const N = lat.N, beta = 1 / T;
  const n = Math.max(0, end - start);
  const mode = observableMode(lat.geom, J, h);
  if (n < 16) return { n, mode, ok: false };
  const e = new Float64Array(n), e2 = new Float64Array(n);
  const m = new Float64Array(n), am = new Float64Array(n), m2 = new Float64Array(n);
  const ams = new Float64Array(n);
  let accSum = 0;
  for (let t = 0; t < n; t++) {
    const k = start + t;
    const ev = (-J * rec.B[k] - h * rec.M[k]) / N;
    const mv = rec.M[k] / N;
    e[t] = ev; e2[t] = ev * ev;
    m[t] = mv; am[t] = Math.abs(mv); m2[t] = mv * mv;
    ams[t] = Math.abs(rec.Ms[k] / N);
    if (rec.A) accSum += rec.A[k];
  }
  const orderSeries = { am, m, ams }[mode.order];
  const tauE = autocorrTime(e), tauO = autocorrTime(orderSeries), tauM2 = autocorrTime(m2);
  const tauMax = Math.max(tauE.tau, tauO.tau, tauM2.tau);
  let binLen = Math.max(Math.ceil(5 * tauMax), Math.ceil(n / 50));
  let reliable = tauE.converged && tauO.converged && tauM2.converged;
  if (n / binLen < 8) { binLen = Math.floor(n / 8); reliable = false; }

  const cols = { e, e2, m, am, m2, ams };
  const jk = (f) => binnedJackknife(cols, f, binLen);
  const eRes = jk((q) => q.e);
  const oRes = jk((q) => q[mode.order]);
  // C = β²<δE²> and χ = β<δM²> need a finite β: undefined in zero-T mode.
  const zeroT = !(T > 0);
  const undef = { value: NaN, err: NaN, nBins: 0 };
  const cRes = zeroT ? undef : jk((q) => beta * beta * N * (q.e2 - q.e * q.e));
  const chiF = {
    connAbs: (q) => beta * N * (q.m2 - q.am * q.am),
    full: (q) => beta * N * q.m2,
    conn: (q) => beta * N * (q.m2 - q.m * q.m),
  }[mode.chi];
  const chiRes = zeroT ? undef : jk(chiF);
  return {
    ok: true, n, mode, T, beta, zeroT,
    e: eRes, c: cRes, order: oRes, chi: chiRes,
    tauE: tauE.tau, tauO: tauO.tau, tauMax,
    nEff: n / (2 * tauMax), binLen, nBins: Math.floor(n / binLen), reliable,
    acc: rec.A ? accSum / (n * N) : NaN,
  };
}

// ---------------------------------------------------------------------------
// Exact references
// ---------------------------------------------------------------------------

// 2D square lattice, J > 0, h = 0, infinite lattice (Onsager 1944; m: Yang 1952).
export const ONSAGER_TC = 2 / Math.log(1 + Math.SQRT2); // 2.269185… J/k_B
// 2D triangular lattice ferromagnet, h = 0: T_c = 4J / ln 3 (Houtappel 1950).
export const TRIANGULAR_TC = 4 / Math.log(3); // 3.640957… J/k_B
// 3D simple cubic, h = 0: no exact solution. Monte Carlo + finite-size
// scaling gives K_c = J/k_B T_c = 0.2216546(10) (Blöte, Luijten, Heringa
// 1995, arXiv:cond-mat/9509016), so T_c = 4.51152… J/k_B.
export const CUBIC_KC = 0.2216546;
export const CUBIC_TC = 1 / CUBIC_KC;

export function onsagerM(T, J = 1) {
  if (T >= ONSAGER_TC * J) return 0;
  const sh = Math.sinh((2 * J) / T);
  return Math.pow(1 - Math.pow(sh, -4), 1 / 8);
}

// Complete elliptic integral of the first kind K(k) (modulus k) via the AGM.
export function ellipticK(k) {
  let a = 1, b = Math.sqrt(Math.max(0, 1 - k * k));
  for (let i = 0; i < 60 && Math.abs(a - b) > 1e-16 * a; i++) {
    const an = 0.5 * (a + b);
    b = Math.sqrt(a * b);
    a = an;
  }
  return Math.PI / (2 * a);
}

// Energy per spin: u = -J coth(2βJ) [1 + (2/π)(2 tanh²(2βJ) - 1) K(k)],
// k = 2 sinh(2βJ)/cosh²(2βJ). Limits: u(0) = -2J, u(T_c) = -√2 J,
// u ≈ -2βJ² at high T (checked in the tests).
export function onsagerU(T, J = 1) {
  const x = (2 * J) / T;
  const t2 = Math.tanh(x) ** 2;
  const coth = 1 / Math.tanh(x);
  const a = 2 * t2 - 1;
  if (Math.abs(a) < 1e-13) return -J * coth; // at T_c: (2t²-1)K -> 0
  const k = Math.min(1, (2 * Math.sinh(x)) / Math.cosh(x) ** 2);
  return -J * coth * (1 + (2 / Math.PI) * a * ellipticK(k));
}
// Specific heat per spin by central difference of u(T) (log-divergent at T_c).
export function onsagerC(T, J = 1) {
  const d = 1e-4 * T;
  return (onsagerU(T + d, J) - onsagerU(T - d, J)) / (2 * d);
}

// 1D periodic chain of N spins, exact at finite N (transfer matrix):
// Z_N = λ+^N + λ-^N,  λ± = e^{K} cosh H ± sqrt(e^{2K} sinh² H + e^{-2K}),
// K = βJ, H = βh. Observables from derivatives of ln Z (central differences).
export function chainLnZ(N, K, H) {
  const a = Math.exp(K) * Math.cosh(H);
  const r = Math.sqrt(Math.exp(2 * K) * Math.sinh(H) ** 2 + Math.exp(-2 * K));
  const lp = a + r, lm = a - r;
  return N * Math.log(lp) + Math.log1p(Math.pow(lm / lp, N));
}
export function chainExact(N, J, h, T) {
  const b = 1 / T;
  const f = (beta, H) => chainLnZ(N, beta * J, H);
  const db = 1e-5 * b, db2 = 2e-3 * b;
  const H0 = b * h;
  // U = -∂lnZ/∂β at fixed J, h (H = βh moves with β)
  const lnZ = (beta) => f(beta, beta * h);
  const U = -(lnZ(b + db) - lnZ(b - db)) / (2 * db);
  const d2 = (lnZ(b + db2) - 2 * lnZ(b) + lnZ(b - db2)) / (db2 * db2);
  const C = b * b * d2;
  // <M> = ∂lnZ/∂H, <δM²> = ∂²lnZ/∂H² at fixed β
  const dH = 1e-5, dH2 = 2e-3;
  const Mmean = (f(b, H0 + dH) - f(b, H0 - dH)) / (2 * dH);
  const varM = (f(b, H0 + dH2) - 2 * f(b, H0) + f(b, H0 - dH2)) / (dH2 * dH2);
  return { e: U / N, c: C / N, m: Mmean / N, chiConn: (b * varM) / N };
}

// Free spins (J = 0), finite N, any lattice. p = P(s = +1) = e^{βh}/(2cosh βh).
export function freeExact(N, h, T) {
  const b = 1 / T, x = b * h;
  const t = Math.tanh(x), sech2 = 1 - t * t;
  const p = 0.5 * (1 + t);
  const pmf = binomialPmf(N, p);
  let am = 0;
  for (let k = 0; k <= N; k++) am += (Math.abs(2 * k - N) / N) * pmf[k];
  const m2 = (N * sech2 + N * N * t * t) / (N * N); // <(M/N)²>
  return {
    e: -h * t, c: x * x * sech2, m: t, am,
    chi: { conn: b * sech2, full: b * N * m2, connAbs: b * N * (m2 - am * am) },
  };
}

// Exact references available for the current model, as functions of T.
// Returns { kind, e?, c?, order?, chi?, Tc?, TcExact? } (each a function
// T -> number). All functions return NaN for T <= 0 (zero-temperature mode)
// instead of evaluating 1/0; the T = 0 energy is groundStateEnergy().
export function exactReferences(geom, N, J, h) {
  const refs = exactReferencesRaw(geom, N, J, h);
  for (const k of ['e', 'c', 'order', 'chi']) {
    const f = refs[k];
    if (f) refs[k] = (T) => (T > 0 ? f(T) : NaN);
  }
  return refs;
}

function exactReferencesRaw(geom, N, J, h) {
  const mode = observableMode(geom, J, h);
  if (J === 0) {
    return {
      kind: `free spins, exact at N = ${N}`,
      e: (T) => freeExact(N, h, T).e,
      c: (T) => freeExact(N, h, T).c,
      order: mode.order === 'm' ? (T) => freeExact(N, h, T).m : mode.order === 'am' ? (T) => freeExact(N, h, T).am : null,
      chi: (T) => freeExact(N, h, T).chi[mode.chi],
    };
  }
  if (geom === 'chain') {
    const ex = (T) => chainExact(N, J, h, T);
    return {
      kind: `1D transfer matrix, exact at N = ${N}`,
      e: (T) => ex(T).e,
      c: (T) => ex(T).c,
      order: mode.order === 'm' ? (T) => ex(T).m : null,
      chi: mode.chi === 'conn' || mode.chi === 'full' ? (T) => ex(T).chiConn : null,
    };
  }
  if (geom === 'square' && h === 0) {
    // J < 0 on a bipartite lattice maps onto J > 0 by flipping one sublattice:
    // same e, c; |m_s| plays the role of |m|.
    const Ja = Math.abs(J);
    return {
      kind: 'Onsager, infinite lattice',
      e: (T) => onsagerU(T, Ja),
      c: (T) => onsagerC(T, Ja),
      order: (T) => onsagerM(T, Ja),
      chi: null,
      Tc: ONSAGER_TC * Ja,
      TcExact: true,
    };
  }
  if (geom === 'triangular' && h === 0 && J > 0) {
    return { kind: 'triangular ferromagnet', Tc: TRIANGULAR_TC * J, TcExact: true };
  }
  if (geom === 'cubic' && h === 0) {
    // bipartite: the antiferromagnet maps onto the ferromagnet, same T_c
    return { kind: '3D simple cubic (T_c from Monte Carlo; no exact solution)', Tc: CUBIC_TC * Math.abs(J), TcExact: false };
  }
  return { kind: null };
}

// Ground-state energy per spin, where simple. Null if not.
export function groundStateEnergy(geom, J, h) {
  const z = GEOMETRIES[geom].z;
  if (J >= 0) return -(z / 2) * J - Math.abs(h);
  if (GEOMETRIES[geom].bipartite) {
    // Néel (M = 0) vs saturated; Ising AF has no intermediate ground state.
    return Math.min(-(z / 2) * -J, (z / 2) * -J - Math.abs(h));
  }
  // Triangular antiferromagnet at h = 0: every triangle has exactly one
  // unsatisfied bond, E/N = -|J| (frustration; S(T→0) > 0, Wannier 1950).
  return h === 0 ? J : null;
}
