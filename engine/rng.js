// Seeded PRNG: mulberry32. One 32-bit word of state, period exactly 2^32 —
// fine for short runs and fully reproducible from the seed shown in the UI.
// All its seeds lie on ONE cycle of 2^32 outputs, so long runs or many
// differently seeded runs can reuse each other's numbers: for long Monte
// Carlo runs use xoshiro128ss below instead.

export function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// xoshiro128** 1.1 — D. Blackman & S. Vigna, "Scrambled linear pseudorandom
// number generators", ACM Trans. Math. Softw. 47(4), 1–32 (2021),
// doi:10.1145/3460772; reference code prng.di.unimi.it/xoshiro128starstar.c
// (next() and jump() below are line-for-line ports of it).
//
// Used where a run consumes many random numbers (Ising Metropolis):
//  * 128-bit state, period exactly 2^128 − 1 for every nonzero state.
//  * jump() = exactly 2^64 calls to next(). Stream k of a seed starts k jumps
//    after the seeded state, so streams 0, 1, 2, … of one seed are disjoint
//    blocks of 2^64 consecutive outputs: as long as each run draws fewer than
//    2^64 numbers (enforced by the callers' draw caps), runs given different
//    streams provably never share a single random number.
// Both properties were verified exactly (GF(2) matrix powers of the state
// transition: orbit length = 2^128 − 1 against all nine prime factors, and
// jump() == T^(2^64)); tests/ising.checks.js pins the outputs to those
// reference values.
//
// The returned function also counts its draws: rng.draws() (exact up to 2^53).
export const XOSHIRO_STREAM_LENGTH = 2 ** 64; // outputs between stream starts
const JUMP = [0x8764000b, 0xf542d2d3, 0x6fa035c3, 0x77f2db5b];

export function xoshiro128ss(seed, stream = 0) {
  // Seed expansion: four distinct counter values through the fmix32 bijection,
  // so the 128-bit state is never all zero for any 32-bit seed (guard kept).
  let x = seed >>> 0;
  const w = [];
  for (let k = 0; k < 4; k++) {
    x = (x + 0x9E3779B9) >>> 0;
    let z = Math.imul(x ^ (x >>> 16), 0x85EBCA6B);
    z = Math.imul(z ^ (z >>> 13), 0xC2B2AE35);
    w.push((z ^ (z >>> 16)) | 0);
  }
  if (!(w[0] | w[1] | w[2] | w[3])) w[0] = 1;
  let [s0, s1, s2, s3] = w;

  function next() {
    const t1 = Math.imul(s1, 5);
    const r = Math.imul((t1 << 7) | (t1 >>> 25), 9);
    const t = s1 << 9;
    s2 ^= s0; s3 ^= s1; s1 ^= s2; s0 ^= s3; s2 ^= t;
    s3 = (s3 << 11) | (s3 >>> 21);
    return r >>> 0;
  }
  function jump() {
    let j0 = 0, j1 = 0, j2 = 0, j3 = 0;
    for (let i = 0; i < 4; i++) {
      for (let b = 0; b < 32; b++) {
        if (JUMP[i] & (1 << b)) { j0 ^= s0; j1 ^= s1; j2 ^= s2; j3 ^= s3; }
        next();
      }
    }
    s0 = j0; s1 = j1; s2 = j2; s3 = j3;
  }
  const nStream = Math.max(0, Math.floor(stream) || 0);
  for (let k = 0; k < nStream; k++) jump();

  let n = 0;
  const rng = () => { n++; return next() / 4294967296; };
  rng.draws = () => n;
  rng.raw = next; // uint32 outputs, for tests only (not counted)
  rng.stream = nStream;
  return rng;
}

// Hash an arbitrary string to a 32-bit seed (xmur3 finalizer), so users can
// type words as seeds.
export function seedFromString(str) {
  let h = 1779033703 ^ str.length;
  for (let i = 0; i < str.length; i++) {
    h = Math.imul(h ^ str.charCodeAt(i), 3432918353);
    h = (h << 13) | (h >>> 19);
  }
  h = Math.imul(h ^ (h >>> 16), 2246822507);
  h = Math.imul(h ^ (h >>> 13), 3266489909);
  return (h ^ (h >>> 16)) >>> 0;
}

export function parseSeed(text) {
  const t = String(text).trim();
  if (/^\d+$/.test(t)) return Number(t) >>> 0;
  return seedFromString(t);
}

export function randomSeed() {
  return (Math.random() * 4294967296) >>> 0;
}
