// Web Worker for the Ising page: runs the Metropolis sweeps off the UI thread.
// Two independent instances are used by ising.js:
//   live — holds one lattice; 'advance' does k sweeps and posts the spins and
//          the per-sweep series back (request/response, so the UI sets pace).
//   scan — 'scan' loops over temperatures and posts each analysed point as
//          it finishes; the page stops a scan by terminating the worker.
// Random numbers: the live lattice uses stream 0 of the seed, scan point i
// stream i + 1 (disjoint xoshiro128** streams; see ising-model.js).

import {
  buildLattice, createSim, setParams, runSweeps, newRecord, analyzeSeries,
  sweepsLeft, maxDrawsPerSweep, RNG_DRAW_CAP,
} from './ising-model.js?v=20261211d'; // version tag: see ising.html

let sim = null;

function snapshot() {
  return {
    spins: sim.s.slice(), sweeps: sim.sweeps,
    draws: sim.rng.draws(), stream: sim.rng.stream, capped: sim.capped,
  };
}

self.onmessage = (ev) => {
  const msg = ev.data;
  switch (msg.type) {
    case 'init': {
      const lat = buildLattice(msg.geom, msg.L);
      sim = createSim(lat, { ...msg, stream: 0 });
      const snap = snapshot();
      self.postMessage({ type: 'frame', tag: msg.tag, ...snap, rec: null }, [snap.spins.buffer]);
      break;
    }
    case 'params': {
      if (sim) setParams(sim, msg);
      break;
    }
    case 'advance': {
      if (!sim) break;
      const n = Math.min(msg.sweeps, sweepsLeft(sim));
      if (n < msg.sweeps) sim.capped = true;
      const rec = newRecord(n);
      runSweeps(sim, n, rec);
      const snap = snapshot();
      self.postMessage(
        { type: 'frame', tag: msg.tag, ...snap, rec },
        [snap.spins.buffer, rec.B.buffer, rec.M.buffer, rec.Ms.buffer, rec.A.buffer],
      );
      break;
    }
    case 'scan': {
      const { geom, L, J, h, Ts, nEq, nMeas, seed, init } = msg;
      const lat = buildLattice(geom, L);
      // Refuse up front rather than silently truncating a point.
      const worst = lat.N + maxDrawsPerSweep(lat) * (nEq + nMeas);
      if (worst > RNG_DRAW_CAP) {
        self.postMessage({ type: 'scan-error', runId: msg.runId,
          message: `a point could need up to ${worst.toExponential(2)} random numbers, above the per-run cap of 2^50` });
        break;
      }
      for (let i = 0; i < Ts.length; i++) {
        const T = Ts[i];
        // Fresh run per temperature on its own random-number stream (i + 1):
        // points share no random numbers, and each is reproducible on its own.
        const s = createSim(lat, { J, h, T, init, seed, stream: i + 1 });
        runSweeps(s, nEq);
        const rec = newRecord(nMeas);
        runSweeps(s, nMeas, rec);
        const res = analyzeSeries(rec, lat, { J, h, T });
        res.draws = s.rng.draws();
        res.stream = s.rng.stream;
        self.postMessage({ type: 'point', runId: msg.runId, index: i, total: Ts.length, res });
      }
      self.postMessage({ type: 'scan-done', runId: msg.runId });
      break;
    }
    default:
      break;
  }
};
