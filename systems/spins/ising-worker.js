// Web Worker for the Ising page: runs the Metropolis sweeps off the UI thread.
// Two independent instances are used by ising.js:
//   live — holds one lattice; 'advance' does k sweeps and posts the spins and
//          the per-sweep series back (request/response, so the UI sets pace).
//   scan — 'scan' loops over temperatures and posts each analysed point as
//          it finishes; the page stops a scan by terminating the worker.

import {
  buildLattice, createSim, setParams, runSweeps, newRecord, analyzeSeries, deriveSeed,
} from './ising-model.js?v=20261211c'; // version tag: see ising.html

let sim = null;

function snapshot() {
  return { spins: sim.s.slice(), sweeps: sim.sweeps };
}

self.onmessage = (ev) => {
  const msg = ev.data;
  switch (msg.type) {
    case 'init': {
      const lat = buildLattice(msg.geom, msg.L);
      sim = createSim(lat, msg);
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
      const rec = newRecord(msg.sweeps);
      runSweeps(sim, msg.sweeps, rec);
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
      for (let i = 0; i < Ts.length; i++) {
        const T = Ts[i];
        // Fresh, independently seeded run per temperature: points are
        // statistically independent and each is reproducible on its own.
        const s = createSim(lat, { J, h, T, init, seed: deriveSeed(seed, i) });
        runSweeps(s, nEq);
        const rec = newRecord(nMeas);
        runSweeps(s, nMeas, rec);
        const res = analyzeSeries(rec, lat, { J, h, T });
        self.postMessage({ type: 'point', runId: msg.runId, index: i, total: Ts.length, res });
      }
      self.postMessage({ type: 'scan-done', runId: msg.runId });
      break;
    }
    default:
      break;
  }
};
