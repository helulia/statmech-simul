// Error analysis for correlated Markov-chain Monte Carlo time series.
//
// Successive MC samples are correlated, so the naive error sqrt(var/n) is too
// small by a factor sqrt(2 tau_int). Two tools:
//   - autocorrTime: integrated autocorrelation time with Sokal's automatic
//     window (A. Sokal, "Monte Carlo methods in statistical mechanics", 1996):
//     tau_int = 1/2 + sum_{t=1}^{W} rho(t), W = smallest t with t >= c*tau_int(t).
//     Convention: Var(mean) = 2 tau_int * sigma^2 / n, so uncorrelated data
//     gives tau_int = 1/2 and n_eff = n / (2 tau_int) = n.
//   - binnedJackknife: cut the series into bins much longer than tau_int (so
//     bin averages are ~independent), then jackknife over bins. Works for
//     nonlinear estimators such as C = beta^2 N (<e^2> - <e>^2).

export function autocorrTime(x, { c = 6, maxLag } = {}) {
  const n = x.length;
  if (n < 4) return { tau: 0.5, window: 0, converged: false };
  let m = 0;
  for (let i = 0; i < n; i++) m += x[i];
  m /= n;
  let c0 = 0;
  for (let i = 0; i < n; i++) { const d = x[i] - m; c0 += d * d; }
  c0 /= n;
  if (!(c0 > 0)) return { tau: 0.5, window: 0, converged: true }; // frozen series
  const tMax = Math.min(maxLag ?? Math.floor(n / 2), n - 1);
  let tau = 0.5;
  for (let t = 1; t <= tMax; t++) {
    let s = 0;
    for (let i = 0; i + t < n; i++) s += (x[i] - m) * (x[i + t] - m);
    tau += s / ((n - t) * c0);
    if (t >= c * tau) return { tau: Math.max(0.5, tau), window: t, converged: true };
  }
  // Window never closed: the series is shorter than ~c*tau. Report what we
  // have, flagged — the true tau is at least this large.
  return { tau: Math.max(0.5, tau), window: tMax, converged: false };
}

// cols: { name: ArrayLike<number> } all of equal length n.
// f(means) -> number, where means = { name: average over the selected samples }.
// binLen: samples per bin (choose >= ~5 tau_int). Returns { value, err, nBins }.
export function binnedJackknife(cols, f, binLen) {
  const names = Object.keys(cols);
  const n = cols[names[0]].length;
  const b = Math.max(1, Math.floor(binLen));
  const nBins = Math.floor(n / b);
  if (nBins < 2) {
    const means = {};
    for (const k of names) { let s = 0; for (let i = 0; i < n; i++) s += cols[k][i]; means[k] = s / n; }
    return { value: f(means), err: NaN, nBins };
  }
  const use = nBins * b; // drop the incomplete last bin
  const binSum = {}, total = {};
  for (const k of names) {
    const x = cols[k], bs = new Float64Array(nBins);
    let tot = 0;
    for (let j = 0; j < nBins; j++) {
      let s = 0;
      for (let i = j * b; i < (j + 1) * b; i++) s += x[i];
      bs[j] = s; tot += s;
    }
    binSum[k] = bs; total[k] = tot;
  }
  const full = {};
  for (const k of names) full[k] = total[k] / use;
  const value = f(full);
  const theta = new Float64Array(nBins);
  const loo = {};
  for (let j = 0; j < nBins; j++) {
    for (const k of names) loo[k] = (total[k] - binSum[k][j]) / (use - b);
    theta[j] = f(loo);
  }
  let tb = 0;
  for (let j = 0; j < nBins; j++) tb += theta[j];
  tb /= nBins;
  let ss = 0;
  for (let j = 0; j < nBins; j++) ss += (theta[j] - tb) ** 2;
  return { value, err: Math.sqrt(((nBins - 1) / nBins) * ss), nBins };
}
