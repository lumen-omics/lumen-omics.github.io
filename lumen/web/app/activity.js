// Activity of pathways and transcription factors: the linear models of decoupler, one value per cell and source.
import * as L from './core.js';

/** The weights of a network over the genes of a dataset. Sources with fewer than `least` genes are left out. */
export function design(net, kind, names, cells, least = 5) {
  const used = [], at = new Map();
  names.forEach((g, j) => { if (cells[j] > 0) { at.set(g.toUpperCase(), used.length); used.push(j); } });
  const row = net.genes.map((g) => at.get(g.toUpperCase()) ?? -1), sources = [];
  for (const [name, [genes, weight]] of Object.entries(net[kind].sets)) {
    const r = [], w = [];
    genes.forEach((g, i) => { if (row[g] >= 0) { r.push(row[g]); w.push(weight[i]); } });
    if (new Set(r).size >= least) sources.push({ name, r, w });
  }
  return { used, sources };
}

function inverse(a, n) {
  const m = Array.from({ length: n }, (_, i) => Float64Array.from({ length: 2 * n }, (_, j) => (j < n ? a[i * n + j] : +(j - n === i))));
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.abs(m[r][c]) > Math.abs(m[p][c])) p = r;
    if (Math.abs(m[p][c]) < 1e-12) throw Error('Two sources have the same genes in this dataset. Score one source at a time instead.');
    [m[c], m[p]] = [m[p], m[c]];
    const d = m[c][c];
    for (let j = 0; j < 2 * n; j++) m[c][j] /= d;
    for (let r = 0; r < n; r++) if (r !== c) { const f = m[r][c]; if (f) for (let j = 0; j < 2 * n; j++) m[r][j] -= f * m[c][j]; }
  }
  return Float64Array.from({ length: n * n }, (_, i) => m[Math.floor(i / n)][n + (i % n)]);
}

/** Calls show(first source, number of sources, t values of every cell) for one batch of sources after the other. */
export function scores(E, csc, { used, sources }, { together = false, batch = 32, show, tick } = {}) {
  const n = csc.n, g = used.length, all = sources.length, size = together ? all : batch;
  if (g <= all + 1) throw Error('There are too few genes for this model.');
  const ip = new BigInt64Array(g + 1), total = new Float64Array(n), square = new Float64Array(n);
  used.forEach((j, q) => {
    const a = Number(csc.ip[j]), b = Number(csc.ip[j + 1]);
    ip[q + 1] = ip[q] + BigInt(b - a);
    for (let e = a; e < b; e++) { const v = csc.d[e]; total[csc.ix[e]] += v; square[csc.ix[e]] += v * v; }
  });
  const len = Number(ip[g]), same = len === csc.ix.length && used.every((j, q) => j === q || csc.ip[j] === ip[q]);
  let ix = csc.ix, d = csc.d;
  if (!same) { ix = new Int32Array(len); d = new Float32Array(len); used.forEach((j, q) => { const a = Number(csc.ip[j]), b = Number(csc.ip[j + 1]); ix.set(csc.ix.subarray(a, b), Number(ip[q])); d.set(csc.d.subarray(a, b), Number(ip[q])); }); }
  for (let i = 0; i < n; i++) square[i] -= (total[i] * total[i]) / g;
  E.scope(() => {
    const P = E.i64(ip), X = E.i32(ix), V = E.f32(d), one = E.f32(new Float32Array(g).fill(1));
    for (let lo = 0; lo < all; lo += size) E.scope(() => {
      const k = Math.min(size, all - lo), w = new Float64Array(g * k), ss = new Float64Array(k);
      for (let c = 0; c < k; c++) {
        const { r, w: v } = sources[lo + c]; let mean = 0;
        r.forEach((q, i) => (w[q * k + c] = v[i]));
        for (let q = 0; q < g; q++) mean += w[q * k + c] / g;
        for (let q = 0; q < g; q++) { w[q * k + c] -= mean; ss[c] += w[q * k + c] ** 2; }
      }
      const W = E.f32(Float32Array.from(w)), O = E.f32(n * k);
      E.K.project_genes(0, n, g, P, X, V, one, k, W, O);
      const t = O.copy();
      if (!together) {
        for (let i = 0; i < n; i++) for (let c = 0; c < k; c++) {
          const r = square[i] > 0 && ss[c] > 0 ? t[i * k + c] / Math.sqrt(ss[c] * square[i]) : 0;
          t[i * k + c] = r * Math.sqrt((g - 2) / Math.max(1e-16, 1 - r * r));
        }
      } else {
        const cross = new Float64Array(k * k), beta = new Float64Array(k);
        for (let q = 0; q < g; q++) for (let a = 0; a < k; a++) { const u = w[q * k + a]; if (u) for (let b = 0; b < k; b++) cross[a * k + b] += u * w[q * k + b]; }
        const back = inverse(cross, k);
        for (let i = 0; i < n; i++) {
          let rest = square[i];
          for (let a = 0; a < k; a++) { let s = 0; for (let b = 0; b < k; b++) s += back[a * k + b] * t[i * k + b]; beta[a] = s; rest -= s * t[i * k + a]; }
          const v = rest / (g - k - 1);
          for (let a = 0; a < k; a++) t[i * k + a] = v > 0 ? beta[a] / Math.sqrt(v * back[a * k + a]) : 0;
        }
      }
      show(lo, k, t);
      tick?.((lo + k) / all);
    });
  });
}

/** Scores of every source: mean per group, spatial pattern when a graph is given, and the cell values of those to draw. */
export function activity(E, csc, plan, { together, codes, m, graph, top = 3, always = [], tick } = {}) {
  const { sources } = plan, n = csc.n, all = sources.length, mean = new Float64Array(m * all), size = new Float64Array(m), spread = new Float64Array(all), middle = new Float64Array(all), space = [];
  for (const c of codes) if (c < m) size[c]++;
  const kept = new Map(), whole = all <= 40;
  const look = (lo, k, t) => {
    for (let c = 0; c < k; c++) {
      let s = 0, ss = 0;
      for (let i = 0; i < n; i++) { const v = t[i * k + c]; s += v; ss += v * v; if (codes[i] < m) mean[codes[i] * all + lo + c] += v; }
      middle[lo + c] = s / n; spread[lo + c] = Math.sqrt(Math.max(0, ss / n - (s / n) ** 2));
      if (whole) kept.set(lo + c, Float32Array.from({ length: n }, (_, i) => t[i * k + c]));
    }
    if (graph) {
      const d = new Float32Array(n * k), ix = new Int32Array(n * k), ip = BigInt64Array.from({ length: k + 1 }, (_, c) => BigInt(c * n));
      for (let c = 0; c < k; c++) for (let i = 0; i < n; i++) { d[c * n + i] = t[i * k + c]; ix[c * n + i] = i; }
      for (const r of L.spatialGenes(E, graph, { n, g: k, ip, ix, d })) space[lo + r.gene] = r;
    }
  };
  scores(E, csc, plan, { together, show: look, tick: (f) => tick?.(0.8 * f) });
  for (let c = 0; c < m; c++) for (let s = 0; s < all; s++) mean[c * all + s] /= size[c] || 1;
  const scaled = new Float64Array(m * all);
  for (let s = 0; s < all; s++) { let a = 0, b = 0; for (let c = 0; c < m; c++) { a += mean[c * all + s] / m; b += mean[c * all + s] ** 2 / m; } const sd = Math.sqrt(Math.max(0, b - a * a)); for (let c = 0; c < m; c++) scaled[c * all + s] = sd > 1e-9 ? (mean[c * all + s] - a) / sd : 0; }
  const wanted = new Set(always.map((a) => a.toUpperCase())), lead = new Set();
  sources.forEach((s, i) => wanted.has(s.name.toUpperCase()) && lead.add(i));
  for (let c = 0; c < m; c++) {
    // Leaders differ most from the other cells, in units of the spread between cells.
    const gap = Float64Array.from({ length: all }, (_, s) => (spread[s] > 1e-9 && size[c] && size[c] < n ? (mean[c * all + s] - middle[s]) / spread[s] : -Infinity));
    for (const s of [...gap.keys()].sort((a, b) => gap[b] - gap[a]).slice(0, top)) if (gap[s] > 0) lead.add(s);
  }
  const draw = whole ? [...sources.keys()] : [...lead].slice(0, 60);
  if (!whole && draw.length) scores(E, csc, { used: plan.used, sources: draw.map((s) => sources[s]) }, { show: (lo, k, t) => { for (let c = 0; c < k; c++) kept.set(draw[lo + c], Float32Array.from({ length: n }, (_, i) => t[i * k + c])); }, tick: (f) => tick?.(0.8 + 0.2 * f) });
  return { mean, scaled, middle, spread, size, space, draw, kept };
}
