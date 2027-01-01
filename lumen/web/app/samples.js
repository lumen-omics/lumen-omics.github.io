// Comparing samples, naming cells and testing differences. Runs in the worker, on the Blood engine where data are large.
import { sf, bh, median, kmeans } from './core.js';

// ------------------------------------------------------------------ distributions

const lgamma = (x) => {
  if (x < 12) { let s = 0; while (x < 12) s -= Math.log(x++); return s + lgamma(x); }
  const y = 1 / (x * x);
  return (x - 0.5) * Math.log(x) - x + 0.9189385332046727 + (1 / 12 - y * (1 / 360 - y * (1 / 1260 - y / 1680))) / x;
};
const digamma = (x) => { let s = 0; while (x < 12) s -= 1 / x++; const y = 1 / (x * x); return s + Math.log(x) - 0.5 / x - y * (1 / 12 - y * (1 / 120 - y * (1 / 252 - y / 240))); };
const trigamma = (x) => { let s = 0; while (x < 12) { s += 1 / (x * x); x++; } const y = 1 / (x * x); return s + 1 / x + y / 2 + (y / x) * (1 / 6 - y * (1 / 30 - y * (1 / 42 - y / 30))); };
const tetragamma = (x) => { let s = 0; while (x < 12) { s -= 2 / x ** 3; x++; } const y = 1 / (x * x); return s - y - y / x - y * y * (1 / 2 - y * (1 / 6 - y * (1 / 6 - y * 0.3))); };
/** Solve trigamma(x) = y by Newton's method on 1/trigamma, as limma does. */
function trigammaInverse(y) {
  if (y > 1e7) return 1 / Math.sqrt(y);
  if (y < 1e-6) return 1 / y;
  let x = 0.5 + 1 / y;
  for (let i = 0; i < 50; i++) { const t = trigamma(x), d = (t * (1 - t / y)) / tetragamma(x); x += d; if (-d / x < 1e-10) break; }
  return x;
}
/** Regularised incomplete beta function by continued fraction. */
function ibeta(x, a, b) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  if (x > (a + 1) / (a + b + 2)) return 1 - ibeta(1 - x, b, a);
  const tiny = 1e-300;
  let c = 1, d = 1 - ((a + b) * x) / (a + 1);
  d = 1 / (Math.abs(d) < tiny ? tiny : d);
  let h = d;
  for (let m = 1; m < 500; m++) {
    for (const v of [(m * (b - m) * x) / ((a + 2 * m - 1) * (a + 2 * m)), (-(a + m) * (a + b + m) * x) / ((a + 2 * m) * (a + 2 * m + 1))]) {
      d = 1 + v * d; d = 1 / (Math.abs(d) < tiny ? tiny : d);
      c = 1 + v / c; if (Math.abs(c) < tiny) c = tiny;
      h *= d * c;
    }
    if (Math.abs(d * c - 1) < 1e-15) break;
  }
  return (h * Math.exp(a * Math.log(x) + b * Math.log1p(-x) - lgamma(a) - lgamma(b) + lgamma(a + b))) / a;
}
/** Two-sided p-value of Student's t. */
export const tTest = (t, df) => (df > 1e8 ? Math.min(1, 2 * sf(Math.abs(t))) : ibeta(df / (df + t * t), df / 2, 0.5));

// ------------------------------------------------------------------ linear models on samples

/** Columns of the design: intercept, then B against A, then any blocking variable. */
export function design(group, block) {
  const X = [group.map(() => 1), group.map((g) => +(g === 1))];
  if (block) for (const k of [...new Set(block)].sort().slice(1)) X.push(block.map((b) => +(b === k)));
  return X;
}
function invert(A) {
  const n = A.length, M = A.map((r, i) => [...r, ...r.map((_, j) => +(i === j))]);
  for (let i = 0; i < n; i++) {
    let p = i;
    for (let r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r;
    if (Math.abs(M[p][i]) < 1e-10) return null;
    [M[i], M[p]] = [M[p], M[i]];
    const d = M[i][i];
    for (let c = 0; c < 2 * n; c++) M[i][c] /= d;
    for (let r = 0; r < n; r++) if (r !== i) { const f = M[r][i]; for (let c = 0; c < 2 * n; c++) M[r][c] -= f * M[i][c]; }
  }
  return M.map((r) => r.slice(n));
}
/** Moderated t-tests of the second column of the design for each row of Y (limma's eBayes, Smyth 2004). */
export function moderated(Y, X) {
  const n = X[0].length, p = X.length, V = invert(X.map((a) => X.map((b) => a.reduce((s, v, i) => s + v * b[i], 0)))), df = n - p;
  if (!V) throw Error('The blocking variable and the condition cannot be told apart in these samples.');
  if (df < 1) throw Error('There are too few samples for this comparison: at least one more than the terms of the model.');
  const fit = Y.map((y) => {
    const xy = X.map((c) => c.reduce((s, v, i) => s + v * y[i], 0)), b = V.map((r) => r.reduce((s, v, i) => s + v * xy[i], 0));
    let rss = 0;
    for (let i = 0; i < n; i++) { let e = y[i]; for (let c = 0; c < p; c++) e -= b[c] * X[c][i]; rss += e * e; }
    return { b: b[1], s2: rss / df, mean: y.reduce((a, v) => a + v, 0) / n };
  });
  const m = median(fit.map((f) => f.s2)), floor = 1e-5 * (m || 1), e = fit.map((f) => Math.log(Math.max(f.s2, floor)) - digamma(df / 2) + Math.log(df / 2));
  let d0 = Infinity, s0 = 0;
  const mean = e.reduce((a, v) => a + v, 0) / e.length;
  if (fit.length > 2) {
    const extra = e.reduce((a, v) => a + (v - mean) ** 2, 0) / (e.length - 1) - trigamma(df / 2);
    if (extra > 0) { d0 = 2 * trigammaInverse(extra); s0 = Math.exp(mean + digamma(d0 / 2) - Math.log(d0 / 2)); } else s0 = fit.reduce((a, f) => a + f.s2, 0) / fit.length;
  } else d0 = 0;
  const total = Math.min(d0 + df, df * fit.length);
  const out = fit.map((f) => { const v = d0 === Infinity ? s0 : (d0 * s0 + df * f.s2) / (d0 + df), t = f.b / Math.sqrt(v * V[1][1]); return { effect: f.b, mean: f.mean, t, p: tTest(t, total) }; });
  const q = bh(out.map((o) => o.p));
  out.forEach((o, i) => (o.q = q[i]));
  return Object.assign(out, { d0, s0, df });
}
/** TMM library-size factors (Robinson and Oshlack 2010), with edgeR's defaults. counts[sample][gene]. */
export function tmm(counts) {
  const lib = counts.map((c) => c.reduce((a, v) => a + v, 0)), keep = [...counts[0].keys()].filter((j) => counts.some((c) => c[j] > 0));
  const q75 = counts.map((c, s) => { const v = Float64Array.from(keep, (j) => c[j]).sort(), h = 0.75 * (v.length - 1), k = Math.floor(h); return (v[k] + (h - k) * ((v[k + 1] ?? v[k]) - v[k])) / lib[s]; });
  const mq = q75.reduce((a, v) => a + v, 0) / q75.length;
  let ref = 0;
  if (median(q75) < 1e-20) { let best = -1; counts.forEach((c, s) => { const v = c.reduce((a, x) => a + Math.sqrt(x), 0); if (v > best) { best = v; ref = s; } }); } else q75.forEach((v, s) => { if (Math.abs(v - mq) < Math.abs(q75[ref] - mq)) ref = s; });
  const rank = (x) => { const o = [...x.keys()].sort((a, b) => x[a] - x[b]), r = new Float64Array(x.length); for (let i = 0; i < o.length;) { let k = i; while (k + 1 < o.length && x[o[k + 1]] === x[o[i]]) k++; for (let t = i; t <= k; t++) r[o[t]] = (i + k) / 2 + 1; i = k + 1; } return r; };
  const f = counts.map((o, s) => {
    const r = counts[ref], R = [], A = [], W = [];
    for (const j of keep) {
      if (!o[j] || !r[j]) continue;
      const a = o[j] / lib[s], b = r[j] / lib[ref];
      R.push(Math.log2(a / b)); A.push(Math.log2(a * b) / 2); W.push((lib[s] - o[j]) / lib[s] / o[j] + (lib[ref] - r[j]) / lib[ref] / r[j]);
    }
    if (!R.length || Math.max(...R.map(Math.abs)) < 1e-6) return 1;
    const n = R.length, loL = Math.floor(n * 0.3) + 1, hiL = n + 1 - loL, loS = Math.floor(n * 0.05) + 1, hiS = n + 1 - loS, rr = rank(R), ra = rank(A);
    let a = 0, b = 0;
    for (let i = 0; i < n; i++) if (rr[i] >= loL && rr[i] <= hiL && ra[i] >= loS && ra[i] <= hiS) { a += R[i] / W[i]; b += 1 / W[i]; }
    return b ? 2 ** (a / b) : 1;
  });
  const g = Math.exp(f.reduce((a, v) => a + Math.log(v), 0) / f.length);
  return f.map((v) => v / g);
}
/** log2 counts per million with a prior count, as edgeR's cpm(log = TRUE). Returns [gene][sample]. */
export function logCpm(counts, factor, genes, prior = 2) {
  const lib = counts.map((c, s) => c.reduce((a, v) => a + v, 0) * factor[s]), mean = lib.reduce((a, v) => a + v, 0) / lib.length, add = lib.map((l) => (prior * l) / mean);
  return genes.map((j) => counts.map((c, s) => Math.log2(((c[j] + add[s]) / (lib[s] + 2 * add[s])) * 1e6)));
}

// ------------------------------------------------------------------ samples

/** Counts summed per label: [label][gene]. Labels below 0 are left out. */
export function sums(E, m, lab, k) {
  return E.scope(() => {
    const sum = E.f64(m.g * k), det = E.f64(m.g * k);
    E.K.group_sums(0, m.n, E.i64(m.ip), E.i32(m.ix), E.f32(m.d), E.i32(lab), k, sum, det);
    const s = sum.a;
    return Array.from({ length: k }, (_, c) => Float64Array.from({ length: m.g }, (_, j) => s[j * k + c]));
  });
}
/** Differential expression between conditions, with samples as replicates. */
export function pseudobulk(E, m, sample, k, group, block, { least = 10 } = {}) {
  const size = new Float64Array(k);
  for (const s of sample) if (s >= 0) size[s]++;
  const all = sums(E, m, sample, k), use = [...group.keys()].filter((s) => group[s] >= 0 && size[s] >= least), side = use.map((s) => group[s]);
  if (side.filter((g) => g === 0).length < 2 || side.filter((g) => g === 1).length < 2) throw Error(`Each condition needs at least two samples with ${least} cells or more.`);
  const counts = use.map((s) => all[s]), lib = counts.map((c) => c.reduce((a, v) => a + v, 0)), mid = median(lib), few = Math.min(side.filter((g) => !g).length, side.filter((g) => g).length);
  // Keep a gene when it has about ten counts in as many samples as the smaller condition has.
  const genes = [...Array(m.g).keys()].filter((j) => { const c = (10 / mid) * 1e6; let e = 0, t = 0; counts.forEach((v, s) => { e += (v[j] / lib[s]) * 1e6 >= c; t += v[j]; }); return e >= few && t >= 15; });
  if (genes.length < 3) throw Error('Too few genes have enough counts in these samples.');
  const kept = counts.map((c) => Float64Array.from(genes, (j) => c[j])), factor = tmm(kept), Y = logCpm(kept, factor, [...genes.keys()]);
  const fit = moderated(Y, design(side, block && use.map((s) => block[s])));
  return { genes, fit, use, factor, Y };
}
/** Does the change between conditions differ between two parts of the same samples? part: 0, 1 or -1 for each cell. */
export function interaction(E, m, sample, k, group, part, { least = 10 } = {}) {
  const unit = sample.map((s, i) => (s >= 0 && part[i] >= 0 ? 2 * s + part[i] : -1)), size = new Float64Array(2 * k);
  for (const u of unit) if (u >= 0) size[u]++;
  const use = [...group.keys()].filter((s) => group[s] >= 0 && size[2 * s] >= least && size[2 * s + 1] >= least), side = use.map((s) => group[s]), few = Math.min(side.filter((g) => !g).length, side.filter((g) => g).length);
  if (few < 2) throw Error(`Each condition needs at least two samples with ${least} cells or more in both parts.`);
  const all = sums(E, m, unit, 2 * k), counts = use.flatMap((s) => [all[2 * s], all[2 * s + 1]]), lib = counts.map((c) => c.reduce((a, v) => a + v, 0)), cut = (10 / median(lib)) * 1e6;
  const genes = [...Array(m.g).keys()].filter((j) => { let e = 0, t = 0; counts.forEach((v, s) => { e += (v[j] / lib[s]) * 1e6 >= cut; t += v[j]; }); return e >= few && t >= 15; });
  if (genes.length < 3) throw Error('Too few genes have enough counts in these samples.');
  const kept = counts.map((c) => Float64Array.from(genes, (j) => c[j])), Y = logCpm(kept, tmm(kept), [...genes.keys()]), rows = [...counts.keys()], of = (i) => i >> 1, second = (i) => i & 1;
  const X = [rows.map(() => 1), rows.map((i) => +(second(i) && side[of(i)] === 1)), rows.map(second), ...use.slice(1).map((_, s) => rows.map((i) => +(of(i) === s + 1)))];
  const fit = moderated(Y, X), mean = (y, g, p) => { let t = 0, n = 0; side.forEach((v, s) => { if (v === g) { t += y[2 * s + p]; n++; } }); return t / n; };
  fit.forEach((f, i) => { f.parts = [0, 1].map((p) => mean(Y[i], 1, p) - mean(Y[i], 0, p)); });
  return { genes, fit, use };
}
/** Cells per sample and label. */
export function table(sample, k, lab, m) {
  const t = Array.from({ length: k }, () => new Float64Array(m));
  for (let i = 0; i < lab.length; i++) if (sample[i] >= 0 && lab[i] >= 0 && lab[i] < m) t[sample[i]][lab[i]]++;
  return t;
}
/** Change in the share of each group between conditions, on the logit scale (propeller, Phipson et al. 2022). */
export function shares(t, group, block) {
  const use = [...group.keys()].filter((s) => group[s] >= 0 && t[s].some((v) => v)), side = use.map((s) => group[s]), m = t[0].length;
  if (side.filter((g) => g === 0).length < 2 || side.filter((g) => g === 1).length < 2) throw Error('Each condition needs at least two samples.');
  const present = [...Array(m).keys()].filter((c) => use.some((s) => t[s][c]));
  const logit = use.map((s) => { const n = present.reduce((a, c) => a + t[s][c] + 0.5, 0); return present.map((c) => { const p = (t[s][c] + 0.5) / n; return Math.log(p / (1 - p)); }); });
  const fit = moderated(present.map((_, c) => logit.map((l) => l[c])), design(side, block && use.map((s) => block[s])));
  return present.map((c, i) => { const share = (g) => { const v = use.filter((s) => group[s] === g).map((s) => t[s][c] / t[s].reduce((a, b) => a + b, 0)); return v.reduce((a, b) => a + b, 0) / v.length; }; return { c, a: share(0), b: share(1), ...fit[i] }; });
}
/** Principal coordinates of a few rows, by Jacobi rotations of their inner products. */
export function smallPca(Y, k = 2) {
  const n = Y[0].length, A = Array.from({ length: n }, () => new Float64Array(n)), V = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) => +(i === j)));
  for (const y of Y) { const m = y.reduce((a, v) => a + v, 0) / n; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) A[i][j] += (y[i] - m) * (y[j] - m); }
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(A[p][q]) < 1e-14) continue;
      off += A[p][q] ** 2;
      const t0 = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(t0 || 1) / (Math.abs(t0) + Math.sqrt(t0 * t0 + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let i = 0; i < n; i++) { const a = A[i][p], b = A[i][q]; A[i][p] = c * a - s * b; A[i][q] = s * a + c * b; }
      for (let i = 0; i < n; i++) { const a = A[p][i], b = A[q][i]; A[p][i] = c * a - s * b; A[q][i] = s * a + c * b; }
      for (let i = 0; i < n; i++) { const a = V[i][p], b = V[i][q]; V[i][p] = c * a - s * b; V[i][q] = s * a + c * b; }
    }
    if (off < 1e-18) break;
  }
  const order = [...Array(n).keys()].sort((a, b) => A[b][b] - A[a][a]), total = order.reduce((a, i) => a + Math.max(0, A[i][i]), 0) || 1;
  return { ratio: order.slice(0, k).map((i) => Math.max(0, A[i][i]) / total), xy: Array.from({ length: n }, (_, s) => order.slice(0, k).map((i) => V[s][i] * Math.sqrt(Math.max(0, A[i][i])))) };
}

// ------------------------------------------------------------------ integration

const unit = (from, to, rows, d) => { const a = from.a, b = to.a; for (let i = 0; i < rows; i++) { let s = 0; for (let t = 0; t < d; t++) s += a[i * d + t] ** 2; s = Math.sqrt(s) || 1; for (let t = 0; t < d; t++) b[i * d + t] = a[i * d + t] / s; } };
/** Harmony (Korsunsky et al. 2019): shift batches onto each other in principal component space. */
export function harmony(E, x, d, batch, nb, { steps, theta = 2, sigma = 0.1, ridge = 1, rounds = 10, inner = 12, seed = 0, k, tick } = {}) {
  const n = batch.length;
  k ||= Math.min(100, Math.max(5, Math.round(n / 30)));
  return E.scope(() => {
    const X = E.f32(x), Z = E.f32(x), C = E.f32(n * d), B = E.i32(batch), R = E.f32(n * k), share = E.f64(nb), seen = E.f64(k * nb), total = E.f64(k), push = E.f64(k * nb), acc = E.f64(k * nb * d), order = E.i32(n), Y = E.f32(k * d);
    const size = new Float64Array(nb);
    for (const b of batch) size[b]++;
    share.a.set(size.map((v) => v / n));
    unit(X, C, n, d);
    const want = Math.min(n, 20000), step = n / want, s = new Float32Array(want * d), c = C.a;
    for (let i = 0; i < want; i++) { const at = Math.floor(i * step) * d; s.set(c.subarray(at, at + d), i * d); }
    const start = kmeans(E, s, d, k, { seed, rounds: 25, restarts: 1 }).center; // Before taking a view of Y: memory may grow.
    Y.a.set(start);
    unit(Y, Y, k, d);
    let u = (seed + 1) >>> 0;
    const random = () => { u = (u + 0x6d2b79f5) >>> 0; let t = Math.imul(u ^ (u >>> 15), 1 | u); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    order.a.set(Int32Array.from({ length: n }, (_, i) => i));
    const run = (push0, size) => { for (let lo = 0; lo < n; lo += size) E.K.harmony_block(lo, Math.min(n, lo + size), order, d, C, k, Y, B, nb, share, sigma, push0, R, seen, total, push); };
    run(0, n);
    const centers = () => {
      acc.a.fill(0); E.K.harmony_sums(n, d, C, k, R, B, nb, acc);
      const a = acc.a, y = Y.a;
      for (let j = 0; j < k; j++) for (let t = 0; t < d; t++) { let v = 0; for (let b = 0; b < nb; b++) v += a[(j * nb + b) * d + t]; y[j * d + t] = v; }
      unit(Y, Y, k, d);
    };
    const cost = () => { const r = R.a, y = Y.a, z = C.a; let v = 0; const jump = Math.max(1, Math.floor(n / 4000)); for (let i = 0; i < n; i += jump) for (let j = 0; j < k; j++) { const p = r[i * k + j]; if (p > 1e-4) { let q = 0; for (let t = 0; t < d; t++) q += z[i * d + t] * y[j * d + t]; v += p * (2 * (1 - q) + sigma * Math.log(p)); } } const o = seen.a, tot = total.a, sh = share.a; let e = 0; for (let j = 0; j < k; j++) for (let b = 0; b < nb; b++) e += o[j * nb + b] * Math.log((o[j * nb + b] + 1) / (tot[j] * sh[b] + 1)); return v * jump + sigma * theta * e; };
    let before = Infinity, used = 0;
    for (let round = 0; round < rounds; round++) {
      let last = Infinity;
      for (let it = 0; it < inner; it++) {
        centers();
        const o = order.a;
        for (let i = n - 1; i > 0; i--) { const j = Math.floor(random() * (i + 1)), v = o[i]; o[i] = o[j]; o[j] = v; }
        run(theta, Math.ceil(n / 20));
        const now = cost();
        if (it > 1 && Math.abs(last - now) < 1e-4 * Math.abs(now)) { last = now; break; }
        last = now;
      }
      // Ridge regression of the original components on the batch, within each soft cluster. Closed form for one batch variable.
      acc.a.fill(0); E.K.harmony_sums(n, d, X, k, R, B, nb, acc);
      const a = acc.a, N = seen.a, base = new Float64Array(d);
      for (let j = 0; j < k; j++) {
        let den = 0; base.fill(0);
        for (let b = 0; b < nb; b++) { const w = ridge / (N[j * nb + b] + ridge); den += N[j * nb + b] * w; for (let t = 0; t < d; t++) base[t] += a[(j * nb + b) * d + t] * w; }
        for (let b = 0; b < nb; b++) { const m = N[j * nb + b]; for (let t = 0; t < d; t++) { const at = (j * nb + b) * d + t; a[at] = (a[at] - (m * base[t]) / (den || 1)) / (m + ridge); } }
      }
      steps?.push({ y: Y.copy(), push: push.copy(), shift: acc.copy() });
      E.K.harmony_correct(0, n, d, X, k, R, B, nb, acc, Z);
      unit(Z, C, n, d);
      used = round + 1;
      tick?.(used / rounds);
      if (Math.abs(before - last) < 1e-4 * Math.abs(last)) break;
      before = last;
    }
    return Object.assign(Z.copy(), { rounds: used });
  });
}
/** Apply learned shifts to cells lo..hi. Each step is one round of Harmony. */
export function applyShifts(E, x, d, batch, nb, k, steps, sigma = 0.1) {
  const n = batch.length, out = new Float32Array(x.length), size = Math.min(n, 20000);
  E.scope(() => {
    const X = E.f32(size * d), Z = E.f32(size * d), C = E.f32(size * d), B = E.i32(size), R = E.f32(size * k), T = steps.map((s) => ({ y: E.f32(s.y), push: E.f64(s.push), shift: E.f64(s.shift) }));
    for (let lo = 0; lo < n; lo += size) {
      const m = Math.min(size, n - lo);
      X.a.set(x.subarray(lo * d, (lo + m) * d)); Z.a.set(X.a); B.a.set(batch.subarray(lo, lo + m));
      for (const s of T) { unit(Z, C, m, d); E.K.harmony_assign(0, m, d, C, k, s.y, B, nb, sigma, s.push, R); E.K.harmony_correct(0, m, d, X, k, R, B, nb, s.shift, Z); }
      out.set(Z.a.subarray(0, m * d), lo * d);
    }
  });
  return out;
}
/** Harmony for large data: learn the shifts on an even sample of each batch, then apply them to every cell, on several cores. */
export async function harmonyOn(pool, E, x, d, batch, nb, { most = 30000, seed = 0, tick } = {}) {
  const n = batch.length;
  if (n <= most) return harmony(E, x, d, batch, nb, { seed, tick });
  const list = Array.from({ length: nb }, () => []), at = [], steps = [];
  batch.forEach((b, i) => list[b].push(i));
  for (const l of list) { const want = Math.min(l.length, Math.max(500, Math.round((most * l.length) / n))); for (let i = 0; i < want; i++) at.push(l[Math.floor((i * l.length) / want)]); }
  const few = new Float32Array(at.length * d), k = Math.min(100, Math.round(at.length / 30));
  at.forEach((i, j) => few.set(x.subarray(i * d, i * d + d), j * d));
  harmony(E, few, d, Int32Array.from(at, (i) => batch[i]), nb, { seed, k, tick: (f) => tick?.(0.6 * f), steps });
  const out = pool?.size ? await pool.shift({ x, d, batch: Int32Array.from(batch), nb, k, steps }, (f) => tick?.(0.6 + 0.4 * f)) : applyShifts(E, x, d, batch, nb, k, steps);
  return Object.assign(out, { rounds: steps.length, sample: at.length });
}
/** How well batches mix among the nearest neighbors: mean entropy of the batch labels, 0 (apart) to 1 (as in the whole data). */
export function mixing(graph, batch, nb) {
  const all = new Float64Array(nb), H = (p) => { const s = p.reduce((a, v) => a + v, 0) || 1; let h = 0; for (const v of p) if (v) h -= (v / s) * Math.log(v / s); return h; };
  for (const b of batch) all[b]++;
  let h = 0, c = 0;
  const p = new Float64Array(nb), step = Math.max(1, Math.floor(batch.length / 20000));
  for (let i = 0; i < batch.length; i += step) { p.fill(0); for (let e = Number(graph.ip[i]); e < Number(graph.ip[i + 1]); e++) p[batch[graph.ix[e]]]++; h += H(p); c++; }
  return h / c / (H(all) || 1);
}

// ------------------------------------------------------------------ naming cells

/** Score marker lists in each cluster. Returns scores [cluster * lists] and the best list per cluster (-1: none fits). */
export function scoreLists(mean, genes, m, lists, { least = 0.35, margin = 0.1 } = {}) {
  // mean is genes by clusters. Each gene is scaled across clusters, so that abundant genes do not decide alone.
  const at = new Map(genes.map((g, i) => [g.toUpperCase(), i])), z = new Float64Array(mean.length);
  for (let j = 0; j < genes.length; j++) {
    let s = 0, ss = 0;
    for (let c = 0; c < m; c++) { s += mean[j * m + c]; ss += mean[j * m + c] ** 2; }
    const mu = s / m, sd = Math.sqrt(Math.max(0, ss / m - mu * mu));
    for (let c = 0; c < m; c++) z[j * m + c] = sd > 1e-9 ? Math.max(-2, Math.min(3, (mean[j * m + c] - mu) / sd)) : 0;
  }
  const used = lists.map((l) => ({ name: l.name, genes: l.genes.filter((g) => at.has(g.toUpperCase())) })).filter((l) => l.genes.length > 1 || (l.genes.length && lists.find((x) => x.name === l.name).genes.length === 1));
  const v = new Float64Array(m * used.length), best = new Int32Array(m).fill(-1);
  for (let c = 0; c < m; c++) {
    used.forEach((l, t) => (v[c * used.length + t] = l.genes.reduce((s, g) => s + z[at.get(g.toUpperCase()) * m + c], 0) / Math.sqrt(l.genes.length * Math.max(2, l.genes.length)) ));
    const row = [...v.subarray(c * used.length, (c + 1) * used.length)], order = [...row.keys()].sort((a, b) => row[b] - row[a]);
    if (order.length && row[order[0]] >= least && row[order[0]] - (row[order[1]] ?? -Infinity) >= margin) best[c] = order[0];
  }
  return { lists: used, v, best, z, at };
}
const escape = (w) => w.toLowerCase().replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
const matches = (word, label) => new RegExp(`(?<![a-z0-9])${escape(word)}${word.length < 4 ? '(?![a-z0-9])' : ''}`).test(label.toLowerCase());
/** Names for domains, from region markers and from the cell types inside each domain. table is domains by cell types. */
export function nameDomains(mean, genes, m, lists, table, types, { least = 0.35, margin = 0.1 } = {}) {
  const s = scoreLists(mean, genes, m, lists), score = lists.map((l) => { const t = s.lists.findIndex((u) => u.name === l.name); return t < 0 ? null : Float64Array.from({ length: m }, (_, c) => s.v[c * s.lists.length + t]); }), lift = [], share = [];
  if (table) {
    const k = types.length, col = new Float64Array(k), row = new Float64Array(m); let all = 0;
    for (let c = 0; c < m; c++) for (let j = 0; j < k; j++) { const v = table[c * k + j]; col[j] += v; row[c] += v; all += v; }
    const part = (c, on) => { let a = 0, b = 0; for (const j of on) { a += table[c * k + j]; b += col[j]; } return [a / Math.max(1, row[c]), (b - a) / Math.max(1, all - row[c])]; }, up = ([a, b]) => Math.log2((a + 0.01) / (b + 0.01));
    lists.forEach((l, t) => {
      const on = types.map((_, j) => j).filter((j) => l.words?.some((w) => matches(w, types[j])));
      if (on.length) score[t] = Float64Array.from({ length: m }, (_, c) => { const r = Math.max(-2, Math.min(2, up(part(c, on)))); return score[t] ? (score[t][c] + r) / 2 : r / 2; });
    });
    for (let c = 0; c < m; c++) { const p = types.map((_, j) => part(c, [j])); share.push(p.map((x) => x[0])); lift.push(p.map(up)); }
  }
  const use = lists.map((_, t) => t).filter((t) => score[t]);
  if (!use.length) throw Error('None of these regions has enough markers in this dataset.');
  return { names: use.map((t) => lists[t].name), v: Float64Array.from({ length: m * use.length }, (_, i) => score[use[i % use.length]][Math.floor(i / use.length)]), rows: Array.from({ length: m }, (_, c) => {
    const o = [...use].sort((a, b) => score[b][c] - score[a][c]), top = score[o[0]][c], lead = o.length > 1 ? top - score[o[1]][c] : Infinity;
    const genesUp = [...new Set(lists[o[0]].genes)].filter((g) => s.at.has(g.toUpperCase())).map((g) => [s.z[s.at.get(g.toUpperCase()) * m + c], genes[s.at.get(g.toUpperCase())]]).filter((x) => x[0] > 0.3).sort((a, b) => b[0] - a[0]).slice(0, 4).map((x) => x[1]);
    const cells = table ? [...types.keys()].sort((a, b) => lift[c][b] - lift[c][a]).slice(0, 3).filter((j) => lift[c][j] > 0.5).map((j) => `${types[j]} ${Math.round(100 * share[c][j])}%`) : [];
    return { name: top >= 1 && lead < margin ? `${lists[o[0]].name} or ${lists[o[1]].name}` : top >= least && lead >= margin ? lists[o[0]].name : 'Not assigned', best: lists[o[0]].name, score: top, second: o.length > 1 ? lists[o[1]].name : '', lead, genes: genesUp, cells };
  }) };
}
/** Match every cell to reference profiles by correlation over the genes that vary most between the profiles. */
export function matchReference(E, log, genes, ref, { top = 500 } = {}) {
  const at = new Map(ref.genes.map((g, i) => [g.toUpperCase(), i])), t = ref.types.length, shared = [];
  genes.forEach((g, j) => { const r = at.get(g.toUpperCase()); if (r !== undefined) { const v = ref.mean.subarray(r * t, r * t + t), mu = v.reduce((a, b) => a + b, 0) / t; shared.push({ j, r, s: v.reduce((a, b) => a + (b - mu) ** 2, 0) }); } });
  if (shared.length < 20) throw Error(`Only ${shared.length} genes are shared with the reference. At least 20 are needed.`);
  shared.sort((a, b) => b.s - a.s); shared.length = Math.min(top, shared.length);
  const p = shared.length, keep = new Int32Array(genes.length).fill(-1), prof = new Float32Array(p * t);
  shared.forEach(({ j, r }, q) => { keep[j] = q; for (let c = 0; c < t; c++) prof[q * t + c] = ref.mean[r * t + c]; });
  for (let c = 0; c < t; c++) { let mu = 0, ss = 0; for (let q = 0; q < p; q++) mu += prof[q * t + c] / p; for (let q = 0; q < p; q++) ss += (prof[q * t + c] - mu) ** 2; ss = Math.sqrt(ss) || 1; for (let q = 0; q < p; q++) prof[q * t + c] = (prof[q * t + c] - mu) / ss; }
  return E.scope(() => {
    const out = E.f32(log.n * t);
    E.K.profile_match(0, log.n, E.i64(log.ip), E.i32(log.ix), E.f32(log.d), E.i32(keep), p, t, E.f32(prof), out);
    const o = out.a, codes = new Int32Array(log.n), score = new Float32Array(log.n), lead = new Float32Array(log.n);
    for (let i = 0; i < log.n; i++) { let a = -2, b = -2, w = 0; for (let c = 0; c < t; c++) { const v = o[i * t + c]; if (v > a) { b = a; a = v; w = c; } else if (v > b) b = v; } codes[i] = w; score[i] = a; lead[i] = a - b; }
    return { codes, score, lead, shared: p, all: out.copy() };
  });
}

// ------------------------------------------------------------------ clusterings

/** Agreement of two groupings: cross table, adjusted Rand index and normalized mutual information. */
export function agreement(a, ma, b, mb) {
  const t = new Float64Array(ma * mb), A = new Float64Array(ma), B = new Float64Array(mb);
  let n = 0;
  for (let i = 0; i < a.length; i++) if (a[i] < ma && b[i] < mb) { t[a[i] * mb + b[i]]++; A[a[i]]++; B[b[i]]++; n++; }
  const c2 = (x) => (x * (x - 1)) / 2, st = t.reduce((s, v) => s + c2(v), 0), sa = A.reduce((s, v) => s + c2(v), 0), sb = B.reduce((s, v) => s + c2(v), 0), want = (sa * sb) / c2(n), top = (sa + sb) / 2;
  const H = (p) => p.reduce((s, v) => (v ? s - (v / n) * Math.log(v / n) : s), 0), ha = H(A), hb = H(B), mi = ha + hb - H(t);
  return { t, ari: top === want ? 1 : (st - want) / (top - want), nmi: ha + hb ? (2 * mi) / (ha + hb) : 1 };
}
/** Own components beside the mean of the neighbors, weighted (after BANKSY, Singhal et al. 2024). */
export function withNeighbors(E, graph, x, d, weight) {
  const n = x.length / d;
  return E.scope(() => {
    const out = E.f32(n * d);
    E.K.neighbour_mean(0, n, E.i64(graph.ip), E.i32(graph.ix), d, E.f32(x), out);
    const o = out.a, both = new Float32Array(n * d * 2), a = Math.sqrt(1 - weight), b = Math.sqrt(weight);
    for (let i = 0; i < n; i++) for (let t = 0; t < d; t++) { both[i * 2 * d + t] = a * x[i * d + t]; both[i * 2 * d + d + t] = b * o[i * d + t]; }
    return both;
  });
}

// ------------------------------------------------------------------ gene sets

/** Competitive gene-set test on any gene statistic (camera with a preset correlation of 0.01, Wu and Smyth 2012). */
export function geneSets(stat, genes, sets, { rho = 0.01, least = 5 } = {}) {
  const at = new Map(genes.map((g, i) => [g.toUpperCase(), i])), G = stat.length, mean = stat.reduce((a, v) => a + v, 0) / G, vari = stat.reduce((a, v) => a + (v - mean) ** 2, 0) / (G - 1), df = G - 2, out = [];
  for (const s of sets) {
    const idx = [...new Set(s.genes.map((g) => at.get(g.toUpperCase())).filter((i) => i !== undefined))], m = idx.length;
    if (m < least || m > G - 2) continue;
    const inside = idx.reduce((a, i) => a + stat[i], 0) / m, delta = (G / (G - m)) * (inside - mean), vif = 1 + (m - 1) * rho, pooled = ((G - 1) * vari - (delta * delta * m * (G - m)) / G) / df;
    const t = delta / Math.sqrt(pooled * (vif / m + 1 / (G - m))), lead = idx.sort((a, b) => Math.sign(delta) * (stat[b] - stat[a])).slice(0, 5).map((i) => genes[i]);
    out.push({ name: s.name, m, delta, t, p: tTest(t, df), lead });
  }
  const q = bh(out.map((o) => o.p));
  out.forEach((o, i) => (o.q = q[i]));
  return out.sort((a, b) => a.p - b.p);
}
