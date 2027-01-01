// Times the Blood kernels against plain JavaScript in the same worker, on equal inputs.
// The site runs it with simulated cells; bench/blood/browser.py runs it with the stored data.
import * as js from './plain.js';
const MIN_MS = 20;
const get = async (u) => (await fetch(u)).arrayBuffer();

function wasmKernels(x, d) {
  const mem = x.memory; let top = Number(x.__heap_base.value) + 15 & ~15;
  const put = (T, v) => {
    const len = typeof v === 'number' ? v : v.length, at = top, end = at + len * T.BYTES_PER_ELEMENT;
    if (end > mem.buffer.byteLength) mem.grow(Math.ceil((end - mem.buffer.byteLength) / 65536));
    top = end + 15 - (end + 15) % 16;
    if (typeof v !== 'number') new T(mem.buffer, at, len).set(v);
    return at;
  };
  const wide = (v) => BigInt64Array.from(v, BigInt);
  const p = {};
  for (const [k, T] of Object.entries({ x: Float32Array, y: Float32Array, genes: Float32Array, w: Float32Array, vx: Float32Array, vy: Float32Array, ix: Int32Array, lab: Int32Array })) p[k] = put(T, k === 'genes' ? d.x1 : k === 'w' ? d.weight : d[k]);
  p.ip = put(BigInt64Array, wide(d.ip)); p.observed = put(BigInt64Array, wide(d.observed));
  const n = d.n, N = BigInt(n), mm = d.labels ** 2, nb = d.w * d.h;
  p.three = put(Float64Array, 3 * d.g); p.local = put(Float64Array, 2 * n); p.perm = put(Int32Array, n); p.sel = put(Int32Array, n);
  p.state = put(Int32Array, d.state); p.cur = put(BigInt64Array, mm); p.sum = put(Float64Array, 2 * mm); p.ge = put(BigInt64Array, mm); p.bins = put(Int32Array, 4 * nb);
  const f64 = (at, len) => new Float64Array(mem.buffer, at, len);
  return {
    bytes: () => mem.buffer.byteLength,
    moran: () => { x.autocorrelation(0n, BigInt(d.g), N, p.ip, p.ix, p.w, n, p.genes, p.three, p.three + 8 * d.g, p.three + 16 * d.g); return f64(p.three, 3 * d.g); },
    hotspots: () => { x.local_statistics(0n, N, N, p.ip, p.ix, p.w, p.genes, p.local, p.local + 8 * n); return f64(p.local, 2 * n); },
    enrichment: () => {
      f64(p.sum, 2 * mm).fill(0); new BigInt64Array(mem.buffer, p.ge, mm).fill(0n);
      x.edge_null(0n, BigInt(d.perms), 0n, N, p.ip, p.ix, p.lab, BigInt(d.labels), p.observed, p.perm, p.cur, p.sum, p.sum + 8 * mm, p.ge);
      return [...f64(p.sum, 2 * mm), ...Array.from(new BigInt64Array(mem.buffer, p.ge, mm), Number)];
    },
    projection: () => {
      new Int32Array(mem.buffer, p.bins, 4 * nb).fill(0);
      x.project(n, p.x, p.y, p.genes, p.genes + 4 * n, p.state, d.left, d.top, d.scale, d.w, d.h, p.bins, p.bins + 4 * nb, p.bins + 8 * nb, p.bins + 12 * nb);
      return new Int32Array(mem.buffer, p.bins, 4 * nb);
    },
    lasso: () => {
      const r = [x.polygon(n, p.x, p.y, d.vx.length, p.vx, p.vy, p.sel)];
      for (let g = 0; g < d.g; g++) r.push(x.average(n, p.genes + 4 * n * g, p.sel, 1));
      return r;
    },
  };
}

function plainKernels(d, quick) {
  const n = d.n, mm = d.labels ** 2, nb = d.w * d.h, three = new Float64Array(3 * d.g), local = new Float64Array(2 * n);
  const perm = new Int32Array(n), sel = new Int32Array(n), cur = new Int32Array(mm), sum = new Float64Array(3 * mm);
  const bins = new ArrayBuffer(16 * nb), all = new Int32Array(bins);
  const [hits, idx, sa, sb] = [Int32Array, Int32Array, Float32Array, Float32Array].map((T, i) => new T(bins, 4 * nb * i, nb));
  const cols = Array.from({ length: d.g }, (_, g) => d.x1.subarray(g * n, (g + 1) * n)), ge = sum.subarray(2 * mm);
  return {
    bytes: () => [d.x, d.y, d.x1, d.weight, d.ix, d.lab, d.ip, d.observed, d.state, three, local, perm, sel, all].reduce((a, v) => a + v.byteLength, 0),
    moran: () => { js.autocorrelation(n, d.g, d.ip, d.ix, d.weight, n, d.x1, three, three.subarray(d.g), three.subarray(2 * d.g)); return three; },
    hotspots: () => { js.localStatistics(n, d.ip, d.ix, d.weight, cols[0], local, local.subarray(n)); return local; },
    enrichment: () => { sum.fill(0); js.edgeNull(d.perms, n, d.ip, d.ix, d.lab, d.labels, d.observed, perm, cur, sum, sum.subarray(mm), ge, quick); return sum; },
    projection: () => { all.fill(0); js.project(n, d.x, d.y, cols[0], cols[1], d.state, d.left, d.top, d.scale, d.w, d.h, hits, idx, sa, sb); return all; },
    lasso: () => { const r = [js.polygon(n, d.x, d.y, d.vx.length, d.vx, d.vy, sel)]; for (const c of cols) r.push(js.average(n, c, sel, 1)); return r; },
  };
}

// Cells on a jittered lattice, each with its six neighbors, ten labels and Poisson counts.
function lattice(n, genes = 10) {
  const side = Math.round(Math.sqrt(n)), d = { n: side * side, genes, labels: 10, left: 0, top: 0, w: 1200, h: 800, scale: 790 / side };
  n = d.n;
  let s = 1;
  const u = () => { s ^= s << 13; s ^= s >>> 17; s ^= s << 5; return (s >>> 0) / 4294967296; };
  const near = (r, c) => (r + side) % side * side + (c + side) % side;
  Object.assign(d, { x: new Float32Array(n), y: new Float32Array(n), ix: new Int32Array(6 * n), weight: new Float32Array(6 * n).fill(1 / 6), lab: new Int32Array(n), ip: Int32Array.from({ length: n + 1 }, (_, i) => 6 * i), x1: new Float32Array(genes * n), observed: new Int32Array(100) });
  for (let i = 0; i < n; i++) {
    const r = Math.floor(i / side), c = i % side;
    d.x[i] = c + u(); d.y[i] = r + u();
    d.lab[i] = u() < 0.3 ? Math.floor(u() * 10) : Math.floor(c / side * 5) * 2 + (r > side / 2 ? 1 : 0);
    d.ix.set([near(r - 1, c), near(r - 1, c + 1), near(r, c - 1), near(r, c + 1), near(r + 1, c - 1), near(r + 1, c)].sort((a, b) => a - b), 6 * i);
    for (let g = 0; g < genes; g++) { const m = Math.exp(-(d.lab[i] === g ? 3 : 1)); let k = 0, p = u(); while (p > m) { k++; p *= u(); } d.x1[g * n + i] = Math.log1p(k); }
  }
  for (let e = 0; e < 6 * n; e++) d.observed[d.lab[Math.floor(e / 6)] * 10 + d.lab[d.ix[e]]]++;
  const turn = Array.from({ length: 64 }, (_, i) => i * 2 * Math.PI / 64), out = (f) => Float32Array.from(turn, (t) => side / 2 + 0.32 * side * (1 + 0.12 * Math.sin(5 * t)) * f(t));
  d.vx = out(Math.cos); d.vy = out(Math.sin);
  return d;
}

async function stored(at) {
  const d = await (await fetch(at + 'meta.json')).json();
  for (const [k, T] of Object.entries({ x: Float32Array, y: Float32Array, ix: Int32Array, lab: Int32Array, vx: Float32Array, vy: Float32Array })) d[k] = new T(await get(at + k + '.bin'));
  d.x1 = new Float32Array(await get(at + 'genes.bin')); d.weight = new Float32Array(await get(at + 'w.bin'));
  d.ip = Int32Array.from(new BigInt64Array(await get(at + 'ip.bin')), Number); d.observed = Int32Array.from(new BigInt64Array(await get(at + 'observed.bin')), Number);
  return d;
}

onmessage = async ({ data: { name, repeats, points, kernels, tasks = ['moran', 'hotspots', 'enrichment', 'projection', 'lasso'] } }) => {
  const d = points ? lattice(points) : await stored(`/data/${name}/`);
  d.g = d.genes;
  d.state = new Int32Array(d.n).fill(1); d.perms = { 3986: 100, 73655: 20 }[d.n] ?? 4;
  const load = async (u) => (await WebAssembly.instantiate(await get(u))).instance.exports;
  const engines = {};
  for (const [e, u] of Object.entries(kernels)) engines[e] = wasmKernels(await load(u), d);
  engines.JavaScript = plainKernels(d, false);
  engines['JavaScript, xorshift'] = plainKernels(d, true);
  const rows = [], agreement = [];
  for (const task of tasks) {
    const names = Object.keys(engines).filter((e) => e !== 'JavaScript, xorshift' || task === 'enrichment');
    let base, ms;
    for (const e of names) {
      const got = Array.from(engines[e][task]());
      if (!base) base = got; else { let q = 0; for (let i = 0; i < got.length; i++) q = Math.max(q, Math.abs(got[i] - base[i]) / Math.max(1, Math.abs(base[i]))); agreement.push([name, task, e, q]); }
      for (let k = 0; k < 3; k++) { const t = performance.now(); engines[e][task](); ms = performance.now() - t; }
    }
    base = null;
    const loops = Math.max(1, Math.ceil(MIN_MS / ms));
    for (let r = -1; r < repeats; r++) for (let q = 0; q < names.length; q++) { // the first round only warms up
      const e = names[(q + r + 1) % names.length], t = performance.now();
      for (let l = 0; l < loops; l++) engines[e][task]();
      if (r >= 0) rows.push([name, d.n, task, e, 1, r, loops, (performance.now() - t) / loops]);
    }
    postMessage({ task });
  }
  postMessage({ rows, agreement, bytes: Object.entries(engines).map(([e, k]) => [name, e, k.bytes()]), isolated: self.crossOriginIsolated });
};
