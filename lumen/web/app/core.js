// The Blood engine in JavaScript: memory, calls and the analysis drivers.
// The same kernels back the Python package. Runs in a worker or in the page.

const VIEW = { i32: Int32Array, i64: BigInt64Array, f32: Float32Array, f64: Float64Array, u8: Uint8Array };

/** A typed block of engine memory. The view is made on demand because memory can move. */
class Block {
  constructor(engine, type, length, at) {
    Object.assign(this, { engine, type, length, at });
  }
  get a() {
    return new VIEW[this.type](this.engine.memory.buffer, this.at, this.length);
  }
  copy() {
    return this.a.slice();
  }
}

export class Engine {
  constructor(module, table) {
    const e = new WebAssembly.Instance(module, {}).exports;
    this.memory = e.memory;
    this.top = e.__heap_base.value;
    this.K = {};
    for (const [name, spec] of Object.entries(table)) {
      const kinds = spec.args.map(([, t]) => t);
      this.K[name] = (...args) => {
        if (args.length !== kinds.length) throw Error(`${name} takes ${kinds.length} arguments`);
        const raw = args.map((v, i) => {
          if (v instanceof Block) {
            if (kinds[i].split(' ')[1] !== v.type) throw Error(`${name}: ${spec.args[i][0]} must be ${kinds[i]}`);
            return v.at;
          }
          return kinds[i] === 'i64' ? BigInt(Math.trunc(v)) : Number(v);
        });
        const out = e[name](...raw);
        return typeof out === 'bigint' ? Number(out) : out;
      };
    }
  }
  /** Allocate `length` zeroed elements, or a copy of `from`. */
  block(type, length, from) {
    const size = VIEW[type].BYTES_PER_ELEMENT * Math.max(1, length);
    const at = Math.ceil(this.top / 16) * 16;
    const need = at + size - this.memory.buffer.byteLength;
    if (need > 0) {
      try {
        this.memory.grow(Math.ceil(need / 65536));
      } catch {
        throw Error('This dataset needs more memory than the browser allows (4 GB).');
      }
    }
    this.top = at + size;
    const b = new Block(this, type, length, at);
    if (from) {
      if (type === 'i64' && !(from instanceof BigInt64Array)) {
        const v = b.a;
        for (let i = 0; i < length; i++) v[i] = BigInt(from[i]);
      } else b.a.set(from);
    } else b.a.fill(type === 'i64' ? 0n : 0);
    return b;
  }
  f32(x) { return typeof x === 'number' ? this.block('f32', x) : this.block('f32', x.length, x); }
  f64(x) { return typeof x === 'number' ? this.block('f64', x) : this.block('f64', x.length, x); }
  i32(x) { return typeof x === 'number' ? this.block('i32', x) : this.block('i32', x.length, x); }
  i64(x) { return typeof x === 'number' ? this.block('i64', x) : this.block('i64', x.length, x); }
  u8(x) { return typeof x === 'number' ? this.block('u8', x) : this.block('u8', x.length, x); }
  /** Run `fn`, then free everything it allocated. */
  scope(fn) {
    const top = this.top;
    try {
      return fn();
    } finally {
      this.top = top;
    }
  }
}

// ------------------------------------------------------------------ statistics

/** Upper tail of the standard normal distribution. */
export function sf(z) {
  if (z < 0) return 1 - sf(-z);
  if (z > 38) return 0;
  const d = Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
  if (z > 2.5) {
    let f = 0;
    for (let k = 120; k > 0; k--) f = k / (z + f);
    return d / (z + f);
  }
  let t = z, s = z;
  for (let k = 1; k < 80; k++) { t *= (z * z) / (2 * k + 1); s += t; }
  return 0.5 - d * s;
}
/** Benjamini-Hochberg adjusted p-values. */
export function bh(p) {
  const n = p.length, order = Array.from({ length: n }, (_, i) => i).sort((a, b) => p[a] - p[b]);
  const q = new Float64Array(n);
  let m = 1;
  for (let r = n - 1; r >= 0; r--) { m = Math.min(m, (p[order[r]] * n) / (r + 1)); q[order[r]] = m; }
  return q;
}
export function median(x) {
  const s = Float64Array.from(x).sort(), n = s.length;
  return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
}
function generator(seed) {
  let s = (seed + 0x9e3779b9) >>> 0;
  const u = () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = Math.imul(s ^ (s >>> 15), 1 | s);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  u.normal = () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u());
  return u;
}
const argsort = (x, sign = 1) => Array.from({ length: x.length }, (_, i) => i).sort((a, b) => sign * (x[a] - x[b]) || a - b);

// ------------------------------------------------------------------ graphs

/** Uniform cell list over columns x, y, z. Lives in the caller's scope. */
export function grid(E, x, y, z, size) {
  const n = x.length;
  const low = [], span = [];
  for (const c of [x, y, z]) {
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < n; i++) { const v = c[i]; if (v < lo) lo = v; if (v > hi) hi = v; }
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) throw Error('Coordinates must be finite.');
    low.push(lo); span.push(hi - lo);
  }
  const used = span.filter((s) => s > 0);
  let s = size || (used.length ? (used.reduce((a, b) => a * b, 1) * 3 / n) ** (1 / used.length) : 1);
  const shape = () => span.map((v) => Math.floor(v / s) + 1);
  while (shape().reduce((a, b) => a * b, 1) > 4 * n + 64) s *= 1.26;
  const dims = shape();
  const g = {
    n, size: s, span, dims,
    x: E.f32(x), y: E.f32(y), z: E.f32(z),
    geo: E.f64([...low, 1 / s, ...dims]),
    start: E.i64(dims.reduce((a, b) => a * b, 1) + 1),
    order: E.i32(n), sx: E.f32(n), sy: E.f32(n), sz: E.f32(n),
  };
  const cell = E.i32(n);
  E.K.grid_build(n, g.x, g.y, g.z, g.geo, cell, g.start, g.order, g.sx, g.sy, g.sz);
  return g;
}
export function gridKnn(E, g, k) {
  const idx = E.i32(g.n * k), dist = E.f32(g.n * k);
  E.K.grid_knn(0, g.n, g.order, g.x, g.y, g.z, 1, g.geo, g.start, g.order, g.sx, g.sy, g.sz, k, idx, dist);
  return { idx, dist };
}
const plain = (ip, ix, w) => ({ ip: ip.copy(), ix: ix.copy(), w: w ? w.copy() : new Float32Array(ix.length).fill(1) });
function symmetric(E, n, k, idx, val) {
  const ip = E.i64(n + 1), ix = E.i32(2 * n * k), w = E.f32(2 * n * k);
  const nnz = E.K.symmetrize(n, k, idx, val, ip, ix, w);
  return { ip: ip.copy(), ix: ix.a.slice(0, nnz), w: w.a.slice(0, nnz) };
}
/** Spatial graph by k nearest neighbors (union) or by radius. */
export function spatialGraph(E, pos, { method = 'knn', k = 6, radius = 0 } = {}) {
  const [x, y, z] = pos, n = x.length;
  return E.scope(() => {
    if (method === 'knn') {
      const g = grid(E, x, y, z);
      k = Math.min(k, n - 1);
      const { idx } = gridKnn(E, g, k);
      return symmetric(E, n, k, idx, E.f32(new Float32Array(n * k).fill(1)));
    }
    if (!(radius > 0)) throw Error('Give a positive radius.');
    const g = grid(E, x, y, z, radius), count = E.i64(n), ip = E.i64(n + 1), one = E.i32(1), onef = E.f32(1);
    const run = (fill, ix, d) => E.K.grid_radius(0, n, g.order, g.x, g.y, g.z, 1, g.geo, g.start, g.order, g.sx, g.sy, g.sz, radius, fill, count, ip, ix, d);
    run(0, one, onef);
    let s = 0n;
    const c = count.a, v = ip.a;
    for (let i = 0; i < n; i++) { v[i] = s; s += c[i]; }
    v[n] = s;
    if (s > 400000000n) throw Error('This radius gives too many neighbors. Choose a smaller one.');
    const ix = E.i32(Number(s)), d = E.f32(Number(s));
    run(1, ix, d);
    return plain(ip, ix);
  });
}
/** Visium graph: the six hexagonal neighbors on array row and column. */
export function hexGraph(row, col) {
  const n = row.length, at = new Map();
  for (let i = 0; i < n; i++) at.set(row[i] * 4096 + col[i], i);
  const ip = new BigInt64Array(n + 1), ix = [];
  for (let i = 0; i < n; i++) {
    const near = [];
    for (const [p, q] of [[0, 2], [0, -2], [1, 1], [1, -1], [-1, 1], [-1, -1]]) {
      const j = at.get((row[i] + p) * 4096 + col[i] + q);
      if (j !== undefined) near.push(j);
    }
    near.sort((a, b) => a - b);
    ix.push(...near);
    ip[i + 1] = BigInt(ix.length);
  }
  return { ip, ix: Int32Array.from(ix), w: new Float32Array(ix.length).fill(1) };
}
export const graphSize = (g) => ({ n: g.ip.length - 1, edges: g.ix.length });
function degrees(g) {
  const n = g.ip.length - 1, d = new Int32Array(n);
  for (let i = 0; i < n; i++) d[i] = Number(g.ip[i + 1] - g.ip[i]);
  return d;
}
export function rowStandardized(g) {
  const w = new Float32Array(g.w.length), n = g.ip.length - 1;
  for (let i = 0; i < n; i++) {
    const a = Number(g.ip[i]), b = Number(g.ip[i + 1]);
    let s = 0;
    for (let e = a; e < b; e++) s += g.w[e];
    for (let e = a; e < b; e++) w[e] = g.w[e] / s;
  }
  return { ...g, w };
}
const load = (E, g) => ({ n: g.ip.length - 1, ip: E.i64(g.ip), ix: E.i32(g.ix), w: E.f32(g.w) });

// ------------------------------------------------------------------ expression

/** CSR matrix in plain arrays: ip (BigInt64), ix (Int32), d (Float32), n, g. */
export function qc(E, m, genes, { mads = 5, maxMito = null, mito = 'MT-' } = {}) {
  return E.scope(() => {
    const ip = E.i64(m.ip), ix = E.i32(m.ix), d = E.f32(m.d);
    const flag = E.i32(Int32Array.from(genes, (s) => +s.toUpperCase().startsWith(mito)));
    const total = E.f64(m.n), count = E.i32(m.n), part = E.f64(m.n), top = E.f64(m.n);
    E.K.qc_cells(0, m.n, ip, ix, d, flag, total, count, part, top);
    const sum = E.f64(m.g), sq = E.f64(m.g), cells = E.i64(m.g);
    E.K.qc_genes(0, m.n, ip, ix, d, sum, sq, cells);
    const t = total.copy(), c = count.copy();
    const pct = Float32Array.from(part.a, (v, i) => (t[i] ? (100 * v) / t[i] : 0));
    const ok = Uint8Array.from(t, (v) => +(v > 0));
    for (const src of [t, c]) {
      const v = Float64Array.from(src, Math.log1p), mid = median(v), s = 1.4826 * median(v.map((u) => Math.abs(u - mid)));
      if (mads && s > 0) for (let i = 0; i < m.n; i++) if (v[i] < mid - mads * s) ok[i] = 0;
    }
    if (maxMito !== null) for (let i = 0; i < m.n; i++) if (pct[i] > maxMito) ok[i] = 0;
    return { total: Float32Array.from(t), genes: Float32Array.from(c), mito: pct, pass: ok, geneCells: Float64Array.from(cells.a, Number), hasMito: flag.a.some((v) => v) };
  });
}
/** Keep rows where `cells` is truthy and columns where `genes` is truthy. */
export function subset(m, cells, genes) {
  const slot = new Int32Array(m.g).fill(-1);
  let g = 0;
  for (let j = 0; j < m.g; j++) if (!genes || genes[j]) slot[j] = g++;
  let n = 0, nnz = 0;
  const sweep = (fn) => {
    for (let i = 0; i < m.n; i++) {
      if (cells && !cells[i]) continue;
      for (let e = Number(m.ip[i]); e < Number(m.ip[i + 1]); e++) if (slot[m.ix[e]] >= 0 && m.d[e] !== 0) fn(e);
      fn(-1);
    }
  };
  sweep((e) => (e < 0 ? n++ : nnz++));
  const out = { n, g, ip: new BigInt64Array(n + 1), ix: new Int32Array(nnz), d: new Float32Array(nnz) };
  let r = 0, q = 0;
  sweep((e) => {
    if (e < 0) out.ip[++r] = BigInt(q);
    else { out.ix[q] = slot[m.ix[e]]; out.d[q++] = m.d[e]; }
  });
  return out;
}
export function normalize(E, m, target = 1e4) {
  return E.scope(() => {
    const out = E.f32(m.d.length);
    E.K.normalize(0, m.n, E.i64(m.ip), E.f32(m.d), target, 1, out);
    return { ...m, d: out.copy() };
  });
}
export function transpose(E, m) {
  return E.scope(() => {
    const cp = E.i64(m.g + 1), cx = E.i32(m.ix.length), cd = E.f32(m.d.length);
    E.K.transpose(m.n, m.g, E.i64(m.ip), E.i32(m.ix), E.f32(m.d), cp, cx, cd);
    return { n: m.n, g: m.g, ip: cp.copy(), ix: cx.copy(), d: cd.copy() };
  });
}
/** One gene as a dense column, from CSC. */
export function geneColumn(csc, j) {
  const out = new Float32Array(csc.n);
  for (let e = Number(csc.ip[j]); e < Number(csc.ip[j + 1]); e++) out[csc.ix[e]] = csc.d[e];
  return out;
}
export function variableGenes(E, m, top = 2000, bins = 20) {
  return E.scope(() => {
    const d = E.f32(m.d.map(Math.expm1)), sum = E.f64(m.g), sq = E.f64(m.g), cells = E.i64(m.g);
    E.K.qc_genes(0, m.n, E.i64(m.ip), E.i32(m.ix), d, sum, sq, cells);
    const mean = E.f64(m.g), vari = E.f64(m.g), score = E.f64(m.g);
    const mu = mean.a, v = vari.a, s = sum.a, q = sq.a;
    for (let j = 0; j < m.g; j++) { mu[j] = s[j] / m.n; v[j] = (Math.max(q[j] / m.n - mu[j] ** 2, 0) * m.n) / (m.n - 1); }
    E.K.dispersion(m.g, mean, vari, bins, score, E.i32(m.g), E.f64(3 * bins));
    const keep = new Uint8Array(m.g), z = score.copy();
    for (const j of argsort(z, -1).slice(0, top)) if (z[j] > -1e299) keep[j] = 1;
    return keep;
  });
}
/** Centerd PCA by block Lanczos with full reorthogonalisation. Returns row-major scores and the explained variance ratio. */
export function pca(E, m, k = 30, { seed = 0, block = 16, rtol = 1e-4, most = 40, tick } = {}) {
  const { n, g } = m;
  k = Math.min(k, n - 1, g);
  block = Math.min(block, n, g);
  return E.scope(() => {
    const ip = E.i64(m.ip), ix = E.i32(m.ix), d = E.f32(m.d), mean = new Float64Array(g);
    let square = 0, center = 0;
    for (let e = 0; e < m.d.length; e++) { mean[m.ix[e]] += m.d[e]; square += m.d[e] ** 2; }
    for (let j = 0; j < g; j++) { mean[j] /= n; center += mean[j] ** 2; }
    const wide = Math.max(block, k), q = E.f64(n * wide), shift = E.f64(wide), total = E.f64(wide), w = E.f64(g * block), v = E.f64(g * wide);
    const forward = (b, size) => {
      const s = shift.a.fill(0), x = b.a;
      for (let j = 0; j < g; j++) for (let c = 0; c < size; c++) s[c] += mean[j] * x[j * size + c];
      E.K.csr_dense(0, n, ip, ix, d, size, b, shift, q);
    };
    const u = generator(seed), x0 = v.a;
    for (let i = 0; i < g * block; i++) x0[i] = u.normal();
    E.K.orthonormal(g, block, v);
    let size = block, width = 0, t = new Float64Array(0), val, y;
    const basis = []; // blocks of g x size
    const dot = (A, a, B, b) => E.scope(() => { const out = E.f64(a * b); E.K.cross(g, a, A, b, B, out); return out.copy(); });
    for (let round = 0; round < most; round++) {
      basis.push({ size, at: width, x: E.f64(v.a.slice(0, g * size)) });
      forward(v, size);
      w.a.fill(0); total.a.fill(0);
      E.K.csr_dense_t(0, n, ip, ix, d, size, q, w, total);
      const W = w.a, tt = total.a;
      for (let j = 0; j < g; j++) for (let c = 0; c < size; c++) W[j * size + c] -= mean[j] * tt[c];
      const now = width + size, grown = new Float64Array(now * now);
      for (let r = 0; r < width; r++) grown.set(t.subarray(r * width, r * width + width), r * now);
      for (let pass = 0; pass < 2; pass++) for (const b of basis) {
        const h = dot(b.x, b.size, w, size);
        E.scope(() => E.K.deflate(g, b.size, b.x, size, E.f64(h), w));
        for (let r = 0; r < b.size; r++) for (let c = 0; c < size; c++) { const i = b.at + r, l = width + c; grown[i * now + l] += h[r * size + c]; if (i < width) grown[l * now + i] = grown[i * now + l]; }
      }
      for (let r = 0; r < now; r++) for (let c = 0; c < r; c++) grown[r * now + c] = grown[c * now + r] = (grown[r * now + c] + grown[c * now + r]) / 2;
      const from = width;
      t = grown; width = now;
      const next = Math.min(size, g - width), nx = new Float64Array(g * Math.max(0, next)), left = w.a;
      for (let j = 0; j < g; j++) for (let c = 0; c < next; c++) nx[j * next + c] = left[j * size + c];
      if (next > 0) { v.a.set(nx); E.K.orthonormal(g, next, v); }
      tick?.(Math.min(0.95, round / 10));
      if (width >= k && ((round > 5 && round % 2) || next <= 0 || round === most - 1)) {
        E.scope(() => {
          const a = E.f64(t), z = E.f64(width * width);
          E.K.eigen_symmetric(width, a, z);
          const A = a.a, Z = z.a, diag = Float64Array.from({ length: width }, (_, i) => A[i * width + i]), order = argsort(diag, -1).slice(0, k);
          val = order.map((i) => diag[i]);
          y = new Float64Array(width * k);
          for (let r = 0; r < width; r++) for (let c = 0; c < k; c++) y[r * k + c] = Z[r * width + order[c]];
        });
        let worst = 0;
        if (next > 0) { const B = dot(v, next, w, size); for (let c = 0; c < k; c++) { let s = 0; for (let r = 0; r < next; r++) { let a = 0; for (let l = 0; l < size; l++) a += B[r * size + l] * y[(from + l) * k + c]; s += a * a; } worst = Math.max(worst, Math.sqrt(s)); } }
        if (next <= 0 || worst <= rtol * Math.max(val[k - 1], 1e-300)) break;
      }
      size = next;
    }
    const load = new Float64Array(g * k);
    for (const b of basis) for (let j = 0; j < g; j++) for (let r = 0, X = b.x.a; r < b.size; r++) { const s = X[j * b.size + r]; for (let c = 0; c < k; c++) load[j * k + c] += s * y[(b.at + r) * k + c]; }
    // Fix the sign by the largest loading.
    for (let c = 0; c < k; c++) { let best = 0; for (let j = 0; j < g; j++) if (Math.abs(load[j * k + c]) > Math.abs(best)) best = load[j * k + c]; if (best < 0) for (let j = 0; j < g; j++) load[j * k + c] *= -1; }
    v.a.set(load);
    forward(v, k);
    return { score: Float32Array.from(q.a.subarray(0, n * k)), load, k, ratio: val.map((x) => x / (square - n * center)) };
  });
}
export function kmeans(E, x, d, k, { seed = 0, rounds = 100, restarts = 4 } = {}) {
  const n = x.length / d;
  if (k > n) throw Error('More clusters than points.');
  return E.scope(() => {
    const X = E.f32(x), lab = E.i32(n), c = E.f32(k * d), acc = E.f64(k * d), near = E.f64(n), size = E.i64(k);
    let best = null;
    for (let r = 0; r < restarts; r++) {
      const cost = E.K.kmeans(n, d, X, k, seed * 1000 + r, rounds, lab, c, acc, near, size);
      if (!best || cost < best.cost) best = { cost, lab: lab.copy(), center: c.copy() };
    }
    return best;
  });
}
/** Partitions of the rows for the neighbor search. Crowded ones are split, because they would take most of the time. */
function partitions(E, x, d, seed) {
  const n = x.length / d;
  let lists = n <= 4096 ? 1 : Math.floor((n <= 50000 ? 1 : 2) * Math.sqrt(n)), center = new Float32Array(d), lab = new Int32Array(n);
  const take = (rows) => { const s = new Float32Array(rows.length * d); rows.forEach((r, i) => s.set(x.subarray(r * d, r * d + d), i * d)); return s; };
  const some = (rows, want) => (rows.length <= want ? rows : Array.from({ length: want }, (_, i) => rows[Math.floor((i * rows.length) / want)]));
  if (lists > 1) {
    const want = Math.min(n, lists * 64);
    center = kmeans(E, take(Array.from({ length: want }, (_, i) => Math.floor((i * n) / want))), d, lists, { seed, rounds: 8, restarts: 1 }).center;
    lab = E.scope(() => { const l = E.i32(n); E.K.assign_centres(0, n, d, E.f32(x), lists, E.f32(center), l); return l.copy(); });
    const limit = (2.5 * n) / lists, add = [];
    for (let round = 0; round < 4; round++) {
      const now = lists + add.length, rows = new Map(), size = new Int32Array(now);
      for (const c of lab) size[c]++;
      size.forEach((v, c) => v > limit && rows.set(c, []));
      if (!rows.size) break;
      for (let i = 0; i < n; i++) rows.get(lab[i])?.push(i);
      for (const [c, r] of rows) {
        const parts = Math.min(64, Math.ceil((2 * r.length) / limit)), sub = kmeans(E, take(some(r, 64 * parts)), d, parts, { seed, rounds: 8, restarts: 1 }).center, from = lists + add.length;
        const near = E.scope(() => { const l = E.i32(r.length); E.K.assign_centres(0, r.length, d, E.f32(take(r)), parts, E.f32(sub), l); return l.copy(); });
        r.forEach((i, j) => (lab[i] = near[j] ? from + near[j] - 1 : c));
        for (let p = 1; p < parts; p++) add.push(sub.slice(p * d, p * d + d));
        if (c < lists) center.set(sub.subarray(0, d), c * d); else add[c - lists] = sub.slice(0, d);
      }
    }
    if (add.length) { const all = new Float32Array((lists + add.length) * d); all.set(center); add.forEach((v, i) => all.set(v, (lists + i) * d)); center = all; lists += add.length; }
  }
  const at = new Int32Array(lists + 1), order = new Int32Array(n);
  for (const c of lab) at[c + 1]++;
  for (let i = 0; i < lists; i++) at[i + 1] += at[i];
  const start = BigInt64Array.from(at, BigInt);
  for (let i = 0; i < n; i++) order[at[lab[i]]++] = i;
  return { center, lists, start, order, probe: Math.min(lists, 16) };
}
function search(E, x, d, k, p, tick) {
  const n = x.length / d;
  return E.scope(() => {
    const X = E.f32(x), C = E.f32(p.center), start = E.i64(p.start), order = E.i32(p.order), idx = E.i32(n * k), dist = E.f32(n * k), near = E.i32(p.probe), nd = E.f32(p.probe), block = Math.max(256, Math.ceil(n / 40));
    for (let lo = 0; lo < n; lo += block) { E.K.dense_knn(lo, Math.min(n, lo + block), d, X, p.lists, C, start, order, p.probe, k, idx, dist, near, nd); tick?.(lo / n); }
    return { idx: idx.copy(), dist: dist.copy() };
  });
}
const fuzzy = (E, n, k, r) => E.scope(() => { const w = E.f32(n * k); E.K.fuzzy_weights(0, n, k, E.f32(r.dist), w); return symmetric(E, n, k, E.i32(r.idx), w); });
/** Fuzzy k-neighbor graph of row-major x with d columns. */
export function featureGraph(E, x, d, k = 15, { seed = 0, tick } = {}) { return fuzzy(E, x.length / d, k, search(E, x, d, k, partitions(E, x, d, seed), tick)); }
/** The same graph, with the search on several cores where there are any. */
export async function featureGraphOn(pool, E, x, d, k = 15, { seed = 0, tick } = {}) {
  const n = x.length / d;
  if (!pool?.size || n < 5000) return featureGraph(E, x, d, k, { seed, tick });
  const p = partitions(E, x, d, seed);
  return fuzzy(E, n, k, await pool.knn({ x, d, k, ...p }, tick).catch((e) => { console.warn(e); pool.size = 0; return search(E, x, d, k, p, tick); }));
}
export function leiden(E, g0, resolution = 1, seed = 0, iterations = 4) {
  const n = g0.ip.length - 1;
  let m2 = 0;
  for (const v of g0.w) m2 += v;
  let lab = Int32Array.from({ length: n }, (_, i) => i);
  if (!(m2 > 0)) return lab;
  for (let it = 0; it < iterations; it++) {
    let g = g0, comm = lab.slice(), member = null;
    E.scope(() => { const c = E.i32(comm); E.K.compact(n, c, n, E.i32(n)); comm = c.copy(); });
    member = Int32Array.from({ length: n }, (_, i) => i);
    for (let go = true; go; ) {
      E.scope(() => {
        const m = g.ip.length - 1, G = load(E, g), deg = E.f64(m), dv = deg.a;
        for (let i = 0; i < m; i++) { let s = 0; for (let e = Number(g.ip[i]); e < Number(g.ip[i + 1]); e++) s += g.w[e]; dv[i] = s; }
        const c = E.i32(comm), tot = E.f64(m), s0 = E.i32(m), s1 = E.i32(m), s2 = E.i32(m), link = E.f64(m);
        const sums = () => { const t = tot.a.fill(0), C = c.a, D = deg.a; for (let i = 0; i < m; i++) t[C[i]] += D[i]; };
        sums();
        E.K.leiden_move(m, G.ip, G.ix, G.w, deg, m2, resolution, seed + it, c, tot, s0, s1, s2, link);
        const nc = E.K.compact(m, c, m, s0);
        comm = c.copy();
        if (nc === m) { go = false; return; }
        sums();
        let part = E.i32(m);
        E.K.leiden_refine(m, G.ip, G.ix, G.w, deg, m2, resolution, c, tot, part, s1, s2, E.f64(m), link, E.f64(m));
        let np = E.K.compact(m, part, m, s0);
        if (np === m) { part = c; np = nc; }
        const op = E.i64(np + 1), ox = E.i32(g.ix.length), ow = E.f32(g.ix.length);
        const nnz = E.K.collapse(m, G.ip, G.ix, G.w, part, np, op, ox, ow, E.i64(np + 1), E.i32(m), E.i32(np), E.f64(np));
        const p = part.copy(), above = new Int32Array(np);
        for (let i = 0; i < m; i++) above[p[i]] = comm[i];
        for (let i = 0; i < n; i++) member[i] = p[member[i]];
        g = { ip: op.copy(), ix: ox.a.slice(0, nnz), w: ow.a.slice(0, nnz) };
        comm = above;
      });
    }
    const next = Int32Array.from(member, (i) => comm[i]), pair = new Map(), seen = new Set();
    let same = true;
    for (let i = 0; i < n && same; i++) {
      if (!pair.has(lab[i])) { same = !seen.has(next[i]); pair.set(lab[i], next[i]); seen.add(next[i]); } else same = pair.get(lab[i]) === next[i];
    }
    lab = next;
    if (same) break;
  }
  return bySize(lab);
}
/** Renumber labels from the largest group. */
export function bySize(lab) {
  let m = 0;
  for (const v of lab) m = Math.max(m, v + 1);
  const size = new Float64Array(m);
  for (const v of lab) size[v]++;
  const rank = new Int32Array(m);
  argsort(size, -1).forEach((c, r) => (rank[c] = r));
  return lab.map((v) => rank[v]);
}
/** Layout of a fuzzy graph. `show` receives intermediate coordinates. */
/** Large data: lay out an even sample first, place the other cells beside their neighbors, then settle everything together. */
function sketch(E, g, score, k, dims, seed, show) {
  const n = g.ip.length - 1, m = 40000, d = k, at = Int32Array.from({ length: m }, (_, i) => Math.floor((i * n) / m)), x = new Float32Array(m * d), y = new Float32Array(n * dims), known = new Uint8Array(n);
  at.forEach((i, j) => x.set(score.subarray(i * d, i * d + d), j * d));
  const part = umap(E, featureGraph(E, x, d, 15, { seed }), x, d, { dims, seed });
  at.forEach((i, j) => { known[i] = 1; for (let c = 0; c < dims; c++) y[i * dims + c] = part[j * dims + c]; });
  for (let round = 0, left = n - m; left && round < 30; round++) {
    const fresh = [];
    for (let i = 0; i < n; i++) {
      if (known[i]) continue;
      let w = 0; const p = [0, 0, 0];
      for (let e = Number(g.ip[i]); e < Number(g.ip[i + 1]); e++) { const j = g.ix[e]; if (known[j]) { w += g.w[e]; for (let c = 0; c < dims; c++) p[c] += g.w[e] * y[j * dims + c]; } }
      if (w) { for (let c = 0; c < dims; c++) y[i * dims + c] = p[c] / w; fresh.push(i); }
    }
    if (!fresh.length) break;
    for (const i of fresh) known[i] = 1;
    left -= fresh.length;
  }
  return y;
}
export function umap(E, g, score, k, { dims = 2, epochs, seed = 0, show } = {}) {
  const n = g.ip.length - 1, large = !epochs && n > 80000, from = large ? sketch(E, g, score, k, dims, seed) : null;
  epochs ||= n <= 10000 ? 400 : n <= 50000 ? 200 : 100;
  return E.scope(() => {
    const G = load(E, g), y = E.f32(n * dims), u = generator(seed), first = large ? epochs - 20 : 0, v = y.a;
    let top = 0;
    for (let i = 0; i < n; i++) for (let c = 0; c < dims; c++) top = Math.max(top, Math.abs(score[i * k + c]));
    for (let i = 0; i < n; i++) for (let c = 0; c < dims; c++) v[i * dims + c] = (large ? from[i * dims + c] : (10 * score[i * k + c]) / top) + 1e-3 * u.normal();
    let w = 0;
    for (const e of g.w) w = Math.max(w, e);
    const W = G.w.a;
    for (let e = 0; e < W.length; e++) W[e] /= w;
    const step = Math.max(1, Math.round(epochs / 40));
    for (let e = first; e < epochs; e += step) {
      E.K.layout(e, Math.min(epochs, e + step), epochs, n, dims, G.ip, G.ix, G.w, 1.929, 5, 1, seed, y);
      show?.(Math.min(1, (e + step - first) / (epochs - first)), y);
    }
    return y.copy();
  });
}
/** Wilcoxon rank sums of each label against the rest. lab -1 leaves a cell out of every group. */
export function rankGenes(E, csc, lab, m) {
  return E.scope(() => {
    const { n, g } = csc, size = new Float64Array(m);
    for (const c of lab) if (c >= 0) size[c]++;
    const sums = E.f64(g * m), ties = E.f64(g);
    const cp = E.i64(csc.ip), cx = E.i32(csc.ix), cd = E.f32(csc.d), L = E.i32(lab);
    E.K.rank_sums(0, g, n, cp, cx, cd, L, m, E.f64(size), sums, ties, E.f32(n), E.i32(n), E.i32(n), E.i64(2048));
    const mean = new Float64Array(g * m), rest = new Float64Array(g * m), det = new Float64Array(g * m), detRest = new Float64Array(g * m);
    for (let j = 0; j < g; j++) {
      let all = 0, allDet = 0;
      for (let e = Number(csc.ip[j]); e < Number(csc.ip[j + 1]); e++) {
        const c = lab[csc.ix[e]];
        all += csc.d[e]; allDet++;
        if (c >= 0) { mean[j * m + c] += csc.d[e]; det[j * m + c]++; }
      }
      for (let c = 0; c < m; c++) {
        const at = j * m + c, other = Math.max(1, n - size[c]);
        rest[at] = (all - mean[at]) / other; detRest[at] = (allDet - det[at]) / other;
        mean[at] /= size[c] || 1; det[at] /= size[c] || 1;
      }
    }
    const out = [], S = sums.a, T = ties.a;
    for (let c = 0; c < m; c++) {
      const z = new Float64Array(g), p = new Float64Array(g), lfc = new Float64Array(g);
      for (let j = 0; j < g; j++) {
        const sd = Math.sqrt(((size[c] * (n - size[c]) * (n + 1)) / 12) * (1 - T[j] / (n ** 3 - n)));
        z[j] = sd > 0 ? (S[j * m + c] - (size[c] * (n + 1)) / 2) / sd : 0;
        p[j] = Math.min(1, 2 * sf(Math.abs(z[j])));
        lfc[j] = Math.log2((Math.expm1(mean[j * m + c]) + 1e-9) / (Math.expm1(rest[j * m + c]) + 1e-9));
      }
      const q = bh(p);
      out.push(argsort(z, -1).map((j) => ({ gene: j, z: z[j], lfc: lfc[j], p: p[j], q: q[j], in: det[j * m + c], out: detRest[j * m + c] })));
    }
    return out;
  });
}
/** Mean and detected fraction of chosen genes per label. */
export function groupMeans(csc, genes, lab, m) {
  const size = new Float64Array(m), mean = new Float32Array(genes.length * m), det = new Float32Array(genes.length * m);
  for (const c of lab) if (c >= 0) size[c]++;
  genes.forEach((j, r) => {
    for (let e = Number(csc.ip[j]); e < Number(csc.ip[j + 1]); e++) { const c = lab[csc.ix[e]]; if (c >= 0) { mean[r * m + c] += csc.d[e]; det[r * m + c]++; } }
    for (let c = 0; c < m; c++) { mean[r * m + c] /= size[c] || 1; det[r * m + c] /= size[c] || 1; }
  });
  return { mean, det };
}

// ------------------------------------------------------------------ spatial statistics

/** Moran's I and Geary's C of every gene, with z and q under randomisation. */
export function spatialGenes(E, graph, csc, tick) {
  const g = rowStandardized(graph), n = csc.n, rows = [];
  E.scope(() => {
    const G = load(E, g), mom = E.f64(3);
    E.K.graph_moments(n, G.ip, G.ix, G.w, E.f64(n), mom);
    const [s0, s1, s2] = mom.a, w2 = s0 * s0, e = -1 / (n - 1);
    const block = 32, x = E.f32(n * block), I = E.f64(block), C = E.f64(block), b2 = E.f64(block);
    for (let lo = 0; lo < csc.g; lo += block) {
      const m = Math.min(block, csc.g - lo), X = x.a.fill(0);
      for (let j = 0; j < m; j++) for (let k = Number(csc.ip[lo + j]); k < Number(csc.ip[lo + j + 1]); k++) X[j * n + csc.ix[k]] = csc.d[k];
      E.K.autocorrelation(0, m, n, G.ip, G.ix, G.w, s0, x, I, C, b2);
      for (let j = 0; j < m; j++) {
        const k = b2.a[j];
        const v = (n * ((n * n - 3 * n + 3) * s1 - n * s2 + 3 * w2) - k * ((n * n - n) * s1 - 2 * n * s2 + 6 * w2)) / ((n - 1) * (n - 2) * (n - 3) * w2) - e * e;
        const z = k > 0 && v > 0 ? (I.a[j] - e) / Math.sqrt(v) : 0;
        rows.push({ gene: lo + j, I: I.a[j], C: C.a[j], z, p: sf(z) });
      }
      tick?.(lo / csc.g);
    }
  });
  const q = bh(rows.map((r) => r.p));
  rows.forEach((r, i) => (r.q = q[i]));
  return rows.sort((a, b) => b.I - a.I || a.gene - b.gene);
}
export function hotspots(E, graph, x, alpha = 0.05) {
  const n = x.length;
  return E.scope(() => {
    const G = load(E, { ...graph, w: new Float32Array(graph.ix.length).fill(1) }), z = E.f64(n), local = E.f64(n);
    E.K.local_statistics(0, n, n, G.ip, G.ix, G.w, E.f32(x), z, local);
    const Z = z.copy(), hot = bh(Z.map((v) => sf(v))), cold = bh(Z.map((v) => sf(-v)));
    return { z: Float32Array.from(Z), code: Int32Array.from(Z, (_, i) => (hot[i] < alpha ? 0 : cold[i] < alpha ? 1 : 2)) };
  });
}
export function localMoran(E, graph, x, { permutations = 999, alpha = 0.05, seed = 0, tick } = {}) {
  const g = rowStandardized(graph), n = x.length;
  return E.scope(() => {
    const G = load(E, g), gi = E.f64(n), local = E.f64(n), p = E.f64(n);
    E.K.local_statistics(0, n, n, G.ip, G.ix, G.w, E.f32(x), gi, local);
    let mean = 0, m2 = 0;
    for (const v of x) mean += v / n;
    const z = E.f32(x.map((v) => v - mean)), lag = E.f32(n);
    for (const v of x) m2 += (v - mean) ** 2 / n;
    for (let c = 0; c < 32; c++) {
      const lo = Math.floor((c * n) / 32), hi = Math.floor(((c + 1) * n) / 32);
      E.scope(() => hi > lo && E.K.local_moran_null(lo, hi, seed, permutations, n, G.ip, G.w, z, local, 1 / m2, E.i32(n), p));
      tick?.(c / 32);
    }
    E.K.spatial_lag(0, n, G.ip, G.ix, G.w, z, 0, 0, lag);
    const q = bh(p.a), Z = z.a, L = lag.a;
    return { local: Float32Array.from(local.a), p: p.copy(), code: Int32Array.from(q, (v, i) => (v >= alpha || g.ip[i] === g.ip[i + 1] ? 4 : Z[i] > 0 ? (L[i] > 0 ? 0 : 2) : L[i] > 0 ? 3 : 1)) };
  });
}
/** Lee's L between columns of genes. */
export function coexpression(E, graph, cols) {
  const g = rowStandardized(graph), n = cols[0].length, m = cols.length;
  return E.scope(() => {
    const G = load(E, g), lags = [], norm = [];
    for (const c of cols) {
      let mean = 0, s = 0;
      for (const v of c) mean += v / n;
      const z = c.map((v) => v - mean);
      for (const v of z) s += v * v;
      const out = E.f32(n);
      E.K.spatial_lag(0, n, G.ip, G.ix, G.w, E.f32(z), 0, 0, out);
      lags.push(out.copy()); norm.push(Math.sqrt(s) || 1);
    }
    let rows = 0;
    for (const d of degrees(g)) rows += d ? 1 : 0;
    const L = new Float64Array(m * m);
    for (let a = 0; a < m; a++) for (let b = a; b < m; b++) { let s = 0; for (let i = 0; i < n; i++) s += lags[a][i] * lags[b][i]; L[a * m + b] = L[b * m + a] = ((n / rows) * s) / (norm[a] * norm[b]); }
    return L;
  });
}
export function enrichment(E, graph, lab, m, { permutations = 500, seed = 0, tick } = {}) {
  return E.scope(() => {
    const G = load(E, graph), L = E.i32(lab), obs = E.i64(m * m), n = lab.length;
    E.K.edge_counts(0, n, G.ip, G.ix, L, m, obs);
    const s = E.f64(m * m), q = E.f64(m * m), ge = E.i64(m * m), perm = E.i32(n), cur = E.i64(m * m), step = Math.ceil(permutations / 25);
    for (let p = 0; p < permutations; p += step) {
      E.K.edge_null(p, Math.min(permutations, p + step), seed, n, G.ip, G.ix, L, m, obs, perm, cur, s, q, ge);
      tick?.(p / permutations);
    }
    const z = new Float64Array(m * m), count = Float64Array.from(obs.a, Number), S = s.a, Q = q.a;
    for (let i = 0; i < m * m; i++) { const mu = S[i] / permutations, sd = Math.sqrt(Math.max(0, Q[i] / permutations - mu * mu)); z[i] = sd > 0 ? (count[i] - mu) / sd : 0; }
    return { z, count, p: Float64Array.from(ge.a, (v) => (Number(v) + 1) / (permutations + 1)) };
  });
}
export function composition(E, graph, lab, m) {
  const n = lab.length;
  return E.scope(() => {
    const G = load(E, graph), out = E.f32(n * m), h = E.f32(n), s = E.f32(n);
    E.K.composition(0, n, G.ip, G.ix, E.i32(lab), m, 0, out);
    E.K.diversity(0, n, m, out, h, s);
    const c = out.copy();
    return { share: c, entropy: h.copy(), boundary: Float32Array.from(lab, (l, i) => (graph.ip[i] === graph.ip[i + 1] ? 0 : 1 - c[i * m + l])) };
  });
}
/** Niches by k-means on the label make-up of each point's `window` nearest points. */
/** ``features`` replaces the shares of each group by the mean of these values (n rows of m). */
export function niches(E, pos, lab, m, { k = 6, window = 30, seed = 0, features = null } = {}) {
  const n = pos[0].length, w = Math.min(window, n - 1);
  const share = E.scope(() => {
    const g = grid(E, ...pos), { idx } = gridKnn(E, g, w), out = E.f32(n * m);
    const full = E.i32(n * (w + 1)), F = full.a, I = idx.a;
    for (let i = 0; i < n; i++) { F[i * (w + 1)] = i; F.set(I.subarray(i * w, i * w + w), i * (w + 1) + 1); }
    const ip = E.i64(Float64Array.from({ length: n + 1 }, (_, i) => i * (w + 1)));
    if (features) E.K.neighbour_mean(0, n, ip, full, m, E.f32(features), out);
    else E.K.composition(0, n, ip, full, E.i32(lab), m, 0, out);
    return out.copy();
  });
  const { lab: raw, center } = kmeans(E, share, m, k, { seed, restarts: 8 });
  const size = new Float64Array(k);
  for (const c of raw) size[c]++;
  const order = argsort(size, -1), rank = new Int32Array(k);
  order.forEach((c, r) => (rank[c] = r));
  const sorted = new Float32Array(k * m);
  order.forEach((c, r) => sorted.set(center.subarray(c * m, c * m + m), r * m));
  return { lab: raw.map((c) => rank[c]), center: sorted };
}
/** Pair correlation g(r), L(r) - r and co-occurrence for all label pairs. */
export function pairFunctions(E, pos, lab, m, { radius, bins = 40 } = {}) {
  return E.scope(() => {
    const n = lab.length, probe = grid(E, ...pos), span = probe.span, flat = span.filter((s) => s > 0), d = flat.length;
    radius ||= Math.min(...flat) / 5;
    const g = grid(E, ...pos, radius / 2), s = E.i32(n), S = s.a, O = g.order.a, out = E.f64(bins * m * m);
    for (let i = 0; i < n; i++) S[i] = lab[O[i]];
    E.K.pair_counts(0, n, g.geo, g.start, g.sx, g.sy, g.sz, s, m, bins, radius, 1, E.f64(span), out);
    const c = out.copy(), size = new Float64Array(m), volume = flat.reduce((a, b) => a * b, 1);
    for (const l of lab) size[l]++;
    const ball = (r) => (d === 2 ? Math.PI * r * r : (4 / 3) * Math.PI * r ** 3), edge = (b) => (radius * b) / bins;
    const pcf = new Float64Array(bins * m * m), L = new Float64Array(bins * m * m), occ = new Float64Array(bins * m * m), run = new Float64Array(m * m);
    for (let b = 0; b < bins; b++) {
      const row = new Float64Array(m), col = new Float64Array(m);
      let all = 0;
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const v = c[(b * m + i) * m + j]; row[i] += v; col[j] += v; all += v; }
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
        const at = (b * m + i) * m + j, pairs = size[i] * (size[j] - (i === j ? 1 : 0)) || 1;
        pcf[at] = (volume * c[at]) / pairs / (ball(edge(b + 1)) - ball(edge(b)));
        run[i * m + j] += (volume * c[at]) / pairs;
        L[at] = (d === 2 ? Math.sqrt(run[i * m + j] / Math.PI) : Math.cbrt((3 * run[i * m + j]) / (4 * Math.PI))) - edge(b + 1);
        occ[at] = row[i] && col[j] ? c[at] / row[i] / (col[j] / all) : 0;
      }
    }
    return { r: Float64Array.from({ length: bins }, (_, b) => edge(b + 1)), pcf, L, occ, radius };
  });
}
export const LIGAND_RECEPTOR = `CXCL13-CXCR5 CCL19-CCR7 CCL21-CCR7 CXCL12-CXCR4 CCL5-CCR5 CXCL9-CXCR3 CXCL10-CXCR3 CCL2-CCR2 CD40LG-CD40 CD80-CD28 CD86-CTLA4 CD274-PDCD1 PDCD1LG2-PDCD1 LGALS9-HAVCR2 TGFB1-TGFBR2 TNF-TNFRSF1A IFNG-IFNGR1 IL7-IL7R IL21-IL21R IL6-IL6R CSF1-CSF1R VEGFA-KDR VEGFA-FLT1 PDGFB-PDGFRB EGF-EGFR AREG-EGFR HGF-MET FGF2-FGFR1 DLL4-NOTCH1 JAG1-NOTCH1 WNT5A-FZD5 TNFSF13B-TNFRSF13C TNFSF11-TNFRSF11A FASLG-FAS SPP1-CD44 FN1-ITGB1 COL1A1-ITGB1 ICAM1-ITGAL VCAM1-ITGA4 SELPLG-SELL`.split(' ').map((s) => s.split('-'));
/** Ligand-receptor products over edges. Receptor values shuffle within each label. */
export function signaling(E, graph, lab, m, pairs, { permutations = 200, seed = 0, offset = 0, tick } = {}) {
  const n = lab.length, rows = [];
  E.scope(() => {
    const G = load(E, graph), L = E.i32(lab), edges = E.i64(m * m), order = E.i32(Int32Array.from(argsort(lab))), first = E.i64(m + 1), f = first.a;
    for (const c of lab) f[c + 1]++;
    for (let c = 0; c < m; c++) f[c + 1] += f[c];
    E.K.edge_counts(0, n, G.ip, G.ix, L, m, edges);
    const ec = Float64Array.from(edges.a, Number), ef = E.f64(ec);
    pairs.forEach(({ ligand, receptor, l, r }, at) => E.scope(() => {
      const x = E.f32(l), y = E.f32(r), s = E.f64(m * m);
      E.K.ligand_receptor(n, G.ip, G.ix, L, m, x, y, s);
      const obs = E.f64(s.a.map((v, i) => (ec[i] ? v / ec[i] : 0))), t = E.f64(m * m), q = E.f64(m * m), ge = E.i64(m * m);
      E.K.ligand_receptor_null(0, permutations, seed + 7919 * (offset + at), 1, n, G.ip, G.ix, L, m, x, y, order, first, obs, ef, E.i32(n), E.f32(n), E.i32(n), E.f64(m * m), E.f64(m * m), t, q, ge);
      for (let i = 0; i < m * m; i++) {
        const o = obs.a[i];
        if (!(o > 0)) continue;
        const mu = t.a[i] / permutations, sd = Math.sqrt(Math.max(0, q.a[i] / permutations - mu * mu));
        rows.push({ ligand, receptor, sender: Math.floor(i / m), receiver: i % m, edges: ec[i], score: o, z: sd > 1e-12 ? (o - mu) / sd : 0, p: (Number(ge.a[i]) + 1) / (permutations + 1) });
      }
      tick?.((at + 1) / pairs.length);
    }));
  });
  const q = bh(rows.map((r) => r.p));
  rows.forEach((r, i) => (r.q = q[i]));
  return rows.sort((a, b) => a.p - b.p || b.z - a.z);
}
/** Signed distance to the nearest point with label `c` (negative inside). */
export function distanceTo(E, pos, lab, c) {
  const n = lab.length, out = new Float32Array(n);
  for (const inside of [false, true]) {
    const from = [], to = [];
    for (let i = 0; i < n; i++) ((lab[i] === c) === inside ? from : to).push(i);
    if (!from.length || !to.length) throw Error('The label must cover some but not all points.');
    E.scope(() => {
      const pick = (at) => pos.map((v) => Float32Array.from(at, (i) => v[i]));
      const g = grid(E, ...pick(to)), q = pick(from).map((v) => E.f32(v)), idx = E.i32(from.length), d = E.f32(from.length);
      E.K.grid_knn(0, from.length, E.i32(Int32Array.from(from, (_, i) => i)), ...q, 0, g.geo, g.start, g.order, g.sx, g.sy, g.sz, 1, idx, d);
      const D = d.a;
      from.forEach((i, j) => (out[i] = inside ? -D[j] : D[j]));
    });
  }
  return out;
}
/** Connected patches of equal labels, or DBSCAN of a subset when radius is given. */
export function regions(E, graph, lab) {
  const n = lab.length, ip = new Float64Array(n + 1), ix = [];
  for (let i = 0; i < n; i++) { for (let e = Number(graph.ip[i]); e < Number(graph.ip[i + 1]); e++) if (lab[graph.ix[e]] === lab[i]) ix.push(graph.ix[e]); ip[i + 1] = ix.length; }
  return E.scope(() => { const out = E.i32(n); E.K.components(n, E.i64(ip), E.i32(Int32Array.from(ix)), out, E.i32(n)); return out.copy(); });
}
/** Local gradient of values over the nearest points: arrows for a vector field. */
export function field(E, pos, values, window = 20) {
  const n = values.length;
  return E.scope(() => {
    const g = grid(E, ...pos), w = Math.min(window, n - 1), { idx } = gridKnn(E, g, w);
    const ip = E.i64(Float64Array.from({ length: n + 1 }, (_, i) => i * w)), out = [E.f32(n), E.f32(n), E.f32(n)];
    E.K.gradient_field(0, n, ip, idx, g.x, g.y, g.z, E.f32(values), +(g.span[2] === 0), ...out);
    return out.map((b) => b.copy());
  });
}
/** Closed surface around the densest `share` of a set of 3D points. */
export function surface(E, pos, { spacing, sigma = 1.5, level = 0.25 } = {}) {
  return E.scope(() => {
    const n = pos[0].length, g = grid(E, ...pos), low = g.geo.a.slice(0, 3);
    spacing ||= Math.max(...g.span) / 72;
    const pad = Math.ceil(3 * sigma) + 1, dims = g.span.map((s) => Math.ceil(s / spacing) + 2 * pad + 2);
    const geo = E.f64([...Array.from(low, (v) => v - pad * spacing), 1 / spacing, ...dims]), vol = E.f32(dims[0] * dims[1] * dims[2]);
    E.K.voxelize(n, g.x, g.y, g.z, E.f32(new Float32Array(n).fill(1)), geo, vol);
    const line = E.f64(Math.max(...dims));
    for (let axis = 0; axis < 3; axis++) E.K.blur_axis(...dims, axis, sigma, vol, line);
    let top = 0;
    const filled = vol.a.filter((v) => v > 1e-4).sort();
    top = filled[Math.floor(filled.length * 0.98)] || 1;
    const count = E.K.isosurface(vol, geo, top * level, 0, E.f32(1)), out = E.f32(Math.max(1, count * 9));
    E.K.isosurface(vol, geo, top * level, count + 1, out);
    return out.a.slice(0, count * 9);
  });
}
export function pathDistance(E, pos, graph, source) {
  const n = source.length;
  return E.scope(() => {
    const G = load(E, graph), len = E.f32(graph.ix.length), l = len.a;
    for (let i = 0; i < n; i++) for (let e = Number(graph.ip[i]); e < Number(graph.ip[i + 1]); e++) { const j = graph.ix[e]; l[e] = Math.hypot(pos[0][i] - pos[0][j], pos[1][i] - pos[1][j], pos[2][i] - pos[2][j]); }
    const d = E.f64(Float64Array.from(source, (s) => (s ? 0 : 1e300)));
    E.K.geodesic(n, G.ip, G.ix, len, d, E.i32(n), E.i32(n));
    return Float32Array.from(d.a, (v) => (v > 1e299 ? NaN : v));
  });
}
