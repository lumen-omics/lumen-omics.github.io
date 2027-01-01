// A few extra copies of the engine, so that work that splits by cell uses several processor cores.
// Each copy has its own memory: no special server headers are needed.
import * as L from './core.js';
import { applyShifts } from './samples.js';
import { encoder } from './models.js';

if (typeof WorkerGlobalScope !== 'undefined' && self.name === 'lumen-pool') {
  let E, X, C, start, order, d, lists, encode;
  self.onmessage = ({ data: m }) => {
    if (m.module) { E = new L.Engine(m.module, m.table); return; }
    if (m.x) { E.top = E.base ??= E.top; d = m.d; lists = m.lists; X = E.f32(m.x); C = E.f32(m.center); start = E.i64(m.start); order = E.i32(m.order); return; }
    if (m.packed) { E.top = E.base ??= E.top; encode = encoder(E, m); return; }
    if (m.cells) { const out = encode(...m.cells); self.postMessage({ lo: m.cells[0], out }, [out.buffer]); return; }
    if (m.steps) { const out = applyShifts(E, m.part, m.d, m.batch, m.nb, m.k, m.steps); self.postMessage({ lo: m.lo, out }, [out.buffer]); return; }
    const { lo, hi, k, probe } = m, r = E.scope(() => {
      // The kernel writes rows lo..hi; the block is moved so that row lo sits at the start.
      const idx = E.i32((hi - lo) * k), dist = E.f32((hi - lo) * k), move = (b) => Object.assign(Object.create(Object.getPrototypeOf(b)), b, { at: b.at - lo * k * 4 });
      E.K.dense_knn(lo, hi, d, X, lists, C, start, order, probe, k, move(idx), move(dist), E.i32(probe), E.f32(probe));
      return { lo, idx: idx.copy(), dist: dist.copy() };
    });
    self.postMessage(r, [r.idx.buffer, r.dist.buffer]);
  };
}

export class Pool {
  constructor(module, table) {
    const cores = globalThis.navigator?.hardwareConcurrency || 1;
    this.size = typeof Worker === 'undefined' ? 0 : Math.min(6, Math.max(1, cores - 1));
    this.start = () => { this.workers ||= Array.from({ length: this.size }, () => { const w = new Worker(new URL('./pool.js', import.meta.url), { type: 'module', name: 'lumen-pool' }); w.postMessage({ module, table }); return w; }); return this.workers; };
  }
  /** Give out blocks of rows until all n are done. ask(lo, hi) makes the message, take(reply) stores the answer and returns its number of rows. */
  async run(n, block, ask, take, tick, first) {
    let next = 0, done = 0;
    await Promise.all(this.start().map((w) => new Promise((ok, no) => {
      const give = () => { if (next >= n) return ok(); const lo = next, hi = (next = Math.min(n, next + block)); w.postMessage(ask(lo, hi)); };
      w.onerror = (e) => no(Error(e.message || 'A calculation worker stopped.'));
      w.onmessage = ({ data: r }) => { done += take(r); tick?.(done / n); give(); };
      if (first) w.postMessage(first);
      give();
    })));
  }
  /** The k nearest rows of every row. Same result as one core. */
  async knn({ x, d, center, lists, start, order, probe, k }, tick) {
    const n = x.length / d, idx = new Int32Array(n * k), dist = new Float32Array(n * k);
    await this.run(n, Math.ceil(n / (this.size * 10)), (lo, hi) => ({ lo, hi, k, probe }), (r) => { idx.set(r.idx, r.lo * k); dist.set(r.dist, r.lo * k); return r.idx.length / k; }, tick, { x, d, center, lists, start, order });
    return { idx, dist };
  }
  /** Novae's 64 numbers for every cell. */
  async encode(input, tick) {
    const n = input.ip.length - 1, out = new Float32Array(n * 64);
    if (!this.size) { const E = input.engine; return E.scope(() => { const f = encoder(E, input); for (let lo = 0; lo < n; lo += 256) { const hi = Math.min(n, lo + 256); out.set(f(lo, hi), lo * 64); tick?.(hi / n); } return out; }); }
    const { engine, ...first } = input;
    await this.run(n, 256, (lo, hi) => ({ cells: [lo, hi] }), (r) => { out.set(r.out, r.lo * 64); return r.out.length / 64; }, tick, first);
    return out;
  }
  /** Apply the shifts that Harmony learned. */
  async shift({ x, d, batch, nb, k, steps }, tick) {
    const out = new Float32Array(x.length);
    await this.run(batch.length, 20000, (lo, hi) => ({ lo, part: x.slice(lo * d, hi * d), batch: batch.slice(lo, hi), d, nb, k, steps }), (r) => { out.set(r.out, r.lo * d); return r.out.length / d; }, tick);
    return out;
  }
}
