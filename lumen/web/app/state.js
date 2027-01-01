// The shared state of a session. Views read it and listen for changes; that is all the linking there is.

export const PALETTE = '#087f74,#f8c028,#f098f8,#7068e8,#989800,#00b8a0,#884800,#8030a0,#60e8a8,#5090c0,#987010,#b880f8,#f08070,#7068a8,#d03868,#f0a868,#88c8c0,#0058c8,#a02050,#48b8d0,#784880,#309898,#c0a820,#a84840,#b87858,#b0c090,#68e0e0,#4078c8'.split(',');
export const rgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
const mix = (stops) => {
  const s = stops.map(rgb), out = new Uint8Array(768);
  for (let i = 0; i < 256; i++) { const t = (i / 255) * (s.length - 1), k = Math.min(s.length - 2, Math.floor(t)); for (let c = 0; c < 3; c++) out[i * 3 + c] = s[k][c] + (s[k + 1][c] - s[k][c]) * (t - k); }
  return out;
};
export const SCALES = {
  light: { seq: mix(['#e3e8e7', '#a9d3cb', '#4fa79c', '#087f74', '#04403f']), div: mix(['#1f4e8c', '#8fb0d6', '#eceeed', '#e3a07f', '#a63d1c']) },
  dark: { seq: mix(['#26343a', '#1d5f5c', '#0d9285', '#62cdb9', '#e0fff6']), div: mix(['#7fb2f5', '#3d628f', '#2c363b', '#9a5a3c', '#ffab83']) },
};
export const css = (lut, t) => { const i = Math.max(0, Math.min(255, Math.round(t * 255))) * 3; return `rgb(${lut[i]} ${lut[i + 1]} ${lut[i + 2]})`; };

const listeners = new Set();
export const on = (fn) => (listeners.add(fn), () => listeners.delete(fn));
export const emit = (...what) => { const w = new Set(what); for (const fn of [...listeners]) fn(w); };

export const S = {
  data: null, color: null, group: null, hidden: {}, sel: null, selected: 0, hover: -1,
  tables: {}, matrices: {}, curves: null, arrows: null, surfaces: {}, markers: [], genes: [], views: [], log: [], dark: false, columns: new Map(), paint: new Map(), cams: {}, design: {}, sampleMap: null,
};

// ------------------------------------------------------------------ worker

const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' }), calls = new Map();
let next = 0;
worker.onmessage = ({ data: m }) => {
  const c = calls.get(m.id);
  if (!c) return;
  if (m.tick) return c.tick?.(m.tick);
  if (m.part) return c.part?.(m.part);
  calls.delete(m.id);
  if (m.error) c.no(Error(m.error));
  else c.ok(Object.assign(m.ok, { ms: m.ms }));
};
worker.onerror = (e) => { for (const c of calls.values()) c.no(Error(e.message || 'The analysis engine could not start.')); calls.clear(); };
export const call = (op, args, hooks = {}) => new Promise((ok, no) => { const id = ++next; calls.set(id, { ok, no, ...hooks }); worker.postMessage({ id, op, args }); });

// ------------------------------------------------------------------ data

export const colorOf = (set, i) => { const s = S.data.sets[set]; return s.neutral === i || i >= s.labels.length ? (S.dark ? '#46545b' : '#cfd6d8') : s.colors?.[i] || PALETTE[i % PALETTE.length]; };
export const active = () => S.data && S.group && S.data.sets[S.group];
export const counts = (set) => { const s = S.data.sets[set]; if (s.size?.codes !== s.codes) { const c = new Int32Array(s.labels.length + 1); for (const k of s.codes) c[k]++; s.size = { codes: s.codes, c }; } return s.size.c; };
/** Codes and labels ready for an analysis that needs every cell labeled. */
export function complete(name = S.group) {
  const s = S.data.sets[name];
  if (!s) throw Error('Choose or compute a cell grouping first.');
  return counts(name)[s.labels.length] ? { codes: s.codes, labels: [...s.labels, 'Unlabeled'] } : { codes: s.codes, labels: s.labels };
}
export async function geneValues(g) {
  if (!S.columns.has(g)) {
    if (S.columns.size > 64) S.columns.delete(S.columns.keys().next().value);
    const p = call('column', { gene: g });
    S.columns.set(g, p.then((c) => { delete c.ms; return c; }));
  }
  return S.columns.get(g);
}
/** Lower and upper color limits: 1st and 99th percentile, symmetric for signed values. */
export function limits(v, gene) {
  const s = [];
  const step = Math.max(1, Math.floor(v.length / 40000));
  for (let i = 0; i < v.length; i += step) if (Number.isFinite(v[i]) && (!gene || v[i] > 0)) s.push(v[i]);
  s.sort((a, b) => a - b);
  if (!s.length) return { lo: 0, hi: 1, div: false };
  const q = (p) => s[Math.min(s.length - 1, Math.floor(p * s.length))];
  let lo = gene ? 0 : q(0.01), hi = q(0.99);
  const div = lo < 0 && hi > 0;
  if (div) { hi = Math.max(-lo, hi); lo = -hi; }
  if (hi <= lo) hi = lo + 1;
  return { lo, hi, div };
}
export const keyOf = (c) => (c ? `${c.kind}:${c.name}` : 'none');
/** RGBA per cell for one encoding. Alpha is the drawing priority (0 hidden, 1 dimmed). Cached until the state changes. */
export async function paint(c) {
  const key = keyOf(c), hit = S.paint.get(key);
  if (hit) return hit;
  const job = (async () => {
    const { data } = S, n = data.n, out = new Uint8Array(n * 4), sel = S.sel, hid = S.hidden[S.group], hg = hid?.size ? data.sets[S.group].codes : null;
    const dim = S.dark ? [58, 69, 75] : [214, 220, 222];
    let info = {};
    if (c?.kind === 'set') {
      const s = data.sets[c.name], col = Array.from({ length: s.labels.length + 1 }, (_, i) => rgb(colorOf(c.name, i)));
      for (let i = 0, j = 0; i < n; i++, j += 4) { const k = s.codes[i], p = col[k]; out[j] = p[0]; out[j + 1] = p[1]; out[j + 2] = p[2]; out[j + 3] = s.neutral === k || k >= s.labels.length ? 60 : 200; }
    } else if (c) {
      const v = c.kind === 'gene' ? await geneValues(c.name) : data.numbers[c.name], l = (info = limits(v, c.kind === 'gene')), lut = SCALES[S.dark ? 'dark' : 'light'][l.div ? 'div' : 'seq'], k = 255 / (l.hi - l.lo);
      for (let i = 0, j = 0; i < n; i++, j += 4) {
        const t = Math.max(0, Math.min(255, (v[i] - l.lo) * k)) | 0;
        if (!Number.isFinite(v[i])) { out[j] = dim[0]; out[j + 1] = dim[1]; out[j + 2] = dim[2]; out[j + 3] = 20; continue; }
        out[j] = lut[t * 3]; out[j + 1] = lut[t * 3 + 1]; out[j + 2] = lut[t * 3 + 2]; out[j + 3] = 30 + 0.85 * (l.div ? Math.abs(t - 127) * 2 : t);
      }
    } else for (let j = 0; j < n * 4; j += 4) { out[j] = 8; out[j + 1] = 127; out[j + 2] = 116; out[j + 3] = 200; }
    if (sel || hg) for (let i = 0, j = 0; i < n; i++, j += 4) {
      if (hg && hid.has(hg[i])) out[j + 3] = 0;
      else if (sel && !sel[i]) { out[j] = dim[0]; out[j + 1] = dim[1]; out[j + 2] = dim[2]; out[j + 3] = 1; }
    }
    return { rgba: out, ...info };
  })();
  S.paint.set(key, job);
  return job;
}
export const repaint = (...also) => { S.paint.clear(); emit('paint', ...also); };
export function setColor(c) {
  S.color = c;
  if (c?.kind === 'set') S.group = c.name;
  if (c?.kind === 'gene' && !S.genes.includes(c.name)) S.genes = [c.name, ...S.genes].slice(0, 12);
  repaint('color', 'group');
}
export function select(mask) {
  let k = 0;
  if (mask) for (const v of mask) k += v;
  S.sel = k ? mask : null;
  S.selected = k;
  repaint('select');
}
export function selectGroup(set, i, add) {
  const { codes } = S.data.sets[set], m = add && S.sel ? S.sel.slice() : new Uint8Array(S.data.n);
  const was = S.pick && S.pick.set === set && S.pick.i === i && !add;
  if (was) { S.pick = null; return select(null); }
  S.pick = { set, i };
  for (let k = 0; k < codes.length; k++) if (codes[k] === i) m[k] = 1;
  select(m);
}
export const hover = (i) => { if (S.hover !== i) { S.hover = i; emit('hover'); } };
/** Put an analysis result into the session. Returns the names that were added. */
export function merge(r) {
  const { data } = S;
  Object.assign(data.sets, r.sets || {});
  Object.assign(data.numbers, r.numbers || {});
  Object.assign(data.embeddings, r.embeddings || {});
  for (const k in r.sets || {}) delete S.hidden[k];
  if (r.table) S.tables[r.table.name] = r.table;
  if (r.matrix) S.matrices[r.matrix.name] = r.matrix;
  if (r.curves) S.curves = r.curves;
  if (r.arrows) S.arrows = r.arrows;
  if (r.markers) S.markers = r.markers;
}
export const fmt = (v) => {
  if (v === null || v === undefined || Number.isNaN(v)) return '–';
  if (typeof v !== 'number') return String(v);
  const a = Math.abs(v);
  if (a >= 1000) return Math.round(v).toLocaleString('en-GB');
  if (a === 0) return '0';
  if (a < 0.001) return v.toExponential(1).replace('e-', 'e−');
  return String(+v.toPrecision(3));
};

/** What one point is: a cell, a spot of an array or a bead. */
export const things = (d = S.data) => /visium hd/i.test(d?.technology || '') ? 'bins' : /visium/i.test(d?.technology || '') ? 'spots' : /slide-?seq/i.test(d?.technology || '') ? 'beads' : 'cells';
