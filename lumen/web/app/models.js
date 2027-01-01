// Published foundation models, run by the Blood engine in the page. Novae is read from
// Hugging Face when the person agrees. A build can hold a reduced copy: weights in 16 bits, vectors of named genes in 8.
import { fetchFile, open } from './io.js';

/** Thrown when this copy of Lumen was made without the model files. */
export const NO_COPY = 'This copy of Lumen comes without the Novae model.';
const HUB = 'https://huggingface.co/prism-oncology';
export const NOVAE = { human: 'Human tissues', mouse: 'Mouse tissues', brain: 'Brain, mouse and human' };

async function bytes(url, lo, hi) {
  const r = await fetch(url, lo === undefined ? {} : { headers: { Range: `bytes=${lo}-${hi - 1}` } }).catch(() => null);
  if (!r) throw Error('The model could not be reached. Lumen reads it from huggingface.co, which this page or network may block.');
  if (!r.ok) throw Error(`The model could not be loaded (${r.status}).`);
  const b = new Uint8Array(await r.arrayBuffer());
  return lo !== undefined && r.status === 200 ? b.slice(lo, hi) : b;
}
/** Where a Hugging Face address leads. Asking once avoids its limit on requests. */
async function final(url) {
  const r = await fetch(url, { headers: { Range: 'bytes=0-7' } }).catch(() => null);
  if (!r?.ok) throw Error('The model could not be reached. Lumen reads it from huggingface.co, which this page or network may block.');
  await r.arrayBuffer();
  return r.url;
}
/** Several byte ranges of one file. Ranges that lie close together are read in one request. */
async function pieces(url, spans, tick, gap = 262144) {
  const runs = [], out = Array(spans.length);
  for (const i of spans.map((_, k) => k).sort((a, b) => spans[a][0] - spans[b][0])) {
    const [lo, hi] = spans[i], last = runs.at(-1);
    if (last && lo - last.hi <= gap) { last.hi = Math.max(last.hi, hi); last.at.push(i); } else runs.push({ lo, hi, at: [i] });
  }
  let next = 0, done = 0;
  await Promise.all(Array.from({ length: 10 }, async () => {
    while (next < runs.length) { const r = runs[next++], b = await bytes(url, r.lo, r.hi); for (const i of r.at) out[i] = b.slice(spans[i][0] - r.lo, spans[i][1] - r.lo); tick?.(++done / runs.length); }
  }));
  return out;
}

const mul = (a, rows, inner, b, cols, add) => { // a[rows, inner] times b[cols, inner] transposed, plus add[cols]
  const out = new Float32Array(rows * cols);
  for (let i = 0; i < rows; i++) for (let j = 0; j < cols; j++) { let s = add ? add[j] : 0; for (let k = 0; k < inner; k++) s += a[i * inner + k] * b[j * inner + k]; out[i * cols + j] = s; }
  return out;
};

/** Tensors of the full model and the vectors of the known genes, by byte ranges from Hugging Face. */
async function fromHub(kind, genes, tick) {
  const base = `${HUB}/novae-${kind}-0/resolve/main`, url = await final(`${base}/model.safetensors`);
  const names = new Map((await (await fetch(`${base}/config.json`).catch(() => { throw Error('The model could not be reached. Lumen reads it from huggingface.co, which this page or network may block.'); })).json()).var_names.map((g, i) => [g.toLowerCase(), i]));
  const size = Number(new DataView((await bytes(url, 0, 8)).buffer).getBigUint64(0, true)), head = JSON.parse(new TextDecoder().decode(await bytes(url, 8, 8 + size)));
  const table = 'cell_embedder.embedding.weight', keys = Object.keys(head).filter((k) => k !== '__metadata__' && k !== table), found = [];
  genes.forEach((g, i) => { const r = names.get(g.toLowerCase()); if (r !== undefined) found.push([i, r]); });
  const d = head[table].shape[1], at = 8 + size + head[table].data_offsets[0];
  const got = (await pieces(url, [...keys.map((k) => head[k].data_offsets.map((v) => v + 8 + size)), ...found.map(([, r]) => [at + r * d * 4, at + (r + 1) * d * 4])], tick)).map((b) => new Float32Array(b.buffer)), raw = new Float32Array(found.length * d);
  found.forEach((_, i) => raw.set(got[keys.length + i], i * d));
  return { w: Object.fromEntries(keys.map((k, i) => [k, got[i]])), known: found.map(([i]) => i), raw };
}
const half = (h) => { const e = (h >> 10) & 31, f = h & 1023, s = h & 0x8000 ? -1 : 1; return e ? s * 2 ** (e - 15) * (1 + f / 1024) : s * 2 ** -14 * (f / 1024); };
/** The same from the copy that comes with Lumen. */
async function included(kind, genes, tick) {
  const file = async (n) => open(await fetchFile(new URL(`../models/${n}.bin`, import.meta.url).href)), a = await file(`novae-${kind}`); tick?.(0.2);
  const b = await file(`novae-vectors-${kind === 'brain' ? 'brain' : 'general'}`), flat = Float32Array.from(a.get(a.head.weights), half), w = {}, d = 512;
  let q = 0;
  for (const [k, shape] of Object.entries(a.head.shapes)) { const size = shape.reduce((x, y) => x * y, 1); w[k] = flat.subarray(q, q + size); q += size; }
  const at = new Map(b.head.genes.map((g, i) => [g, i])), found = []; genes.forEach((g, i) => { const r = at.get(g.toLowerCase()); if (r !== undefined) found.push([i, r]); });
  const step = b.get(b.head.step), all = new Int8Array(b.bytes.buffer, b.base + b.head.vectors.at, b.head.vectors.length), raw = new Float32Array(found.length * d);
  found.forEach(([, r], i) => { for (let k = 0; k < d; k++) raw[i * d + k] = all[r * d + k] * step[r]; });
  tick?.(1);
  return { w, known: found.map(([i]) => i), raw };
}

/** Encoder weights of Novae, packed in the order that the kernel reads. */
export async function novaeWeights(kind, genes, tick, full = false) {
  // Never fall back to the download in silence: its byte ranges can show Hugging Face which genes were measured.
  const got = await (full ? fromHub(kind, genes, tick) : included(kind, genes, tick).catch(() => { throw Error(NO_COPY); })), G = got.known.length, d = 512;
  const w = Object.fromEntries(Object.entries(got.w).map(([k, v]) => [k.replace('encoder.gnn.convs.', '').replace('encoder.node_aggregation.attention_aggregation.', ''), v]));
  let raw = got.raw;
  raw = mul(raw, G, d, w['cell_embedder.linear.weight'], d, w['cell_embedder.linear.bias']);
  for (let k = 0; k < d; k++) { let s = 0; for (let i = 0; i < G; i++) s += raw[i * d + k] ** 2; s = Math.max(Math.sqrt(s), 1e-12); for (let i = 0; i < G; i++) raw[i * d + k] /= s; }
  const swap = (c) => Array.from({ length: 16 * c }, (_, i) => (i % 16) * c + Math.floor(i / 16)), pick = (v, o) => Float32Array.from(o, (i) => v[i]);
  const turn = (m, out, inn, o, b) => { const t = new Float32Array(out * inn); for (let j = 0; j < inn; j++) for (let i = 0; i < out; i++) t[j * out + i] = m[o[i] * inn + (b ? b[j] : j)]; return t; };
  const parts = [], plain = Array.from({ length: 64 }, (_, i) => i);
  let before = null, first;
  for (let k = 0; k < 10; k++) {
    const c = k === 9 ? 64 : 8, o = swap(c), sides = ['l', 'r'].map((s) => [w[`${k}.lin_${s}.weight`], pick(w[`${k}.lin_${s}.bias`], o)]);
    if (!k) first = sides.map(([m, b]) => { const r = new Float32Array(16 * c * d); o.forEach((j, i) => r.set(m.subarray(j * d, (j + 1) * d), i * d)); return { w: mul(raw, G, d, r, 16 * c), b }; });
    else for (const [m, b] of sides) parts.push(turn(m, 16 * c, 128, o, before), b);
    parts.push(pick(w[`${k}.lin_edge.weight`], o), pick(w[`${k}.att`], o), k === 9 ? w['9.bias'] : pick(w[`${k}.bias`], o));
    before = o;
  }
  parts.push(w['gate_nn.weight'], w['gate_nn.bias'], turn(w['nn.weight'], 64, 64, plain), w['nn.bias']);
  const packed = new Float32Array(parts.reduce((s, p) => s + p.length, 0));
  parts.reduce((q, p) => (packed.set(p, q), q + p.length), 0);
  return { genes: got.known, first, packed, prototypes: w['swav_head._prototypes'] };
}

/** First linear maps of every cell: z scores of the known genes times the gene weights. csc stores the cells of each gene. */
export function novaeInput(E, csc, weights) {
  const n = csc.n, list = weights.genes, ip = new BigInt64Array(list.length + 1);
  list.forEach((g, i) => (ip[i + 1] = ip[i] + csc.ip[g + 1] - csc.ip[g]));
  const ix = new Int32Array(Number(ip[list.length])), v = new Float32Array(ix.length), gain = new Float32Array(list.length), shift = new Float64Array(list.length);
  list.forEach((g, i) => {
    const a = Number(csc.ip[g]), b = Number(csc.ip[g + 1]), q = Number(ip[i]);
    ix.set(csc.ix.subarray(a, b), q); v.set(csc.d.subarray(a, b), q);
    let s = 0, ss = 0;
    for (let e = a; e < b; e++) { s += csc.d[e]; ss += csc.d[e] ** 2; }
    const mean = s / n, sd = Math.sqrt(Math.max(0, ss / n - mean * mean)) + 1e-8;
    gain[i] = 1 / sd; shift[i] = mean / sd;
  });
  return E.scope(() => {
    const P = E.i64(ip), X = E.i32(ix), V = E.f32(v), F = E.f32(gain);
    return weights.first.map(({ w, b }) => E.scope(() => {
      const base = Float32Array.from(b, (c, k) => { let s = c; for (let i = 0; i < list.length; i++) s -= shift[i] * w[i * 128 + k]; return s; }), W = E.f32(w), O = E.f32(n * 128), o = O.a;
      for (let i = 0; i < n; i++) o.set(base, i * 128);
      E.K.project_genes(0, n, list.length, P, X, V, F, 128, W, O);
      return O.copy();
    }));
  });
}

/** Room that the largest neighborhood needs. */
export function bounds({ ip, ix }) {
  const n = ip.length - 1;
  let cap = 1, most = 0;
  for (let i = 0; i < n; i++) { const a = Number(ip[i]), b = Number(ip[i + 1]); let s = 1 + b - a; most = Math.max(most, b - a); for (let e = a; e < b; e++) s += Number(ip[ix[e] + 1] - ip[ix[e]]); cap = Math.max(cap, s); }
  cap = Math.min(cap, n);
  return { cap, room: cap * (most + 1) };
}
/** Put a model and its input into engine memory, and return a function that encodes cells lo..hi. */
export function encoder(E, { ip, ix, dist, left, right, packed, cap, room }) {
  const n = ip.length - 1, A = [E.i64(ip), E.i32(ix), E.f32(dist), E.f32(left), E.f32(right), E.f32(packed)], place = E.i32(n);
  place.a.fill(-1);
  const work = [E.i32(cap), E.i64(cap + 1), E.i32(room), E.f32(room), E.f32(cap * 1024), E.f32(cap * 1024), E.f32(cap * 128), E.f32(Math.max(1024, cap)), E.f32(room * 16)];
  return (lo, hi) => E.scope(() => {
    const out = E.f32((hi - lo) * 64), moved = Object.assign(Object.create(Object.getPrototypeOf(out)), out, { at: out.at - lo * 256 });
    E.K.graph_encoder(lo, hi, ...A, cap, room, place, ...work, moved);
    return out.copy();
  });
}

/** Prototype of each cell, then average linkage on cosine distance until `count` domains hold cells. */
export function domainsOf(z, prototypes, count, valid) {
  const K = prototypes.length / 64, n = z.length / 64, leaf = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) { if (!valid[i]) continue; let top = -Infinity; for (let k = 0; k < K; k++) { let s = 0; for (let c = 0; c < 64; c++) s += z[i * 64 + c] * prototypes[k * 64 + c]; if (s > top) { top = s; leaf[i] = k; } } }
  const norm = Array.from({ length: K }, (_, k) => Math.hypot(...prototypes.subarray(k * 64, k * 64 + 64))), D = new Float64Array(K * K), size = new Int32Array(K).fill(1), group = Int32Array.from({ length: K }, (_, k) => k), alive = new Set(group);
  for (let a = 0; a < K; a++) for (let b = 0; b < K; b++) { let s = 0; for (let c = 0; c < 64; c++) s += prototypes[a * 64 + c] * prototypes[b * 64 + c]; D[a * K + b] = 1 - s / (norm[a] * norm[b]); }
  const used = new Set(leaf); used.delete(-1);
  const held = () => new Set([...used].map((k) => group[k])).size;
  while (held() > count && alive.size > 1) {
    let best = Infinity, p = 0, q = 0;
    for (const a of alive) for (const b of alive) if (a < b && D[a * K + b] < best) { best = D[a * K + b]; p = a; q = b; }
    for (const c of alive) if (c !== p && c !== q) D[p * K + c] = D[c * K + p] = (size[p] * D[p * K + c] + size[q] * D[q * K + c]) / (size[p] + size[q]);
    size[p] += size[q]; alive.delete(q);
    for (let k = 0; k < K; k++) if (group[k] === q) group[k] = p;
  }
  const tally = new Map();
  for (const k of leaf) if (k >= 0) tally.set(group[k], (tally.get(group[k]) || 0) + 1);
  const rank = new Map([...tally].sort((a, b) => b[1] - a[1]).map(([g], i) => [g, i])), m = rank.size, codes = Int32Array.from(leaf, (k) => (k < 0 ? m : rank.get(group[k])));
  return { codes, labels: [...Array.from({ length: m }, (_, i) => `Domain ${i + 1}`), ...(codes.includes(m) ? ['No neighbors'] : [])] };
}

/** Clusters of the embedding, taken by direction as the model does. */
export function clustersOf(z, valid, cluster) {
  const n = valid.length, at = [];
  for (let i = 0; i < n; i++) if (valid[i]) at.push(i);
  const unit = new Float32Array(at.length * 64);
  at.forEach((i, q) => { const r = z.subarray(i * 64, i * 64 + 64), s = Math.hypot(...r) || 1; for (let c = 0; c < 64; c++) unit[q * 64 + c] = r[c] / s; });
  const lab = cluster(unit), m = lab.reduce((a, b) => Math.max(a, b), 0) + 1, codes = new Int32Array(n).fill(m);
  at.forEach((i, q) => (codes[i] = lab[q]));
  return { codes, labels: [...Array.from({ length: m }, (_, i) => `Domain ${i + 1}`), ...(at.length < n ? ['No neighbors'] : [])] };
}
