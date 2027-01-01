// Reading files. Runs in the worker. Every reader returns the same object:
// { title, n, genes, values, matrix {n,g,ip,ix,d}, pos [x,y,z], sets, numbers, embeddings, library, image, ... }
import { spread, origin } from './results.js';

const TYPE = { u8: Uint8Array, u16: Uint16Array, i32: Int32Array, f32: Float32Array };

async function gunzip(buffer) {
  const b = new Uint8Array(buffer, 0, 2);
  if (b[0] !== 0x1f || b[1] !== 0x8b) return buffer;
  return new Response(new Blob([buffer]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
}

/** A file in Lumen's own container: its header and its columns. */
export async function open(buffer) {
  buffer = await gunzip(buffer);
  const bytes = new Uint8Array(buffer), text = new TextDecoder();
  if (text.decode(bytes.subarray(0, 4)) !== 'LUM2') throw Error('This is not a Lumen 2 file.');
  const size = new DataView(buffer).getUint32(4, true), head = JSON.parse(text.decode(bytes.subarray(8, 8 + size))), base = 8 + size;
  const get = ({ type, length, at }) => {
    const out = new TYPE[type](length), u = new Uint8Array(out.buffer), w = out.BYTES_PER_ELEMENT;
    for (let p = 0; p < w; p++) { const src = base + at + p * length; for (let i = 0, j = p; i < length; i++, j += w) u[j] = bytes[src + i]; }
    return out;
  };
  return { head, get, bytes, base };
}

/** Fetch a file. Hosts that serve no binary files have the same bytes as base64 in JSON. */
export async function fetchFile(url) {
  let r = await fetch(url).catch(() => ({ ok: false, status: 'no connection' }));
  if (!r.ok && /\.bin$/.test(url)) {
    const name = url.replace(/\.bin$/, ''), json = async (u) => (await fetch(u)).json(), j = await fetch(`${name}.json`).catch(() => r);
    if (j.ok) {
      // Hosts that serve no binary files: the same bytes as text, in several files when large. Two characters hold 13 bits.
      const bytes = ([text, size]) => {
        if (!size) return Uint8Array.from(atob(text), (c) => c.charCodeAt(0)).buffer;
        const u = new Uint8Array(size), digit = (i) => { const c = text.charCodeAt(i) - 35; return c > 57 ? c - 1 : c; };
        for (let i = 0, k = 0, bits = 0, v = 0; k < size; i += 2) for (v |= (digit(i) + 91 * digit(i + 1)) << bits, bits += 13; bits > 7 && k < size; v >>= 8, bits -= 8) u[k++] = v;
        return u.buffer;
      };
      const head = await j.json();
      if (!head.parts) return bytes(head);
      return new Blob(await Promise.all(Array.from({ length: head.parts }, async (_, i) => bytes(await json(`${name}-${i}.json`))))).arrayBuffer();
    }
  }
  if (!r.ok) throw Error(`The data could not be loaded (${r.status}).`);
  return r.arrayBuffer();
}

/** One file of `write_genes`: counts by gene. */
export async function readGenes(buffer) {
  const { head, get } = await open(buffer), cells = get(head.cells), near = get(head.near), far = get(head.far), d = get(head.data), ip = new Float64Array(cells.length + 1), ix = new Int32Array(near.length);
  for (let g = 0, e = 0, f = 0; g < cells.length; g++) {
    for (let i = 0, end = e + cells[g]; e < end; e++) ix[e] = i += near[e] === 255 ? far[f++] : near[e];
    ip[g + 1] = e;
  }
  return { ip, ix, d };
}

export async function readLum(buffer) {
  const { head, get, bytes, base } = await open(buffer);
  const rows = get(head.matrix.rows), gaps = get(head.matrix.gaps), raw = get(head.matrix.data);
  const n = head.n, ip = new BigInt64Array(n + 1), ix = new Int32Array(gaps.length);
  for (let i = 0, e = 0; i < n; i++) {
    for (let j = 0, k = e + rows[i]; e < k; e++) ix[e] = j += gaps[e];
    ip[i + 1] = BigInt(e);
  }
  const map = (o, f) => Object.fromEntries(Object.entries(o || {}).map(([k, v]) => [k, f(v)]));
  return {
    ...head,
    matrix: { n, g: head.genes.length, ip, ix, d: Float32Array.from(raw) },
    pos: [0, 1, 2].map((i) => (head.position[i] ? get(head.position[i]) : new Float32Array(n))),
    embeddings: map(head.embeddings, (v) => ({ dims: v.dims, data: get(v) })),
    sets: map(head.sets, (v) => ({ labels: v.labels, codes: Int32Array.from(get(v)) })),
    numbers: map(head.numbers, (v) => Float32Array.from(get(v))),
    library: head.library ? Float32Array.from(get(head.library)) : null,
    image: head.image ? { blob: new Blob([bytes.slice(base + head.image.at, base + head.image.at + head.image.length)], { type: head.image.type }), rect: head.image.rect } : null,
  };
}

// ------------------------------------------------------------------ HDF5

async function hdf5(file) {
  const h5 = await import('../vendor/hdf5_hl.js');
  const { FS } = await h5.ready;
  FS.writeFile('/in.h5', new Uint8Array(await file.arrayBuffer()));
  return new h5.File('/in.h5', 'r');
}
const bigs = (v) => (v instanceof BigInt64Array ? v : BigInt64Array.from(v, (x) => BigInt(x)));
const strings = (v) => Array.from(v, (s) => (typeof s === 'string' ? s.replace(/\0+$/, '') : String(s)));
/** Sparse columns to sparse rows, or back. */
function flip(m, rows) {
  const cols = m.ip.length - 1, ip = new BigInt64Array(rows + 1), count = new Float64Array(rows + 1);
  for (const r of m.ix) count[r + 1]++;
  for (let i = 0; i < rows; i++) count[i + 1] += count[i];
  for (let i = 0; i <= rows; i++) ip[i] = BigInt(count[i]);
  const ix = new Int32Array(m.ix.length), d = new Float32Array(m.ix.length);
  for (let c = 0; c < cols; c++) for (let e = Number(m.ip[c]); e < Number(m.ip[c + 1]); e++) { const t = count[m.ix[e]]++; ix[t] = c; d[t] = m.d[e]; }
  return { ip, ix, d };
}
function fromDense(v, n, g) {
  const ip = new BigInt64Array(n + 1), ix = [], d = [];
  for (let i = 0; i < n; i++) { for (let j = 0; j < g; j++) if (v[i * g + j]) { ix.push(j); d.push(v[i * g + j]); } ip[i + 1] = BigInt(ix.length); }
  return { n, g, ip, ix: Int32Array.from(ix), d: Float32Array.from(d) };
}
const integral = (d) => { for (let i = 0; i < Math.min(d.length, 50000); i++) if (d[i] < 0 || d[i] !== Math.round(d[i])) return false; return true; };
/** Names must be unique, as in Scanpy: a repeated name gets -1, -2, ... */
function unique(names) {
  const seen = new Map(), all = new Set(names);
  return names.map((s) => {
    if (!seen.has(s)) { seen.set(s, 0); return s; }
    let k = seen.get(s), t;
    do t = `${s}-${++k}`; while (all.has(t));
    seen.set(s, k); all.add(t);
    return t;
  });
}

function readAnndata(f, warn) {
  const at = (p) => f.get(p), attr = (o, k) => { const a = o?.attrs?.[k]; return a ? a.value : undefined; };
  const keys = (p) => { const o = at(p); return o && o.keys ? o.keys() : []; };
  const matrix = (p) => {
    const o = at(p);
    if (!o) return null;
    if (!o.keys) { const [n, g] = o.shape; return fromDense(o.value, n, g); }
    const kind = String(attr(o, 'encoding-type') || ''), shape = Array.from(attr(o, 'shape') || attr(o, 'h5sparse_shape') || [], Number);
    const m = { ip: bigs(at(`${p}/indptr`).value), ix: Int32Array.from(at(`${p}/indices`).value, Number), d: Float32Array.from(at(`${p}/data`).value, Number) };
    const csc = kind.startsWith('csc') || (shape.length && m.ip.length - 1 === shape[1] && shape[0] !== shape[1]);
    return { n: shape[0], g: shape[1], ...(csc ? flip(m, shape[0]) : m) };
  };
  const index = (p) => { const key = attr(at(p), '_index') || '_index'; return strings(plain(`${p}/${key}`) || plain(`${p}/index`)); };
  // Newer files keep columns with missing values, and all text, as a group of values and a mask.
  const plain = (p) => { const o = at(p); if (!o) return null; if (!o.keys) return o.value; const v = at(`${p}/values`)?.value, k = at(`${p}/mask`)?.value; return v && k ? Array.from(v, (x, i) => (k[i] ? (typeof x === 'string' ? '' : NaN) : x)) : v; };
  // Prefer raw counts: a layer called counts, then X if integral, then raw/X.
  let m, genes = index('var'), from = 'X';
  for (const p of ['layers/counts', 'X', 'raw/X', 'layers/raw_counts']) {
    if (!at(p)) continue;
    const c = matrix(p);
    if (integral(c.d)) { m = c; from = p; break; }
  }
  const counts = !!m;
  if (!m) { m = matrix('X'); warn('No raw counts were found, so X is used as it is. Quality control and normalization are skipped.'); }
  if (from === 'raw/X') genes = index('raw/var');
  const symbol = ['gene_symbols', 'feature_name', 'gene_name', 'SYMBOL'].find((k) => keys('var').includes(k));
  if (symbol && from !== 'raw/X' && /^ENS/.test(genes[0])) { const c = column(`var/${symbol}`); if (c) genes = c.labels ? Array.from(c.codes, (i) => c.labels[i]) : strings(c); }
  function column(p) {
    const o = at(p);
    if (!o) return null;
    if (o.keys) {
      if (!o.keys().includes('codes')) return plain(p);
      return { labels: strings(plain(`${p}/categories`)), codes: Int32Array.from(at(`${p}/codes`).value, Number) };
    }
    const v = o.value, ref = attr(o, 'categories');
    if (ref && at(`${p.split('/')[0]}/__categories/${p.split('/').pop()}`)) return { labels: strings(at(`${p.split('/')[0]}/__categories/${p.split('/').pop()}`).value), codes: Int32Array.from(v, Number) };
    return v;
  }
  const n = m.n, sets = {}, numbers = {};
  const skip = attr(at('obs'), '_index') || '_index';
  for (const k of keys('obs')) {
    if (k === skip || k === '__categories') continue;
    let c; try { c = column(`obs/${k}`); } catch { continue; }
    if (!c) continue;
    if (!c.labels && typeof c[0] === 'string') { const s = strings(c), u = [...new Set(s)].sort(); if (u.length > 200) continue; const i = new Map(u.map((v, j) => [v, j])); c = { labels: u, codes: Int32Array.from(s, (v) => i.get(v)) }; }
    if (c.labels) { if (c.labels.length <= 400) sets[k] = { labels: c.labels, codes: c.codes.map((v) => (v < 0 ? c.labels.length : v)) }; } else if (c.length === n) numbers[k] = Float32Array.from(c, Number);
  }
  const embeddings = {}, more = { sets, numbers, origin: {} };
  for (const k of [...Object.keys(sets), ...Object.keys(numbers)]) if (origin(k)) more.origin[k] = origin(k);
  let pos = null;
  for (const k of keys('obsm')) {
    const o = at(`obsm/${k}`);
    // A table with named columns, as cell2location and decoupler write them.
    if (o?.keys && String(attr(o, 'encoding-type')) === 'dataframe') { const skip = attr(o, '_index') || '_index', cols = Array.from(attr(o, 'column-order') || o.keys().filter((c) => c !== skip), String); spread(k, cols, (j) => Float32Array.from(at(`obsm/${k}/${cols[j]}`).value, Number), n, more); continue; }
    if (!o?.shape || o.shape.length !== 2 || o.shape[1] < 2) continue;
    const d = o.shape[1];
    if (/^spatial/i.test(k) || /^X_spatial$/i.test(k)) {
      if (!pos || k === 'spatial3d') { const v = o.value; pos = [0, 1, 2].map((c) => Float32Array.from({ length: n }, (_, i) => (c < d ? Number(v[i * d + c]) : 0))); }
    } else if (d <= 3 || /umap|tsne/i.test(k)) { const v = o.value, e = Math.min(d, 3); embeddings[k.replace(/^X_/, '')] = { dims: e, data: Float32Array.from({ length: n * e }, (_, i) => Number(v[Math.floor(i / e) * d + (i % e)])) }; }
  }
  // The tissue picture, where Scanpy and Squidpy keep it. Only for a file with one section.
  let tissue = null; const libs = keys('uns/spatial');
  if (libs.length === 1 && pos) {
    const p = `uns/spatial/${libs[0]}`, factors = {}; for (const k of keys(`${p}/scalefactors`)) { const v = at(`${p}/scalefactors/${k}`)?.value; factors[k] = Number(v?.length ? v[0] : v); }
    const kind = ['hires', 'lowres'].find((k) => at(`${p}/images/${k}`)?.shape?.length === 3 && factors[`tissue_${k}_scalef`]);
    if (kind) { const o = at(`${p}/images/${kind}`), [h, w, d] = o.shape, v = o.value, k = /f/.test(String(o.dtype)) && !(v.reduce((a, b) => (b > a ? b : a), 0) > 1.001) ? 255 : 1, q = new Uint8ClampedArray(h * w * 4); for (let i = 0; i < h * w; i++) { for (let c = 0; c < 3; c++) q[4 * i + c] = Number(v[i * d + (d > 2 ? c : 0)]) * k; q[4 * i + 3] = 255; } tissue = { factors, kind, picture: new ImageData(q, w, h) }; } else tissue = { factors };
  }
  return { tissue, genes: unique(genes), values: counts ? 'counts' : 'log', matrix: m, pos, sets, numbers, embeddings, origin: more.origin, cells: index('obs'), grid: numbers.array_row && numbers.array_col ? [numbers.array_row, numbers.array_col] : null };
}

function readTenx(f) {
  const o = f.get('matrix'), v = (k) => f.get(`matrix/${k}`).value;
  if (!o) throw Error('This HDF5 file is neither an AnnData file nor a 10x matrix.');
  const [g, n] = Array.from(v('shape'), Number);
  const m = { ip: bigs(v('indptr')), ix: Int32Array.from(v('indices'), Number), d: Float32Array.from(v('data'), Number) };
  const names = strings(v('features/name')), kind = f.get('matrix/features/feature_type') ? strings(v('features/feature_type')) : names.map(() => 'Gene Expression');
  const keep = new Int32Array(g).fill(-1), genes = [];
  names.forEach((s, j) => { if (kind[j] === 'Gene Expression') { keep[j] = genes.length; genes.push(s); } });
  const ip = new BigInt64Array(n + 1), ix = [], d = [];
  let q = 0;
  const X = new Int32Array(m.ix.length), D = new Float32Array(m.ix.length);
  for (let i = 0; i < n; i++) {
    const row = [];
    for (let e = Number(m.ip[i]); e < Number(m.ip[i + 1]); e++) if (keep[m.ix[e]] >= 0) row.push([keep[m.ix[e]], m.d[e]]);
    row.sort((a, b) => a[0] - b[0]);
    for (const [a, b] of row) { X[q] = a; D[q++] = b; }
    ip[i + 1] = BigInt(q);
  }
  return { genes: unique(genes), values: 'counts', matrix: { n, g: genes.length, ip, ix: X.slice(0, q), d: D.slice(0, q) }, cells: strings(v('barcodes')), pos: null, sets: {}, numbers: {}, embeddings: {} };
}

// ------------------------------------------------------------------ text tables

function table(text) {
  const lines = text.split(/\r?\n/).filter((l) => l.length), first = lines[0], sep = ['\t', ',', ';'].sort((a, b) => first.split(b).length - first.split(a).length)[0];
  const cut = (l) => (l.includes('"') ? l.match(new RegExp(`("([^"]|"")*"|[^${sep}]*)(${sep}|$)`, 'g')).map((s) => s.replace(new RegExp(`${sep}$`), '').replace(/^"|"$/g, '').replace(/""/g, '"')) : l.split(sep));
  return lines.map(cut);
}
const X = /^(x|x_centroid|centroid_x|center_x|x_location|pxl_col_in_fullres|spatial_1|imagecol)$/i, Y = /^(y|y_centroid|centroid_y|center_y|y_location|pxl_row_in_fullres|spatial_2|imagerow)$/i, Z = /^(z|z_centroid|centroid_z|center_z|z_location|spatial_3)$/i;
/** A positions table: id, coordinates and any other columns. */
function positions(rows) {
  let head = rows[0];
  if (rows[0].length === 6 && /^[01]$/.test(rows[0][1]) && !isNaN(rows[0][4])) head = ['barcode', 'in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres'];
  const body = head === rows[0] ? rows.slice(1) : rows, x = head.findIndex((h) => X.test(h)), y = head.findIndex((h) => Y.test(h)), z = head.findIndex((h) => Z.test(h));
  if (x < 0 || y < 0) return null;
  const id = Math.max(0, head.findIndex((h) => /^(barcode|cell_id|cell|cellid|id|index|)$/i.test(h)));
  return { head, body, x, y, z, id };
}
function readTable(rows) {
  const head = rows[0], body = rows.slice(1), p = positions(rows);
  const numeric = head.map((_, c) => { for (let i = 0; i < Math.min(50, body.length); i++) if (body[i][c] === '' || isNaN(body[i][c])) return false; return true; });
  const skip = new Set(p ? [p.x, p.y, p.z] : []), idc = numeric[0] && head[0] !== '' ? -1 : 0;
  const genes = head.map((_, c) => c).filter((c) => numeric[c] && !skip.has(c) && c !== idc), n = body.length, v = new Float32Array(n * genes.length);
  body.forEach((r, i) => genes.forEach((c, j) => (v[i * genes.length + j] = +r[c])));
  const sets = {};
  head.forEach((h, c) => { if (!numeric[c] && c !== idc && !skip.has(c)) { const s = body.map((r) => r[c]), u = [...new Set(s)].sort(); if (u.length <= 200) { const m = new Map(u.map((a, j) => [a, j])); sets[h || 'group'] = { labels: u, codes: Int32Array.from(s, (a) => m.get(a)) }; } } });
  const m = fromDense(v, n, genes.length);
  return { genes: unique(genes.map((c) => head[c])), values: integral(m.d) ? 'counts' : 'intensity', matrix: m, dense: { v, n, g: genes.length }, cells: idc < 0 ? null : body.map((r) => r[idc]), sets, numbers: {}, embeddings: {}, pos: p ? [p.x, p.y, p.z].map((c) => Float32Array.from(body, (r) => (c < 0 ? 0 : +r[c]))) : null };
}

/** Every other column of a table, as groups or as numbers. */
function columns(head, body, skip, out) {
  head.forEach((h, c) => {
    if (skip.includes(c)) return;
    const v = body.map((r) => r[c] ?? ''), full = v.filter((x) => x !== '' && x !== 'NA' && x !== 'nan'), key = h || `Column ${c}`;
    if (!full.length) return;
    const number = full.every((x) => !isNaN(x)), few = new Set(full);
    // Whole numbers with few values are cluster labels, not measurements.
    if (number && !(few.size <= 60 && full.every((x) => Number.isInteger(+x)) && /clust|domain|label|pred|leiden|louvain|niche|banksy|type/i.test(key))) out.numbers[key] = Float32Array.from(v, (x) => (x === '' || isNaN(x) ? NaN : +x));
    else if (few.size <= 400) { const labels = [...few].sort((a, b) => a.localeCompare(b, 'en', { numeric: true })), at = new Map(labels.map((l, j) => [l, j])); out.sets[key] = { labels, codes: Int32Array.from(v, (x) => at.get(x) ?? labels.length) }; }
    if (origin(key)) out.origin[key] = origin(key);
  });
}
/** Results from another package: an .h5ad file, or a table whose first column names the cells. */
export async function readResults(file) {
  const name = file.name.toLowerCase();
  if (/\.(h5ad|lum)$/.test(name)) { const d = await readFiles([file], () => {}); return { ...d, n: d.matrix.n }; }
  if (!/\.(csv|tsv|txt)(\.gz)?$/.test(name)) throw Error('Use an .h5ad file, or a .csv or .tsv table with the cell names in the first column.');
  const rows = table(new TextDecoder().decode(await gunzip(await file.arrayBuffer()))), head = rows[0], body = rows.slice(1), n = body.length, out = { sets: {}, numbers: {}, origin: {} };
  columns(head, body, [0], out);
  return { ...out, embeddings: {}, n, cells: body.map((r) => r[0]) };
}

/** The size of a pixel in µm: spots of a Visium grid are 100 µm apart, and Visium HD states it. */
function pixel({ pos: [x, y], grid }, factors) {
  if (factors?.microns_per_pixel) return factors.microns_per_pixel;
  if (!grid) return 0;
  const [r, c] = grid, at = new Map(), d = [];
  for (let i = 0; i < r.length; i++) { if ((r[i] + c[i]) % 2) return 0; at.set(r[i] * 1000 + c[i], i); }
  for (let i = 0; i < r.length && d.length < 2000; i++) { const j = at.get(r[i] * 1000 + c[i] + 2); if (j !== undefined) d.push(Math.hypot(x[i] - x[j], y[i] - y[j])); }
  return d.length > 20 ? 100 / d.sort((a, b) => a - b)[d.length >> 1] : 0;
}
/** Positions in µm where the size of a pixel is known, and the tissue picture under them. */
function place(data, { factors, picture, kind }) {
  const um = pixel(data, factors), f = factors?.[`tissue_${kind}_scalef`];
  if (um) { data.pos = data.pos.map((v) => v.map((p) => p * um)); data.unit = 'µm'; }
  if (picture && f) data.image = { blob: picture, perPixel: (um || 1) / f };
}

/** Read one dataset from one or more files: an expression file, and optionally a positions table. */
export async function readFiles(files, warn) {
  let data = null, where = null, factors = null, picture = null;
  for (const file of files) {
    const name = file.name.toLowerCase();
    if (/\.json$/.test(name)) { factors = JSON.parse(await file.text()); if (!('tissue_hires_scalef' in factors) && !('tissue_lowres_scalef' in factors)) throw Error(`${file.name} is not a scalefactors_json.json file of Space Ranger.`); continue; }
    if (/\.(png|jpe?g|webp)$/.test(name)) { picture = file; continue; }
    if (/\.(lum|bin)$/.test(name)) data = await readLum(await file.arrayBuffer());
    else if (/\.(h5ad|h5|hdf5)$/.test(name)) {
      const f = await hdf5(file);
      try { data = f.get('obs') ? readAnndata(f, warn) : readTenx(f); } finally { f.close(); }
    } else if (/\.(csv|tsv|txt)(\.gz)?$/.test(name)) {
      const rows = table(new TextDecoder().decode(await gunzip(await file.arrayBuffer()))), p = positions(rows);
      const wide = rows[0].length > 20 || files.length === 1;
      if (p && !wide) where = p;
      else data = readTable(rows);
    } else throw Error(`Lumen cannot read ${file.name}. Use .h5ad, 10x .h5, .csv, .tsv or .lum, and for Visium the picture and scale factors of Space Ranger.`);
    data && (data.title ||= file.name.replace(/\.(h5ad|h5|csv|tsv|txt|lum|bin)(\.gz)?$/i, ''));
  }
  if (!data?.matrix.n || !data.matrix.g && !data.pos) throw Error('No expression matrix was found in these files.');
  if (where) {
    if (!data.cells) throw Error('The expression file has no cell names to match with the positions table.');
    const at = new Map(where.body.map((r, i) => [r[where.id], i])), rows = [];
    let keep = new Uint8Array(data.matrix.n);
    const match = () => data.cells.forEach((c, i) => { const j = at.get(c); if (j !== undefined) { keep[i] = 1; rows.push(where.body[j]); } });
    match();
    // A table with genes in rows is turned, if its columns are the cells of the positions table.
    if (!rows.length && data.dense && data.genes.some((g) => at.has(g))) {
      const { v, n, g } = data.dense, t = new Float32Array(v.length); for (let i = 0; i < n; i++) for (let j = 0; j < g; j++) t[j * n + i] = v[i * g + j];
      [data.genes, data.cells] = [unique(data.cells), data.genes]; data.matrix = fromDense(t, g, n); data.sets = {}; keep = new Uint8Array(g); match();
    }
    if (!rows.length) throw Error('The cell names of the two files do not match.');
    if (rows.length < data.cells.length) { data.keep = keep; warn(`${data.cells.length - rows.length} cells have no position and are left out.`); }
    data.pos = [where.x, where.y, where.z].map((c) => Float32Array.from(rows, (r) => (c < 0 ? 0 : +r[c])));
    columns(where.head, rows, [where.x, where.y, where.z, where.id, where.head.indexOf('in_tissue'), where.head.indexOf('array_row'), where.head.indexOf('array_col')], data.origin ? data : Object.assign(data, { origin: {} }));
    if (where.head[where.x] === 'x_centroid' && where.head.includes('transcript_counts')) data.unit = 'µm'; // Xenium
    const r = where.head.indexOf('array_row'), c = where.head.indexOf('array_col');
    if (r >= 0 && c >= 0) data.grid = [Float32Array.from(rows, (v) => +v[r]), Float32Array.from(rows, (v) => +v[c])];
  }
  delete data.dense;
  if (picture && !factors) warn('The picture needs the file scalefactors_json.json beside it, so it was left out.');
  if (data.pos && !data.unit) place(data, { ...(data.tissue || {}), ...(factors ? { factors } : {}), ...(picture ? { picture, kind: /lowres/i.test(picture.name) ? 'lowres' : 'hires' } : {}) });
  delete data.tissue;
  if (data.image?.perPixel) {
    const { blob: b, perPixel: s } = data.image, m = b instanceof ImageData ? b : await createImageBitmap(b), c = b instanceof ImageData ? new OffscreenCanvas(m.width, m.height) : null;
    c?.getContext('2d').putImageData(m, 0, 0);
    data.image = { blob: c ? await c.convertToBlob({ type: 'image/webp', quality: 0.92 }) : b, rect: [0, 0, m.width * s, m.height * s] };
  }
  if (!data.pos && !Object.keys(data.embeddings).length) warn('No coordinates were found. The expression analysis still works; add a positions table for the spatial part.');
  return data;
}
