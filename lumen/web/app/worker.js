// The analysis worker: holds the data and runs the Blood engine, so the page stays responsive.
import * as L from './core.js';
import { readLum, readFiles, readGenes, readResults, fetchFile } from './io.js';
import { simulate } from './simulate.js';
import * as M from './samples.js';
import { Pool } from './pool.js';
import * as F from './models.js';
import * as A from './activity.js';
import { align } from './results.js';
import { applyModel } from './typist.js';

let E, S, P;
const ready = (async () => {
  const [wasm, table] = await Promise.all([fetch(new URL('../lumen.wasm', import.meta.url)).then((r) => r.arrayBuffer()), fetch(new URL('../kernels.json', import.meta.url)).then((r) => r.json())]);
  const module = await WebAssembly.compile(wasm);
  E = new L.Engine(module, table); P = new Pool(module, table);
})();

const LABELS = { hot: ['Hot spot', 'Cold spot', 'Not significant'], moran: ['High, near high', 'Low, near low', 'High, near low', 'Low, near high', 'Not significant'] };
const need = (x, text) => { if (!x) throw Error(text); return x; };
const numbered = (codes, word) => { let m = 0; for (const c of codes) m = Math.max(m, c + 1); return { labels: Array.from({ length: m }, (_, i) => `${word} ${i + 1}`), codes }; };
const gene = (name) => { const j = S.genes.indexOf(name); if (j < 0) throw Error(`${name} is not in this dataset.`); return j; };

/** Values of one gene in every cell. Genes outside the opened panel are fetched when first asked for. */
async function column(name) {
  const j = S.genes.indexOf(name);
  if (j >= 0) return L.geneColumn(S.csc, j);
  const { more } = S, k = more ? (more.at ||= new Map(more.genes.map((g, i) => [g, i]))).get(name) : undefined;
  if (k === undefined) throw Error(`${name} is not in this dataset.`);
  const part = Math.floor(k / more.per), files = (more.files ||= new Map());
  if (!files.has(part)) { if (files.size > 7) files.delete(files.keys().next().value); files.set(part, fetchFile(`${more.url}${part}.bin`).then(readGenes)); }
  const { ip, ix, d } = await files.get(part).catch((e) => { files.delete(part); throw e; }), g = k - part * more.per, out = new Float32Array(S.n), row = S.row;
  for (let e = ip[g]; e < ip[g + 1]; e++) { const i = row ? row[ix[e]] : ix[e]; if (i >= 0) out[i] = Math.log1p((d[e] * S.target) / S.size[i]); }
  return out;
}

function prepare() {
  const { matrix: m, values } = S;
  S.library = S.library || null;
  const size = S.library || Float32Array.from({ length: m.n }, (_, i) => { let s = 0; for (let e = Number(m.ip[i]); e < Number(m.ip[i + 1]); e++) s += m.d[e]; return s; });
  if (values === 'counts') {
    // Whole transcriptomes go to 10,000 counts, targeted panels to the median count.
    S.target = S.scale || (S.genes.length > 1500 || S.library ? 1e4 : L.median(size.filter((v) => v > 0)) || 1);
    if (S.library) {
      const d = new Float32Array(m.d.length);
      for (let i = 0; i < m.n; i++) for (let e = Number(m.ip[i]); e < Number(m.ip[i + 1]); e++) d[e] = Math.log1p((m.d[e] * S.target) / size[i]);
      S.log = { ...m, d };
    } else S.log = L.normalize(E, m, S.target);
  } else if (values === 'volume') S.log = { ...m, d: m.d.map(Math.log1p) };
  else if (values === 'intensity') S.log = { ...m, d: m.d.map(Math.asinh) };
  else S.log = m;
  S.csc = L.transpose(E, S.log);
  S.size = size;
  S.graph = S.pcs = S.near = null;
}
function announce(id, warnings = []) {
  const { matrix, log, csc, graph, near, pcs, keep, size, row, more, model, novae, nets, cells: names, ...rest } = S;
  const cells = Float64Array.from({ length: matrix.g }, (_, j) => Number(csc.ip[j + 1] - csc.ip[j]));
  globalThis.postMessage({ id, ok: { ...rest, more: more?.genes, n: matrix.n, counts: matrix.d.length, total: size, geneCells: cells, warnings } });
}
function load(data, id, warnings) {
  S = data;
  if (S.keep) { S.matrix = L.subset(S.matrix, S.keep); if (S.cells) S.cells = S.cells.filter((_, i) => S.keep[i]); S.keep = null; }
  S.n = S.matrix.n;
  const dup = S.pos && S.pos.every((c) => c.length === S.n && c.every(Number.isFinite));
  if (S.pos && !dup) throw Error('Some coordinates are missing or not finite.');
  prepare();
  announce(id, warnings);
}
const graph = () => need(S.graph, 'Build the spatial graph first.');
const positions = () => need(S.pos, 'This dataset has no coordinates.');

const ops = {
  async open({ url }, id) {
    const data = await readLum(await fetchFile(url));
    if (data.more) data.more.url = new URL(`${data.more.folder}/`, url).href;
    load(data, id);
  },
  async files({ files }, id) { const w = []; load(await readFiles(files, (t) => w.push(t)), id, w); },
  /** Results computed elsewhere, put on the open cells. */
  async results({ file }) {
    const d = await readResults(file), r = align(d, S.cells, S.n), old = (k) => k in S.sets || k in S.numbers;
    for (const part of ['sets', 'numbers']) for (const k of Object.keys(r[part])) if (/^(x|y|z|n_counts|total_counts|n_genes.*|array_(row|col)|in_tissue)$/i.test(k) || old(k)) { if (part === 'sets' && old(k) && r.sets[k]) { r.sets[`${k} (added)`] = r.sets[k]; } delete r[part][k]; }
    if (!Object.keys(r.sets).length && !Object.keys(r.numbers).length && !Object.keys(r.embeddings).length) throw Error('The file holds no groups, measurements or layouts.');
    return { ...r, origin: d.origin || {}, of: S.n };
  },
  /** The file of an example, as it is served. */
  async file({ url }) { return { blob: new Blob([await fetchFile(url)], { type: 'application/octet-stream' }) }; },
  /** One row per cell, in the form that Lumen can open again: positions and groups, then either every gene or every measurement. */
  cellTable({ sets, numbers, genes }) {
    const { n, ip, ix, d } = S.matrix, q = (v) => (/[",\n]/.test(v) ? `"${String(v).replace(/"/g, '""')}"` : v), flat = S.pos && S.pos[2].every((v) => v === S.pos[2][0]), names = Object.keys(sets), more = genes ? [] : Object.keys(numbers), at = S.pos ? S.pos.slice(0, flat ? 2 : 3) : [], g = S.genes.length;
    const parts = [], short = (v) => (Number.isFinite(v) ? +v.toPrecision(6) : '');
    let lines = [['', ...['x', 'y', 'z'].slice(0, at.length), ...names, ...more, ...(genes ? S.genes : [])].map(q).join(',')];
    for (let i = 0; i < n; i++) {
      const row = [q(S.cells?.[i] ?? `cell ${i + 1}`), ...at.map((v) => short(v[i])), ...names.map((k) => q(sets[k].labels[sets[k].codes[i]] ?? '')), ...more.map((k) => short(numbers[k][i]))];
      if (genes) { const v = new Array(g).fill(0); for (let e = Number(ip[i]); e < Number(ip[i + 1]); e++) v[ix[e]] = short(d[e]); row.push(...v); }
      lines.push(row.join(',')); if (lines.length > 500) { parts.push(`${lines.join('\n')}\n`); lines = []; }
    }
    parts.push(`${lines.join('\n')}\n`);
    return { blob: new Blob(parts, { type: 'text/csv' }) };
  },
  simulate(o, id) { load(simulate(E, o), id); },
  column({ gene: g }) { return column(g); },
  async means({ genes, codes, m }) {
    if (genes.every((g) => S.genes.includes(g))) return L.groupMeans(S.csc, genes.map(gene), codes, m);
    // Put the columns side by side, as one small sparse matrix.
    const cols = await Promise.all(genes.map(column)), ip = new BigInt64Array(genes.length + 1), ix = [], d = [];
    cols.forEach((v, j) => { const at = []; v.forEach((x, i) => x && at.push(i)); ix.push(Int32Array.from(at)); d.push(Float32Array.from(at, (i) => v[i])); ip[j + 1] = ip[j] + BigInt(at.length); });
    const join = (T, parts) => { const out = new T(Number(ip[genes.length])); let q = 0; for (const p of parts) { out.set(p, q); q += p.length; } return out; };
    return L.groupMeans({ n: genes.length, g: S.n, ip, ix: join(Int32Array, ix), d: join(Float32Array, d) }, genes.map((_, j) => j), codes, m);
  },
  qc({ mads, maxMito }) {
    need(S.values === 'counts', 'Quality control needs raw counts.');
    const q = L.qc(E, S.matrix, S.genes, { mads, maxMito: maxMito ?? null });
    const removed = q.pass.reduce((s, v) => s + 1 - v, 0);
    S.pass = q.pass;
    return { numbers: { 'Total counts': S.library || q.total, 'Genes detected': q.genes, ...(q.hasMito ? { 'Mitochondrial %': q.mito } : {}) }, sets: { 'Quality control': { labels: ['Kept', 'Below threshold'], codes: Int32Array.from(q.pass, (v) => 1 - v) } }, removed };
  },
  filter({ minCells = 1 }, id) {
    const keep = need(S.pass, 'Run quality control first.'), genes = new Uint8Array(S.genes.length);
    const first = L.subset(S.matrix, keep), cells = new Int32Array(genes.length);
    for (const j of first.ix) cells[j]++;
    cells.forEach((c, j) => (genes[j] = +(c >= minCells)));
    const pick = (v, d = 1) => { const out = new v.constructor(keep.reduce((a, b) => a + b, 0) * d); let q = 0; for (let i = 0; i < keep.length; i++) if (keep[i]) { for (let c = 0; c < d; c++) out[q++] = v[i * d + c]; } return out; };
    if (S.more) { const row = new Int32Array(S.row?.length || keep.length).fill(-1); let q = 0; for (let i = 0; i < row.length; i++) { const at = S.row ? S.row[i] : i; if (at >= 0 && keep[at]) row[i] = q++; } S.row = row; }
    S.matrix = L.subset(S.matrix, keep, genes);
    S.genes = S.genes.filter((_, j) => genes[j]);
    S.pos = S.pos?.map((c) => pick(c));
    if (S.library) S.library = pick(S.library);
    if (S.cells) S.cells = S.cells.filter((_, i) => keep[i]);
    if (S.grid) S.grid = S.grid.map((c) => pick(c));
    for (const k in S.sets) S.sets[k] = { ...S.sets[k], codes: pick(S.sets[k].codes) };
    for (const k in S.numbers) S.numbers[k] = pick(S.numbers[k]);
    for (const k in S.embeddings) S.embeddings[k] = { dims: S.embeddings[k].dims, data: pick(S.embeddings[k].data, S.embeddings[k].dims) };
    S.pass = null; S.n = S.matrix.n;
    prepare();
    announce(id);
  },
  /** PCA, neighbor graph, clusters and layout. */
  async cells({ components = 30, k = 15, resolution = 1, genes = 2000, dims = 2, seed = 0, batch = null }, id, tick) {
    let m = S.log, used = S.genes.length;
    if (used > genes && used > 500) { const keep = L.variableGenes(E, m, genes); m = L.subset(m, null, keep); used = m.g; }
    tick('Principal components', 0.02);
    S.pcs = L.pca(E, m, Math.min(components, used - 1), { seed, tick: (f) => tick('Principal components', 0.02 + 0.3 * f) });
    let mixed = null;
    if (batch) {
      const near = () => { const n = S.n, few = Math.min(n, 20000), step = n / few, d = S.pcs.k, x = new Float32Array(few * d), b = new Int32Array(few); for (let i = 0; i < few; i++) { const at = Math.floor(i * step); x.set(S.pcs.score.subarray(at * d, at * d + d), i * d); b[i] = batch.codes[at]; } return M.mixing(L.featureGraph(E, x, d, k, { seed }), b, batch.size); };
      const before = near();
      S.pcs = { ...S.pcs, score: await M.harmonyOn(P, E, S.pcs.score, S.pcs.k, batch.codes, batch.size, { seed, tick: (f) => tick('Aligning samples', 0.3 + 0.1 * f) }) };
      mixed = [before, near()];
    }
    S.near = await L.featureGraphOn(P, E, S.pcs.score, S.pcs.k, k, { seed, tick: (f) => tick('Neighbor graph', 0.32 + 0.2 * f) });
    tick('Clusters', 0.53);
    const codes = L.leiden(E, S.near, resolution, seed), sets = { Cluster: numbered(codes, 'Cluster') };
    globalThis.postMessage({ id, part: { sets } });
    let last = 0;
    const xy = L.umap(E, S.near, S.pcs.score, S.pcs.k, { dims, seed, show: (f, y) => { tick('Layout', 0.6 + 0.4 * f); if (performance.now() - last > 120) { last = performance.now(); globalThis.postMessage({ id, part: { embeddings: { UMAP: { dims, data: y.copy() } } } }); } } });
    return { sets, embeddings: { UMAP: { dims, data: xy } }, used, components: S.pcs.k, ratio: S.pcs.ratio, mixed };
  },
  recluster({ resolution, seed = 0 }) { return { sets: { Cluster: numbered(L.leiden(E, need(S.near, 'Run the cell analysis first.'), resolution, seed), 'Cluster') } }; },
  graph({ method, k, radius }) {
    positions();
    S.graph = method === 'hex' ? L.hexGraph(...need(S.grid || (S.numbers['array row'] && [S.numbers['array row'], S.numbers['array column']]), 'The hexagonal graph needs Visium array positions.')) : L.spatialGraph(E, S.pos, { method, k, radius });
    const n = S.n, degree = Float32Array.from({ length: n }, (_, i) => Number(S.graph.ip[i + 1] - S.graph.ip[i]));
    let cross = 0, edges = S.graph.ix.length, length = 0;
    const [x, y, z] = S.pos;
    for (let i = 0; i < n; i++) for (let e = Number(S.graph.ip[i]); e < Number(S.graph.ip[i + 1]); e++) { const j = S.graph.ix[e]; cross += z[i] !== z[j]; length += Math.hypot(x[i] - x[j], y[i] - y[j], z[i] - z[j]); }
    return { numbers: { Neighbors: degree }, edges, alone: degree.reduce((s, v) => s + !v, 0), cross: cross / (edges || 1), length: length / (edges || 1) };
  },
  spatialGenes(_, id, tick) {
    const rows = L.spatialGenes(E, graph(), S.csc, (f) => tick('Scanning genes', f));
    return { table: { name: 'Spatial genes', note: "Ranked by Moran's I. In targeted panels almost every gene is significant, so read the rank, not the q value.", cols: ['gene', 'I', 'C', 'z', 'q'], rows: rows.map((r) => [S.genes[r.gene], r.I, r.C, r.z, r.q]) } };
  },
  async hotspots({ gene: g, alpha }) { const r = L.hotspots(E, graph(), await column(g), alpha); return { sets: { [`${g} hot spots`]: { labels: LABELS.hot, codes: r.code, neutral: 2 } }, numbers: { [`${g} Gi*`]: r.z } }; },
  async localMoran({ gene: g, permutations }, id, tick) { const r = L.localMoran(E, graph(), await column(g), { permutations, tick: (f) => tick('Permutations', f) }); return { sets: { [`${g} local Moran`]: { labels: LABELS.moran, codes: r.code, neutral: 4 } } }; },
  async coexpression({ genes }) { const v = L.coexpression(E, graph(), await Promise.all(genes.map(column))); return { matrix: { name: 'Spatial co-expression', rows: genes, cols: genes, v, unit: "Lee's L", diverging: true } }; },
  enrichment({ codes, labels, permutations }, id, tick) { const m = labels.length, r = L.enrichment(E, graph(), codes, m, { permutations, tick: (f) => tick('Permutations', f) }); return { matrix: { name: 'Neighborhood enrichment', rows: labels, cols: labels, v: r.z, count: r.count, unit: 'z score', diverging: true } }; },
  neighbors({ codes, labels }) { const r = L.composition(E, graph(), codes, labels.length); return { numbers: { 'Neighborhood diversity': r.entropy, 'Boundary score': r.boundary } }; },
  niches({ codes, labels, k, window, by }) {
    if (by === 'genes') { const p = need(S.pcs, 'Run “Clusters and layout” first.'); return { sets: { Niche: numbered(L.niches(E, positions(), null, p.k, { k, window, features: p.score }).lab, 'Niche') } }; }
    const r = L.niches(E, positions(), codes, labels.length, { k, window }), set = numbered(r.lab, 'Niche'); return { sets: { Niche: set }, matrix: { name: 'Niche composition', rows: set.labels, cols: labels, v: Float64Array.from(r.center), unit: 'share of cells' } }; },
  regions({ codes }) { const r = L.regions(E, graph(), codes), size = new Map(); for (const c of r) size.set(c, (size.get(c) || 0) + 1); return { numbers: { 'Patch size': Float32Array.from(r, (c) => size.get(c)) }, patches: size.size }; },
  pairs({ codes, labels, radius }) { const p = positions(), span = p.map((c) => { let a = Infinity, b = -Infinity; for (const v of c) { if (v < a) a = v; if (v > b) b = v; } return b - a; }).filter((v) => v > 0), step = (span.reduce((a, b) => a * b, 1) / S.n) ** (1 / span.length);
    radius ||= Math.min(...span) / 5;
    // Bins no narrower than the typical spacing, so that grids of spots do not give a comb.
    const r = L.pairFunctions(E, p, codes, labels.length, { radius, bins: Math.max(5, Math.min(40, Math.floor(radius / step))) }); return { curves: { name: 'Pair correlation', labels, ...r } }; },
  async signaling({ codes, labels, permutations, custom, list, share = 0 }, id, tick) {
    const big = list && JSON.parse(new TextDecoder().decode(await fetchFile(list))), at = new Map([...(S.more?.genes || []), ...S.genes].map((g) => [g.toUpperCase(), g])), m = labels.length;
    let pairs = (big?.pairs || custom || L.LIGAND_RECEPTOR).filter((p) => p.every((g) => at.has(g.toUpperCase())));
    if (!pairs.length) throw Error('No ligand-receptor pair has both genes in this panel.');
    const found = pairs.length, G = graph(), cols = new Map(), common = new Map(), col = async (g) => { if (!cols.has(g)) { if (cols.size > 400) cols.delete(cols.keys().next().value); cols.set(g, await column(at.get(g.toUpperCase()))); } return cols.get(g); };
    if (share > 0) { // Keep the pairs whose two genes are each found in enough cells of some group.
      const size = new Float64Array(m), all = [...new Set(pairs.flat())].sort((a, b) => (at.get(a.toUpperCase()) < at.get(b.toUpperCase()) ? -1 : 1)); for (const c of codes) if (c < m) size[c]++;
      for (const [i, g] of all.entries()) { const v = await col(g), k = new Float64Array(m); for (let e = 0; e < v.length; e++) if (v[e] > 0 && codes[e] < m) k[codes[e]]++; common.set(g, k.map((x, c) => +(size[c] > 0 && x / size[c] >= share))); tick('Choosing pairs', 0.2 * (i / all.length)); }
      pairs = pairs.filter((p) => p.every((g) => common.get(g).includes(1)));
      if (!pairs.length) throw Error('No pair has both genes in enough cells of a group.');
    }
    let rows = []; const from = share > 0 ? 0.2 : 0;
    for (let lo = 0; lo < pairs.length; lo += 16) {
      const part = []; for (const [a, b] of pairs.slice(lo, lo + 16)) part.push({ ligand: a, receptor: b, l: await col(a), r: await col(b) });
      for (const r of L.signaling(E, G, codes, m, part, { permutations, offset: lo, tick: (f) => tick('Permutations', from + (1 - from) * ((lo + f * part.length) / pairs.length)) })) rows.push(r);
    }
    if (share > 0) rows = rows.filter((r) => common.get(r.ligand)[r.sender] && common.get(r.receptor)[r.receiver]);
    // With thousands of tests, the smallest possible permutation p decides everything: use the normal tail of z there.
    if (big) for (const r of rows) if (r.edges >= 30 && r.p < 1.5 / (permutations + 1)) r.p = Math.min(r.p, L.sf(r.z));
    L.bh(rows.map((r) => r.p)).forEach((q, i) => (rows[i].q = q));
    rows.sort((a, b) => a.p - b.p || b.z - a.z);
    const shown = rows.slice(0, 5000), low = rows.filter((r) => r.q < 0.05).length;
    return { table: { name: 'Cell signaling', note: `Products of ligand and receptor between neighboring cells, against receptor values shuffled within each group.${big ? ` Pairs: ${big.source}. Where no shuffle reached the observed score and there are at least 30 links, p comes from the normal tail of z.` : ''}${rows.length > shown.length ? ` First 5,000 of ${rows.length.toLocaleString('en-GB')} results.` : ''}`, cols: ['ligand', 'receptor', 'sender', 'receiver', 'score', 'z', 'q'], rows: shown.map((r) => [r.ligand, r.receptor, labels[r.sender], labels[r.receiver], r.score, r.z, r.q]) }, pairs: pairs.length, found, low };
  },
  /** Pathway or transcription factor activity in every cell. */
  async activity({ url, kind, codes, labels, always = [], least = 5 }, id, tick) {
    const net = (S.nets ||= new Map()).get(url) || JSON.parse(new TextDecoder().decode(await fetchFile(url))); S.nets.set(url, net);
    const plan = A.design(net, kind, S.genes, Array.from({ length: S.csc.g }, (_, j) => Number(S.csc.ip[j + 1] - S.csc.ip[j])), least), together = kind === 'progeny', word = together ? 'pathway' : 'factor';
    if (!plan.sources.length) throw Error(`No ${word} has ${least} or more of its target genes in this dataset.`);
    const m = labels.length, r = A.activity(E, S.csc, plan, { together, codes, m, graph: S.graph, always, tick: (f) => tick('Fitting models', f) }), all = plan.sources.length, rows = [], draw = r.draw, title = together ? 'Pathway activity' : 'Transcription factor activity';
    for (let c = 0; c < m; c++) for (let s = 0; s < all; s++) { const k = r.size[c], rest = (r.middle[s] * S.n - r.mean[c * all + s] * k) / Math.max(1, S.n - k); rows.push([labels[c], plan.sources[s].name, r.mean[c * all + s], r.spread[s] > 1e-9 && k < S.n ? (r.mean[c * all + s] - rest) / r.spread[s] : 0, ...(S.graph ? [r.space[s].I] : []), plan.sources[s].r.length]); }
    rows.sort((a, b) => b[3] - a[3]);
    return {
      numbers: Object.fromEntries(draw.map((s) => [`${plan.sources[s].name} activity`, r.kept.get(s)])),
      matrix: { name: title, rows: labels, cols: draw.map((s) => plan.sources[s].name), v: Float64Array.from({ length: m * draw.length }, (_, i) => r.scaled[Math.floor(i / draw.length) * all + draw[i % draw.length]]), unit: 'Scaled activity', diverging: true },
      table: { name: title, note: `Linear model of decoupler (${together ? 'all pathways together' : 'one factor at a time'}), score is a t value. Network: ${net[kind].source}.${S.graph ? ' Moran’s I: how strongly the activity is arranged in space.' : ''}`, cols: ['group', word, 'mean score', 'difference in SD', ...(S.graph ? ['Moran’s I'] : []), 'genes used'], rows },
      sources: all, of: Object.keys(net[kind].sets).length, best: S.graph ? plan.sources[r.space.reduce((b, x, i, v) => (x && x.I > (v[b]?.I ?? -2) ? i : b), 0)].name : rows[0][1], genes: plan.used.length,
    };
  },
  markers({ codes, labels }) {
    const r = L.rankGenes(E, S.csc, codes, labels.length), rows = [], top = [];
    r.forEach((list, c) => { list.slice(0, 50).forEach((g) => rows.push([labels[c], S.genes[g.gene], g.z, g.lfc, g.in, g.out, g.q])); list.filter((g) => g.z > 0 && g.in > 0.2).slice(0, 3).forEach((g) => top.push(S.genes[g.gene])); });
    return { table: { name: 'Marker genes', note: 'Wilcoxon rank sum test of each group against all other cells.', cols: ['group', 'gene', 'z', 'log2 fold change', 'in group', 'elsewhere', 'q'], rows }, markers: [...new Set(top)] };
  },
  compare({ codes, name }) {
    const list = L.rankGenes(E, S.csc, codes, 2)[0];
    return { table: { name, note: 'Wilcoxon rank sum test of the selected cells against all others. The cells were chosen by eye, so treat q as a guide.', cols: ['gene', 'z', 'log2 fold change', 'in selection', 'elsewhere', 'q'], rows: [...list.slice(0, 100), ...list.slice(-50).reverse()].map((g) => [S.genes[g.gene], g.z, g.lfc, g.in, g.out, g.q]) } };
  },
  distance({ codes, group, label }) { return { numbers: { [`Distance to ${label}`]: L.distanceTo(E, positions(), codes, group) } }; },
  async field({ gene: g, window }) { const v = await column(g), [x, y, z] = L.field(E, positions(), v, window); return { arrows: { gene: g, x, y, z } }; },
  surface({ codes, group }) { const at = []; codes.forEach((c, i) => c === group && at.push(i)); return { triangles: L.surface(E, positions().map((c) => Float32Array.from(at, (i) => c[i]))) }; },
  /** Domains from the published Novae model, used without further training. */
  async novae({ kind, count = 7, scale = 1, how = 'clusters', full = false, seed = 0, raw = false }, id, tick) {
    const g = graph(), p = positions(), names = S.genes;
    tick('Reading the model', 0.01);
    const key = `${kind}|${+full}|${names.length}`, w = S.model?.key === key ? S.model.w : await F.novaeWeights(kind, names, (f) => tick('Reading the model', 0.01 + 0.3 * f), full);
    S.model = { key, w };
    if (w.genes.length < 20) throw Error(`The model knows ${w.genes.length} of these genes and needs at least 20. Check the species and the gene names.`);
    const dist = new Float32Array(g.ix.length), valid = new Uint8Array(S.n);
    for (let i = 0; i < S.n; i++) for (let e = Number(g.ip[i]); e < Number(g.ip[i + 1]); e++) { const j = g.ix[e]; dist[e] = (Math.hypot(p[0][i] - p[0][j], p[1][i] - p[1][j], p[2][i] - p[2][j]) * scale) / 20; valid[i] = 1; }
    tick('Gene vectors', 0.32);
    const [left, right] = F.novaeInput(E, S.csc, w), z = await P.encode({ engine: E, ip: g.ip, ix: g.ix, dist, left, right, packed: w.packed, ...F.bounds(g) }, (f) => tick('Encoding neighborhoods', 0.35 + 0.6 * f));
    S.novae = z;
    return { sets: { 'Novae domain': how === 'model' ? F.domainsOf(z, w.prototypes, count, valid) : F.clustersOf(z, valid, (x) => L.bySize(L.kmeans(E, x, 64, count, { seed }).lab)) }, known: w.genes.length, of: names.length, ...(raw ? { z } : {}) };
  },
  /** Clusters within chosen cells. Everything else keeps its label. */
  subcluster({ codes, labels, group, resolution = 0.5, k = 15, seed = 0 }, id, tick) {
    const keep = Uint8Array.from(codes, (c) => +(c === group)), at = []; keep.forEach((v, i) => v && at.push(i));
    if (at.length < 50) throw Error('Choose a group with at least 50 cells.');
    let m = L.subset(S.log, keep);
    if (S.genes.length > 500) m = L.subset(m, null, L.variableGenes(E, m, 2000));
    const p = L.pca(E, m, Math.min(20, m.g - 1, m.n - 1), { seed, tick: (f) => tick('Principal components', 0.4 * f) });
    const lab = L.leiden(E, L.featureGraph(E, p.score, p.k, Math.min(k, at.length - 1), { seed, tick: (f) => tick('Neighbor graph', 0.4 + 0.4 * f) }), resolution, seed), parts = Math.max(...lab) + 1;
    const names = [...labels.slice(0, group), ...Array.from({ length: parts }, (_, i) => `${labels[group]}.${i + 1}`), ...labels.slice(group + 1)], out = Int32Array.from(codes, (c) => (c > group ? c + parts - 1 : c));
    at.forEach((i, j) => (out[i] = group + lab[j]));
    return { sets: { Subclusters: { labels: names, codes: out } }, parts };
  },
  /** Spatial domains: expression of a cell together with that of its neighbors. */
  async domains({ weight = 0.5, resolution = 0.6, k = 0, seed = 0 }, id, tick) {
    const p = need(S.pcs, 'Run “Clusters and layout” first.');
    tick('Averaging neighbors', 0.1);
    const both = M.withNeighbors(E, graph(), p.score, p.k, weight);
    let lab;
    if (k > 1) lab = L.bySize(L.kmeans(E, both, 2 * p.k, k, { seed }).lab);
    else lab = L.leiden(E, await L.featureGraphOn(P, E, both, 2 * p.k, 15, { seed, tick: (f) => tick('Neighbor graph', 0.2 + 0.5 * f) }), resolution, seed);
    return { sets: { 'Spatial domain': numbered(lab, 'Domain') } };
  },
  agreement({ a, b }) {
    const r = M.agreement(a.codes, a.labels.length, b.codes, b.labels.length), v = new Float64Array(r.t.length), mb = b.labels.length;
    for (let i = 0; i < a.labels.length; i++) { let s = 0; for (let j = 0; j < mb; j++) s += r.t[i * mb + j]; for (let j = 0; j < mb; j++) v[i * mb + j] = s ? r.t[i * mb + j] / s : 0; }
    return { ari: r.ari, nmi: r.nmi, matrix: { name: 'Two groupings', rows: a.labels, cols: b.labels, v, unit: 'Share of the row', diverging: false } };
  },
  async annotate({ codes, labels, lists }, id, tick) {
    const wanted = [...new Set(lists.flatMap((l) => l.genes.map((g) => g.toUpperCase())))], all = new Map([...(S.more?.genes || []), ...S.genes].map((g) => [g.toUpperCase(), g])), genes = wanted.map((g) => all.get(g)).filter(Boolean);
    if (genes.length < 3) throw Error('Almost none of these marker genes are in the dataset. Choose another list or write your own.');
    tick('Scoring marker lists', 0.3);
    const m = labels.length, { mean } = await ops.means({ genes, codes, m }), r = M.scoreLists(mean, genes, m, lists), names = [...new Set(r.lists.filter((_, t) => r.best.includes(t)).map((l) => l.name))], code = Int32Array.from(r.best, (b) => (b < 0 ? names.length : names.indexOf(r.lists[b].name)));
    if (code.includes(names.length)) names.push('Not assigned');
    return { sets: { 'Cell type': { labels: names, codes: Int32Array.from(codes, (c) => (c < m ? code[c] : names.length)), ...(names.at(-1) === 'Not assigned' ? { neutral: names.length - 1 } : {}) } }, matrix: { name: 'Marker list scores', rows: labels, cols: r.lists.map((l) => l.name), v: r.v, unit: 'Score', diverging: true }, used: genes.length, open: r.best.filter((b) => b < 0).length, markers: [...new Set(r.lists.filter((_, t) => r.best.includes(t)).flatMap((l) => l.genes.slice(0, 2).map((g) => all.get(g.toUpperCase()))))] };
  },
  /** Suggest a name for every domain. The evidence comes back as a table. */
  async nameDomains({ codes, labels, lists, cells }, id, tick) {
    const all = new Map([...(S.more?.genes || []), ...S.genes].map((g) => [g.toUpperCase(), g])), genes = [...new Set(lists.flatMap((l) => l.genes.map((g) => g.toUpperCase())))].map((g) => all.get(g)).filter(Boolean), m = labels.length;
    if (genes.length < 3 && !cells) throw Error('Almost none of these region markers are in the dataset. Choose another list, or name the cells first and use their make-up.');
    tick('Scoring regions', 0.3);
    let t = null; if (cells) { t = new Float64Array(m * cells.labels.length); codes.forEach((c, i) => { if (c < m && cells.codes[i] < cells.labels.length) t[c * cells.labels.length + cells.codes[i]]++; }); }
    const { mean } = await ops.means({ genes, codes, m }), r = M.nameDomains(mean, genes, m, lists, t, cells?.labels), size = new Float64Array(m); for (const c of codes) if (c < m) size[c]++;
    const names = [...new Set(r.rows.map((x) => x.name).filter((x) => x !== 'Not assigned'))], open = r.rows.filter((x) => x.name === 'Not assigned').length; if (open || codes.some((c) => c >= m)) names.push('Not assigned');
    return { sets: { 'Domain name': { labels: names, codes: Int32Array.from(codes, (c) => (c < m ? names.indexOf(r.rows[c].name) : names.length - 1)), ...(names.at(-1) === 'Not assigned' ? { neutral: names.length - 1 } : {}) } }, matrix: { name: 'Region scores', rows: labels, cols: r.names, v: r.v, unit: 'Score', diverging: true },
      table: { name: 'Domain names', note: 'Suggested from region markers' + (cells ? ' and the cell types inside each domain, counted equally' : '') + '. “Not assigned”: the best fit is weak or too close to the second.', cols: ['domain', 'name', 'best fit', 'score', 'second fit', 'lead', 'markers that are high', ...(cells ? ['cell types that are enriched'] : []), 'cells'], rows: r.rows.map((x, c) => [labels[c], x.name, x.best, x.score, x.second, x.lead, x.genes.join(', '), ...(cells ? [x.cells.join(', ')] : []), size[c]]) }, open, used: genes.length };
  },
  /** Cell types from a CellTypist model that lumen.typist.pack wrote. */
  async celltypist({ file, least = 0, codes, labels }) {
    let m; try { m = JSON.parse(new TextDecoder().decode(await file.arrayBuffer())); } catch { throw Error('This file cannot be read here. Turn the .pkl model into a .json file first, with lm.typist.pack("model.pkl", "model.json") in Python.'); }
    if (m.kind !== 'celltypist') throw Error('This is not a CellTypist model made with lm.typist.pack.');
    need(S.values === 'counts' || S.values === 'log', 'CellTypist needs counts or log values.');
    // The model expects log values for 10,000 counts per cell.
    const k = 1e4 / (S.target || 1e4), r = applyModel(E, S.csc, S.genes, m, k === 1 || S.values !== 'counts' ? {} : { change: (v) => Math.log1p(Math.expm1(v) * k) }), t = m.types.length;
    let out = Int32Array.from(r.code, (c, i) => (r.p[i] >= least ? c : t));
    if (codes) { const g = labels.length, n = new Float64Array(g * (t + 1)); out.forEach((c, i) => codes[i] < g && n[codes[i] * (t + 1) + c]++); const best = Array.from({ length: g }, (_, c) => { let b = 0; for (let j = 1; j <= t; j++) if (n[c * (t + 1) + j] > n[c * (t + 1) + b]) b = j; return b; }); out = out.map((c, i) => (codes[i] < g ? best[codes[i]] : c)); }
    const size = new Float64Array(t + 1); for (const c of out) size[c]++;
    const order = [...Array(t).keys()].filter((c) => size[c]).sort((a, b) => size[b] - size[a]), at = new Map(order.map((c, i) => [c, i])); if (size[t]) at.set(t, order.length);
    return { sets: { CellTypist: { labels: [...order.map((c) => m.types[c]), ...(size[t] ? ['Not assigned'] : [])], codes: out.map((c) => at.get(c)), ...(size[t] ? { neutral: order.length } : {}) } }, numbers: { 'CellTypist probability': r.p }, shared: r.shared, of: m.genes.length, types: order.length, source: m.source };
  },
  async reference({ url, level, file, column, codes, labels }, id, tick) {
    let ref, source;
    if (url) { const r = JSON.parse(new TextDecoder().decode(await fetchFile(url))), l = r.levels[level]; ref = { genes: r.genes, types: l.types, mean: Float32Array.from(l.mean) }; source = r.source; } else {
      const d = await readFiles([file], () => {}), key = column && d.sets[column] ? column : Object.keys(d.sets).sort((a, b) => /type|label|annot|class/i.test(b) - /type|label|annot|class/i.test(a))[0], set = need(d.sets[key], 'The reference needs a column with cell labels.');
      const log = d.values === 'counts' ? L.normalize(E, d.matrix, L.median(Float32Array.from({ length: Math.min(d.matrix.n, 5000) }, (_, i) => { let s = 0; for (let e = Number(d.matrix.ip[i]); e < Number(d.matrix.ip[i + 1]); e++) s += d.matrix.d[e]; return s; }))) : d.matrix, t = set.labels.length, s = M.sums(E, log, set.codes.map((c) => (c < t ? c : -1)), t), size = new Float64Array(t), mean = new Float32Array(d.genes.length * t);
      for (const c of set.codes) if (c < t) size[c]++;
      for (let c = 0; c < t; c++) for (let j = 0; j < d.genes.length; j++) mean[j * t + c] = s[c][j] / (size[c] || 1);
      ref = { genes: d.genes, types: set.labels, mean }; source = `${file.name}, column “${key}”`;
    }
    tick('Matching cells to the reference', 0.4);
    const r = M.matchReference(E, S.log, S.genes, ref), t = ref.types.length;
    let out = r.codes;
    if (codes) { // One label per cluster: the highest mean correlation.
      const m = labels.length, s = new Float64Array(m * t); for (let i = 0; i < S.n; i++) if (codes[i] < m) for (let c = 0; c < t; c++) s[codes[i] * t + c] += r.all[i * t + c];
      const best = Int32Array.from({ length: m }, (_, c) => { let b = 0; for (let j = 1; j < t; j++) if (s[c * t + j] > s[c * t + b]) b = j; return b; });
      out = Int32Array.from(codes, (c, i) => (c < m ? best[c] : r.codes[i]));
    }
    const size = new Float64Array(t); for (const c of out) size[c]++;
    const order = [...size.keys()].filter((c) => size[c]).sort((a, b) => size[b] - size[a]), at = new Map(order.map((c, i) => [c, i]));
    return { sets: { 'Cell type (reference)': { labels: order.map((c) => ref.types[c]), codes: out.map((c) => at.get(c)) } }, numbers: { 'Match to reference': r.score, 'Lead over second match': r.lead }, shared: r.shared, types: t, source };
  },
  /** Group against group, on single cells. */
  between({ codes, a, b, names }) {
    const keep = Uint8Array.from(codes, (c) => +(c === a || c === b)), lab = []; keep.forEach((v, i) => v && lab.push(+(codes[i] === a)));
    if (!lab.includes(0) || !lab.includes(1)) throw Error('Both groups need cells.');
    const list = L.rankGenes(E, L.transpose(E, L.subset(S.log, keep)), Int32Array.from(lab), 2)[1];
    return { table: { name: 'Group against group', title: `${names[0]} against ${names[1]}`, note: `Wilcoxon rank sum test on single cells. Positive: higher in ${names[0]}. Cells are not independent samples, so read the effect size first.`, cols: ['gene', 'z', 'log2 fold change', `in ${names[0]}`, `in ${names[1]}`, 'q'], rows: list.map((g) => [S.genes[g.gene], g.z, g.lfc, g.in, g.out, g.q]) } };
  },
  /** Conditions compared with samples as replicates. */
  pseudobulk({ sample, k, group, block, within, names, label }) {
    need(S.values === 'counts', 'This test needs raw counts.');
    const lab = within ? sample.map((s, i) => (within[i] ? s : -1)) : sample, r = M.pseudobulk(E, S.matrix, lab, k, group, block), rows = r.genes.map((j, i) => [S.genes[j], r.fit[i].effect, r.fit[i].mean, r.fit[i].t, r.fit[i].p, r.fit[i].q]).sort((a, b) => a[4] - b[4]);
    return { table: { name: 'Between conditions', title: `${names[1]} against ${names[0]}${label ? `, ${label}` : ''}`, note: `Counts summed per sample, TMM, moderated t-test (limma). Positive: higher in ${names[1]}. ${r.use.length} samples.`, cols: ['gene', 'log2 fold change', 'mean log2 CPM', 't', 'p', 'q'], rows }, samples: r.use.length };
  },
  /** The change between conditions, compared between two parts of the same samples. */
  interaction({ sample, k, group, part, names, parts, label }) {
    need(S.values === 'counts', 'This test needs raw counts.');
    const r = M.interaction(E, S.matrix, sample, k, group, part), rows = r.genes.map((j, i) => [S.genes[j], r.fit[i].effect, ...r.fit[i].parts, r.fit[i].t, r.fit[i].p, r.fit[i].q]).sort((a, b) => a[5] - b[5]);
    return { table: { name: 'Difference between changes', title: `${names[1]} against ${names[0]}: ${parts[1]} compared with ${parts[0]}${label ? `, ${label}` : ''}`, note: `Counts summed per sample and part, one term per sample, moderated t-test (limma). Positive: the change is higher in ${parts[1]}. ${r.use.length} samples.`, cols: ['gene', 'difference in log2 fold change', `change in ${parts[0]}`, `change in ${parts[1]}`, 't', 'p', 'q'], rows }, samples: r.use.length };
  },
  shares({ sample, k, codes, labels, group, block, names }) {
    const t = M.table(sample, k, codes, labels.length), r = M.shares(t, group, block);
    return { table: { name: 'Cell shares', title: `${names[1]} against ${names[0]}`, note: 'Share of each group per sample on the logit scale, moderated t-test (propeller). Samples are the replicates.', cols: ['group', `share in ${names[0]}`, `share in ${names[1]}`, 't', 'p', 'q'], rows: r.sort((a, b) => a.p - b.p).map((x) => [labels[x.c], x.a, x.b, x.t, x.p, x.q]) } };
  },
  /** Map of samples from their summed counts. */
  sampleMap({ sample, k }) {
    need(S.values === 'counts', 'The sample map needs raw counts.');
    const all = M.sums(E, S.matrix, sample, k), use = [...all.keys()].filter((s) => all[s].some((v) => v));
    if (use.length < 3) throw Error('The sample map needs at least three samples.');
    const c = use.map((s) => all[s]), f = M.tmm(c), genes = [...Array(S.genes.length).keys()].filter((j) => c.reduce((a, v) => a + v[j], 0) >= 10 * use.length), Y = M.logCpm(c, f, genes), p = M.smallPca(Y), n = use.length, v = new Float64Array(n * n), mu = use.map((_, s) => Y.reduce((a, y) => a + y[s], 0) / Y.length);
    for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) { let x = 0, y = 0, z = 0; for (const r of Y) { const i = r[a] - mu[a], j = r[b] - mu[b]; x += i * j; y += i * i; z += j * j; } v[a * n + b] = x / Math.sqrt(y * z); }
    return { map: { use, xy: p.xy, ratio: p.ratio }, v, use };
  },
  /** Share of cells per sample, or mean expression per sample and group. */
  async perSample({ sample, k, codes, m, gene: g }) {
    const t = M.table(sample, k, codes, m);
    if (!g) return { t };
    const v = await column(g), s = Array.from({ length: k }, () => new Float64Array(m));
    for (let i = 0; i < S.n; i++) if (codes[i] < m) s[sample[i]][codes[i]] += v[i];
    return { t, mean: s.map((r, a) => r.map((x, c) => (t[a][c] >= 10 ? x / t[a][c] : NaN))) };
  },
  geneSets({ genes, stat, sets, title }) {
    const rows = M.geneSets(stat, genes, sets);
    if (!rows.length) throw Error('No gene set has five or more genes in this result.');
    return { table: { name: 'Gene sets', title, note: 'Are the genes of a set ranked higher than the others? Camera test with a correlation of 0.01 between genes.', cols: ['set', 'genes', 'difference', 't', 'p', 'q', 'leading genes'], rows: rows.map((r) => [r.name, r.m, r.delta, r.t, r.p, r.q, r.lead.join(', ')]) } };
  },
};

globalThis.onmessage = async ({ data: { id, op, args = {} } }) => {
  const t = performance.now(), tick = (text, done) => globalThis.postMessage({ id, tick: { text, done } });
  try {
    await ready;
    const ok = await ops[op](args, id, tick);
    if (ok !== undefined) globalThis.postMessage({ id, ok, ms: performance.now() - t });
  } catch (e) {
    console.error(e);
    globalThis.postMessage({ id, error: e.message || String(e) });
  }
};
