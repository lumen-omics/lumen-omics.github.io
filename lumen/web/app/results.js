// Results of other packages, recognized by the names that each package writes.

const KNOWN = [
  [/^spatial_cluster$/i, 'CellCharter'], [/^(refined_pred|pred)$/i, 'SpaGCN'], [/banksy/i, 'BANKSY'], [/graphst|^emb(_pca)?$/i, 'GraphST'], [/stagate/i, 'STAGATE'], [/novae/i, 'Novae'],
  [/cellcharter/i, 'CellCharter'], [/^(predicted_labels|majority_voting|over_clustering|conf_score)$/i, 'CellTypist'], [/scanvi/i, 'scANVI'], [/scvi/i, 'scVI'],
  [/cell_abundance_w_sf/i, 'cell2location'], [/rctd|^weights$/i, 'RCTD'], [/tangram/i, 'Tangram'], [/^score_(ulm|mlm|waggr|aucell|viper|gsea|zscore)/i, 'decoupler'], [/harmony/i, 'Harmony'], [/^spagcn/i, 'SpaGCN'],
];
/** The package that usually writes a column or matrix of this name. */
export const origin = (name) => KNOWN.find(([r]) => r.test(name))?.[1] || null;
const ABUNDANCE = /^(q05|q95|means|stds)_?(cell_abundance_w_sf)_?/i;

/** A table with one row per cell becomes measurements, one per column. Shares and abundances also give the main type of each cell. */
export function spread(key, names, get, n, out) {
  const from = origin(key), amount = ABUNDANCE.test(key) || /rctd|weights|deconv|proportion|tangram/i.test(key), short = names.map((c) => c.replace(ABUNDANCE, '').replace(/^(meanscell|q05cell|q95cell|stdscell)_abundance_w_sf_(means_per_cluster_mu_fg_)?/i, ''));
  const take = names.slice(0, 100).map((_, j) => get(j));
  take.forEach((v, j) => (out.numbers[amount ? `${short[j]} (${from || key})` : `${short[j]} ${key.replace(/^(X|score)_/, '')}`] = v));
  if (amount && names.length > 1) {
    const codes = new Int32Array(n), used = new Map(), labels = [];
    for (let i = 0; i < n; i++) { let b = 0; for (let j = 1; j < take.length; j++) if (take[j][i] > take[b][i]) b = j; if (!used.has(b)) { used.set(b, labels.length); labels.push(short[b]); } codes[i] = used.get(b); }
    out.sets[`Main cell type (${from || key})`] = { labels, codes };
  }
  if (from) (out.origin ||= {})[amount ? `${names.length} cell types` : key] = from;
}

/** Put results in the order of the open cells. Names are compared first; equal numbers of rows are the fallback. */
export function align(res, names, n) {
  let row = null, how = 'name';
  if (res.cells && names) { const at = new Map(res.cells.map((c, i) => [String(c), i])); row = Int32Array.from(names, (c) => at.get(String(c)) ?? -1); if (!row.some((r) => r >= 0)) row = null; }
  if (!row) { if (res.n !== n) throw Error(`The cell names do not match, and the file has ${res.n.toLocaleString('en-GB')} rows for ${n.toLocaleString('en-GB')} cells.`); row = Int32Array.from({ length: n }, (_, i) => i); how = 'order'; }
  const found = row.reduce((s, r) => s + (r >= 0), 0), sets = {}, numbers = {}, embeddings = {};
  for (const [k, s] of Object.entries(res.sets)) { const gap = found < n || s.codes.some((c) => c >= s.labels.length); sets[k] = { labels: gap ? [...s.labels, 'No result'] : s.labels, codes: Int32Array.from(row, (r) => (r < 0 ? s.labels.length : Math.min(s.codes[r], s.labels.length))), ...(gap ? { neutral: s.labels.length } : {}) }; }
  for (const [k, v] of Object.entries(res.numbers)) numbers[k] = Float32Array.from(row, (r) => (r < 0 ? NaN : v[r]));
  for (const [k, e] of Object.entries(res.embeddings || {})) { const d = e.dims, data = new Float32Array(n * d); row.forEach((r, i) => { if (r >= 0) for (let c = 0; c < d; c++) data[i * d + c] = e.data[r * d + c]; }); embeddings[k] = { dims: d, data }; }
  return { sets, numbers, embeddings, found, how };
}
