// CellTypist models: one logistic regression per cell type, applied to every cell.

export function applyModel(E, csc, names, model, { change = (v) => v } = {}) {
  const at = new Map(names.map((g, j) => [g, j])), t = model.types.length, n = csc.n, pair = [];
  model.genes.forEach((g, i) => at.has(g) && pair.push([i, at.get(g)]));
  if (pair.length < 10) throw Error(`The model shares ${pair.length} genes with this dataset. Check the species and the gene names.`);
  const g = pair.length, ip = new BigInt64Array(g + 1), w = new Float32Array(g * t), gain = new Float32Array(g), base = Float64Array.from(model.intercept);
  pair.forEach(([i, j], q) => {
    ip[q + 1] = ip[q] + csc.ip[j + 1] - csc.ip[j]; gain[q] = 1 / model.scale[i];
    for (let c = 0; c < t; c++) { w[q * t + c] = model.weight[i * t + c]; base[c] -= (model.mean[i] / model.scale[i]) * w[q * t + c]; }
  });
  const len = Number(ip[g]), ix = new Int32Array(len), d = new Float32Array(len);
  // CellTypist limits scaled values to 10.
  pair.forEach(([i, j], q) => { const a = Number(csc.ip[j]), b = Number(csc.ip[j + 1]), top = model.mean[i] + 10 * model.scale[i]; let o = Number(ip[q]); for (let e = a; e < b; e++, o++) { ix[o] = csc.ix[e]; d[o] = Math.min(top, change(csc.d[e], csc.ix[e])); } });
  return E.scope(() => {
    const P = E.i64(ip), X = E.i32(ix), V = E.f32(d), F = E.f32(gain), W = E.f32(w), O = E.f32(n * t), o = O.a, first = Float32Array.from(base);
    for (let i = 0; i < n; i++) o.set(first, i * t);
    E.K.project_genes(0, n, g, P, X, V, F, t, W, O);
    const code = new Int32Array(n), p = new Float32Array(n), s = O.a;
    for (let i = 0; i < n; i++) { let b = 0; for (let c = 1; c < t; c++) if (s[i * t + c] > s[i * t + b]) b = c; code[i] = b; p[i] = 1 / (1 + Math.exp(-s[i * t + b])); }
    return { code, p, shared: g };
  });
}
