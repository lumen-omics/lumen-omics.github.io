// Simulated tissue with known truth: follicles or cords in 2D or 3D, seven cell types, marker genes and spatial gradients.

export function simulate(E, { n = 40000, three = true, seed = 1, depth = 60 } = {}) {
  let s = seed >>> 0;
  const u = () => { s = (s + 0x6d2b79f5) >>> 0; let t = Math.imul(s ^ (s >>> 15), 1 | s); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  const normal = () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u());
  const poisson = (m) => { if (m > 30) return Math.max(0, Math.round(m + Math.sqrt(m) * normal())); const l = Math.exp(-m); let k = 0, p = u(); while (p > l) { k++; p *= u(); } return k; };
  const types = ['Center B cell', 'Mantle B cell', 'T cell', 'Plasma cell', 'Macrophage', 'Endothelial', 'Fibroblast'];
  const W = 1000, H = 760, D = three ? 520 : 0, balls = [];
  for (let tries = 0; balls.length < 7 && tries < 4000; tries++) {
    const r = 80 + 55 * u(), c = [r + u() * (W - 2 * r), r + u() * (H - 2 * r), three ? r + u() * (D - 2 * r) : 0];
    if (balls.every((b) => Math.hypot(...b.c.map((v, i) => v - c[i])) > b.r + r + 30)) balls.push({ c, r });
  }
  // Two vessels: sine curves through the tissue.
  const vessel = (x, k) => [H * (0.3 + 0.4 * k) + 60 * Math.sin(x / 130 + k * 2), D * (0.3 + 0.4 * k) + 50 * Math.cos(x / 110 + k)];
  const pos = [new Float32Array(n), new Float32Array(n), new Float32Array(n)], codes = new Int32Array(n), zone = new Int32Array(n), edge = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    const p = [u() * W, u() * H, u() * D];
    let d = Infinity;
    for (const b of balls) d = Math.min(d, (Math.hypot(p[0] - b.c[0], p[1] - b.c[1], p[2] - b.c[2]) - b.r) / b.r);
    const v = Math.min(...[0, 1].map((k) => { const [y, z] = vessel(p[0], k); return Math.hypot(p[1] - y, p[2] - z); }));
    zone[i] = d < -0.32 ? 0 : d < 0 ? 1 : v < 34 ? 3 : 2;
    const mix = [[0.82, 0.04, 0.08, 0, 0.06, 0, 0], [0.1, 0.74, 0.08, 0.02, 0.03, 0.02, 0.01], [0.01, 0.06, 0.58, 0.07, 0.1, 0.04, 0.14], [0, 0.02, 0.1, 0.3, 0.08, 0.4, 0.1]][zone[i]];
    let q = u(), t = 0;
    while (t < 6 && (q -= mix[t]) > 0) t++;
    codes[i] = t; edge[i] = d;
    for (let c = 0; c < 3; c++) pos[c][i] = p[c];
  }
  const genes = [], rate = [];
  types.forEach((t, c) => { for (let k = 0; k < 6; k++) { genes.push(`${t.split(' ').map((w) => w[0]).join('').toUpperCase()}${k + 1}`); rate.push((i) => (codes[i] === c ? 3.2 : 0.12)); } });
  for (let k = 0; k < 4; k++) { genes.push(`RADIAL${k + 1}`); rate.push((i) => 2.4 * Math.exp(-Math.max(0, edge[i] + 0.9) * (1.5 + k * 0.5)) + 0.05); }
  for (let k = 0; k < 4; k++) { genes.push(`AXIAL${k + 1}`); rate.push((i) => 0.2 + 1.8 * (pos[k % (three ? 3 : 2)][i] / [W, H, D][k % (three ? 3 : 2)])); }
  for (let k = 0; k < 10; k++) { genes.push(`NULL${k + 1}`); rate.push(() => 0.8); }
  const ip = new BigInt64Array(n + 1), ix = [], d = [];
  for (let i = 0; i < n; i++) {
    const size = Math.exp(0.35 * normal()) * (depth / 60);
    for (let j = 0; j < genes.length; j++) { const v = poisson(rate[j](i) * size); if (v) { ix.push(j); d.push(v); } }
    ip[i + 1] = BigInt(ix.length);
  }
  return {
    title: three ? 'Simulated tissue in 3D' : 'Simulated tissue', technology: 'Simulation', text: 'Seven cell types in four zones, drawn from a known model. Ten NULL genes carry no spatial signal.', source: `Generated in your browser (seed ${seed})`, license: '', unit: 'µm', spot: three ? 6 : 4, n, genes, values: 'counts', simulated: true,
    matrix: { n, g: genes.length, ip, ix: Int32Array.from(ix), d: Float32Array.from(d) }, pos, sets: { 'True cell type': { labels: types, codes }, 'True zone': { labels: ['Germinal center', 'Mantle', 'T zone', 'Vessel'], codes: zone } }, numbers: {}, embeddings: {}, library: null, image: null,
  };
}
