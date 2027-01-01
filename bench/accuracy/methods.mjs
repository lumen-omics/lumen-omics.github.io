// methods.mjs FILE.lum FOLDER: the browser's analysis worker, run in Node. Reads FOLDER/in.json, writes FOLDER/browser.json.
import fs from 'node:fs';
import { pathToFileURL } from 'node:url';
import { call } from './harness.mjs';
const [, , file, w] = process.argv, { codes, labels, genes, pairs, radius } = JSON.parse(fs.readFileSync(`${w}/in.json`)), c = Int32Array.from(codes), arr = (v) => Array.from(v), out = {};
const o = await call('open', { url: pathToFileURL(file).href }); out.genes = o.genes; await call('graph', { method: 'radius', radius });
out.spatial = (await call('spatialGenes', {})).table.rows; out.gi = {}; for (const g of genes) { const r = await call('hotspots', { gene: g, alpha: 0.05 }); out.gi[g] = [arr(r.numbers[`${g} Gi*`]), arr(r.sets[`${g} hot spots`].codes)]; }
out.lee = arr((await call('coexpression', { genes })).matrix.v); const e = (await call('enrichment', { codes: c, labels, permutations: 200 })).matrix; out.count = arr(e.count, Number); out.z = arr(e.v); out.entropy = arr((await call('neighbors', { codes: c, labels })).numbers['Neighbourhood diversity']);
out.markers = (await call('markers', { codes: c, labels })).table.rows; out.signal = (await call('signaling', { codes: c, labels, permutations: 200, custom: pairs })).table.rows;
const f = (await call('field', { gene: genes[0], window: 20 })).arrows; out.field = [arr(f.x), arr(f.y)]; const p = (await call('pairs', { codes: c, labels, radius: 1000 })).curves; out.pairs = Object.fromEntries(Object.entries(p).map(([k, v]) => [k, ArrayBuffer.isView(v) ? arr(v) : v]));
const n = await call('niches', { codes: c, labels, k: 6, window: 30 }); out.niche = arr(n.sets.Niche.codes); const t = performance.now(); const q = await call('cells', { resolution: 1 }); out.cluster = arr(q.sets.Cluster.codes); out.umap = arr(q.embeddings.UMAP.data); out.seconds = (performance.now() - t) / 1000;
fs.writeFileSync(`${w}/browser.json`, JSON.stringify(out, (_, v) => (typeof v === 'bigint' ? Number(v) : v))); process.exit(0);
