// harmony.mjs FOLDER BATCHES: Lumen's browser code on FOLDER/x and FOLDER/b, called by harmony.py.
import fs from 'node:fs';
import { fileURLToPath } from 'node:url';
import * as L from '../../lumen/web/app/core.js';
import * as M from '../../lumen/web/app/samples.js';
const [, , w, m] = process.argv, web = fileURLToPath(new URL('../../lumen/web/', import.meta.url));
const E = new L.Engine(await WebAssembly.compile(fs.readFileSync(web + 'lumen.wasm')), JSON.parse(fs.readFileSync(web + 'kernels.json')));
const read = (p, T) => { const b = fs.readFileSync(p); return new T(b.buffer.slice(b.byteOffset, b.byteOffset + b.length)); };
const x = read(`${w}/x`, Float32Array), b = read(`${w}/b`, Int32Array), t = performance.now(), y = await M.harmonyOn(null, E, x, x.length / b.length, b, +m);
fs.writeFileSync(`${w}/t`, JSON.stringify({ seconds: (performance.now() - t) / 1000 }));
fs.writeFileSync(`${w}/y`, Buffer.from(y.buffer, y.byteOffset, y.byteLength));
