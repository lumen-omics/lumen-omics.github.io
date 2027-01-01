// Runs the analysis worker in Node, for checks.
import fs from 'node:fs'; import { fileURLToPath } from 'node:url';
const wait = new Map(); let next = 0;
const real = globalThis.fetch;
globalThis.fetch = async (u) => { u = String(u); const p = u.startsWith('file:') ? fileURLToPath(u) : u; if (u.startsWith('http')) return real(u); return new Response(fs.readFileSync(p)); };
globalThis.postMessage = (m) => { const w = wait.get(m.id); if (!w) return; if ('ok' in m) { w.ok({ ...m.ok, ms: m.ms }); } else if (m.error) w.no(Error(m.error)); };
await import('../../lumen/web/app/worker.js');
export const call = (op, args) => new Promise((ok, no) => { const id = ++next; wait.set(id, { ok, no }); globalThis.onmessage({ data: { id, op, args } }); });
export const file = (p) => { const b = fs.readFileSync(p); return { name: p.split('/').pop(), arrayBuffer: async () => b.buffer.slice(b.byteOffset, b.byteOffset + b.length) }; };
