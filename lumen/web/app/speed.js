// The speed page: measured times of the Blood kernels, and the same test on the reader's own computer.
import { el, put } from './dom.js';

const TASKS = [
  ['moran', 'Moran’s I, per gene', 'Spatial autocorrelation'],
  ['hotspots', 'Hotspots (Gi*)', 'Local statistics for one gene'],
  ['enrichment', 'Neighborhood enrichment', 'Counts under shuffled labels'],
  ['projection', 'Drawing on the screen grid', 'One frame of points'],
  ['lasso', 'Lasso and means', 'Outline of 64 corners, then the mean of every gene'],
];
export const INK = { Blood: 'var(--accent)', C: 'var(--ink)', JavaScript: '#c8742a', Numba: '#6b6fb0' };
const SHAPE = { Blood: 'circle', C: 'diamond', JavaScript: 'square', Numba: 'triangle' };
const median = (v) => { const s = [...v].sort((a, b) => a - b), k = s.length >> 1; return s.length % 2 ? s[k] : (s[k - 1] + s[k]) / 2; };
const time = (ms) => (ms >= 1000 ? `${(ms / 1000).toPrecision(3)} s` : ms >= 100 ? `${ms.toFixed(0)} ms` : ms >= 1 ? `${ms.toPrecision(2)} ms` : `${ms.toFixed(2)} ms`);

function mark(engine, x, y, r = 4.5) {
  const fill = INK[engine], k = SHAPE[engine];
  if (k === 'circle') return el('circle', { cx: x, cy: y, r, fill });
  const d = k === 'square' ? `M${x - r} ${y - r}h${2 * r}v${2 * r}h${-2 * r}z` : k === 'diamond' ? `M${x} ${y - r - 1}L${x + r + 1} ${y}L${x} ${y + r + 1}L${x - r - 1} ${y}z` : `M${x} ${y - r - 0.5}L${x + r + 0.5} ${y + r}H${x - r - 0.5}z`;
  return el('path', { d, fill });
}
/** Times relative to Blood on a log axis, one row per task. `engines` maps a name to {task: ms}. */
export function chart(engines, { width = innerWidth < 600 ? 360 : 640, top = 8 } = {}) {
  const names = Object.keys(engines), tasks = TASKS.filter(([t]) => engines.Blood[t]), left = width < 500 ? 158 : 176, right = width < 500 ? 58 : 74, row = 34, low = 0.5, w = width - left - right;
  const high = Math.max(4, ...names.flatMap((e) => tasks.map(([t]) => (engines[e][t] || 0) / engines.Blood[t]))) * 1.1;
  const x = (v) => left + (Math.log(v / low) / Math.log(high / low)) * w, ticks = [0.5, 1, 2, 4, 8].filter((v) => v <= high), h = top + row * tasks.length;
  return el('svg', { viewBox: `0 0 ${width} ${h + 40}`, class: 'ratio', role: 'img', 'aria-label': 'Time relative to Blood for each task' },
    ticks.map((v) => [el('path', { d: `M${x(v)} ${top}V${h}`, stroke: v === 1 ? 'var(--soft)' : 'var(--line)' }), el('text', { x: x(v), y: h + 15, 'text-anchor': 'middle' }, `${v}×`)]),
    el('text', { x: left + w / 2, y: h + 33, 'text-anchor': 'middle' }, width < 500 ? 'Time relative to Blood' : 'Time relative to Blood (left of 1× is faster)'),
    el('text', { x: width, y: h + 15, 'text-anchor': 'end' }, width < 500 ? 'Blood' : 'Blood time'),
    tasks.map(([t, label], i) => { const y = top + row * (i + 0.5); return el('g', {}, el('text', { x: left - 16, y: y + 4, 'text-anchor': 'end', class: 'name' }, label), names.filter((e) => engines[e][t]).map((e) => { const m = mark(e, x(engines[e][t] / engines.Blood[t]), y); m.append(el('title', null, `${e}: ${time(engines[e][t])}`)); return m; }), el('text', { x: width, y: y + 4, 'text-anchor': 'end' }, time(engines.Blood[t]))); }));
}
const key = (names) => el('div', { class: 'keys' }, names.map((e) => el('span', {}, el('svg', { viewBox: '0 0 14 14', width: 14, height: 14 }, mark(e, 7, 7)), e)));
const summary = (rows) => { const out = {}; for (const [, , t, e, , , , ms] of rows) if (!e.includes('xorshift')) ((out[e] ||= {})[t] ||= []).push(ms); for (const e in out) for (const t in out[e]) out[e][t] = median(out[e][t]); return out; };
const table = (engines) => { const names = Object.keys(engines); return el('table', {}, el('thead', {}, el('tr', {}, el('th', {}, 'Task'), names.map((e) => el('th', {}, e)))), el('tbody', {}, TASKS.filter(([t]) => engines.Blood[t]).map(([t, label]) => el('tr', {}, el('td', {}, label), names.map((e) => el('td', {}, engines[e][t] ? time(engines[e][t]) : '–')))))); };

let data = null;
export function speed() {
  const stored = el('div'), own = el('div', { 'aria-live': 'polite' }), size = el('select', { 'aria-label': 'Number of cells' }, [[50000, '50,000 cells'], [200000, '200,000 cells'], [1000000, '1,000,000 cells']].map(([v, l]) => el('option', { value: v, selected: v === 200000 }, l)));
  const start = el('button', { type: 'button', class: 'main', onclick: () => {
    start.disabled = true; let done = 0;
    put(own, el('p', { class: 'quiet' }, 'Preparing simulated cells …'));
    const w = new Worker(new URL('./speed/worker.js', import.meta.url), { type: 'module' });
    const stop = () => { start.disabled = false; w.terminate(); };
    w.onerror = (e) => { put(own, el('p', {}, `The test stopped: ${e.message || 'the worker did not start'}.`)); stop(); };
    w.onmessage = ({ data: m }) => {
      if (m.task) return put(own, el('p', { class: 'quiet' }, `${++done} of ${TASKS.length} tasks done …`));
      const r = summary(m.rows), ratio = TASKS.map(([t]) => r.JavaScript[t] / r.Blood[t]), same = m.agreement.every(([, , e, q]) => e.includes('xorshift') || q < 1e-9);
      put(own, el('p', {}, el('b', {}, `On your computer, JavaScript took ${Math.min(...ratio).toFixed(1)} to ${Math.max(...ratio).toFixed(1)} times as long as Blood.`), ` ${same ? 'Both gave the same results.' : 'Their results differ, so please report this.'} Median of 7 runs on one processor core.`), key(Object.keys(r)), chart(r), table(r));
      stop();
    };
    w.postMessage({ name: 'own', points: +size.value, repeats: 7, kernels: { Blood: new URL('../lumen.wasm', import.meta.url).href } });
  } }, 'Run the test here');
  const fill = (name) => {
    const d = data.datasets.find((q) => q.name === name);
    put(stored, el('div', { class: 'row choose' }, data.datasets.map((q) => el('button', { type: 'button', class: 'second small', 'aria-pressed': q === d ? 'true' : 'false', onclick: () => fill(q.name) }, q.label))),
      el('h3', {}, 'In the browser'), key(Object.keys(d.browser)), chart(d.browser), el('h3', {}, 'Outside the browser, from Python'), key(Object.keys(d.native)), chart(d.native),
      el('details', {}, el('summary', {}, 'All times'), table(d.browser), table(d.native)));
  };
  (data ? Promise.resolve() : fetch(new URL('../data/speed.json', import.meta.url)).then((r) => r.json()).then((r) => { data = r; })).then(() => { fill(data.datasets.at(-2)?.name || data.datasets[0].name); put(text, data.text.map((t) => el('p', {}, t))); put(how, data.method.map((t) => el('p', {}, t))); }, () => put(stored, el('p', {}, 'The stored measurements could not be loaded.')));
  const text = el('div'), how = el('div');
  return el('div', { class: 'page speed' }, el('h1', {}, 'What the Blood language adds'), text, stored,
    el('h2', {}, 'Try it on your computer'), el('p', {}, 'This runs the same five tasks on simulated cells, first compiled from Blood and then in plain JavaScript. Keep this page open while it runs.'), el('div', { class: 'row' }, size, start), own,
    el('h2', {}, 'How it was measured'), how);
}
