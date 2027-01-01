// The views. Each one is a class with a body element, and redraws when the shared state changes.
import { S, emit, on, paint, keyOf, setColor, select, selectGroup, hover, active, counts, colorOf, geneValues, call, css, SCALES, fmt, rgb, limits, complete, things } from './state.js';
import { Scene, Camera, project } from './gpu.js';
import { el, put, icon, button, options, frame, save } from './dom.js';

const swatch = (c) => el('span', { class: 'swatch', style: { background: c } });
const hex = (c) => `#${rgb(c).map((v) => v.toString(16).padStart(2, '0')).join('')}`;
const empty = (text, action) => el('div', { class: 'empty' }, el('p', {}, text), action);
export const lut = (div) => SCALES[S.dark ? 'dark' : 'light'][div ? 'div' : 'seq'];
const csv = (rows) => rows.map((r) => r.map((v) => { const s = String(v ?? ''); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; }).join(',')).join('\n');
const tip = el('div', { class: 'tip', role: 'status' });
document.body.append(tip);
export function showTip(x, y, ...kids) {
  put(tip, ...kids);
  tip.style.display = 'block';
  const r = tip.getBoundingClientRect();
  tip.style.left = `${Math.max(4, Math.min(innerWidth - r.width - 8, x + 14))}px`;
  tip.style.top = `${y + r.height + 18 > innerHeight ? y - r.height - 12 : y + 14}px`;
}
export const hideTip = () => (tip.style.display = 'none');
const hint = (node, ...text) => { node.addEventListener('pointermove', (e) => showTip(e.clientX, e.clientY, ...text.map((t) => el('div', {}, t)))); node.addEventListener('pointerleave', hideTip); return node; };

class View {
  constructor(spec) { this.spec = spec; this.body = el('div', { class: 'body' }); this.tools = []; }
  on() {}
  resize() {}
  free() {}
}

// ------------------------------------------------------------------ scatter: tissue, embeddings, 3D

class Scatter extends View {
  constructor(spec) {
    super(spec);
    Object.assign(spec, { size: 1, tiles: false, arrows: false, ...spec });
    this.canvas = el('canvas', { tabindex: '0', role: 'img', 'aria-label': `${this.title()}: drag to move, wheel to zoom` });
    this.ring = el('div', { class: 'ring', hidden: true });
    this.lasso = el('svg', { class: 'lasso' });
    this.legend = el('div', { class: 'legend' });
    this.bar = el('div', { class: 'scalebar' });
    this.body.classList.add('scene');
    this.body.append(this.canvas, this.lasso, this.ring, this.legend, this.bar);
    this.scene = new Scene(this.canvas);
    this.mode = 'move';
    this.draw = frame(() => this.render());
    this.place();
    this.pointer();
    this.recolor();
    const t = [];
    const modes = [['hand', 'Move', 'move'], ['lasso', 'Select with a lasso', 'lasso']].map(([i, l, m]) => button(i, l, () => this.setMode(m), { 'data-mode': m, 'aria-pressed': m === 'move' ? 'true' : 'false' }));
    this.modes = modes;
    t.push(...modes, button('scan', 'Show everything', () => { this.cam().reset(); emit('camera'); }), button('sliders-horizontal', 'Display settings', (e) => this.settings(e.currentTarget)));
    this.tools = t;
  }
  title() { const b = this.spec.basis; return b === 'tissue' ? (this.flat() ? 'Tissue' : 'Tissue in 3D') : b; }
  flat() { return this.spec.basis === 'tissue' ? this.spec.three !== true : S.data?.embeddings[this.spec.basis]?.dims !== 3; }
  color() { return this.spec.color || S.color; }
  /** Measurements read best over a faint picture, groups over a stronger one. */
  faded() { return this.color()?.kind === 'set' ? 0.6 : 0.42; }
  setMode(m) { this.mode = m; this.canvas.style.cursor = m === 'lasso' ? 'crosshair' : 'grab'; for (const b of this.modes) b.setAttribute('aria-pressed', b.dataset.mode === m); }
  cam() {
    const key = `${this.spec.basis}${this.flat() ? 2 : 3}`;
    if (this.spec.alone) return (this.own ||= this.fresh());
    return (S.cams[key] ||= this.fresh());
  }
  fresh() { const c = new Camera(!this.flat()); c.fit(this.lo, this.hi); return c; }
  place() {
    const { data } = S, n = data.n, p = (this.pos = new Float32Array(n * 3)), b = this.spec.basis;
    if (b === 'tissue') { const [x, y, z] = data.pos; for (let i = 0; i < n; i++) { p[i * 3] = x[i]; p[i * 3 + 1] = y[i]; p[i * 3 + 2] = this.flat() ? 0 : z[i]; } }
    else { const e = data.embeddings[b]; if (e) for (let i = 0; i < n; i++) for (let c = 0; c < e.dims; c++) p[i * 3 + c] = e.data[i * e.dims + c] * (c === 1 ? -1 : 1); }
    const lo = [Infinity, Infinity, Infinity], hi = lo.map((v) => -v);
    for (let i = 0; i < n * 3; i++) { const c = i % 3, v = p[i]; if (v < lo[c]) lo[c] = v; if (v > hi[c]) hi[c] = v; }
    for (let c = 0; c < 3; c++) if (!Number.isFinite(lo[c])) { for (let i = 0; i < n; i++) if (!Number.isFinite(p[i * 3 + c])) p[i * 3 + c] = 0; }
    if (!Number.isFinite(lo[0])) { lo.fill(0); hi.fill(1); }
    this.lo = lo; this.hi = hi;
    const area = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (this.flat() ? 1 : 1);
    this.radius = b === 'tissue' && data.spot ? data.spot : (Math.sqrt(area / n) || 1) * (b === 'tissue' ? 0.5 : 0.28);
    if (!this.flat()) { const d = hi.map((v, c) => v - lo[c] || 0), vol = d.filter((v) => v > 0).reduce((x, y) => x * y, 1); this.radius = Math.max(b === 'tissue' ? data.spot || 0 : 0, 0.3 * Math.cbrt(vol / n)); }
    this.scene.points(p);
    if (b === 'tissue' && data.image && this.flat() && !this.bitmap) createImageBitmap(data.image.blob).then((m) => { this.bitmap = m; this.scene.picture(m, data.image.rect); this.draw(); });
  }
  async recolor() {
    const c = this.color(), key = keyOf(c), p = await paint(c);
    if (keyOf(this.color()) !== key || this.dead) return;
    this.scene.colors(p.rgba);
    this.rgba = p.rgba;
    this.drawLegend(c, p);
    this.draw();
  }
  drawLegend(c, p) {
    const kids = [];
    if (c && c.kind !== 'set') kids.push(el('div', { class: 'ramp' }, el('b', {}, c.name), el('span', { class: 'strip', style: { background: `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map((t) => css(lut(p.div), t)).join(',')})` } }), el('span', { class: 'ends' }, el('i', {}, fmt(p.lo)), el('i', {}, fmt(p.hi)))));
    else if (c && this.spec.color) kids.push(el('b', {}, c.name));
    put(this.legend, ...kids);
  }
  on(w) {
    if (w.has('data') || w.has('basis')) { this.own = null; this.bitmap = null; this.place(); }
    else if (w.has('layout') && this.spec.basis !== 'tissue') this.place(), this.cam().fit(this.lo, this.hi);
    if (w.has('paint') || w.has('data')) this.recolor();
    if (w.has('shapes')) this.shapes();
    if (w.has('hover')) this.mark();
    if (w.has('camera') || w.has('theme') || w.has('layout')) this.draw();
  }
  shapes() {
    for (const k of this.scene.meshes.keys()) if (!(k in S.surfaces)) this.scene.mesh(k, null);
    if (this.spec.basis !== 'tissue') return;
    if (!this.flat()) for (const [k, s] of Object.entries(S.surfaces)) this.scene.mesh(k, s.tri, [...rgb(s.color), 110]);
    else if (S.arrows && this.spec.arrows) this.scene.mesh('arrows', this.arrows(), S.dark ? [240, 244, 244, 230] : [20, 34, 40, 220], true);
    this.draw();
  }
  /** One arrow per grid square: the mean gradient of the cells in it. */
  arrows() {
    const { x: gx, y: gy } = S.arrows, [x, y] = S.data.pos, side = Math.sqrt(((this.hi[0] - this.lo[0]) * (this.hi[1] - this.lo[1])) / 900), m = new Map();
    for (let i = 0; i < x.length; i++) { const k = `${Math.floor((x[i] - this.lo[0]) / side)},${Math.floor((y[i] - this.lo[1]) / side)}`, a = m.get(k) || m.set(k, [0, 0, 0]).get(k); a[0] += gx[i]; a[1] += gy[i]; a[2]++; }
    const list = [...m].filter(([, a]) => a[2] > 2).map(([k, a]) => { const [i, j] = k.split(',').map(Number); return [this.lo[0] + (i + 0.5) * side, this.lo[1] + (j + 0.5) * side, a[0] / a[2], a[1] / a[2]]; });
    const len = list.map((a) => Math.hypot(a[2], a[3])).sort((a, b) => a - b), top = len[Math.floor(len.length * 0.9)] || 1, out = [];
    for (const [cx, cy, dx, dy] of list) {
      const l = Math.hypot(dx, dy), s = (Math.min(1, l / top) * side * 0.95) / (l || 1);
      if (l / top < 0.12) continue;
      const a = [dx * s, dy * s], h = Math.hypot(...a), u = [a[0] / h, a[1] / h], q = [-u[1], u[0]], w = side * 0.045, t = Math.min(h * 0.5, side * 0.3), o = [cx - a[0] / 2, cy - a[1] / 2], e = [cx + a[0] / 2 - u[0] * t, cy + a[1] / 2 - u[1] * t];
      const v = (p, k) => [p[0] + q[0] * k, p[1] + q[1] * k, 0];
      out.push(...v(o, w), ...v(o, -w), ...v(e, w), ...v(e, w), ...v(o, -w), ...v(e, -w), ...v(e, t * 0.5), ...v(e, -t * 0.5), cx + a[0] / 2, cy + a[1] / 2, 0);
    }
    return Float32Array.from(out);
  }
  resize() {
    const r = this.body.getBoundingClientRect(), q = Math.min(window.lumenSharpness || 2, devicePixelRatio || 1);
    if (!r.width || !r.height) return;
    this.w = r.width; this.h = r.height; this.q = q;
    this.canvas.width = Math.round(r.width * q); this.canvas.height = Math.round(r.height * q);
    
    this.draw();
  }
  frameSpec(w = this.canvas.width, h = this.canvas.height, white = false) {
    const c = this.cam(), l = c.lens(w, h), back = S.dark && !white ? [0.071, 0.098, 0.114] : [1, 1, 1];
    return { matrix: l.m, unit: l.unit, size: this.radius * this.spec.size * (this.spec.tiles && this.flat() ? 2.4 : 1), back, three: !this.flat(), tiles: this.spec.tiles, opacity: this.spec.points ?? 1, image: this.bitmap ? this.spec.image ?? this.faded() : 0, light: l.light, fog: l.fog };
  }
  render() {
    if (this.dead || !this.w) return;
    this.scene.draw(this.frameSpec());
    this.mark();
    this.scaleBar();
  }
  scaleBar() {
    const u = S.data.unit, flat = this.flat() && this.spec.basis === 'tissue' && u;
    this.bar.hidden = !flat;
    if (!flat) return;
    const s = this.cam().scale(this.w, this.h), want = 90 / s, p = 10 ** Math.floor(Math.log10(want)), v = [5, 2, 1].map((k) => k * p).find((k) => k <= want);
    this.bar.style.width = `${v * s}px`;
    this.bar.textContent = u === 'µm' && v >= 1000 ? `${v / 1000} mm` : `${v} ${u}`;
  }
  screen(i) { return project(this.cam().lens(this.w, this.h), this.w, this.h, this.pos[i * 3], this.pos[i * 3 + 1], this.pos[i * 3 + 2]); }
  mark() {
    const i = S.hover, p = i >= 0 ? this.screen(i) : null;
    this.ring.hidden = !p || p[0] < 0 || p[1] < 0 || p[0] > this.w || p[1] > this.h;
    if (!this.ring.hidden) this.ring.style.transform = `translate(${p[0]}px, ${p[1]}px)`;
  }
  /** The visible cell nearest to a screen position. In 3D, the front one. */
  pick(px, py) {
    const l = this.cam().lens(this.w, this.h), { m } = l, P = this.pos, c = this.rgba, flat = this.flat(), W = this.w / 2, H = this.h / 2;
    let best = -1, top = Infinity;
    if (!c) return -1;
    if (flat) {
      const s = this.cam().scale(this.w, this.h), x = (px - W) / s + this.cam().x, y = (py - H) / s + this.cam().y, r = Math.max(8 / s, this.radius * this.spec.size * 1.1);
      top = r * r;
      for (let i = 0, j = 0; j < P.length; i++, j += 3) { const a = P[j] - x, b = P[j + 1] - y, d = a * a + b * b; if (d < top && c[i * 4 + 3] > 1) { top = d; best = i; } }
      return best;
    }
    for (let i = 0, j = 0; j < P.length; i++, j += 3) {
      if (c[i * 4 + 3] < 2) continue;
      const x = P[j], y = P[j + 1], z = P[j + 2], k = m[3] * x + m[7] * y + m[11] * z + m[15];
      if (k <= 0 || k > top) continue;
      const a = ((m[0] * x + m[4] * y + m[8] * z + m[12]) / k + 1) * W - px, b = (1 - (m[1] * x + m[5] * y + m[9] * z + m[13]) / k) * H - py, r = Math.max(4, (this.radius * this.spec.size * l.unit) / k);
      if (a * a + b * b < r * r) { top = k; best = i; }
    }
    return best;
  }
  async describe(i, x, y) {
    const { data } = S, rows = [], c = this.color();
    const s = active();
    if (s) rows.push(el('div', {}, swatch(colorOf(S.group, s.codes[i])), s.labels[s.codes[i]] ?? 'Unlabeled'));
    if (c && c.kind !== 'set') rows.push(el('div', {}, `${c.name}: `, el('b', {}, fmt((c.kind === 'gene' ? await geneValues(c.name) : data.numbers[c.name])[i]))));
    if (data.total) rows.push(el('div', { class: 'quiet' }, `${fmt(data.total[i])} ${data.values === 'counts' ? 'counts' : 'total signal'}`));
    if (S.hover === i) showTip(x, y, ...rows);
  }
  pointer() {
    const c = this.canvas, live = new Map();
    let path = null, moved = 0, apart = 0;
    const at = (e) => { const r = c.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
    const look = frame((e) => { const [x, y] = at(e), i = this.pick(x, y); hover(i); if (i < 0) hideTip(); else this.describe(i, e.clientX, e.clientY); });
    c.addEventListener('pointerdown', (e) => {
      c.setPointerCapture(e.pointerId); live.set(e.pointerId, at(e)); moved = 0; apart = 0;
      if (live.size === 1 && (this.mode === 'lasso' || e.shiftKey) && e.button === 0) path = [at(e)];
      else { path = null; put(this.lasso); }
      c.style.cursor = path ? 'crosshair' : 'grabbing';
    });
    c.addEventListener('pointermove', (e) => {
      if (!live.has(e.pointerId)) return void (e.pointerType === 'mouse' && look(e));
      const p = at(e), q = live.get(e.pointerId), dx = p[0] - q[0], dy = p[1] - q[1], cam = this.cam();
      moved += Math.abs(dx) + Math.abs(dy);
      live.set(e.pointerId, p);
      if (path) { path.push(p); put(this.lasso, el('path', { d: `M${path.map((v) => v.map((n) => n.toFixed(1)).join(' ')).join('L')}Z` })); return; }
      cam.moved = true;
      if (live.size === 2) {
        const [a, b] = [...live.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        cam.pan(dx / 2, dy / 2, this.w, this.h);
        if (apart) cam.zoom(d / apart, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2, this.w, this.h);
        apart = d;
      } else if (cam.three && !(e.buttons & 2) && !e.altKey) cam.turn(dx, dy);
      else cam.pan(dx, dy, this.w, this.h);
      emit('camera');
    });
    const up = (e) => {
      if (!live.delete(e.pointerId)) return;
      apart = 0;
      this.setMode(this.mode);
      if (path) { if (path.length > 5) this.grab(path, e.ctrlKey || e.metaKey); path = null; put(this.lasso); return; }
      if (moved < 5) { const [x, y] = at(e), i = this.pick(x, y); hover(i); if (i < 0) { hideTip(); if (S.sel) { S.pick = null; select(null); } } else this.describe(i, e.clientX, e.clientY); }
    };
    c.addEventListener('pointerup', up);
    c.addEventListener('pointercancel', up);
    c.addEventListener('pointerleave', () => { if (!live.size) { hover(-1); hideTip(); } });
    c.addEventListener('contextmenu', (e) => e.preventDefault());
    c.addEventListener('dblclick', (e) => { const [x, y] = at(e); this.cam().zoom(2, x, y, this.w, this.h); emit('camera'); });
    c.addEventListener('wheel', (e) => { e.preventDefault(); const [x, y] = at(e), cam = this.cam(); cam.moved = true; cam.zoom(Math.exp(-e.deltaY * (e.ctrlKey ? 0.01 : 0.0016)), x, y, this.w, this.h); emit('camera'); }, { passive: false });
    c.addEventListener('keydown', (e) => {
      const cam = this.cam(), step = { ArrowLeft: [40, 0], ArrowRight: [-40, 0], ArrowUp: [0, 40], ArrowDown: [0, -40] }[e.key];
      if (step) cam.three ? cam.turn(step[0] / 2, step[1] / 2) : cam.pan(...step, this.w, this.h);
      else if (e.key === '+' || e.key === '=') cam.zoom(1.3, this.w / 2, this.h / 2, this.w, this.h);
      else if (e.key === '-') cam.zoom(1 / 1.3, this.w / 2, this.h / 2, this.w, this.h);
      else if (e.key === '0') cam.reset();
      else return;
      e.preventDefault(); cam.moved = true; emit('camera');
    });
  }
  grab(path, add) {
    const n = S.data.n, m = add && S.sel ? S.sel.slice() : new Uint8Array(n), l = this.cam().lens(this.w, this.h), k = path.length;
    const x0 = Math.min(...path.map((p) => p[0])), x1 = Math.max(...path.map((p) => p[0])), y0 = Math.min(...path.map((p) => p[1])), y1 = Math.max(...path.map((p) => p[1]));
    for (let i = 0; i < n; i++) {
      if (!this.rgba[i * 4 + 3]) continue;
      const p = project(l, this.w, this.h, this.pos[i * 3], this.pos[i * 3 + 1], this.pos[i * 3 + 2]);
      if (!p || p[0] < x0 || p[0] > x1 || p[1] < y0 || p[1] > y1) continue;
      let inside = false;
      for (let a = 0, b = k - 1; a < k; b = a++) if (path[a][1] > p[1] !== path[b][1] > p[1] && p[0] < ((path[b][0] - path[a][0]) * (p[1] - path[a][1])) / (path[b][1] - path[a][1]) + path[a][0]) inside = !inside;
      if (inside) m[i] = 1;
    }
    S.pick = null;
    select(m);
  }
  settings(at) {
    const s = this.spec, range = (label, key, lo, hi, step) => el('label', {}, label, el('input', { type: 'range', min: String(lo), max: String(hi), step: String(step), value: String(s[key] ?? (key === 'image' ? this.faded() : 1)), oninput: (e) => { s[key] = +e.target.value; this.draw(); } }));
    const box = (label, key, then) => el('label', { class: 'check' }, el('input', { type: 'checkbox', checked: !!s[key], onchange: (e) => { s[key] = e.target.checked; then?.(); this.draw(); } }), label);
    popover(at, range('Point size', 'size', 0.2, 4, 0.05),
      this.bitmap && range('Point opacity', 'points', 0, 1, 0.05), this.bitmap && range('Image opacity', 'image', 0, 1, 0.05),
      this.flat() && box('Fill the space between cells', 'tiles'),
      S.arrows && this.flat() && s.basis === 'tissue' && box(`Gradient of ${S.arrows.gene}`, 'arrows', () => { if (!s.arrows) this.scene.mesh('arrows', null); this.shapes(); }),
      box('Move this view on its own', 'alone', () => { this.own = Object.assign(this.fresh(), { ...(S.cams[`${s.basis}${this.flat() ? 2 : 3}`] || {}) }); }));
  }
  /** A picture of this view at print resolution, with its legend, for figure.js. */
  async figure(w, h) {
    const c = this.color(), p = await paint(c), u = S.data.unit, flat = this.flat() && this.spec.basis === 'tissue' && u, cam = this.cam();
    const image = await this.scene.capture(this.frameSpec(w, h, true), w, h);
    this.draw();
    // With a selection, the legend names only what is selected. The rest is gray.
    const chosen = c?.kind === 'set' && S.sel && new Set(S.data.sets[c.name].codes.filter((_, i) => S.sel[i]));
    let legend = null, bar = null;
    if (c?.kind === 'set') legend = { title: c.name, items: S.data.sets[c.name].labels.map((l, i) => [l, colorOf(c.name, i), counts(c.name)[i]]).filter((_, i) => counts(c.name)[i] && !S.hidden[c.name]?.has(i) && (!chosen || chosen.has(i))).concat(chosen ? [['Other cells', '#dfe3e4']] : []) };
    else if (c) legend = { title: c.name, lo: fmt(p.lo), hi: fmt(p.hi), stops: [0, 0.25, 0.5, 0.75, 1].map((t) => css(SCALES.light[p.div ? 'div' : 'seq'], t)) };
    // A key with more than 30 names is no longer a key: it keeps the 24 largest groups.
    if (legend?.items?.length > 30) { const all = legend.items, least = all.map((x) => x[2] || 0).sort((a, b) => b - a)[23]; legend.items = all.filter((x) => x[2] >= least); legend.items.push([`${all.length - legend.items.length} smaller`, '#fff']); }
    if (flat) { const s = cam.scale(w, h), want = (w * 0.25) / s, d = 10 ** Math.floor(Math.log10(want)), v = [5, 2, 1].map((k) => k * d).find((k) => k <= want); bar = { part: (v * s) / w, label: u === 'µm' && v >= 1000 ? `${v / 1000} mm` : `${v} ${u}` }; }
    return { image, legend, bar };
  }
  free() { this.dead = true; this.scene.free(); }
}

let pop = null;
export function popover(at, ...kids) {
  const same = pop?.at === at;
  pop?.node.remove(); pop = null;
  if (same) return;
  const node = el('div', { class: 'popover' }, ...kids), r = at.getBoundingClientRect();
  document.body.append(node);
  const b = node.getBoundingClientRect();
  node.style.left = `${Math.max(8, Math.min(innerWidth - b.width - 8, r.right - b.width))}px`;
  node.style.top = `${r.bottom + 6 + b.height > innerHeight ? Math.max(8, r.top - b.height - 6) : r.bottom + 6}px`;
  pop = { node, at };
}
addEventListener('pointerdown', (e) => { if (pop && !pop.node.contains(e.target) && !pop.at.contains(e.target)) { pop.node.remove(); pop = null; } }, true);
addEventListener('keydown', (e) => { if (e.key === 'Escape') { pop?.node.remove(); pop = null; } });

// ------------------------------------------------------------------ lists

class Groups extends View {
  constructor(s) { super(s); this.build(); }
  title() { return 'Cell groups'; }
  on(w) { if (w.has('data')) this.edit = false; if (!this.edit && (w.has('data') || w.has('group') || w.has('sets') || w.has('select') || w.has('theme') || w.has('paint'))) this.build(); }
  build() {
    const { data } = S, names = Object.keys(data.sets), top = this.body.scrollTop;
    if (!names.length) return put(this.body, empty('No groups yet. Run “Clusters and layout” to find them.'));
    const set = S.group && data.sets[S.group] ? S.group : names[0], s = data.sets[set], size = counts(set), hid = (S.hidden[set] ||= new Set()), most = Math.max(...size);
    const rows = s.labels.map((l, i) => size[i] ? el('li', { class: hid.has(i) ? 'off' : S.pick?.set === set && S.pick.i === i ? 'on' : '' },
      el('button', { type: 'button', class: 'eye', title: hid.has(i) ? 'Show' : 'Hide', 'aria-label': `${hid.has(i) ? 'Show' : 'Hide'} ${l}`, onclick: () => { hid.has(i) ? hid.delete(i) : hid.add(i); S.paint.clear(); emit('paint', 'group'); } }, swatch(colorOf(set, i))),
      el('button', { type: 'button', class: 'name', title: `Highlight ${l}`, onclick: (e) => selectGroup(set, i, e.ctrlKey || e.metaKey || e.shiftKey) }, el('span', {}, l), el('i', { style: { width: `${(100 * size[i]) / most}%`, background: colorOf(set, i) } }), el('em', {}, size[i].toLocaleString('en-GB')))) : null);
    if (this.edit) return this.editor(set, names);
    put(this.body, el('div', { class: 'row' }, el('select', { 'aria-label': 'Grouping', onchange: (e) => { S.pick = null; setColor({ kind: 'set', name: e.target.value }); } }, options(names, set)), hid.size ? el('button', { type: 'button', class: 'plain', onclick: () => { hid.clear(); S.paint.clear(); emit('paint', 'group'); } }, 'Show all') : null, el('button', { type: 'button', class: 'plain', onclick: () => { this.edit = true; this.build(); } }, 'Edit')), el('ul', { class: 'groups' }, rows));
    this.body.scrollTop = top;
  }
  /** Rename, merge and recolor. The result is a grouping of its own, so the original stays. */
  editor(set) {
    const s = S.data.sets[set], size = counts(set), name = el('input', { value: /^(Cluster|True|10x)/.test(set) ? 'My annotation' : set, 'aria-label': 'Name of the grouping' });
    const rows = s.labels.map((l, i) => size[i] && { i, text: el('input', { value: l, 'aria-label': `New name for ${l}`, onfocus: () => S.pick?.i === i || selectGroup(set, i) }), color: el('input', { type: 'color', value: hex(colorOf(set, i)), 'aria-label': `Color of ${l}` }) }).filter(Boolean);
    const apply = () => {
      const labels = [], colors = [], map = new Int32Array(s.labels.length + 1).fill(-1);
      for (const r of rows) { const t = r.text.value.trim() || s.labels[r.i]; let k = labels.indexOf(t); if (k < 0) { k = labels.length; labels.push(t); colors.push(r.color.value); } map[r.i] = k; }
      const codes = Int32Array.from(s.codes, (c) => (map[c] < 0 ? labels.length : map[c])), key = name.value.trim() || set;
      S.data.sets[key] = { labels, codes, colors }; S.log.push(`a.obs[${JSON.stringify(key)}] = a.obs[${JSON.stringify(set)}].map(${JSON.stringify(Object.fromEntries(rows.map((r) => [s.labels[r.i], r.text.value.trim() || s.labels[r.i]])))})`);
      this.edit = false; S.pick = null; select(null); setColor({ kind: 'set', name: key }); emit('sets');
    };
    put(this.body, el('div', { class: 'row' }, el('label', { class: 'grow' }, 'Save as', name)), el('p', { class: 'note' }, 'Click a name to see its cells. Groups with the same name are merged.'), el('ul', { class: 'groups edit' }, rows.map((r) => el('li', {}, r.color, r.text, el('em', {}, size[r.i].toLocaleString('en-GB'))))),
      el('div', { class: 'row' }, el('button', { type: 'button', class: 'main small', onclick: apply }, 'Save'), el('button', { type: 'button', class: 'second small', onclick: () => { this.edit = false; S.pick = null; select(null); } }, 'Cancel')));
  }
}
class Genes extends View {
  constructor(s) { super(s); this.find = el('input', { type: 'search', placeholder: 'Find a gene', 'aria-label': 'Find a gene', oninput: () => this.list() }); this.ul = el('ul', { class: 'genes' }); this.body.append(el('div', { class: 'row' }, this.find), this.ul); this.list(); }
  title() { return S.data?.values === 'intensity' ? 'Markers' : 'Genes'; }
  on(w) { if (w.has('data') || w.has('tables') || w.has('color')) this.list(); }
  list() {
    const { data } = S, q = this.find.value.trim().toLowerCase(), t = S.tables['Spatial genes'];
    let rows = t ? t.rows.map((r) => [r[0], r[1]]) : data.genes.map((g, i) => [g, data.geneCells[i]]).sort((a, b) => b[1] - a[1]);
    if (q) {
      if (data.more) { const have = new Set(rows.map((r) => r[0])); for (const g of data.more) if (!have.has(g) && g.toLowerCase().includes(q)) rows.push([g, null]); }
      rows = rows.filter((r) => r[0].toLowerCase().includes(q)).sort((a, b) => a[0].length - b[0].length);
    }
    const top = Math.max(...rows.slice(0, 200).map((r) => r[1]), 1e-9);
    put(this.ul, el('li', { class: 'head' }, el('span', {}, 'Name'), el('em', {}, t ? 'Moran’s I' : 'Cells')), ...rows.slice(0, 200).map(([g, v]) => el('li', { class: S.color?.kind === 'gene' && S.color.name === g ? 'on' : '' }, el('button', { type: 'button', class: 'name', onclick: () => setColor({ kind: 'gene', name: g }) }, el('span', {}, g), el('i', { style: { width: `${Math.max(0, Math.min(100, (100 * v) / top))}%` } }), el('em', {}, v === null ? 'load' : t ? v.toFixed(2) : v.toLocaleString('en-GB'))))), rows.length ? null : el('li', { class: 'quiet' }, 'No gene matches.'), data.more && !q ? el('li', { class: 'quiet' }, `Type a name to load any of ${data.more.length.toLocaleString('en-GB')} genes.`) : null);
  }
}
class About extends View {
  title() { return 'About this dataset'; }
  get(label, ext, job) {
    const b = el('button', { type: 'button', class: 'plain', onclick: async () => { b.disabled = true; try { const { blob } = await job(); await save(`${(S.data.title || 'data').toLowerCase().replace(/[^\p{L}\d]+/gu, '-')}.${ext}`, blob); } catch (e) { b.after(` ${e.message}`); } b.disabled = false; } }, icon('download'), label);
    return b;
  }
  constructor(s) { super(s); this.build(); }
  on(w) { if (w.has('data')) this.build(); }
  build() {
    const d = S.data;
    put(this.body, el('div', { class: 'about' }, el('p', {}, d.text || ''), el('dl', {}, ...[['Cells or spots', d.n.toLocaleString('en-GB')], ['Genes', d.more ? `${d.more.length.toLocaleString('en-GB')}, of which ${d.genes.length.toLocaleString('en-GB')} are opened at the start` : d.genes.length.toLocaleString('en-GB')], ['Technology', d.technology], ['Organism', d.organism], ['Values', { counts: 'Raw counts', log: 'Log-normalized', volume: 'Counts per cell volume', intensity: 'Signal intensity' }[d.values]], ['Source', d.url ? el('a', { href: d.url, target: '_blank', rel: 'noopener' }, d.source) : d.source], ['License', d.license || d.license]].filter((r) => r[1]).flatMap(([a, b]) => [el('dt', {}, a), el('dd', {}, b)])),
      el('p', { class: 'keep' }, el('b', {}, 'Download'), d.file ? this.get('This example (.lum)', 'lum', () => call('file', { url: d.file })) : null,
        d.n * d.genes.length < 4e7 ? this.get('Cells and values (.csv)', 'csv', () => call('cellTable', { sets: d.sets, numbers: {}, genes: true })) : null,
        this.get('Cells and results (.csv)', 'results.csv', () => call('cellTable', { sets: d.sets, numbers: d.numbers, genes: false })))));
  }
}

// ------------------------------------------------------------------ charts (SVG)

class Chart extends View {
  constructor(s) { super(s); this.redo = frame(() => this.dead || this.build().catch?.((e) => put(this.body, empty(e.message)))); this.watch = ['data', 'group', 'sets', 'theme']; }
  on(w) { if (this.watch.some((k) => w.has(k))) this.redo(); }
  resize() { const r = this.body.getBoundingClientRect(); this.w = r.width; this.h = r.height; this.redo(); }
  free() { this.dead = true; }
  svg(w, h, ...kids) { return el('svg', { width: w, height: h, viewBox: `0 0 ${w} ${h}`, class: 'chart' }, ...kids); }
}
const text = (x, y, s, p = {}) => el('text', { x, y, ...p }, s);
/** A color key inside the drawing, so that an exported figure explains itself. */
const keyBar = (x, y, map, lo, hi, label) => [...Array.from({ length: 24 }, (_, i) => el('rect', { x: x + i * 3, y, width: 3.3, height: 8, fill: css(map, i / 23) })), text(x - 5, y + 8, lo, { 'text-anchor': 'end' }), text(x + 78, y + 8, `${hi}  ${label}`)];
const clip = (s, n) => (s.length > n ? `${s.slice(0, n - 1)}…` : s);

class Dots extends Chart {
  constructor(s) { super(s); this.watch.push('tables', 'color'); }
  title() { return 'Genes by group'; }
  async build() {
    const g = active();
    if (!g) return put(this.body, empty('Choose a grouping to compare genes between groups.'));
    const list = (S.markers.length ? S.markers : S.tables['Spatial genes'] ? S.tables['Spatial genes'].rows.slice(0, 16).map((r) => r[0]) : S.genes).slice(0, 48), genes = [...new Set([...(S.color?.kind === 'gene' ? [S.color.name] : []), ...list])].filter((x) => S.data.genes.includes(x));
    if (!genes.length) return put(this.body, empty('Run “Marker genes” or pick genes from the list.'));
    const { codes, labels } = complete(), m = labels.length, r = await call('means', { genes, codes, m });
    if (this.dead) return;
    const left = Math.min(164, 26 + 6.2 * Math.max(...labels.map((l) => Math.min(22, l.length)))), cw = Math.max(15, Math.min(26, (this.w - left - 44) / genes.length)), ch = Math.max(15, Math.min(24, (this.h - 76) / m)), W = Math.max(left + cw * genes.length + 34, left + 330), H = ch * m + 96, kids = [];
    genes.forEach((name, j) => {
      const top = Math.max(...Array.from({ length: m }, (_, c) => r.mean[j * m + c])) || 1, x = left + cw * (j + 0.5);
      kids.push(el('text', { transform: `translate(${x + 3} 62) rotate(-60)`, class: 'link', onclick: () => setColor({ kind: 'gene', name }) }, clip(name, 12)));
      for (let c = 0; c < m; c++) { const f = r.det[j * m + c], v = r.mean[j * m + c]; if (f > 0.005) kids.push(hint(el('circle', { cx: x, cy: 72 + ch * (c + 0.5), r: Math.sqrt(f) * Math.min(cw, ch) * 0.48, fill: css(lut(), 0.08 + 0.92 * (v / top)), onclick: () => setColor({ kind: 'gene', name }) }), `${name} in ${labels[c]}`, `Mean ${fmt(v)}, found in ${Math.round(f * 100)}% of cells`)); }
    });
    labels.forEach((l, c) => kids.push(el('rect', { x: 2, y: 72 + ch * (c + 0.5) - 4, width: 8, height: 8, fill: colorOf(S.group, c) }), text(15, 72 + ch * (c + 0.5) + 4, clip(l, 22), { class: 'link', onclick: () => selectGroup(S.group, c) })));
    const ky = ch * m + 84, big = Math.min(cw, ch) * 0.48;
    [0.25, 0.5, 1].forEach((f, i) => kids.push(el('circle', { cx: left + 8 + i * 50, cy: ky, r: Math.sqrt(f) * big, fill: css(lut(), 0.6) }), text(left + 18 + i * 50, ky + 4, `${100 * f}%`)));
    kids.push(...keyBar(left + 178, ky - 4, lut(), '0', '1', 'of highest mean'));
    put(this.body, this.svg(W, H, ...kids), el('p', { class: 'note' }, 'Dot area: share of cells with the gene. Color: mean, scaled to the highest group.'));
  }
}
class Violins extends Chart {
  constructor(s) { super(s); this.watch.push('color'); }
  title() { return S.color && S.color.kind !== 'set' ? `${S.color.name} by group` : 'Distribution by group'; }
  async build() {
    const g = active();
    if (S.color && S.color.kind !== 'set') this.last = S.color;
    const c = this.last;
    if (!g || !c) return put(this.body, empty('Color the cells by a gene or a measurement to see its distribution in each group.'));
    const v = c.kind === 'gene' ? await geneValues(c.name) : S.data.numbers[c.name];
    if (!v || this.dead) return;
    const m = g.labels.length, bins = 40, { lo } = limits(v, c.kind === 'gene'); let hi = -Infinity;
    for (const x of v) if (x > hi && Number.isFinite(x)) hi = x;
    hi = c.kind === 'gene' ? hi : limits(v).hi;
    const h = new Float64Array(m * bins), size = new Float64Array(m), zero = new Float64Array(m), sum = new Float64Array(m), gene = c.kind === 'gene';
    for (let i = 0; i < v.length; i++) { const k = g.codes[i]; if (k >= m || !Number.isFinite(v[i])) continue; size[k]++; sum[k] += v[i]; if (gene && v[i] === 0) { zero[k]++; continue; } h[k * bins + Math.max(0, Math.min(bins - 1, Math.floor(((v[i] - lo) / (hi - lo || 1)) * bins)))]++; }
    const show = g.labels.map((_, i) => i).filter((i) => size[i]), cw = Math.max(20, (this.w - 46) / show.length), W = 42 + cw * show.length, H = Math.max(150, this.h - 26), y0 = H - 66, y = (b) => y0 - (b / bins) * (y0 - 12), kids = [];
    for (const t of [0, 0.25, 0.5, 0.75, 1]) kids.push(el('line', { x1: 36, x2: W, y1: y(t * bins), y2: y(t * bins), class: 'rule' }), text(32, y(t * bins) + 4, fmt(lo + t * (hi - lo)), { 'text-anchor': 'end' }));
    show.forEach((k, j) => {
      const s = Array.from({ length: bins }, (_, b) => { let a = 0, w = 0; for (let q = -2; q <= 2; q++) if (b + q >= 0 && b + q < bins) { const z = [1, 4, 6, 4, 1][q + 2]; a += z * h[k * bins + b + q]; w += z; } return a / w; }), top = Math.max(...s) || 1, x = 42 + cw * (j + 0.5), wide = cw * 0.44 * Math.sqrt(1 - zero[k] / size[k]);
      const pts = [...s.map((a, b) => `${x - (a / top) * wide} ${y(b + 0.5)}`), ...s.map((a, b) => `${x + (a / top) * wide} ${y(b + 0.5)}`).reverse()], mean = sum[k] / size[k];
      kids.push(hint(el('path', { d: `M${pts.join('L')}Z`, fill: colorOf(S.group, k), class: 'link', onclick: () => selectGroup(S.group, k) }), g.labels[k], `Mean ${fmt(mean)}${gene ? `, found in ${Math.round(100 * (1 - zero[k] / size[k]))}% of cells` : ''}`, `${size[k].toLocaleString('en-GB')} ${things()}`), el('line', { x1: x - 6, x2: x + 6, y1: y(((mean - lo) / (hi - lo || 1)) * bins), y2: y(((mean - lo) / (hi - lo || 1)) * bins), class: 'mean' }), el('text', { transform: `translate(${x + 4} ${y0 + 12}) rotate(-50)`, 'text-anchor': 'end' }, clip(g.labels[k], 13)));
    });
    put(this.body, this.svg(W, H, ...kids), el('p', { class: 'note' }, gene ? 'Shape: cells where the gene was found; its width follows their share. Line: mean of all cells.' : 'Line: mean.'));
  }
}
class Composition extends Chart {
  constructor(s) { super(s); }
  title() { return 'Composition'; }
  async build() {
    const names = Object.keys(S.data.sets);
    if (names.length < 2) return put(this.body, empty('Composition compares two groupings. Run clusters or niches to add one.'));
    const a = (this.a = names.includes(this.a) ? this.a : names.find((k) => /niche|section|zone/i.test(k)) || names[0]), b = (this.b = names.includes(this.b) && this.b !== a ? this.b : names.find((k) => k !== a && k === S.group) || names.find((k) => k !== a));
    const A = S.data.sets[a], B = S.data.sets[b], p = A.labels.length, q = B.labels.length, t = new Float64Array(p * q), size = new Float64Array(p);
    for (let i = 0; i < S.data.n; i++) if (A.codes[i] < p && B.codes[i] < q) { t[A.codes[i] * q + B.codes[i]]++; size[A.codes[i]]++; }
    const show = A.labels.map((_, i) => i).filter((i) => size[i]), left = 128, rh = Math.max(14, Math.min(26, (this.h - 62) / show.length)), W = Math.max(260, this.w - 6), kids = [];
    show.forEach((i, r) => { let x = left; kids.push(text(left - 6, r * rh + rh / 2 + 4, clip(A.labels[i], 19), { 'text-anchor': 'end', class: 'link', onclick: () => selectGroup(a, i) })); for (let j = 0; j < q; j++) { const w = (t[i * q + j] / size[i]) * (W - left - 8); if (w > 0.3) kids.push(hint(el('rect', { x, y: r * rh + 2, width: Math.max(0.3, w - 0.7), height: rh - 4, fill: colorOf(b, j), class: 'link', onclick: () => selectGroup(b, j) }), `${B.labels[j]}`, `${((100 * t[i * q + j]) / size[i]).toFixed(1)}% of ${A.labels[i]}`)); x += w; } });
    const pick = (key, v) => el('select', { 'aria-label': key === 'a' ? 'Rows' : 'Parts', onchange: (e) => { this[key] = e.target.value; this.redo(); } }, options(names, v));
    put(this.body, el('div', { class: 'row' }, pick('b', b), 'in', pick('a', a)), this.svg(W, rh * show.length + 4, ...kids));
  }
}
class Matrix extends Chart {
  constructor(s) { super(s); this.watch = ['data', 'tables', 'theme']; }
  title() { return this.spec.name || 'Matrix'; }
  async build() {
    const all = Object.keys(S.matrices), t = S.matrices[this.spec.name] || S.matrices[all.at(-1)];
    if (!t) return put(this.body, empty('Run “Neighborhoods”, “Niches” or “Co-expression” to fill this view.'));
    const p = t.rows.length, q = t.cols.length, off = [...t.v].filter((_, i) => p !== q || i % (q + 1)).map(Math.abs).filter(Number.isFinite).sort((a, b) => a - b), top = off[Math.floor(off.length * 0.98)] || 1;
    const left = Math.min(140, 14 + 6 * Math.max(...t.rows.map((l) => Math.min(20, l.length)))), c = Math.max(11, Math.min(34, (this.w - left - 12) / q, t.rows.length === t.cols.length ? (this.h - 100) / p : 99)), rh = Math.max(11, Math.min(26, p === q ? c : (this.h - 100) / p)), low = t.diverging ? fmt(-top) : fmt(t.low || 0), W = Math.max(left + c * q + 30, left + 84 + 6.4 * (fmt(top).length + t.unit.length)), H = rh * p + 98, kids = [];
    t.cols.forEach((l, j) => kids.push(el('text', { transform: `translate(${left + c * (j + 0.5) + 3} 70) rotate(-55)` }, clip(l, 13))));
    t.rows.forEach((l, i) => { kids.push(text(left - 5, 76 + rh * (i + 0.5) + 4, clip(l, 20), { 'text-anchor': 'end' })); t.cols.forEach((m, j) => { const v = t.v[i * q + j]; kids.push(hint(el('rect', { x: left + c * j, y: 76 + rh * i, width: c - 0.6, height: rh - 0.6, fill: css(lut(t.diverging), t.diverging ? 0.5 + v / top / 2 : (v - (t.low || 0)) / (top - (t.low || 0))) }), `${l} and ${m}`, `${t.unit}: ${fmt(v)}`, ...(t.count ? [`${fmt(t.count[i * q + j])} links`] : []))); }); });
    kids.push(...keyBar(left, rh * p + 86, lut(t.diverging), low, fmt(top), t.unit));
    put(this.body, el('div', { class: 'row' }, all.length > 1 ? el('select', { 'aria-label': 'Matrix', onchange: (e) => { this.spec.name = e.target.value; emit('titles'); this.redo(); } }, options(all, t.name)) : el('span', {}, t.name), el('button', { type: 'button', class: 'plain', onclick: () => save(`${t.name}.csv`, csv([['', ...t.cols], ...t.rows.map((r, i) => [r, ...t.v.slice(i * q, i * q + q)])]), 'text/csv') }, icon('download'), 'CSV')), this.svg(W, H, ...kids));
  }
}
class Curves extends Chart {
  constructor(s) { super(s); this.watch = ['data', 'tables', 'theme']; this.kind = 'pcf'; }
  title() { return 'Distance curves'; }
  async build() {
    const t = S.curves;
    if (!t) return put(this.body, empty('Run “Pair correlation” to see at which distance groups attract or avoid each other.'));
    const m = t.labels.length, from = (this.from = Math.min(this.from ?? 0, m - 1)), y = t[this.kind], bins = t.r.length, mid = t.r.map((r) => r - t.r[0] / 2);
    const cur = t.labels.map((l, j) => ({ l, j, v: Array.from({ length: bins }, (_, b) => y[(b * m + from) * m + j]) })).sort((a, b) => Math.max(...b.v.slice(1)) - Math.max(...a.v.slice(1))).slice(0, 8);
    const base = this.kind === 'L' ? 0 : 1, all = cur.flatMap((c) => c.v.slice(1)), hi = Math.max(base * 1.2, ...all) * 1.04, lo = Math.min(0, ...all), W = Math.max(260, this.w - 6), H = Math.max(140, this.h - 64), X = (r) => 40 + (r / t.radius) * (W - 168), Y = (v) => H - 32 - ((v - lo) / (hi - lo)) * (H - 44), kids = [];
    for (const f of [0, 0.25, 0.5, 0.75, 1]) kids.push(el('line', { x1: 40, x2: W - 128, y1: Y(lo + f * (hi - lo)), y2: Y(lo + f * (hi - lo)), class: 'rule' }), text(36, Y(lo + f * (hi - lo)) + 4, fmt(lo + f * (hi - lo)), { 'text-anchor': 'end' }), text(X(f * t.radius), H - 16, fmt(f * t.radius), { 'text-anchor': 'middle' }));
    kids.push(el('line', { x1: 40, x2: W - 128, y1: Y(base), y2: Y(base), class: 'base' }), text(X(t.radius / 2), H - 2, `Distance${S.data.unit ? ` (${S.data.unit})` : ''}`, { 'text-anchor': 'middle' }));
    const ends = cur.map((c) => ({ c, y: Y(c.v.at(-1)) })).sort((a, b) => a.y - b.y); ends.forEach((e, i) => { if (i) e.y = Math.max(e.y, ends[i - 1].y + 13); });
    const over = Math.max(0, (ends.at(-1)?.y || 0) - (H - 32));
    for (const { c, y: e } of ends) { const col = colorOf(S.group, c.j); kids.push(hint(el('path', { d: `M${c.v.map((v, b) => `${X(mid[b])} ${Y(Math.min(v, hi))}`).join('L')}`, class: 'line', stroke: col }), `${t.labels[from]} to ${c.l}`), el('rect', { x: W - 122, y: e - over - 4, width: 8, height: 8, fill: col }), text(W - 110, e - over + 4, clip(c.l, 17))); }
    put(this.body, el('div', { class: 'row' }, el('select', { 'aria-label': 'From group', onchange: (e) => { this.from = +e.target.value; this.redo(); } }, options(t.labels.map((l, i) => ({ value: String(i), label: l })), String(from))), el('select', { 'aria-label': 'Statistic', onchange: (e) => { this.kind = e.target.value; this.redo(); } }, options([{ value: 'pcf', label: 'Pair correlation g(r)' }, { value: 'L', label: 'L(r) − r' }, { value: 'occ', label: 'Co-occurrence' }], this.kind))), this.svg(W, H, ...kids), el('p', { class: 'note' }, this.kind === 'L' ? 'Above 0: closer together than random. Below 0: further apart.' : 'Above 1: found together more than at random. Below 1: kept apart.'));
  }
}
class Histogram extends Chart {
  constructor(s) { super(s); this.watch.push('color'); }
  title() { return 'Histogram'; }
  async build() {
    const names = Object.keys(S.data.numbers), c = S.color && S.color.kind !== 'set' ? S.color : this.pickd || (names[0] && { kind: 'number', name: names[0] });
    if (!c) return put(this.body, empty('Run quality control or color by a gene to see a histogram.'));
    const v = c.kind === 'gene' ? await geneValues(c.name) : S.data.numbers[c.name];
    if (!v || this.dead) return;
    const l = limits(v, c.kind === 'gene'), bins = 50, h = new Float64Array(bins), s = new Float64Array(bins);
    for (let i = 0; i < v.length; i++) { const b = Math.floor(((v[i] - l.lo) / (l.hi - l.lo)) * bins); if (b >= 0 && b < bins) { h[b]++; if (S.sel?.[i]) s[b]++; } }
    const W = Math.max(220, this.w - 6), H = Math.max(120, this.h - 54), top = Math.max(...h), w = (W - 50) / bins, kids = [];
    h.forEach((k, b) => { const y = (q) => H - 20 - (q / top) * (H - 30); kids.push(hint(el('rect', { x: 44 + b * w, y: y(k), width: w - 1, height: H - 20 - y(k), fill: css(lut(l.div), (b + 0.5) / bins) }), `${fmt(l.lo + (b / bins) * (l.hi - l.lo))} to ${fmt(l.lo + ((b + 1) / bins) * (l.hi - l.lo))}`, `${k.toLocaleString('en-GB')} ${things()}`), s[b] ? el('rect', { x: 44 + b * w, y: y(s[b]), width: w - 1, height: H - 20 - y(s[b]), class: 'over' }) : null); });
    for (const f of [0, 0.5, 1]) kids.push(text(44 + f * (W - 50), H - 4, fmt(l.lo + f * (l.hi - l.lo)), { 'text-anchor': f ? (f === 1 ? 'end' : 'middle') : 'start' }), text(40, H - 20 - f * (H - 30) + 4, fmt(f * top), { 'text-anchor': 'end' }));
    put(this.body, el('div', { class: 'row' }, names.length ? el('select', { 'aria-label': 'Measurement', onchange: (e) => { this.pickd = { kind: 'number', name: e.target.value }; setColor(this.pickd); } }, options(c.kind === 'gene' ? [{ value: '', label: c.name }, ...names] : names, c.kind === 'gene' ? '' : c.name)) : c.name), this.svg(W, H, ...kids));
  }
  on(w) { super.on(w); if (w.has('select')) this.redo(); }
}
/** Effect against significance for any differential table. */
const EFFECTS = ['log2 fold change', 'difference in log2 fold change'];
class Volcano extends Chart {
  constructor(s) { super(s); this.watch = ['data', 'tables', 'theme', 'color']; }
  title() { return 'Volcano plot'; }
  async build() {
    const all = Object.values(S.tables).filter((t) => t.cols.some((c) => EFFECTS.includes(c)) && t.cols[0] === 'gene'), t = all.find((x) => x.name === this.spec.name) || all.at(-1);
    if (!t) return put(this.body, empty('Run “Group against group” or “Between conditions” to fill this view.'));
    const at = (n) => t.cols.indexOf(n), effect = EFFECTS.find((c) => t.cols.includes(c)), x = at(effect), q = at('q'), z = at('z') < 0 ? at('t') : at('z'), W = Math.max(240, this.w - 6), H = Math.max(170, this.h - 62);
    const logq = (r) => Math.min(300, -Math.log10(Math.max(r[q], 1e-300))), finite = t.rows.filter((r) => Number.isFinite(r[x]) && Math.abs(r[x]) < 15), xs = finite.map((r) => Math.abs(r[x])).sort((a, b) => a - b), wide = Math.max(1, xs[Math.floor(xs.length * 0.995)] * 1.1 || 1), mx = Math.max(wide, Math.min(2.5 * wide, 1.08 * Math.max(0, ...finite.filter((r) => r[q] < 0.05).map((r) => Math.abs(r[x]))))), my = Math.max(2, ...finite.map(logq)) * 1.14, X = (v) => 40 + ((Math.max(-mx, Math.min(mx, v)) + mx) / (2 * mx)) * (W - 52), Y = (v) => H - 34 - (v / my) * (H - 48), kids = [];
    for (const f of [0, 0.25, 0.5, 0.75, 1]) kids.push(el('line', { x1: 40, x2: W - 12, y1: Y(f * my), y2: Y(f * my), class: 'rule' }), text(36, Y(f * my) + 4, fmt(+(f * my).toPrecision(2)), { 'text-anchor': 'end' }), text(X((2 * f - 1) * mx), H - 18, fmt(+((2 * f - 1) * mx).toPrecision(2)), { 'text-anchor': 'middle' }));
    kids.push(el('line', { x1: X(0), x2: X(0), y1: 14, y2: H - 34, class: 'base' }), text((W + 28) / 2, H - 3, effect, { 'text-anchor': 'middle' }), text(40, 9, '−log10 q'));
    const hit = (r) => r[q] < 0.05 && Math.abs(r[x]) >= 0.5, up = css(lut(true), 0.92), down = css(lut(true), 0.08), rest = S.dark ? '#5d6c73' : '#b9c3c6';
    for (const r of finite) { const on = S.color?.kind === 'gene' && S.color.name === r[0]; kids.push(hint(el('circle', { cx: X(r[x]), cy: Y(logq(r)), r: on ? 5 : hit(r) ? 3 : 2, fill: hit(r) ? (r[x] > 0 ? up : down) : rest, ...(on ? { class: 'on' } : {}), onclick: () => setColor({ kind: 'gene', name: r[0] }) }), r[0], `${effect} ${fmt(r[x])}`, `q ${fmt(r[q])}`)); }
    // A name goes beside, above or below its point, and only where it covers no other name and no colored point.
    const taken = [], dots = finite.filter(hit).map((r) => [X(r[x]), Y(logq(r))]), free = ([l, y, w]) => l > 40 && l + w < W - 2 && y > 14 && y < H - 40 && !taken.some((b) => l < b[0] + b[2] + 6 && l + w + 6 > b[0] && Math.abs(y - b[1]) < 12) && !dots.some((d) => d[0] > l - 3 && d[0] < l + w + 3 && Math.abs(d[1] - y) < 8);
    for (const r of finite.filter(hit).sort((a, b) => Math.abs(b[z]) - Math.abs(a[z])).slice(0, 40)) {
      const px = X(r[x]), y = Y(logq(r)), w = 7.8 * r[0].length, spot = [[px + 7, y, w], [px - 7 - w, y, w], [px - w / 2, y - 12, w], [px - w / 2, y + 12, w], [px + 5, y - 11, w], [px - 5 - w, y - 11, w], [px + 5, y + 11, w], [px - 5 - w, y + 11, w], [px - w / 2, y - 22, w]].find(free);
      if (!spot || taken.length > 15) continue;
      taken.push(spot); const left = spot[0] + w < px; kids.push(text(left ? spot[0] + w : spot[0], spot[1] + 4, r[0], { class: 'link halo', 'text-anchor': left ? 'end' : 'start', onclick: () => setColor({ kind: 'gene', name: r[0] }) }));
    }
    const n = [finite.filter((r) => hit(r) && r[x] > 0).length, finite.filter((r) => hit(r) && r[x] < 0).length];
    put(this.body, all.length > 1 ? el('div', { class: 'row' }, el('select', { 'aria-label': 'Table', onchange: (e) => { this.spec.name = e.target.value; this.redo(); } }, options(all.map((a) => a.name), t.name)), el('span', {}, t.title || '')) : el('div', { class: 'row' }, t.title || t.name), this.svg(W, H, ...kids), el('p', { class: 'note' }, `${n[0]} higher, ${n[1]} lower (q < 0.05 and at least 1.4-fold).${finite.some((r) => r[q] < 1e-300) ? ' Values of q below 1e-300 are drawn at 300.' : ''}`));
  }
}
/** One point per sample: share of a group or expression of the chosen gene, side by side for the conditions. */
class Samples extends Chart {
  constructor(s) { super(s); this.watch.push('color', 'design', 'tables'); }
  title() { return this.gene ? `${this.gene} by sample` : 'Groups by sample'; }
  async build() {
    const d = S.design, g = active();
    if (!d?.sample || !S.data.sets[d.sample]) return put(this.body, empty('Choose which grouping holds the samples in “Samples and conditions”.'));
    const grp = g && S.group !== d.sample && S.group !== d.condition ? S.group : this.last; this.last = grp;
    if (!grp || !S.data.sets[grp]) return put(this.body, empty('Color the cells by a cell grouping, such as clusters or cell types.'));
    const name = S.color?.kind === 'gene' ? S.color.name : null; this.gene = name; emit('titles');
    const sm = S.data.sets[d.sample], set = S.data.sets[grp], k = sm.labels.length, m = set.labels.length, r = await call('perSample', { sample: sm.codes, k, codes: set.codes, m, gene: name });
    if (this.dead) return;
    const cond = conditionOf(d), names = cond.labels, show = [...Array(m).keys()].filter((c) => r.t.some((t) => t[c])), total = r.t.map((t) => t.reduce((a, b) => a + b, 0) || 1), val = (s, c) => (name ? r.mean[s][c] : (100 * r.t[s][c]) / total[s]);
    const top = Math.max(1e-9, ...show.flatMap((c) => sm.labels.map((_, s) => val(s, c)).filter(Number.isFinite))) * 1.05, cw = Math.max(26, (this.w - 52) / show.length), W = 46 + cw * show.length, H = Math.max(170, this.h - 56), y0 = H - (26 + 4.9 * Math.min(20, Math.max(6, ...show.map((c) => set.labels[c].length)))), Y = (v) => y0 - (v / top) * (y0 - 24), kids = [text(2, 9, name ? `Mean ${name}` : 'Share of the cells of a sample, %')];
    for (const f of [0, 0.25, 0.5, 0.75, 1]) kids.push(el('line', { x1: 40, x2: W, y1: Y(f * top), y2: Y(f * top), class: 'rule' }), text(36, Y(f * top) + 4, fmt(+(f * top).toPrecision(2)), { 'text-anchor': 'end' }));
    const t = S.tables['Cell shares'], star = (c) => { if (name || !t) return ''; const row = t.rows.find((x) => x[0] === set.labels[c]); return row && row[5] < 0.05 ? '*' : ''; };
    show.forEach((c, j) => {
      const mid = 46 + cw * (j + 0.5), w = Math.min(18, cw / (names.length + 0.6));
      names.forEach((n, i) => {
        const x = mid + (i - (names.length - 1) / 2) * w, v = []; sm.labels.forEach((_, s) => { if (cond.of[s] === i && Number.isFinite(val(s, c)) && total[s] > 1) v.push([s, val(s, c)]); });
        if (!v.length) return;
        const mean = v.reduce((a, b) => a + b[1], 0) / v.length;
        kids.push(el('line', { x1: x - w * 0.36, x2: x + w * 0.36, y1: Y(mean), y2: Y(mean), stroke: colorOf(d.condition || d.sample, i), 'stroke-width': 1.5 }));
        v.forEach(([s, a], q) => kids.push(hint(el('circle', { cx: x + (v.length > 1 ? (q / (v.length - 1) - 0.5) * w * 0.4 : 0), cy: Y(a), r: 3, fill: colorOf(d.condition || d.sample, i), class: 'link', onclick: () => selectGroup(d.sample, s) }), sm.labels[s], `${set.labels[c]}: ${name ? `mean ${fmt(a)}` : `${fmt(a)}% of cells`}`, `${r.t[s][c].toLocaleString('en-GB')} cells`)));
      });
      kids.push(el('text', { transform: `translate(${mid + 3} ${y0 + 12}) rotate(-50)`, 'text-anchor': 'end' }, clip(set.labels[c], 20)), text(mid, 21, star(c), { 'text-anchor': 'middle' }));
    });
    put(this.body, el('div', { class: 'row keys' }, names.map((n, i) => el('span', {}, swatch(colorOf(d.condition || d.sample, i)), n))), this.svg(W, H, ...kids), el('p', { class: 'note' }, `${name ? 'Mean normalized expression' : 'Share of the cells of each sample, %'}. One point per sample, line: mean.${!name && t ? ' *: q < 0.05 in “Cell shares”.' : ''}`));
  }
}
/** Which condition each sample belongs to. A sample takes the condition of most of its cells. */
export function conditionOf(d, name = d.condition) {
  const s = S.data.sets[d.sample], c = S.data.sets[name];
  if (!c) return { labels: s.labels, of: Int32Array.from(s.labels, (_, i) => i), mixed: 0 };
  const k = s.labels.length, m = c.labels.length, t = new Float64Array(k * m);
  for (let i = 0; i < s.codes.length; i++) if (s.codes[i] < k && c.codes[i] < m) t[s.codes[i] * m + c.codes[i]]++;
  let mixed = 0;
  const of = Int32Array.from({ length: k }, (_, a) => { let b = -1, n = 0, all = 0; for (let j = 0; j < m; j++) { all += t[a * m + j]; if (t[a * m + j] > n) { n = t[a * m + j]; b = j; } } if (n < all) mixed++; return b; });
  return { labels: c.labels, of, mixed };
}
class SampleMap extends Chart {
  constructor(s) { super(s); this.watch = ['data', 'design', 'theme', 'samplemap']; }
  title() { return 'Map of samples'; }
  async build() {
    const r = S.sampleMap, d = S.design;
    if (!r || !S.data.sets[d.sample]) return put(this.body, empty('Run “Map of samples” to see which samples resemble each other.'));
    const W = Math.max(220, this.w - 6), H = Math.max(160, this.h - 54), sm = S.data.sets[d.sample], cond = conditionOf(d), xs = r.xy.map((p) => p[0]), ys = r.xy.map((p) => p[1]), e = (v) => { const a = Math.min(...v), b = Math.max(...v), m = (b - a) * 0.12 || 1; return [a - m, b + m]; }, [x0, x1] = e(xs), [y0, y1] = e(ys), X = (v) => 30 + ((v - x0) / (x1 - x0)) * (W - 44), Y = (v) => H - 26 - ((v - y0) / (y1 - y0)) * (H - 40), kids = [el('path', { d: `M30 12V${H - 26}H${W - 12}`, class: 'line', stroke: 'currentColor', 'stroke-width': 0.8 }), text(W / 2, H - 6, `Component 1 (${Math.round(r.ratio[0] * 100)}%)`, { 'text-anchor': 'middle' }), el('text', { transform: `translate(18 ${H / 2}) rotate(-90)`, 'text-anchor': 'middle' }, `Component 2 (${Math.round(r.ratio[1] * 100)}%)`)];
    // Each label takes the first free place: right, left, above or below its point.
    const taken = r.use.map((_, i) => [X(xs[i]) - 6, Y(ys[i]) - 6, 12, 12]), free = (b) => b[0] > 24 && b[0] + b[2] < W && b[1] > 0 && !taken.some((t) => b[0] < t[0] + t[2] && b[0] + b[2] > t[0] && b[1] < t[1] + t[3] && b[1] + b[3] > t[1]);
    r.use.forEach((s, i) => { const px = X(xs[i]), py = Y(ys[i]), t = clip(sm.labels[s], 22), w = 6.1 * t.length, places = [[px + 8, py - 6], [px - 8 - w, py - 6], [px - w / 2, py - 20], [px - w / 2, py + 8], [px + 1, py - 20], [px + 1, py + 8], [px - 1 - w, py - 20], [px - 1 - w, py + 8]], at = places.find(([a, b]) => free([a, b, w, 12])) || places[0]; taken.push([...at, w, 12]); kids.push(hint(el('circle', { cx: px, cy: Y(ys[i]), r: 5, fill: colorOf(d.condition || d.sample, cond.of[s]), class: 'link', onclick: () => selectGroup(d.sample, s) }), sm.labels[s]), text(at[0] + w / 2, at[1] + 10, t, { 'text-anchor': 'middle' })); });
    put(this.body, el('div', { class: 'row keys' }, cond.labels.map((n, i) => el('span', {}, swatch(colorOf(d.condition || d.sample, i)), n))), this.svg(W, H, ...kids), el('p', { class: 'note' }, 'Principal components of the summed counts of each sample.'));
  }
}
class Table extends View {
  constructor(s) { super(s); this.build(); }
  title() { return this.spec.name || 'Results'; }
  on(w) { if (w.has('data') || w.has('tables')) this.build(); }
  build() {
    const all = Object.keys(S.tables), t = S.tables[this.spec.name] || S.tables[all.at(-1)];
    if (!t) return put(this.body, empty('Results of tests appear here: spatial genes, marker genes and cell signaling.'));
    if (this.of !== t) { this.of = t; this.sort = null; this.q = ''; }
    let rows = t.rows;
    if (this.q) rows = rows.filter((r) => r.some((v) => typeof v === 'string' && v.toLowerCase().includes(this.q)));
    if (this.sort) { const [c, d] = this.sort; rows = [...rows].sort((a, b) => d * (typeof a[c] === 'string' ? a[c].localeCompare(b[c]) : a[c] - b[c])); }
    const geneCols = new Set(t.cols.map((c, i) => (/^(gene|ligand|receptor)$/.test(c) ? i : -1))), upper = new Map([...(S.data.more || []), ...S.data.genes].map((g) => [g.toUpperCase(), g]));
    const find = el('input', { type: 'search', placeholder: 'Filter', value: this.q, 'aria-label': 'Filter rows', oninput: (e) => { this.q = e.target.value.toLowerCase(); this.build(); this.body.querySelector('input').focus(); } });
    put(this.body, t.title ? el('p', { class: 'of' }, t.title) : null, el('div', { class: 'row' }, all.length > 1 ? el('select', { 'aria-label': 'Table', onchange: (e) => { this.spec.name = e.target.value; emit('titles'); this.build(); } }, options(all, t.name)) : null, find, el('button', { type: 'button', class: 'plain', onclick: () => save(`${t.name}.csv`, csv([t.cols, ...t.rows]), 'text/csv') }, icon('download'), 'CSV')),
      el('div', { class: 'scroll' }, el('table', {}, el('thead', {}, el('tr', {}, t.cols.map((c, i) => el('th', { class: typeof t.rows[0]?.[i] === 'number' ? 'num' : '', 'aria-sort': this.sort?.[0] === i ? (this.sort[1] > 0 ? 'ascending' : 'descending') : 'none' }, el('button', { type: 'button', onclick: () => { this.sort = [i, this.sort?.[0] === i ? -this.sort[1] : typeof t.rows[0][i] === 'number' ? -1 : 1]; this.build(); } }, c))))), el('tbody', {}, rows.slice(0, 300).map((r) => el('tr', {}, r.map((v, i) => el('td', { class: typeof v === 'number' ? 'num' : '' }, geneCols.has(i) ? el('button', { type: 'button', class: 'gene', onclick: () => setColor({ kind: 'gene', name: upper.get(v.toUpperCase()) || v }) }, v) : v === 0 && (t.cols[i] === 'q' || t.cols[i] === 'p') ? '< 1e-300' : fmt(v)))))))),
      el('p', { class: 'note' }, `${rows.length > 300 ? `First 300 of ${rows.length.toLocaleString('en-GB')} rows. The CSV has all of them. ` : ''}${t.note || ''}`));
  }
}

export const KINDS = {
  tissue: { label: 'Tissue', make: (s) => new Scatter({ basis: 'tissue', ...s }), needs: () => S.data.pos },
  tissue3d: { label: 'Tissue in 3D', make: (s) => new Scatter({ basis: 'tissue', three: true, ...s }), needs: () => S.data.pos?.[2].some((v) => v !== S.data.pos[2][0]) },
  embedding: { label: 'Embedding', make: (s) => new Scatter({ basis: Object.keys(S.data.embeddings).includes(s.basis) ? s.basis : Object.keys(S.data.embeddings).at(-1), ...s }), needs: () => Object.keys(S.data.embeddings).length },
  groups: { label: 'Cell groups', make: (s) => new Groups(s) },
  genes: { label: 'Genes', make: (s) => new Genes(s) },
  dots: { label: 'Genes by group', make: (s) => new Dots(s) },
  violins: { label: 'Distribution by group', make: (s) => new Violins(s) },
  composition: { label: 'Composition', make: (s) => new Composition(s) },
  matrix: { label: 'Matrix', make: (s) => new Matrix(s) },
  curves: { label: 'Distance curves', make: (s) => new Curves(s) },
  histogram: { label: 'Histogram', make: (s) => new Histogram(s) },
  volcano: { label: 'Volcano plot', make: (s) => new Volcano(s) },
  samples: { label: 'Groups by sample', make: (s) => new Samples(s), needs: () => S.design?.sample },
  samplemap: { label: 'Map of samples', make: (s) => new SampleMap(s), needs: () => S.design?.sample },
  table: { label: 'Results table', make: (s) => new Table(s) },
  about: { label: 'About this dataset', make: (s) => new About(s) },
};
