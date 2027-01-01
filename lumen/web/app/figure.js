// Figures for papers: real size in millimetres, 7 pt sans serif, white background, vector text and axes.
import { S } from './state.js';
import { el, put, options, save } from './dom.js';
import { popover } from './views.js';

const NOTE = 'Made with Lumen. Research use only. Not for clinical use.';
const NS = 'http://www.w3.org/2000/svg', PT = 25.4 / 72;
const node = (tag, a, ...kids) => { const n = document.createElementNS(NS, tag); for (const k in a) n.setAttribute(k, a[k]); n.append(...kids); return n; };
const write = (x, y, s, size = 7, more = {}) => node('text', { x, y, 'font-size': size * PT, fill: '#000', ...more }, s);
const measure = (() => { const c = document.createElement('canvas').getContext('2d'); return (s, size, bold) => { c.font = `${bold ? 'bold ' : ''}100px Arial, Helvetica, sans-serif`; return (c.measureText(s).width / 100) * size * PT; }; })();

/** One view as a standalone SVG, `width` mm wide, pictures at `dpi`. */
export async function toFigure(view, width, dpi) {
  let svg;
  if (view.figure) {
    const body = view.body.getBoundingClientRect(), probe = await view.figure(8, 8), L = probe.legend;
    let side = 0, columns = 1;
    const line = 3.1, height0 = (w) => (w * body.height) / body.width;
    if (L?.items) { const widest = Math.max(measure(L.title, 7, true), ...L.items.map(([l]) => measure(l, 7) + 3.4)); columns = Math.min(3, Math.ceil(((L.items.length + 1) * line) / Math.max(24, height0(width - widest)))); side = columns * (widest + 3); } else if (L) side = Math.max(17, measure(L.title, 7, true) + 3);
    side = Math.min(side, width * 0.55);
    const w = width - side, h = height0(w), px = (v) => Math.min(8000, Math.round((v / 25.4) * dpi)), f = await view.figure(px(w), px(h)), rows = L?.items ? Math.ceil((L.items.length + 1) / columns) : 0, H = Math.max(h, rows * line + 1, L && !L.items ? 12 : 0);
    svg = node('svg', { xmlns: NS, width: `${width}mm`, height: `${H}mm`, viewBox: `0 0 ${width} ${H}`, 'font-family': 'Arial, Helvetica, sans-serif' });
    svg.append(node('desc', {}, NOTE), node('rect', { width, height: H, fill: '#fff' }), node('image', { href: f.image.toDataURL('image/png'), width: w, height: h }));
    if (f.bar) { const b = f.bar.part * w, x = w - b - 2, y = h - 2; svg.append(node('rect', { x: x - 0.8, y: y - 3.6, width: b + 1.6, height: 4.6, fill: '#fff', 'fill-opacity': 0.85 }), node('rect', { x, y, width: b, height: 0.4, fill: '#000' }), write(x + b / 2, y - 0.9, f.bar.label, 7, { 'text-anchor': 'middle' })); }
    if (L?.items) { const cw = side / columns; svg.append(write(w + 2, 2.6, L.title, 7, { 'font-weight': 'bold' })); L.items.forEach(([l, c], i) => { const k = i + 1, x = w + 2 + Math.floor(k / rows) * cw, y = (k % rows) * line + 2.6; svg.append(node('rect', { x, y: y - 1.9, width: 2, height: 2, fill: c }), write(x + 2.9, y, l)); }); } else if (L) {
      const g = `g${Math.random().toString(36).slice(2)}`;
      svg.append(node('defs', {}, node('linearGradient', { id: g }, ...L.stops.map((c, i) => node('stop', { offset: i / (L.stops.length - 1), 'stop-color': c })))), write(w + 2, 2.6, L.title, 7, { 'font-weight': 'bold' }), node('rect', { x: w + 2, y: 4, width: 14, height: 2, fill: `url(#${g})` }), write(w + 2, 8.8, L.lo), write(w + 16, 8.8, L.hi, 7, { 'text-anchor': 'end' }));
    }
    return svg;
  }
  // Charts are already vector. Each is drawn again at the width of the figure, so that its text is 7 pt there, and copied with its computed styles.
  const real = (7 * PT) / 11, was = [view.w, view.h], room = width / real;
  let from = view.body.querySelector('svg.chart');
  if (!from) throw Error('There is nothing to export in this view yet.');
  try {
    view.w = room + 6; view.h = Math.max(230, Math.min(was[1], room)); await view.build(); from = view.body.querySelector('svg.chart');
    const box = from.viewBox.baseVal, w = Math.min(width, box.width * real), copy = from.cloneNode(true), a = [from, ...from.querySelectorAll('*')], b = [copy, ...copy.querySelectorAll('*')];
    a.forEach((n, i) => { const s = getComputedStyle(n); for (const k of ['fill', 'stroke', 'stroke-width', 'stroke-dasharray', 'font-size', 'font-weight', 'text-anchor', 'opacity', 'paint-order']) { const v = s.getPropertyValue(k); if (v && v !== 'none' || k === 'fill') b[i].setAttribute(k, k === 'fill' && n.tagName === 'text' ? '#000' : v); } b[i].removeAttribute('class'); });
    // The names and colors above a chart, such as conditions, belong to the figure as well.
    const keys = [...view.body.querySelectorAll('.keys > span')].map((k) => [k.textContent, getComputedStyle(k.firstElementChild).backgroundColor]), top = keys.length ? 4.5 : 0, h = (w * box.height) / box.width, svg = node('svg', { xmlns: NS, width: `${w}mm`, height: `${h + top}mm`, viewBox: `0 0 ${w} ${h + top}`, 'font-family': 'Arial, Helvetica, sans-serif' }, node('desc', {}, NOTE), node('rect', { width: w, height: h + top, fill: '#fff' }));
    let x = 0.5; for (const [l, c] of keys) { svg.append(node('rect', { x, y: 0.7, width: 2, height: 2, fill: c }), write(x + 2.9, 2.6, l)); x += measure(l, 7) + 7; }
    for (const [k, v] of Object.entries({ x: 0, y: top, width: w, height: h })) copy.setAttribute(k, v);
    svg.append(copy); return svg;
  } finally { [view.w, view.h] = was; view.build(); }
}
export async function toPng(svg, dpi) {
  const mm = (k) => parseFloat(svg.getAttribute(k)), c = document.createElement('canvas'), img = new Image();
  c.width = Math.round((mm('width') / 25.4) * dpi); c.height = Math.round((mm('height') / 25.4) * dpi);
  img.src = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(new XMLSerializer().serializeToString(svg))}`;
  await img.decode();
  c.getContext('2d').drawImage(img, 0, 0, c.width, c.height);
  return new Promise((r) => c.toBlob(r, 'image/png'));
}
export function exportFigure(view, at, say) {
  const width = el('select', {}, options([{ value: '85', label: 'One column, 85 mm' }, { value: '114', label: 'One and a half, 114 mm' }, { value: '174', label: 'Full page, 174 mm' }], '85')), dpi = el('select', {}, options([{ value: '300', label: '300 dpi' }, { value: '600', label: '600 dpi' }, { value: '900', label: '900 dpi' }], '600'));
  const go = (kind) => async () => {
    try {
      const dark = S.dark, svg = await toFigure(view, +width.value, +dpi.value), name = `${S.data.title}, ${view.title()}`.replace(/[^\w ,.-]/g, '');
      if (dark && !view.figure) say('Charts are exported as shown. Switch to the light background for print.');
      await save(`${name}.${kind}`, kind === 'svg' ? new Blob([new XMLSerializer().serializeToString(svg)], { type: 'image/svg+xml' }) : await toPng(svg, +dpi.value));
    } catch (e) { say(e.message, { error: true }); }
  };
  popover(at, el('p', {}, 'White background, 7 pt text, legend and scale bar included.'), el('label', {}, 'Width', width), el('label', {}, 'Picture resolution', dpi), el('button', { type: 'button', class: 'second small', onclick: go('svg') }, 'SVG'), el('button', { type: 'button', class: 'second small', onclick: go('png') }, 'PNG'));
}
