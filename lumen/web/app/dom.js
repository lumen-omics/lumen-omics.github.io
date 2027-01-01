// Small helpers for building the page. Text is always set as text, never parsed as markup.
let icons = {};
export const loadIcons = async () => { icons = await (await fetch(new URL('../assets/icons.json', import.meta.url))).json(); };
const SVG = 'http://www.w3.org/2000/svg', SHAPES = new Set('svg g path rect circle line text title polyline polygon'.split(' '));
export function el(tag, props = {}, ...kids) {
  const svg = SHAPES.has(tag) && !(tag === 'title' && props === null), n = svg ? document.createElementNS(SVG, tag) : document.createElement(tag);
  for (const [k, v] of Object.entries(props || {})) {
    if (v === undefined || v === null || v === false) continue;
    if (k.startsWith('on')) n.addEventListener(k.slice(2), v);
    else if (k === 'class') n.setAttribute('class', v);
    else if (k === 'style' && typeof v === 'object') for (const [a, b] of Object.entries(v)) n.style.setProperty(a, b);
    else if (!svg && k in n && typeof v !== 'string') n[k] = v;
    else n.setAttribute(k, v === true ? '' : v);
  }
  n.append(...kids.flat(9).filter((c) => c !== null && c !== undefined && c !== false));
  return n;
}
export const put = (node, ...kids) => node && node.replaceChildren(...kids.flat(9).filter((c) => c !== null && c !== undefined && c !== false && c !== ''));
export const icon = (name) => { const s = el('span', { class: 'icon', 'aria-hidden': 'true' }); s.innerHTML = icons[name] || ''; return s; };
export const button = (name, label, onclick, props = {}) => el('button', { type: 'button', class: 'tool', title: label, 'aria-label': label, onclick, ...props }, icon(name));
export const options = (list, value) => list.map((o) => (o.items ? el('optgroup', { label: o.label }, options(o.items, value)) : el('option', { value: o.value ?? o, selected: (o.value ?? o) === value }, o.label ?? o)));
export const frame = (fn) => { let on = 0, args; return (...a) => { args = a; if (!on) on = requestAnimationFrame(() => { on = 0; fn(...args); }); }; };

export async function save(name, text, type = 'text/plain') {
  const api = window.claude?.use ? await window.claude.use('downloads') : null;
  if (api) return api.save({ filename: name, data: text instanceof Blob ? text : new Blob([text], { type }) });
  const a = el('a', { href: URL.createObjectURL(text instanceof Blob ? text : new Blob([text], { type })), download: name });
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
