// The guide: one page per use, written in Markdown, with pictures and a worked example that can be replayed.
import { el, put } from './dom.js';

const at = (name) => new URL(`../guide/${name}`, import.meta.url).href;
let index = null;
let pages = null;
export const contents = async () => (index ||= await (await fetch(at('guide.json'))).json());
const page = async (id) => (pages ||= await (await fetch(at('pages.json'))).json())[id];

/** Bold, code, links and nothing else. Built as nodes, so a page can never inject markup. */
function inline(text) {
  return text.split(/(\*\*[^*]+\*\*|`[^`]+`|\[[^\]]+\]\([^)\s]+\))/).filter(Boolean).map((t) => {
    if (t.startsWith('**')) return el('b', {}, t.slice(2, -2));
    if (t.startsWith('`')) return el('code', {}, t.slice(1, -1));
    const link = t.match(/^\[([^\]]+)\]\(([^)\s]+)\)$/);
    if (!link) return t;
    const inside = link[2].match(/^([a-z0-9-]+)\.md$/);
    return inside ? el('a', { href: `#help/${inside[1]}` }, link[1]) : /^https:/.test(link[2]) ? el('a', { href: link[2], target: '_blank', rel: 'noopener' }, link[1]) : link[1];
  });
}
/** The few parts of Markdown that the guide uses: headings, paragraphs, lists, tables, code and figures. */
export function markdown(text) {
  const out = [];
  for (const block of text.replace(/\r/g, '').split(/\n(?=```)|(?<=\n```)\n/).flatMap((b) => (b.startsWith('```') ? [b] : b.split(/\n{2,}/)))) {
    const b = block.trim(), lines = b.split('\n');
    if (!b || b === '```') continue;
    if (b.startsWith('```')) { out.push(el('pre', {}, el('code', {}, lines.slice(1).filter((l) => l !== '```').join('\n')))); continue; }
    const head = b.match(/^(#{1,3}) (.+)$/), images = lines.map((l) => l.match(/^!\[(.+)\]\(img\/([\w.-]+)\)$/));
    if (head) out.push(el(`h${head[1].length}`, {}, head[2]));
    else if (images.every(Boolean)) {
      // Two pictures on neighboring lines stand side by side. Settings are as narrow as in the panel.
      const figures = images.map(([, text, file]) => el('figure', { class: file.endsWith('-0.webp') ? 'card' : null }, el('a', { href: at(`img/${file}`), target: '_blank', rel: 'noopener' }, el('img', { src: at(`img/${file}`), alt: text.replace(/[*`]/g, ''), loading: 'lazy' })), el('figcaption', {}, inline(text))));
      out.push(figures.length > 1 ? el('div', { class: 'pair' }, figures) : figures[0]);
    }
    else if (lines.every((l) => l.startsWith('|'))) {
      const cells = (l) => l.split('|').slice(1, -1).map((c) => inline(c.trim()));
      out.push(el('div', { class: 'wide' }, el('table', {}, el('thead', {}, el('tr', {}, cells(lines[0]).map((c) => el('th', {}, c)))), el('tbody', {}, lines.slice(2).map((l) => el('tr', {}, cells(l).map((c) => el('td', {}, c))))))));
    } else if (lines.every((l) => /^(- |\d+\. |  )/.test(l))) {
      const items = []; for (const l of lines) { const m = l.match(/^(?:- |\d+\. )(.*)$/); if (m) items.push(m[1]); else items[items.length - 1] += ` ${l.trim()}`; }
      out.push(el(/^\d/.test(b) ? 'ol' : 'ul', {}, items.map((i) => el('li', {}, inline(i)))));
    } else out.push(el('p', {}, inline(lines.join(' '))));
  }
  return out;
}

/** The guide as a page. play(recipe) replays a worked example in the workspace. */
export function guide(id, play) {
  const nav = el('nav', { 'aria-label': 'Guide' }), body = el('article', {}), box = el('div', { class: 'page help' }, nav, body);
  (async () => {
    const g = await contents(), uses = g.groups.flatMap((x) => x.pages), functions = g.functions.flatMap((x) => x.pages), all = [...uses, ...functions], here = all.find((p) => p.id === id);
    const open = (p) => el('a', { href: `#help/${p.id}`, 'aria-current': p.id === id ? 'page' : null }, p.title);
    const part = (groups) => groups.map((x) => [el('h3', {}, x.title), x.pages.map(open)]);
    const items = (groups, name) => groups.map((x) => el('optgroup', { label: `${name}${x.title}` }, x.pages.map((p) => el('option', { value: p.id, selected: p.id === id }, p.title))));
    put(nav, el('select', { class: 'only-phone', 'aria-label': 'Go to a page of the guide', onchange: (e) => { location.hash = `help/${e.target.value}`; } }, el('option', { value: '' }, 'All pages'), items(g.groups, ''), items(g.functions, 'Functions: ')),
      el('div', { class: 'not-phone' }, el('a', { href: '#help', 'aria-current': here ? null : 'page' }, 'All pages'), el('h2', {}, 'Uses'), part(g.groups), el('h2', {}, 'Functions'), part(g.functions)));
    nav.querySelector('div a[aria-current]')?.scrollIntoView?.({ block: 'nearest' });
    if (!here) {
      const tiles = (x, tag) => el('section', {}, el(tag, {}, x.title), el('ul', { class: 'uses' }, x.pages.map((p) => el('li', {}, el('a', { href: `#help/${p.id}` }, p.cover ? el('img', { src: at(`img/${p.cover}`), alt: '', loading: 'lazy' }) : null, el('b', {}, p.title), el('span', {}, p.text))))));
      const find = el('input', { type: 'search', placeholder: 'Find a use or a function', 'aria-label': 'Find a use or a function', oninput: () => {
        const w = find.value.toLowerCase().split(/\s+/).filter(Boolean);
        for (const li of body.querySelectorAll('.uses > li')) li.hidden = !w.every((x) => li.textContent.toLowerCase().includes(x));
        for (const s of body.querySelectorAll('section')) s.hidden = !s.querySelector('li:not([hidden])');
      } });
      put(body, el('h1', {}, 'Help'), el('p', {}, g.text), find, el('section', {}, el('h2', {}, 'Uses'), g.groups.map((x) => tiles(x, 'h3'))), el('section', {}, el('h2', {}, 'Functions'), el('p', {}, 'Every step of the Analysis panel: its settings, what they change, and how to read the result.'), g.functions.map((x) => tiles(x, 'h3'))));
      return;
    }
    const list = uses.includes(here) ? uses : functions, next = list[list.indexOf(here) + 1], parts = markdown(await page(id));
    if (here.example && here.steps) parts.splice(2, 0, el('div', { class: 'try' }, el('button', { type: 'button', class: 'main', onclick: () => play(here) }, 'Run this example'), el('span', { class: 'quiet' }, `Opens “${here.dataset}” and runs the steps of this page on your device.`)));
    put(body, parts, next ? el('p', { class: 'next' }, 'Next: ', el('a', { href: `#help/${next.id}` }, next.title)) : null);
  })().catch(() => put(body, el('h1', {}, 'Help'), el('p', {}, 'The guide could not be loaded.')));
  return box;
}
