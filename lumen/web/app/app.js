// The page: header, examples, workspace with analysis steps, and help.
import { NOVAE } from './models.js';
import { speed } from './speed.js';
import { S, on, emit, call, merge, setColor, select, selectGroup, complete, active, repaint, fmt, PALETTE, colorOf, things } from './state.js';
import { start, backend, adapterName } from './gpu.js';
import { el, put, icon, button, options, loadIcons, save } from './dom.js';
import { KINDS, popover, conditionOf } from './views.js';
import { MARKERS, parseLists, guessList, parseRegions, guessRegions } from './markers.js';
import { exportFigure } from './figure.js';
import { guide } from './guide.js';
import { VERSION, EXAMPLES, REFERENCES, NOVAE_COPY } from './content.js';

const $ = (id) => document.getElementById(id), main = $('main');
const store = { get: (k) => { try { return localStorage.getItem(k); } catch { return null; } }, set: (k, v) => { try { localStorage.setItem(k, v); } catch { /* private mode */ } } };
const phone = () => innerWidth < 820;

// ------------------------------------------------------------------ messages

const status = el('div', { class: 'status', role: 'status', 'aria-live': 'polite' });
let clear = 0;
function say(text, { done, error, hold } = {}) {
  clearTimeout(clear);
  status.className = `status show${error ? ' error' : ''}`;
  put(status, el('span', {}, text), done !== undefined ? el('progress', { max: '1', value: String(done) }) : error ? button('x', 'Close', () => (status.className = 'status')) : null);
  if (done === undefined && !error && !hold) clear = setTimeout(() => (status.className = 'status'), 5000);
}

// ------------------------------------------------------------------ header and notice

function header() {
  const link = (h, t) => el('a', { href: `#${h}`, 'aria-current': route() === h ? 'page' : null }, t);
  put($('top'), 
    el('a', { class: 'brand', href: '#examples' }, el('img', { src: 'assets/lumen.svg', alt: '', width: '26', height: '26' }), 'Lumen'),
    el('nav', {}, link('examples', 'Examples'), S.data ? link('workspace', 'Workspace') : null, link('speed', 'Speed'), link('help', 'Help')),
    el('div', { class: 'right' }, button(S.dark ? 'eye' : 'eye', S.dark ? 'Light background' : 'Dark background', () => theme(!S.dark), { class: 'plain' }), el('label', { class: 'plain open' }, icon('folder-open'), phone() ? 'Open' : 'Open your data', el('input', { type: 'file', multiple: true, accept: '.h5ad,.h5,.hdf5,.csv,.tsv,.txt,.gz,.lum,.json,.png,.jpg,.jpeg', onchange: (e) => { openFiles([...e.target.files]); e.target.value = ''; } }))));
  put($('top').querySelector('.right button'), S.dark ? 'Light' : 'Dark');
}
function theme(dark) { S.dark = dark; document.documentElement.dataset.theme = dark ? 'dark' : 'light'; store.set('lumen-dark', dark ? '1' : ''); header(); if (S.data) repaint('theme', 'group'); }
function notice() {
  put($('limits'), el('span', {}, el('b', {}, 'Research use only. Not for clinical use.'), el('span', { class: 'not-phone' }, ' Do not use Lumen for diagnosis, treatment or any decision about a patient.')), el('button', { type: 'button', class: 'plain', onclick: () => $('notice').showModal() }, 'Read more'));
  put($('foot'), el('span', {}, `Lumen ${VERSION} is research software and not a medical device.`), el('span', { class: 'quiet' }, `Your files stay on your device.${backend ? ` Drawing with ${backend}.` : ''}`));
  const d = $('notice');
  put(d, el('h2', { id: 'notice-title' }, 'Research use only. Not for clinical use.'), el('p', {}, 'Lumen is research software. It is not a medical device, it has not been validated for clinical use, and no authority has reviewed it. Do not use it, or anything it shows, for diagnosis, treatment or any decision about a patient. Names of cells, domains and pathways are suggestions from statistics and need checking by an expert.'), el('p', {}, el('b', {}, 'Your data stay with you.'), ' They are analyzed on your own device and are not uploaded.'), el('button', { type: 'button', class: 'main', onclick: () => { store.set('lumen-notice', '1'); d.close(); } }, 'I understand'));
  if (!store.get('lumen-notice')) { d.showModal(); d.addEventListener('cancel', (e) => e.preventDefault()); }
}

// ------------------------------------------------------------------ routes

const route = () => { const h = location.hash.slice(1).split('/')[0]; return h === 'workspace' && !S.data ? 'examples' : ['examples', 'workspace', 'speed', 'help'].includes(h) ? h : 'examples'; };
let workspace = null;
function show() {
  const r = route();
  header();
  document.body.dataset.page = r;
  if (r === 'workspace') { put(main, (workspace ||= build())); requestAnimationFrame(measure); }
  else put(main, r === 'help' ? guide(location.hash.split('/')[1], (p) => play(p)) : r === 'speed' ? speed() : examples());
  scrollTo(0, 0);
}
const go = (h) => (location.hash === `#${h}` ? show() : (location.hash = h));

const ASKS = [
  ['Which cells can I trust?', 'Find weak cells and see where in the tissue they lie.', 'quality'],
  ['Which cell types are there?', 'Cluster the cells and name them from markers, a reference or a CellTypist model.', 'name-cells'],
  ['How is the tissue organized?', 'Map domains and niches, hot spots and genes that follow the tissue.', 'domains'],
  ['Who talks to whom?', 'Test which cell types meet, and which ligands and receptors sit side by side.', 'signals'],
  ['What differs between my conditions?', 'Compare patients or animals, with each sample counted once.', 'samples'],
  ['How do I report it?', 'Save figures at journal size, tables, and the whole analysis as a Python script.', 'figures'],
];
function examples() {
  const card = (e) => el('li', {}, el('button', { type: 'button', onclick: () => openExample(e) }, el('img', { src: `gallery/${e.id}.webp`, alt: '', width: '640', height: '420', loading: 'lazy' }), el('b', {}, e.title), el('span', {}, e.text), el('small', {}, `${e.tech}, ${e.size}`)));
  return el('div', { class: 'page' },
    el('section', { class: 'lead' }, el('h1', {}, 'Spatial omics analysis that runs in your browser'), el('p', {}, 'Go from raw counts to quality control, clusters, spatial statistics and 3D, and explore every result in linked views.'),
      el('p', { class: 'stays' }, el('b', {}, 'Everything runs on your own device.'), ' Your files are not uploaded, there is no account, and nobody else sees your data. ', el('a', { href: '#help/privacy' }, 'How this works'), ' · ', el('a', { href: '#help/readme' }, 'README')),
      el('div', { class: 'acts' }, el('button', { type: 'button', class: 'main', onclick: () => openExample(EXAMPLES[0]) }, 'Start with the lymph node'), el('label', { class: 'second' }, 'Open your own data', el('input', { type: 'file', multiple: true, onchange: (e) => openFiles([...e.target.files]) })))),
    el('section', { class: 'asks' }, el('h2', {}, 'Questions you can answer with your own files'), el('dl', {}, ASKS.map(([ask, text, page]) => [el('dt', {}, ask), el('dd', {}, text, ' ', el('a', { href: `#help/${page}`, 'aria-label': `How to: ${ask}` }, 'How to'))])),
      el('p', { class: 'quiet' }, 'A viewer shows results that were computed elsewhere. Lumen computes them from your counts, on your device. ', el('a', { href: '#help/other-tools' }, 'When another tool fits better'))),
    el('h2', {}, 'Examples'), el('p', { class: 'quiet' }, 'Each one opens as a live analysis. Change the views, rerun any step, or export the results.'),
    el('ul', { class: 'gallery' }, EXAMPLES.map(card)),
    el('section', { class: 'formats' }, el('h2', {}, 'Your own data'), el('p', {}, 'Lumen reads AnnData ', el('code', {}, '.h5ad'), ', 10x Genomics ', el('code', {}, '.h5'), ' with a positions table, and ', el('code', {}, '.csv'), ' or ', el('code', {}, '.tsv'), ' tables of cells by genes. Drop the files anywhere on this page. They are opened by your browser and do not leave your device. Raw counts are best: Lumen then does the quality control and normalization itself.')));
}

// ------------------------------------------------------------------ opening data

async function opening(text, job, example) {
  say(text, { hold: true });
  document.body.classList.add('busy');
  try {
    const d = await job();
    d.file = example && !example.simulate ? new URL(`../data/${example.id}.${example.ext || 'bin'}`, import.meta.url).href : null;
    begin(d, example);
    for (const w of d.warnings || []) say(w, { hold: true });
    if (!d.warnings?.length) say(`${d.title}: ${d.n.toLocaleString('en-GB')} ${things(d)} and ${d.genes.length.toLocaleString('en-GB')} genes, ready in ${(d.took / 1000).toFixed(1)} s.`);
    return true;
  } catch (e) { say(e.message, { error: true }); return false; } finally { document.body.classList.remove('busy'); }
}
const timed = async (p) => { const t = performance.now(), d = await p; d.took = performance.now() - t; return d; };
const openExample = (e) => opening(`Loading ${e.title.toLowerCase()} …`, () => timed(e.simulate ? call('simulate', e.simulate) : call('open', { url: new URL(`../data/${e.id}.${e.ext || 'bin'}`, import.meta.url).href })), e);
/** Views and colors saved with “Save layout”, opened on the data they belong to or on another dataset. */
async function openLayout(file) {
  let l; try { l = JSON.parse(await file.text()); } catch { /* not JSON */ }
  if (l?.version !== 1 || !Array.isArray(l.views)) return say(`${file.name} is not a layout saved by Lumen.`, { error: true });
  if (!S.data) return say('Open the data first, then the layout.', { error: true });
  const has = (c) => c && (c.kind === 'gene' ? (S.data.more || S.data.genes).includes(c.name) : c.kind === 'set' ? c.name in S.data.sets : c.name in S.data.numbers), lost = [l.color, ...l.views.map((v) => v.color)].filter((c) => c && !has(c)).length;
  for (const v of S.views) v.view?.free();
  S.views = l.views.filter((v) => KINDS[v.type]).map((v) => ({ spec: { ...v, color: has(v.color) ? v.color : undefined } }));
  if (l.group in S.data.sets) S.group = l.group;
  workspace = null; go('workspace');
  if (has(l.color)) setColor(l.color);
  say(lost ? `Layout opened. ${lost} of its colors are not in these data.` : 'Layout opened.');
}
const openFiles = (files) => files.length === 1 && /\.json$/i.test(files[0].name) ? openLayout(files[0]) : files.length && opening(`Reading ${files.map((f) => f.name).join(' and ')} …`, () => timed(call('files', { files })), null);

/** Which grouping holds samples and which holds the condition, from the file or from the names. */
function guessDesign(d) {
  const names = Object.keys(d.sets), find = (r) => names.find((n) => r.test(n)), sample = d.samples || find(/^(sample|donor|patient|mouse|animal|subject|library)(_?id)?$/i) || find(/sample|donor|patient|animal|batch|slide|section/i);
  const condition = d.condition || find(/condition|treatment|genotype|disease|status|group$/i);
  return { sample: sample || '', condition: condition && condition !== sample ? condition : '', block: '' };
}
function begin(d, example) {
  for (const v of S.views) v.view?.free();
  Object.assign(S, { data: d, color: null, group: null, hidden: {}, sel: null, selected: 0, pick: null, hover: -1, tables: {}, matrices: {}, curves: null, arrows: null, surfaces: {}, markers: [], genes: [], cams: {}, example, done: {}, sampleMap: null, design: guessDesign(d) });
  S.columns.clear(); S.paint.clear();
  S.log = [`# Research use only. Not for clinical use.`, `import lumen as lm`, `import anndata as ad`, ``, `a = ad.read_h5ad("${d.title}.h5ad")`];
  const sets = Object.keys(d.sets);
  S.group = sets[0] || null;
  const first = example?.gene && (d.more || d.genes).includes(example.gene) ? { kind: 'gene', name: example.gene } : sets[0] ? { kind: 'set', name: sets[0] } : { kind: 'gene', name: d.genes[d.geneCells.indexOf(Math.max(...d.geneCells))] };
  S.color = first;
  if (example?.genes) S.genes = example.genes.filter((g) => (d.more || d.genes).includes(g));
  const flat = d.pos && !d.pos[2].some((v) => v !== d.pos[2][0]), has = Object.keys(d.embeddings).length;
  const layout = example?.views || [d.pos ? { type: flat ? 'tissue' : 'tissue3d', w: 6, h: 8 } : null, { type: 'embedding', w: 3, h: 8 }, { type: 'groups', w: 3, h: 4 }, { type: 'genes', w: 3, h: 4 }, { type: 'dots', w: 6, h: 5 }, { type: 'histogram', w: 3, h: 5 }, { type: 'about', w: 3, h: 5 }].filter(Boolean);
  S.views = layout.map((v) => ({ spec: { ...v } }));
  workspace = null;
  go('workspace');
}

// ------------------------------------------------------------------ analysis steps

const num = (key, label, value, lo, hi, step = 1) => ({ key, label, value, lo, hi, step });
const py = { graph: (p) => `lm.graph.spatial_neighbors(a, method="${p.method}"${p.method === 'knn' ? `, k=${p.k}` : p.method === 'radius' ? `, radius=${p.radius}` : ''})` };
const q = (s) => JSON.stringify(s);
const gene = () => { if (S.color?.kind !== 'gene') throw Error('Pick a gene first: this step works on the gene that colors the cells.'); return S.color.name; };
const ensure = async (id) => { if (!S.done[id]) await run(STEPS.find((s) => s.id === id)); };
/** A menu whose entries depend on the data and on the other menus of the step. */
const menu = (key, label, from, pick) => ({ key, label, from, pick });
const sets = (none) => () => [...(none ? [{ value: '', label: none }] : []), ...Object.keys(S.data.sets)];
const labelsOf = (name) => (S.data.sets[name] ? S.data.sets[name].labels.map((l, i) => ({ value: String(i), label: l })) : []);
/** Samples, sides A and B, and the blocking variable for a test between conditions. */
function contrast(p) {
  if (!S.data.sets[p.sample]) throw Error('Choose the grouping that holds the samples.');
  if (!S.data.sets[p.condition]) throw Error('Choose the grouping that holds the condition.');
  if (p.a === p.b) throw Error('Choose two different conditions.');
  S.design = { sample: p.sample, condition: p.condition, block: p.block };
  const c = conditionOf(S.design), s = S.data.sets[p.sample];
  if (c.mixed) throw Error(`In ${c.mixed} samples the cells belong to more than one condition. Each sample needs one condition.`);
  emit('design');
  return { sample: s.codes, k: s.labels.length, group: Array.from(c.of, (v) => (v === +p.a ? 0 : v === +p.b ? 1 : -1)), block: p.block ? Array.from(conditionOf(S.design, p.block).of) : null, names: [c.labels[+p.a], c.labels[+p.b]] };
}
/** The two conditions to offer first: what the example names, else the first two. */
const side = (i) => { const k = labelsOf(S.design.condition).find((o) => o.label === S.example?.compare?.[i]); return k ? k.value : String(i); };
const conditions = [menu('sample', 'Samples', sets('Choose'), () => S.design.sample), menu('condition', 'Condition', sets('Choose'), () => S.design.condition), menu('a', 'Compare', (p) => labelsOf(p.condition), () => side(0)), menu('b', 'with', (p) => labelsOf(p.condition), () => side(1)), menu('block', 'Take into account', sets('Nothing else'), () => S.design.block)];
const bulkPy = (p, n) => `sample=${q(p.sample)}, condition=${q(p.condition)}, compare=(${q(n[0])}, ${q(n[1])})${p.block ? `, block=${q(p.block)}` : ''}`;
const HALLMARK = { Human: 'hallmark-human', Mouse: 'hallmark-mouse' };
const species = () => (S.data.organism || (S.data.genes.filter((g) => g === g.toUpperCase()).length > S.data.genes.length / 2 ? 'Human' : 'Mouse'));
const own = (data) => new URL(`../data/${data}`, import.meta.url).href;
const REGIONS = {}; // Filled once the page is open.
fetch(own('regions.json')).then((r) => r.json()).then((r) => Object.assign(REGIONS, r), () => {});

const STEPS = [
  { id: 'qc', title: 'Quality control', text: 'Flag cells with unusually few counts or genes.', when: () => S.data.values === 'counts', params: [num('mads', 'Cut-off (median absolute deviations)', 5, 2, 10, 0.5), num('maxMito', 'Mitochondrial limit, % (100: off)', 100, 1, 100)],
    async run(p) { const r = await call('qc', { mads: p.mads, maxMito: p.maxMito < 100 ? p.maxMito : null }); merge(r); setColor({ kind: 'set', name: 'Quality control' }); return { r, text: `${r.removed.toLocaleString('en-GB')} of ${S.data.n.toLocaleString('en-GB')} fall below the limits. They are shown on the tissue.`, py: `lm.expression.qc(a, mads=${p.mads}${p.maxMito < 100 ? `, max_mito=${p.maxMito}` : ''})`, next: r.removed ? ['Remove them', async () => { const d = await call('filter', { minCells: 10 }); S.log.push('a = a[a.obs["qc_pass"]].copy()'); replace(d); say(`${d.n.toLocaleString('en-GB')} ${things(d)} and ${d.genes.length.toLocaleString('en-GB')} genes remain.`); }] : null }; } },
  { id: 'cells', title: 'Clusters and layout', text: 'Principal components, neighbor graph, Leiden clusters and UMAP.', params: [num('resolution', 'Cluster resolution', 1, 0.1, 3, 0.1), num('components', 'Principal components', 30, 5, 50), num('k', 'Neighbors', 15, 5, 50), { key: 'dims', label: 'Layout', value: 2, options: [{ value: 2, label: '2D' }, { value: 3, label: '3D' }] }, menu('batch', 'Align samples (Harmony)', sets('No'), () => '')],
    async run(p, tick) { const b = S.data.sets[p.batch], fresh = !S.data.embeddings.UMAP, r = await call('cells', { ...p, batch: b ? { codes: b.codes, size: b.labels.length } : null }, { tick, part: (x) => { merge(x); if (x.sets) setColor({ kind: 'set', name: 'Cluster' }); emit(x.embeddings ? 'layout' : 'sets'); if (fresh && x.embeddings && !S.shown) { S.shown = 1; ensureView('embedding', { basis: 'UMAP' }); } } }); S.shown = 0; merge(r); emit('layout', 'sets'); ensureView('embedding', { basis: 'UMAP' }); return { r, text: `${r.sets.Cluster.labels.length} clusters from ${r.used.toLocaleString('en-GB')} genes and ${r.components} components.${r.mixed ? ` Mixing of ${p.batch.toLowerCase()} among neighbors: ${r.mixed[0].toFixed(2)} before, ${r.mixed[1].toFixed(2)} after (1 is complete).` : ''}`, py: [`lm.expression.normalize(a)`, `lm.expression.variable_genes(a)`, `lm.expression.pca(a, k=${p.components})`, ...(b ? [`lm.samples.harmony(a, ${q(p.batch)})`] : []), `lm.expression.neighbors(a, k=${p.k})`, `lm.expression.leiden(a, resolution=${p.resolution}, key="Cluster")`, `lm.expression.umap(a, dims=${p.dims})`] }; } },
  { id: 'markers', title: 'Marker genes', text: 'Genes that set each group apart (Wilcoxon test).', uses: 'group', params: [], async run(p, tick) { const r = await call('markers', complete()); merge(r); emit('tables'); ensureView('dots'); ensureView('table', { name: 'Marker genes' }); return { r, text: `${r.markers.length} top markers drawn in “Genes by group”.`, py: `lm.expression.rank_genes(a, ${q(S.group)})` }; } },
  { id: 'sub', title: 'Split a group', text: 'Find clusters inside the highlighted group.', uses: 'group', params: [num('resolution', 'Cluster resolution', 0.5, 0.1, 3, 0.1)],
    async run(p, tick) { if (!S.pick) throw Error('Click a group in “Cell groups” first.'); const { set, i } = S.pick, { codes, labels } = S.data.sets[set], r = await call('subcluster', { codes, labels, group: i, ...p }, { tick }); merge(r); S.pick = null; select(null); setColor({ kind: 'set', name: 'Subclusters' }); emit('sets'); return { r, text: `${labels[i]} has ${r.parts} parts.`, py: `lm.samples.subcluster(a, ${q(set)}, ${q(labels[i])}, resolution=${p.resolution}, key="Subclusters")` }; } },
  { id: 'agree', title: 'Compare two groupings', text: 'How far two clusterings or labels agree.', when: () => 1, params: [menu('a', 'First', sets(), () => S.group), menu('b', 'Second', sets(), () => Object.keys(S.data.sets).find((k) => k !== S.group))],
    async run(p) { if (p.a === p.b || !S.data.sets[p.a] || !S.data.sets[p.b]) throw Error('Choose two different groupings.'); const r = await call('agreement', { a: S.data.sets[p.a], b: S.data.sets[p.b] }); merge(r); emit('tables'); ensureView('matrix', { name: 'Two groupings' }, true); return { r, text: `Adjusted Rand index ${r.ari.toFixed(3)}, normalized mutual information ${r.nmi.toFixed(3)} (1 is full agreement).`, py: `lm.samples.agreement(a.obs[${q(p.a)}], a.obs[${q(p.b)}])` }; } },
  { id: 'annotate', title: 'Name cells by markers', text: 'Score lists of marker genes in each group and name the group after the best one.', uses: 'group', params: [menu('list', 'Marker lists', () => [...Object.keys(MARKERS), 'My own list'], () => guessList(S.data)), { key: 'text', label: 'One line per cell type. You can edit them.', area: (p) => MARKERS[p.list] || S.myLists || 'Cell type: GENE1, GENE2, GENE3', follows: 'list' }],
    async run(p, tick) { if (!MARKERS[p.list]) S.myLists = p.text; const of = /^Cell type/.test(S.group) ? S.named || S.group : S.group, r = await call('annotate', { ...complete(of), lists: parseLists(p.text) }, { tick }); S.named = of; merge(r); setColor({ kind: 'set', name: 'Cell type' }); emit('tables', 'sets'); ensureView('dots'); ensureView('matrix', { name: 'Marker list scores' }); return { r, text: `${of} named with ${r.used} marker genes.${r.open ? ` ${r.open} fit no list clearly and stay “Not assigned”.` : ''} Check the scores, then correct names with “Edit” in “Cell groups”.`, py: `lm.samples.annotate(a, ${q(of)}, markers, key="Cell type")` }; } },
  { id: 'name', title: 'Name domains', text: 'Suggest a name for each tissue domain from region markers and the cell types inside it. For your own labeled sample as reference, use “Name cells from a reference” with “For each group”.', when: () => S.data.pos && Object.keys(S.data.sets).length, params: [menu('of', 'Domains', sets(), () => ['Spatial domain', 'Novae domain', 'Niche'].find((k) => S.data.sets[k]) || S.group), menu('cells', 'Cell types', () => [{ value: '', label: 'Not used' }, ...Object.keys(S.data.sets)], () => Object.keys(S.data.sets).find((k) => /^cell (type|class)/i.test(k)) || ''), menu('list', 'Regions', () => [...Object.keys(REGIONS), 'My own list'], () => guessRegions(S.data)), { key: 'text', label: 'Region: genes | words in cell type names', area: (p) => REGIONS[p.list] || S.myRegions || 'Region: GENE1, GENE2, GENE3 | cell type', follows: 'list' }],
    async run(p, tick) { const s = S.data.sets[p.of]; if (!s) throw Error('Find domains first, with “Spatial domains” or “Niches”.'); if (!REGIONS[p.list]) S.myRegions = p.text; const cells = p.cells && p.cells !== p.of ? S.data.sets[p.cells] : null, r = await call('nameDomains', { ...complete(p.of), lists: parseRegions(p.text), cells: cells && { codes: cells.codes, labels: cells.labels } }, { tick }); merge(r); setColor({ kind: 'set', name: 'Domain name' }); emit('sets', 'tables'); ensureView('table', { name: 'Domain names' }); ensureView('matrix', { name: 'Region scores' }); const n = r.table.rows.length; return { r, text: `${n - r.open} of ${n} domains named from ${r.used} marker genes${cells ? ` and ${p.cells.toLowerCase()}` : ''}.${r.open ? ` ${r.open} stay “Not assigned”.` : ''} Read the evidence in “Domain names”, then correct names with “Edit” in “Cell groups”.`, py: `lm.samples.annotate_domains(a, ${q(p.of)}, ${REGIONS[p.list] ? q(p.list) : 'regions'}${cells ? `, cells=${q(p.cells)}` : ''})` }; } },
  { id: 'refer', title: 'Name cells from a reference', text: 'Match each cell to the average profile of known cell types.', params: [menu('source', 'Reference', () => [...Object.keys(REFERENCES), 'My own file'], () => (/mouse/i.test(species()) ? Object.keys(REFERENCES)[0] : 'My own file')), menu('by', 'Decide', () => [{ value: 'cell', label: 'For each cell' }, ...(S.group ? [{ value: 'group', label: `For each group of ${S.group}` }] : [])], () => 'cell'), { key: 'file', label: 'Labeled .h5ad or .lum file', file: true }],
    async run(p, tick) { const known = REFERENCES[p.source]; if (!known && !p.file) throw Error('Choose a labeled file to use as the reference.'); const g = p.by === 'group' ? complete() : {}, r = await call('reference', { ...(known ? { url: own(known.file), level: known.level } : { file: p.file }), ...g }, { tick }); merge(r); setColor({ kind: 'set', name: 'Cell type (reference)' }); emit('sets'); return { r, text: `${r.shared} shared genes, ${r.types} reference types. Source: ${r.source}. “Match to reference” shows how well each cell fits.`, py: `lm.samples.match_reference(a, reference, labels)` }; } },
  { id: 'graph', title: 'Spatial graph', text: 'Which cells are neighbors in the tissue.', when: () => S.data.pos, params: [{ key: 'method', label: 'Method', value: 'knn', options: [{ value: 'knn', label: 'Nearest neighbors' }, { value: 'radius', label: 'Radius' }, { value: 'hex', label: 'Visium grid' }] }, num('k', 'Neighbors', 6, 2, 30), { key: 'radius', label: 'Radius', value: 30, number: true }],
    async run(p) { const r = await call('graph', p); merge(r); emit('sets'); S.graphText = py.graph(p); return { r, text: `${r.edges.toLocaleString('en-GB')} links, mean length ${fmt(r.length)} ${S.data.unit || ''}${r.alone ? `, ${r.alone} ${things()} without neighbors` : ''}.${r.cross && S.data.sets.Section ? ` ${(100 * r.cross).toFixed(1)}% cross sections.` : ''}`, py: py.graph(p) }; } },
  { id: 'svg', title: 'Spatial genes', text: 'Moran’s I and Geary’s C for every gene.', when: () => S.data.pos, after: 'graph', params: [], async run(p, tick) { if (!S.genes?.length && !S.data.genes?.length) throw Error('This file holds no genes.'); const r = await call('spatialGenes', {}, { tick }); merge(r); setColor({ kind: 'gene', name: r.table.rows[0][0] }); emit('tables'); ensureView('table', { name: 'Spatial genes' }); return { r, text: `Strongest pattern: ${r.table.rows[0][0]} (I = ${r.table.rows[0][1].toFixed(2)}).`, py: `genes = lm.spatial.variable_genes(a)` }; } },
  { id: 'hot', title: 'Hot spots', text: 'Where the chosen gene is high or low (Getis-Ord Gi*).', when: () => S.data.pos, after: 'graph', uses: 'gene', params: [], async run() { const g = gene(), r = await call('hotspots', { gene: g, alpha: 0.05 }), k = Object.keys(r.sets)[0]; merge(r); setColor({ kind: 'set', name: k }); emit('sets'); const c = r.sets[k].codes; return { r, text: `${c.filter((v) => v === 0).length.toLocaleString('en-GB')} ${things()} in hot spots of ${g} (q < 0.05).`, py: `lm.spatial.hotspots(a, ${q(g)})` }; } },
  { id: 'field', title: 'Gene gradient', text: 'Arrows that point to where the chosen gene rises.', when: () => S.data.pos, uses: 'gene', params: [num('window', 'Cells per estimate', 30, 6, 200)], async run(p) { const g = gene(), r = await call('field', { gene: g, ...p }); merge(r); for (const v of S.views) if (v.spec.type === 'tissue') v.view && (v.view.spec.arrows = true); emit('shapes'); return { r, text: `Gradient of ${g} drawn on the tissue. Turn it off in the display settings.`, py: `lm.spatial.field(a, ${q(g)}, window=${p.window})` }; } },
  { id: 'near', title: 'Neighborhoods', text: 'Which groups touch more or less than chance.', when: () => S.data.pos, after: 'graph', uses: 'group', params: [num('permutations', 'Permutations', 500, 100, 5000, 100)], async run(p, tick) { const c = complete(), r = await call('enrichment', { ...c, ...p }, { tick }); merge(r); merge(await call('neighbors', c)); emit('tables', 'sets'); ensureView('matrix', { name: 'Neighborhood enrichment' }); return { r, text: 'Red: together more than chance. Blue: apart.', py: `lm.spatial.enrichment(a, ${q(S.group)}, permutations=${p.permutations})` }; } },
  { id: 'niche', title: 'Niches', text: 'Tissue zones with a similar mix of cells.', when: () => S.data.pos, uses: 'group', params: [num('k', 'Niches', 6, 2, 20), num('window', 'Nearest cells', 30, 5, 200), { key: 'by', label: 'Describe them by', value: 'groups', options: [{ value: 'groups', label: 'Cell groups' }, { value: 'genes', label: 'Gene expression' }] }], async run(p) { if (p.by === 'genes') { await ensure('cells'); merge(await call('niches', p)); setColor({ kind: 'set', name: 'Niche' }); emit('sets'); return { text: `${p.k} niches from the mean expression of the ${p.window} nearest cells.`, py: `lm.spatial.niches(a, None, k=${p.k}, window=${p.window}, features="X_pca")` }; } const g = S.group === 'Niche' ? (S.before || Object.keys(S.data.sets).find((k) => k !== 'Niche')) : S.group; S.before = g; const r = await call('niches', { ...complete(g), ...p }); merge(r); setColor({ kind: 'set', name: 'Niche' }); emit('tables', 'sets'); ensureView('matrix', { name: 'Niche composition' }); return { r, text: `${p.k} niches from the ${p.window} nearest cells, by ${g}.`, py: `lm.spatial.niches(a, ${q(g)}, k=${p.k}, window=${p.window})` }; } },
  { id: 'novae', title: 'Domains from a foundation model', text: 'Novae, trained on many tissues, describes the surroundings of each cell. It runs on your device.', when: () => S.data.pos && S.data.values !== 'intensity', after: 'graph', params: [menu('kind', 'Model', () => Object.entries(NOVAE).map(([value, label]) => ({ value, label })), () => (S.data.genes.some((g) => /^[A-Z][a-z]/.test(g)) ? 'mouse' : 'human')), num('count', 'Number of domains', 7, 2, 40), { key: 'how', label: 'Divide by', value: 'clusters', options: [{ value: 'clusters', label: 'Clusters in these data' }, { value: 'model', label: 'The model’s own types' }] }, { key: 'copy', label: 'Copy', value: NOVAE_COPY ? 'included' : 'full', options: [...(NOVAE_COPY ? [{ value: 'included', label: 'Included, 21 MB' }] : []), { value: 'full', label: 'From huggingface.co' }] }, { key: 'scale', label: 'Micrometers per unit', value: 1, number: true }],
    async run(p, tick) {
      const ask = (why) => ({ wait: true, text: `${why}Lumen can read the model from huggingface.co, the authors’ page. Your counts and positions stay on this device, but the requests can show Hugging Face which of your genes the model knows.`, next: ['Read it from Hugging Face', async () => { S.hub = true; const i = document.querySelector('[data-step="novae"] [name="copy"]'); if (i) i.value = 'full'; await run(STEPS.find((s) => s.id === 'novae')); }] });
      const full = p.copy === 'full'; if (full && !S.hub) return ask('');
      let r; try { r = await call('novae', { ...p, full }, { tick }); } catch (e) { if (!full && /without the Novae model/.test(e.message)) return ask(`${e.message} `); throw e; }
      merge(r); setColor({ kind: 'set', name: 'Novae domain' }); emit('sets'); return { r, text: `${r.sets['Novae domain'].labels.filter((l) => l !== 'No neighbors').length} domains. The model knows ${r.known.toLocaleString('en-GB')} of ${r.of.toLocaleString('en-GB')} genes.`, py: `lm.models.novae(a, ${q(p.kind)}, domains=${p.count}, by=${q(p.how)}, scale=${p.scale}${full ? ', full=True' : ''})` }; } },
  { id: 'domains', title: 'Spatial domains', text: 'Clusters that use the expression of a cell and of its neighbors.', when: () => S.data.pos, after: 'graph', params: [{ key: 'weight', label: 'Weight of the neighbors', value: 0.8, lo: 0, hi: 1, step: 0.05 }, num('resolution', 'Resolution', 0.6, 0.1, 3, 0.1), num('k', 'Number of domains (0: automatic)', 0, 0, 40)],
    async run(p, tick) { await ensure('cells'); const r = await call('domains', p, { tick }); merge(r); setColor({ kind: 'set', name: 'Spatial domain' }); emit('sets'); return { r, text: `${r.sets['Spatial domain'].labels.length} domains.`, py: `lm.samples.domains(a, weight=${p.weight}, ${p.k > 1 ? `k=${p.k}` : `resolution=${p.resolution}`})` }; } },
  { id: 'pairs', title: 'Pair correlation', text: 'Attraction and avoidance by distance.', when: () => S.data.pos, uses: 'group', params: [{ key: 'radius', label: 'Largest distance (empty: automatic)', value: '', number: true }], async run(p) { const r = await call('pairs', { ...complete(), radius: +p.radius || undefined }); merge(r); emit('tables'); ensureView('curves'); return { r, text: `Up to ${fmt(r.curves.radius)} ${S.data.unit || ''}, corrected for the edges.`, py: `lm.spatial.pair_functions(a, ${q(S.group)}${p.radius ? `, radius=${p.radius}` : ''})` }; } },
  { id: 'activity', title: 'Pathway and factor activity', text: 'Scores each cell from the genes that a pathway or transcription factor controls (decoupler with PROGENy or CollecTRI).', uses: 'group', params: [menu('kind', 'Score', () => [{ value: 'progeny', label: 'Pathways (PROGENy)' }, { value: 'collectri', label: 'Transcription factors (CollecTRI)' }], () => 'progeny'), menu('organism', 'Species', () => ['Human', 'Mouse'], () => (/mouse/i.test(species()) ? 'Mouse' : 'Human')), { key: 'always', label: 'Always show (optional)', text: '', hint: 'e.g. STAT1, PAX5' }],
    async run(p, tick) { const path = p.kind === 'progeny', org = p.organism.toLowerCase(), r = await call('activity', { ...complete(), kind: p.kind, url: own(`activity-${org}.json`), always: p.always.split(/[,;\s]+/).filter(Boolean) }, { tick }); merge(r); setColor({ kind: 'number', name: `${Object.keys(r.numbers).includes(`${r.best} activity`) ? r.best : r.matrix.cols[0]} activity` }); emit('sets', 'tables'); ensureView('matrix', { name: r.matrix.name, ...(r.matrix.cols.length > 20 ? { w: 8 } : {}) }); ensureView('table', { name: r.table.name }); const few = r.genes < 2000; return { r, text: `${r.sources} of ${r.of} ${path ? 'pathways' : 'factors'} scored from ${r.genes.toLocaleString('en-GB')} genes. Color the cells by any of the ${r.matrix.cols.length} shown.${few ? ' This panel holds few target genes, so treat the scores as a guide.' : ''}`, py: `lm.activity.activity(a, ${q(p.kind)}, organism=${q(org)})` }; } },
  { id: 'signal', title: 'Cell signaling', text: 'Ligand and receptor pairs between neighbors.', when: () => S.data.pos, after: 'graph', uses: 'group', params: [menu('list', 'Pairs', () => [{ value: 'short', label: 'Short list, 40 pairs' }, { value: 'long', label: 'connectomeDB2020, 2,264 pairs' }], () => 'short'), num('permutations', 'Permutations', 1000, 100, 10000, 100)],
    async run(p, tick) { const long = p.list === 'long', r = await call('signaling', { ...complete(), permutations: p.permutations, ...(long ? { list: own('ligand-receptor.json'), share: 0.1 } : {}) }, { tick }); merge(r); emit('tables'); ensureView('table', { name: 'Cell signaling' }); return { r, text: `${r.pairs} pairs tested${long ? ` of ${r.found} in this dataset (each gene in at least 10% of its group)` : ''}, ${r.low} results with q < 0.05.`, py: `lm.spatial.signaling(a, ${q(S.group)}, ${long ? 'pairs="connectomedb2020", share=0.1, ' : ''}permutations=${p.permutations})` }; } },
  { id: 'distance', title: 'Distance to a group', text: 'How far each cell is from the highlighted group.', when: () => S.data.pos, uses: 'group', params: [], async run() { if (!S.pick) throw Error('Click a group in “Cell groups” first.'); const { set, i } = S.pick, label = S.data.sets[set].labels[i], r = await call('distance', { codes: S.data.sets[set].codes, group: i, label }); merge(r); S.pick = null; select(null); setColor({ kind: 'number', name: `Distance to ${label}` }); emit('sets'); return { r, text: `Negative inside ${label}, positive outside.`, py: `lm.spatial.distance_to(a, ${q(set)}, ${q(label)})` }; } },
  { id: 'surface', title: '3D surface', text: 'A surface around the dense parts of the highlighted group.', when: () => KINDS.tissue3d.needs(), params: [], async run() { if (!S.pick) throw Error('Click a group in “Cell groups” first.'); const { set, i } = S.pick, label = S.data.sets[set].labels[i], r = await call('surface', { codes: S.data.sets[set].codes, group: i }); S.surfaces[label] = { tri: r.triangles, color: colorOf(set, i) }; S.pick = null; select(null); ensureView('tissue3d'); emit('shapes'); return { r, text: `Surface of ${label}: ${(r.triangles.length / 9).toLocaleString('en-GB')} triangles.`, py: `lm.volume.surface(lm.volume.density(a.obsm["spatial3d"][a.obs[${q(set)}] == ${q(label)}]), level)`, next: ['Remove surfaces', async () => { S.surfaces = {}; emit('shapes'); }] }; } },
  { id: 'coex', title: 'Co-expression in space', text: 'Lee’s L between the top genes of the current list.', when: () => S.data.pos, after: 'graph', params: [num('top', 'Genes', 20, 4, 60)], async run(p) { const t = S.tables['Spatial genes'], g = t ? t.rows.slice(0, p.top).map((r) => r[0]) : [...new Set([...S.markers, ...S.genes])].slice(0, p.top); if (g.length < 2) throw Error('Run “Spatial genes” or “Marker genes” first.'); const r = await call('coexpression', { genes: g }); merge(r); emit('tables'); ensureView('matrix', { name: 'Spatial co-expression' }); return { r, text: `${g.length} genes compared.`, py: `lm.spatial.coexpression(a, ${q(g)})` }; } },
  { id: 'typist', title: 'Name cells with CellTypist', text: 'Apply a CellTypist model to every cell. In Python, lm.typist.pack("model.pkl", "model.json") makes the file.', params: [{ key: 'file', label: 'Model file (.json)', file: true, accept: '.json' }, menu('by', 'Decide', () => [{ value: 'cell', label: 'For each cell' }, ...(S.group ? [{ value: 'group', label: `Majority in each group of ${S.group}` }] : [])], () => 'cell'), { key: 'least', label: 'Lowest probability', value: 0.5, lo: 0, hi: 1, step: 0.05 }],
    async run(p, tick) { if (!p.file) throw Error('Choose a model file first.'); const r = await call('celltypist', { file: p.file, least: p.least, ...(p.by === 'group' ? complete() : {}) }, { tick }); merge(r); setColor({ kind: 'set', name: 'CellTypist' }); emit('sets'); return { r, text: `${r.types} cell types from ${r.shared.toLocaleString('en-GB')} of the ${r.of.toLocaleString('en-GB')} genes of the model. Model: ${r.source}.${r.shared < 0.5 * r.of ? ' More than half of its genes are missing here, so check the names against marker genes.' : ''}`, py: `lm.typist.celltypist(a, ${q(p.file.name)}, least=${p.least}${p.by === 'group' ? `, vote=${q(S.group)}` : ''})` }; } },
  { id: 'results', title: 'Add results from other packages', text: 'Show what BANKSY, CellCharter, SpaGCN, GraphST, cell2location, scANVI, CellTypist or any other package found, on the same cells. Use an .h5ad file, or a table with the cell names in the first column.', params: [{ key: 'file', label: 'Result file', file: true, accept: '.h5ad,.lum,.csv,.tsv,.txt,.gz' }],
    async run(p, tick) { if (!p.file) throw Error('Choose a file with results first.'); const r = await call('results', { file: p.file }, { tick }), sets = Object.keys(r.sets), numbers = Object.keys(r.numbers); merge(r); S.data.origin = { ...S.data.origin, ...r.origin }; const known = [...new Set(Object.values(r.origin))]; if (sets.length) setColor({ kind: 'set', name: sets.find((k) => r.origin[k]) || sets[0] }); else if (numbers.length) setColor({ kind: 'number', name: numbers[0] }); emit('sets', 'embeddings'); return { r, text: `Added ${sets.length} groupings, ${numbers.length} measurements and ${Object.keys(r.embeddings).length} layouts for ${r.found.toLocaleString('en-GB')} of ${r.of.toLocaleString('en-GB')} ${things()}${r.how === "name" ? ", matched by name" : ". There were no cell names to compare, so the rows were matched by their order: check that both files have the same one"}.${known.length ? ` The names look like ${known.join(', ')}.` : ''} Use “Compare two groupings” to see how far they agree with Lumen.`, py: `lm.packages.add_results(a, ${q(p.file.name)})` }; } },
  { id: 'between', title: 'Group against group', text: 'Genes that differ between two groups of cells.', uses: 'group', params: [menu('a', 'Group', () => labelsOf(S.group), () => String(S.pick?.set === S.group ? S.pick.i : 0)), menu('b', 'against', () => labelsOf(S.group), () => '1')],
    async run(p) { if (p.a === p.b) throw Error('Choose two different groups.'); const s = S.data.sets[S.group], r = await call('between', { codes: s.codes, a: +p.a, b: +p.b, names: [s.labels[+p.a], s.labels[+p.b]] }); merge(r); S.last = r.table.name; emit('tables'); ensureView('volcano', { name: r.table.name }, true); ensureView('table', { name: r.table.name }, true); return { r, text: `${r.table.rows.filter((x) => x[5] < 0.05 && Math.abs(x[2]) >= 0.5).length} genes differ (q < 0.05, at least 1.4-fold).`, py: `lm.samples.between(a, ${q(S.group)}, ${q(s.labels[+p.a])}, ${q(s.labels[+p.b])})` }; } },
  { id: 'bulk', title: 'Expression between conditions', text: 'Counts summed per sample, so that samples and not cells are the replicates.', when: () => S.data.values === 'counts' && Object.keys(S.data.sets).length, params: [...conditions, menu('within', 'Cells', () => [{ value: '', label: 'All cells' }, ...(S.group ? labelsOf(S.group).map((o) => ({ value: `${S.group}|${o.value}`, label: o.label })) : []), ...(S.sel ? [{ value: 'selection', label: 'Selected cells' }] : [])], () => '')],
    async run(p) { const c = contrast(p); let within = null, label = ''; if (p.within === 'selection') { within = S.sel; label = 'selected cells'; } else if (p.within) { const [g, i] = p.within.split('|'), s = S.data.sets[g]; within = Uint8Array.from(s.codes, (v) => +(v === +i)); label = s.labels[+i]; } const r = await call('pseudobulk', { ...c, within, label }); merge(r); S.last = r.table.name; emit('tables'); ensureView('volcano', { name: r.table.name }, true); ensureView('samples'); ensureView('table', { name: r.table.name }, true); return { r, text: `${r.table.rows.filter((x) => x[5] < 0.05).length} of ${r.table.rows.length} genes with q < 0.05, from ${r.samples} samples.`, py: `lm.samples.pseudobulk(a, ${bulkPy(p, c.names)}${label ? `, cells=${q(label)}` : ''})` }; } },
  { id: 'inter', title: 'Change in two places', text: 'Does the change between conditions differ between two regions or cell groups of the same samples?', when: () => S.data.values === 'counts' && Object.keys(S.data.sets).length > 2, params: [...conditions.slice(0, 4), menu('part', 'Places or groups', sets(), () => S.example?.parts?.[0] || S.group), menu('p', 'First', (p) => labelsOf(p.part), () => '0'), menu('r', 'Second', (p) => labelsOf(p.part), () => '1'), menu('of', 'Cells', sets('All cells'), () => S.example?.within?.[0] || ''), menu('label', 'Only', (p) => (p.of ? labelsOf(p.of) : [{ value: '', label: 'All cells' }]), () => labelsOf(S.example?.within?.[0]).find((o) => o.label === S.example?.within?.[1])?.value ?? '0')],
    async run(p) { const c = contrast(p), s = S.data.sets[p.part], w = p.of ? S.data.sets[p.of] : null; if (!s) throw Error('Choose the grouping that holds the two places.'); if (p.p === p.r) throw Error('Choose two different places or groups.'); const part = Int32Array.from(s.codes, (v, i) => (w && w.codes[i] !== +p.label ? -1 : v === +p.p ? 0 : v === +p.r ? 1 : -1)), parts = [s.labels[+p.p], s.labels[+p.r]], label = w ? w.labels[+p.label] : ''; const r = await call('interaction', { sample: c.sample, k: c.k, group: c.group, names: c.names, part, parts, label }); merge(r); S.last = r.table.name; emit('tables'); ensureView('volcano', { name: r.table.name }, true); ensureView('table', { name: r.table.name }, true); return { r, text: `The change differs for ${r.table.rows.filter((x) => x[6] < 0.05).length} of ${r.table.rows.length} genes (q < 0.05), from ${r.samples} samples.`, py: `lm.samples.interaction(a, ${bulkPy({ ...p, block: '' }, c.names)}, part=${q(p.part)}, parts=(${q(parts[0])}, ${q(parts[1])})${label ? `, cells=${q(label)}, group=${q(p.of)}` : ''})` }; } },
  { id: 'shares', title: 'Cell groups between conditions', text: 'Which cell groups become more or less common.', when: () => Object.keys(S.data.sets).length > 1, uses: 'group', params: conditions,
    async run(p) { const c = contrast(p); if ([p.sample, p.condition].includes(S.group)) throw Error('Color the cells by a cell grouping first, such as clusters or cell types.'); const r = await call('shares', { ...c, ...complete() }); merge(r); emit('tables'); ensureView('samples'); ensureView('table', { name: 'Cell shares' }, true); return { r, text: `${r.table.rows.filter((x) => x[5] < 0.05).length} of ${r.table.rows.length} groups change (q < 0.05).`, py: `lm.samples.shares(a, ${q(S.group)}, ${bulkPy(p, c.names)})` }; } },
  { id: 'map', title: 'Map of samples', text: 'Which samples resemble each other.', when: () => S.data.values === 'counts' && Object.keys(S.data.sets).length, params: conditions.slice(0, 2),
    async run(p) { const s = S.data.sets[p.sample]; if (!s) throw Error('Choose the grouping that holds the samples.'); S.design = { ...S.design, sample: p.sample, condition: p.condition }; const r = await call('sampleMap', { sample: s.codes, k: s.labels.length }); S.sampleMap = r.map; merge({ matrix: { name: 'Sample correlation', rows: r.use.map((i) => s.labels[i]), cols: r.use.map((i) => s.labels[i]), v: r.v, unit: 'Pearson r', low: Math.min(...r.v) } }); emit('samplemap', 'tables', 'design'); ensureView('samplemap'); return { r, text: `${r.use.length} samples.`, py: `lm.samples.sample_map(a, ${q(p.sample)})` }; } },
  { id: 'sets', title: 'Gene sets', text: 'Pathways behind the last differential result.', params: [menu('with', 'Gene sets', () => ['Hallmark (MSigDB)', 'My own list'], () => 'Hallmark (MSigDB)'), { key: 'text', label: 'Own sets: one per line, “Name: GENE1, GENE2”, or GMT', area: () => S.mySets || '', follows: 'with' }],
    async run(p) { const t = S.tables[S.last]; if (!t) throw Error('Run “Group against group” or “Expression between conditions” first.'); let sets; if (p.with === 'My own list') { S.mySets = p.text; sets = parseLists(p.text); } else sets = (await (await fetch(own(`${HALLMARK[species()] || HALLMARK.Human}.json`))).json()).sets; const c = t.cols.includes('z') ? t.cols.indexOf('z') : t.cols.indexOf('t'), rows = t.rows.filter((r) => Number.isFinite(r[c])), r = await call('geneSets', { genes: rows.map((x) => x[0]), stat: rows.map((x) => x[c]), sets, title: t.title }); merge(r); emit('tables'); ensureView('table', { name: 'Gene sets' }, true); const few = S.data.genes.length < 2000; return { r, text: `${r.table.rows.filter((x) => x[5] < 0.05).length} of ${r.table.rows.length} sets with q < 0.05.${few ? ' This panel covers only part of each set.' : ''}`, py: `lm.samples.gene_sets(result, sets)` }; } },
];
const SECTIONS = [['Cells', ['qc', 'cells', 'sub', 'agree']], ['Names', ['markers', 'annotate', 'name', 'refer', 'typist', 'results']], ['Tissue', ['graph', 'svg', 'hot', 'field', 'near', 'niche', 'domains', 'novae', 'pairs', 'activity', 'signal', 'distance', 'surface', 'coex']], ['Differences', ['between', 'bulk', 'inter', 'shares', 'map', 'sets']]];
let busy = false, quietly = false;
async function run(step) {
  const card = document.querySelector(`[data-step="${step.id}"]`), out = card?.querySelector('.out'), p = {};
  for (const d of step.params) { const i = card?.querySelector(`[name="${d.key}"]`), v = i && !(d.from && !i.options.length) ? i.value : d.value; p[d.key] = d.text !== undefined ? (v ?? d.text) : d.from || d.area ? v ?? (d.pick ? d.pick() : d.area({})) : d.file ? i?.files[0] : d.options ? (typeof d.value === 'number' ? +v : v) : d.number ? (v === '' ? '' : +v) : +v; }
  if (step.id === 'graph' && S.data.technology === 'Visium' && !card?.dataset.touched) p.method = 'hex';
  if (step.after) await ensure(step.after);
  say(`${step.title} …`, { done: 0 });
  const t = performance.now(), r = await step.run(p, (x) => say(x.text, { done: x.done }));
  const ms = performance.now() - t;
  if (!r.wait) { S.done[step.id] = 1; S.log.push(...[r.py].flat()); }
  const time = ms < 1000 ? `${Math.max(1, Math.round(ms))} ms` : `${(ms / 1000).toFixed(1)} s`;
  say(r.wait ? `${step.title} needs your answer.` : `${step.title}: done in ${time}.`);
  put(out, el('p', {}, r.text, ' ', r.wait ? null : el('span', { class: 'quiet' }, time)), r.next ? el('button', { type: 'button', class: 'second small', onclick: (e) => guard(r.next[1], e.currentTarget) }, r.next[0]) : '');
  return r;
}
async function guard(fn) {
  if (busy) return say('Another step is still running.');
  busy = true; document.body.classList.add('busy');
  try { await fn(); } catch (e) { say(e.message, { error: true }); } finally { busy = quietly = false; document.body.classList.remove('busy'); }
}
/** The dataset changed shape (cells were removed): keep the layout, drop old results. */
function replace(d) { const { example, done } = S, views = S.views.map((v) => ({ type: v.spec.type, w: v.spec.w, h: v.spec.h, color: v.spec.color })); begin(Object.assign(d, { title: d.title }), { ...example, views }); S.log.splice(0, 99, ...S.log); S.done = { qc: done.qc }; }

function steps() {
  const field = (d) => d.area ? el('label', { class: 'tall' }, d.label, el('textarea', { name: d.key, rows: 5, spellcheck: false })) : d.file ? el('label', { class: 'tall' }, d.label, el('input', { type: 'file', name: d.key, accept: d.accept || '.h5ad,.lum' })) : el('label', {}, d.label, d.from ? el('select', { name: d.key }) : d.options ? el('select', { name: d.key }, options(d.options, d.value)) : d.text !== undefined ? el('input', { name: d.key, type: 'text', value: d.text, placeholder: d.hint || '', spellcheck: false }) : el('input', { name: d.key, type: 'number', value: String(d.value), min: d.lo, max: d.hi, step: d.number ? 'any' : String(d.step) }));
  /** Refill the menus of a card. Keep what is chosen while it still exists. */
  const refill = (card, s, changed) => {
    const now = {};
    for (const d of s.params) {
      const i = card.querySelector(`[name="${d.key}"]`);
      if (d.from) { const list = d.from(now), keys = list.map((o) => String(o.value ?? o)), keep = card.dataset.touched && keys.includes(i.value) ? i.value : keys.includes(String(d.pick?.())) ? String(d.pick()) : keys.includes(i.value) ? i.value : keys[0]; put(i, options(list, keep)); i.value = keep ?? ''; }
      if (d.area && (!i.value || changed === d.follows)) i.value = d.area(now);
      now[d.key] = i.value;
    }
  };
  const card = (s) => { const c = el('details', { 'data-step': s.id, ontoggle: (e) => e.currentTarget.open && refill(c, s) }, el('summary', {}, el('span', {}, s.title)), el('p', {}, s.text, ' ', el('a', { href: `#help/f-${s.id}` }, 'How it works')), s.params.length ? el('div', { class: 'params', onchange: (e) => { c.dataset.touched = 1; if (s.params.some((d) => d.from)) refill(c, s, e.target.name); } }, s.params.map(field)) : null, el('button', { type: 'button', class: 'main small', onclick: () => guard(() => run(s)) }, 'Run'), el('div', { class: 'out' })); cards.push([c, s]); return c; };
  const cards = [], can = (id) => { const s = STEPS.find((x) => x.id === id); return s && (!s.when || s.when()) ? s : null; };
  const list = SECTIONS.map(([title, ids]) => { const has = ids.map(can).filter(Boolean); return has.length ? [el('h3', {}, title), has.map(card)] : null; });
  steps.off?.();
  steps.off = on((w) => { if (['sets', 'group', 'select', 'design', 'data'].some((k) => w.has(k))) for (const [c, s] of cards) if (c.open) refill(c, s); });
  const order = ['cells', 'markers', 'graph', 'svg', 'near', 'pairs', 'signal', 'niche'];
  return el('aside', { class: 'steps', id: 'steps' }, el('div', { class: 'head' }, el('h2', {}, 'Analysis'), button('x', 'Close', () => document.body.classList.remove('drawer'), { class: 'tool only-phone' })),
    el('button', { type: 'button', class: 'main wide', onclick: () => guard(async () => { const t = performance.now(); let k = 0; quietly = true; for (const id of order) { const s = STEPS.find((x) => x.id === id); if (s.when && !s.when()) continue; try { await run(s); k++; } catch (e) { if (id !== 'signal') throw e; } } say(`${k} steps finished in ${((performance.now() - t) / 1000).toFixed(1)} s on your device.`, { hold: true }); quietly = false; grid?.scrollTo({ top: 0 }); }) }, 'Run the full analysis'), list,
    el('button', { type: 'button', class: 'plain', onclick: (e) => script(e.currentTarget) }, icon('file-text'), 'Python script of this session'));
}
function script(at) {
  const text = S.log.join('\n') + '\n';
  popover(at, el('p', {}, 'The same steps in the Lumen Python package:'), el('pre', {}, text), el('button', { type: 'button', class: 'second small', onclick: () => navigator.clipboard?.writeText(text).then(() => say('Copied.'), () => say('The browser refused. Select the text and copy it.')) }, 'Copy'), el('button', { type: 'button', class: 'second small', onclick: () => save('lumen_analysis.py', text) }, 'Save'));
}

// ------------------------------------------------------------------ the workspace grid

let grid;
function build() {
  grid = el('div', { class: 'grid' });
  const w = el('div', { class: 'workspace' }, steps(), el('div', { class: 'stage' }, toolbar(), grid));
  for (const v of S.views) mount(v);
  return w;
}
const colorChoice = (c) => (c ? `${c.kind}|${c.name}` : '');
const parse = (v) => { const i = v.indexOf('|'); return i < 0 ? null : { kind: v.slice(0, i), name: v.slice(i + 1) }; };
const colorOptions = (extra, now) => { const { data } = S; return options([...extra, { label: 'Groups', items: Object.keys(data.sets).map((n) => ({ value: `set|${n}`, label: n })) }, { label: 'Measurements', items: Object.keys(data.numbers).map((n) => ({ value: `number|${n}`, label: n })) }, { label: 'Genes', items: [...new Set([...(now?.kind === 'gene' ? [now.name] : []), ...S.genes, ...(S.tables['Spatial genes']?.rows.slice(0, 12).map((r) => r[0]) || [])])].map((n) => ({ value: `gene|${n}`, label: n })) }].filter((g) => !g.items || g.items.length), colorChoice(now)); };
function toolbar() {
  const bar = el('div', { class: 'bar' });
  const fill = () => {
    put(bar, el('button', { type: 'button', class: 'second small only-phone', onclick: () => document.body.classList.add('drawer') }, 'Analysis'), el('b', { class: 'name' }, S.data.title),
      el('label', {}, 'Color', el('select', { onchange: (e) => setColor(parse(e.target.value)) }, colorOptions([], S.color))),
      S.sel ? el('span', { class: 'chosen' }, `${S.selected.toLocaleString('en-GB')} selected`, el('button', { type: 'button', class: 'second small', onclick: () => guard(compare) }, 'Compare with the rest'), el('button', { type: 'button', class: 'second small', onclick: (e) => keep(e.currentTarget) }, 'Save as group'), el('button', { type: 'button', class: 'plain', onclick: () => { S.pick = null; select(null); } }, 'Clear')) : null,
      el('button', { type: 'button', class: 'plain push', onclick: (e) => popover(e.currentTarget, el('div', { class: 'menu' }, Object.entries(KINDS).filter(([, k]) => !k.needs || k.needs()).map(([type, k]) => el('button', { type: 'button', onclick: () => { add({ type, w: 4, h: 5 }); } }, k.label)))) }, icon('plus'), 'Add view'),
      el('button', { type: 'button', class: 'plain not-phone', onclick: () => save(`${S.data.title} views.json`, JSON.stringify({ version: 1, dataset: S.data.title, color: S.color, group: S.group, views: S.views.map((v) => v.spec) }, null, 1), 'application/json') }, icon('download'), 'Save layout'));
  };
  fill();
  toolbar.off?.();
  toolbar.off = on((w) => { if (['color', 'select', 'sets', 'group', 'tables', 'data'].some((k) => w.has(k))) fill(); });
  return bar;
}
async function compare() { const name = `Selection, ${S.selected.toLocaleString('en-GB')} ${things()}`; merge(await call('compare', { codes: Int32Array.from(S.sel, (v) => 1 - v), name })); emit('tables'); ensureView('table', { name }, true); say('Compared with all other cells. See the results table.'); }
/** Save the selection under a name. A name that exists already gets these cells too. */
function keep(at) {
  const old = S.data.sets['My groups'], name = el('input', { value: `Region ${(old?.labels.length || 0) + 1}`, 'aria-label': 'Name of the group', list: 'mine' });
  const done = (e) => {
    e?.preventDefault();
    const s = S.data.sets['My groups'] || { labels: [], codes: new Int32Array(S.data.n) }, n = s.labels.length, t = name.value.trim() || `Region ${n + 1}`, at = s.labels.indexOf(t), labels = at < 0 ? [...s.labels, t] : s.labels, k = at < 0 ? n : at;
    S.data.sets['My groups'] = { labels, codes: s.codes.map((c, i) => (S.sel[i] ? k : c >= n ? labels.length : c)) };
    document.querySelector('.popover')?.remove();
    S.pick = null; select(null); setColor({ kind: 'set', name: 'My groups' }); emit('sets');
  };
  popover(at, el('form', { class: 'name-group', onsubmit: done }, el('label', {}, 'Name of this group', name), el('datalist', { id: 'mine' }, (old?.labels || []).map((l) => el('option', { value: l }))), el('button', { type: 'submit', class: 'main small' }, 'Save')));
  name.select();
}
function add(spec, first) { const v = { spec }; first ? S.views.unshift(v) : S.views.push(v); if (grid) { mount(v, first); measure(); if (!quietly) v.node.scrollIntoView({ block: 'nearest' }); } return v; }
/** Show a kind of view: reuse one that is open, or add it. */
function ensureView(type, more = {}) {
  const v = S.views.find((x) => x.spec.type === type);
  if (v) { Object.assign(v.view ? v.view.spec : v.spec, more); if (v.view && more.name) v.view.build(); if (type === 'embedding' && v.view && !v.view.scene) { remount(v); } emit('titles'); return v; }
  return add({ type, w: 4, h: 5, ...more });
}
function remount(v) { const old = v.node; v.view?.free(); mount(v); old.replaceWith(v.node); measure(); }
function mount(v, first) {
  const k = KINDS[v.spec.type], ready = !k.needs || k.needs();
  let fault = null, view = null;
  if (ready) try { view = k.make(v.spec); } catch (e) { if (!e.drawing) throw e; fault = e.message; }
  v.view = view || (fault ? { spec: v.spec, body: el('div', { class: 'body' }, el('div', { class: 'empty' }, el('p', {}, fault))), title: () => k.label, tools: [], free() {}, on() {}, resize() {} } : { spec: v.spec, body: el('div', { class: 'body' }, el('div', { class: 'empty' }, el('p', {}, v.spec.type === 'embedding' ? 'No layout yet. “Clusters and layout” computes one from the expression.' : 'This view needs coordinates.'), v.spec.type === 'embedding' ? el('button', { type: 'button', class: 'main small', onclick: () => guard(() => run(STEPS.find((s) => s.id === 'cells'))) }, 'Compute it') : null)), tools: [], on() {}, resize() {}, free() {}, title: () => k.label });
  v.spec = v.view.spec;
  const title = el('h3', {}, v.view.title()), size = () => { v.node.style.setProperty('--w', v.spec.w); v.node.style.setProperty('--h', v.spec.h); };
  const pin = v.view.scene ? el('select', { class: 'pin', title: 'Color of this view', 'aria-label': 'Color of this view', onchange: (e) => { v.view.spec.color = parse(e.target.value); emit('titles'); v.view.recolor(); } }) : null;
  v.head = () => { title.textContent = v.view.title(); put(pin, ...colorOptions([{ value: '', label: 'Linked color' }], v.view.spec.color)); };
  const head = el('header', {}, title, pin, el('div', { class: 'tools' }, v.view.tools, v.view.figure || v.view.redo ? button('download', 'Save as figure', (e) => exportFigure(v.view, e.currentTarget, say)) : null, button('maximize', 'Enlarge', () => { v.node.classList.toggle('full'); document.body.classList.toggle('has-full', v.node.classList.contains('full')); measure(); }), button('x', 'Close this view', () => { v.view.free(); v.node.remove(); S.views.splice(S.views.indexOf(v), 1); document.body.classList.remove('has-full'); })));
  const corner = el('div', { class: 'corner', title: 'Drag to resize' });
  v.node = el('section', { class: `view ${v.spec.type}` }, head, v.view.body, corner);
  size(); v.head();
  corner.addEventListener('pointerdown', (e) => {
    e.preventDefault(); corner.setPointerCapture(e.pointerId);
    const r = grid.getBoundingClientRect(), b = v.node.getBoundingClientRect(), cw = r.width / 12, rh = parseFloat(getComputedStyle(grid).gridAutoRows) + 8;
    const move = (m) => { v.spec.w = Math.max(2, Math.min(12, Math.round((m.clientX - b.left) / cw))); v.spec.h = Math.max(3, Math.round((m.clientY - b.top) / rh)); size(); measure(); };
    corner.addEventListener('pointermove', move); corner.addEventListener('pointerup', () => corner.removeEventListener('pointermove', move), { once: true });
  });
  title.addEventListener('pointerdown', (e) => {
    if (phone() || e.button) return;
    title.setPointerCapture(e.pointerId); v.node.classList.add('moving');
    const move = (m) => { const at = S.views.find((o) => { const r = o.node.getBoundingClientRect(); return o !== v && m.clientX > r.left && m.clientX < r.right && m.clientY > r.top && m.clientY < r.bottom; }); if (!at || at === move.last) return; move.last = at; const i = S.views.indexOf(v), j = S.views.indexOf(at); S.views.splice(i, 1); S.views.splice(j, 0, v); i < j ? at.node.after(v.node) : at.node.before(v.node); };
    title.addEventListener('pointermove', move);
    title.addEventListener('pointerup', () => { title.removeEventListener('pointermove', move); v.node.classList.remove('moving'); measure(); }, { once: true });
  });
  first ? grid.prepend(v.node) : grid.append(v.node);
  watch.observe(v.view.body);
}
const watch = new ResizeObserver((list) => { for (const e of list) S.views.find((v) => v.view?.body === e.target)?.view.resize(); });
const measure = () => { for (const v of S.views) if (v.node?.isConnected) v.view.resize(); };
on((w) => { for (const v of S.views) { v.view?.on(w); if (['titles', 'color', 'sets', 'tables', 'data'].some((k) => w.has(k))) v.head?.(); } });

// ------------------------------------------------------------------ start

document.body.append(status);
await loadIcons();
S.dark = !!store.get('lumen-dark');
document.documentElement.dataset.theme = S.dark ? 'dark' : 'light';
try { await start(new URLSearchParams(location.search).get('draw')); } catch (e) { say(e.message, { error: true }); }
notice();
addEventListener('hashchange', show);
addEventListener('dragover', (e) => e.preventDefault());
addEventListener('drop', (e) => { e.preventDefault(); if (e.dataTransfer.files.length) openFiles([...e.dataTransfer.files]); });
show();
addEventListener('lumen-gpu-lost', () => say('The graphics device was reset. Reload the page to go on.', { error: true }));
// For checks and for driving the page from a script.
/** Replay a worked example: open the data, then run each step with its settings, as a person would. */
async function play(p, each) {
  const e = EXAMPLES.find((x) => x.id === p.example);
  if (!(await openExample(e))) return false;
  go('workspace');
  await new Promise((ok) => setTimeout(ok, 50));
  for (const [what, a, b] of p.steps) {
    const step = STEPS.find((s) => s.id === what);
    if (step) {
      const c = document.querySelector(`[data-step="${what}"]`); c.open = true; await new Promise((ok) => setTimeout(ok, 0));
      for (const [k, v] of Object.entries(a || {})) { const i = c.querySelector(`[name="${k}"]`), o = i.options && [...i.options].find((x) => x.label === v || x.value === String(v)); i.value = o ? o.value : v; i.dispatchEvent(new Event('change', { bubbles: true })); }
      document.body.classList.add('busy');
      try { await run(step); } finally { document.body.classList.remove('busy'); }
    } else if (what === 'gene') setColor({ kind: 'gene', name: a });
    else if (what === 'set' || what === 'number') setColor({ kind: what, name: a });
    else if (what === 'group') { const k = S.data.sets[a].labels.indexOf(b); if (S.group !== a) setColor({ kind: 'set', name: a }); selectGroup(a, k); }
    else if (what === 'all') { S.pick = null; select(null); }
    else if (what === 'view') ensureView(a, b);
    await each?.(what);
  }
  say('The example is ready. Change any setting and run a step again.');
  grid?.scrollTo({ top: 0 });
  return true;
}
window.lumen = { S, call, play: (p, each) => play(p, each), steps: () => STEPS.map((s) => ({ id: s.id, title: s.title, text: s.text, section: SECTIONS.find(([, l]) => l.includes(s.id))?.[0], params: s.params.map((d) => ({ key: d.key, label: d.label, value: d.options?.find((o) => o.value === d.value)?.label ?? d.value ?? d.text, options: d.options?.map((o) => o.label ?? o), file: !!d.file, lo: d.lo, hi: d.hi })) })), run: (id) => run(STEPS.find((s) => s.id === id)), open: (id) => openExample(EXAMPLES.find((e) => e.id === id)), openFiles, setColor, select, selectGroup, ensureView, adapter: () => `${backend} ${adapterName}` };
