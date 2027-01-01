// Keeps a copy of the program, never of data, so that Lumen opens and works without a network.
// Written by docs/guide/build.py: the list holds every file of the program. Examples are left out because of their size.
const FILES = [
'app/activity.js',
'app/app.js',
'app/content.js',
'app/core.js',
'app/dom.js',
'app/figure.js',
'app/gpu.js',
'app/guide.js',
'app/io.js',
'app/markers.js',
'app/models.js',
'app/offline.js',
'app/pool.js',
'app/results.js',
'app/samples.js',
'app/simulate.js',
'app/speed.js',
'app/speed/plain.js',
'app/speed/worker.js',
'app/state.js',
'app/style.css',
'app/typist.js',
'app/views.js',
'app/worker.js',
'assets/Inter-LICENSE.txt',
'assets/Lucide-LICENSE.txt',
'assets/icons.json',
'assets/inter.woff2',
'assets/lumen.svg',
'vendor/file_handlers.js',
'vendor/h5wasm-LICENSE.txt',
'vendor/hdf5_hl.js',
'vendor/hdf5_util.js',
'data/activity-human.json',
'data/activity-mouse.json',
'data/hallmark-human.json',
'data/hallmark-mouse.json',
'data/ligand-receptor.json',
'data/ref-mouse-brain.json',
'data/regions.json',
'data/speed.json',
'guide/guide.json',
'guide/pages.json',
'index.html',
'lumen.wasm',
'kernels.json'
];
const KEEP = 'lumen-program', own = new Set(['./', ...FILES].map((f) => new URL(f, self.registration.scope).href));
self.addEventListener('install', (e) => e.waitUntil(caches.open(KEEP).then((c) => c.addAll(['./', ...FILES])).then(() => self.skipWaiting())));
self.addEventListener('activate', (e) => e.waitUntil(self.clients.claim()));
// The network comes first, so a new version is used at once. The copy answers only when the network does not.
self.addEventListener('fetch', (e) => {
  const key = e.request.url.split(/[?#]/)[0];
  if (e.request.method !== 'GET' || !own.has(key)) return;
  e.respondWith(fetch(e.request).then((r) => { if (r.ok) { const copy = r.clone(); e.waitUntil(caches.open(KEEP).then((c) => c.put(key, copy))); } return r; }, async () => (await caches.match(key)) || Response.error()));
});
