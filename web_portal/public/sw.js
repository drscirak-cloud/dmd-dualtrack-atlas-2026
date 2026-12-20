const CACHE_NAME = 'dmd-dualtrack-v4-16-pub-r2';
const PRECACHE_URLS = ['./', './index.html', './manifest.webmanifest', './icons/dmd-app-icon.svg'];
const SKIP_CACHE_EXT = /\.(?:bin\.gz|bw|bb|xlsx|pptx|docx|zip)$/i;

self.addEventListener('install', (event) => {
  event.waitUntil(
    caches.open(CACHE_NAME).then((cache) => cache.addAll(PRECACHE_URLS)).then(() => self.skipWaiting())
  );
});

self.addEventListener('activate', (event) => {
  event.waitUntil(
    caches.keys().then((keys) =>
      Promise.all(keys.filter((k) => k !== CACHE_NAME).map((k) => caches.delete(k)))
    ).then(() => self.clients.claim())
  );
});

self.addEventListener('fetch', (event) => {
  if (event.request.method !== 'GET') return;
  const url = new URL(event.request.url);
  if (url.origin !== self.location.origin) return;
  const shouldCache = !SKIP_CACHE_EXT.test(url.pathname);
  event.respondWith(
    fetch(event.request)
      .then((res) => {
        if (shouldCache && res.ok && res.status === 200) {
          const clone = res.clone();
          caches.open(CACHE_NAME).then((cache) => cache.put(event.request, clone));
        }
        return res;
      })
      .catch(() =>
        caches.match(event.request).then((hit) => {
          if (hit) return hit;
          if (event.request.mode === 'navigate') {
            return caches.match('./index.html');
          }
          return Response.error();
        })
      )
  );
});
