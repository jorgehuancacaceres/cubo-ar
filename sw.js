// network first, cached copy when there is no internet
const C='cubo-ar-v1';
self.addEventListener('fetch',e=>{
  if(e.request.method!=='GET'||!e.request.url.startsWith(self.location.origin)) return;
  e.respondWith(fetch(e.request).then(r=>{if(r.status===200){const copy=r.clone(); caches.open(C).then(c=>c.put(e.request,copy));} return r;})
    .catch(()=>caches.match(e.request,{ignoreSearch:true})));
});
