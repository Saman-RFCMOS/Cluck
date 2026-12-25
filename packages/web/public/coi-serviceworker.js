// Minimal, auditable COOP/COEP service worker for GitHub Pages SharedArrayBuffer support.
if (typeof window === "undefined") {
  self.addEventListener("install", () => self.skipWaiting());
  self.addEventListener("activate", (e) => e.waitUntil(self.clients.claim()));

  self.addEventListener("fetch", (e) => {
    const req = e.request;
    if (req.cache === "only-if-cached" && req.mode !== "same-origin") return;

    e.respondWith(
      fetch(req)
        .then((res) => {
          if (res.status === 0) return res;
          const headers = new Headers(res.headers);
          headers.set("Cross-Origin-Embedder-Policy", "require-corp");
          headers.set("Cross-Origin-Opener-Policy", "same-origin");
          return new Response(res.body, {
            status: res.status,
            statusText: res.statusText,
            headers,
          });
        })
        .catch((err) => {
          console.error("[Cluck COI SW]", err);
          return new Response(null, { status: 502 });
        })
    );
  });
} else {
  (() => {
    if (window.crossOriginIsolated) return;
    if (!("serviceWorker" in navigator)) return;

    navigator.serviceWorker
      .register(new URL("./coi-serviceworker.js", window.location.href))
      .then((reg) => {
        const reloadOnce = () => {
          if (!sessionStorage.getItem("cluck_coi_reloaded")) {
            sessionStorage.setItem("cluck_coi_reloaded", "1");
            window.location.reload();
          }
        };
        if (reg.active && !navigator.serviceWorker.controller) {
          reloadOnce();
        } else if (reg.installing) {
          reg.installing.addEventListener("statechange", (ev) => {
            if (ev.target.state === "activated") reloadOnce();
          });
        }
      })
      .catch((err) => console.warn("[Cluck COI SW] registration failed:", err));
  })();
}
