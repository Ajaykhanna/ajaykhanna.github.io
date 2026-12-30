// Year filter for the publication list
(function () {
  const items = [...document.querySelectorAll(".pubs > li")];
  const buttons = [...document.querySelectorAll(".years button")];
  const status = document.getElementById("pub-status");
  buttons.forEach((b) => b.addEventListener("click", () => {
    const y = b.dataset.year;
    buttons.forEach((o) => o.setAttribute("aria-pressed", String(o === b)));
    items.forEach((i) => { i.hidden = y !== "all" && i.dataset.year !== y; });
    status.textContent = items.filter((i) => !i.hidden).length + " publications shown";
  }));
})();

// Molecule viewer: draws a structure on a canvas and turns it when dragged
(function () {
  const COLOR = ["#4a4f63", "#e4e7ef", "#2b45c4", "#d8433b", "#8f86d8"];
  const RADIUS = [0.36, 0.22, 0.38, 0.38, 0.62];
  function sprite(color) {
    const c = document.createElement("canvas"); c.width = c.height = 64;
    const g = c.getContext("2d");
    g.beginPath(); g.arc(32, 32, 31, 0, 7); g.fillStyle = color; g.fill();
    const s = g.createRadialGradient(23, 20, 2, 32, 32, 32);
    s.addColorStop(0, "rgba(255,255,255,.75)"); s.addColorStop(0.35, "rgba(255,255,255,.12)");
    s.addColorStop(0.7, "rgba(0,0,0,0)"); s.addColorStop(1, "rgba(10,12,40,.38)");
    g.fillStyle = s; g.fill();
    return c;
  }
  const SPRITES = COLOR.map(sprite);

  document.querySelectorAll("canvas[data-molecule]").forEach((cv) => {
    const m = window.MOLECULES && window.MOLECULES[cv.dataset.molecule];
    if (!m) return;
    const n = m.e.length, g = cv.getContext("2d");
    let ax = +cv.dataset.tilt, ay = +cv.dataset.turn, queued = false;
    let spanX = 0, spanY = 0;
    for (let i = 0; i < n; i++) {
      spanX = Math.max(spanX, Math.hypot(m.p[3 * i], m.p[3 * i + 2]) / 100);
      spanY = Math.max(spanY, Math.abs(m.p[3 * i + 1]) / 100);
    }
    function draw() {
      queued = false;
      const d = Math.min(window.devicePixelRatio || 1, 2), w = cv.clientWidth, h = cv.clientHeight;
      if (!w) return;
      if (cv.width !== Math.round(w * d)) { cv.width = Math.round(w * d); cv.height = Math.round(h * d); }
      g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, w, h);
      const k = Math.min(w / (2 * spanX + 2), h / (2 * spanY + 5));
      const cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay);
      const P = new Float32Array(3 * n), list = [];
      for (let i = 0; i < n; i++) {
        const x = m.p[3 * i] / 100, y = m.p[3 * i + 1] / 100, z = m.p[3 * i + 2] / 100;
        const x1 = cy * x + sy * z, z1 = -sy * x + cy * z;
        P[3 * i] = w / 2 + k * x1; P[3 * i + 1] = h / 2 - k * (cx * y - sx * z1);
        P[3 * i + 2] = sx * y + cx * z1;
        list.push([P[3 * i + 2], i, -1]);
      }
      for (let b = 0; b < m.b.length; b += 2) {
        const i = m.b[b], j = m.b[b + 1];
        list.push([(P[3 * i + 2] + P[3 * j + 2]) / 2 - 0.05, i, j]);
      }
      list.sort((a, b) => a[0] - b[0]);
      const near = list[list.length - 1][0], far = list[0][0];
      g.lineCap = "round";
      for (const [z, i, j] of list) {
        g.globalAlpha = 0.5 + 0.5 * (z - far) / (near - far || 1);
        if (j < 0) {
          const e = +m.e[i], r = RADIUS[e] * k;
          const fade = g.globalAlpha;
          g.globalAlpha = 1; g.fillStyle = "#fff"; g.beginPath(); g.arc(P[3 * i], P[3 * i + 1], r * 0.95, 0, 7); g.fill();
          g.globalAlpha = fade;
          g.drawImage(SPRITES[e], P[3 * i] - r, P[3 * i + 1] - r, 2 * r, 2 * r);
        } else {
          g.strokeStyle = "#858a9e"; g.lineWidth = 0.17 * k;
          g.beginPath(); g.moveTo(P[3 * i], P[3 * i + 1]); g.lineTo(P[3 * j], P[3 * j + 1]); g.stroke();
        }
      }
      g.globalAlpha = 1;
    }
    const ask = () => { if (!queued) { queued = true; requestAnimationFrame(draw); } };
    const clamp = () => { ax = Math.max(-1.57, Math.min(1.57, ax)); };
    let last = null;
    cv.addEventListener("pointerdown", (e) => { last = [e.clientX, e.clientY]; cv.setPointerCapture(e.pointerId); });
    cv.addEventListener("pointermove", (e) => {
      if (!last) return;
      ay += (e.clientX - last[0]) * 0.01; ax += (e.clientY - last[1]) * 0.01; clamp();
      last = [e.clientX, e.clientY]; ask();
    });
    ["pointerup", "pointercancel"].forEach((t) => cv.addEventListener(t, () => { last = null; }));
    cv.addEventListener("keydown", (e) => {
      const s = { ArrowLeft: [0, -0.15], ArrowRight: [0, 0.15], ArrowUp: [-0.15, 0], ArrowDown: [0.15, 0] }[e.key];
      if (!s) return;
      e.preventDefault(); ax += s[0]; ay += s[1]; clamp(); ask();
    });
    new ResizeObserver(ask).observe(cv);
    ask();
  });
})();

// Collaboration map: Leaflet loads only when the reader gets near it
(function () {
  const el = document.getElementById("map"), places = window.COLLABORATORS;
  if (!el || !places) return;
  const CDN = "https://unpkg.com/leaflet@1.9.4/dist/leaflet";
  const US = [[39.8, -98.6], 4];
  function build() {
    const map = L.map(el, { scrollWheelZoom: false });
    // OpenStreetMap needs the site address as referrer, so tiles are blocked on file:// pages
    if (location.protocol === "file:") {
      el.classList.add("no-tiles");
    }
    L.tileLayer("https://tile.openstreetmap.org/{z}/{x}/{y}.png", {
      attribution: '&copy; <a href="https://www.openstreetmap.org/copyright">OpenStreetMap</a> contributors',
      maxZoom: 19, referrerPolicy: "strict-origin-when-cross-origin",
    }).addTo(map);
    const home = places.find((p) => p.home);
    places.filter((p) => !p.home).forEach((p) => L.polyline([home.at, p.at], { color: "#2b45c4", weight: 2, opacity: 0.45, dashArray: "4 8", interactive: false }).addTo(map));
    places.forEach((p) => {
      const box = document.createElement("div");
      const add = (tag, text, to) => { const n = document.createElement(tag); n.textContent = text; to.appendChild(n); return n; };
      add("strong", p.name, box); add("p", p.city, box); add("p", "With " + p.who, box);
      const ul = add("ul", "", box); p.papers.forEach((t) => add("li", t, ul));
      L.circleMarker(p.at, { radius: p.home ? 11 : 8, fillColor: p.home ? "#d8433b" : "#2b45c4", color: "#fff", weight: 2, fillOpacity: 0.95 })
        .bindTooltip(p.name).bindPopup(box).addTo(map);
    });
    const views = { us: () => map.setView(...US), world: () => map.fitBounds(places.map((p) => p.at), { padding: [30, 30] }) };
    document.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => views[b.dataset.view]()));
    views.us();
  }
  new IntersectionObserver((seen, watcher) => {
    if (!seen.some((s) => s.isIntersecting)) return;
    watcher.disconnect();
    const css = document.createElement("link");
    css.rel = "stylesheet"; css.href = CDN + ".css"; css.crossOrigin = "";
    css.integrity = "sha256-p4NxAoJBhIIN+hmNHrzRCf9tD/miZyoHS5obTRR9BMY=";
    const js = document.createElement("script");
    js.src = CDN + ".js"; js.crossOrigin = ""; js.integrity = "sha256-20nQCchB9co0qIjJZRGuk2/Z9VM+kNiyxNV1lvTlZBo=";
    js.onload = build;
    document.head.append(css, js);
  }, { rootMargin: "600px" }).observe(el);
})();

// Citation counts: a weekly job saves them from Google Scholar into citations.json.
// Read the newest copy from the repository, then the one published with the site.
// If neither loads, the numbers written into the page stay.
(async function () {
  const sources = location.hostname === "localhost" ? ["citations.json"]
    : ["https://raw.githubusercontent.com/Ajaykhanna/ajaykhanna.github.io/main/citations.json", "citations.json"];
  let data;
  for (const url of sources) {
    try { const r = await fetch(url); if (r.ok) { data = await r.json(); break; } } catch (e) { /* try the next one */ }
  }
  if (!data || !(data.total > 0)) return;
  const key = (t) => t.toLowerCase().replace(/[^a-z0-9]/g, "");
  const counts = Object.fromEntries(Object.entries(data.papers).map(([t, n]) => [key(t), n]));
  document.getElementById("cite-total").textContent = data.total;
  document.getElementById("cite-date").textContent = new Date(data.updated + "T12:00:00").toLocaleDateString("en-US", { month: "long", day: "numeric", year: "numeric" });
  document.querySelectorAll(".pubs > li").forEach((li) => {
    const n = counts[key(li.querySelector("h4").textContent)], badge = li.querySelector(".cites");
    if (n === undefined) return;
    badge.textContent = "Citations: " + n; badge.hidden = n < 1;
  });
})();

// Floating quick actions button
(function () {
  const fab = document.getElementById("fab"), main = document.getElementById("fab-main");
  const items = document.getElementById("fab-items"), connect = document.getElementById("fab-connect"), links = document.getElementById("fab-links");
  if (!fab) return;
  const show = (button, panel, on) => { panel.hidden = !on; button.setAttribute("aria-expanded", String(on)); };
  const close = () => { show(main, items, false); show(connect, links, false); };
  main.addEventListener("click", () => { if (items.hidden) show(main, items, true); else close(); });
  connect.addEventListener("click", () => show(connect, links, links.hidden));
  fab.addEventListener("click", (e) => {
    const a = e.target.closest("a");
    if (!a) return;
    if (a.hasAttribute("data-top")) { e.preventDefault(); window.scrollTo({ top: 0 }); }
    close();
  });
  document.addEventListener("click", (e) => { if (!fab.contains(e.target)) close(); });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape" && !items.hidden) { close(); main.focus(); } });
})();
