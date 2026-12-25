"use strict";

// The cell map and the illustrative spine magnification share pan and zoom.
class NeuronView {
  constructor(canvas) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.zoom = 1;
    this.x = this.y = 0;
    this.labels = true;
    this.detail = false;
    this.map = new CellMap();
    this.reconstruction = new Reconstruction();
    this.targets = [];
    const pick = e => {
      let best, distance = Infinity;
      for (const t of this.targets) {
        if (e.offsetX < t.left || e.offsetX > t.right || Math.abs(e.offsetY - t.y) > (t.radius || 14)) continue;
        if (!t.radius) return t;
        const d = Math.hypot(e.offsetX - (t.left + t.right) / 2, e.offsetY - t.y);
        if (d < distance) { best = t; distance = d; }
      }
      return best;
    };
    let drag;
    canvas.onpointerdown = e => {
      const target = pick(e);
      if (target && this.detail) return this.onSelect(target.name);
      canvas.setPointerCapture(e.pointerId);
      drag = { x: e.clientX, y: e.clientY, ox: this.x, oy: this.y, target,
        orbit: this.spatial3D && !e.shiftKey, yaw: this.reconstruction.yaw, pitch: this.reconstruction.pitch };
    };
    canvas.onpointermove = e => {
      const target = pick(e);
      canvas.style.cursor = drag ? "grabbing" : target ? "pointer" : "grab";
      canvas.title = target ? target.hint : "";
      if (!drag) return;
      if (Math.hypot(e.clientX - drag.x, e.clientY - drag.y) < 5 && !drag.moved) return;
      drag.moved = true;
      if (drag.orbit) {
        this.reconstruction.yaw = drag.yaw + (e.clientX - drag.x) / 145;
        this.reconstruction.pitch = drag.pitch + (e.clientY - drag.y) / 145;
      } else {
        this.x = drag.ox + e.clientX - drag.x;
        this.y = drag.oy + e.clientY - drag.y;
      }
      this.dirty = true;
    };
    canvas.onpointerup = () => {
      if (drag?.target && !drag.moved) this.onSelect(drag.target.name);
      drag = null;
    };
    canvas.onlostpointercapture = () => { drag = null; };
    canvas.ondblclick = () => this.setZoom(1);
  }

  setZoom(value) {
    this.zoom = Striatum.clamp(value, 0.75, this.spatial3D ? 15 : 3);
    if (this.zoom === 1) this.x = this.y = 0;
    document.getElementById("fit").textContent = `${Math.round(this.zoom * 100)}%`;
    this.dirty = true;
  }

  makeSpines(p) {
    let seed = 28133;
    const rand = () => ((seed = (Math.imul(1664525, seed) + 1013904223) >>> 0) / 4294967296);
    const jitter = n => (rand() * 2 - 1) * n;
    const art = document.createElement("canvas");
    art.width = 2500;
    art.height = 1400;
    const g = art.getContext("2d");
    g.scale(2, 2);
    g.translate(125, 105);
    g.lineCap = g.lineJoin = "round";
    const circle = (x, y, r, color) => {
      g.beginPath(); g.arc(x, y, r, 0, 2 * Math.PI);
      g.fillStyle = color; g.fill();
    };
    const halo = (x, y, r, color) => {
      const f = g.createRadialGradient(x, y, 0, x, y, r);
      f.addColorStop(0, color);
      f.addColorStop(1, "transparent");
      circle(x, y, r, f);
    };
    const finish = (fill, stroke, width) => {
      g.fillStyle = fill; g.fill();
      g.strokeStyle = stroke; g.lineWidth = width; g.stroke();
    };
    const glow = (x, y, r) => {
      halo(x, y, r * 5, "#ff8c3238");
      circle(x, y, r, "#ffb45e");
      circle(x - r * 0.2, y - r * 0.2, r * 0.52, "#fff1b5");
    };
    this.paths = [];
    this.proteinSites = [];
    this.tags = [];
    const tag = (name, x, y, a, b) => this.tags.push({ name, x, y, a, b });
    const colors = { eps: "#50eff0", ips: "#ba90ff", da: "#ffaf50" };
    const contact = (x, y, kind, route) => {
      const color = colors[kind];
      const r = 2.2 + rand() * 1.8;
      halo(x, y, 18, color + "5c");
      circle(x, y, r + 1, color + "52");
      circle(x, y, r, color);
      circle(x - r * 0.2, y - r * 0.2, r * 0.42, "#ffffffdb");
      this.paths.push({ x, y, kind, route, color, offset: rand() });
    };
    {
      const shaft = g.createLinearGradient(0, 277, 0, 413);
      ["#ffdf8f", "#d87927", "#883b1d", "#562519", "#de7d35"].forEach((c, i) => shaft.addColorStop(i / 4, c));
      const ridge = x => 313 + Math.sin(x / 120) * 16;
      const spines = [];
      for (let i = 0; i < 11; i++) {
        const x = 500 + (i - 5) * 107;
        const mush = i % 2 === 0;
        const n = mush ? p.mushroom / 600 : p.stubby / 400;
        const level = [1.8, 1.6, 0.55, 0.001, 0.001, 1.08, 0.6, 0.5, 1.09, 2, 2][i];
        if (n < level) continue;
        const y = ridge(x), h = (mush ? 125 : 46) * (0.76 + 0.24 * Math.sqrt(n));
        const r = (mush ? 39 : 21) * (0.74 + 0.26 * Math.sqrt(n));
        const f = g.createLinearGradient(x - r, 0, x + r, 0);
        ["#ffce79", "#f5aa50", "#a65020", "#732d11", "#e38b3a"].forEach((c, j) => f.addColorStop(j / 4, c));
        g.beginPath(); g.moveTo(x - 43, y + 12);
        g.bezierCurveTo(x - 7, y, x - 11, y - h + 32, x - r * 0.67, y - h + r * 0.58);
        g.bezierCurveTo(x - r * 1.95, y - h - r * 0.68, x + r * 1.65, y - h - r * 1.1, x + r * 0.74, y - h + r * 0.38);
        g.bezierCurveTo(x + 8, y - h + 28, x + 4, y - 5, x + 45, y + 12);
        finish(f, "#ffbb60", 2);
        for (let j = 0; j < 85; j++) circle(x + jitter(r * 0.69), y - h + jitter(r * 0.42), rand() * 1.5, "#ffe6958c");
        const top = y - h - r * 0.58;
        this.proteinSites.push(["ampa", x - 0.36 * r, top, r * 0.91], ["nmda", x + 0.36 * r, top, r * 0.92]);
        this.proteinSites.push(["psd95", x, top + r * 0.73, r * 0.83]);
        this.proteinSites.push(["pathway", x + 19, y - h * 0.42, 24]);
        spines.push({ x, y });
        contact(x, y - h - r * 0.65, "eps", [{ x, y: y - h - r * 0.65 }, { x, y }]);
        if (i === 3) tag("Stubby spine", x - 12, y - h, -13, -120);
        if (i === 4) tag("Mushroom spine", x + 14, y - h, 41, -47);
      }
      g.beginPath(); g.moveTo(-130, ridge(-130));
      for (let x = -130; x <= 1140; x += 3) g.lineTo(x, ridge(x) + jitter(1.5));
      for (let x = 1140; x >= -130; x -= 3) g.lineTo(x, ridge(x) + 96 + jitter(1.5));
      g.closePath(); finish(shaft, "#ffb263", 2);
      for (let j = 0; j < 3200; j++) {
        const x = rand() * 1160 - 80, y = ridge(x) + rand() * 95;
        circle(x, y, rand() * 1.7, "#ffdf8177");
      }
      for (let j = 0; j < 20; j++) {
        const y = rand() * 72 + 10;
        g.beginPath();
        for (let x = -130; x < 1140; x += 5) g.lineTo(x, ridge(x) + y + Math.sin(x / 52 + j) * 8);
        g.strokeStyle = "#ffc36456"; g.lineWidth = 0.5 + rand(); g.stroke();
      }
      for (const { x, y } of spines) {
        halo(x, y, 33, "#e98b35bc");
        contact(x + 25, y - 9, "da", []);
      }
      contact(547, ridge(547), "ips", []);
      // A separate dopaminergic varicosity, not an outgrowth of the MSN.
      const bulb = g.createRadialGradient(730, 123, 7, 748, 119, 80);
      bulb.addColorStop(0, "#874523"); bulb.addColorStop(0.65, "#c17130"); bulb.addColorStop(1, "#502d1e");
      g.beginPath(); g.moveTo(855, -30);
      g.bezierCurveTo(860, 45, 766, 34, 783, 97);
      g.bezierCurveTo(791, 144, 777, 174, 726, 171);
      g.bezierCurveTo(670, 169, 654, 126, 692, 79);
      g.bezierCurveTo(737, 32, 779, 46, 788, -30);
      finish(bulb, "#ffbd71", 2);
      for (let i = 0; i < 12; i++) {
        const x = 699 + i % 4 * 21 + jitter(3), y = 102 + Math.floor(i / 4) * 21 + jitter(3);
        circle(x, y, 9, "#4f2e1d"); g.strokeStyle = "#ffbd71"; g.lineWidth = 1; g.stroke();
        for (let j = 0; j < 4; j++) circle(x + jitter(5), y + jitter(4), 1.6, "#ffcf6b");
      }
      for (let i = 0; i < 19; i++) {
        const x = 726 + jitter(46), y = 207 + jitter(29);
        glow(x, y, 1.4 + rand());
      }
      tag("DA terminal", 765, 112, 69, 20);
      tag("Dendritic shaft", 566, ridge(566) + 46, 101, 32);
      this.proteinSites.push(["dat", 709, 168, 24], ["vmat", 750, 144, 17], ["pka", 490, ridge(490) + 40, 37]);
    }
    this.art = art;
    this.key = `${p.stubby}:${p.mushroom}:${this.detail}`;
  }

  draw(sim) {
    const { canvas, ctx: g } = this;
    const w = canvas.clientWidth, h = canvas.clientHeight;
    const ratio = Math.min(2, window.devicePixelRatio || 1);
    if (!w || !h) return;
    if (canvas.width !== Math.round(w * ratio) || canvas.height !== Math.round(h * ratio)) {
      canvas.width = Math.round(w * ratio); canvas.height = Math.round(h * ratio);
    }
    this.dirty = false;
    g.setTransform(ratio, 0, 0, ratio, 0, 0);
    const sky = g.createRadialGradient(w * 0.5, h * 0.48, 0, w * 0.5, h * 0.5, w * 0.61);
    sky.addColorStop(0, "#172333"); sky.addColorStop(0.62, "#0d1826"); sky.addColorStop(1, "#090f1a");
    g.fillStyle = sky; g.fillRect(0, 0, w, h);
    g.fillStyle = "#839ec32b";
    for (let x = 10; x < w; x += 23) for (let y = 10; y < h; y += 23) g.fillRect(x, y, 1.2, 1.2);
    this.spatial3D = sim.c.sample && !this.detail && !this.map.inside;
    if (this.spatial3D) return this.reconstruction.draw(this, sim, w, h);
    if (!this.detail) return this.map.draw(this, sim, w, h);
    if (this.key !== `${sim.p.stubby}:${sim.p.mushroom}:${this.detail}`) this.makeSpines(sim.p);
    const scale = Math.min(w / (w < 560 ? 765 : 980), h / 477) * this.zoom;
    const sx = scale;
    const sy = Math.min(scale * 1.12, h / 464 * this.zoom);
    this.x = Striatum.clamp(this.x, -w * this.zoom * 0.46, w * this.zoom * 0.46);
    this.y = Striatum.clamp(this.y, -h * this.zoom * 0.46, h * this.zoom * 0.46);
    const ox = w / 2 - 492 * sx + this.x, oy = h / 2 - 240 * sy + this.y;
    g.save();
    g.translate(ox, oy); g.scale(sx, sy);
    g.drawImage(this.art, -125, -105, 1250, 700);
    this.targets = [];
    for (const [protein, x, y, size] of this.proteinSites) {
      const key = protein === "pathway" ? Striatum.receptor(sim.p) : protein;
      if (!sim.p[key]) continue;
      g.drawImage(MolecularArt.thumbnail(key), x - size / 2, y - size / 2, size, size);
      const middle = ox + sx * x, radius = Math.max(6, sx * size / 2);
      this.targets.push({ name: key, left: middle - radius, right: middle + radius, radius, y: oy + sy * y,
        hint: `Inspect ${proteins[key][0]} in 3D` });
    }
    const spark = (x, y, r, color, alpha) => {
      g.globalAlpha = alpha;
      const f = g.createRadialGradient(x, y, 0, x, y, r * 4.5);
      f.addColorStop(0, "#ffffff"); f.addColorStop(0.17, color);
      f.addColorStop(0.42, color + "54"); f.addColorStop(1, color + "00");
      g.fillStyle = f; g.fillRect(x - r * 4.5, y - r * 4.5, 9 * r, 9 * r);
      g.globalAlpha = 1;
    };
    const along = (route, t, color) => {
      const k = t * (route.length - 1), a = route[Math.floor(k)], b = route[Math.ceil(k)];
      const u = k % 1;
      spark(a.x + (b.x - a.x) * u, a.y + (b.y - a.y) * u, 3, color, 0.8);
    };
    for (const pt of this.paths) {
      const age = sim.time - sim.events[pt.kind];
      const level = pt.kind === "da" ? Striatum.clamp(sim.t.da / 70) : 0.15;
      spark(pt.x, pt.y, 4.6, pt.color, (level + 0.1) * (0.72 + 0.28 * Math.sin(sim.time / 230 + pt.offset * 15)));
      if (age < 200 && (pt.kind === "da" || pt.offset < 0.48)) {
        spark(pt.x, pt.y, 5, pt.color, 0.72 * (1 - age / 200));
      }
      if (pt.route.length && age < 120 && pt.offset < 0.35) along(pt.route, age / 120, pt.color);
    }
    g.restore();
    const fade = g.createLinearGradient(0, 0, 0, h);
    fade.addColorStop(0, "#080f1ada"); fade.addColorStop(0.22, "#080f1a00");
    fade.addColorStop(0.77, "#080f1a00"); fade.addColorStop(1, "#080f1ae8");
    g.fillStyle = fade; g.fillRect(0, 0, w, h);
    if (!this.labels) return;
    g.font = `500 ${w < 610 ? 10 : 12}px "Segoe UI", sans-serif`;
    g.textBaseline = "middle";
    const boxes = [];
    for (const { name, x, y, a, b } of this.tags) {
      const hint = { "DA terminal": "Open VMAT2 lab", Soma: "Run current clamp", Dendrite: "Explore spines",
        "Stubby spine": "Inspect AMPA receptors", "Mushroom spine": "Inspect NMDA receptors",
        "Dendritic shaft": "Inspect dopamine receptors" }[name];
      const text = hint ? `${name} \u2197` : name;
      const tx = ox + sx * x, ty = oy + sy * y;
      const ex = tx + a * Math.min(1.2, sx), ey = ty + b * Math.min(1.2, sy);
      const width = g.measureText(text).width + 16;
      const left = a < 0 ? ex - width : ex;
      if (left < 5 || left + width > w - 5 || ey < 63 || ey > h - 50 || tx < 0 || tx > w || ty < 0 || ty > h) continue;
      if (boxes.some(q => left < q.right && left + width > q.left && Math.abs(ey - q.y) < 28)) continue;
      boxes.push({ left, right: left + width, y: ey });
      if (hint) this.targets.push({ left, right: left + width, y: ey, hint, name });
      g.beginPath(); g.moveTo(tx, ty); g.lineTo(ex - Math.sign(a) * 12, ey); g.lineTo(ex, ey);
      g.strokeStyle = "#c4d2e09a"; g.lineWidth = 1; g.stroke();
      g.fillStyle = "#eef2f7"; g.beginPath(); g.arc(tx, ty, 2, 0, Math.PI * 2); g.fill();
      g.beginPath(); g.roundRect(left, ey - 11, width, 22, 5);
      g.fillStyle = "#101b29ed"; g.fill();
      g.strokeStyle = "#405066"; g.stroke();
      g.fillStyle = hint ? "#ffcf96" : "#e0e9f3"; g.fillText(text, left + 8, ey);
    }
  }
}
