"use strict";

// The drawing is a projection of the actual cable tree, not a second event model.
class CellMap {
  constructor() {
    this.probe = 7;
    this.layer = "v";
    this.inside = false;
    this.ramps = {
      v: ["#4677a8", "#5ae0de", "#ffca74", "#ff734d", "#fff5cd"],
      ca: ["#466494", "#8194ff", "#e792ff", "#ff9e70", "#fff28d"],
      atp: ["#ff604e", "#ff9863", "#ffd377", "#86ebc4", "#46d3d9"]
    };
    this.palettes = {};
    for (const [key, ramp] of Object.entries(this.ramps)) {
      this.palettes[key] = Array.from({ length: 101 }, (_, j) => {
        const i = Math.min(3, Math.floor(j / 25));
        return "#" + [1, 3, 5].map(k => {
          const a = parseInt(ramp[i].slice(k, k + 2), 16);
          const b = parseInt(ramp[i + 1].slice(k, k + 2), 16);
          return Math.round(a + (b - a) * (j / 25 - i)).toString(16).padStart(2, "0");
        }).join("");
      });
    }
  }

  color(x) {
    const t = this.layer === "v" ? (x.v + 90) / 120 : this.layer === "ca" ? x.ca / 1.5 : x.atp;
    return this.palettes[this.layer][Math.round(100 * Striatum.clamp(t))];
  }

  // Each row holds the centers of seven sections in proximal-to-distal order.
  layout(w, h, p) {
    const endpoints = [[464, 220], [556, 257], [759, 301], [945, 348],
      [335, 193], [189, 166], [231, 221], [43, 121], [21, 184], [72, 237], [146, 278],
      [377, 131], [233, 105], [346, 74], [95, 75], [155, 133], [258, 26], [370, 10],
      [481, 126], [431, 69], [533, 67], [413, 17], [487, 7], [560, 8], [640, 27],
      [588, 152], [639, 96], [748, 125], [699, 20], [788, 57], [871, 89], [948, 126],
      [611, 206], [790, 179], [747, 234], [958, 164], [982, 213], [941, 256], [831, 286],
      [542, 306], [621, 366], [515, 382], [750, 388], [681, 427], [584, 427], [491, 436],
      [414, 314], [455, 379], [340, 371], [441, 426], [363, 422], [259, 422], [211, 383],
      [336, 275], [245, 284], [252, 334], [58, 295], [173, 321], [32, 349], [151, 385]];
    const compact = w < 550;
    const top = compact ? 70 : 54, bottom = compact ? 68 : 49;
    const points = endpoints.map(([x, y]) => [x * w / 1000, top + y * (h - top - bottom) / 440]);
    this.center = points[0];
    this.radius = Math.min(0.079 * w, (h - top - bottom) * 0.165);
    let seed = 97531;
    const rand = () => ((seed = (1664525 * seed + 1013904223) >>> 0) / 4294967296);
    const unit = Math.max(0.6, Math.min(1.35, w / 900));
    this.segments = Striatum.cable.tree.map(x => {
      if (!x.id) return null;
      const [ax, ay] = points[x.parent], [bx, by] = points[x.id];
      const len = Math.hypot(bx - ax, by - ay);
      const count = Math.max(14, Math.ceil(len / 3));
      const bend = Math.min(18, len * 0.28) * (rand() < 0.5 ? -1 : 1);
      const path = new Path2D(), spines = new Path2D(), heads = new Path2D(), samples = [];
      const width = (x.depth ? [0, 10, 5.2, 2.6][x.depth] : x.id === 1 ? 10 : 4) * unit;
      for (let i = 0; i <= count; i++) {
        const t = i / count;
        const wiggle = Math.sin(t * Math.PI) * (bend * (0.55 + 0.36 * Math.sin(7 * t)) + 1.5 * Math.sin(20 * t) + rand() * 1.7);
        const px = ax + (bx - ax) * t + (by - ay) / len * wiggle;
        const py = ay + (by - ay) * t - (bx - ax) / len * wiggle;
        samples.push([px, py]);
        path.lineTo(px, py);
        if (!x.depth || x.depth === 1 && i < count * 0.48) continue;
        const mushroom = rand() < 0.6, density = mushroom ? p.mushroom / 1300 : p.stubby / 860;
        const angle = Math.atan2(by - ay, bx - ax) + (rand() < 0.5 ? -1 : 1) * (1.05 + rand());
        const r = (mushroom ? 1.65 : 1.1) * unit * (0.6 + rand() * 0.85);
        const size = width * 0.46 + r * (mushroom ? 4.5 : 2.5);
        if (rand() < density) {
          const tx = px + Math.cos(angle) * size, ty = py + Math.sin(angle) * size;
          spines.moveTo(px, py); spines.lineTo(tx, ty);
          heads.moveTo(tx + r, ty); heads.arc(tx, ty, r, 0, Math.PI * 2);
        }
      }
      // Taper each segment from the parent junction toward its tips.
      const sheath = new Path2D();
      for (const side of [-1, 1]) {
        for (let i = 0; i <= count; i++) {
          const k = side > 0 ? i : count - i, t = k / count;
          const [px, py] = samples[k];
          const [u, v] = samples[Math.max(0, k - 4)], [l, b] = samples[Math.min(count, k + 4)];
          const thick = !x.depth ? 0.52 : 0.82 - t * 0.57 + (x.depth === 1 ? 2.1 * (1 - t) ** 2 : 0);
          const d = side * width * thick / Math.hypot(b - v, l - u);
          sheath.lineTo(px + d * (b - v), py - d * (l - u));
        }
      }
      return { path, sheath, spines, heads, samples, width, end: [bx, by],
        site: samples[Math.round(count * (x.depth === 1 ? 0.81 : x.id === 3 ? 1 : 0.64))] };
    });
    this.layoutKey = [w, h, p.stubby, p.mushroom].join();
  }

  draw(view, sim, w, h) {
    if (this.layoutKey !== [w, h, sim.p.stubby, sim.p.mushroom].join()) this.layout(w, h, sim.p);
    const { ctx: g, zoom } = view, { c } = sim;
    const [cx, cy] = this.center;
    const radius = this.inside ? Math.min(w * 0.315, (h - 108) * 0.41) : this.radius;
    const z = zoom * radius / this.radius;
    const dx = (this.inside ? w / 2 : cx) - cx * z + view.x;
    const dy = (this.inside ? h / 2 + 5 : cy) - cy * z + view.y;
    const screen = ([x, y]) => [x * z + dx, y * z + dy];
    view.targets = [];
    const target = (name, [x, y], r, hint) => {
      if (x < -r || x > w + r || y < -r || y > h + r) return;
      view.targets.push({ name, left: x - r, right: x + r, y, radius: r, hint });
    };
    const circle = (x, y, r, color) => {
      g.beginPath(); g.arc(x, y, r, 0, 2 * Math.PI); g.fillStyle = color; g.fill();
    };
    const halo = (x, y, r, color) => {
      const f = g.createRadialGradient(x, y, 0, x, y, r);
      f.addColorStop(0, color); f.addColorStop(1, color.slice(0, 7) + "00");
      circle(x, y, r, f);
    };
    g.save();
    g.translate(dx, dy); g.scale(z, z);
    g.lineCap = "round"; g.lineJoin = "round";
    const route = new Set();
    for (let id = this.probe; id > 0; id = c.nodes[id].parent) route.add(id);
    for (let i = 1; !c.sample && i < this.segments.length; i++) {
      const n = c.nodes[i], seg = this.segments[i];
      const { path, sheath, width, samples, spines, heads, site } = seg;
      const tint = this.color(n);
      const stroke = (size, color) => { g.strokeStyle = color; g.lineWidth = size; g.stroke(path); };
      if (route.has(i) && !this.inside) stroke(width + 8 / z, "#ffbc6342");
      stroke(width * 2.3, tint + "14");
      g.fillStyle = tint + "c0"; g.fill(sheath);
      g.lineWidth = 0.8; g.strokeStyle = tint; g.stroke(sheath);
      stroke(width * 0.48, "#0e1d35a0");
      stroke(width * 0.32, tint + "ba");
      g.save(); g.translate(0, -width * 0.15); stroke(width * 0.1, "#fffdecaa"); g.restore();
      if (n.depth) {
        g.strokeStyle = tint; g.lineWidth = 1.1; g.stroke(spines);
        g.fillStyle = tint; g.fill(heads);
      }
      const age = c.clock - n.lastInput;
      if (age < 75 && !this.inside) {
        const input = n.input === "ips" ? "#bf97ff" : "#69ffdd";
        g.globalAlpha = 1 - age / 75;
        halo(...site, 17, input); circle(...site, 3, "#ffffff");
        g.globalAlpha = 1;
      }
      if (!this.inside) {
        for (let k = 0; k < samples.length; k += 2) {
          target(i, screen(samples[k]), Math.max(9, width * zoom * 0.8), `Probe ${n.name}`);
        }
      }
    }
    const [bx, by] = this.segments[3].end;
    const bouton = this.color(c.nodes[3]);
    halo(bx, by, 35, bouton + "73"); circle(bx, by, 12, bouton); circle(bx, by, 10, "#132033");
    for (let i = 0; i < 12 * c.ready; i++) {
      circle(bx + Math.cos(i * 2.4) * Math.sqrt(i) * 2.5, by + Math.sin(i * 2.4) * Math.sqrt(i) * 2.5, 1.8, "#cfacff");
    }
    for (let i = 0; i < Math.min(18, Math.floor(c.output * 125)); i++) {
      circle(bx + 13 + i % 4 * 3, by + Math.sin(i * 2) * 12, 1.2, "#e0baff");
    }
    const [tx, ty] = this.segments[29].site;
    if (!this.inside) {
      g.beginPath(); g.moveTo(tx + 55, ty - 63); g.quadraticCurveTo(tx - 6, ty - 56, tx, ty - 17);
      g.strokeStyle = "#ffad60a0"; g.lineWidth = 4; g.stroke();
      halo(tx, ty - 17, 27, "#ff993b8c"); circle(tx, ty - 17, 11, "#ffb459"); circle(tx, ty - 17, 9, "#6d4025");
      for (let i = 0; i < 6; i++) circle(tx + 6 * Math.cos(i), ty - 17 + 6 * Math.sin(i), 2.2, "#ffcc76");
      for (let i = 0; i < Math.min(18, sim.t.da / 4); i++) circle(tx + 10 * Math.cos(i * 2.2), ty - 4 + (i * 3 + sim.time / 28) % 10, 1.4, "#ffcb78");
      target("DA terminal", screen([tx, ty - 17]), 12, "Open VMAT2 lab");
    }
    const soma = c.nodes[0], [sx, sy] = screen(this.center);
    g.translate(cx, cy); g.scale(this.radius / 100, this.radius / 100);
    this.soma(g, c, circle, halo);
    g.restore();
    target("inside", [sx, sy], radius * zoom * 0.86, "Open soma cutaway");
    const boxes = [];
    const label = (name, title, x, y, offset, rise, color) => {
      if (!view.labels) return;
      g.font = `600 ${w < 530 ? 10 : 12}px "Segoe UI", sans-serif`;
      const tw = g.measureText(title).width + 16, dir = Math.sign(offset);
      const left = Math.max(5, Math.min(w - tw - 5, x + offset - (dir < 0 ? tw : 0)));
      const py = Math.max(w < 530 ? 73 : 69, Math.min(h - 66, y + rise));
      if (x < 0 || x > w || y < 0 || y > h || boxes.some(b => left < b.right && left + tw > b.left && Math.abs(py - b.y) < 25)) return;
      const box = { name, left, right: left + tw, y: py, hint: title };
      boxes.push(box);
      if (name !== this.probe) view.targets.push(box);
      g.strokeStyle = color + "a0"; g.lineWidth = 1;
      g.beginPath(); g.moveTo(x, y); g.lineTo(x + offset * 0.55, py); g.lineTo(dir > 0 ? left : left + tw, py); g.stroke();
      circle(x, y, 2, color);
      g.beginPath(); g.roundRect(left, py - 11, tw, 22, 5);
      g.fillStyle = "#0c1928f5"; g.fill(); g.stroke();
      g.fillStyle = color; g.textBaseline = "middle"; g.fillText(title, left + 8, py);
    };
    if (this.inside) {
      const r = radius * zoom, run = Math.max(30, r * 0.6);
      const organelle = (name, title, x, y, side, color) => {
        const point = [sx + x * r, sy + y * r];
        target(name, point, r * 0.18, title);
        label(name, title, ...point, side * run, y * 0.58 * r, color);
      };
      organelle("translation", `Nucleus  ${c.nuclear.toFixed(2)} Ca`, -0.25, -0.18, -1, "#cfb3ff");
      organelle("serca", `ER  ${soma.er.toFixed(2)} Ca`, 0.02, 0.55, 1, "#7eede8");
      organelle("fuel", `Mitochondria  ${Math.round(soma.atp * 100)}% ATP`, 0.56, -0.35, 1, "#ffc380");
      organelle("nak", `Na/K pump  ${soma.pump.toFixed(1)} pA`, -0.79, 0.5, -1, "#ffdd99");
      return;
    }
    const probe = c.nodes[this.probe];
    const [px, py] = this.probe ? screen(this.segments[this.probe].site) : [sx, sy];
    g.beginPath(); g.arc(px, py, 9, 0, Math.PI * 2); g.strokeStyle = "#ffd395"; g.lineWidth = 2; g.stroke();
    circle(px, py, 3.3, "#fff3ca");
    label(this.probe, `${probe.name}  ${probe.v.toFixed(1)} mV`, px, py, px < w / 2 ? 25 : -25, py < h / 2 ? -34 : 34, "#ffca84");
    label("inside", "Soma \u2197", sx - radius * zoom * 0.15, sy - radius * zoom * 0.35, -40, -39, "#ddc7ff");
    label(3, w < 550 ? "GABA out" : "GABA output", ...screen([bx, by]), -32, 37, "#d6b7ff");
    label("DA terminal", w < 550 ? "DA in" : "DA input \u2197", ...screen([tx, ty - 17]), 32, -37, "#ffbd72");
    if (w > 550) {
      label(2, "Axon", ...screen(this.segments[2].site), 31, 37, "#a9dce7");
      const ais = this.segments[1].end;
      label(1, "AIS", ...screen(ais), 28, -31, "#9af5ca");
    }
  }

  soma(g, c, circle, halo) {
    const s = c.nodes[0], tint = this.color(s);
    halo(0, 0, 153, tint + "64");
    const body = g.createRadialGradient(-25, -30, 15, 0, 0, 100);
    body.addColorStop(0, "#203b5c"); body.addColorStop(0.65, "#142e44"); body.addColorStop(1, tint + "cc");
    circle(0, 0, 100, body); g.strokeStyle = tint; g.lineWidth = 3; g.stroke();
    for (let i = 0; i < 108; i++) circle(97 * Math.cos(i * 0.0582), 97 * Math.sin(i * 0.0582), 1.3, "#fffff785");
    for (let i = 0; i < 300; i++) {
      const d = 92 * Math.sqrt(i / 300);
      circle(d * Math.cos(i * 2.4), d * Math.sin(i * 2.4), 0.65 + i % 5 * 0.17, i % 3 ? "#55fffd50" : "#ffbe7a92");
    }
    for (let i = 0; i < 6; i++) {
      g.beginPath(); g.arc(-12, -7, 48 + 5.2 * i, 0.22 + 0.1 * Math.sin(i), 2.4 + Math.cos(i) * 0.15);
      g.strokeStyle = i % 2 ? "#83e4de" : "#479da9"; g.lineWidth = 2.8; g.stroke();
      for (let j = 0; j < c.protein * 10; j++) {
        const a = 0.38 + j * 0.15;
        circle(-12 + (51 + 5.2 * i) * Math.cos(a), -7 + (51 + 5.2 * i) * Math.sin(a), 1.2, "#d0f6e5");
      }
    }
    const nucleus = g.createRadialGradient(-27, -30, 0, -12, -8, 43);
    nucleus.addColorStop(0, "#8e81c9"); nucleus.addColorStop(0.8, "#392e67"); nucleus.addColorStop(1, "#bcacf8");
    circle(-12, -8, 42, nucleus); g.strokeStyle = "#d5c2ff"; g.lineWidth = 1.5; g.stroke();
    for (let i = 0; i < 80; i++) {
      const r = 36 * Math.sqrt(i / 80);
      circle(-12 + r * Math.cos(i * 2.4), -8 + r * Math.sin(i * 2.4), 0.8 + i % 4, "#c2a0ff40");
    }
    circle(-23, -13, 10, "#49327b"); circle(-25, -15, 6, "#c697ee");
    for (const [x, y, a] of [[56,-35,0.87], [-65,6,1.66], [-16,-69,-0.1], [58,37,-0.99]]) {
      g.save(); g.translate(x, y); g.rotate(a);
      g.beginPath(); g.ellipse(0, 0, 21, 8, 0, 0, 2 * Math.PI);
      g.fillStyle = "#923a2b"; g.fill(); g.strokeStyle = "#ffbe68"; g.lineWidth = 2; g.stroke();
      g.beginPath();
      for (let j = -16; j < 17; j++) g.lineTo(j, Math.sin(j * 1.2) * 5);
      g.strokeStyle = "#ffda93"; g.lineWidth = 1.6; g.stroke(); g.restore();
    }
    for (let i = 0; i < Math.min(70, s.ca * 160); i++) {
      const r = 54 + (i * 29) % 34, angle = i * 4.1 + c.clock / 2700;
      circle(r * Math.sin(angle), r * Math.cos(angle), 1.6, "#fcfbad");
    }
  }
}
