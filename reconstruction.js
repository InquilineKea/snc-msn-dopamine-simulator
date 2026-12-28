"use strict";

// Orthographic projection of the same SWC paths used for the cable loads.
class Reconstruction {
  constructor() {
    this.reset();
  }

  reset() {
    this.yaw = -0.2;
    this.pitch = 0.18;
    this.key = "";
  }

  project(view, c, w, h) {
    const a = Anatomy.geometry(c.sample);
    const key = [w, h, a.key, this.yaw, this.pitch, view.zoom, view.x, view.y, c.counts.join(), c.sites.length].join();
    if (key === this.key && this.cell === c.sites) return;
    this.cell = c.sites;
    this.key = key;
    const cy = Math.cos(this.yaw), sy = Math.sin(this.yaw);
    const cp = Math.cos(this.pitch), sp = Math.sin(this.pitch);
    const roll = a.l3 ? (w > 1.35 * h ? -1.04 : 0.52) : w > h * 1.3 ? 1.47 : 0;
    const cr = Math.cos(roll), sr = Math.sin(roll);
    function rotate([x, y, z]) {
      const u = x * cr - y * sr, v = x * sr + y * cr;
      const depth = z * cy - u * sy;
      return [u * cy + z * sy, sp * depth - cp * v, cp * depth + sp * v];
    }
    const paths = a.paths.map(path => path.map(rotate));
    const pts = paths.flat();
    const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
    const l = Math.min(...xs), r = Math.max(...xs), top = Math.min(...ys), bottom = Math.max(...ys);
    const scale = view.zoom * Math.min((w - 44) / (r - l), (h - (w < 550 ? 135 : 103)) / (bottom - top));
    this.scale = scale;
    const focus = paths[view.map.probe];
    const center = focus[Math.floor(focus.length * 0.6)];
    const dx = w / 2 + view.x - scale * (view.zoom > 1 ? center[0] : (r + l) / 2);
    const dy = h / 2 + view.y - scale * (view.zoom > 1 ? center[1] : (bottom + top) / 2);
    const screen = ([x, y, z]) => [dx + scale * x, dy + scale * y, z];
    this.sections = paths.map((path, id) => {
      const line = new Path2D(), heads = new Path2D();
      const points = path.map(screen);
      for (const [x, y] of points) line.lineTo(x, y);
      const site = points[Math.floor(points.length * 0.6)];
      return { id, points, line, heads, site, width: Math.max(1.15, a.segments[id].diameter * scale * 1.4),
        shade: Striatum.clamp(0.81 + 0.34 * site[2] / a.extent, 0.42, 1) };
    });
    this.sites = c.sites.map(s => {
      if (!s.alive) return null;
      const [x, y] = screen(rotate(s.tip)), [u, v] = screen(rotate(s.foot));
      const heads = this.sections[s.node].heads;
      const size = Math.max(0.58, scale * s.head / 2);
      heads.moveTo(u, v); heads.lineTo(x, y);
      heads.moveTo(x + size, y); heads.arc(x, y, size, 0, 2 * Math.PI);
      return [x, y, u, v];
    });
    this.ordered = this.sections.slice(1).sort((a, b) => a.site[2] - b.site[2]);
    this.gutter = (w - (r - l) * scale) / 2;
    this.targets = [];
    for (const sec of this.ordered) {
      const hint = `Probe ${c.nodes[sec.id].name}`;
      const hit = (x, y) => this.targets.push({ name: sec.id, left: x - 7, right: x + 7, radius: 7, y, hint });
      let last = sec.points[0];
      for (const pt of sec.points) {
        const d = Math.hypot(pt[0] - last[0], pt[1] - last[1]);
        if (d < 4 && pt !== sec.points.at(-1)) continue;
        for (let t = 0; t < d; t += 6) hit(last[0] + (pt[0] - last[0]) * t / d, last[1] + (pt[1] - last[1]) * t / d);
        last = pt;
      }
      hit(last[0], last[1]);
    }
  }

  draw(view, sim, w, h) {
    const { c } = sim, map = view.map, g = view.ctx;
    const a = Anatomy.geometry(c.sample), system = map.system;
    const selected = c.nodes[map.probe];
    this.project(view, c, w, h);
    view.targets = this.targets.slice();
    const circle = (x, y, radius, fill) => {
      g.beginPath(); g.arc(x, y, radius, 0, 2 * Math.PI); g.fillStyle = fill; g.fill();
    };
    const halo = (x, y, r, color) => {
      const grad = g.createRadialGradient(x, y, 0, x, y, r);
      grad.addColorStop(0, color); grad.addColorStop(1, color.slice(0, 7) + "00");
      circle(x, y, r, grad);
    };
    const route = new Set();
    for (let x = selected; x.id; x = c.nodes[x.parent]) route.add(x.id);
    const [sx, sy] = this.sections[0].site;
    const [bx, by] = this.sections[3].points.at(-1);
    g.save();
    g.lineCap = "round"; g.lineJoin = "round";
    if (system === "glia") {
      for (const { i, j } of c.neighbors) {
        const [u, v] = this.sections[i].site, [a, b] = this.sections[j].site;
        const near = i === selected.id || j === selected.id;
        g.beginPath(); g.moveTo(u, v); g.lineTo(a, b);
        g.strokeStyle = near ? "#60edc2bd" : "#62e4ba29";
        g.lineWidth = near ? 1.7 : 0.8;
        g.stroke();
      }
    }
    for (const section of this.ordered) {
      const { line, heads, id, width, shade, site } = section;
      const x = c.nodes[id];
      const color = map.color(x);
      if (system === "ions" && x.tracer > 1e-4) halo(site[0], site[1], 35, "#ffce71cb");
      if (system === "glia" && x.glutamate > 0.005) halo(site[0], site[1], 23, "#73ffad99");
      if (system === "glia" && x.id === c.glia.target && c.glia.alert > 0.2) halo(site[0], site[1], 25, "#d75cffbd");
      g.globalAlpha = shade;
      g.strokeStyle = route.has(id) ? "#ffb159af" : color + "22";
      g.lineWidth = width + (route.has(id) ? 5 : 3); g.stroke(line);
      if (id < 4) g.setLineDash([4, 3]);
      g.strokeStyle = color; g.lineWidth = width; g.stroke(line);
      g.setLineDash([]);
      if (width > 2.2) {
        g.strokeStyle = "#d6f6ff75"; g.lineWidth = width * 0.24; g.stroke(line);
      }
      g.strokeStyle = system === "spine" && selected === x ? "#ffdc98" : color;
      g.lineWidth = 0.72;
      g.stroke(heads);
      g.globalAlpha = 1;
      if (c.clock - x.lastInput < 45) {
        halo(site[0], site[1], 16, x.input === "ips" ? "#bc8bffdc" : "#5bffc7ea");
        circle(site[0], site[1], 2, "#ffffe5");
      }
    }
    if (system === "mito" || system === "energy") {
      for (const a of c.organelles) {
        const path = this.sections[a.node].points;
        if (path.length < 2) continue;
        const t = a.pos * (path.length - 1), k = Math.min(Math.floor(t), path.length - 2);
        const [x, y] = Anatomy.point(path[k], path[k + 1], t - k);
        const angle = Math.atan2(path[k + 1][1] - path[k][1], path[k + 1][0] - path[k][0]);
        g.beginPath(); g.ellipse(x, y, 2.9 * Math.sqrt(a.mass), 1.4, angle, 0, Math.PI * 2);
        g.fillStyle = a.damage > 0.6 ? "#ff755c" : "#ffd47b"; g.fill();
      }
    }
    const r = Math.max(9, c.nodes[0].diameter * this.scale * 0.63);
    g.save(); g.translate(sx, sy); g.scale(r / 100, r / 100);
    map.soma(g, c, circle, halo); g.restore();
    view.targets.push({ name: "inside", left: sx - r, right: sx + r, y: sy, radius: r, hint: "Inside soma" });
    halo(bx, by, 15 + 40 * c.output, "#bca8ffba"); circle(bx, by, 4, "#c6a7ff");
    const spine = system === "spine" && this.sites[map.contact];
    const [px, py] = spine || this.sections[map.probe].site;
    circle(px, py, 8, "#ffb16124"); g.strokeStyle = "#ffcb82"; g.lineWidth = 1.6; g.stroke();
    circle(px, py, 2.6, "#fff5d8");
    if (system === "spine") {
      for (const i of selected.sites) {
        const [x, y] = this.sites[i];
        circle(x, y, 1.65, "#ffce80");
        view.targets.unshift({ name: `site:${i}`, left: x - 4, right: x + 4, y, radius: 4, hint: `Contact #${c.sites[i].id}` });
      }
    }
    const small = w < 570;
    g.font = `600 ${small ? 10 : 12}px "Segoe UI", sans-serif`;
    const boxes = [];
    function label(x, y, text, color, off, dy) {
      if (!view.labels || x < 0 || x > w || y < 0 || y > h) return;
      const tw = g.measureText(text).width + 15;
      const tx = Striatum.clamp(x + off - (off < 0 ? tw : 0), 5, w - tw - 5);
      const ty = Striatum.clamp(y + dy, 66, h - 80);
      if (boxes.some(b => b.left < tx + tw && b.right > tx && Math.abs(b.y - ty) < 24)) return;
      boxes.push({ left: tx, right: tx + tw, y: ty });
      g.strokeStyle = color + "b5"; g.lineWidth = 0.9;
      g.beginPath(); g.moveTo(x, y); g.lineTo(tx + tw / 2, ty); g.stroke();
      g.beginPath(); g.roundRect(tx, ty - 11, tw, 22, 5); g.fillStyle = "#0b1726f5"; g.fill(); g.stroke();
      g.fillStyle = color; g.textBaseline = "middle"; g.fillText(text, tx + 7, ty);
    }
    label(px, py, `${spine ? "Spine #" + c.sites[map.contact].id : selected.name}  ${(spine ? selected.v * c.sites[map.contact].fraction : selected.v).toFixed(1)} mV`,
      "#ffca84", px < w / 2 ? -28 : 28, py < h / 2 ? -32 : 32);
    label(bx, by, a.l3 ? "Glu out" : "GABA out", "#d6b7ff", 36, 36);
    if (!small) label(sx, sy, "Soma", "#d9d1ff", -48, -34);
    if (a.l3 && !small) {
      const tip = this.sections[157].site;
      label(tip[0], tip[1], "Apical", "#84e3dc", 27, -35);
    }
    if (!small) {
      const ruler = [1, 5, 10, 20, 50, 100, 200].filter(n => n * this.scale < 100).at(-1) || 1;
      g.fillStyle = "#acc4d9"; g.font = '11px Consolas, monospace';
      // On short canvases the section lens reaches the ruler, so move the ruler beside it.
      const rx = h < 390 && h > 330 && this.gutter > 192 && view.labels && selected.depth ? 200 : 22;
      g.fillRect(rx, h - 75, ruler * this.scale, 1.5);
      g.fillText(`${ruler} \u00b5m`, rx, h - 83);
      g.textAlign = "right"; g.fillStyle = "#a6bcd1";
      g.fillText("Drag to rotate  /  Shift + drag to pan", w - 22, h - 68);
    }
    if (view.labels && this.gutter > 192 && selected.depth && h > 330 && view.zoom === 1 && !view.x && !view.y) {
      this.lens(g, view, selected, c, h);
    }
    g.restore();
  }

  lens(g, view, x, c, h) {
    const mid = h / 2, section = this.sections[x.id], contact = this.sites[view.map.contact];
    const [cx, cy] = contact || section.site;
    const mag = 7.5 / this.scale;
    g.save();
    g.translate(106, mid);
    g.textAlign = "center";
    g.font = '11px Consolas, monospace';
    g.fillStyle = "#9aafc7";
    g.fillText("SECTION  /  20 \u00b5m", 0, -90);
    g.fillStyle = "#ffce89";
    g.fillText(`${x.sites.length} contacts on branch`, 0, 97);
    g.beginPath(); g.arc(0, 0, 75, 0, 2 * Math.PI);
    g.fillStyle = "#0d1d2d"; g.fill();
    g.lineWidth = 1; g.strokeStyle = "#395a72"; g.stroke();
    g.clip();
    g.scale(mag, mag); g.translate(-cx, -cy);
    g.strokeStyle = view.map.color(x); g.lineWidth = x.diameter * this.scale; g.stroke(section.line);
    g.strokeStyle = "#154251"; g.lineWidth *= 0.72; g.stroke(section.line);
    for (const i of x.sites) {
      const [u, v, a, b] = this.sites[i], s = c.sites[i];
      g.strokeStyle = g.fillStyle = i === view.map.contact ? "#ffc477" : "#76e4e4";
      g.lineWidth = Math.max(0.16, s.width) * this.scale;
      g.beginPath(); g.moveTo(a, b); g.lineTo(u, v); g.stroke();
      g.beginPath(); g.arc(u, v, Math.max(0.16, s.head / 2) * this.scale, 0, Math.PI * 2); g.fill();
    }
    g.restore();
  }
}
