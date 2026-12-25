"use strict";

function makeAnatomy() {
  const traces = typeof module === "undefined" ? CellTraces : require("./sources/traces.js");
  const synthetic = traces.synthetic === true;
  const spines = typeof module === "undefined" ? SpineDynamics : require("./spine-dynamics.js");
  const cache = {};
  const types = ["Stubby", "Mushroom", "Thin"];
  const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  const clamp = (v, a, b) => Math.max(a, Math.min(v, b));
  const point = (a, b, t) => a.map((v, i) => v + t * (b[i] - v));
  const cortical = { rest: traces.rest, threshold: traces.threshold, spikes: traces.spikes };

  function geometry(key) {
    if (cache[key]) return cache[key];
    const l3 = key === "l3", rows = traces[key], byId = new Map();
    const origin = rows[0].slice(2, 5);
    const center = a => a.map((x, i) => x - origin[i]);
    for (const [id, kind, x, y, z, radius, parent] of rows) {
      if (kind === 2) continue; // Both outputs use the same explicitly modeled axon.
      const entry = { id, kind, xyz: center([x, y, z]), radius, children: [] };
      byId.set(id, entry);
      if (parent > 0) byId.get(parent).children.push(entry);
    }
    const root = byId.get(1);
    const segments = [], index = new Map();
    const paths = [[[0, 0, 0]], [[0, 0, 0], [8, -18, 5]], [[8, -18, 5], [15, -33, 8], [34, -64, 15]],
      [[34, -64, 15], [41, -90, 18]]];
    for (const [id, name] of ["Soma", "AIS", "Axon", l3 ? "Glu bouton" : "GABA bouton"].entries()) {
      const cap = [l3 ? 64 : 52, 5, 4, 4][id];
      segments.push({ id, name, parent: id - 1, depth: 0, link: [0, 62, 13, 9][id],
        cap, totalCap: cap, copies: 1, leak: [0, 0.32, 0.24, 0.24][id], length: [0, 20, 50, 28][id],
        um: [0, 20, 70, 98][id], diameter: id ? 1 : 2 * root.radius, kind: id ? 2 : 1, branch: -1, children: id < 3 ? [id + 1] : [] });
    }
    // Retain every traced vertex for display. Electrical boundaries occur at
    // forks, tips and long runs. Each section receives its own area and load.
    function extend(parent, base, next, branch) {
      const path = [base.xyz], id = segments.length;
      let length = 0, area = 0, resistance = 0, prev = base;
      while (true) {
        const d = distance(prev.xyz, next.xyz), diameter = prev === root ? 2 * next.radius : next.radius + prev.radius;
        length += d;
        area += Math.PI * d * diameter;
        resistance += d / (523.6 * diameter ** 2);
        path.push(next.xyz);
        index.set(next.id, id);
        if (next.children.length !== 1 || length >= 55) break;
        prev = next;
        next = next.children[0];
      }
      const up = segments[parent], um = up.um + length, depth = up.depth + 1;
      const region = l3 ? next.kind === 4 ? "Apical" : "Basal" : "Dendrite";
      const name = `${region} ${String.fromCharCode(65 + branch)}${id - 3}`;
      const link = 2 / (resistance + (up.resistance || 0.025));
      segments.push({ id, name, parent, branch, depth, um, length, resistance, area, diameter: area / (Math.PI * length),
        kind: next.kind, link, copies: 1, children: [] });
      paths.push(path);
      up.children.push(id);
      for (const child of next.children) extend(id, next, child, branch);
    }
    root.children.forEach((child, i) => extend(0, root, child, i));
    const dendrites = segments.slice(4);
    const surface = dendrites.reduce((s, n) => s + n.area, 0);
    const length = dendrites.reduce((s, n) => s + n.length, 0);
    for (const x of dendrites) {
      x.cap = x.totalCap = (l3 ? 139 : 65) * x.area / surface;
      x.leak = x.area / surface;
    }
    const records = l3 ? traces.spines.map(([id, swc, type, x, y, z, head, neck, a, b, c]) => {
      const tip = center([x, y, z]), foot = center([a, b, c]);
      return { id, node: index.get(swc), type, tip, foot, head, neck, observed: !synthetic };
    }) : [];
    const extent = Math.max(...[...byId.values()].map(p => Math.hypot(...p.xyz)));
    // Adjacent extracellular shells can be close in space while far apart
    // on the cable. Never use proximity edges in the voltage solve.
    const neighbors = [];
    const centers = paths.map(path => path[Math.floor(path.length / 2)]);
    for (let i = 4; i < paths.length; i++) {
      for (let j = 4; j < i; j++) {
        if (segments[i].parent === j) continue;
        const separation = distance(centers[i], centers[j]);
        if (separation < 25) neighbors.push({ i, j, separation });
      }
    }
    const name = synthetic ? `Generated ${l3 ? "L3" : "MSN"}` : l3 ? "Feb27n" : "WT-P270-20";
    return cache[key] = { key, l3, paths, segments, length, surface, extent, records,
      roots: root.children.length, name, vertices: byId.size, neighbors };
  }

  function makeSite(data, i) {
    const { id, node, type, head, neck, foot, tip, observed } = data;
    // Optical diameters at the resolution floor are not reliable neck estimates.
    const width = neck > 0.03 ? neck : [0.34, 0.15, 0.1][type];
    const length = Math.max(0.09, distance(foot, tip) - head / 2);
    const resistance = clamp(1.91 * length / width ** 2, 4, 1200);
    return { id, i, node, type, head, neck, width, length, resistance, foot, tip, observed,
      alive: true, ampa: 0, nmda: 0, bound: 0, calcium: 0, efficacy: 1, last: -10000, active: false, fraction: 1 };
  }

  function addSite(c, data) {
    const s = makeSite(data, c.sites.length);
    if (c.molecular) spines.initialize(s);
    c.sites.push(s);
    c.nodes[s.node].sites.push(s.i);
    c.counts[s.type]++;
  }

  function grow(c, type) {
    const { paths, length } = geometry(c.sample);
    const rand = () => (c.seed = (Math.imul(1664525, c.seed) + 1013904223) >>> 0) / 4294967296;
    let d = rand() * length, node = 4;
    while (node < c.nodes.length - 1 && d > c.nodes[node].length) d -= c.nodes[node++].length;
    const path = paths[node];
    const foot = path[Math.min(path.length - 1, Math.max(1, Math.round(d / c.nodes[node].length * (path.length - 1))))];
    const angle = rand() * 2 * Math.PI, z = rand() * 2 - 1, r = Math.sqrt(1 - z * z);
    const head = (type === 1 ? 0.62 : 0.4) * (0.7 + 0.6 * rand());
    const span = head / 2 + (type === 0 ? 0.15 : 0.8) * (0.6 + rand());
    const tip = foot.map((x, k) => x + span * [r * Math.cos(angle), r * Math.sin(angle), z][k]);
    addSite(c, { id: 10000 + c.sites.length, type, node, head, neck: 0, foot, tip, observed: false });
  }

  function remove(c, s) {
    if (!s.alive) return;
    const x = c.nodes[s.node];
    x.ions[3] += s.calcium;
    s.calcium = 0;
    s.alive = false;
    s.ampa = s.nmda = 0;
    c.counts[s.type]--;
    x.sites.splice(x.sites.indexOf(s.i), 1);
  }

  function resize(c, p) {
    if (!c.sample || c.sample === "l3") return;
    for (let k = 0; k < 2; k++) {
      const goal = k ? p.mushroom : p.stubby;
      for (let i = c.sites.length - 1; i >= 0 && c.counts[k] > goal; i--) {
        if (c.sites[i].type === k) remove(c, c.sites[i]);
      }
      if (c.counts[k] < goal) {
        for (const s of c.sites) {
          if (c.counts[k] >= goal) break;
          if (!s.alive && s.type === k && !s.pruned) {
            s.alive = true;
            if (!s.mol) s.efficacy = 1;
            c.nodes[s.node].sites.push(s.i);
            c.counts[k]++;
          }
        }
        while (c.counts[k] < goal) grow(c, k);
      }
    }
  }

  function populate(c, p) {
    const g = geometry(c.sample);
    c.molecular = p.circuit;
    c.sites = []; c.counts = [0, 0, 0]; c.active = []; c.seed = 8301;
    for (const x of c.nodes) x.sites = [];
    for (const s of g.records) addSite(c, s);
    resize(c, p);
    c.primary = c.nodes.filter(n => n.depth === 1).map(n => n.id);
  }

  function targets(c, id) {
    const x = c.nodes[id];
    const peers = c.nodes.filter(n => n.depth && n.branch !== x.branch)
      .sort((a, b) => Number(!a.sites.length) - Number(!b.sites.length) || Math.abs(a.um - x.um) - Math.abs(b.um - x.um));
    const chosen = [id], used = new Set([x.branch]);
    for (const n of peers) {
      if (!used.has(n.branch)) { chosen.push(n.id); used.add(n.branch); }
      if (chosen.length === 8) break;
    }
    return chosen;
  }

  return { geometry, types, cortical, point, distance, populate, resize, remove, targets, synthetic };
}
const Anatomy = makeAnatomy();
if (typeof module !== "undefined") module.exports = Anatomy;
