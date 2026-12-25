"use strict";

// Parent-before-child ordering is shared by the electrical solver and microscope.
function makeSpinyCable() {
  const anatomy = typeof module === "undefined" ? Anatomy : require("./anatomy.js");
  const ions = typeof module === "undefined" ? Homeostasis : require("./homeostasis.js");
  const systems = typeof module === "undefined" ? CellSystems : require("./systems.js");
  const channels = typeof module === "undefined" ? ActiveChannels : require("./channels.js");
  const dt = 0.1;
  const sig = x => 1 / (1 + Math.exp(-x));
  const sat = (v, half) => v / (v + half);
  const branches = 8, first = 4;
  const levels = ["Proximal", "Middle", "Distal"];
  const decay = [3.5, 68, 9, 110].map(t => Math.exp(-dt / t));
  function topology(symmetric) {
    const tree = [];
    function add(name, parent, link, cap, leak, depth, copies = 1) {
      const totalCap = cap * (symmetric && depth ? branches * 2 ** (depth - 1) : 1);
      tree.push({ id: tree.length, name, parent, link, cap, totalCap, leak, depth, copies });
    }
    add("Soma", -1, 0, 52, 0, 0);
    add("Axon initial segment", 0, 62, 5, 0.32, 0);
    add("Axon", 1, 13, 4, 0.24, 0);
    add("GABA bouton", 2, 9, 4, 0.24, 0);
    for (let b = 0; b < (symmetric ? 1 : branches); b++) {
      const root = tree.length;
      for (let k = 0; k < (symmetric ? 3 : 7); k++) {
        const depth = symmetric ? k : k === 0 ? 0 : k <= 2 ? 1 : 2;
        const parent = !k ? 0 : root + (symmetric ? k - 1 : (k - 1) >> 1);
        const cap = [2.125, 1.25, 0.875][depth];
        const name = `${levels[depth]} ${String.fromCharCode(65 + b)}${k}`;
        add(name, parent, [7, 4, 2.1][depth], cap, cap / 65, depth + 1, symmetric ? (k ? 2 : branches) : 1);
      }
    }
    return tree;
  }
  const tree = topology(false), reduced = topology(true);
  const distal = tree.filter(n => n.depth === 3).map(n => n.id);

  function create(m, symmetric = false, p = {}) {
    const source = p.sample ? anatomy.geometry(p.sample).segments : symmetric ? reduced : tree;
    const nodes = source.map(seg => ({
      ...seg, v: m.rest, peak: m.rest, h: 1, n: 0, ca: 0, er: 1, mito: 0, sodium: 0, atp: 1,
      ampa: 0, nmda: 0, gabaA: 0, gabaB: 0, iNa: 0, iK: 0, iCa: 0, syn: 0,
      naIn: 0, caIn: 0, pump: 0, sk: 0, g: 0, rhs: 0, lastInput: -10000, lastAP: -10000,
      spikes: 0, input: "", weight: 1
    }));
    const c = { nodes, v: m.rest, dend: m.rest, ampa: 0, nmda: 0, gabaA: 0, gabaB: 0,
      exc: 0, inh: 0, nmdaCurrent: 0, calcium: 0, atp: 1, nuclear: 0, transcript: 1,
      protein: 1, ready: 1, output: 0, releaseCa: 0, released: 0, clock: 0 };
    if (p.sample) {
      c.sample = p.sample;
      c.ms = 0;
      ions.initialize(c, p);
      systems.initialize(c);
      // Keep a stable array of fully populated records in the inner solver.
      c.nodes = nodes.map(x => ({ ...x, gates: p.circuit && x.depth ? channels.gates(x.v) : null,
        gNa: 0, gK: 0, gCa: 0, fast: 0, slow: 0, open: 0,
        directNMDA: 0, gExc: 0, leakG: 0, leakE: m.rest, work: 0, nextSite: 0, adaptation: 0 }));
    }
    return c;
  }

  function synapse(c, p, m, kind, id, scale = 1, site) {
    const x = c.nodes[id];
    x.lastInput = c.clock;
    x.input = kind;
    if (kind === "eps") {
      const drive = scale * p.eps * m.gain;
      // In the circuit, anchored receptors already include scaffold and
      // local gene delivery. Don't apply the aggregate AMPA multiplier twice.
      const ampa = drive * p.ampa * (c.molecular && x.sites.length ? 1 : m.ampaRetention * x.weight);
      const nmda = drive * 0.48 * p.nmda;
      if (!c.sample || !ions.activate(c, x, ampa, nmda, site, scale)) {
        x.ampa += ampa;
        x.nmda += nmda;
        if (c.sample) x.glutamate += scale;
      }
      c.ampa += ampa;
      c.nmda += nmda;
    } else {
      const fast = scale * p.ips * p.gabaA, slow = scale * p.ips * 0.022 * p.gabaB;
      x.gabaA += fast;
      x.gabaB += slow;
      c.gabaA += fast;
      c.gabaB += slow;
    }
  }

  // Conductance gates are reduced activation/inactivation curves, not a fitted
  // channel library. Each axial current enters one segment and leaves its neighbor.
  function integrate(c, p, m, current) {
    const nodes = c.nodes;
    const spatial = !!c.sample, l3 = c.sample === "l3";
    if (spatial) ions.heads(c, p);
    let exc = 0, inh = 0, nmdaCurrent = 0;
    for (let i = 0; i < nodes.length; i++) {
      const x = nodes[i], v = x.v;
      const cap = x.depth ? x.cap * m.cd / (l3 ? 139 : 65) : x.cap;
      const leak = x.depth ? x.leak * m.gd : i ? x.leak : m.gs + (l3 ? 0 : 6 * sig(-(v + 72) / 5.5));
      const leakE = spatial ? m.rest + x.leakShift : m.rest;
      const ek = spatial ? x.ek : -90, eca = spatial ? x.eca : 110, ecl = spatial ? x.ecl : p.egaba;
      let g = cap / dt + leak + x.link;
      let rhs = cap / dt * v + leak * leakE;
      if (spatial) {
        x.leakG = leak; x.leakE = leakE;
        x.gNa = x.gK = x.fast = x.slow = x.open = x.directNMDA = x.gExc = 0;
      }
      if (!i) rhs += current;
      if (!x.depth) {
        const activation = sig((v - m.threshold - (i === 1 ? 15.5 : 22)) / 2.3);
        x.h += (sig(-(v + 36) / 4) - x.h) * (v > -35 ? 0.14 : 0.027);
        x.n += (sig((v + 20) / 4.2) - x.n) * (v > -30 ? 0.16 : 0.052);
        let gNa = p.nav * (i === 0 ? 1080 : i === 1 ? 265 : 112) * activation * x.h;
        if (p.circuit && i) gNa *= p.nav16;
        let gK = p.kv * (i === 0 ? 1350 : i === 1 ? 245 : 126) * x.n * x.n;
        if (l3 && !i) {
          // Persistent inward current and a slow depolarization-driven K gate
          // give the cortical cell onset sensitivity and adapting discharge.
          x.adaptation += (sig((v + 20) / 3) - x.adaptation) * dt / 430;
          gNa += p.nav * p.persistent * 0.81 * sig((v + 52) / 1.9);
          gK += p.kv * p.adaptation * 280000 * x.adaptation ** 2;
        }
        const ena = spatial ? x.ena : 50 - 26.7 * Math.log1p(x.sodium / 12);
        if (spatial) { x.gNa = gNa; x.gK = gK; }
        x.iNa = gNa * (ena - v);
        x.iK = gK * (-90 - v);
        g += gNa + gK;
        rhs += gNa * ena + ek * gK;
      } else if (x.gates) {
        channels.dendrite(x, p, m.mod);
        g += x.gNa + x.gK;
        rhs += x.gNa * x.ena + x.gK * ek;
      }
      const gCa = p.vdcc * (x.gates ? x.gates.gL + x.gates.gT :
        x.cap * (i === 3 ? 0.45 : 0.06) * sig((v + (i === 3 ? 8 : 24)) / 4.5));
      if (spatial) x.gCa = gCa;
      x.iCa = gCa * (eca - v);
      if (i === 3) c.releaseCa = c.releaseCa * 0.95 + dt * x.iCa / 100;
      g += gCa + x.sk;
      rhs += eca * gCa + ek * x.sk - x.pump;
      let glu = 0, nmda = 0, gaba = 0;
      if (x.nmda + x.ampa + x.gabaA + x.gabaB > 1e-10 || (spatial && (x.spineG || x.glutamate > 1e-5))) {
        const spill = spatial ? 0.18 * p.nmda * sat(x.glutamate, 1) * Math.min(1, m.gain) : 0;
        const open = (x.nmda + spill) / (1 + 0.28 * Math.exp(-0.062 * v));
        const gExc = open + x.ampa + (spatial ? x.spineG : 0);
        const gNMDA = open + (spatial ? x.spineNMDA : 0);
        if (spatial) {
          x.open = gNMDA; x.directNMDA = open; x.gExc = gExc;
          x.fast = x.gabaA; x.slow = x.gabaB;
          x.spineG = x.spineNMDA = 0;
        }
        nmda = -gNMDA * v;
        glu = -gExc * v;
        gaba = x.gabaA * (ecl - v) + x.gabaB * (ek - 5 - v);
        g += gExc + x.gabaA + x.gabaB;
        rhs += ecl * x.gabaA + (ek - 5) * x.gabaB;
        x.ampa *= decay[0]; x.nmda *= decay[1];
        x.gabaA *= decay[2]; x.gabaB *= decay[3];
        exc += glu;
        inh += gaba;
        nmdaCurrent += nmda;
      }
      x.syn = glu + gaba;
      if (!spatial) {
        x.caIn += dt * (x.iCa + 0.12 * Math.max(0, nmda));
        x.naIn += dt * (Math.max(0, x.iNa) + 0.75 * Math.max(0, glu));
      }
      x.g = g;
      x.rhs = rhs;
    }
    // Implicit tree solve: eliminate tips toward the soma, then back-substitute.
    for (let i = nodes.length - 1; i > 0; i--) {
      const x = nodes[i], parent = nodes[x.parent];
      const w = x.copies * x.link / x.g;
      parent.g += w * (x.g - x.link);
      parent.rhs += w * x.rhs;
    }
    let fired = false;
    c.clock += dt;
    for (let i = 0; i < nodes.length; i++) {
      const x = nodes[i];
      const v = (x.rhs + (i ? x.link * nodes[x.parent].v : 0)) / x.g;
      if (spatial) ions.integrateFlux(x, v);
      if (i < first && v >= -5 && x.v < -5) {
        x.lastAP = c.clock;
        x.spikes++;
        if (!i) fired = true;
      }
      x.v = v;
      x.peak = Math.max(x.peak, v);
    }
    if (spatial) ions.headCalcium(c);
    c.v = nodes[0].v;
    c.dend = nodes[first].v;
    c.exc = exc; c.inh = inh; c.nmdaCurrent = nmdaCurrent;
    c.ampa *= decay[0]; c.nmda *= decay[1]; c.gabaA *= decay[2]; c.gabaB *= decay[3];
    return fired;
  }

  // A 1 ms accounting interval. Ca stores are buffered amount proxies in
  // equivalent cytosolic units. Internal transfers cancel before clearance.
  function metabolism(c, p, ip3, creb) {
    if (c.sample) {
      c.ms++;
      ions.advance(c, p, ip3);
      systems.advance(c, p, creb);
      return output(c);
    }
    let ca = 0, energy = 0, area = 0;
    for (const x of c.nodes) {
      const power = x.atp;
      const pump = p.nak * power * sat(x.sodium, 0.6) * 0.005;
      x.sodium += x.naIn / (x.cap * 2700) - pump;
      x.pump = x.cap * pump * 42;
      const release = x.er * (0.001 + 0.012 * ip3 * sat(x.ca, 0.15));
      const uptake = p.mcu * 0.005 * x.ca;
      const exchange = 0.0018 * x.mito;
      const extrusion = (0.001 + 0.012 * power) * x.ca;
      const available = x.ca + x.caIn / (x.cap * 60) + release + exchange - uptake - extrusion;
      const refill = Math.min(available, p.serca * power * (0.001 + 0.014 * x.ca) * Math.max(0, 2 - x.er));
      x.er += refill - release;
      x.mito += uptake - exchange;
      x.ca = available - refill;
      const supply = p.fuel * (1 + 0.52 * sat(x.mito, 0.22));
      const cost = 0.0008 + 0.42 * pump + 0.055 * (refill + extrusion);
      x.atp = Math.max(0, Math.min(1, power + 0.000855 * supply + 0.003 * supply * (1 - power) - cost));
      x.sk = x.cap * (0.029 * p.sk * sat(x.ca, 0.34) + 0.12 * (1 - x.atp) ** 2);
      if (x.depth) {
        const recruit = c.protein * (0.84 + 0.36 * sat(x.ca, 0.3));
        x.weight += (recruit - x.weight) * 0.0007;
      }
      ca += x.ca * x.totalCap;
      energy += x.atp * x.totalCap;
      area += x.totalCap;
      x.naIn = x.caIn = 0;
    }
    const soma = c.nodes[0];
    c.atp = energy / area;
    c.calcium = 2.5 * ca / area;
    c.nuclear += (0.6 * soma.ca + 0.4 * ca / area - c.nuclear) / 240;
    c.transcript += (0.86 + 0.6 * creb * sat(c.nuclear, 0.08) - c.transcript) / 2200;
    c.protein += (p.translation * c.transcript * soma.atp - c.protein) / 4000;
    output(c);
  }

  function output(c) {
    const bouton = c.nodes[3];
    c.ready += (1 - c.ready) * bouton.atp / 300;
    // Fast local Ca at release sites, distinct from slow bulk bouton calcium.
    const fusion = 0.082 * c.ready * sat(c.releaseCa ** 3, 0.4 ** 3);
    c.ready -= fusion;
    c.released += fusion;
    c.output = c.output * 0.94 + fusion;
  }

  // Unstimulated sister branches are identical in the clamp. Solve one of
  // each depth with the correct parallel load rather than all 56 dendrites.
  function step(p, m, current, duration, firstOnly) {
    const c = create(m, true), spikes = [];
    for (let k = 0; k < duration * 10; k++) {
      if (integrate(c, p, m, current)) {
        spikes.push((k + 1) / 10);
        if (firstOnly) break;
      }
      if (k % 10 === 9) metabolism(c, p, 0, 0);
    }
    return spikes;
  }

  return { tree, distal, first, create, synapse, integrate, metabolism, step, anatomy, ions, systems };
}
const SpinyCable = makeSpinyCable();

if (typeof module !== "undefined") module.exports = SpinyCable;
