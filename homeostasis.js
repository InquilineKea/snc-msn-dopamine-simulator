"use strict";

function makeHomeostasis() {
  const anatomy = typeof module === "undefined" ? Anatomy : require("./anatomy.js");
  const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
  const units = 0.01036427; // pA ms to mM um^3 for a monovalent ion.
  const names = ["Na", "K", "Cl", "Ca"];
  const cyt = [12, 140, 12, 0], bath = [145, 4, 120, 1.4];
  function initialize(c, p) {
    for (const x of c.nodes) {
      const volume = Math.max(5, Math.PI * x.diameter ** 2 * x.length / 4);
      x.volume = x.id === 0 ? Math.PI * x.diameter ** 3 / 6 : volume;
      x.space = Math.max(10, x.volume * 0.45);
      x.ions = cyt.map(v => v * x.volume);
      x.outside = bath.map(v => v * x.space);
      x.buffer = 3 * x.space;
      x.erPool = x.volume * 0.05;
      x.mitoPool = 0;
      x.excess = x.tracer = x.glutamate = x.alarm = x.c3 = x.astroGlu = 0;
      x.ena = 50; x.ek = -90; x.eca = 110; x.ecl = p.egaba;
      x.leakShift = x.spineG = x.spineNMDA = x.spineDrive = 0;
      x.dNa = x.dK = x.dCl = x.dCa = 0;
      x.capacity = Math.max(0.1, x.cap);
      if (x.parent >= 0) {
        const up = c.nodes[x.parent];
        const span = Math.max(3, (x.length + up.length) / 2);
        x.exchange = Math.min(0.08, 1.2 / (span * span)) * Math.min(x.volume, up.volume);
        x.mix = Math.min(0.1, 1.8 / (span * span)) * Math.min(x.space, up.space);
      }
    }
    anatomy.populate(c, p);
    c.neighbors = anatomy.geometry(c.sample).neighbors.map(({ i, j, separation }) => ({
      i, j, mix: Math.min(c.nodes[i].space, c.nodes[j].space) * 0.6 / Math.max(36, separation ** 2)
    }));
    c.glia = { glutamate: 0, buffered: 0, alert: 0, pruned: 0, uptake: 0, target: 4 };
    c.initialIons = totals(c);
  }

  function totals(c) {
    const sum = [0, 0, 0, 0];
    for (const x of c.nodes) {
      for (let k = 0; k < 4; k++) sum[k] += x.ions[k] + x.outside[k];
      sum[1] += x.buffer;
      sum[3] += x.erPool + x.mitoPool;
    }
    for (const s of c.sites) sum[3] += s.calcium;
    return sum;
  }

  // All membrane and store transfers are debited at their origin. Injection
  // is an external current, not an unreported bolus of one of these species.
  function transfer(x, k, amount) {
    const y = clamp(amount, -x.ions[k], x.outside[k]);
    x.ions[k] += y;
    x.outside[k] -= y;
  }

  function activate(c, x, ampa, nmda, site, drive) {
    if (!x.sites.length) return false;
    const index = site === undefined ? x.sites[(x.nextSite || 0) % x.sites.length] : site;
    const s = c.sites[index];
    if (!s?.alive || s.node !== x.id) return false;
    const local = s.mol?.local;
    if (local) {
      drive *= local.pre;
      ampa *= local.pre;
      nmda *= local.pre;
      local.glu += drive;
    }
    if (site === undefined) x.nextSite = (x.nextSite || 0) + 1;
    if (!s.active) { c.active.push(index); s.active = true; }
    s.ampa += ampa * s.efficacy;
    s.nmda += nmda * (s.mol ? s.mol.nGain : 1);
    s.last = c.clock;
    x.glutamate += drive;
    return true;
  }

  // Quasi-steady head voltage: eliminate the neck resistor in series with
  // the head conductance. Quiescent spines follow the parent without a solve.
  function heads(c, p) {
    for (const i of c.active) {
      const s = c.sites[i], x = c.nodes[s.node];
      const open = s.nmda / (1 + 0.28 * Math.exp(-0.062 * x.v * s.fraction));
      const total = open + s.ampa;
      s.fraction = 1 / (1 + total * s.resistance * p.neck / 1000);
      s.bound = open * s.fraction;
      x.spineG += total * s.fraction;
      x.spineNMDA += s.bound;
      s.ampa *= 0.971832875;
      s.nmda *= 0.998530492;
    }
  }

  function headCalcium(c) {
    for (const i of c.active) {
      const s = c.sites[i], x = c.nodes[s.node];
      const entry = Math.min(x.outside[3], Math.max(0, -x.v * s.bound) * 0.1 * 0.12 * units / 2);
      x.outside[3] -= entry;
      s.calcium += entry;
    }
  }

  function spineExchange(c, p) {
    let keep = 0;
    for (const i of c.active) {
      const s = c.sites[i], x = c.nodes[s.node];
      const em = s.geometry;
      // A measured shape supplies modeled removal and partition, not a second
      // Ca source. Pumped calcium goes back outside; only neck escape enters shaft.
      const escape = em ? s.calcium * -Math.expm1(-1 / em.decay) :
        s.calcium / (5 + 0.21 * s.resistance * p.neck * Math.max(0.35, s.head));
      s.calcium -= escape;
      const pumped = em ? escape * (1 - em.escape) : 0;
      x.ions[3] += escape - pumped;
      if (em) x.outside[3] += pumped;
      const activity = s.calcium / (0.08 + s.calcium);
      if (s.mol) s.mol.caSum += activity;
      else s.efficacy += (x.weight * (1 + 0.45 * activity) - s.efficacy) / 480;
      if (s.alive && (s.ampa + s.nmda > 1e-5 || s.calcium > 1e-8)) c.active[keep++] = i;
      else {
        x.ions[3] += s.calcium;
        s.calcium = s.ampa = s.nmda = 0;
        s.active = false;
        s.fraction = 1;
      }
    }
    c.active.length = keep;
  }

  // Inward current is positive. Cl has negative valence. The cable leak is
  // represented by an effective K conductance; head calcium is counted above.
  function integrateFlux(x, v) {
    x.iNa = x.gNa * (x.ena - v);
    x.iK = x.gK * (x.ek - v);
    x.iCa = x.gCa * (x.eca - v);
    const nmda = Math.max(0, -x.open * v) * 0.12;
    x.dNa += 0.1 * (x.iNa - x.gExc * v - nmda);
    x.dK += 0.1 * (x.iK + x.sk * (x.ek - v) + x.leakG * (x.leakE - v) + x.slow * (x.ek - 5 - v));
    x.dCl -= 0.1 * x.fast * (x.ecl - v);
    x.dCa += 0.1 * (x.iCa + Math.max(0, -x.directNMDA * v) * 0.12);
  }

  function extracellular(x, y, exchange, p) {
    const outside = p.diffusion * exchange;
    for (let k = 0; k < 4; k++) {
      const r = outside * (x.outside[k] / x.space - y.outside[k] / y.space);
      x.outside[k] -= r; y.outside[k] += r;
    }
    const glu = outside * (x.glutamate / x.space - y.glutamate / y.space);
    x.glutamate -= glu; y.glutamate += glu;
    const danger = outside * (x.alarm / x.space - y.alarm / y.space);
    x.alarm -= danger; y.alarm += danger;
    const redistribution = p.kir4 * exchange * (x.buffer / x.space - y.buffer / y.space);
    x.buffer -= redistribution; y.buffer += redistribution;
  }

  function diffuse(c, p) {
    for (let i = 1; i < c.nodes.length; i++) {
      const x = c.nodes[i], y = c.nodes[x.parent];
      const inside = p.diffusion * x.exchange;
      for (let k = 0; k < 4; k++) {
        const q = inside * (x.ions[k] / x.volume - y.ions[k] / y.volume) * (k === 3 ? 0.08 : 1);
        x.ions[k] -= q; y.ions[k] += q;
      }
      const dye = inside * (x.tracer / x.volume - y.tracer / y.volume);
      x.tracer -= dye; y.tracer += dye;
      extracellular(x, y, x.mix, p);
    }
    for (const { i, j, mix } of c.neighbors) extracellular(c.nodes[i], c.nodes[j], mix, p);
  }

  function advance(c, p, ip3) {
    spineExchange(c, p);
    diffuse(c, p);
    let glutamate = 0, buffered = 0, alert = 0, uptake = 0;
    for (const x of c.nodes) {
      const vi = x.volume, ve = x.space;
      transfer(x, 0, units * x.dNa);
      transfer(x, 1, units * x.dK);
      transfer(x, 2, units * x.dCl);
      transfer(x, 3, units * x.dCa / 2);
      x.dNa = x.dK = x.dCl = x.dCa = 0;
      const load = Math.max(0, x.ions[0] - 12 * vi);
      const cycles = Math.min(load / 3, x.outside[1] / 2, x.atp * p.nak * x.localProtein[3] * 0.0012 * vi * load / (load + 0.22 * vi));
      transfer(x, 0, -3 * cycles);
      transfer(x, 1, 2 * cycles);
      x.pump = cycles / units;
      const cotransport = clamp((x.ions[2] - 12 * vi) * 0.001 * x.atp, -Math.min(x.outside[1], x.outside[2]), Math.min(x.ions[1], x.ions[2]));
      transfer(x, 1, -cotransport);
      transfer(x, 2, -cotransport);
      const release = x.erPool * (0.0003 + 0.003 * ip3 * x.ca / (x.ca + 0.2));
      const refill = Math.min(x.ions[3], p.serca * x.atp * x.ions[3] * 0.012 * Math.max(0, 2 - x.er));
      const mcu = p.mcu * 0.005 * (x.ions[3] - refill) * Math.min(1, x.mitoPower);
      const efflux = x.mitoPool * 0.0018;
      x.erPool += refill - release;
      x.mitoPool += mcu - efflux;
      x.ions[3] += release - refill + efflux - mcu;
      const clear = x.ions[3] * (0.001 + x.atp * 0.011);
      transfer(x, 3, -clear);
      x.ca = 20 * x.ions[3] / vi;
      x.er = 20 * x.erPool / vi;
      x.mito = 20 * x.mitoPool / vi;
      x.sodium = x.ions[0] / vi - 12;
      x.work = (cycles + 0.5 * refill + clear) / vi;

      const absorb = clamp((x.outside[1] - 4 * ve) * p.kir4 * 0.016, -x.buffer, Math.min(x.outside[1], 18 * ve - x.buffer));
      x.buffer += absorb;
      x.outside[1] -= absorb;
      const eaat = 0.075 * p.eaat * x.glutamate;
      x.glutamate -= eaat;
      x.astroGlu += eaat - x.astroGlu * 0.007;
      x.alarm += 0.001 * (Math.max(0, 0.55 - x.atp) + p.injury - x.alarm);
      x.c3 += (Math.min(1, p.microglia * x.alarm) - x.c3) * 0.002;
      if (x.c3 > alert && x.sites.length) { c.glia.target = x.id; alert = x.c3; }
      glutamate += x.glutamate; buffered += x.buffer - 3 * ve; uptake += eaat;
      const shift = (k, sign) => sign * 26.7 * Math.log(clamp(x.outside[k] * vi * cyt[k] /
        (ve * bath[k] * Math.max(x.ions[k], 1e-9)), 0.2, 5));
      x.ena = 50 + shift(0, 1);
      x.ek = -90 + shift(1, 1);
      x.ecl = p.egaba + shift(2, -1);
      x.eca = 110 + 13.35 * Math.log(clamp(x.outside[3] / (1.4 * ve * (1 + x.ca)), 0.05, 3));
      x.leakShift = 0.55 * (x.ek + 90);
    }
    Object.assign(c.glia, { glutamate, buffered, uptake, alert });
    const target = c.nodes[c.glia.target];
    if (alert > 0.55 && c.ms % 300 === 0 && target.sites.length) {
      const s = c.sites[target.sites.reduce((a, b) => c.sites[a].last <= c.sites[b].last ? a : b)];
      s.pruned = true;
      anatomy.remove(c, s);
      c.glia.pruned++;
      if (c.sample === "msn") [p.stubby, p.mushroom] = c.counts;
    }
  }
  return { initialize, names, totals, advance, activate, heads, headCalcium, integrateFlux };
}
const Homeostasis = makeHomeostasis();
if (typeof module !== "undefined") module.exports = Homeostasis;
