"use strict";

// Units: ms, mV, pA, pF, nS. Only the extracellular DA pool is scaled as nM.
function makeStriatum() {
  const cable = typeof module === "undefined" ? SpinyCable : require("./cable.js");
  const nigra = typeof module === "undefined" ? Nigra : require("./nigra.js");
  const spines = typeof module === "undefined" ? SpineDynamics : require("./spine-dynamics.js");
  const clamp = (x, lo = 0, hi = 1) => Math.max(lo, Math.min(hi, x));
  const sat = (x, k) => x / (x + k);
  const approach = (a, b, dt, tau) => a + (b - a) * (1 - Math.exp(-dt / tau));
  const dendLeak = 3.4;
  const capacity = { reserve: 4000, ready: 800 };
  const variants = ["WT", "P187S", "R139W"];

  // Planert et al., 2013, tables 3 and 4. Step currents and ramp thresholds.
  const data = {
    D1: { rest: -79.18, threshold: -42.36, bathThreshold: -44.02,
      current: 334.9, bath: 315.2, n: 21, p: "0.020" },
    D2: { rest: -79.30, threshold: -45.37, bathThreshold: -43.11,
      current: 246.9, bath: 264.9, n: 15, p: "0.061" }
  };

  const receptor = p => p.type === "D2" ? "d2" : "d1";
  function defaults(type = "D1", sample = type === "L3" ? "l3" : "") {
    const direct = type === "D1", circuit = sample === "circuit";
    if (circuit) sample = "msn";
    return {
      type, sample, current: sample === "l3" ? 135 : direct ? 210 : 135, glut: 34, gaba: 16, tonic: 4,
      circuit, connected: true, sncCurrent: 0, sncNa: 1, sncK: 1, pace: circuit && cable.anatomy.synthetic ? 0.6 : 1,
      sncCa: 1, sncSK: 1, hcn: 1, sncD2: 1,
      pq: 1, nType: 1, nav16: 1, dendNa: 1, kv4: 1, kv7: 1, kir2: 1, cav13: 1, cav3: 1, bk: 1,
      calcineurin: 1, exocytosis: 1, endocytosis: 1, polymerize: 1, sever: 1,
      neck: 1, diffusion: 1, eaat: 1, kir4: 1, microglia: 1, oxygen: 1, glucose: 1,
      glycolysis: 1, tca: 1, ci: 1, cii: 1, ciii: 1, civ: 1, cv: 1,
      motors: 1, drp1: 1, mfn: 1, pink1: 1, damage: 0,
      adaptation: 1, persistent: 1,
      gria1: 1, dlg4: 1, arc: 1, atp1a3: 1, trafficking: 1, degradation: 1,
      eps: 10, ips: 14, egaba: -60, ampa: 1, nmda: 1, gabaA: 1, gabaB: 1,
      nav: 1, kv: 1, vdcc: 1, sk: 1, nak: 1, fuel: 1, serca: 1, mcu: 1, translation: 1,
      tyr: 1, gch: 1, qdpr: 1, th: 1, aadc: 1, vmat: 1, cav: 1, snare: 1,
      terminalPKA: 1, thBrake: 1, nqo1: 1, variant: "WT", fad: 1, fullLength: 0.55,
      stress: 0, respiration: 1, pgc: 1, nrf2: 1, psd95: 1,
      pump: 1, leak: 1, refill: 1,
      dat: 1, auto: 1, maoA: 1, maoB: 1, aldh: 1, comt: 1,
      d1: +direct, d2: +!direct, d3: 0, d4: 0, d5: 0,
      a2a: direct ? 0 : 1, m5: 1, trimer: 0, dimer: 0,
      ac: 1, pde: 1, pka: 1, darpp: 1, arr: 1, camk: 1,
      stubby: 400, mushroom: 600, age: 0, injury: 0, bdnf: 1,
      delay: 0.7, practice: 1, cue: "matched",
      ...(sample === "l3" ? { type: "L3", egaba: -72, d1: 0.4, d2: 0, a2a: 0, glut: 18, eps: 5 } : {})
    };
  }

  function terminal() {
    return { l: 140, cyt: 450, ves: 3600, ready: 600, gradient: 0.8, da: 25, feedback: 1 / 3,
      prePKA: 0.5, ser40: 0.5, quinone: 1, reduced: 2,
      ros: 0.1, atp: 1, ampk: 0, nrf2: 0, pgc: 0, tfam: 0,
      dopal: 33.75 / 1.5, dopac: 33.75 / 0.4, mt: 4.5 / 0.6,
      hva: (33.75 * 0.75 + 4.5 * 0.8) / 0.18 };
  }

  // ready is a subset of ves, not additional dopamine. Fill is dimensionless.
  function filling(t) {
    return { reserve: (t.ves - t.ready) / capacity.reserve, ready: t.ready / capacity.ready };
  }

  // Illustrative effective enzyme availability, not patient genotype penetrance.
  // The full-length R139W protein retains WT catalytic behavior in this scenario.
  function nqoCapacity(t, p) {
    const unstable = p.variant === "P187S";
    const abundance = unstable ? 0.18 : p.variant === "R139W" ? p.fullLength : 1;
    const flavin = 1.2 * sat(p.fad, unstable ? 2.5 : 0.2);
    return p.nqo1 * abundance * flavin * (1 + 0.75 * t.nrf2);
  }

  const thAvailable = (t, p) => 1 / (1 + p.thBrake * t.cyt / (180 * (1 + 8 * t.ser40)));

  // The projection neuron's soma is remote from its terminal. These slow variables
  // lump transport and expression delays; none use the receiving MSN's PKA.
  function regulation(t, p, hz, ms) {
    t.feedback = approach(t.feedback, sat(t.da, 50) * p.auto, ms, 170);
    t.prePKA = approach(t.prePKA, sat(p.terminalPKA, 0.5 + 1.5 * t.feedback), ms, 210);
    t.ser40 = approach(t.ser40, sat(t.prePKA, 0.5), ms, 650);

    const burden = sat(Math.max(0, t.quinone - 1), 5);
    const deficit = Math.max(0, 1 - t.atp);
    const excess = Math.max(0, t.ros - 0.1);
    const demand = 1 + 0.5 * Math.max(0, hz - 4) / 28;
    t.ros = approach(t.ros, 0.1 + 0.30 * p.stress + 0.45 * burden + 0.14 * deficit, ms, 1200);
    const supply = p.respiration * (1 + 0.7 * t.tfam) / (1 + 1.8 * excess);
    t.atp = approach(t.atp, clamp(supply / demand), ms, 850);
    t.ampk = approach(t.ampk, sat(deficit, 0.2), ms, 1500);
    t.nrf2 = approach(t.nrf2, p.nrf2 * sat(excess, 0.2), ms, 9000);
    t.pgc = approach(t.pgc, p.pgc * t.ampk, ms, 7000);
    t.tfam = approach(t.tfam, t.pgc, ms, 15000);
  }

  function rates(t, p, hz) {
    const bh4 = (0.6 * p.gch + 0.4 * p.qdpr) * sat(p.gch, 0.1) * 1.1;
    // The basal 0.45 au/s quinone sink is balanced by synthesis and conversion.
    const synthesis = 54.2 * p.th * 2 * sat(bh4, 1) * 2 * sat(p.tyr, 1) * 1.5 * thAvailable(t, p);
    const convert = 108.4 * p.aadc * sat(t.l, 140);
    const autoxidize = 0.001 * t.cyt * (1 + 3 * p.stress + 2 * Math.max(0, t.ros - 0.1));
    const reduce = 2 * nqoCapacity(t, p) * sat(t.quinone, 4);
    const fill = filling(t);
    // V-ATPase recharges the gradient. Each VMAT2 cycle exports two lumenal H+.
    // Constants preserve the original tonic balance at 75% fill and 80% gradient.
    const pack = 134.4 * p.vmat * 2 * sat(t.cyt, 450) * (t.gradient / 0.8) * ((1 - fill.reserve) / 0.25);
    const pump = 0.6 * p.pump * t.atp * (1 - t.gradient);
    const leak = 0.004 * p.leak * t.ves;
    const refill = 122.4 * p.refill * (fill.reserve / 0.75) * ((1 - fill.ready) / 0.25);
    const release = t.ready * hz * 0.075 * p.cav * p.snare / (1 + 1.5 * t.feedback);
    const uptake = 900 * p.dat * sat(t.da, 200);
    const oxidizeA = 0.064 * p.maoA * t.cyt, oxidizeB = 0.011 * p.maoB * t.cyt;
    const oxidize = oxidizeA + oxidizeB;
    const detox = 1.5 * p.aldh * t.dopal;
    const methyl = 0.18 * p.comt * t.da;
    const viaDopac = 0.3 * p.comt * t.dopac;
    const viaMt = 0.48 * (0.3 * p.maoA + 0.7 * p.maoB) * p.aldh * t.mt;
    return { synthesis, convert, autoxidize, reduce, pack, pump, leak, refill, release, uptake,
      oxidizeA, oxidizeB, oxidize, detox, methyl, viaDopac, viaMt };
  }

  // Well-mixed, volume-scaled amounts. Each transfer is subtracted at its source.
  function chemistry(t, p, hz, ms) {
    const h = ms / 1000;
    regulation(t, p, hz, ms);
    const flux = rates(t, p, hz);
    const { synthesis, convert, pack, pump, leak, refill, release, uptake, oxidize, detox,
      methyl, viaDopac, viaMt } = flux;
    t.gradient += h * (pump - 0.05 * t.gradient - 2 * pack / 3360);
    t.ready += h * (refill - release - 0.004 * p.leak * t.ready);
    t.l += h * (synthesis - convert);
    t.cyt += h * (convert + uptake + leak - pack - oxidize - flux.autoxidize);
    t.quinone += h * (flux.autoxidize - flux.reduce - 0.05 * t.quinone);
    t.reduced += h * (flux.reduce - 0.2 * t.reduced);
    t.ves += h * (pack - leak - release);
    t.da += h * (release - uptake - methyl - 0.62 * t.da);
    t.dopal += h * (oxidize - detox);
    t.dopac += h * (detox - viaDopac - 0.1 * t.dopac);
    t.mt += h * (methyl - viaMt - 0.12 * t.mt);
    t.hva += h * (viaDopac + viaMt - 0.18 * t.hva);
    return flux;
  }

  // In-place low-pass cascade. Infinite time gives the fixed point for a clamp.
  function signals(s, p, da, glu, calcium, ms) {
    const relax = (key, goal, tau) => {
      s[key] = approach(s[key] ?? goal, goal, ms, tau);
      return s[key];
    };
    const d1 = relax("d1", p.d1 * sat(da, 220), 65);
    const d2 = relax("d2", p.d2 * sat(da, 45), 80);
    const d3 = relax("d3", p.d3 * sat(da, 20), 100);
    const d4 = relax("d4", p.d4 * sat(da, 95), 85);
    const d5 = relax("d5", p.d5 * sat(da, 75), 65);
    const a2a = 0.48 * p.a2a;
    const m5 = p.m5 * sat(glu, 1.2);
    // Functional interaction proxies, not estimates of physical stoichiometry.
    const tri = relax("tri", p.trimer * Math.min(d2, a2a, m5), 220);
    const pair = relax("pair", p.dimer * Math.min(d1, d2), 180);
    const golf = relax("golf", d1 + 0.75 * d5 + a2a - 0.5 * pair, 55);
    const gi = relax("gi", Math.max(0, d2 + 0.7 * d3 + 0.6 * d4 - 0.7 * tri - 0.25 * pair), 50);
    const bg = relax("bg", sat(gi, 0.55), 90);
    const plc = relax("plc", 0.45 * m5 + pair + 0.55 * bg, 80);
    const ip3 = relax("ip3", plc, 90);
    const pkc = relax("pkc", sat(plc, 0.5), 150);
    const pp2b = relax("pp2b", sat(ip3, 0.38), 160);
    const ca = relax("ca", sat(calcium * (1 - 0.32 * pp2b) + 0.42 * ip3, 0.85), 55);
    const ac = relax("ac", p.ac * (0.26 + golf) / (1 + 1.9 * gi), 65);
    const camp = relax("camp", ac / (0.16 + 0.84 * p.pde), 200 / (0.25 + p.pde * 0.75));
    const pka = relax("pka", p.pka * sat(camp ** 2, 0.48 ** 2), 120);
    const darpp = relax("darpp", p.darpp * sat(pka, 0.4 + 0.35 * ca + 0.1 * pp2b), 230);
    const pp1 = relax("pp1", 1 / (1 + 3 * darpp), 100);
    const arr = relax("arr", p.arr * d2, 500);
    const akt = relax("akt", 1 / (1 + 1.8 * arr), 700);
    const gsk = relax("gsk", 1 - 0.85 * akt, 650);
    const camk = relax("camk", p.camk * sat(ca ** 2, 0.18) / (1 + pp1), 200);
    const erk = relax("erk", sat(camk * (pka + 0.5) + 0.35 * pkc, 0.35), 460);
    relax("creb", sat(erk + 0.5 * pka, 0.55), 950);
    return s;
  }

  const score = s => s.pka - 0.4 * s.pp1 - 0.18 * s.gsk + 0.12 * (s.golf - s.gi) + 0.1 * s.pair;
  const steady = (p, da) => signals({}, p, da, 0, 0, Infinity);
  const anchor = {};
  for (const type of Object.keys(data)) {
    const p = defaults(type);
    // Somatic leak fitted by bisection on 2 s steps with the full cable load.
    anchor[type] = { pka: steady(p, 25).pka, base: score(steady(p, 25)), bath: score(steady(p, 60000)),
      g0: type === "D1" ? 5.7513 : 4.0815, g1: type === "D1" ? 5.7455 : 3.9876 };
  }

  function membrane(p, s) {
    const d = data[p.type], a = anchor[p.type];
    if (p.sample === "l3") {
      const { rest, threshold } = cable.anatomy.cortical;
      return { rest, threshold, gd: 4.3, gs: 3.6, cd: 139, mod: 0,
        gain: 1, ampaRetention: 0.4 + 1.2 * sat(p.psd95, 1) };
    }
    const mod = clamp((score(s) - a.base) / (a.bath - a.base), -1.5, 1.5);
    const area = (0.65 * p.stubby + 1.4 * p.mushroom) / 1100;
    const contacts = (0.55 * p.stubby + 1.3 * p.mushroom) / 1000;
    return {
      rest: d.rest, threshold: d.threshold + mod * (d.bathThreshold - d.threshold),
      gs: a.g0 + mod * (a.g1 - a.g0), gd: dendLeak * (0.72 + 0.28 * area),
      cd: 65 * (0.6 + 0.4 * area), mod,
      // Other MAGUKs retain some AMPA receptors. No universal NMDA scaling assumed.
      ampaRetention: 0.4 + 1.2 * sat(p.psd95, 1),
      gain: contacts * clamp(1 + 0.36 * (score(s) - a.base) + 0.12 * s.camk, 0.3, 2)
    };
  }

  function step(p, m, current, duration = 2000, firstOnly = false) {
    if (p.sample) {
      const c = cable.create(m, false, p), times = [];
      const hold = p.sample === "l3" ? 80 : 0;
      for (let ms = -hold; ms < duration; ms++) {
        for (let j = 1; j <= 10; j++) {
          const ap = cable.integrate(c, p, m, ms < 0 ? 0 : current);
          if (ms < 0) c.v = c.nodes[0].v = -70;
          else if (ap) {
            times.push(ms + j / 10);
            if (firstOnly) return times;
          }
        }
        cable.metabolism(c, p, 0, 0);
      }
      return times;
    }
    return cable.step(p, m, current, duration, firstOnly);
  }

  function sweep(p, m) {
    let low = 0, high = 800;
    if (!step(p, m, high, 2000, true).length) return null;
    while (low + 1 < high) {
      const mid = (low + high) >> 1;
      if (step(p, m, mid, 2000, true).length) high = mid;
      else low = mid;
    }
    return high;
  }

  function psp(p, m, kind, hold = -56, id = kind === "eps" ? 4 : 0) {
    const c = cable.create(m, false, p);
    for (const node of c.nodes) node.v = hold;
    let current = 0;
    for (let i = 0; i < 580; i++) {
      cable.integrate(c, p, m, current);
      current += (hold - c.v) * c.nodes[0].g;
      c.nodes[0].v = hold;
    }
    const trace = [hold];
    let peak = 0, fired = false;
    for (let i = 0; i < 1600; i++) {
      if (i === 200) cable.synapse(c, p, m, kind, id);
      if (cable.integrate(c, p, m, current)) fired = true;
      if (!fired && Math.abs(c.v - hold) > Math.abs(peak)) peak = c.v - hold;
      if (i % 5 === 4) trace.push(c.v);
    }
    return { peak, fired, trace };
  }

  function create(p = defaults()) {
    const t = terminal(), s = steady(p, t.da), m = membrane(p, s);
    return { p, t, s, m, c: cable.create(m, false, p), snc: p.circuit ? nigra.create() : null,
      flux: rates(t, p, p.circuit ? 0 : p.tonic),
      time: 0, seed: 7919, glu: 0, spikes: [], burst: 0, dip: 0,
      events: { eps: -10000, ips: -10000, da: -10000, spike: -10000 } };
  }

  function fire(sim, kind, id = kind === "eps" ? 4 : 0, scale = 1, site) {
    const { c, p, m, time } = sim;
    if (kind === "burst" || kind === "dip") {
      sim.burst = kind === "burst" ? 280 : 0;
      sim.dip = kind === "dip" ? 600 : 0;
      if (!sim.snc) sim.events.da = time;
    } else {
      cable.synapse(c, p, m, kind, id, scale, site);
      if (kind === "eps") sim.glu += scale;
      sim.events[kind] = time;
    }
  }

  const random = sim => ((sim.seed = (Math.imul(1664525, sim.seed) + 1013904223) >>> 0) / 4294967296);
  const terminalHz = sim => sim.snc ? sim.snc.drive : sim.dip > 0 ? 0 : sim.p.tonic + (sim.burst > 0 ? 28 : 0);
  function volley(sim, id, distributed, scale = 1) {
    if (!sim.c.nodes[id]?.depth) throw new RangeError("Choose a dendrite");
    const targets = distributed && sim.c.sample ? cable.anatomy.targets(sim.c, id) : null;
    sim.train = { id, distributed, ms: 0, scale, targets };
  }

  function tick(sim, background = true, current = sim.p.current, sample = null, dispatch = null, pathway = null) {
    const { c, p, t, s, time } = sim;
    if (sim.train) {
      const { ms, id, distributed, scale } = sim.train;
      if (ms % 2 === 0) {
        const equivalent = 4 + (id - 4) % 7;
        if (sim.train.targets) {
          for (const j of sim.train.targets) fire(sim, "eps", j, 0.2 * scale);
        } else if (distributed) {
          for (let j = equivalent; j < c.nodes.length; j += 7) fire(sim, "eps", j, 0.2 * scale);
        } else fire(sim, "eps", id, 0.2 * scale);
      }
      if (++sim.train.ms === 24) sim.train = null;
    }
    if (background) {
      if (random(sim) < p.glut / 1000) {
        for (let j = 0; j < 8; j++) fire(sim, "eps", 4 + Math.floor(random(sim) * (c.nodes.length - 4)), 1 / 8);
      }
      if (random(sim) < p.gaba / 1000) fire(sim, "ips", random(sim) < 0.8 ? 0 :
        c.sample ? c.primary[Math.floor(random(sim) * c.primary.length)] : 4 + Math.floor(random(sim) * 8) * 7);
    }
    if (sim.snc) nigra.advance(sim.snc, p, sim.burst ? 300 : sim.dip ? -180 : 0);
    const hz = terminalHz(sim);
    if (sim.dip) sim.dip--;
    if (sim.burst) sim.burst--;
    // The pulse experiment replaces the terminal, never adds a second source.
    sim.flux = pathway ? pathway.terminal(sim, hz) : chemistry(t, p, hz, 1);
    if (sim.snc) {
      sim.snc.released += sim.flux.release / 1000;
      if (sim.flux.release > 1 && time - sim.events.da > 30) sim.events.da = time;
    }
    sim.glu *= Math.exp(-1 / 90);
    signals(s, p, t.da, sim.glu, c.calcium, 1);
    sim.m = membrane(p, s);
    for (const node of c.nodes) node.peak = -Infinity;
    for (let i = 0; i < 10; i++) {
      if (cable.integrate(c, p, sim.m, current)) {
        sim.spikes.push(time + (i + 1) / 10);
        sim.events.spike = time;
      }
      if (sample) sample(c);
    }
    cable.metabolism(c, p, s.ip3, s.creb);
    if (pathway) pathway.signaling(sim);
    if (c.molecular) spines.update(c, p, s, anchor[p.type].pka, dispatch);
    sim.time++;
    while (sim.spikes[0] <= sim.time - 1000) sim.spikes.shift();
    return c.nodes[0].peak;
  }

  // Advance only the terminal and reset fast states to a quiet, tonic condition.
  function condition(sim, seconds) {
    const { p, t } = sim;
    for (let i = 0; i < seconds * 100; i++) sim.flux = chemistry(t, p, p.tonic, 10);
    sim.s = steady(p, t.da);
    sim.m = membrane(p, sim.s);
    sim.c = cable.create(sim.m, false, p);
    if (sim.snc) sim.snc = nigra.create();
    sim.train = null;
    sim.glu = sim.burst = sim.dip = 0;
    sim.spikes = [];
    for (const k in sim.events) sim.events[k] = -10000;
  }

  // Paired counterfactuals start from identical pools and never alter the live run.
  function compareLoading(sim) {
    return [1, sim.p.vmat].map(vmat => {
      const p = { ...sim.p, vmat }, t = { ...sim.t };
      for (let i = 0; i < 6000; i++) chemistry(t, p, p.tonic, 10);
      const baseline = t.da;
      const result = { vmat, cyt: t.cyt, ves: t.ves, ...filling(t), baseline };
      let peak = baseline;
      for (let i = 0; i < 800; i++) {
        chemistry(t, p, p.tonic + (i < 280 ? 28 : 0), 1);
        peak = Math.max(peak, t.da);
      }
      return { ...result, rise: peak - baseline };
    });
  }

  function compareVariants(sim) {
    return variants.map(variant => {
      const p = { ...sim.p, variant }, t = { ...sim.t };
      for (let i = 0; i < 6000; i++) chemistry(t, p, p.tonic, 10);
      return { variant, capacity: nqoCapacity(t, p), quinone: t.quinone, ros: t.ros,
        atp: t.atp, gradient: t.gradient, da: t.da };
    });
  }

  // Compare identical pre/post trains with and without the DA cue on isolated copies.
  function trainingTrial(source, cue) {
    const p = { ...source.p };
    const key = receptor(p);
    const sim = create(p);
    sim.t = { ...source.t };
    condition(sim, 60);
    const start = 100 + Math.round(p.delay * 1000);
    const base = sim.t.da;
    let tag = 0, kinase = 0, creb = 0, occupancy = 0, paired = 0;
    for (let i = 0; i < start + 1000; i++) {
      if (i < 100 && i % 20 === 0) fire(sim, "eps");
      if (i === start && cue !== "none") fire(sim, cue);
      tick(sim, false, i < 100 && i % 20 >= 5 && i % 20 < 7 ? 3200 : 0);
      if (i < 110 && sim.events.spike === i) paired += clamp(sim.c.nmdaCurrent / 50) / 5;
      if (i < 400) tag = Math.max(tag, sim.s.camk);
      if (i >= start) {
        kinase += sim.s.pka / 1000;
        creb += sim.s.creb / 1000;
        occupancy += sim.s[key] / 1000;
      }
    }
    return { tag, kinase, creb, receptor: occupancy, base, paired };
  }

  function remodel(sim, blocks) {
    const { p } = sim;
    if (p.sample === "l3") throw new RangeError("D1/D2 remodeling applies to striatal cells only");
    const direct = p.type === "D1";
    const cue = p.cue === "matched" ? (direct ? "burst" : "dip") : p.cue;
    const trial = trainingTrial(sim, cue), control = trainingTrial(sim, "none");
    const timing = Math.exp(-(((p.delay - 0.75) / (p.delay < 0.75 ? 0.42 : 1.0)) ** 2));
    const receptor = (trial.receptor - control.receptor) * (direct ? 1 : -1);
    const kinase = trial.kinase - control.kinase;
    // Training uses matched isolated trials; building new contacts also requires
    // energy and synthesized scaffold support in the actual receiving neuron.
    const resources = sim.c.atp * clamp(sim.c.protein);
    const ltp = resources * timing * p.practice * p.bdnf * clamp(trial.paired) * (0.3 + 1.4 * sat(p.psd95, 1))
      * clamp(trial.tag * 2) * clamp(kinase * 14) * clamp(receptor * 14)
      * (0.5 + trial.creb) * (direct ? 1 : clamp(p.a2a));
    const depletion = direct ? 0 : clamp(1 - trial.base / 10);
    const loss = 0.022 * p.age + 0.04 * p.injury + 0.025 * depletion;
    const before = { stubby: p.stubby, mushroom: p.mushroom };
    let a = p.stubby, b = p.mushroom;
    for (let i = 0; i < blocks; i++) {
      const growth = ltp * (1 - 0.55 * p.age) * (1 - 0.65 * p.injury);
      a = clamp(a + growth * 22 * (1 - a / 1000) - loss * a, 0, 1000);
      b = clamp(b + growth * 29 * (1 - b / 1500) - (loss - 0.009 * p.age) * b, 0, 1500);
    }
    p.stubby = Math.round(a);
    p.mushroom = Math.round(b);
    cable.anatomy.resize(sim.c, p);
    sim.m = membrane(p, sim.s);
    return { before, blocks, cue, timing, ltp, resources, loss, depletion, kinase, receptor, base: trial.base };
  }

  return { defaults, data, receptor, create, tick, fire, chemistry, rates, terminalHz, filling, compareLoading,
    variants, nqoCapacity, thAvailable, compareVariants,
    signals, steady, membrane, condition, cable,
    volley, step, sweep, psp, remodel, clamp };
}
const Striatum = makeStriatum();

if (typeof module !== "undefined") module.exports = Striatum;
