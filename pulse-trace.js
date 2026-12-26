"use strict";

function makePulseTrace(model, pathway, spines, data, field) {
  const clamp = x => Math.max(0, Math.min(1, x));
  const arms = ["Rest", "Train", "Cue", "Paired"];
  const state = sim => sim.c.sites[sim.target];
  const response = (x, k) => x / (x + k);

  function geometry(dataset, index) {
    if (dataset === "native") return null;
    const row = ["microns", "h01"].includes(dataset) && data[dataset]?.[index];
    if (!row) throw RangeError("Unavailable cortical spine");
    const [length, width, minimum, tortuosity, integral, head, decay, escape] = row;
    return { length: length / 1000, width: width / 1000, minimum: minimum / 1000, tortuosity,
      head: head / 1000, resistance: 1.5 * integral, decay, escape };
  }

  // A measured or assumed active fraction replaces the variant and FAD model.
  function nqoCapacity(a, p) {
    return a.options.holo == null ? model.nqoCapacity(a, p) : p.nqo1 * a.options.holo;
  }

  function terminal(sim, hz) {
    const a = sim.pathway;
    const flux = pathway.advance(a, sim.p, hz, nqoCapacity(a, sim.p), 0.001, true, sim.snc.arrivals);
    sim.t.da = 1000 * pathway.external(a);
    return flux;
  }

  // Reduced local cascade on the 1 ms cable clock. The input is the actual
  // NMDA calcium pool, not a scheduled Ca pulse or a delay-dependent reward.
  function signaling(sim, kineticOccupancy) {
    const site = state(sim), u = site.mol.local, p = sim.p;
    const dt = 0.001, e = sim.pathway.field?.local ?? sim.t.da / 1000;
    const direct = p.type === "D1";
    const ligand = direct ? response(e, 1) * p.d1 : response(e, 0.01) * p.d2;
    if (kineticOccupancy === undefined && sim.kineticD1)
      u.bound += (p.d1 * response(e, 1.5) - u.bound) * -Math.expm1(-10 * (1.5 + e) * dt);
    else if (kineticOccupancy === undefined) u.bound += (ligand - u.bound) * dt / (direct ? 0.1 : 2);
    else u.bound = kineticOccupancy * (direct ? p.d1 : p.d2);
    // The cable stores buffered amounts, not free Ca measurements. The
    // reference rise and gain are illustrative; equal entry scales as 1/V.
    u.ca = 0.05 + 2 * site.calcium * (0.541 / site.head) ** 3;
    const cam = response(u.ca ** 4, 1);
    u.prime += dt * 4 * (cam - u.prime);
    u.ac1 += dt * 4 * (u.prime - u.ac1);
    const activation = direct ? clamp(3 * u.bound) : p.a2a * (1 - response(u.bound, 0.1));
    u.camp += dt * (6 * p.ac * (direct ? 4 : 1) * activation * (u.ac1 + 0.07) - 1.5 * p.pde * u.camp);
    const target = response(u.camp ** 2, 4);
    u.catalytic += dt * (target - u.catalytic) / (target > u.catalytic ? 2 : 15);
    u.pka = p.pka * u.catalytic / (1 + 3 * u.t75);
    u.t75 = clamp(u.t75 + dt * 0.01 * (1 - u.t75 - (1 + 4 * u.catalytic + 2 * cam) * u.t75));
    const pp2b = p.calcineurin * (0.2 + cam);
    const total = 50 * p.darpp;
    u.t34 = Math.max(0, Math.min(total, u.t34 + dt * (5 * u.pka * response(total - u.t34, 2.4)
      - 0.5 * pp2b * response(u.t34, 1.6))));
    const b = 2 - u.t34 - 0.005;
    u.pp1 = (b + Math.sqrt(b * b + 0.04)) / 4;
    const active = u.t286 + (1 - u.t286) * response(2 * cam, 0.2);
    u.t286 = clamp(u.t286 + dt * (6 * p.camk * (1 - u.t286) * response(2 * cam, 0.2) * active
      - 20 * u.pp1 * u.t286 / (10 + 40 * u.t286)));
    u.camk = clamp(p.camk * active);
    u.s831 = clamp(u.s831 + dt * (2 * u.camk * (1 - u.s831) - 0.5 * u.pp1 * u.s831));
    u.s845 = clamp(u.s845 + dt * (4 * u.pka * (1 - u.s845) - 0.2 * (u.pp1 + pp2b) * u.s845));
    u.glu *= Math.exp(-dt / 0.2);
    u.ecb = direct ? 0 : response(u.glu, 1) * response(u.ca ** 2, 0.09) / (1 + u.pka / 0.005);
    u.pre -= dt * 0.15 * u.ecb * (u.pre - 0.5);
  }

  function start(source, index, config) {
    if (!source.snc || !source.c.sites[index]?.alive) throw RangeError("Choose a live MSN spine");
    const sim = structuredClone(source);
    sim.target = index;
    sim.burst = sim.dip = 0;
    sim.train = null;
    sim.pathway = pathway.create(config.chemistry);
    const release = field.settings(config.release);
    if (release.mode !== "mean") sim.pathway.quanta = release;
    Object.assign(sim.p, config.parameters);
    const site = state(sim), shape = geometry(config.dataset, config.row);
    if (shape) {
      Object.assign(site, { geometry: shape, head: shape.head, length: shape.length, width: shape.width,
        neck: shape.width, resistance: shape.resistance });
    }
    // Start identical fresh receptor pools for every shape. Any remaining ionic
    // calcium from the live contact is returned to the dendrite before probing.
    sim.c.nodes[site.node].ions[3] += site.calcium;
    site.calcium = site.ampa = site.nmda = site.bound = 0;
    site.fraction = site.efficacy = 1;
    spines.initialize(site);
    if (sim.p.type === "D1" && config.capture !== false) site.mol.memory = spines.memory();
    site.mol.local = { ca: 0.05, prime: 0, ac1: 0, bound: 0, camp: 0, catalytic: 0, pka: 0,
      t34: 0, t75: 0.5, pp1: 1, t286: 0, camk: 0, s831: 0, s845: 0, glu: 0, ecb: 0, pre: 1 };
    return sim;
  }

  const hooks = { terminal, signaling };
  function tick(sim) {
    model.tick(sim, false, 0, null, null, hooks);
    if (!state(sim).alive) throw Error("The selected spine was pruned. Choose a different contact.");
  }

  // Repeat the test on the same cable state, holding only the stimulus gain
  // fixed. Keep the native test: an acute EPSP is not an AMPA-only readout.
  function fixedProbe(sim, advance = tick) {
    const copy = structuredClone(sim), ref = structuredClone(sim), site = state(copy);
    const before = site.ampa;
    copy.m.gain = 1;
    model.fire(copy, "eps", site.node, 1, copy.target);
    const conductance = site.ampa - before;
    let soma = 0;
    for (let i = 0; i < 50; i++) {
      advance(copy);
      advance(ref);
      soma = Math.max(soma, copy.c.v - ref.c.v);
    }
    return { conductance, soma };
  }

  // Isolated postsynaptic washout. No test pulse, new cortical input, or
  // ongoing presynaptic challenge. Clamps are identical across matched arms.
  function* washout(sim, bath, seconds = [600, 1800]) {
    const site = structuredClone(state(sim)), p = sim.p, z = site.mol;
    const cell = { target: 0, c: { sites: [site] }, p, pathway: { field: { local: bath } },
      kineticD1: sim.kineticD1 };
    const snapshots = [];
    let ms = 0;
    for (const end of seconds) {
      if (!Number.isInteger(end) || end * 1000 < ms) throw RangeError("Invalid washout time");
      while (ms < end * 1000) {
        const tau = site.geometry?.decay;
        site.calcium *= tau ? Math.exp(-1 / tau) :
          1 - 1 / (5 + 0.21 * site.resistance * p.neck * Math.max(0.35, site.head));
        z.caSum += site.calcium / (0.08 + site.calcium);
        signaling(cell);
        if (++ms % 10 === 0) {
          spines.step(z, p, z.caSum / 10, 0, z.local.pp1, 1, 1, 1, 1);
          spines.apply(site);
          if (ms % 100000 === 0) yield ms;
        }
      }
      snapshots.push({ seconds: end, ampa: 100 * site.efficacy, head: site.head,
        pka: z.local.pka, camk: z.local.camk, scaffold: z.memory?.scaffold ?? 0 });
    }
    return { site, snapshots };
  }

  function recovery(sim, bath, seconds) {
    const job = washout(sim, bath, seconds);
    let result;
    do { result = job.next(); } while (!result.done);
    return result.value;
  }

  function sample(sim, t, reference, baseline) {
    const a = sim.pathway, x = a.x, site = state(sim), u = site.mol.local;
    const m = a.domains;
    const node = sim.c.nodes[site.node];
    return { ms: t, SNc_mV: sim.snc.nodes[0].v, arrivals: sim.snc.arrivals - baseline.arrivals,
      TH_uM_s: sim.flux.th, BH4_uM: x.bh4, BH2_uM: x.bh2, LDOPA_uM: x.ldopa,
      cyt_uM: x.cda, ves_uM: x.vda, packed_uM: a.packed - baseline.packed,
      released_uM: a.released - baseline.release, uptake_uM: a.recycled - baseline.uptake,
      tagged_TH_uM: a.made, tagged_ves_uM: a.tag.vda, tagged_release_uM: a.taggedRelease,
      DA_nM: a.field ? 1000 * a.field.local : sim.t.da, mean_DA_nM: sim.t.da,
      ambient_turnover_uM: a.ambientTurnover - baseline.ambient,
      center_DA_nM: a.field ? 1000 * a.field.center : sim.t.da,
      fusions: a.field?.last ?? null, total_fusions: a.field?.fusions ?? null,
      tagged_DA_nM: 1000 * (a.field?.localLabel ?? a.tag.eda / pathway.profiles[a.options.profile].volume),
      DOPAL_uM: x.dopal, DOPAC_uM: x.dopac, MT3_uM: x.mt3, HVA_uM: x.hva,
      DAQ_uM: x.daq, aminochrome_uM: x.aminochrome, leuco_uM: x.leuco,
      ...(m ? { mito_DAQ_uM: m.surface, rim_DAQ_uM: m.rim, mito_thiol_adduct_uM: m.surfaceAdduct,
        bulk_thiol_adduct_uM: m.bulkAdduct, near_NQO1_DAQ_uM: m.nearReduction } : {}),
      NQO1_reduced_uM: a.reduced, GSH_uM: a.gsh, NADPH_fraction: a.nadph, peroxide_uM: a.peroxide,
      GSSG_uM: a.gssg, cysteine_uM: a.freeCys, GSH_synthesis_uM: a.newGsh, GSH_basal_loss_uM: a.basalLoss,
      GSH_ATP_demand_uM: 2 * a.newGsh, semiquinone_turns_uM: a.cycle, GR_NADPH_uM: a.gr,
      GS_DA_export_uM: a.gsDA, GS_AC_export_uM: a.gsAC, cysteinyl_DA_uM: a.cysteinyl,
      NQO1_DAQ_uM: a.reducedQ, NQO1_AC_uM: a.reducedAC, reoxidized_uM: a.reoxidized,
      quinone_adduct_uM: x.quinoneAdduct, DOPAL_adduct_uM: x.dopalAdduct, oxidized_uM: a.oxidized,
      damage_uM: pathway.damage(a), ATP_pct: 100 * a.atp, gradient: a.gradient,
      receptor: u.bound, head_Ca_proxy: u.ca, AC1: u.ac1, cAMP_uM: u.camp, PKA: u.pka,
      Thr34_uM: u.t34, Thr75: u.t75, PP1: u.pp1, CaMKII: u.camk, Thr286: u.t286,
      Ser831: u.s831, Ser845: u.s845, endocannabinoid: u.ecb, presynaptic: u.pre,
      AMPA_pct: 100 * site.efficacy, head_um: site.head, neck_MOhm: site.resistance * sim.p.neck,
      capture_tag: site.mol.memory?.tag ?? 0, free_protein: site.mol.memory?.protein ?? 0,
      captured_scaffold: site.mol.memory?.scaffold ?? 0,
      dendrite_mV: node.v, soma_mV: sim.c.v,
      probe_soma_mV: reference ? sim.c.v - reference.c.v : null,
      probe_dendrite_mV: reference ? node.v - reference.c.nodes[site.node].v : null };
  }

  // Use a fifth, short-lived clone within each arm to subtract voltage drift
  // at the test pulse. Never mistake the post-training baseline for an EPSP.
  function* run(source, index, options = {}) {
    const config = { delay: 400, dataset: "native", row: 0, condition: 60,
      cue: source.p.type === "D1" ? "burst" : "dip", ...options };
    if (!Number.isInteger(config.delay) || config.delay < -500 || config.delay > 3000 ||
        ![0, 60, 300].includes(config.condition) || !["burst", "dip"].includes(config.cue))
      throw RangeError("Invalid pulse protocol");
    const initial = start(source, index, config), a = initial.pathway, p = initial.p;
    config.release = field.settings(config.release);
    const trainAt = Math.max(0, -config.delay), cueAt = trainAt + config.delay;
    const probeAt = Math.max(trainAt + 1600, cueAt + 1200), end = probeAt + 50;
    const result = { config, probeAt, trainAt, cueAt, parameters: p, chemistry: a.options,
      id: state(initial).id, node: state(initial).node, start: source.time, arms: [] };
    if (a.domains) result.profiles = [];
    // Prescribed firing only during the explicitly separate terminal pre-run.
    for (let i = 0; i < 200 * config.condition; i++) {
      pathway.advance(a, p, 4, nqoCapacity(a, p), 0.005, false);
      if (i % 2000 === 0) yield { phase: "Conditioning terminal", fraction: 0 };
    }
    initial.t.da = 1000 * pathway.external(a);
    if (a.quanta) a.field = field.create(a.quanta, pathway.profiles[a.options.profile].volume,
      pathway.external(a), initial.snc.arrivals, a.bath);
    initial.s = model.steady(p, initial.t.da);
    initial.m = model.membrane(p, initial.s);
    for (let j = 0; j < 10000; j++) signaling(initial);
    const memory = state(initial).mol.memory;
    if (memory) memory.restingD1 = state(initial).mol.local.bound;
    const baseline = { arrivals: initial.snc.arrivals, packed: a.packed, release: a.released,
      uptake: a.recycled, ambient: a.ambientTurnover };
    const compareDistance = a.quanta?.mode === "spatial" && a.quanta.sites === 1;
    const other = config.release.distance < 2 ? 4 : 0;
    const names = compareDistance ? [...arms, `At ${other} um`] : arms;
    for (const [i, name] of names.entries()) {
      const sim = structuredClone(initial), site = state(sim);
      const rows = [], lattice = sim.pathway.field;
      const beforeTestDA = [];
      if (i === 4) lattice.options.distance = other;
      const arm = { name, rows, events: lattice?.events || [], soma: 0, dendrite: 0,
        peakDA: 0, minDA: Infinity, pkaArea: 0, camkArea: 0 };
      if (i === 3 && config.release.mode === "spatial") {
        result.slices = [];
        result.sites = lattice.sites;
      }
      let reference;
      for (let t = 0; t < end; t++) {
        const offset = t - trainAt;
        if ((i === 1 || i >= 3) && offset >= 0 && offset < 100 && offset % 20 === 0)
          model.fire(sim, "eps", site.node, 1, index);
        if (i >= 2 && t === cueAt) model.fire(sim, config.cue);
        if (t === probeAt) {
          arm.before = rows.at(-1);
          arm.gain = sim.m.gain;
          const job = washout(sim, initial.t.da / 1000);
          let step = job.next();
          while (!step.done) {
            yield { phase: `${name}: isolated washout (${step.value / 1000} s)`,
              fraction: (i + t / end) / names.length };
            step = job.next();
          }
          [arm.ten, arm.thirty] = step.value.snapshots;
          arm.fixed = fixedProbe(sim);
          reference = structuredClone(sim);
          const before = site.ampa;
          model.fire(sim, "eps", site.node, 1, index);
          arm.next = site.ampa - before;
        }
        tick(sim);
        if (reference) tick(reference);
        const da = lattice ? lattice.local * 1000 : sim.t.da;
        if (!reference) {
          beforeTestDA.push(da);
          arm.pkaArea += site.mol.local.pka / 1000;
          arm.camkArea += site.mol.local.camk / 1000;
          arm.peakDA = Math.max(arm.peakDA, da);
          arm.minDA = Math.min(arm.minDA, da);
        }
        if (lattice || (t + 1) % 5 === 0 || t + 1 === probeAt || reference) {
          const point = sample(sim, t + 1, reference, baseline);
          rows.push(point);
          if (i === 3 && result.profiles) result.profiles.push(sim.pathway.domains.q.slice());
          if (i === 3 && result.slices) result.slices.push(field.slice(lattice));
          if (reference) {
            arm.soma = Math.max(arm.soma, point.probe_soma_mV);
            arm.dendrite = Math.max(arm.dendrite, point.probe_dendrite_mV);
          }
        }
        if (t % 20 === 0) yield { phase: name, fraction: (i + t / end) / names.length, rows, lattice };
      }
      beforeTestDA.sort((a, b) => a - b);
      arm.medianDA = beforeTestDA[Math.ceil(0.5 * probeAt) - 1];
      arm.p995DA = beforeTestDA[Math.ceil(0.995 * probeAt) - 1];
      arm.peakTonic = arm.medianDA > 0 ? arm.p995DA / arm.medianDA : null;
      arm.residuals = pathway.residuals(sim.pathway);
      if (!Object.values(arm.residuals).every(v => Math.abs(v) < 1e-7) ||
          ![...Object.values(sim.pathway.x), ...Object.values(sim.pathway.tag)].every(v => v >= 0 && Number.isFinite(v)) ||
          !rows.every(row => Object.values(row).every(v => v === null || Number.isFinite(v))))
        throw Error(`${name}: balance or numerical check failed`);
      result.arms.push(arm);
    }
    return result;
  }

  function csv(result) {
    const columns = Object.keys(result.arms[0].rows[0]);
    const rows = [["arm", ...columns]];
    for (const arm of result.arms) for (const r of arm.rows) rows.push([arm.name, ...columns.map(k => r[k])]);
    rows.push([], ["parameter", "value"], ...Object.entries({ version: pathway.version, lean: data.lean,
      lab: data.lab, geometry: data.geometry, anatomy: model.cable.anatomy.synthetic ? "generated" : "research",
      source_ms: result.start, site: result.id, branch: result.node, delay_ms: result.config.delay,
      cue: result.config.cue, conditioning_s: result.config.condition, train_ms: result.trainAt, probe_ms: result.probeAt,
      capture_enabled: result.parameters.type === "D1" && result.config.capture !== false,
      dataset: result.config.dataset, geometry_row_1based: result.config.dataset === "native" ? "" : result.config.row + 1,
      ...result.chemistry, ...result.config.release, ...result.parameters }));
    rows.push([], ["arm", "probe_AMPA_nS", "peak_soma_difference_mV", "peak_dendrite_difference_mV",
      "acute_input_gain", "fixed_gain_AMPA_nS", "fixed_gain_soma_mV", "PKA_s", "CaMKII_s",
      "washout_AMPA_10min_pct", "washout_AMPA_30min_pct", "scaffold_10min", "scaffold_30min",
      "P50_nM", "P99.5_nM", "P99.5_over_P50",
      ...Object.keys(result.arms[0].residuals).map(key => `${key}_error_uM`)]);
    for (const arm of result.arms) rows.push([arm.name, arm.next, arm.soma, arm.dendrite,
      arm.gain, arm.fixed.conductance, arm.fixed.soma, arm.pkaArea, arm.camkArea,
      arm.ten.ampa, arm.thirty.ampa, arm.ten.scaffold, arm.thirty.scaffold,
      arm.medianDA, arm.p995DA, arm.peakTonic, ...Object.values(arm.residuals)]);
    if (result.config.release.mode !== "mean") {
      rows.push([], ["arm", "arrival_ms", "probability", "molecules_per_fusion", "fusion_count", "voxel_indices_xyz_flat"]);
      const sites = field.create(result.config.release, 1, 0).sites;
      for (const arm of result.arms) for (const e of arm.events)
        rows.push([arm.name, e.ms, e.probability, e.quantum, e.sites.length, e.sites.map(j => sites[j]).join(";")]);
    }
    if (result.profiles) {
      const n = result.chemistry.shells;
      rows.push([], ["paired_ms", ...Array.from({ length: n }, (_, i) =>
        `DAQ_uM_${+((i + 0.5) * 200 / n).toFixed(3)}nm_from_mito`)]);
      result.profiles.forEach((q, i) => rows.push([result.arms[3].rows[i].ms, ...q]));
    }
    return rows.map(row => row.join(",")).join("\r\n");
  }
  return { geometry, start, tick, signaling, fixedProbe, recovery, run, csv, nqoCapacity };
}

const PulseTrace = typeof module === "undefined" ?
  makePulseTrace(Striatum, DopaminePathway, SpineDynamics, PathwayData, ReleaseField) :
  makePulseTrace(require("./model.js"), require("./dopamine-pathway.js"), require("./spine-dynamics.js"),
    require("./sources/pathway-data.js"), require("./release-field.js"));
if (typeof module !== "undefined") module.exports = PulseTrace;
