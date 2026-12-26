"use strict";

// All transfers use uM equivalents in one reference volume and seconds.
// Only extracellular concentration divides by the extracellular volume share.
function makeDopaminePathway(data, field, kinetics) {
  const k = data.rates;
  const profiles = {
    best: { volume: 1, vmax: k.vmaxDAT, km: k.kDAT, release: k.pRel, loss: k.krem },
    striatal: { volume: 0.21, vmax: 4.1, km: 0.21, release: 0.06 * 3000 * 0.104 / (602.2 * 60.7), loss: 0.007 }
  };
  const defaults = { ...kinetics.defaults, profile: "best", competition: "lab", gsh: 1, regeneration: 1,
    repair: 1, feedback: 1, oxidation: 1, tonicNM: 0 };
  const pools = ["ldopa", "cda", "vda", "eda", "dopal", "dopac", "mt3", "hva", "daq",
    "aminochrome", "leuco", "quinoneAdduct", "dopalAdduct"];
  const sum = x => pools.reduce((a, key) => a + x[key], 0);
  const mm = (v, km, s) => v * s / (km + s);
  const si = (v, km, ki, s) => v * s / (km + s + s * s / ki);
  const hill = (ec, s, n) => 1 / (1 + (s / ec) ** n);
  const fraction = (rate, dt) => -Math.expm1(-rate * dt);
  const approach = (x, y, rate, dt) => x + (y - x) * fraction(rate, dt);
  const external = state => state.bath + state.x.eda / profiles[state.options.profile].volume;
  const damage = s => s.x.quinoneAdduct + s.x.dopalAdduct + s.oxidized;

  function create(settings = {}) {
    const options = { ...defaults, ...settings };
    if (!Object.hasOwn(profiles, options.profile) || !["lab", "qc"].includes(options.competition))
      throw RangeError("Unknown terminal profile");
    for (const key of Object.keys(defaults)) {
      if (!Object.hasOwn(kinetics.defaults, key) && typeof defaults[key] === "number" &&
          !(Number.isFinite(options[key]) && options[key] >= 0))
        throw RangeError(`Invalid ${key}`);
    }
    if (options.holo != null && !(Number.isFinite(options.holo) && options.holo >= 0 && options.holo <= 1))
      throw RangeError("Invalid active NQO1 fraction");
    const tag = Object.fromEntries(pools.map(key => [key, 0]));
    const x = { ...tag, ...data.initial };
    const bath = options.tonicNM / 1000;
    x.eda = bath ? 0 : x.eda * profiles[options.profile].volume;
    return { options, x, tag, initial: sum(x), initialTyr: x.tyr + x.tyrpool, pterin: x.bh4 + x.bh2,
      bath, ambientTurnover: 0,
      th: 0, made: 0, imported: 0, catabolized: 0, exported: 0, taggedExport: 0,
      released: 0, taggedRelease: 0, packed: 0, recycled: 0, reduced: 0,
      ...kinetics.initialize(options, 2000 * options.gsh), nadph: 1, replenished: 0, gr: 0,
      prx: 0, cycle: 0, peroxide: 0, oxidized: 0, repaired: 0,
      nrf2: 0, atp: 1, gradient: 1, available: 1 };
  }

  // Rates in uM/s. Lean Dopa.Rates forms, plus the circuit's release machinery.
  function rates(s, p, hz) {
    const { x, options } = s, profile = profiles[options.profile];
    const e = external(s), ligand = e * p.auto;
    const excess = x.eda / profile.volume;
    const feedback = k.d2min + k.d2span * hill(k.d2ec, ligand, 4);
    const d2release = k.d2relMin + k.d2relSpan * hill(k.d2relEC, ligand, 1);
    const apparent = k.kTyr * (1 + p.thBrake * x.cda / k.kiCda);
    const th = si(k.vmaxTH * p.th, apparent, k.kiTyrSub, x.tyr) *
      feedback * mm(1, k.kBh4, x.bh4) * p.gch;
    const active = p.cav * p.snare * s.available * d2release;
    const fusion = active * Math.min(2, (0.6 * p.pq + 0.4 * p.nType) ** 3);
    return {
      th, recycle: mm(k.vmaxDRR * p.qdpr, k.kBh2, x.bh2),
      aadc: mm(k.vmaxAADC * p.aadc, k.kAADC, x.ldopa),
      pack: mm(k.vmaxMAT * p.vmat * s.gradient, k.kMAT, x.cda),
      leak: k.kout * p.leak * x.vda,
      fusion, release: s.quanta ? hz * field.expected(s.quanta, x.vda, fusion) : x.vda * hz * profile.release * active,
      uptake: x.eda * field.slope(profile.vmax * p.dat, profile.km, s.bath, excess),
      mao: mm(k.vmaxMAOA * p.maoA, k.kMAOA, x.cda) + mm(k.vmaxMAOB * p.maoB, k.kMAOB, x.cda),
      aldh: mm(k.vmaxALDH * p.aldh, k.kALDH, x.dopal),
      comt: x.eda * field.slope(k.vmaxCOMT * p.comt, k.kCOMT, s.bath, excess),
      ambient: profile.volume * (mm(profile.vmax * p.dat, profile.km, s.bath) +
        mm(k.vmaxCOMT * p.comt, k.kCOMT, s.bath) + profile.loss * s.bath),
      viaDopac: mm(k.vmaxCOMTd * p.comt, k.kCOMTd, x.dopac),
      viaMt: mm(k.vmaxMAOm * (p.maoA + p.maoB) / 2, k.kMAOm, x.mt3),
      loss: profile.loss * x.eda, oxidation: 0.001 * options.oxidation * (1 + 3 * p.stress) * x.cda
    };
  }

  // Pseudo-first-order exits, s^-1. The optional chemistry screen uses only
  // the competition network, never energy differences as cellular rates.
  function branches(s) {
    return kinetics.branches(s, s.options);
  }

  // Move a proportional passive label with *each* transfer. The label marks
  // carbon entering L-DOPA since the pulse, not all DA present at release.
  function move(s, from, to, amount) {
    const { x, tag } = s;
    const q = Math.min(x[from], amount);
    const label = x[from] ? tag[from] * (q / x[from]) : 0;
    x[from] -= q;
    tag[from] -= label;
    if (to) {
      x[to] += q;
      tag[to] += label;
    } else {
      s.exported += q;
      s.taggedExport += label;
    }
    if (from === "vda" && to === "eda") s.taggedRelease += label;
    return q;
  }

  function advance(s, p, hz, nqo, dt = 0.001, label = true, arrivals = 0) {
    if (s.field && dt !== 0.001) throw RangeError("The release lattice uses a 1 ms clock");
    const { x, options: o } = s, r = rates(s, p, hz);
    s.ambientTurnover += r.ambient * dt;
    const supply = dt * k.vTyrIn * p.tyr;
    const exchange = dt * (x.tyr * k.k1 - x.tyrpool * k.km1);
    const cat = dt * k.kTyrCat * x.tyr, out = dt * k.kPoolOut * x.tyrpool;
    const th = Math.min(dt * r.th, x.tyr - cat - Math.max(0, exchange), x.bh4);
    const recycle = Math.min(x.bh2, dt * r.recycle);
    x.tyr += supply - exchange - cat - th;
    x.tyrpool += exchange - out;
    s.imported += supply;
    s.catabolized += cat + out;
    x.bh4 += recycle - th;
    x.bh2 += th - recycle;
    x.ldopa += th;
    s.th += th;
    if (label) { s.tag.ldopa += th; s.made += th; }
    const transfer = (from, to, rate) => move(s, from, to, dt * rate);
    transfer("ldopa", "cda", r.aadc);
    s.packed += transfer("cda", "vda", r.pack);
    transfer("vda", "cda", r.leak);
    let release;
    if (s.field) {
      // The lattice owns the extracellular pool. Return local uptake to the
      // terminal once, not again via the volume-averaged clearance equations.
      const profile = profiles[o.profile];
      const f = field.step(s.field, arrivals, r.fusion, x.vda, s.tag.vda, {
        vmax: profile.vmax * p.dat, km: profile.km, comt: k.vmaxCOMT * p.comt,
        kCOMT: k.kCOMT, loss: profile.loss
      });
      release = f.release;
      x.vda -= release; s.tag.vda -= f.tagged;
      s.taggedRelease += f.tagged;
      x.cda += f.uptake; s.tag.cda += f.taggedUptake;
      x.mt3 += f.methyl; s.tag.mt3 += f.taggedMethyl;
      s.exported += f.loss; s.taggedExport += f.taggedLoss;
      x.eda = f.remaining; s.tag.eda = f.taggedRemaining;
      s.recycled += f.uptake;
      r.uptake = f.uptake / dt; r.comt = f.methyl / dt; r.loss = f.loss / dt;
    } else {
      release = transfer("vda", "eda", r.release);
      s.recycled += transfer("eda", "cda", r.uptake);
      transfer("eda", "mt3", r.comt);
      transfer("eda", null, r.loss);
    }
    s.released += release;
    const mao = transfer("cda", "dopal", r.mao);
    transfer("dopal", "dopac", r.aldh);
    transfer("dopac", "hva", r.viaDopac);
    const mt = transfer("mt3", "hva", r.viaMt);
    transfer("dopac", null, k.kdoOut * x.dopac);
    transfer("mt3", null, k.kmtOut * x.mt3);
    transfer("hva", null, k.khva * x.hva);
    transfer("dopal", "dopalAdduct", 0.001 * x.dopal);

    // The QC lifetime can be shorter than a cable step. Integrate the frozen
    // total hazard with a constant source, then divide the reacted amount.
    const old = x.daq, formed = transfer("cda", "daq", r.oxidation);
    const b = kinetics.compete(s, o, old, formed, x.aminochrome, x.leuco, nqo, 100 * s.nadph, dt);
    move(s, "daq", null, b.gsDA + b.cys);
    move(s, "daq", "cda", b.asc + b.reducedQ);
    move(s, "daq", "quinoneAdduct", b.protein);
    move(s, "daq", "leuco", b.cyclized);
    move(s, "leuco", "aminochrome", b.reoxidized);
    move(s, "aminochrome", "leuco", b.reducedAC);
    move(s, "aminochrome", null, b.gsAC + b.rearranged);
    move(s, "aminochrome", "quinoneAdduct", b.adduct);
    const reduced = b.reducedQ + b.reducedAC;
    s.reduced += reduced;
    const turns = Math.min(2 * Math.max(0, 100 * s.nadph - reduced), 0.05 * dt * (x.daq + x.aminochrome));
    s.cycle += turns;
    s.peroxide += mao + mt + formed + b.reoxidized + turns / 2 + dt * 0.002 * (1 - s.atp);
    const gpx = 0.4 * s.gsh / 2000;
    const prx = 1.5 * s.nadph;
    const detox = gpx + prx + 0.1 + 0.001;
    const reacted = s.peroxide * fraction(detox, dt) / detox;
    const used = Math.min(reacted * gpx, s.gsh / 2);
    const available = Math.max(0, 100 * s.nadph - reduced - turns / 2);
    const prxUsed = Math.min(available, reacted * prx);
    s.peroxide -= reacted * 0.101 + prxUsed + used;
    s.gssg += used;
    const gr = Math.min(s.gssg, available - prxUsed, dt * mm(2, 1, s.gssg) * mm(1, 10, available));
    s.gssg -= gr;
    s.gsh += 2 * (gr - used);
    kinetics.turnover(s, o, dt);
    s.gr += gr;
    s.prx += prxUsed;
    const remaining = available - prxUsed - gr;
    s.nadph = approach(remaining / 100, 1, 0.02 * o.regeneration, dt);
    s.replenished += 100 * s.nadph - remaining;
    s.oxidized += 0.001 * reacted;
    const repair = fraction(Math.LN2 * o.repair * s.atp / 21600, dt);
    s.repaired += damage(s) * repair;
    move(s, "quinoneAdduct", null, x.quinoneAdduct * repair);
    move(s, "dopalAdduct", null, x.dopalAdduct * repair);
    s.oxidized *= 1 - repair;
    // This feedback is a switchable hypothesis, not a measured injury curve.
    const burden = o.feedback * (damage(s) + s.peroxide);
    s.atp = approach(s.atp, Math.min(1, p.respiration / (1 + burden)), 0.25, dt);
    s.nrf2 = approach(s.nrf2, p.nrf2 * s.peroxide / (0.1 + s.peroxide), 0.02, dt);
    s.gradient = approach(s.gradient, Math.min(1, p.pump * s.atp), 0.6, dt);
    s.available = approach(Math.max(0, s.available - release / 2), 1, 0.5 * p.refill, dt);
    return { ...r, release: release / dt };
  }

  function residuals(s) {
    return { mass: sum(s.x) + s.exported - s.th - s.initial, tracer: sum(s.tag) + s.taggedExport - s.made,
      reducing: 100 * (s.nadph - 1) - s.replenished + s.reduced + s.cycle / 2 + s.gr + s.prx,
      ...kinetics.balance(s), ...kinetics.fieldBalance(s, s.x.daq),
      pterin: s.x.bh4 + s.x.bh2 - s.pterin,
      tyrosine: s.x.tyr + s.x.tyrpool + s.catabolized + s.th - s.imported - s.initialTyr };
  }
  return { version: "1.2.0", profiles, defaults, create, external, rates, advance, branches, damage,
    residuals, mm, si, hill };
}

const DopaminePathway = typeof module === "undefined" ? makeDopaminePathway(PathwayData, ReleaseField, RedoxKinetics) :
  makeDopaminePathway(require("./sources/pathway-data.js"), require("./release-field.js"), require("./redox-kinetics.js"));
if (typeof module !== "undefined") module.exports = DopaminePathway;
