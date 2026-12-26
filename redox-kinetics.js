"use strict";

// Shared by Trace dopamine and the spatial pilot. Amounts are uM in the
// caller's reference compartment. DA transfers remain in the caller's ledger.
function makeRedoxKinetics(domains) {
  const defaults = { ...domains.defaults, competition: "qc", ph: 7.4, ascorbate: 1, gst: 1,
    turnoverHours: 13, cysteine: 50, kmGcl: 200, gcl: 1, cys: 1, cysteineCap: 0.055,
    cyclization: 0.15, reoxidation: 0.03, rearrange: 0.06 / 60, vmaxQ: 0.2,
    kmQ: 1, daqAffinity: 1, acTrapping: 0.05, conjugation: 0.05 };
  const fraction = (rate, dt) => -Math.expm1(-rate * dt);

  function initialize(o, gsh) {
    for (const key of Object.keys(defaults)) {
      if (typeof defaults[key] === "number" && !(Number.isFinite(o[key]) && o[key] >= (key === "sourceBias" ? -1 : 0)))
        throw RangeError(`Invalid ${key}`);
    }
    if (!(o.turnoverHours > 0 && o.kmGcl > 0 && o.kmQ > 0))
      throw RangeError("Invalid turnover or Michaelis constant");
    return { domains: domains.create(o), gsh, startGsh: gsh, gssg: 0, newGsh: 0, basalLoss: 0, conjugated: 0,
      freeCys: o.cysteine, startCys: o.cysteine, importedCys: 0, cysteinyl: 0,
      gsDA: 0, gsAC: 0, cyclized: 0, reoxidized: 0, rearranged: 0, reducedQ: 0, reducedAC: 0 };
  }

  const thiolRate = o => o.competition === "lab" ? 2 :
    600 * (1 + 10 ** (8.3 - 7.4)) / (1 + 10 ** (8.5 - o.ph));

  function branches(s, o) {
    if (o.competition === "lab") return {
      g: o.conjugation * s.gsh * (1 + o.gst) / 2, asc: 10 * o.ascorbate,
      cys: 0, protein: 2, cyclize: o.cyclization
    };
    if (o.competition !== "qc") throw RangeError("Unknown quinone competition");
    const ratio = (pk, ref = pk) => (1 + 10 ** (ref - 7.4)) / (1 + 10 ** (pk - o.ph));
    return { g: 4 * ratio(8.8) * s.gsh, asc: 4000 / 1.2 * ratio(4.1) * o.ascorbate,
      cys: 6 * s.freeCys * ratio(8.3),
      protein: thiolRate(o) + 6 * 0.47 / 2100 * 5000 * ratio(10.5),
      cyclize: o.cyclization * ratio(9.6) };
  }

  function mixed(s, o, b, old, formed, ac, vmax, nadph, dt) {
    const k = vmax / (o.kmQ + o.daqAffinity * (old + formed / 2) + ac);
    const kQ = k * o.daqAffinity;
    const rate = b.g + b.cys + b.asc + b.protein + b.cyclize + kQ;
    const part = fraction(rate, dt);
    const share = (old * part + formed * (1 - part / (rate * dt))) / rate;
    const budget = Math.min(nadph, vmax * dt);
    const reducedQ = Math.min(budget, share * kQ), gsDA = Math.min(s.gsh, share * b.g);
    const cys = Math.min(s.freeCys, share * b.cys);
    return { k, kQ, share, gsDA, cys, reducedQ, protein: share * b.protein };
  }

  function compete(s, o, old, formed, ac, leuko, nqo, nadph, dt) {
    // Resolve DAQ once; the slower cyclic substrates use the remaining shared
    // enzyme and cofactor budgets regardless of the intracellular geometry.
    const b = branches(s, o);
    const vmax = o.vmaxQ * nqo * nadph / (10 + nadph);
    const budget = Math.min(nadph, vmax * dt);
    const { k, kQ, share, gsDA, cys, reducedQ, protein } = s.domains ?
      domains.solve(s, o, b, thiolRate(o), old, formed, ac, vmax, nadph, dt) :
      mixed(s, o, b, old, formed, ac, vmax, nadph, dt);
    const cyclized = share * b.cyclize, asc = share * b.asc;

    // Cyclization first yields leukoaminochrome. Oxidation of that pool
    // creates the *same* aminochrome substrate as reoxidation after NQO1.
    const reoxidized = (leuko + cyclized) * fraction(o.reoxidation, dt);
    const trap = o.acTrapping * o.gst * (s.gsh - gsDA) / 2000;
    const acRate = k + trap + o.rearrange + 0.02;
    const acShare = (ac + reoxidized) * fraction(acRate, dt) / acRate;
    const reducedAC = Math.min(Math.max(0, budget - reducedQ), k * acShare);
    const gsAC = Math.min(s.gsh - gsDA, trap * acShare);
    const rearranged = o.rearrange * acShare, adduct = 0.02 * acShare;
    s.gsh -= gsDA;
    s.gsh -= gsAC;
    s.freeCys -= cys;
    s.gsDA += gsDA;
    s.gsAC += gsAC;
    s.conjugated += gsDA + gsAC;
    s.cysteinyl += cys;
    s.cyclized += cyclized;
    s.reoxidized += reoxidized;
    s.rearranged += rearranged;
    s.reducedQ += reducedQ;
    s.reducedAC += reducedAC;
    return { gsDA, gsAC, cys, asc, protein, adduct, reducedQ, reducedAC,
      reoxidized, cyclized, rearranged, kQ };
  }

  function turnover(s, o, dt) {
    // A tracer time constant constrains gross replacement, not spare capacity.
    // Export, basal turnover and GPx/GR cycling are distinct transactions.
    const tau = o.turnoverHours * 3600;
    const loss = s.gsh * fraction(1 / tau, dt);
    s.gsh -= loss;
    s.basalLoss += loss;
    const km = o.kmGcl;
    const vmax = o.gcl * s.startGsh / tau * (km + 50) / 50;
    const synthetic = vmax * s.freeCys / (km + s.freeCys);
    const made = Math.min(s.freeCys, synthetic * dt,
      Math.max(0, s.startGsh - s.gsh - 2 * s.gssg));
    s.freeCys -= made;
    s.newGsh += made;
    s.gsh += made;
    const uptake = Math.min(dt * o.cysteineCap * o.cys, Math.max(0, s.startCys - s.freeCys));
    s.freeCys += uptake;
    s.importedCys += uptake;
    return made;
  }

  function balance(s) {
    return { thiol: s.gsh + 2 * s.gssg + s.conjugated + s.basalLoss - s.newGsh - s.startGsh,
      cysteine: s.freeCys + s.cysteinyl + s.newGsh - s.importedCys - s.startCys };
  }
  function fieldBalance(s, daq) {
    if (!s.domains) return {};
    return { proteinSites: domains.balance(s.domains), intracellular: s.domains.mean - daq,
      localFlux: s.domains.maxResidual };
  }
  return { defaults, initialize, branches, thiolRate, compete, turnover, balance, fieldBalance };
}
const RedoxKinetics = makeRedoxKinetics(typeof module === "undefined" ? OxidativeDomains : require("./oxidative-domains.js"));
if (typeof module !== "undefined") module.exports = RedoxKinetics;
