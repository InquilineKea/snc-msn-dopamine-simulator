"use strict";

function makeSpineDynamics() {
  const clamp = x => Math.max(0, Math.min(1, x));
  // Receptor equivalents, not counted molecules. A1/2 and A2/3 are two
  // non-overlapping populations, not independent counts of GluA2 subunits.
  function pool(total) {
    return { total, recycling: 0.4 * total, surface: 0.2 * total, psd: 0.4 * total };
  }

  function initialize(site) {
    const size = Math.max(0.3, (site.head / 0.55) ** 2);
    site.mol = {
      a12: pool(60 * size), a23: pool(40 * size), nmda: pool(30 * size),
      head: site.head, width: site.width, resistance: site.resistance,
      caSum: 0, camk: 0, calcineurin: 0, pp1: 0.4, tag: 0, s845: 0,
      trkb: 0, mtor: 0, rac: 0, cdc42: 0, rho: 0, cofilin: 0.5, actin: 0.5,
      slots: 1, nGain: 1
    };
  }

  // Simultaneous transfers on a 10 ms clock. Bound outflow by the source,
  // including when multiple pathways draw from the same mobile surface pool.
  function move(r, insertion, capture, release, removal, speed) {
    const out = r.recycling * clamp(0.012 * insertion * speed);
    const unbind = r.psd * clamp(0.015 * release * speed);
    const scale = r.surface / Math.max(1, speed * (0.03 * capture + 0.024 * removal));
    const bind = scale * 0.03 * capture * speed, endo = scale * 0.024 * removal * speed;
    r.recycling += endo - out;
    r.surface += out + unbind - bind - endo;
    r.psd += bind - unbind;
  }

  // D1 trace only. Effective tag/PRP durations (120/90 min) are transferred
  // from hippocampal capture experiments, interpreted as 95% decay times.
  function memory() {
    return { tag: 0, induction: 0, protein: 0, scaffold: 0, made: 0, lost: 0, restingD1: 0 };
  }

  function coincidence(z) {
    const d1 = Math.max(0, z.local.bound - z.memory.restingD1);
    return Math.max(0, z.local.ac1 - 0.05 ** 4) * d1 * z.local.pka / (0.0001 + z.local.pka);
  }

  function capture(z, p, ca, atp, paired = coincidence(z)) {
    const m = z.memory, u = z.local, dt = 0.01;
    const tagDrive = ca * u.camk;
    m.tag += (1 - m.tag) * -Math.expm1(-dt * 12 * tagDrive);
    m.tag *= Math.exp(-dt / 2400);

    // Fast coincidence is distinct from the long-lived tag. AC1 has two
    // calcium-dependent lags; a tonic bath alone must not make new protein.
    m.induction += (1 - m.induction) * -Math.expm1(-dt * 40 * paired);
    m.induction *= Math.exp(-dt / 90);
    const made = dt * atp * p.translation * m.induction / 90;
    m.made += made;
    m.protein += made;
    const bound = Math.min(1 - m.scaffold, m.protein * -Math.expm1(-dt * m.tag / 120));
    m.protein -= bound;
    m.scaffold += bound;
    const expired = m.protein * -Math.expm1(-dt / 1800);
    const turnover = m.scaffold * -Math.expm1(-dt / 7200);
    m.protein -= expired;
    m.scaffold -= turnover;
    m.lost += expired + turnover;
    return m.scaffold;
  }

  function step(z, p, ca, reward, pp1, atp, glua1, scaffold, arc, pairedMean) {
      const stable = z.memory ? capture(z, p, ca, atp, pairedMean) : 0;
      const caM = ca * ca / (0.04 + ca * ca);
      z.calcineurin += 0.08 * (p.calcineurin * ca / (0.06 + ca) - z.calcineurin);
      if (z.local) {
        z.pp1 = z.local.pp1;
        z.camk = z.local.camk;
        z.s845 = z.local.s845;
      } else {
        z.pp1 += 0.05 * (pp1 * (1 + z.calcineurin) - z.pp1);
        const auto = 0.014 * z.camk ** 2;
        z.camk = clamp(z.camk + p.camk * (0.12 * caM + auto) * (1 - z.camk) - 0.032 * z.pp1 * z.camk);
        z.s845 += 0.07 * (reward * (1 - z.s845) - z.pp1 * z.s845);
      }
      z.tag += 0.035 * (z.camk - z.tag);
      const paired = (z.local ? z.local.s831 : z.tag) * z.s845;
      z.trkb += 0.035 * (clamp(p.bdnf * (caM + 1.8 * paired)) - z.trkb);
      z.mtor += 0.021 * (z.trkb * atp * p.translation - z.mtor);
      z.rac += 0.065 * (clamp(3 * paired + 0.12 * z.camk) - z.rac);
      z.cdc42 += 0.025 * (clamp(z.rac + z.mtor * paired) - z.cdc42);
      z.rho += 0.045 * (clamp(z.calcineurin * (1 - z.camk) + p.injury) - z.rho);
      z.cofilin += 0.06 * (clamp(0.5 + 0.5 * z.rho - 0.5 * z.rac) - z.cofilin);
      // F-actin fraction, with 1-F as the available G-actin pool.
      const grow = atp * (z.rac + z.cdc42) * (0.2 + z.mtor) * (1 - 0.7 * p.age);
      const cut = (0.3 + z.cofilin) * (z.rho + 0.25 * p.age);
      z.actin = clamp(z.actin + 0.036 * (p.polymerize * grow * (1 - z.actin) - p.sever * cut * z.actin)
        + 0.002 * (0.5 - z.actin));
      z.slots += 0.035 * (Math.min(2, p.psd95 * scaffold * (0.5 + z.actin + 0.35 * stable)) - z.slots);

      const bound = z.a12.psd + z.a23.psd;
      const initial = 0.4 * (z.a12.total + z.a23.total);
      const slots = Math.max(0, 2 * z.slots - bound / initial);
      const insert = p.exocytosis * p.trafficking * atp;
      const endo = p.endocytosis * arc * (1 + z.calcineurin);
      const loss = (1 + 1.4 * z.calcineurin + 2 * Math.max(0, 1 - z.slots)) / (1 + 0.5 * stable);
      const promotion = z.local ? paired : z.s845;
      move(z.a12, insert * glua1 * (1 + 5 * promotion), slots * (1 + 5 * paired + z.camk),
        loss / (1 + paired), endo, 1);
      move(z.a23, insert, slots * (1 + z.cdc42), loss, endo, 0.55);
      move(z.nmda, insert, z.slots, 1 + z.calcineurin, p.endocytosis, 0.3);
  }

  function apply(s) {
    const z = s.mol;
    z.caSum = 0;
    s.efficacy = (z.a12.psd + z.a23.psd) / (0.4 * (z.a12.total + z.a23.total));
    z.nGain = z.nmda.psd / (0.4 * z.nmda.total);
    const expansion = z.actin - 0.5;
    s.head = z.head * (1 + 0.9 * expansion);
    s.width = z.width * (1 + 0.65 * expansion);
    s.resistance = z.resistance * (z.width / s.width) ** 2;
  }

  function update(c, p, signals, tonicPKA, dispatch) {
    if (c.ms % 10) return;
    const reward = clamp((signals.pka - tonicPKA) * 6) * clamp(signals.darpp * 2);
    if (dispatch && dispatch(c, p, reward, signals.pp1)) return;
    for (const s of c.sites) {
      if (!s.alive) continue;
      const x = c.nodes[s.node], protein = x.localProtein;
      step(s.mol, p, s.mol.caSum / 10, reward, signals.pp1, x.atp, protein[0], protein[1], protein[2]);
      apply(s);
    }
  }
  return { initialize, update, step, apply, memory, coincidence };
}
const SpineDynamics = makeSpineDynamics();
if (typeof module !== "undefined") module.exports = SpineDynamics;
