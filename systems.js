"use strict";

// Organelles are tracked separately. Substrate and redox pools are mixed
// within each cable section, not across the cell or the incoming DA terminal.
function makeCellSystems() {
  const sat = (v, k) => v / (v + k);
  const clamp = v => Math.max(0, Math.min(1, v));
  const genes = ["gria1", "dlg4", "arc", "atp1a3"];
  const random = c => (c.orgSeed = (1664525 * c.orgSeed + 1013904223) >>> 0) / 4294967296;
  function initialize(c) {
    c.orgSeed = 6492;
    c.organelles = [];
    c.turnover = { moves: 0, fissions: 0, fusions: 0, cleared: 0, removedMass: 0 };
    c.genes = genes.map(key => ({ key, rna: 1, bound: 1, cargo: 1, delivered: 1, degraded: 0 }));
    for (const x of c.nodes) {
      x.mitoPower = 1;
      x.localProtein = [1, 1, 1, 1];
      x.bio = { glucose: 0.2, hexose: 0.04, triose: 0.06, pyruvate: 0.08, acetyl: 0.05,
        citrate: 0.06, alphaKG: 0.04, succinate: 0.04, malate: 0.04, oaa: 0.12, nadh: 0.28, fadh: 0.1,
        q: 0.35, cytC: 0.35, gradient: 0.38, oxygen: 0.4, glycolysis: 0.04, tca: 0.08,
        ci: 0.4, cii: 0.08, ciii: 0.48, civ: 0.48, cv: 1, production: 1, demand: 0 };
      const count = x.id === 0 ? 12 : Math.max(1, Math.ceil(x.length / 31));
      x.baselineMass = count;
      for (let j = 0; j < count; j++) {
        c.organelles.push({ id: c.organelles.length + 1, node: x.id, pos: (j + 0.5) / count,
          dir: random(c) < 0.5 ? 1 : -1, mass: 1, damage: 0, tag: 0 });
      }
    }
    c.nextId = c.organelles.length + 1;
  }

  function traffic(c, p) {
    const retained = [], partner = new Map();
    for (const a of c.organelles) {
      const x = c.nodes[a.node];
      a.damage = clamp(a.damage + 0.003 * p.damage + 0.0006 * Math.max(0, 0.4 - x.atp) - 0.0002 * x.atp);
      a.tag = clamp(a.tag + (a.damage > 0.64 ? 0.014 * p.pink1 : -0.01));
      if (a.tag >= 1) {
        c.turnover.cleared++;
        c.turnover.removedMass += a.mass;
        continue;
      }
      const speed = 0.04 * p.motors * x.atp * (1 - a.damage) / (1 + x.ca);
      a.pos += speed * a.dir / Math.max(x.length, 12);
      if (a.pos < 0 || a.pos > 1) {
        const next = a.dir < 0 ? x.parent : x.children[Math.floor(random(c) * x.children.length)];
        // Retain a resident fraction locally instead of emptying the soma
        // and thin terminal branches purely by random walks.
        if (next >= 0 && x.mitoPower - a.mass / x.baselineMass >= 0.48) {
          x.mitoPower -= a.mass / x.baselineMass;
          a.node = next;
          a.pos = a.dir < 0 ? 1 : 0;
          c.turnover.moves++;
        } else {
          a.dir *= -1;
          a.pos = clamp(a.pos);
        }
      }
      // One encounter per pair. Fusion, fission and transport conserve mass.
      const b = partner.get(a.node);
      if (b && b.mass + a.mass <= 3 && Math.abs(a.pos - b.pos) < 0.25 &&
          random(c) < 0.005 * p.mfn * (1 - a.damage) * (1 - b.damage)) {
        b.damage = (b.mass * b.damage + a.mass * a.damage) / (a.mass + b.mass);
        b.mass += a.mass;
        partner.delete(a.node);
        c.turnover.fusions++;
        continue;
      }
      if (a.mass >= 0.8 && random(c) < 0.0007 * p.drp1 * (1 + 8 * a.damage)) {
        a.mass *= 0.5;
        retained.push({ ...a, id: c.nextId++, dir: -a.dir });
        c.turnover.fissions++;
      }
      partner.set(a.node, a);
      retained.push(a);
    }
    c.organelles = retained;
    for (const x of c.nodes) x.mitoPower = 0;
    for (const a of retained) {
      const x = c.nodes[a.node];
      x.mitoPower += a.mass * (1 - a.damage) / x.baselineMass;
    }
  }

  // Relative substrate pools and fluxes per model second. One unit of
  // reduced Q or cytochrome c represents one pair of electron equivalents.
  function respiration(x, p) {
    const b = x.bio, dt = 0.01;
    const supply = p.fuel * Math.min(1.7, x.mitoPower) * (1 + 0.4 * sat(x.mito, 0.25));
    b.glucose += dt * (p.glucose * 0.2 - b.glucose);
    b.oxygen += dt * (p.oxygen * 0.8 - 2 * b.oxygen);
    const invest = 0.08 * p.glycolysis * sat(b.glucose, 0.055) * sat(x.atp, 0.04) * clamp(1 - b.hexose * 8);
    const split = p.glycolysis * b.hexose * clamp(1 - b.triose * 4);
    b.glycolysis = 1.5 * p.glycolysis * b.triose * clamp(1 - b.nadh);
    b.hexose += dt * (invest - split);
    b.triose += dt * (2 * split - b.glycolysis);
    b.pdh = Math.min(b.pyruvate / dt, 0.24 * supply * sat(b.pyruvate, 0.05) * clamp(1 - b.nadh));
    // Closed cycle of carrier intermediates; an oxygen or Q bottleneck
    // limits reoxidation and eventually backs up upstream reactions.
    const cycle = p.tca * supply, nad = clamp(1 - b.nadh);
    b.tca = 2.4 * cycle * b.oaa * sat(b.acetyl, 0.04);
    const idh = 4 * cycle * b.citrate * nad;
    const kgdh = 4 * cycle * b.alphaKG * nad;
    const sdh = 3 * cycle * b.succinate * clamp(1 - b.fadh);
    const mdh = 4 * cycle * b.malate * nad;
    b.oaa += dt * (mdh - b.tca);
    b.citrate += dt * (b.tca - idh);
    b.alphaKG += dt * (idh - kgdh);
    b.succinate += dt * (kgdh - sdh);
    b.malate += dt * (sdh - mdh);
    b.glucose -= dt * invest;
    b.pyruvate += dt * (b.glycolysis - b.pdh - 0.06 * b.pyruvate);
    b.acetyl += dt * (b.pdh - b.tca);
    const freeQ = clamp(1 - b.q), back = clamp(1 - b.gradient);
    b.ci = Math.min(b.nadh / dt, 2.2 * supply * p.ci * sat(b.nadh, 0.12) * freeQ * back);
    b.cii = Math.min(b.fadh / dt, 0.4 * supply * p.cii * sat(b.fadh, 0.1) * freeQ);
    b.ciii = Math.min(b.q / dt, 2.4 * supply * p.ciii * sat(b.q, 0.14) * clamp(1 - b.cytC) * back);
    b.civ = Math.min(b.cytC / dt, 2 * b.oxygen / dt, 2.1 * supply * p.civ * sat(b.cytC, 0.14) * sat(b.oxygen, 0.09) * back);
    b.cv = Math.min(b.gradient * (1 / dt - 0.18) / 4, 3.5 * supply * p.cv * sat(b.gradient, 0.25) * sat(1 - x.atp, 0.065));
    b.nadh += dt * (b.glycolysis + b.pdh + idh + kgdh + mdh - b.ci);
    b.fadh += dt * (sdh - b.cii);
    b.q += dt * (b.ci + b.cii - b.ciii);
    b.cytC += dt * (b.ciii - b.civ);
    b.oxygen -= dt * 0.5 * b.civ;
    b.gradient += dt * (4 * b.ci + 4 * b.ciii + 2 * b.civ - 4 * b.cv - 0.18 * b.gradient);
    b.investment = 2 * invest;
    b.production = 2 * b.glycolysis + kgdh + b.cv;
  }

  function synthesis(c, p, creb) {
    const activity = sat(c.nuclear, 0.1);
    const drives = [0.97 + 0.4 * creb, 0.98 + 0.36 * creb, 0.55 + 3.2 * activity, 1 + 0.25 * (1 - c.atp)];
    let need = 0;
    for (const [i, g] of c.genes.entries()) {
      g.rna += (p[g.key] * drives[i] - g.rna) * 0.006;
      need += g.rna;
    }
    // Limited shared ribosome occupancy, followed by trafficking from soma.
    for (const g of c.genes) {
      g.bound += (g.rna * Math.min(1, 4.5 / Math.max(need, 0.01)) - g.bound) * 0.04;
      const translated = p.translation * c.nodes[0].atp * g.bound;
      const delivery = p.trafficking * g.cargo;
      const loss = p.degradation * g.delivered;
      g.cargo += 0.012 * (translated - delivery - 0.04 * p.degradation * g.cargo);
      g.delivered += 0.004 * (delivery - loss);
      g.degraded += 0.004 * loss;
    }
    c.transcript = c.genes[1].rna;
    c.protein = c.genes[1].delivered;
    for (const x of c.nodes) {
      const parent = x.parent < 0 ? null : c.nodes[x.parent];
      for (let k = 0; k < genes.length; k++) {
        const target = parent ? parent.localProtein[k] : c.genes[k].delivered;
        x.localProtein[k] += (target - x.localProtein[k]) * 0.14 * x.atp;
      }
      const [ampa, psd, arc] = x.localProtein;
      x.weight = Math.min(2.5, ampa * (0.4 + 0.6 * psd) * 1.3 / (1 + 0.3 * arc));
    }
  }

  function advance(c, p, creb) {
    const update = c.ms % 10 === 0;
    if (update) { traffic(c, p); synthesis(c, p, creb); }
    let ca = 0, power = 0, area = 0;
    for (const x of c.nodes) {
      if (update) respiration(x, p);
      const b = x.bio;
      b.demand = 0.64 + 0.09 * p.translation + 440 * x.work + (b.investment || 0);
      x.atp = clamp(x.atp + 0.001 * (b.production - b.demand));
      if (x.parent >= 0) {
        const up = c.nodes[x.parent];
        const amount = 0.012 * Math.min(x.volume, up.volume) * (up.atp - x.atp);
        up.atp -= amount / up.volume;
        x.atp += amount / x.volume;
      }
    }
    for (const x of c.nodes) {
      x.sk = x.cap * (0.029 * p.sk * sat(x.ca, 0.34) + 0.12 * (1 - x.atp) ** 2);
      ca += x.ca * x.cap; power += x.atp * x.cap; area += x.cap;
    }
    c.atp = power / area;
    c.calcium = 2.5 * ca / area;
    c.nuclear += (0.6 * c.nodes[0].ca + 0.4 * ca / area - c.nuclear) / 240;
  }

  return { initialize, advance, genes };
}
const CellSystems = makeCellSystems();
if (typeof module !== "undefined") module.exports = CellSystems;
