"use strict";

// A run owns both cells. Never borrow live parameters, clocks or random state.
function makeCellTrials() {
  const model = typeof module === "undefined" ? Striatum : require("./model.js");
  const protocols = {
    mito: {
      title: "Mitochondrial damage", duration: 1000, change: { pink1: 0 }, label: "PINK1 off",
      method: "Damage one local mitochondrion to 95% in each cell. Track the damaged material across fission, fusion and clearance.",
      note: "Tagging and turnover are accelerated. Cleared mass is lost, not replaced with new mitochondria.",
      start({ c, x }) { c.organelles.find(a => a.node === x.id).damage = 0.95; },
      metrics: [["Damaged mass", "rel."], ["Cleared mass", "rel."], ["Highest tag", "%", "peak"], ["Local ATP", "%"]],
      measure({ c, x }) {
        let damaged = 0, tag = 0;
        for (const a of c.organelles) {
          if (a.damage > 0.64) damaged += a.mass;
          tag = Math.max(tag, a.tag);
        }
        return [damaged, c.turnover.removedMass, 100 * tag, 100 * x.atp];
      }
    },
    energy: {
      title: "Respiratory failure", duration: 3600, change: { civ: 0 }, label: "Complex IV off",
      method: "After 3.2 s, move an equal sodium load (0.5 mM intracellular equivalent) from each local shell into the branch. Follow recovery for 400 ms.",
      note: "ATP is a relative pool. Both pumping and diffusion remove local sodium. The test load redistributes sodium; it does not add ions to the cell.",
      events: [3200],
      stimulus({ x }) {
        const load = 0.5 * x.volume;
        x.outside[0] -= load;
        x.ions[0] += load;
      },
      metrics: [["Local ATP", "%"], ["Na above 12 mM", "mM"], ["Na/K pump", "pA", "peak"], ["NADH", "rel."]],
      measure: ({ x }) => [100 * x.atp, x.ions[0] / x.volume - 12, x.pump, x.bio.nadh]
    },
    spine: {
      title: "Spine isolation", duration: 100, change: { neck: 3 }, label: "3x neck R",
      method: "Stimulate one mushroom spine at 25 ms and follow its head and shaft for 75 ms. Only neck resistance changes.",
      note: "Resistance is estimated from geometry. The gap is the largest simultaneous head-to-shaft voltage difference, not the difference of two peaks.",
      events: [25], fast: true,
      stimulus({ sim, x, spine }) { model.fire(sim, "eps", x.id, 1, spine.i); },
      metrics: [["Head-shaft gap", "mV", "peak"], ["Head voltage", "mV", "peak"], ["Shaft voltage", "mV", "peak"], ["Head calcium", "rel."]],
      measure({ x, spine }) {
        const head = x.v * spine.fraction;
        return [Math.abs(head - x.v), head, x.v, spine.calcium];
      }
    },
    genes: {
      title: "PSD-95 depletion", duration: 8000, change: { dlg4: 0.1 }, label: "DLG4 at 10%",
      method: "Reduce DLG4 transcription by 90% for 8 model seconds. Follow mRNA, delivered scaffold and the local multiplier for new AMPA events.",
      note: "Expression and protein turnover run on compressed timescales. This changes transcription, not the separate PSD-95 activity slider.",
      metrics: [["AMPA support", "x"], ["Local PSD-95", "rel."], ["DLG4 mRNA", "rel."], ["Local GluA1", "rel."]],
      measure: ({ x, c }) => [x.weight, x.localProtein[1], c.genes[1].rna, x.localProtein[0]]
    },
    glia: {
      title: "Glial dysfunction", duration: 600, change: { eaat: 0.2, kir4: 0.2 }, label: "Both at 20%",
      method: "Reduce EAAT and Kir4.1 together. Apply four identical focal glutamate trains at 50, 150, 250 and 350 ms, each with 12 pulses spaced 2 ms apart.",
      note: "Exposure integrates the local extracellular glutamate pool over time. K deviation is the absolute change from 4 mM. This joint test cannot separate the two transporters.",
      events: [50, 150, 250, 350],
      stimulus({ sim, x }) { model.volley(sim, x.id, false); },
      metrics: [["Local glutamate", "au", "peak"], ["Glu exposure", "au ms"], ["Extracellular K", "mM"], ["K deviation", "mM", "peak"]],
      measure({ x, exposure }) {
        const k = x.outside[1] / x.space;
        return [x.glutamate, exposure, k, Math.abs(k - 4)];
      }
    },
    ions: {
      title: "Molecular diffusion", duration: 2000, change: { diffusion: 0 }, label: "Diffusion off",
      method: "Place 100 units of inert dye in one dendrite in both cells. Follow the connected tree for 2 s, with normal diffusion versus no diffusion.",
      note: "Dye follows intracellular cable links only. The diffusion switch also affects ion and extracellular exchange, but dye is passive.",
      start({ x }) { x.tracer = 100; },
      metrics: [["Away from source", "au"], ["Source", "au"], ["Parent", "au"], ["Soma", "au"], ["Cell total", "au"]],
      measure({ x, c }) {
        const total = c.nodes.reduce((sum, n) => sum + n.tracer, 0);
        return [total - x.tracer, x.tracer, c.nodes[x.parent].tracer, c.nodes[0].tracer, total];
      }
    }
  };

  function specimen(type = "L3", id = type === "L3" ? 76 : 7, contact) {
    const p = model.defaults(type, type === "L3" ? "l3" : "msn");
    const sim = model.create(p), c = sim.c, x = c.nodes[id];
    if (!x?.depth) throw new RangeError("Select a dendritic section.");
    const mushrooms = x.sites.map(i => c.sites[i]).filter(s => s.type === 1);
    const spine = mushrooms.find(s => s.id === contact) || mushrooms.find(s => s.neck > 0.03) || mushrooms[0];
    return { sim, c, x, spine, exposure: 0 };
  }

  // Yield once per simulated ms so the offline UI can pause between chunks.
  function* run(key, type = "L3", id, contact) {
    const protocol = protocols[key];
    const control = specimen(type, id, contact);
    const test = specimen(type, id, contact);
    const { x, spine } = control;
    if (protocol.fast && !spine) throw new RangeError("Choose a section with a mushroom spine.");
    Object.assign(test.sim.p, protocol.change);
    const samples = [];
    function record(t) {
      samples.push([t, protocol.measure(control), protocol.measure(test)]);
    }
    protocol.start?.(control);
    protocol.start?.(test);
    record(0);
    const stride = protocol.duration > 1000 && !protocol.events ? 10 : 1;
    for (let ms = 0; ms < protocol.duration; ms++) {
      if (protocol.events?.includes(ms)) {
        protocol.stimulus(control);
        protocol.stimulus(test);
      }
      for (const cell of [control, test]) {
        if (protocol.fast) {
          cell.steps = [];
          model.tick(cell.sim, false, 0, () => cell.steps.push(protocol.measure(cell)));
        } else model.tick(cell.sim, false, 0);
        if (key === "glia") cell.exposure += cell.x.glutamate;
      }
      if (protocol.fast) {
        for (let i = 0; i < 9; i++) samples.push([ms + (i + 1) / 10, control.steps[i], test.steps[i]]);
      }
      if ((ms + 1) % stride === 0) record(ms + 1);
      yield ms + 1;
    }
    const summary = protocol.metrics.map(([, , mode], i) => [1, 2].map(arm =>
      mode === "peak" ? Math.max(...samples.map(row => row[arm][i])) : samples.at(-1)[arm][i]));
    return { key, type, section: x.name, parent: control.c.nodes[x.parent].name, samples, summary,
      contact: protocol.fast ? { id: spine.id, resistance: spine.resistance, assumed: !spine.observed || spine.neck <= 0.03 } : null };
  }

  function csv(results) {
    const lines = ["cell,section,spine,experiment,condition,time_ms,metric,unit,control,altered"];
    for (const result of results) {
      const { title, label, metrics } = protocols[result.key];
      const name = model.cable.anatomy.geometry(result.type === "L3" ? "l3" : "msn").name;
      const cell = model.cable.anatomy.synthetic && result.type === "L3" ? name : `${result.type} ${name}`;
      for (const [ms, a, b] of result.samples) {
        metrics.forEach(([metric, unit], i) => lines.push([cell, result.section, result.contact?.id ?? "",
          title, label, ms, metric, unit, a[i], b[i]].join(",")));
      }
    }
    return lines.join("\r\n");
  }
  return { protocols, specimen, run, csv };
}
const CellTrials = makeCellTrials();
if (typeof module !== "undefined") module.exports = CellTrials;
