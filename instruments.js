"use strict";

const Instruments = (() => {
  const fields = {
    spine: ["Single contact", "contact", "Stimulate spine",
      "One AMPA/NMDA event after 25 ms of baseline, then 75 ms of response. Background and bias off. Neck resistance is estimated. The enlarged contact is schematic.",
      [["neck", "Neck resistance factor", 0.1, 3, 0.05]]],
    ions: ["Conserved pools", "voltage", "Release tracer",
      "Release 100 units of inert dye here. Gold halos follow its spread. Ion totals include extracellular shells, astrocyte K, spine Ca and stores. The error is relative to initial amounts.",
      [["diffusion", "Spatial diffusion"], ["nak", "Na/K pump"], ["serca", "ER calcium pump"]]],
    mito: ["Mitochondrial traffic", "metabolic", "Stress one",
      "Amber organelles move along the tree. Stress marks one local mitochondrion red. Watch tagging and clearance over the next second. Counts are simulated; turnover is accelerated.",
      [["motors", "Motor transport"], ["drp1", "DRP1 / fission"], ["mfn", "MFN / fusion"], ["pink1", "PINK1 / Parkin clearance"], ["damage", "Cell-wide damage", 0, 1, 0.05, "%"]]],
    energy: ["Metabolic flux", "metabolic", "Pulse soma",
      "Relative flux per model second. Complexes I and II feed the Q pool; III and IV pass electrons to oxygen. Compare ATP supply with demand after blocking a complex.",
      [["glucose", "Glucose supply"], ["oxygen", "Oxygen supply"], ["glycolysis", "Glycolysis"], ["tca", "TCA cycle"],
        ["ci", "I / NADH oxidation"], ["cii", "II / succinate oxidation"], ["ciii", "III / Q cycle"], ["civ", "IV / O2 reduction"], ["cv", "V / ATP synthase"]]],
    genes: ["Expression & delivery", "gene", "Pulse soma",
      "Turn down transcription or protein transport. Ribosomes share a finite capacity. Delivery is delayed with distance. GRIA1, DLG4 and ARC affect AMPA; ATP1A3 affects pumping.",
      [["gria1", "GRIA1 / GluA1"], ["dlg4", "DLG4 / PSD-95"], ["arc", "ARC / AMPA removal"], ["atp1a3", "ATP1A3 / Na-K pump"],
        ["translation", "Translation"], ["trafficking", "Cargo transport"], ["degradation", "Protein degradation"]]],
    glia: ["Extracellular space", "outside", "Glutamate train",
      "Green links join nearby extracellular shells, not electrical branches. Astrocyte pools take up K and glutamate. Damage recruits microglial pruning of quiet contacts. Purple marks a high-signal site.",
      [["kir4", "Kir4.1 / K buffering"], ["eaat", "EAAT / glutamate uptake"], ["microglia", "Microglial response"], ["injury", "Injury signal", 0, 1, 0.05, "%"]]]
  };
  let active = "spine", contactsKey = "";

  function initialize() {
    for (const [name, config] of Object.entries(fields)) {
      const el = document.createElement("div");
      el.id = `profile-${name}`;
      $("systemSliders").append(el);
      controls(el, config[4], "system");
    }
    all("[data-system]").forEach(b => b.onclick = () => display(b.dataset.system));
    $("sectionSite").onchange = () => chooseProbe(+$("sectionSite").value);
    $("singleSpine").onchange = () => { map.contact = +$("singleSpine").value; render(); };
    $("localEvent").onclick = event;
    $("sourceInfo").onclick = () => modal("guide", "Specimen data & model limits");
    $("advanceSystems").onclick = () => runBatch(1000);
    $("inspectSite").onclick = $("anatomicalSpines").onclick = () => {
      active = sim.c.nodes[map.probe].sites.length ? "spine" : "ions";
      tab("systems");
    };
  }

  function sync(force = false) {
    const c = sim.c, x = c.nodes[map.probe];
    if (!c.sample) return;
    $("sectionSite").value = map.probe;
    const key = [c.sample, x.id, x.sites.length, c.sites.length, c.glia.pruned].join();
    if (key === contactsKey && !force) return;
    contactsKey = key;
    const picker = $("singleSpine");
    picker.replaceChildren();
    for (const i of x.sites) {
      const s = c.sites[i];
      picker.add(new Option(`#${s.id}  ${Anatomy.types[s.type]}`, i));
    }
    map.contact = x.sites[0] ?? -1;
    if (!x.sites.length) picker.add(new Option("No contacts", -1));
    picker.disabled = !x.sites.length;
    $("inspectSite").textContent = x.sites.length ? `${x.sites.length} spines here  \u00b7  Inspect in Systems \u2192` : "Inspect local systems \u2192";
  }

  function display(key = active) {
    active = key;
    map.system = key;
    sync();
    const [title, plot, label, hint] = fields[key];
    all("[data-system]").forEach(b => b.setAttribute("aria-pressed", b.dataset.system === key));
    for (const k in fields) $(`profile-${k}`).hidden = k !== key;
    $("sitePicker").hidden = key !== "spine";
    $("localEvent").textContent = label;
    $("systemHint").textContent = hint;
    $("scopeView").setAttribute("aria-label", title);
    setLayer(key === "spine" ? "ca" : key === "energy" || key === "mito" ? "atp" : "v");
    selectPlot(plot);
    render();
  }

  function event() {
    const c = sim.c, x = c.nodes[map.probe];
    if (active === "spine") {
      if (!c.sites[map.contact]?.alive) return;
      if (running) toggle();
      $("window").value = "200";
      selectPlot("contact");
      advance(25, null, 0, false);
      M.fire(sim, "eps", x.id, 1, map.contact);
      advance(75, null, 0, false);
    } else if (active === "ions") x.tracer += 100;
    else if (active === "mito") {
      const a = c.organelles.find(a => a.node === x.id && a.damage < 0.65);
      if (a) { a.damage = 0.95; notice(`Stressed mitochondrion #${a.id}`); }
    } else if (active === "glia") {
      if (!x.depth) return;
      M.volley(sim, x.id, false);
      if (!running) advance(24);
    } else {
      if (running) toggle();
      for (let i = 0; i < 10; i++) advance(1, null, 950);
      advance(35);
    }
    render();
  }

  function draw(c, x, s, local) {
    const el = $("scopeView"), g = el.getContext("2d");
    if (el.width !== 640) { el.width = 640; el.height = 222; }
    g.setTransform(2, 0, 0, 2, 0, 0);
    g.clearRect(0, 0, 320, 111);
    const cyan = "#74e4e3", gold = "#ffc273", purple = "#c6a6ff";
    const label = (str, u, v, color = "#c7d7e9") => {
      g.fillStyle = color; g.font = "11px Consolas, monospace"; g.fillText(str, u, v);
    };
    function line(u, v, a, b, color, width = 1) {
      g.beginPath(); g.moveTo(u, v); g.lineTo(a, b);
      g.lineWidth = width; g.strokeStyle = color; g.stroke();
    }
    function dot(u, v, r, color) {
      g.beginPath(); g.arc(u, v, r, 0, 2 * Math.PI); g.fillStyle = color; g.fill();
    }
    if (active === "spine") {
      if (!s) return label("Select a section with contacts", 50, 60);
      const head = M.clamp(s.head * 31, 10, 26), width = M.clamp(44 * s.width / Math.sqrt(sim.p.neck), 3, 26);
      const y = M.clamp(78 - 19 * s.length - head, 30, 62);
      line(19, 88, 301, 88, "#245367", 21);
      line(19, 78, 301, 78, cyan, 1.6);
      line(99, y, 99, 87, "#57aaa8", width);
      dot(99, y, head, cyan); dot(99, y, head - 2, "#225063");
      line(90, y - head, 108, y - head, gold, 4);
      for (let i = 0; i < Math.min(27, s.calcium * 170); i++) {
        const r = (head - 3) * Math.sqrt(i / 27);
        dot(99 + r * Math.sin(i * 2.4), y + r * Math.cos(i * 2.4), 1.4, gold);
      }
      label(`Head  ${format(x.v * s.fraction)} mV`, 158, 29, gold);
      label(`Neck  ${format(s.resistance * sim.p.neck, 0)} M\u03a9`, 158, 51);
      label(`Shaft ${format(x.v)} mV`, 158, 92, cyan);
    } else if (active === "ions" || active === "genes") {
      const ions = active === "ions";
      label(ions ? "mM*      Inside    Outside    Drift" : "Gene     RNA     Bound    Local", 12, 16, cyan);
      const sum = ions ? Homeostasis.totals(c) : null;
      for (let k = 0; k < 4; k++) {
        const v = 36 + 20 * k, gene = c.genes[k];
        label(ions ? Homeostasis.names[k] : gene.key.toUpperCase(), 12, v);
        label(format(ions ? x.ions[k] / x.volume : gene.rna, 3), 73, v, gold);
        label(format(ions ? x.outside[k] / x.space : gene.bound, 3), 145, v, cyan);
        label(ions ? Math.abs(sum[k] / c.initialIons[k] - 1).toExponential(1) : format(x.localProtein[k], 3), 223, v, purple);
      }
    } else if (active === "mito") {
      line(16, 55, 303, 55, "#2e586f", 29);
      line(16, 55, 303, 55, cyan);
      for (const a of local) {
        const pos = 24 + a.pos * 270;
        g.beginPath(); g.ellipse(pos, 55 + 5 * a.dir, 10 * Math.sqrt(a.mass), 5, 0, 0, 2 * Math.PI);
        g.fillStyle = a.damage > 0.6 ? "#ff6c52" : gold; g.fill();
        label(a.dir > 0 ? ">" : "<", pos - 3, 59 + 5 * a.dir, "#44291c");
      }
      label("Proximal", 14, 23); label("Distal", 257, 23);
      const a = local.find(a => a.damage > 0.6) || local[0];
      label(a ? `#${a.id}  Damage ${format(a.damage * 100, 0)}%   Tag ${format(a.tag * 100, 0)}%` : "No local mitochondria", 16, 95, gold);
    } else if (active === "energy") {
      for (const [k, name] of ["I", "II", "III", "IV", "V"].entries()) {
        const y = 72, left = 15 + 60 * k, flux = x.bio["c" + name.toLowerCase()];
        line(left, y, left + 38, y, "#39536b", 2);
        g.fillStyle = k === 4 ? gold : cyan;
        g.fillRect(left, y - 51 * satFlux(flux), 38, 51 * satFlux(flux));
        label(name, left + 12, 16); label(format(flux, 2), left + 4, 93);
      }
    } else {
      for (const [u, color, amount] of [[58, cyan, x.astroGlu], [256, purple, x.c3]]) {
        for (let i = 0; i < 14; i++) {
          const a = i * 2.4, r = 23 + (i % 4) * 3 + 7 * satFlux(amount);
          const v = u + r * Math.sin(a), w = 50 + r * Math.cos(a);
          line(u, 50, v, w, color, 1.6); line(v, w, v + 9 * Math.sin(a + 1), w + 7 * Math.cos(a + 1), color);
        }
        dot(u, 50, 9, color);
      }
      line(115, 60, 201, 60, "#3e6786", 19);
      for (let i = 0; i < Math.min(25, 20 * x.glutamate); i++) dot(117 + (i * 37) % 86, 22 + i % 23, 1.6, gold);
      label("Astrocyte", 25, 102, cyan); label("Glutamate", 127, 102, gold); label("Microglia", 228, 102, purple);
    }
  }
  const satFlux = value => value / (0.4 + value);

  function read() {
    sync();
    const c = sim.c, x = c.nodes[map.probe], s = c.sites[map.contact], b = x.bio, t = c.turnover;
    const local = c.organelles.filter(a => a.node === x.id);
    const fmt = value => format(value, 3);
    $("systemSummary").textContent = `${fields[active][0]}  /  ${format(x.um)} \u00b5m from soma`;
    $("localEvent").disabled = active === "spine" && !s || active === "glia" && !x.depth ||
      active === "mito" && !local.some(a => a.damage < 0.65);
    draw(c, x, s, local);
    const rows = {
      spine: s ? [["Position", s.observed ? "Annotated" : "Simulated"], ["Head diameter", `${fmt(s.head)} \u00b5m`],
        ["Neck diameter", `${fmt(s.width)} \u00b5m ${s.neck > 0.03 ? "" : "(assumed)"}`],
        ["Head calcium / rel.", fmt(s.calcium)], ["AMPA gain", fmt(s.efficacy)]] : [],
      ions: [["Local dye / amount", fmt(x.tracer)], ["Soma dye", fmt(c.nodes[0].tracer)],
        ["Total dye", fmt(c.nodes.reduce((a, y) => a + y.tracer, 0))], ["*Ca", "Buffered equivalent"]],
      mito: [["Local / total", `${local.length} / ${c.organelles.length}`], ["Section crossings", t.moves],
        ["Fission / fusion", `${t.fissions} / ${t.fusions}`], ["Mitophagy events", t.cleared], ["Local ATP", fmt(x.atp)]],
      energy: [["Glycolysis / PDH", `${fmt(b.glycolysis)} / ${fmt(b.pdh)}`], ["TCA / NADH", `${fmt(b.tca)} / ${fmt(b.nadh)}`],
        ["Pyruvate / acetyl-CoA", `${fmt(b.pyruvate)} / ${fmt(b.acetyl)}`], ["Citrate / succinate", `${fmt(b.citrate)} / ${fmt(b.succinate)}`],
        ["Oxygen / gradient", `${fmt(b.oxygen)} / ${fmt(b.gradient)}`], ["Supply / demand", `${fmt(b.production)} / ${fmt(b.demand)}`], ["Local ATP", fmt(x.atp)]],
      genes: c.genes.map(g => [`${g.key.toUpperCase()} cargo / degraded`, `${fmt(g.cargo)} / ${fmt(g.degraded)}`]),
      glia: [["Local extracellular K", `${fmt(x.outside[1] / x.space)} mM`], ["Astrocyte K change", fmt(x.buffer - 3 * x.space)],
        ["Nearby shells off cable", c.neighbors.filter(e => e.i === x.id || e.j === x.id).length],
        ["Glu / astrocyte pool", `${fmt(x.glutamate)} / ${fmt(x.astroGlu)}`], ["Local complement signal", fmt(x.c3)], ["Contacts pruned / cell", c.glia.pruned]]
    };
    values("systemReadings", rows[active]);
  }
  return { initialize, display, read, sync };
})();
