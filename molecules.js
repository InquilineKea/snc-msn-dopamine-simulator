"use strict";

// Experimental structures illustrate the protein, not an inferred structure for a donor.
const proteins = {
  vmat: ["VMAT2", "8JTB", "Vesicular monoamine transporter 2", "DA terminal",
    "Uses the vesicle's proton gradient to load dopamine. Gold spheres mark bound dopamine.",
    "Human VMAT2, dopamine-bound. The membrane orientation on the map is illustrative.", "vesicles"],
  dat: ["DAT", "8Y2D", "Dopamine transporter", "DA terminal",
    "Returns extracellular dopamine to the terminal cytosol. Gold spheres mark bound dopamine.",
    "Human DAT in the dopamine-bound occluded state. Sodium and chloride ions are omitted.", "proteins"],
  th: ["TH", "6ZVP", "Tyrosine hydroxylase", "DA terminal",
    "Cytosolic dopamine inhibits TH. Ser40 phosphorylation weakens that inhibition and restores L-DOPA synthesis.",
    "Human TH tetramers. In the dopamine-bound model the regulatory domain is modeled with backbone atoms only. Neither view shows a phosphorylated enzyme. Switching structures does not change live signaling.", "proteins"],
  nqo1: ["NQO1", "2F1O", "NQO1 quinone reductase", "DA terminal",
    "Changing the variant changes the live enzyme model.",
    "One crystallographic chain of a human dimer. The WT and P187S crystals also contained dicoumarol (omitted). Missing residues are not filled in. FAD in a crystal does not measure cellular occupancy.", "redox"],
  maoA: ["MAO-A", "2Z5X", "Monoamine oxidase A", "DA terminal",
    "Oxidizes cytosolic dopamine to DOPAL at the outer mitochondrial membrane.",
    "Human enzyme from a harmine-bound structure. The inhibitor is not part of this simulation.", "proteins"],
  maoB: ["MAO-B", "2V5Z", "Monoamine oxidase B", "DA terminal",
    "Contributes to the model's pooled tissue oxidation. Substantial MAO-B is glial; the mitochondrial example is not a map of neuronal abundance.",
    "One human MAO-B subunit from a safinamide complex. The model pools neuronal and surrounding-tissue metabolism.", "proteins"],
  auto: ["D2 auto", "8IRS", "Presynaptic D2 autoreceptor", "DA terminal",
    "Feedback from extracellular dopamine reduces terminal synthesis and release. This control is separate from postsynaptic D2.",
    "D2 receptor chain as a proxy, not a separate measurement of the presynaptic short isoform.", "proteins"],
  d1: ["D1", "8IRR", "Dopamine D1 receptor", "MSN", "Activates stimulatory G proteins and raises cAMP in the direct-pathway model."],
  d2: ["D2", "8IRS", "Dopamine D2 receptor", "MSN", "Couples to Gi/o, reducing adenylyl cyclase drive. Also recruits the arrestin branch."],
  d3: ["D3", "8IRT", "Dopamine D3 receptor", "MSN", "Optional D2-family signaling through Gi/o. Its expression here is a coexpression experiment."],
  d4: ["D4", "8IRU", "Dopamine D4 receptor", "MSN", "Optional D2-family receptor. Turning it on adds inhibitory G-protein drive."],
  d5: ["D5", "8IRV", "Dopamine D5 receptor", "MSN", "Optional D1-family receptor. Turning it on raises stimulatory G-protein drive."],
  a2a: ["A2A", "5G53", "Adenosine A2A receptor", "MSN",
    "Adenosine drive opposes D2 inhibition of cAMP. A2A can also participate in the optional trimer model.",
    "Human A2A receptor chain from an engineered G-protein complex, not an image of a trimer.", "signals"],
  pka: ["PKA", "4WB5", "Protein kinase A", "MSN",
    "cAMP activates PKA. It phosphorylates DARPP-32, reducing PP1 activity and changing excitability.",
    "Human catalytic alpha subunit only, not the regulatory holoenzyme.", "signals"],
  pde: ["PDE10A", "2ZMF", "Phosphodiesterase 10A", "MSN",
    "Contributes to cAMP breakdown. Increasing activity shortens the model's cAMP response.",
    "Only the human C-terminal GAF regulatory domain is shown, not the catalytic domain.", "signals"],
  gabaA: ["GABA-A", "6HUP", "GABA type A receptor", "MSN",
    "Gates a fast inhibitory conductance. Its voltage effect depends on the driving force relative to the reversal potential.",
    "Human alpha1/beta3/gamma2L receptor construct. This is a representative pentamer, not measured MSN subunit composition.", "inputs"],
  psd95: ["PSD-95", "3GSL", "PSD-95 / DLG4", "MSN",
    "Scaffolds glutamate receptors beneath the spine membrane. Adjusting PSD-95 changes AMPA retention and learning-related growth.",
    "Separate rat crystal structures, not a rigid full-length arrangement. Changing modules only changes the view. The expression slider acts on the entire scaffold.", "spines"],
  ampa: ["AMPA", "6QKC", "AMPA glutamate receptor", "MSN",
    "Carries the fast excitatory response. A brief depolarization can relieve the magnesium block of NMDA receptors.",
    "Rat GluA1/2 receptor construct, four core chains. Auxiliary subunits are omitted.", "inputs"],
  nmda: ["NMDA", "5UOW", "NMDA glutamate receptor", "MSN",
    "A slower, voltage-dependent excitatory conductance contributes to calcium signaling and the learning gate.",
    "Xenopus GluN1/2A/2B receptor construct, four chains. The antibody fragment is omitted.", "inputs"],
  syn: ["Alpha-synuclein", "8A9L", "Alpha-synuclein filament core", "Human tissue",
    "An ordered alpha-synuclein segment from a study of human brains with Lewy pathology. It is not the normal soluble protein, and not a molecular scan of the photographed cell.",
    "Yang et al. (2022). One resolved alpha-synuclein chain of the Lewy fold, not the whole fibril. This reference is not a simulated disease variable."]
};

const nqoStructures = { WT: "2F1O", P187S: "4CET", R139W: "5A4K" };
const structureParts = {
  nqo1: nqoStructures,
  th: { "DA bound": "6ZVP", "Substrate-free": "7A2G" },
  psd95: { "PDZ1 + 2": "3GSL", PDZ3: "1BE9", "SH3 + GK": "1KJW" }
};
const moduleRoles = {
  "3GSL": "The tandem PDZ domains bind GluN2 tails and auxiliary TARP proteins that stabilize AMPA receptors.",
  "1BE9": "PDZ3 recognizes peptide ends. This structure was solved with a CRIPT peptide, omitted here.",
  "1KJW": "SH3 and the guanylate kinase-like domain form an integrated protein assembly module."
};

const MolecularArt = (() => {
  const cache = new Map();
  const thumbnails = new Map();
  const xyz = list => {
    const points = [];
    for (let i = 0; i < list.length; i += 3) points.push(list.slice(i, i + 3).map(n => n / 100));
    return points;
  };

  function geometry(id) {
    if (cache.has(id)) return cache.get(id);
    const data = backbones[id];
    const paths = data.coords.map(xyz), points = paths.flat();
    const center = [0, 1, 2].map(k => {
      const axis = points.map(p => p[k]);
      return (Math.min(...axis) + Math.max(...axis)) / 2;
    });
    const ligand = xyz(data.fad?.length ? data.fad : data.dopamine);
    for (const p of points.concat(ligand)) for (let i = 0; i < 3; i++) p[i] -= center[i];
    const radius = Math.max(...points.map(p => Math.hypot(...p)));
    // Each deposited 6ZVP chain starts at Ser40 (TH1 numbering).
    const sites = id === "6ZVP" ? paths.map(path => path[0]) : Object.values(data.sites || {}).map(i => points[i]);
    const result = { paths, radius, ligand, sites, count: points.length };
    cache.set(id, result);
    return result;
  }

  function paint(canvas, id, yaw, pitch, zoom, mini = false, highlight = false) {
    const g = canvas.getContext("2d"), w = canvas.width, h = canvas.height;
    const { paths, radius, count, ligand, sites } = geometry(id);
    const scale = Math.min(w, h) * (mini ? 0.48 : 0.44) * zoom / radius;
    const sx = Math.sin(pitch), sy = Math.sin(yaw), cx = Math.cos(pitch), cy = Math.cos(yaw);
    const project = ([x, y, z]) => {
      const b = z * cy - x * sy;
      return [w / 2 + (x * cy + z * sy) * scale, h / 2 - (y * cx - b * sx) * scale, y * sx + b * cx];
    };
    const pieces = [];
    let index = 0;
    // Preserve breaks where the experiment did not resolve backbone coordinates.
    for (const path of paths) {
      let a = project(path[0]);
      for (let i = 1; i < path.length; i++) {
        const b = project(path[i]);
        pieces.push({ a, b, z: (a[2] + b[2]) / 2, hue: 269 - 248 * index++ / count });
        a = b;
      }
      index++;
    }
    for (const atom of ligand) {
      const a = project(atom);
      pieces.push({ a, z: a[2] + (highlight ? 2 * radius : 0), atom: true });
    }
    pieces.sort((a, b) => a.z - b.z);
    g.clearRect(0, 0, w, h);
    g.lineCap = "round";
    const width = Math.max(1.2, scale * (mini ? 3.6 : 2.5));
    for (const { a, b, z, hue, atom } of pieces) {
      const light = 50 + 26 * z / radius;
      if (atom) {
        g.fillStyle = "#ffcc58";
        g.beginPath(); g.arc(a[0], a[1], width * 0.84, 0, 2 * Math.PI); g.fill();
        g.lineWidth = Math.max(1, width * 0.13);
        g.strokeStyle = "#ae5a07"; g.stroke();
        continue;
      }
      const tint = (s, l) => highlight ? `hsl(204 35% ${l * 0.55}%)` : `hsl(${hue} ${s}% ${l}%)`;
      g.beginPath(); g.moveTo(a[0], a[1]); g.lineTo(b[0], b[1]);
      g.strokeStyle = tint(65, light - 23);
      g.lineWidth = width * 1.12; g.stroke();
      g.strokeStyle = tint(77, light + 7);
      g.lineWidth = width * 0.79; g.stroke();
      if (!mini) {
        g.strokeStyle = tint(92, light + 28);
        g.lineWidth = width * 0.29; g.stroke();
      }
    }
    if (!mini && highlight) {
      for (const [index, site] of sites.entries()) {
        const [x, y] = project(site);
        g.beginPath(); g.arc(x, y, width * 1.05, 0, Math.PI * 2);
        g.fillStyle = id !== "6ZVP" && index === 1 ? "#bc9bff" : "#53e9ee"; g.fill();
        g.strokeStyle = "#073844"; g.lineWidth = width * 0.22; g.stroke();
      }
    }
    return scale;
  }

  function thumbnail(key, id = proteins[key][1]) {
    if (!thumbnails.has(id)) {
      const c = document.createElement("canvas");
      c.width = c.height = 240;
      paint(c, id, 0.25, -1.36, 1.09, true);
      thumbnails.set(id, c);
    }
    return thumbnails.get(id);
  }
  return { paint, thumbnail };
})();

class MoleculeViewer {
  constructor(actions) {
    this.actions = actions;
    this.region = "terminal";
    this.key = "vmat";
    this.canvas = document.getElementById("foldView");
    this.auto = false;
    this.reset();
    const $ = id => document.getElementById(id);
    for (const category of ["DA terminal", "MSN", "Human tissue"]) {
      const group = document.createElement("optgroup");
      group.label = category === "MSN" ? "Postsynaptic" : category;
      for (const [key, [name, , , region]] of Object.entries(proteins)) {
        if (region === category) group.append(new Option(name, key));
      }
      $("proteinChoice").append(group);
    }
    $("proteinChoice").onchange = e => this.select(e.target.value);
    $("activity").oninput = e => actions.control(this.key, e.target.value);
    $("testProtein").onclick = () => actions.fire(this.event);
    $("toControls").onclick = () => actions.controls(this.key, proteins[this.key][6] || "signals");
    $("toFeedback").onclick = () => actions.feedback(this.key === "th" ? "thLoop" : "redox");
    $("proteinTissue").onclick = () => actions.tissue(this.key === "syn" ? "lewy" : "nigra");
    document.querySelectorAll("[data-region]").forEach(b => {
      b.onclick = () => this.select(b.dataset.region === "terminal" ? "vmat" : Striatum.receptor(actions.sim().p));
    });
    $("spin").onclick = () => this.spin(!this.auto);
    $("ligand").onclick = () => {
      this.highlight = !this.highlight;
      $("ligand").setAttribute("aria-pressed", this.highlight);
      this.draw();
    };
    $("orient").onclick = () => { this.reset(); this.spin(false); this.draw(); };
    $("larger").onclick = () => { this.zoom = Math.min(3, this.zoom + 0.25); this.draw(); };
    $("smaller").onclick = () => { this.zoom = Math.max(0.5, this.zoom - 0.25); this.draw(); };
    let drag;
    this.canvas.onpointerdown = e => {
      this.spin(false);
      this.canvas.setPointerCapture(e.pointerId);
      drag = [e.clientX, e.clientY, this.yaw, this.pitch];
    };
    this.canvas.onpointermove = e => {
      if (!drag) return;
      this.yaw = drag[2] + (e.clientX - drag[0]) / 75;
      this.pitch = drag[3] + (e.clientY - drag[1]) / 75;
      this.draw();
    };
    this.canvas.onlostpointercapture = () => { drag = null; };
    this.canvas.onkeydown = e => {
      if (!e.key.startsWith("Arrow")) return;
      e.preventDefault();
      this.spin(false);
      this.yaw += 0.15 * ((e.key === "ArrowRight") - (e.key === "ArrowLeft"));
      this.pitch += 0.15 * ((e.key === "ArrowDown") - (e.key === "ArrowUp"));
      this.draw();
    };
  }

  reset() { this.yaw = 0.3; this.pitch = -1.18; this.zoom = 1; }
  spin(on) {
    this.auto = on;
    document.getElementById("spin").setAttribute("aria-pressed", on);
  }

  select(key = this.key, part) {
    const $ = id => document.getElementById(id);
    const [name, defaultId, title, place, role, note] = proteins[key];
    const variant = this.actions.sim().p.variant;
    const id = key === "nqo1" ? nqoStructures[variant] : part || defaultId;
    this.structureId = id;
    const data = backbones[id];
    this.key = key;
    this.region = place === "MSN" ? "msn" : place === "DA terminal" ? "terminal" : "fibril";
    this.actions.selected(key);
    this.highlight = key === "nqo1" || id === "6ZVP";
    $("ligand").hidden = !data.dopamine.length && !data.fad?.length;
    $("ligand").textContent = key === "nqo1" ? "FAD + sites" : id === "6ZVP" ? "DA + Ser40" : "Bound dopamine";
    $("ligand").setAttribute("aria-pressed", this.highlight);
    $("structureParts").replaceChildren();
    $("structureParts").hidden = !structureParts[key];
    for (const [label, pdb] of Object.entries(structureParts[key] || {})) {
      const button = document.createElement("button");
      button.setAttribute("aria-pressed", pdb === id);
      button.textContent = label;
      button.onclick = () => {
        if (key === "nqo1") this.actions.setVariant(label);
        this.select(key, pdb);
        $("structureParts").querySelector('[aria-pressed="true"]').focus({ preventScroll: true });
      };
      $("structureParts").append(button);
    }
    $("proteinChoice").value = key;
    $("proteinName").textContent = key === "nqo1" ? `NQO1 \u00b7 ${variant}` : title;
    $("proteinRole").textContent = key === "psd95" ? moduleRoles[id] + " " + role : role;
    if (key === "nqo1" || id === "6ZVP") {
      const [r139, p187] = Object.keys(data.sites);
      const legend = document.createElement("span");
      legend.className = "site-legend";
      legend.innerHTML = id === "6ZVP"
        ? '<b class="gold">Dopamine</b><b class="cyan">Ser40 site</b>'
        : `<b class="gold">FAD</b><b class="cyan">${r139}</b><b class="purple">${p187}</b>`;
      $("proteinRole").prepend(legend);
    }
    const origin = { ampa: "Rat", nmda: "Xenopus", pde: "Human GAF domain", psd95: "Rat module" }[key] || "Human";
    $("structureSource").innerHTML = `<a href="https://www.rcsb.org/structure/${id}" rel="noopener" target="_blank">PDB ${id} &#8599;</a><span>${origin} &middot; ${data.chains} &middot; C&alpha; trace</span>`;
    $("structureNote").textContent = note || "Human receptor chain from a rotigotine-bound G-protein complex. Accessory proteins and ligand are omitted. This is a representative experimental construct.";
    $("proteinControl").hidden = key === "syn";
    $("proteinTissue").hidden = !["th", "syn"].includes(key);
    $("toFeedback").hidden = key !== "th";
    $("toControls").textContent = key === "nqo1" ? "Feedback controls" : "Neuron controls";
    const expression = /^d\d$/.test(key) || key === "nqo1" || key === "psd95";
    $("activityName").textContent = key === "a2a" ? "A2A adenosine drive" : name + (expression ? " expression" : " activity");
    this.event = key === "gabaA" ? "ips" : ["ampa", "nmda", "psd95"].includes(key) ? "eps" : "burst";
    $("testProtein").textContent = ({ ips: "GABA input", eps: "Glutamate", burst: "DA burst" })[this.event];
    document.querySelectorAll("[data-region]").forEach(b => b.setAttribute("aria-pressed", b.dataset.region === this.region));
    this.reset();
    this.map();
    this.read();
    this.draw();
  }

  draw() {
    const c = this.canvas, dpr = Math.min(2, devicePixelRatio);
    const w = Math.round(c.clientWidth * dpr), h = Math.round(c.clientHeight * dpr);
    if (!w || !h) return;
    if (w !== c.width || h !== c.height) { c.width = w; c.height = h; }
    const scale = MolecularArt.paint(c, this.structureId, this.yaw, this.pitch, this.zoom, false, this.highlight);
    document.getElementById("molecularScale").style.width = `${10 * scale / dpr}px`;
  }

  read() {
    const $ = id => document.getElementById(id);
    const { p, s, c, flux, t, spikes, m } = this.actions.sim();
    const key = this.key;
    if (key === "syn") return;
    if (this.region === "terminal") this.particles(t);
    $("activity").value = p[key];
    $("activity").style.setProperty("--progress", `${p[key] * 50}%`);
    $("activityValue").textContent = p[key].toFixed(2) + "\u00d7";
    const current = {
      vmat: ["Loading", flux.pack, "au/s"], dat: ["Reuptake", flux.uptake, "au/s"],
      th: ["L-DOPA synthesis", flux.synthesis, "au/s"],
      nqo1: ["Quinone reduction", flux.reduce, "au/s"], psd95: ["AMPA retention", m.ampaRetention, "\u00d7"],
      auto: ["D2 feedback", t.feedback], pka: ["PKA", s.pka], pde: ["cAMP", s.camp],
      a2a: ["Gs / Golf drive", s.golf], maoA: ["MAO-A oxidation", flux.oxidizeA, "au/s"],
      maoB: ["MAO-B oxidation", flux.oxidizeB, "au/s"], ampa: ["AMPA", c.ampa, "nS"],
      nmda: ["NMDA current", c.nmdaCurrent, "pA"], gabaA: ["GABA-A", c.gabaA, "nS"]
    }[key] || ["Receptor drive", s[key]];
    $("proteinEffect").innerHTML = `<div class="row"><span>${current[0]}</span><b>${current[1].toFixed(3)} ${current[2] || "relative"}</b></div>`;
    const readings = [["Outside DA", t.da.toFixed(1), "nM"], ["Vesicular DA", Math.round(t.ves), "au"],
      [`${c.sample === "l3" ? "L3" : p.type} membrane`, c.v.toFixed(1), "mV"], ["Firing", spikes.length, "Hz"]];
    $("atlasReadings").innerHTML = readings.map(([label, value, unit]) =>
      `<span>${label}<br><b>${value}</b> ${unit}</span>`).join("");
    for (const site of document.querySelectorAll("[data-site]")) {
      const activity = site.dataset.site === "nqo1" ? Striatum.nqoCapacity(t, p) : p[site.dataset.site];
      site.classList.toggle("off", !activity);
      site.querySelector("small").textContent = activity ? activity.toFixed(2) + "\u00d7" : "Off";
    }
  }

  particles(t) {
    const canvas = document.getElementById("particles");
    const g = canvas.getContext("2d");
    const { reserve, ready } = Striatum.filling(t);
    const pool = (cx, cy, radius, fraction) => {
      const count = Math.round(radius * 0.65 * fraction);
      for (let i = 0; i < count; i++) {
        const angle = i * 2.4, r = Math.sqrt((i * 0.633 + 0.14) % 1) * (radius - 24);
        dot(cx + r * Math.cos(angle), cy + r * Math.sin(angle));
      }
    };
    const dot = (x, y) => {
      g.beginPath(); g.arc(x, y, 6, 0, 2 * Math.PI); g.fillStyle = "#fa9749"; g.fill();
      g.beginPath(); g.arc(x - 1, y - 1, 3, 0, 2 * Math.PI); g.fillStyle = "#ffda86"; g.fill();
    };
    g.clearRect(0, 0, canvas.width, canvas.height);
    pool(810, 208, 174, reserve);
    pool(573, 92, 67, reserve);
    pool(1035, 480, 92, ready);
    for (let i = 0; i < Math.round(64 * t.da / (t.da + 90)); i++) dot((i * 217 + 105) % 1180, 678 + (i * 51) % 112);
    for (let i = 0; i < Math.round(60 * t.cyt / (t.cyt + 460)); i++) dot(72 + (i * 147) % 417, 53 + (i * 73) % 190);
  }

  map() {
    const sites = document.getElementById("sites");
    const fibril = this.region === "fibril";
    sites.replaceChildren();
    document.getElementById("particles").hidden = this.region !== "terminal";
    document.getElementById("atlasReadings").hidden = fibril;
    document.getElementById("proteinStage").querySelector("h1").textContent = fibril ? "Lewy fold reference" : "Protein locations";
    document.getElementById("proteinStage").querySelector(".map-help").textContent = fibril ?
      "One resolved filament segment from human brain tissue. Not the pictured donor or a live model variable." :
      "Select a protein to inspect it. Positions, sizes and copy numbers are illustrative.";
    const canvas = document.getElementById("compartment");
    if (fibril) {
      canvas.width = 1100; canvas.height = 700;
      MolecularArt.paint(canvas, "8A9L", 0.18, 0.2, 1);
      return;
    }
    const terminal = this.region === "terminal";
    const optional = ["d3", "d4", "d5"].includes(this.key) ? this.key : "d2";
    const points = terminal ? [
      ["th", 11, 15], ["nqo1", 32, 15], ["vmat", 57, 42], ["dat", 34, 78], ["auto", 77, 78],
      ["maoA", 12, 47], ["maoB", 35, 44]
    ] : [
      ["ampa", 11, 31], ["nmda", 30, 24], ["d1", 49, 21], [optional, 68, 24], ["a2a", 87, 30],
      ["psd95", 12, 62], ["pka", 36, 66], ["pde", 58, 66], ["gabaA", 83, 76]
    ];
    for (const [key, x, y] of points) {
      const button = document.createElement("button");
      button.dataset.site = key;
      button.style.left = `${x}%`; button.style.top = `${y}%`;
      button.setAttribute("aria-pressed", key === this.key);
      const id = key === "nqo1" ? nqoStructures[this.actions.sim().p.variant] : undefined;
      button.innerHTML = `<img alt="" src="${MolecularArt.thumbnail(key, id).toDataURL()}"><span>${proteins[key][0]}<small></small></span>`;
      button.onclick = () => {
        this.select(key);
        const panel = document.getElementById("proteinInspector");
        panel.scrollTop = 0;
        if (panel.getBoundingClientRect().top + 280 > innerHeight) panel.scrollIntoView({ block: "start" });
      };
      sites.append(button);
    }
    this.backdrop(canvas, terminal);
  }

  backdrop(canvas, terminal) {
    const w = 1200, h = 800;
    canvas.width = w; canvas.height = h;
    const g = canvas.getContext("2d");
    let seed = 1324;
    const rand = () => ((seed = (Math.imul(1664525, seed) + 1013904223) >>> 0) / 4294967296);
    const spot = (x, y, r, color) => {
      g.fillStyle = color; g.beginPath(); g.arc(x, y, r, 0, 2 * Math.PI); g.fill();
    };
    const lipid = (x, y, angle, color, size = 1) => {
      g.save(); g.translate(x, y); g.rotate(angle); g.scale(size, size);
      g.lineWidth = 2.5; g.strokeStyle = color + "8a";
      for (const d of [-1, 1]) {
        g.beginPath(); g.moveTo(d * 2, -10); g.lineTo(d * 2 + 1, -4);
        g.lineTo(d * 2, 2); g.lineTo(d * 2 + 1, 10); g.stroke();
        spot(0, d * 13, 4.8, color); spot(-1, d * 13 - 1, 2.4, "#ffffff6b");
      }
      g.restore();
    };
    const boundary = x => terminal ? 635 + Math.cos(x / 193) * 21 : 164 + 114 * ((x - 600) / 600) ** 2;
    const fill = g.createRadialGradient(600, 380, 20, 600, 380, 680);
    fill.addColorStop(0, "#233448"); fill.addColorStop(1, "#0f1926");
    g.fillStyle = fill; g.beginPath(); g.moveTo(0, terminal ? 0 : h);
    for (let x = 0; x <= w; x++) g.lineTo(x, boundary(x));
    g.lineTo(w, terminal ? 0 : h); g.fill();
    for (let i = 0; i < 3900; i++) spot(rand() * w, rand() * h, rand() * 2, "#9fc9dd28");
    for (let x = 0; x <= w; x += 10) lipid(x, boundary(x), Math.atan(boundary(x + 1) - boundary(x)), "#739fc0", 1.24);
    function vesicle(cx, cy, r) {
      const f = g.createRadialGradient(cx, cy, 1, cx, cy, r);
      f.addColorStop(0, "#1b1921"); f.addColorStop(0.74, "#54351f"); f.addColorStop(1, "#995c27");
      spot(cx, cy, r, f);
      for (let a = 0; a < 6.28; a += 8 / r) lipid(cx + r * Math.cos(a), cy + r * Math.sin(a), a + Math.PI / 2, "#e4a75e", 0.88);
    }
    const label = (text, x, y, subtle = false) => {
      const name = document.createElement("span");
      name.className = "compartment-name" + (subtle ? " subtle" : "");
      name.textContent = text;
      name.style.left = `${x / 12}%`; name.style.top = `${y / 8}%`;
      document.getElementById("sites").append(name);
    };
    if (terminal) {
      vesicle(810, 208, 174); vesicle(1035, 480, 92); vesicle(573, 92, 67);
      g.save(); g.translate(288, 424); g.rotate(-0.16);
      g.beginPath(); g.ellipse(0, 0, 225, 95, 0, 0, Math.PI * 2);
      g.fillStyle = "#4c2d37"; g.fill(); g.lineWidth = 8; g.strokeStyle = "#bb6974"; g.stroke();
      for (let i = -5; i <= 5; i++) {
        const r = 69 * Math.sqrt(1 - (i / 6) ** 2);
        g.beginPath(); g.moveTo(i * 36, -r); g.bezierCurveTo(i * 36 + 29, -r * 0.25, i * 36 - 30, r / 2, i * 36, r);
        g.lineWidth = 10; g.strokeStyle = "#e58c797a"; g.stroke();
      }
      g.restore();
      label("MITOCHONDRION", 269, 550, true); label("RESERVE", 834, 418);
      label("CYTOSOL", 248, 57, true); label("EXTRACELLULAR SPACE", 650, 748, true);
    } else {
      label("EXTRACELLULAR SPACE", 600, 58);
      label("POSTSYNAPTIC CYTOPLASM", 430, 736);
      for (let i = 0; i < 34; i++) {
        const y = 340 + rand() * 430;
        g.beginPath(); g.moveTo(-50, y); g.bezierCurveTo(310, y - 140, 600, y + 180, 1200, y - 120);
        g.strokeStyle = i % 2 ? "#9673b428" : "#8ebdcb22"; g.lineWidth = 3 + rand() * 6; g.stroke();
      }
      // GABAergic conductance belongs to the model soma, a separate membrane patch.
      g.beginPath(); g.arc(1220, 855, 362, 0, Math.PI * 2); g.fillStyle = "#101626"; g.fill();
      for (let a = 3; a < 4.7; a += 0.027) lipid(1220 + 362 * Math.cos(a), 855 + 362 * Math.sin(a), a + Math.PI / 2, "#a88dcf", 1.1);
      label("SOMATIC PATCH", 1060, 750, true);
    }
  }
}
