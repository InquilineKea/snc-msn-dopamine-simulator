"use strict";

const $ = id => document.getElementById(id);
const all = selector => document.querySelectorAll(selector);
const M = Striatum;
const view = new NeuronView($("neuron"));
const terminalView = new TerminalView($("terminalMap"), selectTransport);
const icons = {
  scope: "M5 21h15M12 21v-4M4 17h11a6 6 0 0 0 1-12M5 11l5-9 5 3-5 9zM4 14l3 2",
  rotate: "M3 11c0-3 4-5 9-5s9 2 9 5-4 6-9 6H7m3-3-3 3 3 3",
  vesicle: "M22 12a10 10 0 1 1-20 0 10 10 0 0 1 20 0M10 9a1 1 0 1 1-2 0 1 1 0 0 1 2 0m7 2a1 1 0 1 1-2 0 1 1 0 0 1 2 0m-5 5a1 1 0 1 1-2 0 1 1 0 0 1 2 0",
  forward: "M3 5l9 7-9 7zM12 5l9 7-9 7z",
  book: "M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14",
  download: "M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5",
  reset: "M3 4v6h6M3.5 10a9 9 0 1 1 1 7",
  pause: "M6 5h4v14H6zM14 5h4v14h-4z",
  play: "M6 4l13 8-13 8z",
  lens: "M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0m-2 5 6 6M7 10h6m-3-3v6",
  expand: "M3 9V4h5m8 0h5v5M3 15v5h5m8 0h5v-5",
  tag: "M3 4h9l10 10-8 8L3 12zM9 8a1 1 0 1 1-2 0 1 1 0 1 1 2 0",
  plus: "M5 12h14M12 5v14", minus: "M5 12h14", x: "M6 6l12 12M6 18 18 6",
  pulse: "M2 12h5l3-9 4 18 3-9h5", bars: "M3 14v-4m4 8V6m5 15V3m5 13V8m4 6v-4",
  dots: "M10 5a3 3 0 1 1-6 0 3 3 0 1 1 6 0m10 5a3 3 0 1 1-6 0 3 3 0 1 1 6 0M11 18a3 3 0 1 1-6 0 3 3 0 1 1 6 0M9.5 6.5l5 2M7 8l1 7m2 1 5-4",
  bolt: "M14 2 4 14h7l-1 8 10-13h-7z", out: "M6 18 18 6M8 6h10v10",
  branch: "M12 21V9l-5-5m5 5 5-5m-5 12-8-5m8 5 8-5M4 8v3H1m19-3v3h3M7 2v2H4m13-2v2h3",
  tune: "M3 7h4m4 0h10M3 17h10m4 0h4M11 7a2 2 0 1 1-4 0 2 2 0 1 1 4 0m6 10a2 2 0 1 1-4 0 2 2 0 1 1 4 0",
  up: "M2 15h5l3-11q1 11 12 11", down: "M2 9h5l3 11Q11 9 22 9",
  arrow: "M4 12h16m-6-6 6 6-6 6"
};
const icon = key => `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="${icons[key]}"/></svg>`;
all("[data-icon]").forEach(el => { el.innerHTML = icon(el.dataset.icon); });

let sim, running = true, plot = "voltage", page = "inputs", toastTimer;
let workspace = "cell";
let capture = null;
const map = view.map;
const feedback = new FeedbackView();
const tissue = new TissueViewer(
  key => switchWorkspace("molecules", key),
  (title, body) => { $("results").innerHTML = body; modal("results", title); }
);
const molecules = new MoleculeViewer({
  sim: () => sim,
  selected(key) {
    const reference = key === "syn";
    useLoopPlots(key === "nqo1" || key === "th");
    $("proteinStage").classList.toggle("reference", reference);
    setReference(reference);
    if (!reference) selectPlot(proteinPlot(key));
  },
  setVariant,
  feedback: mode => switchWorkspace("loops", mode),
  control(key, value) {
    const control = $(`param-${key}`);
    control.value = value;
    control.oninput();
  },
  fire: kind => stimulate(kind),
  tissue: key => switchWorkspace("tissue", key),
  controls(key, where) {
    if (key === "nqo1") {
      switchWorkspace("loops", "redox");
      return focusSlider(key);
    }
    switchWorkspace("cell");
    tab(where);
    focusSlider(key);
  }
});

function proteinPlot(key) {
  if (key === "nqo1") return "redox";
  if (key === "th") return "thLoop";
  if (key === "psd95") return "psp";
  if (key === "vmat") return "stores";
  if (proteins[key][6] === "inputs") return "psp";
  return proteins[key][3] === "MSN" ? "signal" : "da";
}
function useLoopPlots(on) {
  const systems = !on && workspace === "cell" && page === "systems";
  const circuit = !on && workspace === "cell" && page === "circuit";
  $("plots").hidden = on || systems || circuit;
  $("circuitPlots").hidden = !circuit;
  $("cellPlots").hidden = !systems;
  $("loopPlots").hidden = !on;
}
function setVariant(variant) {
  sim.p.variant = variant;
  sim.flux = M.rates(sim.t, sim.p, M.terminalHz(sim));
  $("preset").value = "custom";
}
function setReference(reference) {
  if (reference) $("toast").hidden = true;
  document.querySelector(".recording").hidden = document.querySelector(".transport").hidden =
    $("export").hidden = $("exportRun").hidden = reference;
  $("still").hidden = !reference;
  $("still").textContent = workspace === "tissue" ? "Published microscopy \u00b7 simulation paused" : "Structure reference \u00b7 simulation paused";
}
function switchWorkspace(mode, key) {
  endCapture();
  workspace = mode;
  document.querySelector("main").dataset.mode = mode;
  all("[data-workspace]").forEach(b => b.setAttribute("aria-pressed", b.dataset.workspace === mode));
  document.querySelector(".cell-view").hidden = $("experiment").hidden = mode !== "cell";
  $("proteinStage").hidden = $("proteinInspector").hidden = mode !== "molecules";
  $("feedbackStage").hidden = $("feedbackInspector").hidden = mode !== "loops";
  $("tissueStage").hidden = $("slides").hidden = mode !== "tissue";
  setReference(mode === "tissue");
  useLoopPlots(mode === "loops");
  if (mode === "loops") {
    feedback.select(key || feedback.mode);
    selectPlot(feedback.mode);
  }
  if (mode === "cell" && page === "circuit") selectPlot("pairV");
  else if (mode === "cell" && page === "systems") Instruments.display();
  else if (mode === "cell" && !document.querySelector(`#plots [data-plot="${plot}"]`)) {
    selectPlot(page === "proteins" ? "da" : "voltage");
  }
  if (mode === "tissue") tissue.select(key || tissue.key, key ? 0 : tissue.channel);
  if (mode === "molecules") {
    molecules.select(key);
    $("proteinInspector").scrollTop = 0;
  }
  window.scrollTo(0, 0);
  render();
}
const colors = { cyan: "#5de2e2", purple: "#bc9bff", gold: "#ffb161", green: "#69e3ac", muted: "#9babc0" };
const format = (n, digits = 1) => n.toFixed(digits);
const signed = n => `${n > 0 ? "+" : ""}${n}`;
const count = n => n.toLocaleString("en-US");
function notice(message) {
  clearTimeout(toastTimer);
  $("toast").textContent = message;
  $("toast").hidden = false;
  toastTimer = setTimeout(() => { $("toast").hidden = true; }, 2700);
}

// Each descriptor is a parameter name, title and optional range, unit, tint and help.
const sliders = [];
function controls(parent, rows, prefix = "param") {
  for (const [key, title, min = 0, max = 2, step = 0.05, unit = "x", tint = "gold", help] of rows) {
    const el = document.createElement("label");
    el.className = "slider";
    el.style.setProperty("--color", colors[tint] || "#c7d4e5");
    el.innerHTML = `<span class="row"><span>${title}</span><output></output></span>
      ${help ? `<small>${help}</small>` : ""}
      <input type="range" aria-label="${title}" id="${prefix}-${key}" min="${min}" max="${max}" step="${step}">`;
    parent.append(el);
    const input = el.querySelector("input");
    const update = () => {
      const val = sim.p[key];
      input.value = val;
      const text = unit === "x" ? `${format(val, 2)}\u00d7` : unit === "%" ? `${Math.round(val * 100)}%` :
        `${step < 1 ? format(val) : count(val)} ${unit}`.trim();
      el.querySelector("output").textContent = text;
      input.setAttribute("aria-valuetext", text);
      el.style.setProperty("--progress", `${(val - min) / (max - min) * 100}%`);
    };
    input.oninput = () => {
      endCapture();
      sim.p[key] = Number(input.value);
      if (key === "stubby" || key === "mushroom") Anatomy.resize(sim.c, sim.p);
      sim.flux = M.rates(sim.t, sim.p, M.terminalHz(sim));
      sim.m = M.membrane(sim.p, sim.s);
      $("preset").value = "custom";
      if (["th", "auto", "injury", "translation", "nak", "serca", "camk", "psd95", "bdnf"].includes(key)) updateParams();
      else update();
      render();
    };
    sliders.push(update);
  }
}
function fold(id, title, text, rows, open = false) {
  const group = document.createElement("details");
  group.innerHTML = `<summary>${title}</summary><p>${text}</p>`;
  group.open = open;
  controls(group, rows);
  $(id).append(group);
}

controls($("powerControls"), [
  ["fuel", "Mitochondrial supply", 0, 1.5, 0.05, "%", "gold"],
  ["serca", "SERCA / ER calcium uptake", 0, 2, 0.05, "x", "cyan"],
  ["mcu", "MCU / mitochondrial calcium uptake"],
  ["translation", "Protein translation", 0, 2, 0.05, "x", "purple"]
]);
controls($("channelSliders"), [
  ["persistent", "L3 persistent sodium"],
  ["adaptation", "L3 slow K adaptation"],
  ["nav", "NaV / spike initiation", 0, 2, 0.05, "x", "cyan"],
  ["kv", "KV / repolarization"],
  ["vdcc", "CaV / calcium entry", 0, 2, 0.05, "x", "purple"],
  ["sk", "SK / calcium-activated K"],
  ["nak", "Na/K ATPase", 0, 2, 0.05, "x", "cyan"]
]);
controls($("driveControls"), [
  ["current", "Injected current", -100, 600, 5, "pA", "plain"],
  ["glut", "Glutamate input", 0, 100, 1, "Hz", "cyan"],
  ["gaba", "GABA input", 0, 100, 1, "Hz", "purple"],
  ["tonic", "Dopamine firing", 0, 20, 0.5, "Hz", "gold"]
]);
controls($("synControls"), [
  ["eps", "Excitatory event", 0, 30, 0.5, "nS", "cyan"],
  ["ips", "Inhibitory event", 0, 40, 0.5, "nS", "purple"],
  ["egaba", "GABA-A reversal", -90, -45, 1, "mV", "purple"],
  ["ampa", "AMPA", 0, 2, 0.05, "x", "cyan"], ["nmda", "NMDA", 0, 2, 0.05, "x", "cyan"],
  ["gabaA", "GABA-A", 0, 2, 0.05, "x", "purple"], ["gabaB", "GABA-B", 0, 2, 0.05, "x", "purple"]
]);
fold("enzymes", "Synthesis", "Tyrosine to L-DOPA via TH, then to dopamine via AADC. GCH1 and QDPR supply and recycle the BH4 cofactor.", [
  ["tyr", "Tyrosine availability"], ["th", "TH / tyrosine hydroxylase"],
  ["gch", "GCH1 / BH4 synthesis"], ["qdpr", "QDPR / BH4 recycling"], ["aadc", "AADC / DDC"]
], true);
controls($("vmatControls"), [
  ["vmat", "VMAT2 / SLC18A2", 0, 2, 0.05, "x", "purple"],
  ["pump", "V-ATPase proton pump", 0, 2, 0.05, "x", "cyan"]
]);
controls($("cycling"), [
  ["leak", "Vesicle DA leak", 0, 3, 0.05],
  ["refill", "Ready pool replenishment", 0, 2, 0.05]
]);
fold("enzymes", "Release & reuptake", "Calcium entry and SNAREs govern release. DAT recycles DA; terminal D2 autoreceptors restrain release and synthesis.", [
  ["cav", "CaV2 calcium entry"], ["snare", "SNARE fusion"],
  ["dat", "DAT / SLC6A3"], ["auto", "D2 autoreceptor"]
]);
fold("enzymes", "Degradation", "MAO generates DOPAL; ALDH converts it to DOPAC. COMT contributes to HVA via DOPAC or 3-MT. The latter route lumps several reactions.", [
  ["maoA", "MAO-A"], ["maoB", "MAO-B"], ["aldh", "ALDH"], ["comt", "COMT"]
]);
controls($("receptors"), [
  ["d1", "D1 / Golf"], ["d2", "D2 / Gi/o"], ["d3", "D3 / Gi/o"],
  ["d4", "D4 / Gi/o"], ["d5", "D5 / Gs"]
]);
fold("complexes", "Heteromers & receptor partners", "The proposed trimer reduces D2 coupling when all three partners are active. Try D2 with cortical input. The disputed D1-D2 route adds Gq/PLC and needs both receptors. Both are off by default.", [
  ["a2a", "A2A / adenosine drive"], ["m5", "mGlu5 / glutamate coupling"],
  ["trimer", "A2A-D2-mGlu5 coupling", 0, 1, 0.05, "%"],
  ["dimer", "D1-D2 / Gq hypothesis", 0, 1, 0.05, "%"]
], true);
fold("kinases", "Intracellular proteins", "Change relative activity. cAMP production and removal, phosphorylation and the arrestin branch affect different downstream readouts.", [
  ["ac", "AC5"], ["pde", "PDE10A"], ["pka", "PKA"], ["darpp", "DARPP-32"],
  ["arr", "Beta-arrestin 2"], ["camk", "CaMKII"]
]);
const tracks = [
  ["Receptor drive", ["d1", "D1"], ["d2", "D2"], ["d3", "D3"], ["d4", "D4"], ["d5", "D5"], ["tri", "Trimer effect"], ["pair", "D1-D2 effect"]],
  ["G proteins and phosphorylation", ["golf", "Gs / Golf"], ["gi", "Gi/o"], ["bg", "Gi/o beta-gamma"], ["ac", "AC5"], ["camp", "cAMP"], ["pka", "PKA"], ["darpp", "pThr34 DARPP"], ["pp1", "PP1"]],
  ["Arrestin and plasticity", ["arr", "Arrestin 2"], ["akt", "Akt"], ["gsk", "GSK3"], ["plc", "PLC"], ["ip3", "IP3"], ["pkc", "PKC"], ["pp2b", "Calcineurin"], ["ca", "Calcium"], ["camk", "CaMKII"], ["erk", "ERK"], ["creb", "CREB"]]
];
$("cascade").innerHTML = `<p>Relative activity, not percent occupancy. Bars saturate at 1; numbers can exceed it.</p>` +
  tracks.map(([title, ...rows]) => `<div class="track"><strong>${title}</strong>` +
    rows.map(([key, name]) => `<div class="row"><span>${name}</span><i></i><b id="sig-${key}"></b></div>`).join("") + "</div>").join("");
controls($("structure"), [
  ["stubby", "Stubby", 0, 1000, 1, "", "cyan"], ["mushroom", "Mushroom", 0, 1500, 1, "", "gold"]
]);
controls($("scaffoldControls"), [
  ["psd95", "PSD-95 / DLG4 scaffold", 0, 2, 0.05, "x", "cyan", "Changes AMPA retention and the spine growth response, not the amount of glutamate."]
]);
controls($("redoxControls"), [
  ["nqo1", "NQO1 expression"], ["fad", "FAD availability", 0, 2, 0.05, "x", "cyan"],
  ["stress", "Oxidant load", 0, 1, 0.05, "%", "purple"]
]);
controls($("spliceControl"), [["fullLength", "Full-length R139W fraction", 0, 1, 0.05, "%", "cyan"]]);
controls($("thControls"), [
  ["thBrake", "Product inhibition"], ["terminalPKA", "Terminal PKA drive", 0, 2, 0.05, "x", "cyan"]
]);
controls($("thControls"), [["auto", "D2 autoreceptor"], ["th", "TH activity"]], "feedback");
controls($("energyControls"), [
  ["respiration", "Respiratory capacity", 0, 1.5, 0.05, "%"],
  ["pgc", "PGC-1\u03b1 / NRF1 response", 0, 2, 0.05, "x", "cyan"],
  ["nrf2", "NRF2 / ARE response", 0, 2, 0.05, "x", "purple"]
]);
controls($("training"), [
  ["delay", "Cue delay after train", 0, 4, 0.1, "s"],
  ["practice", "Learning drive", 0, 1, 0.05, "%", "cyan"],
  ["age", "Aging burden", 0, 1, 0.05, "%", "purple"],
  ["injury", "Injury / pruning pressure", 0, 1, 0.05, "%", "purple"],
  ["bdnf", "BDNF / trophic support"]
]);

function values(id, rows) {
  $(id).innerHTML = rows.map(([name, val]) => `<div class="row"><span>${name}</span><b>${val}</b></div>`).join("");
}
const pspValue = r => r.fired ? "spike" : `${signed(format(r.peak, 2))} mV`;
function loadingMeters() {
  const { p, t, flux } = sim;
  $("cytMeter").textContent = format(t.cyt, 0);
  $("vesMeter").textContent = format(t.ves, 0);
  $("packMeter").textContent = format(flux.pack);
  $("releaseMeter").textContent = format(flux.release);
  $("outsideMeter").textContent = format(t.da);
  if (page !== "vesicles") return;
  all("[data-vmat]").forEach(b => b.setAttribute("aria-pressed", p.vmat === Number(b.dataset.vmat)));
  const net = flux.pack - flux.release - flux.leak;
  $("loadingState").textContent = Math.abs(net) < 0.05 ? "Vesicle storage is balanced" :
    `Vesicle stores ${net > 0 ? "gaining" : "losing"} ${format(Math.abs(net))} au/s`;
  $("loadingHelp").textContent = !p.vmat ? "Loading is blocked. Already stored dopamine can still be released. Run 10 s to see depletion." :
    !p.pump ? "The proton pump is off. VMAT2 slows as the gradient dissipates." :
    !p.refill ? "The ready pool is draining even if the reserve is full." :
    "VMAT2 trades two protons for one dopamine molecule. Select a protein on the diagram to adjust it.";
  if ($("otherTransport").open) {
    values("transportFlux", [["DA leak", format(flux.leak) + " au/s"], ["Replenishment", format(flux.refill) + " au/s"],
      ["DAT uptake", format(flux.uptake) + " au/s"], ["DOPAL", format(t.dopal) + " au"]]);
  }
}
function meters() {
  const { t, c, s, m, p, flux, time } = capture ? capture.frame : sim;
  const pad = (n, len = 2) => String(n).padStart(len, "0");
  $("clock").textContent = `${pad(Math.floor(time / 60000))}:${pad(Math.floor(time / 1000) % 60)}.${pad(time % 1000, 3)}`;
  if (workspace === "molecules") return molecules.read();
  if (workspace === "loops") return feedback.draw(sim, running);
  $("vm").textContent = format(c.v);
  $("hz").textContent = capture ? capture.frame.rate : sim.spikes.length;
  $("da").textContent = format(t.da);
  $("cellATP").textContent = Math.round(100 * c.atp);
  $("count").textContent = count(c.sample ? c.counts.reduce((a, b) => a + b, 0) : p.stubby + p.mushroom);
  if (page === "systems") return Instruments.read();
  if (page === "circuit") return CircuitPanel.read();
  if (!$("terminalMap").hidden) loadingMeters();
  if (page === "inputs") {
    if (!capture) Instruments.sync();
    const x = c.nodes[map.probe];
    $("probeV").textContent = format(x.v);
    $("probeCa").textContent = format(x.ca, 2);
    $("probeATP").textContent = Math.round(100 * x.atp) + "%";
    $("probeOut").textContent = format(c.output, 3);
    if ($("homeostasis").open) {
      values("organelleReadout", [["Probe / ER calcium", format(x.er, 2)], ["Probe / mitochondrial Ca", format(x.mito, 2)],
        ["Nuclear calcium", format(c.nuclear, 3)], ["CREB activity", format(s.creb, 2)], ["Transcript", format(c.transcript, 2)],
        ["Synaptic protein", format(c.protein, 2)], [x.depth ? "Local AMPA scaling" : "Output vesicles ready",
          x.depth ? format(x.weight, 2) + "\u00d7" : Math.round(100 * c.ready) + "%"]]);
    }
    if ($("membraneControls").open) {
      values("currents", [["Probe / Na load", format(x.sodium, 3)], ["NaV", format(x.iNa) + " pA"],
        ["KV", format(x.iK) + " pA"], ["CaV", format(x.iCa) + " pA"], ["Synaptic", format(x.syn) + " pA"],
        ["Na/K pump", format(-x.pump) + " pA"]]);
    }
  }
  if (page === "proteins") {
    $("proteinLoading").textContent = `${format(p.vmat, 2)}\u00d7 activity  /  ${format(flux.pack)} au/s`;
    values("pools", [["L-DOPA", format(t.l)], ["Cytosolic DA", format(t.cyt)], ["Vesicular DA", format(t.ves)],
      ["Extracellular DA", `${format(t.da)} nM`], ["D2 feedback", format(t.feedback, 2)]]);
    values("fluxes", [["DOPAL", t.dopal], ["DOPAC", t.dopac], ["3-MT", t.mt], ["HVA", t.hva],
      ...Object.entries(flux).map(([name, val]) => [`${name} / s`, val])].map(([name, val]) => [name, format(val, 2)]));
  }
  if (page === "signals") {
    values("partners", [["Trimer effect", format(s.tri, 3)], ["D1-D2 effect", format(s.pair, 3)],
      ["Gi/o activity", format(s.gi, 3)], ["cAMP", format(s.camp, 3)]]);
    for (const key in s) {
      const out = $(`sig-${key}`);
      out.textContent = format(s[key], 2);
      out.previousElementSibling.style.setProperty("--value", `${M.clamp(s[key]) * 100}%`);
    }
  }
  if (page === "spines") {
    values("weights", [["Excitatory gain", `${format(m.gain, 2)}\u00d7`], ["Dendritic capacitance", `${format(m.cd)} pF`],
      ["AMPA retention", `${format(m.ampaRetention, 2)}\u00d7`]]);
  }
}

// A fixed-length rolling recording, one sample per ms; retain within-bin spike maxima.
const capacity = 10000;
const recording = new Array(capacity);
const recordingProvenance = RecordingProvenance.create(capacity);
let recordingPhase = "live";
let localV;
let length = 0;
function advance(ms, protocol = null, bias = sim.p.current, background = true, playback = false) {
  if (!playback) Acceleration.flush();
  const parallel = playback && sim.snc && Acceleration.state.live !== "cpu";
  for (let i = 0; i < ms; i++) {
    if (protocol && i === 40 && protocol.kind !== "soma") M.volley(sim, map.probe, protocol.kind === "all");
    const current = !protocol ? bias : protocol.kind === "soma" && i >= 40 && i < 50 ? 950 : 0;
    const peak = M.tick(sim, !protocol && background, current, protocol?.sample,
      parallel ? Acceleration.dispatch : null);
    if (parallel && Acceleration.waiting()) {
      Acceleration.onCommit(() => record(peak, current, protocol, !protocol && background, "parallel-boundary"));
      return i + 1;
    }
    record(peak, current, protocol, !protocol && background, "cpu");
  }
  return ms;
}
function record(peak, current, protocol, background, boundary) {
    const { time, t, c, m, spikes, s, p } = sim;
    const fill = M.filling(t);
    const index = time % capacity;
    for (const x of c.nodes) localV[x.id][index] = x.peak > 0 ? x.peak : x.v;
    const probe = c.nodes[map.probe];
    const site = c.sample && c.sites[map.contact], b = probe.bio;
    // Cache immutable geometry between pruning events. Replay must not read
    // later contact removals or allocate 5,505 full spine states every ms.
    if (protocol && c.sample && protocol.pruned !== c.glia.pruned) {
      protocol.pruned = c.glia.pruned;
      protocol.sites = c.sites.map(({ alive, foot, tip, width, head, node }) => ({ alive, foot, tip, width, head, node }));
      protocol.groups = c.nodes.map(n => n.sites.slice());
    }
    if (protocol) protocol.frames.push({ time, p, rate: spikes.length, t: { ...t }, s: { ...s },
      c: { ...c, sites: protocol.sites, counts: c.counts?.slice(), nodes: c.nodes.map(n => ({
        sites: protocol.groups?.[n.id],
        id: n.id, parent: n.parent, name: n.name, depth: n.depth, diameter: n.diameter, lastInput: n.lastInput,
        input: n.input, v: n.v, ca: n.ca, atp: n.atp, er: n.er, mito: n.mito, weight: n.weight,
        sodium: n.sodium, iNa: n.iNa, iK: n.iK, iCa: n.iCa, syn: n.syn, pump: n.pump
      })) } });
    const epoch = recordingProvenance.observe(time, p, {
      phase: protocol ? "capture" : recordingPhase, protocol: protocol?.kind || "none",
      background_input_enabled: !!background, compute_boundary: boundary
    });
    recording[time % capacity] = {
      time_ms: time, parameter_epoch: epoch, probe_id: map.probe, contact_index: map.contact,
      rng_state_after_sample: sim.seed, burst_remaining_ms: sim.burst, dip_remaining_ms: sim.dip, specimen: c.sample ? Anatomy.geometry(c.sample).name : "reference", soma_mV: peak > 0 ? peak : c.v, first_dendrite_mV: c.dend,
      probe: probe.name, probe_mV: localV[map.probe][index], AIS_mV: localV[1][index], bouton_mV: localV[3][index],
      probe_Ca: probe.ca, probe_ATP: probe.atp, probe_ER: probe.er, probe_mito_Ca: probe.mito,
      probe_Na_load: probe.sodium, cell_ATP: c.atp, nuclear_Ca: c.nuclear, transcript: c.transcript,
      synaptic_protein: c.protein, transmitter: c.sample === "l3" ? "Glu" : "GABA",
      output: c.output, vesicles_ready: c.ready, released: c.released,
      ...(c.sample ? {
        spine_id: site ? site.id : -1, head_mV: site ? site.fraction * probe.v : probe.v, shaft_mV: probe.v,
        head_Ca: site ? site.calcium : 0, dye: probe.tracer, Na_i: probe.ions[0] / probe.volume,
        K_i: probe.ions[1] / probe.volume, Cl_i: probe.ions[2] / probe.volume, K_o: probe.outside[1] / probe.space,
        mitochondria: c.organelles.length, fissions: c.turnover.fissions, fusions: c.turnover.fusions, cleared: c.turnover.cleared,
        glycolysis: b.glycolysis, TCA: b.tca, complex_I: b.ci, complex_II: b.cii, complex_III: b.ciii, complex_IV: b.civ,
        complex_V: b.cv, production: b.production, demand: b.demand,
        GRIA1: probe.localProtein[0], DLG4: probe.localProtein[1], ARC: probe.localProtein[2], ATP1A3: probe.localProtein[3],
        local_glu: probe.glutamate, astro_glu: probe.astroGlu, complement: probe.c3, pruned: c.glia.pruned
      } : {}),
      extracellular_nM: t.da, glutamate_pA: c.exc, gaba_pA: c.inh,
      cAMP: s.camp, PKA: s.pka, CaMKII: s.camk, firing_Hz: spikes.length,
      injected_pA: current, stubby: c.counts?.[0] ?? p.stubby, mushroom: c.counts?.[1] ?? p.mushroom, thin: c.counts?.[2] ?? 0,
      reserve_pct: 100 * fill.reserve, ready_pct: 100 * fill.ready, gradient_pct: 100 * t.gradient,
      cytosol_au: t.cyt, vesicular_au: t.ves, ready_au: t.ready, VMAT2_activity: p.vmat,
      loading_au_s: sim.flux.pack, release_au_s: sim.flux.release,
      leak_au_s: sim.flux.leak, replenishment_au_s: sim.flux.refill, DAT_au_s: sim.flux.uptake,
      NQO1_variant: p.variant, NQO1_capacity: M.nqoCapacity(t, p), quinone_au: t.quinone,
      reduced_au: t.reduced, formation_au_s: sim.flux.autoxidize, reduction_au_s: sim.flux.reduce,
      D2_feedback: t.feedback, terminal_PKA: t.prePKA, Ser40: t.ser40, TH_available: M.thAvailable(t, p),
      synthesis_au_s: sim.flux.synthesis, ROS: t.ros, ATP: t.atp, AMPK: t.ampk,
      NRF2: t.nrf2, PGC1a: t.pgc, TFAM: t.tfam, PSD95: p.psd95, AMPA_retention: m.ampaRetention,
      ...(sim.snc ? CircuitPanel.sample(sim.snc, probe, site, p) : {})
    };
    length = Math.min(capacity, length + 1);
}
const traces = {
  pairV: [["SNc_soma_mV", "SNc", "gold"], ["SNc_axon_mV", "Distal axon", "purple", true], ["soma_mV", "MSN", "cyan"]],
  pairDA: [["extracellular_nM", "Dopamine", "gold"], ["reference_DA_nM", "Pair: no step", "muted", true]],
  trafficking: [["anchored_AMPA_pct", "PSD AMPA", "cyan"], ["reference_AMPA_pct", "Pair: no step", "gold", true]],
  actin: [["F_actin", "F-actin", "green"], ["spine_CaMKII", "CaMKII", "cyan"], ["cofilin", "Cofilin", "gold"]],
  gates: [["probe_Na_nS", "NaV", "gold"], ["probe_Kv4_nS", "Kv4", "purple"], ["probe_Ca_nS", "CaV", "cyan"]],
  redox: [["quinone_au", "Quinones", "gold"], ["reduced_au", "Reduced products", "cyan"]],
  thLoop: [["D2_feedback", "D2 auto", "gold"], ["terminal_PKA", "Pre-PKA", "purple"], ["Ser40", "pSer40", "cyan"]],
  energy: [["ATP", "ATP", "gold"], ["ROS", "ROS", "purple"], ["TFAM", "TFAM", "cyan"]],
  voltage: [],
  contact: [["head_mV", "Head", "gold"], ["shaft_mV", "Shaft", "green"], ["soma_mV", "Soma", "cyan"]],
  metabolic: [["probe_ATP", "Local ATP", "cyan"], ["production", "Supply", "gold"], ["demand", "Demand", "purple"]],
  gene: [["GRIA1", "GRIA1", "gold"], ["DLG4", "DLG4", "cyan"], ["ARC", "ARC", "purple"], ["ATP1A3", "ATP1A3", "green"]],
  outside: [["local_glu", "Glutamate", "gold"], ["astro_glu", "Astrocyte Glu", "cyan"], ["complement", "Complement", "purple"]],
  da: [["extracellular_nM", "Extracellular dopamine", "gold"]],
  stores: [["reserve_pct", "Reserve", "gold", true], ["ready_pct", "Release-ready", "purple"], ["gradient_pct", "H+ gradient", "cyan"]],
  psp: [["glutamate_pA", "AMPA + NMDA", "cyan"], ["gaba_pA", "GABA-A + B", "purple"]],
  signal: [["cAMP", "cAMP", "gold"], ["PKA", "PKA", "cyan"], ["CaMKII", "CaMKII", "purple"]]
};
const units = { voltage: "mV", da: "nM", stores: "%", psp: "pA", signal: "rel.", redox: "au", thLoop: "rel.", energy: "rel." };
Object.assign(units, { contact: "mV", metabolic: "rel.", gene: "rel.", outside: "rel." });
Object.assign(units, { pairV: "mV", pairDA: "nM", trafficking: "%", actin: "rel.", gates: "nS" });
let hover = null;
function selectPlot(key) {
  if (key !== "voltage") endCapture();
  plot = key;
  if (key === "voltage") {
    const x = sim.c.nodes[map.probe];
    traces.voltage = [[0, "Soma", "cyan"], [1, "AIS", "green", true], [3, "Bouton", "purple"]];
    if (x.depth || x.id === 2) traces.voltage.unshift([x.id, x.name, "gold"]);
    if (capture?.split) traces.voltage = [[0, "Focal / soma", "cyan"], ["split", "Split / soma", "gold"]];
  }
  all("[data-plot]").forEach(b => b.setAttribute("aria-pressed", b.dataset.plot === plot));
  $("plotKeys").innerHTML = traces[plot].map(([, name, color, dashed]) =>
    `<span><b style="color:${colors[color]};border-top-style:${dashed ? "dashed" : "solid"}"></b>${name}</span>`).join("");
  $("plot").setAttribute("aria-label", `Simulated ${key} recording in ${units[key]}`);
  graph();
}
function graph() {
  const canvas = $("plot"), g = canvas.getContext("2d");
  const w = canvas.clientWidth, h = canvas.clientHeight, ratio = Math.min(2, devicePixelRatio || 1);
  if (!w || !h) return;
  if (canvas.width !== Math.round(w * ratio) || canvas.height !== Math.round(h * ratio)) {
    canvas.width = Math.round(w * ratio); canvas.height = Math.round(h * ratio);
  }
  g.setTransform(ratio, 0, 0, ratio, 0, 0);
  g.clearRect(0, 0, w, h);
  const span = capture ? capture.samples.length : Number($("window").value);
  const end = capture ? span - 1 : sim.time - Number(Acceleration.waiting());
  const local = ["contact", "trafficking", "actin"].includes(plot);
  const filter = workspace === "cell" && ((page === "systems" && plot !== "voltage") ||
    (page === "circuit" && (local || plot === "gates")));
  const matches = row => !filter || (row?.probe === sim.c.nodes[map.probe].name &&
    (!local || row.spine_id === sim.c.sites[map.contact]?.id));
  const read = capture ? (t, key) => key === "split" ? capture.split[t] : capture.samples[t][key] :
    plot === "voltage" ? (t, key) => localV[key][t % capacity] : (t, key) => recording[t % capacity][key];
  const duration = capture ? span : Math.min(span, length);
  const start = end - duration + 1;
  const left = w < 550 ? 48 : 59, top = 10, width = w - left - 15, height = h - 30;
  const rows = traces[plot];
  let lo = units[plot] === "mV" ? -100 : plot === "psp" ? -400 : 0;
  let hi = { voltage: 60, pairV: 60, contact: 60, da: 50, pairDA: 50, trafficking: 100, stores: 100, psp: 800, redox: 3 }[plot] || 1;
  if (capture?.split) {
    const both = capture.samples.map(row => row[0]).concat(capture.split);
    lo = Math.floor(Math.min(...both) / 5) * 5 - 5;
    hi = Math.ceil(Math.max(...both) / 5) * 5 + 5;
  }
  if (plot !== "voltage" && plot !== "stores") {
    for (let t = start; t <= end; t++) {
      const sample = recording[t % capacity];
      if (!matches(sample)) continue;
      for (const [key] of rows) {
        const n = sample[key];
        while (n > hi) hi *= 2;
        while (n < lo && lo < 0) lo *= 2;
      }
    }
  }
  const x = t => left + width * (1 - (end - t) / span);
  const y = n => top + height * (hi - n) / (hi - lo);
  const line = (a, b, c, d, color) => {
    g.beginPath(); g.strokeStyle = color; g.moveTo(a, b); g.lineTo(c, d); g.stroke();
  };
  g.font = `${w < 550 ? 10 : 11}px Consolas, monospace`;
  g.fillStyle = "#91a4bc"; g.textAlign = "right"; g.textBaseline = "middle";
  g.lineWidth = 1; g.setLineDash([]);
  const divisions = units[plot] === "rel." || plot === "stores" || lo === -100 ? 4 : plot === "da" ? 5 : 3;
  for (let i = 0; i <= divisions; i++) {
    const value = lo + (hi - lo) * i / divisions;
    const pos = y(value);
    line(left, pos, left + width, pos, "#263448");
    g.fillText(`${+value.toFixed(2)}${i === divisions ? " " + units[plot] : ""}`, left - 8, pos);
  }
  g.textAlign = "center";
  const ticks = w < 600 ? 4 : 8;
  for (let i = 0; i <= ticks; i++) {
    const pos = left + width * i / ticks;
    line(pos, top, pos, height + top, "#213044");
    if (i % 2 === 0 || ticks === 4) {
      const n = (i / ticks - 1) * span / 1000;
      g.fillText(capture ? `${i * 200 / ticks} ms` : n ? `${+n.toFixed(2)} s` : "now", pos, h - 6);
    }
  }
  g.save(); g.beginPath(); g.rect(left, 0, width, height + top + 2); g.clip();
  for (const [key, , color, dashed] of [...rows].reverse()) {
    g.beginPath();
    g.lineWidth = dashed ? 1 : 1.55;
    g.strokeStyle = colors[color]; g.setLineDash(dashed ? [5, 5] : []);
    let gap = true;
    for (let t = start; t <= end; t++) {
      const row = recording[t % capacity];
      if (!matches(row) || !Number.isFinite(read(t, key))) {
        gap = true; continue;
      }
      if (gap) g.moveTo(x(t), y(read(t, key)));
      else g.lineTo(x(t), y(read(t, key)));
      gap = false;
    }
    g.stroke();
  }
  g.restore();
  if (capture) {
    line(x(399), top, x(399), height + top, "#ffb16188");
    line(x(capture.index), 0, x(capture.index), height + top, "#ffffffcf");
  }
  const tip = $("tip");
  const offset = hover === null ? -1 : Math.round((1 - (hover - left) / width) * span);
  tip.hidden = offset < 0 || offset >= duration || hover === null;
  if (!tip.hidden) {
    const t = end - offset;
    if (!matches(recording[t % capacity])) { tip.hidden = true; return; }
    line(x(t), 0, x(t), height + top, "#a6bdd2aa");
    tip.textContent = `${capture ? (t + 1) / 10 : t} ms\n` + rows.map(([key, name]) =>
      Number.isFinite(read(t, key)) ? `${name}: ${format(read(t, key), units[plot] === "rel." ? 3 : 1)} ${units[plot]}` : `${name}: --`).join("\n");
    tip.style.top = "3px";
    tip.style.left = `${Math.max(0, Math.min(w - tip.offsetWidth, hover + 12))}px`;
  }
}

function drawScene() {
  if (workspace !== "cell") return;
  if (page === "circuit") {
    view.dirty = false;
    return CircuitPanel.draw();
  }
  if ($("terminalMap").hidden) view.draw(capture ? capture.frame : sim);
  else {
    terminalView.draw(sim);
    view.dirty = false;
  }
}
function render() {
  if (workspace === "tissue") return tissue.position();
  meters();
  if (workspace === "molecules") molecules.draw();
  else drawScene();
  graph();
}
function updateParams() {
  sliders.forEach(fn => fn());
  $("cue").value = sim.p.cue;
}
function load(type, preset, sample = $("sample").value) {
  Acceleration.flush();
  endCapture();
  const l3 = sample === "l3";
  const p = M.defaults(l3 ? "D1" : type, sample);
  if (preset === "rest") Object.assign(p, { glut: 0, gaba: 0, current: 0 });
  if (preset === "drive") Object.assign(p, { glut: 79, gaba: 8 });
  if (preset === "inhibit") Object.assign(p, { gaba: 79, ips: 27 });
  if (preset === "low") Object.assign(p, { tonic: 0.5, th: 0.15, snare: 0.2 });
  sim = M.create(p);
  if (preset === "low") M.condition(sim, 180);
  if (!sim.snc && page === "circuit") page = "inputs";
  CircuitPanel.reset();
  $("openCircuit").querySelector("span").textContent = sim.snc ? "View circuit" : "Start circuit";
  $("param-tonic").closest("label").hidden = !!sim.snc;
  $("condition").hidden = !!sim.snc;
  all('[data-fire="burst"]').forEach(b => b.title = sim.snc ? "SNc soma +300 pA for 280 ms" : "Add 28 Hz of terminal drive for 280 ms");
  all('[data-fire="dip"]').forEach(b => b.title = sim.snc ? "SNc soma -180 pA for 600 ms" : "Pause DA firing for 600 ms");
  $("sample").value = sample;
  $("pathways").hidden = l3;
  $("param-persistent").closest("label").hidden = $("param-adaptation").closest("label").hidden = !l3;
  document.querySelector("[data-region=msn]").textContent = l3 ? "L3" : "MSN";
  $("l3Label").hidden = !l3;
  $("releaseName").textContent = l3 ? "Glu out" : "GABA out";
  $("structure").hidden = $("trainingPanel").hidden = l3;
  $("anatomicalSpines").hidden = $("inspectSite").hidden = !sample;
  document.querySelector("[data-page=systems]").hidden = !sample;
  $("assay").querySelector("small").textContent = sample && Anatomy.synthetic ? "2 s trial on simulated anatomy" :
    l3 ? "2 s trial vs Feb27n recordings" :
    sample ? "2 s on this reconstructed MSN" : "Rheobase sweep & isolated PSPs";
  if (!sample && page === "systems") page = "inputs";
  map.probe = l3 ? 78 : 7;
  map.contact = -1;
  map.inside = false;
  view.reconstruction.reset();
  for (const picker of [$("sectionSite"), $("probeSite")]) {
    picker.replaceChildren();
    for (const x of sim.c.nodes) picker.add(new Option(x.name, x.id));
  }
  Instruments.sync(true);
  if (sim.snc) {
    map.contact = sim.c.nodes[map.probe].sites.find(i => sim.c.sites[i].type === 1) ?? map.contact;
    $("singleSpine").value = map.contact;
  }
  localV = sim.c.nodes.map(() => new Float32Array(capacity));
  length = 0;
  recordingProvenance.reset({reason: "fresh experiment", preset, anatomy: sample || "reference",
    seed_at_segment_start: sim.seed, terminal_precondition_seconds: preset === "low" ? 180 : 0,
    included_warmup_ms: sample ? 200 : 2000});
  recordingPhase = "warmup";
  try { advance(sample ? 200 : 2000); } finally { recordingPhase = "live"; }
  $("preset").value = preset;
  $("cellLabel").textContent = sample && Anatomy.synthetic ? `${sim.p.type} \u00b7 Simulated anatomy` :
    l3 ? "Area 46 \u00b7 Feb27n" : sample ? `${type} \u00b7 WT-P270-20` :
    type === "D1" ? "D1 \u00b7 Direct pathway" : "D2 \u00b7 Indirect pathway";
  $("plasticity").textContent = `Matched cue: ${type === "D1" ? "a D1 burst" : "a D2 dip"}. Try a delay of 0.7 s, then compare with 3 s.`;
  all("[data-type]").forEach(b => b.setAttribute("aria-pressed", b.dataset.type === type));
  updateParams();
  tab(page);
  chooseProbe(map.probe);
  if (sim.snc) Acceleration.ensure();
}
function showScene(mode) {
  $("projection").hidden = mode !== "circuit";
  $("scene").classList.toggle("coupled", mode === "circuit");
  const terminal = mode === "vesicles" || mode === "proteins";
  const on = mode === "spines";
  $("scene").classList.toggle("spatial", !terminal && !on);
  $("inside").hidden = terminal || on;
  $("orient").hidden = terminal || on || map.inside || !sim.c.sample;
  $("inside").querySelector("span").textContent = map.inside ? "Whole cell" : "Inside soma";
  $("scene").classList.toggle("terminal", terminal);
  $("neuron").hidden = $("metrics").hidden = $("cellSubtitle").hidden = terminal;
  $("terminalMap").hidden = $("poolMeters").hidden = $("terminalSubtitle").hidden = $("mapSwitch").hidden = !terminal;
  $("terminalButton").querySelector("span").textContent = terminal ? "Whole cell" : "VMAT2 lab";
  $("terminalButton").title = terminal ? "Return to neuron and inputs" : "Explore dopamine loading and release";
  view.detail = on;
  view.setZoom(1);
  const l3 = sim.c.sample === "l3";
  $("sceneTitle").textContent = terminal ? "Dopamine terminal" : on ? "Spine illustration" :
    map.inside ? "Soma cutaway" : l3 ? "L3 pyramidal neuron" : "Medium spiny neuron";
  $("regionLabel").textContent = on ? "Illustrative" : map.inside ? "Schematic" : `${sim.c.nodes.length} compartments`;
  $("detail").setAttribute("aria-pressed", on);
  $("detail").setAttribute("aria-label", on ? "Show whole cell" : "Show spine view");
  $("detail").querySelector("span").textContent = on ? "Whole cell" : "Spine view";
  $("neuron").setAttribute("aria-label", on ? "Magnified dendrite with two classes of spines" : $("sceneTitle").textContent);
  drawScene();
}
function tab(key) {
  endCapture();
  if (key === "circuit" && !sim.snc) {
    page = "circuit";
    load(sim.p.type === "D2" ? "D2" : "D1", "balanced", "circuit");
    return;
  }
  map.inside = false;
  page = key;
  map.system = null;
  useLoopPlots(false);
  all("[data-page]").forEach(b => {
    $(b.dataset.page).hidden = b.dataset.page !== key;
    b.setAttribute("aria-pressed", b.dataset.page === key);
  });
  document.querySelector(".scroll").scrollTop = 0;
  showScene(key);
  if (key === "circuit") {
    if (!sim.c.nodes[map.probe].depth) chooseProbe(7);
    selectPlot("pairV");
    return meters();
  }
  if (key === "systems") return Instruments.display();
  selectPlot(({ inputs: "voltage", vesicles: "stores", proteins: "da", signals: "signal", spines: "voltage" })[key]);
  meters();
}
function selectTransport(key) {
  if (key === "burst") return document.querySelector("#vesicles [data-fire]").click();
  const where = key === "dat" ? "proteins" : "vesicles";
  if (where !== page) tab(where);
  focusSlider(key);
}
function focusSlider(key) {
  const input = $(`param-${key}`);
  const details = input.closest("details");
  if (details) details.open = true;
  input.focus({ preventScroll: true });
  input.closest("label").scrollIntoView({ block: "nearest" });
}
function compare(vmatOverride) {
  // A guided counterfactual is a separate parameter scenario, not a live intervention.
  const trial = typeof vmatOverride === "number" ? { ...sim, p: { ...sim.p, vmat: vmatOverride } } : sim;
  const [normal, selected] = M.compareLoading(trial);
  const row = (name, key, unit, scale = 1) => {
    const max = scale === 100 ? 1 : Math.max(normal[key], selected[key], 0.001);
    const bar = (x, color) => `<div class="bar"><i class="${color}" style="width:${100 * x[key] / max}%"></i></div>`;
    return `<div class="comparison"><div class="row"><b>${name}</b><span class="cyan">${format(normal[key] * scale)} ${unit}</span>
      <span class="gold">${format(selected[key] * scale)} ${unit}</span></div>${bar(normal, "cyan")}${bar(selected, "gold")}</div>`;
  };
  $("results").innerHTML = `<h3>Matched burst test</h3>
    <p>Two copies of your terminal run for 60 s at the imposed terminal drive (${format(trial.p.tonic)} Hz), then receive the same +28 Hz pulse for 280 ms. Only VMAT2 activity differs; no SNc membrane integration occurs in this isolated assay. This test leaves your live simulation and its VMAT2 setting unchanged.</p>
    <div class="row"><b class="cyan">Normal: 1.00&times;</b><b class="gold">Selected: ${format(selected.vmat, 2)}&times;</b></div>
    ${row("Reserve fill", "reserve", "%", 100)}${row("Ready fill", "ready", "%", 100)}
    ${row("Cytosolic DA", "cyt", "au")}${row("DA before burst", "baseline", "nM")}${row("Peak DA rise", "rise", "nM")}
    <p>${selected.vmat === 1 ? "These runs match. Choose Blocked or 2&times; activity to see the effect of changing VMAT2." :
      "Peak rise is computed above each trial's own pre-burst level. Stores are sampled just before the burst. These are simulated values, not experimental dopamine measurements."}</p>`;
  modal("results", "VMAT2 comparison");
}
function toggle() {
  Acceleration.flush();
  endCapture();
  running = !running;
  document.body.classList.toggle("paused", !running);
  $("play").innerHTML = running ? `<i>${icon("pause")}</i>Pause` : `<i>${icon("play")}</i>Play`;
  if (workspace === "loops") render();
}
function modal(id, title) {
  Acceleration.flush();
  $("trialPanel").hidden = id !== "trialPanel";
  $("results").hidden = id !== "results";
  $("guide").hidden = id !== "guide";
  $("modalTitle").textContent = title;
  $("modal").showModal();
  $(id).scrollTop = 0;
}
function specimenAssay() {
  const { p, m } = sim, l3 = p.sample === "l3";
  const measured = l3 && !Anatomy.synthetic;
  const steps = l3 ? [30, 80, 130, 180, 230, 280, 330] : [100, 200, 250, 300, 350, 400, 500];
  $("results").innerHTML = `<h3>${Anatomy.synthetic ? `${p.type} / simulated anatomy` :
    l3 ? "Feb27n / L3 prefrontal cortex" : `${p.type} / reconstructed striatal cell`}</h3>
    <p>${Anatomy.synthetic ? "This cell has generated geometry. The following spike counts are simulations, not experimental recordings." :
      l3 ? `Rhesus, area 46. Recorded rest ${Anatomy.cortical.rest} mV, threshold ${Anatomy.cortical.threshold} mV. The model uses these anchors and holds the soma at &minus;70 mV for 80 ms before each step. The measured column is the average spike count from this cell. Persistent Na and slow K were tuned against this curve, not independently validated.` :
      "The reconstructed cable is not calibrated to Planert. Select MSN &middot; calibrated tree for the original rheobase sweep."}</p>
    <p>Run an independent 2 s step from fresh stores without background input. Modulation is fixed at the start. The live cell is untouched.</p>
    <table><thead><tr><th>Total current</th>${measured ? "<th>Recorded</th>" : ""}<th>Simulated spikes</th><th>Trial</th></tr></thead><tbody>
    ${steps.map((step, i) => `<tr><td>${step} pA</td>${measured ? `<td>${Anatomy.cortical.spikes[i]}</td>` : ""}
      <td id="step-${step}">-</td><td><button data-current="${step}">Run</button></td></tr>`).join("")}</tbody></table>
    <p>${measured ? "Coskren et al. (2015), ModelDB 168858. " : ""}Simulation values are predictions of this reduced model, not measurements.</p>`;
  all("[data-current]").forEach(button => button.onclick = () => {
    const current = +button.dataset.current;
    button.disabled = true;
    button.textContent = "...";
    setTimeout(() => {
      const times = M.step({ ...p }, m, current);
      $(`step-${current}`).textContent = times.length;
      button.textContent = "Done";
    }, 30);
  });
  modal("results", "Current clamp");
}
function assay() {
  if (sim.c.sample) return specimenAssay();
  const { p, m } = sim;
  const d = M.data[p.type], ref = M.defaults(p.type);
  const at = da => M.sweep(ref, M.membrane(ref, M.steady(ref, da)));
  const measured = M.sweep(p, m);
  const steps = (measured === null ? [100, 200, 400, 600, 800] : [-10, 0, 25, 75, 150].map(d => measured + d)).map(current => {
    const spikes = M.step(p, m, current);
    return `<tr><td>${current} pA</td><td>${spikes.length}</td><td>${spikes.length ? format(spikes[0]) + " ms" : "No spike"}</td><td>${format(spikes.length / 2)} Hz</td></tr>`;
  });
  $("results").innerHTML = `
    <h3>Current state &middot; ${p.type} MSN</h3>
    <p>${measured === null ? "No spike at 800 pA; no threshold bracketed." : `<b class="cyan">${measured} pA</b> is the first spiking step found at 1 pA resolution.`} Independent 2 s trials begin at ${format(m.rest, 2)} mV with fresh ion stores and no background drive. Modulation and anatomy are fixed.</p>
    <table><thead><tr><th>Step</th><th>Spikes</th><th>First spike</th><th>Rate</th></tr></thead><tbody>${steps.join("")}</tbody></table>
    <h3>Reference cells &middot; default settings</h3>
    <table><thead><tr><th>Condition</th><th>Published mean</th><th>Model sweep</th></tr></thead>
      <tbody><tr><td>Control</td><td>${format(d.current)} pA</td><td>${at(25)} pA</td></tr>
      <tr><td>60 &micro;M bath DA</td><td>${format(d.bath)} pA</td><td>${at(60000)} pA</td></tr></tbody></table>
    <p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3585935/" target="_blank" rel="noopener">Planert et al., 2013</a> &middot; n = ${d.n}, p = ${d.p}. ${p.type === "D2" ? "The D2 increase was not significant at 0.05." : "The D1 decrease was significant at 0.05."} These are calibration targets, not independent validation.</p>
    <div class="row"><h3>Isolated postsynaptic responses</h3><span class="select"><select id="hold" aria-label="Probe holding potential"><option value="-56">-56 mV</option><option value="${m.rest}">At rest</option></select></span></div>
    <p id="pspNumbers"></p><div id="probe"></div>
    <p>Separate trials with a steady bias current, one event each at 20 ms. Peaks are relative to the starting voltage. GABA-A reversal: ${p.egaba} mV.</p>`;
  function probe() {
    const hold = Number($("hold").value);
    const ex = M.psp(p, m, "eps", hold), inh = M.psp(p, m, "ips", hold);
    $("pspNumbers").innerHTML = `<b class="cyan">Glutamate: ${pspValue(ex)}</b> &nbsp; <b class="purple">GABA: ${pspValue(inh)}</b>`;
    const lo = Math.floor(Math.min(...ex.trace, ...inh.trace) - 1);
    const hi = Math.ceil(Math.max(...ex.trace, ...inh.trace) + 1);
    const pos = v => 10 + 100 * (hi - v) / (hi - lo);
    const curve = (r, col) => `<polyline fill="none" stroke="${col}" stroke-width="2" points="${r.trace.map((v, i) => `${54 + 1.5 * i},${pos(v)}`).join(" ")}"/>`;
    $("probe").innerHTML = `<svg viewBox="0 0 556 143" role="img" aria-label="Isolated glutamate and GABA voltage responses in mV">
      <path stroke="#36465b" fill="none" d="M54 10H534M54 110H534M54 ${pos(hold)}H534M114 10V110"/>
      <g font-family="Consolas, monospace" font-size="12" fill="#b7c6d9"><text x="2" y="15">${hi} mV</text><text x="2" y="114">${lo} mV</text>
      <text x="50" y="133">0</text><text x="97" y="133">20 ms</text><text x="494" y="133">160 ms</text></g>
      ${curve(ex, colors.cyan)}${curve(inh, colors.purple)}</svg>`;
  }
  $("hold").onchange = probe;
  probe();
  modal("results", "Current clamp");
}

function retainedRows() {
  Acceleration.flush();
  if (!length) return [];
  return Array.from({length}, (_, i) => recording[(sim.time - length + 1 + i) % capacity]);
}
function recordingFilename(extension) {
  const cell = Anatomy.synthetic ? `simulated-${sim.p.type}` : sim.p.sample === "l3" ? "Feb27n" : sim.p.type;
  return `Striatum-${cell}-${sim.time}ms.${extension}`;
}
function exportCSV() {
  const rows = retainedRows();
  if (!rows.length) return notice("Run the simulation to record new samples.");
  downloadCSV(RecordingProvenance.csv(rows), recordingFilename("csv"));
}
function exportRunJSON() {
  const rows = retainedRows();
  if (!rows.length) return notice("Run the simulation to record new samples.");
  const bundle = recordingProvenance.bundle(rows, sim.p);
  bundle.exported_at_utc = new Date().toISOString();
  bundle.source = "https://github.com/InquilineKea/snc-msn-dopamine-simulator";
  downloadFile(JSON.stringify(bundle, null, 2), recordingFilename("json"), "application/json");
}
function downloadCSV(text, filename) { downloadFile(text, filename, "text/csv;charset=utf-8"); }
function downloadFile(text, filename, mime) {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([text], {type: mime}));
  const project = document.querySelector(".project-name")?.dataset.project;
  link.download = project ? filename.replace(/^Striatum-/, `${project}-`) : filename;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 5000);
}

function chooseProbe(id) {
  if (view.zoom > 1 && map.probe !== id) view.reconstruction.key = "";
  map.probe = id;
  const x = sim.c.nodes[id];
  Instruments.sync();
  $("probeSite").value = id;
  $("oneTrain").hidden = $("compareSites").hidden = !x.depth;
  $("allTrain").hidden = !x.depth;
  $("somaPulse").hidden = !!x.depth;
  $("inputs").querySelector('[data-fire="eps"]').disabled = !x.depth;
  $("inputs").querySelector('[data-fire="ips"]').disabled = !!id && !x.depth;
  $("probeHelp").textContent = x.depth ? sim.c.sample ? `Drag to rotate. Click a branch to probe. ${format(x.um, 0)} \u00b5m path from soma.` :
    "Click a branch to move the probe. Glutamate and GABA act at the selected site." :
    id === 0 ? "Soma selected. Choose a dendrite to apply glutamate." :
    "Output recording. Stimulate the soma or choose a dendrite for local inputs.";
  $("captureInfo").textContent = (x.depth ? "12 pulses per branch, 2 ms apart. Eight branches get 8\u00d7 the input." : "950 pA somatic pulse for 10 ms.") +
    " Background and bias off during capture.";
  if (sim) {
    if (page === "inputs") selectPlot("voltage");
    render();
  }
}
function setLayer(layer) {
  map.layer = layer;
  all("[data-layer]").forEach(b => b.setAttribute("aria-pressed", b.dataset.layer === layer));
  const [low, high] = { v: ["-90", "+30 mV"], ca: ["0", "1.5 rel."], atp: ["0", "100%"] }[layer];
  $("scaleLow").textContent = low;
  $("scaleHigh").textContent = high;
  $("scaleBar").querySelector("i").style.background = `linear-gradient(90deg,${map.ramps[layer].join()})`;
  if (sim) drawScene();
}
function endCapture() {
  if (!capture) return;
  $("window").value = capture.previousSpan;
  capture = null;
  $("replay").hidden = $("captureResult").hidden = true;
  $("scene").classList.remove("review");
  $("window").disabled = false;
  selectPlot("voltage");
  render();
}
function replayPlay(on) {
  capture.playing = on;
  $("replayPlay").innerHTML = `<i>${icon(on ? "pause" : "play")}</i>`;
  $("replayPlay").setAttribute("aria-label", on ? "Pause replay" : "Play captured voltage in slow motion");
}
function inspectSample(index) {
  capture.index = index;
  $("scrub").value = index;
  $("scrub").style.setProperty("--progress", `${100 * index / 1999}%`);
  $("replayTime").textContent = `${format((index + 1) / 10)} ms`;
  const frame = capture.frames[Math.floor(index / 10)];
  // Voltage is recorded at the solver step, chemistry and currents at 1 ms.
  capture.frame = frame;
  for (const x of frame.c.nodes) x.v = capture.samples[index][x.id];
  frame.c.v = frame.c.nodes[0].v;
  render();
}
function captureResponse(kind) {
  endCapture();
  if (running) toggle();
  selectPlot("voltage");
  setLayer("v");
  const trial = { kind, frames: [], samples: [], previousSpan: $("window").value };
  trial.sample = c => trial.samples.push(Float32Array.from(c.nodes, x => x.v));
  if (kind === "compare") {
    // Compare the same nominal synaptic drive before local, state-dependent gain.
    const copy = structuredClone(sim);
    trial.split = [];
    const sample = c => trial.split.push(c.v);
    for (let i = 0; i < 200; i++) {
      if (i === 40) M.volley(copy, map.probe, true, 1 / (copy.c.sample ? Anatomy.targets(copy.c, map.probe).length : 8));
      M.tick(copy, false, 0, sample);
    }
  }
  const released = sim.c.released;
  advance(200, trial);
  capture = trial;
  selectPlot("voltage");
  $("scene").classList.add("review");
  $("window").value = "200";
  $("window").disabled = true;
  $("captureResult").hidden = $("replay").hidden = false;
  const name = kind === "soma" ? "Soma pulse" : kind === "all" ? $("allTrain").textContent : sim.c.nodes[map.probe].name;
  let peak = -Infinity, local = -Infinity, best = 400, firstAP = -1;
  for (let i = 400; i < trial.samples.length; i++) {
    const v = trial.samples[i];
    if (v[map.probe] > local) { local = v[map.probe]; best = i; }
    if (firstAP < 0 && v[1] >= -5 && trial.samples[i - 1][1] < -5) firstAP = i;
    peak = Math.max(peak, v[0]);
  }
  $("captureResult").innerHTML = `<b>${name} &middot; onset 40 ms</b><br>Soma peak ${format(peak)} mV &middot; ${sim.c.sample === "l3" ? "Glu" : "GABA"} released ${format(sim.c.released - released, 3)} au<br>` +
    (firstAP < 0 ? "No initial segment spike after onset." : `First AIS spike at ${format((firstAP + 1) / 10)} ms.`) +
    " Scrub the replay in 0.1 ms steps.";
  if (trial.split) {
    const splitPeak = Math.max(...trial.split.slice(400));
    $("captureResult").innerHTML = `<b>Somatic peaks after 40 ms</b><br>Focal ${format(peak)} mV &middot; Split ${format(splitPeak)} mV<br>` +
      `Same starting state and total drive. The map shows the focal run (${name}); the gold trace splits each pulse across eight branches.`;
  }
  replayPlay(false);
  inspectSample(firstAP >= 0 ? firstAP : best);
  if (window.innerWidth <= 980) $("scene").scrollIntoView({ block: "start" });
}
Instruments.initialize();
CircuitPanel.initialize();
PulsePanel.initialize();
DefensePanel.initialize();
PerformancePanel.initialize();
setLayer("v");
$("probeSite").onchange = () => {
  if (map.inside && Number($("probeSite").value)) {
    map.inside = false;
    showScene(page);
  }
  chooseProbe(Number($("probeSite").value));
};
all("[data-layer]").forEach(b => b.onclick = () => setLayer(b.dataset.layer));
$("homeostasis").ontoggle = $("membraneControls").ontoggle = meters;
$("oneTrain").onclick = () => captureResponse("one");
$("allTrain").onclick = () => captureResponse("all");
$("compareSites").onclick = () => captureResponse("compare");
$("somaPulse").onclick = () => captureResponse("soma");
$("scrub").oninput = () => { replayPlay(false); inspectSample(Number($("scrub").value)); };
$("replayPlay").onclick = () => {
  if (capture.index === 1999) inspectSample(0);
  replayPlay(!capture.playing);
};
$("leaveReplay").onclick = endCapture;
function manualStep(ms) {
  endCapture();
  if (running) toggle();
  advance(ms);
  render();
}
async function runBatch(ms, step = null) {
  if (!sim.c.sample) return manualStep(ms);
  endCapture();
  if (running) toggle();
  $("results").innerHTML = "<p id='batchStatus'>Advancing the live neuron...</p><progress id='batchProgress' max='1' value='0'></progress><p>Close to stop at the current time.</p>";
  modal("results", step ? "Comparing matched circuits" : "Run experiment");
  const bar = $("batchProgress");
  if (Acceleration.state.busy) {
    $("batchStatus").textContent = "Finishing hardware checks...";
    await Acceleration.ensure();
  }
  let t = 0;
  while (t < ms && $("modal").open && bar.isConnected) {
    const count = Math.min(step ? 15 : 40, ms - t);
    if (step) {
      for (let i = 0; i < count; i++) {
        if (!step(t + i)) {
          $("modal").close();
          notice("Contact removed during pairing");
          render();
          return false;
        }
      }
    } else advance(count);
    t += count;
    bar.value = t / ms;
    $("batchStatus").textContent = `${t} / ${ms} ms`;
    await new Promise(resolve => requestAnimationFrame(resolve));
  }
  if (!bar.isConnected) return false;
  if ($("modal").open) $("modal").close();
  render();
  return t === ms;
}
$("stepCell").onclick = () => manualStep(1);
$("fastCell").onclick = () => runBatch(1000);
$("inside").onclick = () => {
  if (page !== "inputs") tab("inputs");
  map.inside = !map.inside;
  if (map.inside) {
    chooseProbe(0);
    $("homeostasis").open = true;
  } else chooseProbe(sim.c.sample === "l3" ? 78 : 7);
  showScene(page);
};

all("[data-workspace]").forEach(b => b.onclick = () => switchWorkspace(b.dataset.workspace));
all("[data-loop-link]").forEach(b => b.onclick = () => switchWorkspace("loops", b.dataset.loopLink));
all("[data-loop]").forEach(b => b.onclick = () => {
  feedback.select(b.dataset.loop);
  selectPlot(feedback.mode);
  render();
  if (b.closest("#organelleMap") && matchMedia("(max-width: 980px)").matches) {
    $("feedbackInspector").scrollIntoView({ block: "nearest" });
  }
});
all("[data-variant]").forEach(b => b.onclick = () => {
  setVariant(b.dataset.variant);
  selectPlot("redox");
  render();
});
$("compareVariants").onclick = () => {
  $("results").innerHTML = feedback.comparison(sim);
  modal("results", "NQO1 variants");
};
all("[data-structure]").forEach(b => b.onclick = () => switchWorkspace("molecules",
  b.dataset.structure === "pathway" ? M.receptor(sim.p) : b.dataset.structure));
all("[data-type]").forEach(b => b.onclick = () => {
  if (b.dataset.type !== sim.p.type) {
    load(b.dataset.type, $("preset").value === "custom" ? "balanced" : $("preset").value);
    notice("Fresh experiment with pathway defaults");
  }
});
all("[data-page]").forEach(b => b.onclick = () => tab(b.dataset.page));
all("[data-plot]").forEach(b => b.onclick = () => selectPlot(b.dataset.plot));
all("[data-vmat]").forEach(b => b.onclick = () => {
  const slider = $("param-vmat");
  slider.value = b.dataset.vmat;
  slider.oninput();
});
all("[data-side]").forEach(b => b.onclick = () => {
  terminalView.side = b.dataset.side;
  all("[data-side]").forEach(btn => btn.setAttribute("aria-pressed", btn === b));
  drawScene();
});
$("compare").onclick = compare;
$("forward").onclick = $("loopForward").onclick = async () => {
  $("window").value = "10000";
  await runBatch(10000);
  if (workspace !== "loops") selectPlot("stores");
  render();
};
$("otherTransport").ontoggle = meters;
all("[data-fire]").forEach(b => b.onclick = () => stimulate(b.dataset.fire));
function stimulate(kind) {
  endCapture();
  const isDA = kind === "burst" || kind === "dip";
  const site = map.probe >= 4 ? map.probe : kind === "eps" ? 4 : 0;
  M.fire(sim, kind, site);
  const daPlot = page === "signals" ? "signal" : page === "vesicles" ? "stores" : "da";
  if (workspace !== "loops") selectPlot(workspace === "molecules" ? proteinPlot(molecules.key) : page === "circuit" ? "pairV" : isDA ? daPlot : "voltage");
  if (!running) advance(isDA ? 650 : 160);
  render();
  notice(({ eps: `Glutamate at ${sim.c.nodes[site].name}`, ips: `GABA at ${sim.c.nodes[site].name}`,
    burst: sim.snc ? "SNc +300 pA for 280 ms" : "DA burst: +28 Hz for 280 ms",
    dip: sim.snc ? "SNc -180 pA for 600 ms" : "DA firing paused for 600 ms" })[kind]);
}
all("[data-blocks]").forEach(b => b.onclick = () => {
  const r = M.remodel(sim, Number(b.dataset.blocks));
  const delta = key => signed(sim.p[key] - r.before[key]);
  $("plasticity").innerHTML = `<b>${r.blocks} block${r.blocks > 1 ? "s" : ""} &middot; ${r.cue === "none" ? "no cue" : "DA " + r.cue}</b><br>
    Stubby ${delta("stubby")} &middot; Mushroom ${delta("mushroom")}<br>Learning gate ${format(r.ltp, 2)} &middot; PKA change ${signed(format(r.kinase, 3))}
    <br>MSN energy and protein support: ${format(100 * r.resources, 0)}%
    ${r.depletion ? "<br>Low DA adds D2 pruning." : ""}`;
  $("preset").value = "custom";
  updateParams();
  render();
  notice(`Stubby ${delta("stubby")}   /   Mushroom ${delta("mushroom")}`);
});
$("cue").onchange = () => { sim.p.cue = $("cue").value; $("preset").value = "custom"; };
$("condition").onclick = () => {
  M.condition(sim, 60);
  sim.time = length = 0;
  recordingProvenance.reset({reason: "terminal conditioned and fast cell reinitialized",
    seed_at_segment_start: sim.seed, terminal_precondition_seconds: 60, anatomy: sim.p.sample || "reference"});
  render();
  notice("Terminal advanced 60 s. A new recording starts at rest.");
};
$("preset").onchange = () => load(sim.p.type, $("preset").value);
$("sample").onchange = () => {
  page = $("sample").value === "circuit" ? "circuit" : "inputs";
  load("D1", "balanced");
  notice(sim.c.sample === "l3" ? Anatomy.synthetic ? "Simulated prefrontal L3 neuron" :
    "Feb27n \u00b7 Layer III, rhesus prefrontal cortex" : "New striatal experiment");
};
$("play").onclick = toggle;
$("reset").onclick = () => {
  endCapture();
  if (workspace !== "cell") switchWorkspace("cell");
  $("speed").value = "0.5";
  $("window").value = "2000";
  load("D1", "balanced", "msn");
  tab("inputs");
  chooseProbe(7);
  setLayer("v");
  if (!view.labels) $("labels").click();
  notice("Reset to balanced D1 input");
};
$("notes").onclick = () => modal("guide", "Model notes & sources");
$("pairedTrials").onclick = () => TrialPanel.open();
$("close").onclick = () => $("modal").close();
$("export").onclick = exportCSV;
$("exportRun").onclick = exportRunJSON;
$("assay").onclick = () => { endCapture(); assay(); };
$("terminalButton").onclick = () => tab($("terminalMap").hidden ? "vesicles" : "inputs");
$("openLoading").onclick = () => tab("vesicles");
$("detail").onclick = () => tab(view.detail ? "inputs" : "spines");
view.onSelect = name => {
  if (typeof name === "number") {
    if (page !== "inputs" && page !== "systems") tab("inputs");
    if (map.inside && name) {
      map.inside = false;
      showScene(page);
    }
    return chooseProbe(name);
  }
  if (name.startsWith("site:")) {
    map.contact = +name.slice(5);
    $("singleSpine").value = map.contact;
    return render();
  }
  if (name === "inside") return $("inside").click();
  if (["fuel", "serca", "translation", "nak"].includes(name)) {
    $(name === "nak" ? "membraneControls" : "homeostasis").open = true;
    return focusSlider(name);
  }
  if (Object.hasOwn(proteins, name)) switchWorkspace("molecules", name);
  else if (name === "DA terminal") tab("vesicles");
  else if (name === "Soma") assay();
  else if (name.endsWith("spine")) switchWorkspace("molecules", name === "Mushroom spine" ? "nmda" : "ampa");
  else if (name === "Dendritic shaft") switchWorkspace("molecules", M.receptor(sim.p));
  else tab("spines");
};
$("minus").onclick = () => view.setZoom(view.spatial3D ? Math.max(1, view.zoom / 1.4) : view.zoom - 0.25);
$("plus").onclick = () => view.setZoom(view.spatial3D ? view.zoom * 1.4 : view.zoom + 0.25);
$("fit").onclick = () => view.setZoom(1);
$("orient").onclick = () => { view.reconstruction.reset(); view.setZoom(1); };
$("expand").onclick = () => {
  const full = document.querySelector(".cell-view").classList.toggle("full");
  $("expand").setAttribute("aria-label", full ? "Restore neuron view" : "Expand neuron view");
  view.dirty = true;
};
$("labels").onclick = () => {
  view.labels = !view.labels;
  $("labels").setAttribute("aria-pressed", view.labels);
  view.dirty = true;
};
$("plot").onpointermove = e => { hover = e.offsetX; graph(); };
$("plot").onclick = e => {
  if (!capture) return;
  const w = $("plot").clientWidth, left = w < 550 ? 48 : 59;
  replayPlay(false);
  inspectSample(Math.round(1999 * M.clamp((e.offsetX - left) / (w - left - 15))));
};
$("plot").onpointerleave = () => { hover = null; graph(); };
$("window").onchange = graph;
document.addEventListener("keydown", e => {
  if ($("modal").open || $("pulsePanel").open || $("defensePanel").open || $("perfPanel").open || !$("still").hidden) return;
  if (e.key === "Escape" && document.querySelector(".full")) $("expand").click();
  if (e.code === "Space" && !e.repeat && e.target === document.body) {
    e.preventDefault(); toggle();
  }
});
// Settle a pending molecular boundary before changing a probe or parameter.
for (const event of ["input", "change", "click", "pointerdown", "keydown"]) {
  document.addEventListener(event, e => {
    if (!$("perfPanel").contains(e.target)) Acceleration.flush();
  }, true);
}
window.addEventListener("resize", () => { Acceleration.flush(); render(); });
const startCircuit = ["#circuit", "#pulse", "#defense", "#noise", "#profiles", "#containment", "#lumens", "#pores", "#waveforms"].includes(location.hash) || (!location.hash && Anatomy.synthetic);
load("D1", "balanced", ["#l3", "#trials"].includes(location.hash) ? "l3" : location.hash === "#reference" ? "" :
  startCircuit ? "circuit" : "msn");
tab(location.hash === "#vmat2" ? "vesicles" : startCircuit ? "circuit" : "inputs");
if (location.hash === "#pulse") PulsePanel.open();
if (location.hash === "#defense") DefensePanel.open();
if (location.hash === "#noise") DefensePanel.open(true);
if (location.hash === "#profiles") DefensePanel.open("profiles");
if (location.hash === "#containment") DefensePanel.open("storage");
if (location.hash === "#lumens") DefensePanel.open("lumens");
if (location.hash === "#pores") DefensePanel.open("pores");
if (location.hash === "#waveforms") DefensePanel.open("waveforms");
if (location.hash === "#trials") {
  chooseProbe(76);
  TrialPanel.open(true);
}
if (location.hash === "#proteins") switchWorkspace("molecules");
if (location.hash === "#feedback") switchWorkspace("loops");
if (location.hash === "#psd95") switchWorkspace("molecules", "psd95");
if (location.hash === "#parkinsons" || location.hash === "#epilepsy") {
  switchWorkspace("tissue", location.hash === "#epilepsy" ? "hilus" : "nigra");
}
let last = performance.now(), carry = 0, lastDraw = 0;
function frame(now) {
  const visible = !$("modal").open && !document.hidden;
  let drawn = false;
  if (capture?.playing && visible) {
    const index = Math.min(1999, capture.index + Math.max(1, Math.round((now - last) * 0.25)));
    inspectSample(index);
    drawn = true;
    if (index === 1999) replayPlay(false);
  }
  if (visible && workspace === "molecules" && molecules.auto) {
    molecules.yaw += Math.min(100, now - last) * 0.0006;
    molecules.draw();
    drawn = true;
  }
  if (running && visible && $("still").hidden && !Acceleration.state.busy) {
    carry += Math.min(now - last, 150) * Number($("speed").value);
    const limit = sim.c.sample ? 24 : 300;
    carry = Math.min(carry, limit + carry % 1);
    if (!Acceleration.waiting() && now - lastDraw >= 32) {
      drawScene();
      graph();
      if (Math.floor(now / 100) !== Math.floor(lastDraw / 100)) meters();
      lastDraw = now;
      drawn = true;
    }
    if (!Acceleration.waiting()) carry -= advance(Math.floor(carry), null, sim.p.current, true, true);
  } else if (view.dirty && workspace === "cell") drawScene();
  PerformancePanel.frame(now, drawn);
  last = now;
  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
