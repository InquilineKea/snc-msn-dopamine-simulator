"use strict";

const PulsePanel = (() => {
  const colors = ["#9daec2", "#5de2e2", "#bd9fff", "#ffb161", "#99ee8a"];
  const route = [
    ["Synthesis", "TH_uM_s", "uM/s"], ["Vesicles", "ves_uM", "uM"],
    ["Outside", "DA_nM", "nM"], ["Spine AMPA", "AMPA_pct", "%"], ["Test pulse", "probe_soma_mV", "mV"]
  ];
  const tuning = [
    ["th", "TH"], ["vmat", "VMAT2"], ["dat", "DAT"], ["aldh", "ALDH"], ["nqo1", "NQO1 capacity", 0, 4],
    ["gsh", "GSH reserve"], ["regeneration", "NADPH renewal"], ["gst", "GST"],
    ["turnoverHours", "GSH turnover time", 11, 15, 0.5, " h"],
    ["cysteine", "Free cysteine", 0, 100, 5, " \u00b5M"], ["cys", "Cysteine import cap"],
    ["kmGcl", "GCL cysteine Km", 100, 300, 10, " \u00b5M"], ["gcl", "GSH synthesis"],
    ["reoxidation", "Leuko reoxidation", 0, 0.1, 0.005, " /s"],
    ["daqAffinity", "NQO1 DAQ affinity"],
    ["ascorbate", "Ascorbate"], ["oxidation", "DA oxidation", 0, 10], ["repair", "Protein repair"],
    ["ph", "Cytosolic pH", 5.6, 8]
  ];
  let result, generation = 0, runningJob = false, preview, partial;
  const number = n => n == null ? "\u2014" : Math.abs(n) < 0.001 && n !== 0 ? n.toExponential(2) : +n.toPrecision(5);
  const human = key => key === "DA_nM" ? "Probe DA (nM)" : key.replaceAll("_", " ").replaceAll("uM", "\u00b5M").replace("M s", "M/s");
  const value = key => +$(key).value;
  function slider(input, text, suffix = "") {
    input.style.setProperty("--progress", `${100 * (input.value - input.min) / (input.max - input.min)}%`);
    if (text) text.textContent = input.value + suffix;
  }

  function initialize() {
    $("openPulse").onclick = open;
    $("closePulse").onclick = () => $("pulsePanel").close();
    $("pulsePanel").onclose = stop;
    $("runPulse").onclick = () => runningJob ? stop() : run();
    $("savePulse").onclick = () => downloadCSV(PulseTrace.csv(result), `Striatum-pulse-${result.parameters.type}-${result.id}.csv`);
    if (PathwayData.microns) $("pulseDataset").add(new Option("MICrONS \u00b7 mouse cortex", "microns"));
    $("pulseTuning").innerHTML = tuning.map(([key, label, min = 0, max = 2, step = 0.05]) =>
      `<label>${label}<output id="read-${key}"></output><input type="range" id="tune-${key}" min="${min}" max="${max}" step="${step}"></label>`).join("");
    $("pulseFields").oninput = e => {
      if (e.target === $("pulseDataset")) {
        const count = PathwayData[e.target.value]?.length || 1;
        $("pulseRow").max = count;
        $("pulseRow").value = Math.ceil(count / 2);
      }
      prepare();
    };
    $("singleSource").onclick = () => {
      $("pulseSites").value = 1;
      $("pulseProb").value = 100;
      $("pulseDistance").value = 0;
      prepare();
    };
    $("pulseLean").href = `https://github.com/InquilineKea/dopamine-lab/tree/${PathwayData.lean}/dopamine-lean`;
    $("pulseSources").innerHTML = `<table><thead><tr><th>Lean parameter</th><th>Source value</th><th>Source label</th></tr></thead><tbody>` +
      Object.entries(PathwayData.rates).map(([key, n]) =>
        `<tr><td>${key}</td><td>${n}</td><td>${PathwayData.basis[key]}</td></tr>`).join("") + "</tbody></table>";
    $("pulseMetric").onchange = () => { scrub(); chart(); };
    $("pulseScrub").oninput = () => { scrub(); chart(); };
    $("domainProbe").oninput = () => showDomains(settings());
    $("pulseEvent").onchange = () => inspect(value("pulseEvent") - 1);
    $("peakPulse").onclick = () => {
      const { rows, peakDA } = result.arms[3];
      inspect(rows.findIndex(r => r.DA_nM === peakDA));
    };
    new ResizeObserver(() => { if ($("pulsePanel").open) chart(); }).observe($("pulseGraph"));
  }

  function inspect(i) {
    $("pulseMetric").value = "DA_nM";
    $("pulseScrub").min = 0;
    $("pulseScrub").value = i;
    scrub();
    chart();
  }

  function open() {
    const site = sim.c.sites[map.contact];
    if (!sim.snc || !site?.alive) return notice("Choose a dendrite with a live spine.");
    if (running) toggle();
    $("pulseTarget").textContent = `${sim.p.type} MSN / spine #${site.id} / ${sim.p.variant} / ${DopaminePathway.version}`;
    $("pulseCue").value = sim.p.type === "D1" ? "burst" : "dip";
    for (const [key] of tuning) $(`tune-${key}`).value = sim.p[key] ?? DopaminePathway.defaults[key];
    $("pulsePanel").showModal();
    $("pulsePanel").querySelector("article").scrollTop = 0;
    prepare();
  }

  function settings() {
    const uniform = value("pulseDomains") === 2;
    const chemistry = { profile: $("pulseProfile").value, competition: $("pulseCompetition").value,
      feedback: value("pulseFeedback"), tonicNM: value("pulseTonic"), microdomains: !!value("pulseDomains"),
      sourceBias: uniform ? 0 : value("domainBias") / 100, surfaceFraction: uniform ? 0 : value("domainSites") / 100,
      nqoNear: uniform ? 1 : value("domainEnzyme"), dq: value("domainD") };
    if ($("pulseHolo").value !== "variant") chemistry.holo = value("pulseHolo");
    const parameters = {};
    for (const [key] of tuning) {
      const target = Object.hasOwn(DopaminePathway.defaults, key) ? chemistry : parameters;
      target[key] = value(`tune-${key}`);
    }
    const release = { mode: $("pulseMode").value, sites: value("pulseSites"), seed: value("pulseSeed"),
      probability: value("pulseProb") / 100, quantum: value("pulseQuantum"),
      tortuosity: value("pulseTort"), distance: value("pulseDistance") };
    return { chemistry, parameters, release, capture: !!value("pulseCapture"),
      dataset: $("pulseDataset").value, row: value("pulseRow") - 1,
      cue: $("pulseCue").value, delay: value("pulseDelay"), condition: value("pulseCondition") };
  }

  function showDomains(config) {
    const { chemistry, parameters } = config;
    $("domainView").hidden = !chemistry.microdomains;
    $("domainControls").hidden = value("pulseDomains") !== 1;
    if (!chemistry.microdomains) return;
    slider($("domainBias"));
    const bias = value("domainBias");
    $("domainBiasValue").textContent = !bias ? "Uniform" : `${Math.abs(bias)}% ${bias > 0 ? "mito" : "rim"}`;
    slider($("domainSites"), $("domainSitesValue"), "%");
    slider($("domainEnzyme"), $("domainEnzymeValue"), "\u00d7 bulk");
    if (result) {
      const i = value("pulseScrub"), r = result.arms[3].rows[i];
      $("domainStamp").textContent = `Paired / ${r.ms} ms`;
      drawDomains(result.profiles[i], r.mito_DAQ_uM, r.rim_DAQ_uM, r.DAQ_uM,
        r.mito_thiol_adduct_uM, r.bulk_thiol_adduct_uM, r.near_NQO1_DAQ_uM, r.NQO1_DAQ_uM);
    } else {
      // A separate unit-flux preview. It never advances the live cell or a trial.
      const a = DopaminePathway.create(chemistry), m = a.domains;
      const nqo = PulseTrace.nqoCapacity(a, { ...sim.p, ...parameters });
      RedoxKinetics.compete(a, a.options, 0, 0.02, 0, 0, nqo, 100, 0.02);
      $("domainStamp").textContent = "Preview / 1 \u00b5M/s for 20 ms";
      drawDomains(m.q, m.surface, m.rim, m.mean, m.surfaceAdduct, m.bulkAdduct, m.nearReduction, a.reducedQ);
    }
  }

  function drawDomains(q, surface, rim, mean, captured, bulk, near, reduced) {
    const pct = (x, total) => total > 0 ? `${number(100 * x / total)}%` : "\u2014";
    $("domainRatio").textContent = mean > 0 ? `${number(surface / mean)}\u00d7` : "\u2014";
    $("domainTraps").textContent = pct(captured, captured + bulk);
    $("domainNear").textContent = pct(near, reduced);
    const distance = value("domainProbe"), dr = 200 / q.length;
    const points = [[0, surface], ...Array.from(q, (v, i) => [(i + 0.5) * dr, v]), [200, rim]];
    const j = points.findIndex(([d]) => d >= distance);
    const [a, low] = points[Math.max(0, j - 1)], [b, high] = points[j];
    const probe = a === b ? low : low + (high - low) * (distance - a) / (b - a);
    slider($("domainProbe"));
    $("domainProbeValue").textContent = `${distance} nm / ${number(probe * 1e6)} pM`;
    $("domainLegend").textContent = `Cyan = mean (${number(mean * 1e6)} pM); gold = higher DAQ. ` +
      "Surface traps: share of protein-thiol binding on the mitochondrion. Near reduction: share of NQO1-mediated DAQ reduction within 40 nm. " +
      (result ? "Cumulative shares include preconditioning." : "Run to replace the unit-source preview with the paired trace.");

    const g = $("domainMap").getContext("2d");
    const circle = r => { g.beginPath(); g.arc(220, 220, r, 0, Math.PI * 2); };
    g.clearRect(0, 0, 440, 440);
    const color = v => {
      const x = mean ? v / mean : 0;
      const from = x < 1 ? [12, 35, 67] : [55, 191, 195];
      const to = x < 1 ? [55, 191, 195] : [255, 171, 51];
      return `rgb(${from.map((c, i) => Math.round(c + (to[i] - c) * (x < 1 ? x : Math.min(1, x - 1)))).join(",")})`;
    };
    for (let i = q.length - 1; i >= 0; i--) {
      circle(90 + 120 * (i + 1) / q.length);
      g.fillStyle = color(q[i]); g.fill();
    }
    circle(90); g.fillStyle = "#152634"; g.fill();
    g.strokeStyle = "#f5c87a"; g.lineWidth = 5; g.stroke();
    g.lineWidth = 7; g.lineCap = "round";
    for (let i = -2; i <= 2; i++) {
      const y = 220 + 25 * i, w = 62 - 6 * i ** 2;
      g.beginPath(); g.moveTo(220 - w, y);
      g.bezierCurveTo(205, y - 22, 235, y + 22, 220 + w, y); g.stroke();
    }
    circle(90 + distance * 0.6); g.lineWidth = 3; g.strokeStyle = "#fff"; g.stroke();
    const plot = $("domainPlot").getContext("2d");
    const max = Math.max(...q, surface, rim) || 1;
    const x = d => 8 + 4.02 * d, y = v => 116 - 104 * v / max;
    plot.clearRect(0, 0, 820, 154);
    plot.fillStyle = "#5de2e21a"; plot.fillRect(8, 4, x(40) - 8, 112);
    plot.strokeStyle = "#52cbd0"; plot.lineWidth = 2; plot.setLineDash([9, 6]);
    plot.beginPath(); plot.moveTo(8, y(mean)); plot.lineTo(812, y(mean)); plot.stroke();
    plot.setLineDash([]); plot.strokeStyle = "#ffbf65"; plot.lineWidth = 4; plot.beginPath();
    for (const [d, v] of points) plot.lineTo(x(d), y(v));
    plot.stroke();
    plot.fillStyle = "#fff"; plot.beginPath(); plot.arc(x(distance), y(probe), 7, 0, 2 * Math.PI); plot.fill();
    plot.fillStyle = "#b8cddd"; plot.font = "21px Consolas, monospace"; plot.textAlign = "left";
    plot.fillText("0 nm / mito", 8, 148); plot.textAlign = "right"; plot.fillText("200 nm / membrane", 812, 148);
  }

  function prepare() {
    result = partial = null;
    const config = settings(), profile = DopaminePathway.profiles[config.chemistry.profile];
    showDomains(config);
    const q = config.release;
    const bath = config.chemistry.tonicNM;
    $("pulseCaptureLabel").hidden = sim.p.type !== "D1";
    $("pulseAssay").textContent = (bath ? `A matched source and uptake maintain ${bath} nM background DA. ` :
      "Background off: a near-zero median can inflate the peak ratio. ") +
      (sim.p.type === "D1" && config.capture ?
        "Test protein capture by comparing paired and control AMPA after 10 and 30 minutes, then repeat with capture off." :
        "Washout tests receptor trafficking without D1 protein capture.");
    const single = q.mode === "spatial" && q.sites === 1;
    $("pulseEvents").hidden = true;
    $("quantalOptions").hidden = q.mode === "mean";
    $("spatialOptions").hidden = $("fieldBox").hidden = q.mode !== "spatial";
    $("fieldCaption").hidden = q.mode !== "spatial";
    slider($("pulseProb"), $("probLabel"), "%");
    slider($("pulseDistance"), $("distanceLabel"), " \u00b5m");
    slider($("pulseTort"), $("tortLabel"));
    $("releaseRules").textContent = q.mode === "mean" ?
      "Continuous drive uses the profile's expected release per spike, filtered by terminal calcium. It does not sample vesicles." :
      `One attempt per site per propagated arrival. Calcium, SNARE, availability and D2 feedback scale probability. Store filling scales packet size. Both quantal modes use the same draws; the 4 Hz pre-run uses expected flux. ` +
      (q.mode === "spatial" ? `D* = ${number(763 / q.tortuosity ** 2)} \u00b5m\u00b2/s. Reflecting 9 \u00b5m cube with 1 \u00b5m voxels. The central site is fixed; other sites can be closer to the probe. Geometry is illustrative.` :
        "All packets mix instantly in the sampled extracellular volume.");
    if (q.mode === "spatial") {
      const f = ReleaseField.create({ ...q, sites: 1, probability: 1, seed: 0 }, profile.volume, bath / 1000, 0, bath / 1000);
      ReleaseField.step(f, 1, 1, 81, 0, { vmax: 0, comt: 0, loss: 0, km: 1, kCOMT: 1 });
      drawField(ReleaseField.slice(f), q.distance, f.sites, [0]);
      $("fieldCaption").textContent = `Map preview: one full vesicle at center, 1 ms, no uptake. Probe ${number(f.local * 1000)} nM. Plot: separate DAT-only clearance from 100 nM.`;
    }
    const shape = PulseTrace.geometry(config.dataset, config.row);
    $("pulseRowLabel").hidden = !shape;
    const s = shape || sim.c.sites[map.contact];
    $("pulseGeometry").textContent = `Head ${number(s.head)} \u00b5m \u00b7 neck ${number(s.length)} \u00b5m \u00b7 ${number(s.resistance * sim.p.neck)} M\u03a9. ` +
      (shape ? `Minimum diameter ${number(shape.minimum)} \u00b5m, tortuosity ${shape.tortuosity}. Cortical comparison, not measured MSN anatomy. Modeled Ca decay ${shape.decay} ms, ${number(100 * shape.escape)}% escape.` :
        "Generated shape at the selected MSN contact.");
    slider($("pulseRow"), $("pulseRowValue"));
    slider($("pulseDelay"), $("delayLabel"), " ms");
    for (const [key, , , , , unit] of tuning)
      slider($(`tune-${key}`), $(`read-${key}`), unit ?? (key === "ph" ? "" : "\u00d7"));
    $("tune-ph").parentElement.hidden = config.chemistry.competition !== "qc";
    $("pulseIntro").hidden = false;
    $("pulseResults").hidden = $("pulseScrubLabel").hidden = true;
    $("pulseMetric").replaceChildren(new Option("Preview / DAT alone (nM)", "DA_nM"));
    $("pulseMetric").disabled = $("savePulse").disabled = true;
    $("runPulse").textContent = single ? "Run five arms" : "Run four arms";
    $("pulseStatus").textContent = single ?
      `Extra paired arm at ${q.distance < 2 ? 4 : 0} \u00b5m with the same fusions.` :
      "Four matched copies \u00b7 CPU reference";
    const vmax = profile.vmax * config.parameters.dat;
    const influx = 0.0225;
    const balance = vmax > influx ? `${number(1000 * influx * profile.km / (vmax - influx))} nM` : "no finite balance";
    $("pulseRates").textContent = `DAT: Vmax ${number(vmax)} \u00b5M/s, Km ${profile.km} \u00b5M. Extracellular volume ratio ${profile.volume}. ` +
      `DAT-only steady state at constant 0.0225 \u00b5M/s cleft influx: ${balance}. This reduced balance excludes spikes and all other sinks. Source values below are unscaled, in \u00b5M, seconds and fractions.`;
    preview = Object.entries(DopaminePathway.profiles).map(([key, p], i) => {
      let da = 0.1;
      const rows = [];
      for (let ms = 0; ms <= 250; ms++) {
        rows.push({ ms, DA_nM: da * 1000 });
        da -= 0.001 * DopaminePathway.mm(p.vmax * config.parameters.dat, p.km, da);
      }
      return { rows, name: i ? "Lab" : "Best", color: key === config.chemistry.profile ? colors[3] : colors[1] };
    });
    $("pulseRoute").innerHTML = ["TH", "VMAT2", "Diffusion", "GluA1", "Voltage"].map((label, i) =>
      `<div>0${i + 1}<b>${label}</b>${route[i][0]}</div>`).join("");
    chart();
  }

  function drawField(slice, distance, sites, hits) {
    const canvas = $("fieldMap"), g = canvas.getContext("2d");
    const n = ReleaseField.side, cell = canvas.width / n;
    for (let i = 0; i < slice.length; i++) {
      const z = Math.min(1, Math.log1p(slice[i]) / Math.log(3001));
      const x = (i % n) * cell, y = Math.floor(i / n) * cell;
      g.fillStyle = `rgb(${10 + 245 * z ** 3},${18 + 180 * z},${34 + 465 * z * (1 - z)})`;
      g.fillRect(x, y, cell - 1, cell - 1);
      const site = sites.indexOf(4 * n * n + i);
      if (site >= 0) {
        const fired = hits.includes(site);
        g.fillStyle = fired ? "white" : "#ffffff88";
        g.beginPath(); g.arc(x + cell / 2, y + cell / 2, fired ? 8 : 4, 0, Math.PI * 2); g.fill();
      }
    }
    g.lineWidth = 4; g.strokeStyle = "#fff";
    g.beginPath(); g.arc((4.5 + distance) * cell, 4.5 * cell, 15, 0, Math.PI * 2); g.stroke();
  }

  function spatialSample(slice, row, sites, events, distance) {
    const hits = events.filter(e => e.ms === row.ms).flatMap(e => e.sites);
    drawField(slice, distance, sites, hits);
    $("fieldCaption").textContent = `Center plane \u00b7 dots: sites, ring: probe. ${row.ms} ms: ${row.fusions} fusions in cube. ` +
      `Probe ${number(row.DA_nM)} nM / mean ${number(row.mean_DA_nM)} nM.`;
  }

  function stages(row) {
    $("pulseRoute").innerHTML = route.map(([label, key, unit]) =>
      `<div>${label}<b>${number(row?.[key])}</b>${human(unit)}</div>`).join("");
  }

  function scrub() {
    if (!result) return;
    const rows = result.arms[3].rows, key = $("pulseMetric").value;
    const test = key.startsWith("probe_");
    const input = $("pulseScrub");
    input.min = test ? rows.findIndex(r => r.ms > result.probeAt) : 0;
    const r = rows[+input.value];
    if (result.profiles) showDomains(result.config);
    if (result.slices) spatialSample(result.slices[+input.value], r, result.sites,
      result.arms[3].events, result.config.release.distance);
    slider(input);
    $("pulseTime").textContent = `${r.ms} ms / ${human(key)}: ${number(r[key])}`;
    stages(r);
  }

  function chart() {
    const canvas = $("pulseGraph"), g = canvas.getContext("2d");
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (!w || !h) return;
    const scale = window.devicePixelRatio || 1;
    canvas.width = w * scale; canvas.height = h * scale;
    g.scale(scale, scale);
    const key = $("pulseMetric").value;
    const list = result?.arms || partial || preview;
    $("pulseLegend").innerHTML = list.map((arm, i) =>
      `<b style="color:${arm.color || colors[i]}">${arm.name}</b>`).join("");
    const rows = list.flatMap(arm => arm.rows.filter(r => r[key] != null));
    if (!rows.length) return;
    const y = rows.map(r => r[key]), min = Math.min(...y), max = Math.max(...y);
    const first = rows[0].ms, last = rows.at(-1).ms, left = w > 430 ? 84 : 67;
    const px = ms => left + (w - left - 12) * (ms - first) / Math.max(1, last - first);
    const py = v => max === min ? h / 2 : h - 29 - (h - 49) * (v - min) / (max - min);
    g.font = `${w > 430 ? 11 : 10}px Consolas, monospace`;
    g.textAlign = "right";
    for (let j = 0; j <= (max === min ? 0 : 3); j++) {
      const v = min + (max - min) * j / 3;
      g.fillStyle = "#93aec3"; g.fillText(number(v), left - 8, py(v) + 4);
      g.fillStyle = "#253349"; g.fillRect(left, py(v), w - left - 12, 1);
    }
    g.fillStyle = "#b2c1d5"; g.fillText(`${last} ms`, w - 12, h - 8);
    g.textAlign = "left"; g.fillText(`${first} ms`, left, h - 8);
    if (result) {
      g.fillStyle = "#d2e5f229";
      for (const t of [result.trainAt, result.cueAt, result.probeAt]) {
        if (t >= first) g.fillRect(px(t), 8, 2, h - 34);
      }
      const ms = result.arms[3].rows[value("pulseScrub")].ms;
      g.fillStyle = "#ffefc999"; g.fillRect(px(ms), 8, 1, h - 34);
    }
    list.forEach(({ rows, color }, i) => {
      g.strokeStyle = color || colors[i]; g.lineWidth = 1.8; g.beginPath();
      for (const row of rows) if (row[key] != null) g.lineTo(px(row.ms), py(row[key]));
      g.stroke();
    });
  }

  function report() {
    const { arms, trainAt, cueAt, probeAt } = result;
    const paired = arms[3], r = paired.before;
    $("pulseNumbers").innerHTML = `<table><thead><tr><th>Readout</th>${arms.map(a => `<th>${a.name}</th>`).join("")}</tr></thead><tbody>` +
      [["Arrivals", a => a.before.arrivals], ["Fusions", a => a.before.total_fusions],
        ["Probe peak (nM)", a => a.peakDA], ["Probe low (nM)", a => a.minDA],
        ["Median DA (nM)", a => a.medianDA], ["P99.5 / median DA", a => a.peakTonic],
        ["GSH (\u00b5M)", a => a.before.GSH_uM], ["GSH synthesized (\u00b5M)", a => a.before.GSH_synthesis_uM],
        ["GS-DA exported (\u00b5M)", a => a.before.GS_DA_export_uM], ["GS-AC exported (\u00b5M)", a => a.before.GS_AC_export_uM],
        ["NQO1: DAQ (\u00b5M)", a => a.before.NQO1_DAQ_uM], ["NQO1: AC (\u00b5M)", a => a.before.NQO1_AC_uM],
        ["DOPAL adducts (\u00b5M)", a => a.before.DOPAL_adduct_uM],
        ["Quinone adducts (\u00b5M)", a => a.before.quinone_adduct_uM],
        ...(result.profiles ? [["Mito thiol capture (\u00b5M)", a => a.before.mito_thiol_adduct_uM],
          ["Bulk thiol capture (\u00b5M)", a => a.before.bulk_thiol_adduct_uM],
          ["Mito DAQ (pM)", a => 1e6 * a.before.mito_DAQ_uM]] : []),
        ["Adducts + oxidation (\u00b5M eq.)", a => a.before.damage_uM], ["ATP (%)", a => a.before.ATP_pct],
        ["Acute PKA (activity \u00b7 s)", a => a.pkaArea], ["Acute CaMKII (activity \u00b7 s)", a => a.camkArea],
        ["AMPA (% of initial)", a => a.before.AMPA_pct], ["Washout 10 min (%)", a => a.ten.ampa],
        ["Washout 30 min (%)", a => a.thirty.ampa], ["Captured scaffold (30 min)", a => a.thirty.scaffold],
        ["Acute input gain", a => a.gain],
        ["Fixed-gain AMPA (nS)", a => a.fixed.conductance], ["Fixed-gain soma (mV)", a => a.fixed.soma],
        ["Test AMPA (nS)", a => a.next],
        ["Test dendrite (\u0394mV)", a => a.dendrite], ["Test soma (\u0394mV)", a => a.soma]]
        .map(([label, read]) => `<tr><td>${label}</td>${arms.map(a => `<td>${number(read(a))}</td>`).join("")}</tr>`).join("") +
      "</tbody></table>";
    const interaction = paired.soma - arms[1].soma - arms[2].soma + arms[0].soma;
    const contrast = key => paired[key].ampa - arms[1][key].ampa - arms[2][key].ampa + arms[0][key].ampa;
    $("pulseRetention").textContent = `AMPA interaction (paired \u2212 train \u2212 cue + rest): ` +
      `${number(contrast("ten"))} pp at 10 min and ${number(contrast("thirty"))} pp at 30 min. ` +
      "Redox totals include the pre-run. DA percentiles use only the 1 ms samples before the test.";
    const comparison = arms[4] ? `Moving the probe from ${result.config.release.distance} to ${arms[4].name.slice(3)} changed the paired somatic peak by ${number(arms[4].soma - paired.soma)} mV. ` : "";
    const share = r.released_uM ? `${number(100 * r.tagged_release_uM / r.released_uM)}% of released DA carried the new label.` :
      "No release before the test; label fraction undefined.";
    $("pulseFinding").textContent = comparison + `Train at ${trainAt} ms, cue at ${cueAt} ms, test at ${probeAt} ms. ${share} ` +
      `Somatic interaction (paired \u2212 train \u2212 cue + rest): ${number(interaction)} mV. ` +
      "Fixed-gain tests remove acute stimulus scaling. Voltage peaks are relative to a no-test copy over 50 ms. " +
      "Washout follows only the selected spine without the test, at initial dopamine and fixed ATP and protein supply.";
    const error = Math.max(...arms.flatMap(a => Object.values(a.residuals).map(Math.abs)));
    $("pulseBalance").textContent = `Largest pool, tracer or cofactor balance error: ${error.toExponential(2)} \u00b5M eq.`;
    $("pulseMetric").replaceChildren(...Object.keys(r).slice(1).map(key => new Option(human(key), key)));
    $("pulseMetric").value = "DA_nM";
    $("pulseScrub").max = paired.rows.length - 1;
    $("pulseScrub").min = 0;
    $("pulseScrub").value = paired.rows.indexOf(r);
    $("pulseResults").hidden = $("pulseScrubLabel").hidden = false;
    $("pulseMetric").disabled = $("savePulse").disabled = false;
    if (result.config.release.mode !== "mean") {
      $("pulseEvents").hidden = false;
      $("pulseEvent").replaceChildren(new Option(paired.events.length ? "Jump to a fusion attempt..." : "No arrivals", "", true, true), ...paired.events.map(e =>
        new Option(`${e.ms} ms / ${e.sites.length} fused / ${e.quantum} each`, e.ms)));
      $("pulseEvent").options[0].disabled = true;
      $("pulseEvent").disabled = !paired.events.length;
      $("peakPulse").click();
    } else { scrub(); chart(); }
  }

  function busy(on) {
    runningJob = on;
    $("pulseProgress").hidden = !on;
    $("pulseFields").disabled = on;
    if (on) $("runPulse").textContent = "Stop";
    else $("runPulse").textContent = $("pulseMode").value === "spatial" && value("pulseSites") === 1 ? "Run five arms" : "Run four arms";
  }
  function stop() {
    generation++;
    if (!runningJob) return;
    busy(false);
    prepare();
    $("pulseStatus").textContent = "Stopped. No partial result saved.";
  }
  async function run() {
    if ($("pulseMode").value !== "mean" && (!$("pulseSeed").value || !$("pulseSeed").reportValidity())) {
      $("pulseStatus").textContent = "Choose a whole-number seed from 0 to 4294967295.";
      return;
    }
    const id = ++generation;
    prepare();
    busy(true);
    $("pulseIntro").hidden = true;
    $("pulseMetric").replaceChildren(new Option("Extracellular DA (nM)", "DA_nM"));
    $("pulseStatus").textContent = "Preparing matched circuits...";
    $("pulseProgress").value = 0;
    try {
      if (Acceleration.state.busy) await Acceleration.ensure();
      const job = PulseTrace.run(sim, map.contact, settings());
      while (id === generation && $("pulsePanel").open) {
        const step = job.next();
        if (step.done) {
          result = step.value;
          report();
          $("pulseStatus").textContent = `${result.arms.length} arms complete. Live circuit unchanged.`;
          return;
        }
        const { phase, fraction, rows, lattice } = step.value;
        $("pulseProgress").value = fraction;
        $("pulseStatus").textContent = `${phase} / ${Math.floor(100 * fraction)}%`;
        if (rows?.length) {
          partial = [{ name: phase, rows, color: colors[3] }];
          stages(rows.at(-1));
          if (lattice?.options.mode === "spatial")
            spatialSample(ReleaseField.slice(lattice), rows.at(-1), lattice.sites, lattice.events, lattice.options.distance);
          chart();
        }
        await new Promise(resolve => requestAnimationFrame(resolve));
      }
    } catch (error) {
      if (id === generation) { prepare(); $("pulseStatus").textContent = error.message; }
    } finally {
      if (id === generation) busy(false);
    }
  }
  return { initialize, open };
})();
