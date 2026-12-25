"use strict";

const CircuitPanel = (() => {
  const gold = "#ffb665", cyan = "#62e1df";
  let yaw = -0.3, pitch = 0.22, source = 0, cache, drag;
  const cue = () => sim.p.type === "D1" ? "burst" : "dip";
  const contact = () => sim.c.sites[map.contact];
  const records = [
    ["a12", "GluA1/2", gold], ["a23", "GluA2/3", cyan], ["nmda", "NMDA", "#bf9afe"]
  ];

  function initialize() {
    controls($("sncControls"), [
      ["sncCurrent", "SNc bias", -150, 300, 5, "pA"], ["pace", "NALCN / TRPC inward drive"],
      ["sncNa", "SNc NaV"], ["sncK", "Delayed rectifier"], ["sncCa", "SNc CaV1.3"],
      ["sncSK", "SNc SK"], ["hcn", "HCN"], ["sncD2", "Somatodendritic D2 / GIRK"],
      ["pq", "Terminal CaV2.1"], ["nType", "Terminal CaV2.2"]
    ]);
    controls($("activeControls"), [
      ["dendNa", "Dendritic NaV1.2-like"], ["nav16", "Axonal NaV1.6-like"],
      ["kir2", "Kir2 inward rectifier"], ["kv4", "Kv4 A-current"], ["kv7", "Kv7 M-current"],
      ["bk", "BK"], ["cav13", "L-type CaV1.3"], ["cav3", "T-type CaV3"]
    ]);
    controls($("remodelControls"), [
      ["exocytosis", "Receptor insertion"], ["endocytosis", "Endocytosis"],
      ["calcineurin", "Calcineurin"], ["polymerize", "Actin polymerization"], ["sever", "Actin severing"],
      ["camk", "CaMKII"], ["psd95", "PSD-95"], ["bdnf", "BDNF"]
    ], "local");
    $("poolBars").innerHTML = records.map(([key, title, color]) =>
      `<div style="--pool:${color}"><span>${title}</span><i><b id="bar-${key}"></b></i><output id="pct-${key}"></output></div>`).join("");
    $("projectionDA").onclick = () => tab("vesicles");
    $("rotateReset").onclick = () => { yaw = -0.3; pitch = 0.22; source = 0; render(); };
    $("linkSwitch").onclick = () => {
      sim.p.connected = !sim.p.connected;
      if (!sim.p.connected) sim.snc.pending.length = 0;
      $("preset").value = "custom";
      render();
    };
    $("circuitBranch").onchange = () => chooseProbe(+$("circuitBranch").value);
    $("circuitSite").onchange = () => {
      map.contact = +$("circuitSite").value;
      $("singleSpine").value = map.contact;
      render();
    };
    $("runCircuit").onclick = () => runBatch(1000);
    $("exciteSNc").onclick = () => drive("burst");
    $("inhibitSNc").onclick = () => drive("dip");
    $("testContact").onclick = () => {
      const s = contact();
      if (!s?.alive) return;
      if (running) toggle();
      $("window").value = "200";
      selectPlot("contact");
      advance(25, null, 0, false);
      M.fire(sim, "eps", s.node, 1, s.i);
      advance(125, null, 0, false);
      render();
    };
    $("pairCue").onclick = compare;
    const canvas = $("circuitMap");
    canvas.onpointerdown = e => {
      drag = { x: e.offsetX, y: e.offsetY, yaw, pitch };
      canvas.setPointerCapture(e.pointerId);
    };
    canvas.onpointermove = e => {
      if (!drag) return;
      yaw = drag.yaw + (e.offsetX - drag.x) / 125;
      pitch = drag.pitch + (e.offsetY - drag.y) / 125;
      draw();
    };
    canvas.onpointercancel = () => { drag = null; };
    canvas.onpointerup = e => {
      if (!drag) return;
      const click = Math.hypot(e.offsetX - drag.x, e.offsetY - drag.y) < 5;
      drag = null;
      if (!click || !cache) return;
      const left = e.offsetX < canvas.clientWidth / 2;
      let best = 18, index = -1;
      for (const [i, branch] of (left ? cache.snc : cache.msn).entries()) {
        if (!left && i < 4) continue;
        for (const [u, v] of branch.points) {
          const distance = Math.hypot(e.offsetX - u, e.offsetY - v);
          if (distance < best) { best = distance; index = i; }
        }
      }
      if (index < 0) return;
      if (left) { source = index; render(); }
      else chooseProbe(index);
    };
  }

  function reset() {
    source = 0;
    $("pairOutcome").hidden = true;
    $("circuitBranch").replaceChildren();
    if (!sim.snc) return;
    for (const x of sim.c.nodes) if (x.depth) $("circuitBranch").add(new Option(x.name, x.id));
    $("cueDescription").textContent = `Five glutamate pulses here, then ${cue() === "burst" ? "+300 pA for 280 ms" :
      "-180 pA for 600 ms"} at the SNc soma after 400 ms. Compare with the same inputs without the current step.`;
  }

  function sync() {
    Instruments.sync();
    $("circuitBranch").value = map.probe;
    const picker = $("circuitSite"), key = `${map.probe}:${sim.c.nodes[map.probe].sites.join()}`;
    if (picker.dataset.contacts !== key) {
      picker.dataset.contacts = key;
      picker.replaceChildren(...Array.from($("singleSpine").options, option => new Option(option.text, option.value)));
    }
    picker.value = map.contact;
    picker.disabled = $("testContact").disabled = $("pairCue").disabled = $("openPulse").disabled = !contact()?.alive;
  }

  function sample(cell, x, s, p) {
    const z = s?.mol, y = x.gates;
    const peak = n => n.peak > 0 ? n.peak : n.v;
    return {
      SNc_soma_mV: peak(cell.nodes[0]), SNc_AIS_mV: peak(cell.nodes[cell.ais]), SNc_axon_mV: peak(cell.nodes[cell.axon]),
      SNc_pA: cell.stimulus, SNc_spikes: cell.nodes[0].spikes, SNc_axon_spikes: cell.nodes[cell.axon].spikes,
      projection_on: +p.connected, arrivals: cell.arrivals, terminal_Ca: cell.calcium, SNc_D2: cell.d2,
      probe_Na_nS: x.gNa, probe_Kv4_nS: y ? p.kv * y.gA : null, probe_Ca_nS: x.gCa,
      head_um: z ? s.head : null, neck_MOhm: z ? s.resistance * p.neck : null,
      anchored_AMPA_pct: z ? 100 * s.efficacy : null, anchored_NMDA_pct: z ? 100 * z.nGain : null,
      GluA12_recycling: z?.a12.recycling, GluA12_mobile: z?.a12.surface, GluA12_PSD: z?.a12.psd,
      GluA23_recycling: z?.a23.recycling, GluA23_mobile: z?.a23.surface, GluA23_PSD: z?.a23.psd,
      NMDA_recycling: z?.nmda.recycling, NMDA_mobile: z?.nmda.surface, NMDA_PSD: z?.nmda.psd,
      F_actin: z?.actin, spine_CaMKII: z?.camk, calcineurin: z?.calcineurin, cofilin: z?.cofilin,
      Rac1: z?.rac, Cdc42: z?.cdc42, RhoA: z?.rho, spine_PP1: z?.pp1, Ser845: z?.s845, mTOR: z?.mtor,
      pair_ms: null, reference_AMPA_pct: null, reference_DA_nM: null, reference_head_um: null
    };
  }

  function drive(kind) {
    $("window").value = "2000";
    selectPlot("pairV");
    M.fire(sim, kind);
    if (!running) runBatch(kind === "burst" ? 650 : 1000);
  }

  // Only the cued arm runs on the live model. Keep control voltages, DA
  // and receptor occupancy in the recording at the very same sample times.
  async function compare() {
    const site = contact();
    if (!site?.alive) return;
    if (running) toggle();
    const copy = structuredClone(sim);
    const i = site.i, control = copy.c.sites[i], start = sim.snc.arrivals;
    $("window").value = "2000";
    $("pairOutcome").hidden = true;
    selectPlot("trafficking");
    const completed = await runBatch(1600, ms => {
      if (!site.alive || !control.alive) return false;
      if (ms < 100 && ms % 20 === 0) {
        M.fire(copy, "eps", site.node, 1, i);
        M.fire(sim, "eps", site.node, 1, i);
      }
      if (ms === 400) M.fire(sim, cue());
      M.tick(copy, false, 0);
      advance(1, null, 0, false);
      const row = recording[sim.time % capacity];
      row.reference_AMPA_pct = 100 * control.efficacy;
      row.reference_DA_nM = copy.t.da;
      row.reference_head_um = control.head;
      row.pair_ms = ms + 1;
      return true;
    });
    if (!completed || !site.alive || !control.alive) return;
    const measure = (label, a, b) => `<tr><th>${label}</th><td>${a}</td><td>${b}</td></tr>`;
    $("pairOutcome").innerHTML = `<strong>Last pair / #${site.id}</strong><table><thead>${measure("At 1.6 s", "No step", "Cued")}</thead><tbody>
      ${measure("Arrivals", copy.snc.arrivals - start, sim.snc.arrivals - start)}
      ${measure("PSD AMPA", format(100 * control.efficacy, 1) + "%", format(100 * site.efficacy, 1) + "%")}
      ${measure("Head (&micro;m)", format(control.head, 3), format(site.head, 3))}</tbody></table>`;
    $("pairOutcome").hidden = false;
    render();
  }

  function read() {
    sync();
    const cell = sim.snc, n = cell.nodes[source], x = sim.c.nodes[map.probe], s = contact();
    const z = s?.mol, y = x.gates;
    const mv = x => `${format(x.v)} mV`, pa = current => `${format(current, 2)} pA`;
    $("sncLabel").textContent = mv(cell.nodes[0]);
    $("receiverLabel").textContent = `${sim.p.type} MSN`;
    $("receiverV").textContent = mv(sim.c);
    $("projectionDA").textContent = `${format(sim.t.da)} nM DA`;
    $("linkSwitch").textContent = sim.p.connected ? "Connected" : "Disconnected";
    $("linkSwitch").setAttribute("aria-pressed", sim.p.connected);
    $("sncProbe").textContent = `${!source ? "Soma" : source === cell.ais ? "AIS" : "SNc " + source} / ${mv(n)}`;
    $("projectionLine").textContent = sim.p.connected ? "Modeled link / 8 ms" : "Link off";
    $("msnProbe").textContent = `${x.name.split(" ").at(-1)} / ${mv(x)}`;
    $("projectionCount").textContent = `${cell.spikes.length} SNc spikes in last 1 s \u00b7 ${cell.arrivals} arrivals total`;
    values("sncReadings", [["SNc sections", cell.nodes.length], ["AIS spikes", cell.nodes[cell.ais].spikes],
      ["Distal spikes", cell.nodes[cell.axon].spikes], ["Terminal Ca (rel.)", format(cell.calcium, 3)],
      ["Released DA", `${format(cell.released)} au`], ["Probe Na / K", `${format(n.iNa)} / ${pa(n.iK)}`],
      ["Local D2 feedback", format(cell.d2, 3)]]);
    values("activeReadings", [["Dendritic Na", pa(x.iNa)], ["Kv4", pa(sim.p.kv * y.gA * (x.ek - x.v))],
      ["K total (excl. SK)", pa(x.iK)], ["Ca", pa(x.iCa)], ["Shaft Ca (rel.)", format(x.ca, 3)]]);
    $("headNumber").textContent = s ? `Spine #${s.id}` : "No spine";
    $("headSize").textContent = s ? `${format(s.head, 3)} \u00b5m head` : "Select another";
    $("neckSize").textContent = s ? `${format(s.resistance * sim.p.neck)} M\u03a9 neck` : "dendrite";
    $("poolBars").hidden = $("actinBar").hidden = !z;
    if (!z) { $("molecularReadings").replaceChildren(); return; }
    for (const [key] of records) {
      const pct = `${format(z[key].psd / z[key].total * 100, 0)}%`;
      $(`bar-${key}`).style.width = pct;
      $(`pct-${key}`).textContent = pct;
    }
    $("actinBar").textContent = `F-actin ${format(100 * z.actin, 0)}%`;
    $("actinBar").style.setProperty("--poly", `${z.actin * 100}%`);
    values("molecularReadings", [["Receptor units", "Recycle / Mobile / PSD"],
      ...records.map(([key, name]) => [name, ["recycling", "surface", "psd"].map(k => format(z[key][k])).join(" / ")]),
      ["AMPA gain", `${format(s.efficacy, 3)}\u00d7`], ["Head Ca (rel.)", format(s.calcium, 3)],
      ...[["CaMKII", "camk"], ["Calcineurin", "calcineurin"], ["PP1", "pp1"], ["GluA1 pS845", "s845"],
        ["TrkB", "trkb"], ["mTOR", "mtor"], ["Rac1", "rac"], ["Cdc42", "cdc42"], ["RhoA", "rho"],
        ["Cofilin", "cofilin"], ["F-actin", "actin"], ["PSD slots", "slots"]].map(([label, k]) => [label, format(z[k], 3)])]);
  }

  function context(canvas) {
    const w = canvas.clientWidth, h = canvas.clientHeight, scale = Math.min(devicePixelRatio, 2);
    if (canvas.width !== Math.round(w * scale)) canvas.width = Math.round(w * scale);
    if (canvas.height !== Math.round(h * scale)) canvas.height = Math.round(h * scale);
    const g = canvas.getContext("2d");
    g.setTransform(scale, 0, 0, scale, 0, 0);
    g.clearRect(0, 0, w, h);
    return g;
  }

  function project(paths, w, h, left) {
    const a = Math.cos(yaw), b = Math.sin(yaw), d = Math.cos(pitch), e = Math.sin(pitch);
    const points = paths.map(path => path.map(([x, y, z]) => {
      const u = left ? -x : x;
      return [a * u + b * z, -d * y + e * (a * z - b * u)];
    }));
    const pts = points.flat(), xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
    const l = Math.min(...xs), r = Math.max(...xs), t = Math.min(...ys), bottom = Math.max(...ys);
    const k = Math.min(w * 0.44 / (r - l), (h - 20) / (bottom - t));
    return points.map(list => {
      const line = new Path2D();
      const points = list.map(([x, y]) => {
        const u = w * (left ? 0.25 : 0.75) + k * (x - (l + r) / 2);
        const v = h / 2 + k * (y - (bottom + t) / 2);
        line.lineTo(u, v);
        return [u, v];
      });
      return { points, line, mid: points[Math.floor(points.length / 2)] };
    });
  }

  function lens(s) {
    const g = context($("headLens"));
    if (!s) return;
    g.scale(g.canvas.clientWidth / 104, g.canvas.clientHeight / 90);
    const r = M.clamp(32 * s.head, 9, 30), w = 31 * s.width / Math.sqrt(sim.p.neck);
    g.fillStyle = "#154653";
    g.fillRect(6, 75, 92, 16);
    g.fillRect(52 - w, 39, 2 * w, 37);
    g.strokeStyle = cyan; g.lineWidth = 1.7;
    g.beginPath(); g.moveTo(6, 75); g.lineTo(52 - w, 75); g.lineTo(52 - w, 39);
    g.moveTo(52 + w, 39); g.lineTo(52 + w, 75); g.lineTo(98, 75); g.stroke();
    g.beginPath(); g.arc(52, 39, r, 0, 2 * Math.PI); g.fill(); g.stroke();
    g.lineWidth = 1; g.strokeStyle = "#77efb8a8";
    for (let i = 0; i < s.mol.actin * 24; i++) {
      g.beginPath(); g.moveTo(52 + Math.cos(i * 4) * r * 0.9, 39 + Math.sin(i * 4) * r * 0.9);
      g.lineTo(52 + Math.sin(i) * r * 0.9, 39 + Math.cos(i) * r * 0.9); g.stroke();
    }
    const num = Math.max(1, Math.round(s.efficacy * 7));
    for (let i = 0; i < num; i++) {
      const angle = (i + 0.5) / num * 1.8 - 0.9;
      g.save(); g.translate(52, 39); g.rotate(angle);
      g.fillStyle = gold; g.fillRect(-1.6, -r - 5, 3.2, 10);
      g.fillStyle = "#fce9b4"; g.fillRect(-2, -r + 5, 4, 2); g.restore();
    }
  }

  function draw() {
    const canvas = $("circuitMap"), w = canvas.clientWidth, h = canvas.clientHeight;
    if (!w || !h || !sim.snc) return;
    const key = [w, h, yaw, pitch].join();
    if (cache?.key !== key) cache = { key,
      snc: project(Nigra.reconstruct().sections.map(x => x.points), w, h, true),
      msn: project(Anatomy.geometry("msn").paths, w, h, false) };
    const g = context(canvas), cell = sim.snc;
    g.lineCap = "round"; g.lineJoin = "round";
    const dot = ([x, y], color, r) => {
      g.fillStyle = color; g.shadowColor = color; g.shadowBlur = 12;
      g.beginPath(); g.arc(x, y, r, 0, 2 * Math.PI); g.fill(); g.shadowBlur = 0;
    };
    const start = cache.snc.at(-1).points.at(-1), end = cache.msn[map.probe].mid;
    g.beginPath(); g.moveTo(...start); g.bezierCurveTo(w * 0.5, start[1], w * 0.5, end[1], ...end);
    g.strokeStyle = sim.p.connected ? "#ffa944ae" : "#74859950"; g.lineWidth = 1.6;
    g.setLineDash([4, 5]); g.stroke(); g.setLineDash([]);
    for (const [paths, nodes, target, color] of [[cache.snc, cell.nodes, source, gold], [cache.msn, sim.c.nodes, map.probe, cyan]]) {
      for (const [i, branch] of paths.entries()) {
        const v = nodes[i].v;
        const active = v > -38;
        g.strokeStyle = active ? "#fff4c5" : nodes[i].branch === 59 ? "#e68544" : color;
        g.globalAlpha = target === i ? 1 : M.clamp(0.67 + (v + 64) / 90, 0.35, 1);
        g.lineWidth = target === i || active ? 2.7 : nodes[i].parent === 0 ? 2 : 1.3;
        g.stroke(branch.line);
      }
      g.globalAlpha = 1;
      dot(paths[0].mid, color, w < 500 ? 5 : 8);
      if (target) dot(paths[target].mid, "#fff5d8", 3);
    }
    dot(start, gold, 3);
    g.strokeStyle = gold; g.lineWidth = 1.5;
    g.beginPath(); g.arc(...end, 6 + 7 * M.clamp(sim.t.da / 150), 0, Math.PI * 2); g.stroke();
    lens(contact());
  }
  return { initialize, reset, sample, read, draw };
})();
