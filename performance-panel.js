"use strict";

const PerformancePanel = (() => {
  const engine = Acceleration, { state } = engine, batch = MolecularBatch;
  const names = { cpu: "CPU reference", workers: "Multicore CPU", gpu: "WebGPU" };
  const elapsed = ms => ms == null ? "--" : `${ms.toFixed(2)} ms`;
  const precision = value => value == null ? "--" : value ? value.toExponential(2) : "0";
  const percent = n => `${n.toFixed(1)}%`;
  let cell, last, time, frames = 0, speed = 0, fps = 0, table = "";
  let sweep, cursor, busy = false;

  function frame(now, drawn) {
    if (cell !== sim || document.hidden || now - last > 2500) {
      cell = sim;
      last = now;
      time = sim.time;
      frames = 0;
      speed = fps = 0;
    }
    if (drawn) frames++;
    if (now - last < 600) return;
    speed = (sim.time - time) / (now - last);
    fps = 1000 * frames / (now - last);
    time = sim.time;
    last = now;
    frames = 0;
    if ($("perfPanel").open) read();
  }

  function source() {
    const s = sim.c.sites?.[map.contact];
    return s?.alive && s.mol ? s : null;
  }
  function read() {
    const { gpu, times, failures, mode, workers } = state;
    $("perfSpeed").textContent = `${speed.toFixed(2)}\u00d7`;
    $("perfTarget").textContent = state.busy ? "Calibrating" :
      running && $("still").hidden ? `Target ${$("speed").value}\u00d7` : "Paused";
    $("perfFPS").textContent = fps.toFixed(1);
    $("perfWork").textContent = gpu && performance.now() - gpu.at < 1000 ? `${gpu.groups} groups` : "Idle";
    $("perfKernel").textContent = !gpu ? "No dispatch yet" : gpu.kernel == null ?
      `${elapsed(gpu.ms)} last trip` : `${elapsed(gpu.kernel)} last kernel`;
    const active = sim.snc && state.live !== "cpu";
    $("perfError").textContent = precision(active ? state.error : times.cpu?.error);
    $("perfCheck").textContent = active ? "last contact check" : "CPU baseline";
    $("perfRoutes").textContent = `Playback: CPU cable${sim.snc ? " + " + names[state.live] + " spines" : " (no circuit spines)"}` +
      ` \u00b7 Sweep: ${names[state.sweep]} \u00b7 Paired suite: ${mode === "gpu" || mode === "cpu" ? "CPU reference" :
        times.workers?.suite != null ? names[state.suite] : workers ? "checked on run" : "CPU reference"}`;
    const next = ["cpu", "workers", "gpu"].map(key => {
      const row = failures[key] ? null : times[key];
      return `<tr><td>${names[key]}${key === "workers" && workers ? ` (${workers})` : ""}</td>` +
        `<td class="${row && state.live === key ? "cyan" : ""}">${elapsed(row?.live)}</td>` +
        `<td class="${row && state.sweep === key ? "cyan" : ""}">${elapsed(row?.sweep)}</td>` +
        `<td>${failures[key] ? "Off" : precision(row?.error)}</td></tr>`;
    }).join("");
    if (next !== table) $("perfRows").innerHTML = table = next;
    const notes = Object.entries(failures).map(([k, v]) => `${names[k]} off: ${v}`);
    $("perfStatus").textContent = [state.status, state.adapter, ...notes,
      failures[mode] ? "Using CPU reference instead." : ""].filter(Boolean).join(" \u00b7 ");
    $("perfRun").disabled = $("perfRetry").disabled = state.busy || busy;
    $("perfRetry").disabled ||= mode === "cpu";
    for (const button of all("[data-compute]")) {
      button.setAttribute("aria-pressed", button.dataset.compute === mode);
      button.disabled = busy;
    }
    const s = source();
    $("perfSource").textContent = `${s ? `Copy spine #${s.id}` : "Use a standard MSN spine"} at run start. ` +
      "Vary PSD-95 and receptor insertion from 0 to 2\u00d7. Fixed calcium and kinase pulses; no changes to the live cell.";
  }

  function draw() {
    const { result, ms, key, error, label, min, max } = sweep;
    const { side, stride, gain } = batch;
    const g = $("perfHeat").getContext("2d");
    const x = cursor % side, y = Math.floor(cursor / side);
    for (let j = 0; j < side * side; j++) {
      const t = (gain(result, j * stride) - min) / (max - min || 1);
      const col = j % side, row = side - 1 - Math.floor(j / side);
      g.fillStyle = `hsl(${205 - t * 47} 65% ${12 + 60 * t}%)`;
      g.fillRect(col * 10, row * 10, 10, 10);
    }
    g.strokeStyle = "#ffb161";
    g.lineWidth = 4;
    g.strokeRect(x * 10 + 1, (side - 1 - y) * 10 + 1, 8, 8);
    $("perfGain").textContent = `${percent(gain(result, cursor * stride))} AMPA`;
    $("perfDetail").textContent = `PSD-95 ${x / 16}\u00d7 \u00b7 Insertion ${y / 16}\u00d7`;
    $("perfLow").textContent = percent(min);
    $("perfHigh").textContent = percent(max);
    $("perfResult").textContent = `${label} \u00b7 ${names[key]} \u00b7 ${elapsed(ms)} compute, ` +
      `${elapsed(sweep.total)} with checks \u00b7 max error ${precision(error)}. ` +
      "PSD AMPA at 1.6 s relative to initial anchoring. Click a square or use arrow keys.";
  }

  async function run() {
    if (busy) return;
    engine.flush();
    const s = source(), label = s ? `#${s.id} at ${sim.time} ms` : "Standard MSN";
    const job = batch.sweep(sim.p, s, sim.c.nodes[map.probe]);
    busy = true;
    $("perfRun").textContent = "Computing...";
    read();
    try {
      const response = await engine.sweep(job);
      const gains = Array.from({ length: batch.side ** 2 }, (_, j) => batch.gain(response.result, j * batch.stride));
      sweep = { ...response, label, min: Math.min(...gains), max: Math.max(...gains) };
      cursor = Math.floor(gains.length / 2);
      $("perfOutput").hidden = false;
      draw();
    } catch (e) {
      state.status = `Sweep failed: ${e.message}`;
    } finally {
      busy = false;
      $("perfRun").textContent = "Run 1,089 trials";
      read();
    }
  }
  function csv() {
    const { result, label, key, error } = sweep;
    const rows = ["sample,backend,max_scaled_error,PSD95,insertion,AMPA_pct,NMDA_pct,F_actin"];
    for (let i = 0; i < result.length; i += batch.stride) {
      rows.push([label, key, error, result[i + 30], result[i + 31], batch.gain(result, i),
        250 * result[i + 23] / result[i + 24], result[i + 11]].join(","));
    }
    downloadCSV(rows.join("\r\n"), "Striatum-spine-sweep.csv");
  }

  function initialize() {
    const panel = $("perfPanel");
    $("performanceButton").onclick = () => {
      panel.showModal();
      engine.ensure().then(read);
      read();
    };
    $("closePerf").onclick = () => panel.close();
    for (const b of all("[data-compute]")) b.onclick = () => {
      engine.mode(b.dataset.compute).then(read);
      read();
    };
    $("perfRetry").onclick = () => {
      engine.reset();
      engine.ensure().then(read);
      read();
    };
    $("perfRun").onclick = run;
    $("perfCSV").onclick = csv;
    const canvas = $("perfHeat"), { side } = batch;
    canvas.onclick = e => {
      const col = Math.min(side - 1, Math.floor(side * e.offsetX / canvas.clientWidth));
      const row = Math.min(side - 1, Math.floor(side * e.offsetY / canvas.clientHeight));
      cursor = col + (side - 1 - row) * side;
      draw();
    };
    canvas.onkeydown = e => {
      const delta = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: side, ArrowDown: -side }[e.key];
      if (!delta) return;
      e.preventDefault();
      if (delta === -1 && cursor % side === 0 || delta === 1 && cursor % side === side - 1) return;
      cursor = M.clamp(cursor + delta, 0, side ** 2 - 1);
      draw();
    };
  }
  return { initialize, frame };
})();
