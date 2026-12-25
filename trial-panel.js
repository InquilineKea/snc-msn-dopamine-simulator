"use strict";

const TrialPanel = (() => {
  const { protocols } = CellTrials;
  const keys = Object.keys(protocols);
  const reference = { type: "L3", id: 76, defaultContact: Anatomy.synthetic ? null : 1446, results: {} };
  let probe, target, selected, job;

  const number = v => Math.abs(v) < 1e-9 ? "0" : Number(v.toPrecision(4)).toString();
  const time = ms => ms >= 1000 ? `${ms / 1000} s` : `${ms} ms`;
  const available = key => key !== "spine" || target.spine;

  function open(startAll = false) {
    const x = sim.c.nodes[map.probe], contact = sim.c.sites?.[map.contact]?.id;
    const picker = $("trialTarget");
    const g = Anatomy.geometry("l3");
    picker.replaceChildren(new Option(`${g.name} / ${g.segments[reference.id].name}`, "reference"));
    if (sim.c.sample && x.depth && (sim.p.type !== "L3" || x.id !== reference.id || contact !== reference.defaultContact)) {
      if (probe?.id !== x.id || probe.type !== sim.p.type || probe.contact !== contact) {
        probe = { type: sim.p.type, id: x.id, contact, results: {} };
      }
      picker.add(new Option(`Probe: ${probe.type} / ${x.name}`, "probe"));
      if (!startAll) picker.value = "probe";
    }
    selected = map.system || "mito";
    $("trialList").innerHTML = keys.map((key, i) => `<button data-pair="${key}">
      <span>0${i + 1}</span>${protocols[key].title}<b></b></button>`).join("");
    all("[data-pair]").forEach(b => b.onclick = () => select(b.dataset.pair));
    picker.onchange = () => {
      target = picker.value === "probe" ? probe : reference;
      const { spine, c, x: node } = CellTrials.specimen(target.type, target.id, target.contact);
      target.spine = spine;
      target.parent = c.nodes[node.parent].name;
      select(selected);
    };
    picker.onchange();
    $("runPair").onclick = () => run([selected]);
    $("runSuite").onclick = () => run(keys.filter(available));
    $("stopTrials").onclick = stop;
    $("saveTrials").onclick = () => downloadCSV(CellTrials.csv(Object.values(target.results)),
      `Striatum-${target.type}-section-${target.id}-pairs.csv`);
    $("modal").addEventListener("close", stop, { once: true });
    modal("trialPanel", "Paired experiments");
    if (startAll) $("runSuite").click();
    else if (!target.results[selected] && available(selected)) $("runPair").click();
  }

  function controls() {
    const done = !!target.results[selected];
    $("runPair").disabled = !!job || !available(selected);
    $("runPair").textContent = done ? "Rerun pair" : "Run pair";
    $("trialProgress").hidden = !job;
    $("trialTarget").disabled = $("runSuite").disabled = !!job;
    $("runSuite").textContent = `Run all ${keys.filter(available).length}`;
    $("saveTrials").disabled = !Object.keys(target.results).length;
    all("[data-pair]").forEach(b => {
      const key = b.dataset.pair;
      b.setAttribute("aria-pressed", selected === key);
      b.querySelector("b").textContent = job?.key === key ? "..." : target.results[key] ? "\u2713" : "";
    });
  }

  function select(key) {
    selected = key;
    const p = protocols[key], result = target.results[key];
    controls();
    $("trialTitle").textContent = p.title;
    let detail = "";
    if (key === "spine" && target.spine) {
      const s = target.spine;
      detail = ` #${s.id}: ${number(s.resistance)} to ${number(3 * s.resistance)} M\u03a9${!s.observed || s.neck <= 0.03 ? " (assumed width)" : ""}.`;
    }
    if (key === "ions") detail = ` Parent: ${target.parent}.`;
    $("trialMethod").textContent = p.method + detail;
    $("trialNote").textContent = `${time(p.duration)} simulated. ${p.note}`;
    $("trialData").hidden = !result;
    $("trialEmpty").hidden = !!result;
    if (!result) {
      $("trialEmpty").textContent = !available(key) ? "No mushroom spine in this section. Select the L3 reference above." :
        job?.keys.includes(key) ? "Computing the matched traces..." : "Run this pair to compare both time courses.";
      return;
    }
    $("trialChanged").textContent = p.label;
    $("trialRows").innerHTML = p.metrics.map(([name, unit, mode], i) =>
      `<tr><td><button data-measure="${i}">${name} <small>${mode || "end"} / ${unit}</small></button></td>
       <td class="cyan">${number(result.summary[i][0])}</td><td class="gold">${number(result.summary[i][1])}</td></tr>`).join("");
    all("[data-measure]").forEach(b => b.onclick = () => plot(result, +b.dataset.measure));
    plot(result, 0);
  }

  function plot(result, index) {
    const { samples, key } = result, p = protocols[key];
    const [metric, unit, mode] = p.metrics[index];
    all("[data-measure]").forEach(b => b.setAttribute("aria-pressed", +b.dataset.measure === index));
    $("trialMetric").textContent = `${metric} / ${unit}`;
    const graph = $("trialGraph");
    graph.setAttribute("aria-label", `${metric}: control versus ${p.label}, ${time(p.duration)}`);
    const values = samples.flatMap(([, a, b]) => [a[index], b[index]]);
    let lo = Math.min(...values), hi = Math.max(...values);
    const pad = Math.max((hi - lo) / 12, 0.001);
    hi += pad;
    lo -= pad;
    const x = t => 49 + 477 * t / p.duration;
    const y = v => 126 - 114 * (v - lo) / (hi - lo);
    const lines = [1, 2].map(arm => samples.map(row =>
      `${x(row[0]).toFixed(2)},${y(row[arm][index]).toFixed(2)}`).join(" "));
    graph.innerHTML = [0, 0.5, 1].map(r => {
      const v = lo + r * (hi - lo);
      return `<path d="M49 ${y(v)}h477"/><text x="44" y="${y(v) + 4}" text-anchor="end">${number(v)}</text>`;
    }).join("") + (p.events || []).map(t => `<path d="M${x(t)} 12v114" stroke-dasharray="3 3"/>`).join("") +
      `<text x="49" y="149">0 ms</text><text x="526" y="149" text-anchor="end">${time(p.duration)}</text>
       <polyline points="${lines[0]}" stroke="var(--cyan)"/>
       <polyline points="${lines[1]}" stroke="var(--gold)" stroke-dasharray="5 3"/>
       <g id="trialMarker"><path d="M0 12v114"/><circle r="4" fill="var(--cyan)"/><circle r="3" fill="var(--gold)"/></g>`;
    const cursor = $("trialCursor");
    cursor.max = samples.length - 1;
    cursor.value = mode === "peak" ? samples.findIndex(row => row[2][index] === result.summary[index][1]) : samples.length - 1;
    cursor.oninput = () => {
      const [t, a, b] = samples[cursor.value];
      const marker = $("trialMarker");
      marker.setAttribute("transform", `translate(${x(t)} 0)`);
      marker.children[1].setAttribute("cy", y(a[index]));
      marker.children[2].setAttribute("cy", y(b[index]));
      cursor.style.setProperty("--progress", `${100 * t / p.duration}%`);
      cursor.setAttribute("aria-valuetext", time(t));
      $("trialTime").textContent = time(t);
      $("trialLegend").children[0].textContent = `Control  ${number(a[index])}`;
      $("trialLegend").children[1].textContent = `${p.label}  ${number(b[index])}`;
    };
    cursor.oninput();
    graph.onclick = e => {
      const r = graph.getBoundingClientRect();
      cursor.value = Math.round(((e.clientX - r.left) / r.width * 540 - 49) / 477 * cursor.max);
      cursor.oninput();
    };
  }

  function stop() {
    if (!job) return;
    if (job.workers) Acceleration.stopTrials(job.workers);
    job = null;
    select(selected);
  }

  async function run(queue) {
    const current = job = { keys: queue };
    const total = queue.reduce((n, k) => n + protocols[k].duration, 0);
    let elapsed = 0;
    $("trialMeter").value = 0;
    try {
      if (queue.length > 1 && ["auto", "workers"].includes(Acceleration.state.mode)) {
        controls();
        $("trialStatus").textContent = "Verifying multicore trial execution...";
        const workers = await Acceleration.trialPool();
        if (job !== current || !$("modal").open) return;
        if (workers) {
          current.workers = workers;
          const progress = queue.map(() => 0);
          const update = (index, ms) => {
            if (job !== current) return;
            progress[index] = ms;
            $("trialMeter").value = progress.reduce((sum, t) => sum + t, 0) / total;
          };
          $("trialStatus").textContent = `Running ${queue.length} pairs on ${Math.min(queue.length, workers.count)} CPU workers`;
          try {
            const results = await Promise.all(queue.map(async (key, i) => {
              const result = await workers.trial(i, [key, target.type, target.id, target.contact], ms => update(i, ms));
              update(i, protocols[key].duration);
              return result;
            }));
            if (job !== current || !$("modal").open) return;
            for (const result of results) target.results[result.key] = result;
            select(selected);
            return;
          } catch (e) {
            if (job !== current) return;
            Acceleration.stopTrials(workers, e.message);
            current.workers = null;
            $("trialMeter").value = 0;
          }
        }
      }
      for (const key of queue) {
        current.key = key;
        controls();
        if (!target.results[selected]) select(selected);
        $("trialStatus").textContent = `CPU reference ${queue.indexOf(key) + 1}/${queue.length}: ${protocols[key].title}`;
        const pair = CellTrials.run(key, target.type, target.id, target.contact);
        let step;
        do {
          await new Promise(resolve => setTimeout(resolve, 0));
          if (job !== current || !$("modal").open) return;
          const until = performance.now() + 28;
          do { step = pair.next(); } while (!step.done && performance.now() < until);
          if (!step.done) $("trialMeter").value = (elapsed + step.value) / total;
        } while (!step.done);
        elapsed += protocols[key].duration;
        target.results[key] = step.value;
        if (selected === key) select(key);
      }
    } finally {
      if (job === current) {
        job = null;
        controls();
      }
    }
  }
  return { open };
})();
