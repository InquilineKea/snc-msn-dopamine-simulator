"use strict";

const variantNotes = {
  WT: "Reference enzyme. NQO1 uses FAD and reducing equivalents to reduce dopamine-derived quinones.",
  P187S: "NQO1*2: lower stable enzyme abundance and weaker FAD binding. Compare quinone accumulation at the same oxidant load.",
  R139W: "NQO1*3: full-length protein has WT-like activity here. Adjust the fraction of full-length transcript to explore possible exon skipping."
};

// Illustrative organelles. The live signals change the cristae glow and arrow flow.
function organelleArt(nuclear) {
  const base = nuclear ? "blue" : "amber";
  const rim = nuclear ? "#65dce4" : "#ffab63";
  const outline = nuclear
    ? "M45 96C40 33 103 8 167 21C235 28 263 79 236 135C218 180 154 198 92 173Q41 153 45 96Z"
    : "M17 108C31 49 111 13 204 35Q282 53 280 113C277 163 223 183 175 153Q135 127 91 162C44 191 3 154 17 108Z";
  const repeat = (count, part) => Array.from({ length: count }, (_, i) => part(i)).join("");
  const body = nuclear ? `
    ${repeat(13, i => `<path d="M${42 + 13 * i} 10 q-4 39 14 57 t-5 46 t8 75"
      stroke="${i % 2 ? "#b19aec" : "#72c2f2"}" fill="none" stroke-opacity=".6" stroke-width="4" stroke-dasharray="2 3"/>`)}
    ${repeat(88, i => `<circle cx="${51 + (i * 73) % 191}" cy="${29 + (i * 31) % 140}" r="${2 + i % 5}" fill="#5a7bb8" opacity=".38"/>`)}
    <circle cx="123" cy="95" r="37" fill="#132754" stroke="#638bcf" stroke-width="3"/>
    ${repeat(38, i => `<circle cx="${123 + Math.cos(i * 2.4) * (i % 30)}" cy="${95 + Math.sin(i * 2.4) * (i % 30)}" r="${2 + i % 5}" fill="#937fea" opacity=".48"/>`)}
    <path d="${outline}" fill="none" stroke="#bef9ff" stroke-dasharray="4 14" stroke-width="16"/>` : `
    ${repeat(9, i => {
      const x = 34 + 27 * i, y = 47 + (4 - i) ** 2 * 2.7;
      const fold = `M${x} ${y} q16 9 13 38 t8 45 q11 7 10 -6 t-4 -42 q-4 -20 -3 -36`;
      return `<path d="${fold}" fill="#91383a" stroke="#ffbe73" stroke-linecap="round" stroke-width="4"/>`;
    })}
    <ellipse cx="162" cy="114" rx="32" ry="14" transform="rotate(-18 162 114)" fill="none" stroke="#ffe69b" stroke-width="3" stroke-dasharray="4 2"/>
    ${repeat(84, i => `<circle cx="${20 + (i * 37) % 262}" cy="${42 + (i * 23) % 115}" r="${1 + i % 3}" fill="#ffd685" opacity=".65"/>`)}`;
  return `<svg viewBox="0 0 300 200" aria-hidden="true">
    <defs><radialGradient id="${base}Glow"><stop stop-color="${nuclear ? "#254e82" : "#a74a3f"}"/>
      <stop offset=".82" stop-color="${nuclear ? "#172853" : "#61212e"}"/>
      <stop offset="1" stop-color="${rim}"/></radialGradient>
      <clipPath id="${base}Clip"><path d="${outline}"/></clipPath></defs>
    <path d="${outline}" fill="url(#${base}Glow)" stroke="${rim}" stroke-width="5"/>
    <g clip-path="url(#${base}Clip)">${body}</g>
    <path d="${outline}" transform="translate(8 6) scale(.945)" stroke="${rim}" stroke-width="2.5" fill="none"/>
  </svg>`;
}

class FeedbackView {
  constructor() {
    this.mode = "redox";
    document.querySelector("#nucleus .organelle-art").innerHTML = organelleArt(true);
    document.querySelector("#mitochondrion .organelle-art").innerHTML = organelleArt(false);
    for (const button of document.querySelectorAll("#loopProteins button")) {
      const image = document.createElement("img");
      image.alt = "";
      button.prepend(image);
    }
  }

  select(mode) {
    this.mode = mode;
    for (const b of document.querySelectorAll("#feedbackInspector [data-loop]")) {
      const active = b.dataset.loop === mode;
      b.setAttribute("aria-pressed", active);
      document.getElementById(b.dataset.loop + "Panel").hidden = !active;
    }
    document.querySelector(".loop-scroll").scrollTop = 0;
  }

  draw(sim, moving) {
    const { t, p, flux } = sim;
    const $ = id => document.getElementById(id);
    const pct = v => (v * 100).toFixed(1) + "%";
    const rate = v => v.toFixed(2) + " au/s";
    const rel = v => v.toFixed(2) + "\u00d7";
    const nqo = Striatum.nqoCapacity(t, p);
    const changed = this.variant !== p.variant;
    if (changed) {
      this.variant = p.variant;
      $("variantInfo").textContent = variantNotes[p.variant];
      $("spliceControl").hidden = p.variant !== "R139W";
      for (const b of document.querySelectorAll("[data-variant]")) {
        b.setAttribute("aria-pressed", b.dataset.variant === p.variant);
      }
      for (const b of document.querySelectorAll("#loopProteins button")) {
        const key = b.dataset.structure;
        b.querySelector("img").src = MolecularArt.thumbnail(key, key === "nqo1" ? nqoStructures[p.variant] : undefined).toDataURL();
      }
    }
    $("feedbackStage").classList.toggle("moving", moving);
    $("feedbackStage").style.setProperty("--support", Math.min(1, t.tfam).toFixed(3));
    $("feedbackStage").style.setProperty("--demand", Math.min(1, t.ampk + t.ros).toFixed(3));
    $("nrfMeter").textContent = t.nrf2.toFixed(2);
    $("atpMeter").textContent = pct(t.atp);
    $("nqoLabel").textContent = p.variant;
    $("nqoMeter").textContent = rel(nqo) + " capacity";
    $("thMeter").textContent = pct(t.ser40);
    $("vmatMeter").textContent = rate(flux.pack);
    const summary = {
      redox: `Quinones ${t.quinone.toFixed(2)} au \u00b7 ROS ${t.ros.toFixed(2)} \u00b7 NQO1 reduction ${rate(flux.reduce)}`,
      thLoop: `Outside DA ${t.da.toFixed(1)} nM \u00b7 D2 feedback ${t.feedback.toFixed(2)} \u00b7 TH synthesis ${rate(flux.synthesis)}`,
      energy: `AMPK ${t.ampk.toFixed(2)} \u00b7 PGC-1\u03b1 ${t.pgc.toFixed(2)} \u00b7 TFAM ${t.tfam.toFixed(2)}`
    };
    $("loopSummary").textContent = summary[this.mode];
    const rows = {
      redox: [["Active NQO1", rel(nqo)], ["Quinone formation", rate(flux.autoxidize)],
        ["Two-electron reduction", rate(flux.reduce)], ["Quinones", t.quinone.toFixed(2) + " au"],
        ["Reduced products", t.reduced.toFixed(2) + " au"]],
      thLoop: [["D2 autoreceptor drive", t.feedback.toFixed(3)], ["Terminal PKA", t.prePKA.toFixed(3)],
        ["TH Ser40 phosphorylation", pct(t.ser40)], ["TH not inhibited", pct(Striatum.thAvailable(t, p))],
        ["L-DOPA synthesis", rate(flux.synthesis)], ["Cytosolic DA", t.cyt.toFixed(1) + " au"]],
      energy: [["ROS", t.ros.toFixed(3)], ["AMPK", t.ampk.toFixed(3)], ["NRF2 response", t.nrf2.toFixed(3)],
        ["PGC-1\u03b1 drive", t.pgc.toFixed(3)], ["TFAM support", t.tfam.toFixed(3)],
        ["ATP availability", pct(t.atp)], ["Vesicle H+ gradient", pct(t.gradient)]]
    };
    $(this.mode === "thLoop" ? "thValues" : this.mode + "Values").innerHTML = rows[this.mode]
      .map(([label, value]) => `<div class="row"><span>${label}</span><b>${value}</b></div>`).join("");
  }

  comparison(sim) {
    const results = Striatum.compareVariants(sim);
    const peak = Math.max(...results.map(r => r.quinone), 0.001);
    const color = { WT: "cyan", P187S: "gold", R139W: "purple" };
    const pct = n => (100 * n).toFixed(1) + "%";
    return `<h3>Same starting pools &middot; 60 s of imposed tonic drive (${sim.p.tonic} Hz)</h3>
      <p>Only the NQO1 variant changes. No SNc membrane integration occurs in this isolated terminal assay. These copies use the current controls, including the R139W full-length fraction (${pct(sim.p.fullLength)}). The live neuron is unchanged.</p>
      <h3>Dopamine-derived quinones</h3>
      ${results.map(r => `<div class="comparison"><div class="row"><b class="${color[r.variant]}">${r.variant}</b>
        <span>${r.quinone.toFixed(2)} au</span></div><div class="bar"><i class="${color[r.variant]}" style="width:${100 * r.quinone / peak}%"></i></div></div>`).join("")}
      <table><thead><tr><th>Variant</th><th>NQO1</th><th>ROS</th><th>ATP</th><th>H+ gradient</th></tr></thead>
      <tbody>${results.map(r => `<tr><td>${r.variant}</td><td>${r.capacity.toFixed(2)}&times;</td>
        <td>${r.ros.toFixed(2)}</td><td>${pct(r.atp)}</td><td>${pct(r.gradient)}</td></tr>`).join("")}</tbody></table>
      <p>Relative model values after 60 s, not measured allele effects or a steady-state guarantee. NRF2 can change enzyme availability during the trial.</p>`;
  }
}
