"use strict";

// Rectangles are in original figure pixels. No synthetic cells or image filters.
const tissuePlates = {
  nigra: {
    disease: "pd", title: "Substantia nigra", subtitle: "Dopamine neurons",
    file: "PMC9516394.1-fnins-16-948523-g001.jpg", doi: "10.3389/fnins.2022.948523",
    credit: "Mazumder et al. (2022)", figure: "1B", scale: "50 \u00b5m bar in the original right column",
    labels: ["Control", "Parkinson's disease"], protein: "th",
    channels: [
      ["TH", [[25, 511, 228, 191], [261, 511, 227, 191]], "Tyrosine hydroxylase",
        "Arrows point to dopamine neurons. The authors found fewer TH-positive cells in Parkinson's substantia nigra. These are representative fields from different people, not a before-and-after sequence."],
      ["H&E", [[25, 710, 228, 191], [261, 710, 227, 191]], "Neuronal cell bodies",
        "Hematoxylin and eosin show the surrounding tissue and cell bodies. The arrows identify neurons, not specifically dopamine-producing cells."],
      ["GFAP", [[25, 909, 228, 190], [261, 909, 227, 190]], "Astrocytes around the neurons",
        "GFAP labels astrocytes, not neurons. The study found more evidence of reactive glia in Parkinson's substantia nigra. Compare this field with the TH stain."]
    ]
  },
  lewy: {
    disease: "pd", title: "Lewy body", subtitle: "Inside a dopamine neuron",
    file: "PMC8357756.1-401_2021_2329_Fig4_HTML.jpg", doi: "10.1007/s00401-021-02329-9",
    credit: "Moors et al. (2021)", figure: "4a", scale: "White bars: 5 \u00b5m",
    labels: ["Merged channels", "Phospho-\u03b1-synuclein"], protein: "syn",
    channels: [
      ["Ser129-p", [[548, 1, 126, 122], [417, 1, 125, 122]], "Phosphorylated alpha-synuclein",
        "These are two views of the same postmortem human neuron. The bright ring marks a phosphorylated form of alpha-synuclein at the edge of a Lewy body. The stain shows a distribution, not individual molecules."],
      ["Neurofilament", [[548, 1, 126, 122], [286, 1, 126, 122]], "Neurofilament", "The right panel isolates neurofilament immunoreactivity in the same cell. This structural protein lines the boundary of the inclusion.", "Neurofilament"],
      ["Beta-tubulin", [[548, 1, 126, 122], [154, 1, 126, 122]], "Beta-tubulin", "The right panel isolates beta-tubulin immunoreactivity. The cytoskeletal network surrounds the inclusion. The published image was acquired with STED microscopy and deconvolved.", "Beta-tubulin"]
    ]
  },
  hilus: {
    disease: "mtle", title: "Hippocampal hilus", subtitle: "Neuronal bodies & dendrites",
    file: "PMC3771259.1-BMRI2013-960126.002.jpg", doi: "10.1155/2013/960126",
    credit: "Kandratavicius et al. (2013)", figure: "2", license: "3.0", scale: "Scale bar: 50 \u00b5m",
    labels: ["Non-epileptic control", "Mesial temporal lobe epilepsy"],
    channels: [
      ["Hilus", [[20, 1487, 560, 418], [20, 998, 560, 418]], "MAP2 in the hilus",
        "The study describes enlarged hilar neurons and less MAP2 immunoreactivity in the epilepsy group. Compare the dendritic mesh in the control field. MAP2 marks neuronal cell bodies and dendrites; it is not a measure of firing."],
      ["Granule layer", [[20, 510, 560, 418], [20, 20, 560, 418]], "MAP2 in the granule cell layer",
        "In this layer the authors reported increased MAP2 immunoreactivity, the opposite of their hilar finding. The effect is region-specific. These images do not measure spine number."]
    ]
  },
  dentate: {
    disease: "mtle", title: "Dentate gyrus", subtitle: "Granule cell dispersion",
    file: "PMC7090224.1-fncel-14-00053-g0001.jpg", doi: "10.3389/fncel.2020.00053",
    credit: "Liu et al. (2020)", figure: "1", scale: "50 \u00b5m bar in panel A, right",
    labels: ["Epilepsy without sclerosis", "Epilepsy with sclerosis"],
    channels: [
      ["NeuN", [[476, 35, 159, 211], [291, 35, 159, 211]], "Neuronal nuclei",
        "Both people had mesial temporal lobe epilepsy. In the specimen with hippocampal sclerosis, granule cells are more widely dispersed. The comparison on the left is not a healthy brain."],
      ["MAP2", [[476, 250, 159, 210], [291, 250, 159, 210]], "Dendritic labeling",
        "MAP2 staining shows neuronal bodies and fibers extending toward the molecular layer. These fields were stained separately from the NeuN panels; they are not registered views of identical cells."],
      ["Calbindin", [[476, 463, 159, 210], [291, 463, 159, 210]], "Calcium-binding protein",
        "Calbindin staining varies across the granule cells. The authors describe positive labeling in many dispersed, elongated cells but not in the small basal cells."],
      ["ZnT3", [[476, 676, 159, 210], [291, 676, 159, 210]], "Zinc transporter 3",
        "ZnT3 highlights zinc-containing terminals. Intense labeling of the inner molecular layer in this specimen is consistent with mossy fiber sprouting."]
    ]
  }
};

class TissueViewer {
  constructor(openProtein, showPaper) {
    this.openProtein = openProtein;
    this.showPaper = showPaper;
    this.key = "nigra";
    this.channel = 0;
    const plate = document.getElementById("specimens");
    let drag;
    plate.onpointerdown = e => {
      if (this.zoom === 1) return;
      plate.setPointerCapture(e.pointerId);
      drag = [e.clientX - this.x, e.clientY - this.y];
    };
    plate.onpointermove = e => {
      if (!drag) return;
      this.x = e.clientX - drag[0];
      this.y = e.clientY - drag[1];
      this.position();
    };
    plate.onlostpointercapture = () => { drag = null; };
    document.getElementById("slideIn").onclick = () => this.magnify(this.zoom + 0.5);
    document.getElementById("slideOut").onclick = () => this.magnify(this.zoom - 0.5);
    document.getElementById("slideFit").onclick = () => this.magnify(1);
    document.querySelectorAll("[data-disease]").forEach(b => {
      b.onclick = () => this.select(b.dataset.disease === "pd" ? "nigra" : "hilus");
    });
    document.getElementById("paper").onclick = () => {
      const p = tissuePlates[this.key];
      this.showPaper(`${p.credit} \u00b7 Fig. ${p.figure}`, `<img class="paper-image" src="sources/${p.file}" alt="Full published figure for ${p.title}"><p>${this.credit(p, false)}</p>`);
    };
  }

  credit(p, cropped) {
    return `<a href="https://doi.org/${p.doi}" target="_blank" rel="noopener">${p.credit}, Fig. ${p.figure}</a>
      &middot; <a href="https://creativecommons.org/licenses/by/${p.license || "4.0"}/" target="_blank" rel="noopener">CC BY ${p.license || "4.0"}</a>
      &middot; ${cropped ? "Cropped panels" : "Original figure"}`;
  }

  select(key = this.key, channel = 0) {
    this.key = key;
    this.channel = channel;
    const p = tissuePlates[key];
    const pd = p.disease === "pd";
    const [filter, rects, heading, note, label] = p.channels[channel];
    const $ = id => document.getElementById(id);
    document.querySelectorAll("[data-disease]").forEach(b => b.setAttribute("aria-pressed", b.dataset.disease === p.disease));
    $("slideTitle").textContent = p.title;
    $("slideHeading").textContent = heading;
    $("slideNote").textContent = note;
    $("slideScale").textContent = p.scale;
    $("attribution").innerHTML = this.credit(p, true);
    $("slideCount").textContent = pd ? "Postmortem" : key === "hilus" ? "Autopsy / surgery" : "Surgical tissue";
    $("regionNote").textContent = pd
      ? "Nigral dopamine neurons supply dopamine to the striatum. They are not the medium spiny neurons that receive it. These images do not set the simulator's parameters."
      : (key === "hilus" ? "The control was collected after death; the epilepsy specimen came from surgery. " : "") +
        "These are hippocampal specimens, not striatal MSNs. They illustrate specific cases of mesial temporal lobe epilepsy. No seizure is simulated.";
    $("slidePicker").replaceChildren();
    for (const [id, item] of Object.entries(tissuePlates)) {
      if (item.disease !== p.disease) continue;
      const b = document.createElement("button");
      const [x, y, w, h] = item.channels[0][1][id === "lewy" ? 0 : 1];
      b.innerHTML = `<svg viewBox="${x} ${y} ${w} ${h}" preserveAspectRatio="xMidYMid slice" aria-hidden="true">
        <image href="sources/${item.file}"/></svg><span>${item.title}<small>${item.subtitle}</small></span>`;
      b.setAttribute("aria-pressed", id === key);
      b.onclick = () => this.inspect(id);
      $("slidePicker").append(b);
    }
    $("channels").replaceChildren();
    $("channelPanel").querySelector("h3").textContent = key === "hilus" ? "Region" : "Stain / channel";
    for (const [i, [name]] of p.channels.entries()) {
      const b = document.createElement("button");
      b.textContent = name;
      b.setAttribute("aria-pressed", name === filter);
      b.onclick = () => this.inspect(key, i);
      $("channels").append(b);
    }
    $("related").hidden = !p.protein;
    $("related").textContent = key === "lewy" ? "Inspect alpha-synuclein in 3D" : "Inspect TH in 3D";
    $("related").onclick = () => this.openProtein(p.protein);
    $("specimens").innerHTML = rects.map(([x, y, w, h], i) => {
      const title = i === 1 && label ? label : p.labels[i];
      return `<figure><figcaption>${title}</figcaption><div class="specimen-frame" style="--ratio:${w / h}">
        <svg viewBox="${x} ${y} ${w} ${h}" role="img" aria-label="${title}: ${heading}" style="aspect-ratio:${w}/${h}">
          <image href="sources/${p.file}"/>
        </svg></div></figure>`;
    }).join("");
    this.x = this.y = 0;
    this.magnify(1);
  }

  inspect(key, channel = 0) {
    this.select(key, channel);
    const stage = document.getElementById("tissueStage");
    if (stage.getBoundingClientRect().top < 0) stage.scrollIntoView({ block: "start" });
  }

  magnify(value) {
    this.zoom = Math.min(5, Math.max(1, value));
    document.getElementById("slideFit").textContent = `${this.zoom * 100}%`;
    document.getElementById("specimens").classList.toggle("magnified", this.zoom > 1);
    this.position();
  }

  position() {
    const pictures = document.querySelectorAll(".specimen-frame svg");
    if (!pictures.length) return;
    const limit = (n, size) => Math.sign(n) * Math.min(Math.abs(n), size * (this.zoom - 1) / 2);
    this.x = limit(this.x, pictures[0].clientWidth);
    this.y = limit(this.y, pictures[0].clientHeight);
    for (const el of pictures) el.style.transform = `translate(${this.x}px,${this.y}px) scale(${this.zoom})`;
  }
}
