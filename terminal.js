"use strict";

// SVG geometry is schematic. Pool contents and moving particles use live model values.
class TerminalView {
  constructor(host, onSelect) {
    this.host = host;
    this.side = "loading";
    const button = (id, label, x, y, width, color) => `
      <g class="map-control" transform="translate(${x} ${y})" style="color:${color}"
         role="button" tabindex="0" data-target="${id}" aria-label="${label}">
        <rect width="${width}" height="32" rx="9"/>
        <text x="${width / 2}" y="21">${label}</text>
      </g>`;
    const protein = (x, y, angle, type, target) => `
      <g transform="translate(${x} ${y}) rotate(${angle})" fill="url(#${type})" class="map-protein" data-target="${target}">
        <path d="M-23-7 Q-31-26-16-27 Q-4-23 4-30 Q27-36 22-13 L9-4 -7-8Z"/>
        <path d="M-23 7 Q-31 26-16 27 Q-4 23 4 30 Q27 36 22 13 L9 4 -7 8Z"/>
        <path d="M-20-13 Q-10-20 7-14M-19 18 Q-9 13 8 17" fill="none" stroke="#ffffff5c" stroke-width="3"/>
      </g>`;
    const vesicle = (x, y, r) => {
      const n = Math.ceil(r * 0.85);
      let lipids = "";
      for (let i = 0; i < n; i++) {
        lipids += `<g transform="rotate(${360 * i / n}) translate(0 ${-r})">
          <path d="M0-5V5" stroke="#e89351" stroke-width="2.5"/><circle cy="-5" r="2.7" fill="#ffda8b"/>
          <circle cy="5" r="2.6" fill="#ffac55"/></g>`;
      }
      return `<g transform="translate(${x} ${y})">
        <circle r="${r + 9}" fill="url(#lumen)"/>
        <circle r="${r}" fill="none" stroke="#a35732" stroke-width="12"/>${lipids}</g>`;
    };
    host.innerHTML = `<svg viewBox="0 0 900 340" aria-label="Interactive cutaway of the dopamine terminal">
      <defs>
        <radialGradient id="lumen"><stop stop-color="#101923"/><stop offset=".7" stop-color="#38261e"/><stop offset="1" stop-color="#ae601f"/></radialGradient>
        <linearGradient id="membrane" x2="0" y2="1"><stop stop-color="#a1bde2"/><stop offset=".48" stop-color="#3d5776"/><stop offset="1" stop-color="#a1bde2"/></linearGradient>
        <linearGradient id="transporter"><stop stop-color="#b29bef"/><stop offset=".35" stop-color="#7954b0"/><stop offset=".8" stop-color="#cfadff"/><stop offset="1" stop-color="#8968d5"/></linearGradient>
        <linearGradient id="atpase"><stop stop-color="#34a6bb"/><stop offset=".3" stop-color="#89f6ee"/><stop offset="1" stop-color="#137882"/></linearGradient>
        <radialGradient id="daDot"><stop stop-color="#fffaaf"/><stop offset=".45" stop-color="#ffb451"/><stop offset="1" stop-color="#f4823688"/></radialGradient>
        <linearGradient id="outside" x2="0" y2="1"><stop stop-color="#142e42"/><stop offset="1" stop-color="#0c1723"/></linearGradient>
        <marker id="daArrow" markerWidth="6" markerHeight="6" refX="5" refY="3" orient="auto"><path d="M0 0L6 3 0 6Z" fill="#ffb45b"/></marker>
        <marker id="protonArrow" markerWidth="6" markerHeight="6" refX="5" refY="3" orient="auto"><path d="M0 0L6 3 0 6Z" fill="#67e2df"/></marker>
      </defs>
      <path d="M-80 267H980V410H-80Z" fill="url(#outside)"/>
      <rect x="-80" y="260" width="1060" height="14" rx="6" fill="url(#membrane)"/>
      <path d="M-80 260H980M-80 274H980" stroke="#c1d5f0" stroke-width="3" stroke-dasharray="2 5" stroke-linecap="round"/>
      <text x="86" y="31" class="region">CYTOSOL</text>
      <text x="349" y="330" class="region load-label">EXTRACELLULAR SPACE</text>
      <text x="694" y="330" class="region release-label">DOPAMINE RELEASE</text>
      ${vesicle(318, 134, 96)}
      ${vesicle(694, 184, 66)}
      <g id="contentDots"></g>
      <g fill="none" stroke-width="2" stroke="#ffb45b" stroke-opacity=".7" marker-end="url(#daArrow)">
        <path id="loadPath" d="M104 122Q156 103 212 125L246 131"/>
        <path id="refillPath" d="M421 135Q517 191 619 180" stroke-dasharray="5 6"/>
        <path id="leakPath" d="M288 212Q247 257 155 225" stroke-dasharray="4 6"/>
        <path id="releasePath" d="M694 237V300"/>
        <path id="returnPath" d="M658 300C466 307 95 325 95 281V157" stroke-dasharray="4 6"/>
      </g>
      <g stroke="#67e2df" stroke-width="2" fill="none" stroke-opacity=".8" marker-end="url(#protonArrow)">
        <path id="pumpPath" d="M414 21L364 88"/>
        <path id="exchangePath" d="M248 146Q178 146 141 176"/>
      </g>
      ${protein(222, 133, 0, "transporter", "vmat")}
      ${protein(379, 59, -51, "atpase", "pump")}
      ${protein(95, 267, -90, "transporter", "dat")}
      <g id="movingDots" pointer-events="none"></g>
      <g class="pool-title"><text x="318" y="122">Reserve</text><text x="694" y="171">Ready</text></g>
      <g class="pool-value"><text id="diagramReserve" x="318" y="155"></text><text id="diagramReady" x="694" y="201"></text></g>
      <text x="155" y="104" class="da-text">1 DA in</text>
      <text x="175" y="192" class="proton-text">2 H+ out</text>
      <text x="460" y="81" class="proton-text load-label" id="diagramGradient"></text>
      <text x="460" y="101" class="note load-label">H+ gradient</text>
      <text x="65" y="319" class="note">Reuptake</text>
      <text x="548" y="201" class="note release-label">Transfer to ready pool</text>
      ${button("vmat", "VMAT2", 130, 53, 84, "#c6a6ff")}
      ${button("pump", "V-ATPase", 407, 28, 99, "#65e2df")}
      ${button("refill", "Replenish", 494, 111, 105, "#ffbc70")}
      ${button("leak", "Leak", 164, 201, 65, "#ffbc70")}
      ${button("dat", "DAT", 11, 230, 58, "#c6a6ff")}
      ${button("burst", "DA burst", 781, 207, 100, "#ffbc70")}
    </svg>`;
    this.svg = host.querySelector("svg");
    for (const control of host.querySelectorAll("[data-target]")) {
      control.onclick = () => onSelect(control.dataset.target);
      control.onkeydown = e => {
        if (["Enter", " "].includes(e.key)) {
          e.preventDefault();
          control.onclick();
        }
      };
    }
    const dot = (group, proton, r) => {
      const el = document.createElementNS("http://www.w3.org/2000/svg", "circle");
      el.setAttribute("r", r);
      el.setAttribute("fill", proton ? "#64eae5" : "url(#daDot)");
      host.querySelector("#" + group).append(el);
      return el;
    };
    const cloud = (size, position, proton = false) => Array.from({ length: size }, (_, i) => {
      const el = dot("contentDots", proton, proton ? 2.4 : 3 + i % 3 * 0.7);
      const [x, y] = position(i);
      el.setAttribute("cx", x);
      el.setAttribute("cy", y);
      return el;
    });
    const ring = (x, y, radius, depth) => i => {
      const r = radius - (i * 13.7 % depth);
      return [x + r * Math.cos(i * 2.4), y + r * Math.sin(i * 2.4)];
    };
    this.clouds = {
      reserve: cloud(88, ring(318, 134, 82, 33)),
      ready: cloud(40, ring(694, 184, 53, 14)),
      gradient: cloud(32, ring(318, 134, 85, 11), true),
      cyt: cloud(55, i => [30 + i * 29 % 80, 46 + i * 47 % 165]),
      da: cloud(54, i => [598 + i * 73 % 233, 282 + i * 13 % 31])
    };
    const stream = (name, key, normal, n, proton = false) => {
      const path = host.querySelector(`#${name}Path`);
      const length = path.getTotalLength();
      const dots = Array.from({ length: n }, (_, i) => {
        const fraction = (i + 0.5) / n;
        return { el: dot("movingDots", proton, proton ? 3.5 : 5), fraction };
      });
      return { path, key, normal, length, dots, phase: 0 };
    };
    this.streams = [
      stream("load", "pack", 134.4, 3), stream("exchange", "pack", 134.4, 6, true),
      stream("pump", "pump", 0.12, 4, true), stream("refill", "refill", 122.4, 4),
      stream("leak", "leak", 14.4, 2), stream("release", "release", 120, 3),
      stream("return", "uptake", 100, 9)
    ];
  }

  draw(sim) {
    const small = getComputedStyle(document.getElementById("mapSwitch")).display !== "none";
    const box = small ? (this.side === "loading" ? "0 0 515 340" : "430 0 470 340") : "0 0 900 340";
    if (this.svg.getAttribute("viewBox") !== box) {
      this.svg.setAttribute("viewBox", box);
      this.host.dataset.slice = small ? this.side : "both";
      for (const el of this.host.querySelectorAll(".map-control")) {
        const right = ["refill", "burst"].includes(el.dataset.target);
        el.style.display = !small || right === (this.side === "release") ? "" : "none";
      }
    }
    const dt = Math.max(0, Math.min(150, sim.time - (this.last ?? sim.time)));
    this.last = sim.time;
    const { t, flux } = sim;
    const levels = { ...Striatum.filling(t), gradient: t.gradient,
      cyt: t.cyt / (t.cyt + 450), da: t.da / (t.da + 65) };
    for (const [key, dots] of Object.entries(this.clouds)) {
      const number = Math.round(levels[key] * dots.length);
      if (dots.visible === number) continue;
      dots.visible = number;
      dots.forEach((el, i) => { el.style.display = i < number ? "" : "none"; });
    }
    for (const s of this.streams) {
      const rate = flux[s.key] / s.normal;
      const speed = Math.min(3.5, Math.sqrt(rate));
      s.phase = (s.phase + dt * 95 * speed / s.length) % 1;
      s.path.style.opacity = rate < 0.001 ? 0.15 : 1;
      for (const d of s.dots) {
        const pos = s.path.getPointAtLength(((s.phase + d.fraction) % 1) * s.length);
        d.el.setAttribute("cx", pos.x);
        d.el.setAttribute("cy", pos.y);
        d.el.style.opacity = Math.min(1, rate * 2);
      }
    }
    const pct = v => `${(v * 100).toFixed(1)}%`;
    document.getElementById("diagramReserve").textContent = pct(levels.reserve);
    document.getElementById("diagramReady").textContent = pct(levels.ready);
    document.getElementById("diagramGradient").textContent = pct(t.gradient);
  }
}
