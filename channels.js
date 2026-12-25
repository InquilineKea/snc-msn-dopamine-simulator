"use strict";

// Effective channel families, not fitted single-channel kinetics. Tabulate
// Boltzmann steady states and exact 0.1 ms relaxation fractions once.
function makeActiveChannels() {
  const sig = z => 1 / (1 + Math.exp(-z));
  const rate = tau => 1 - Math.exp(-0.1 / tau);
  const table = Array.from({ length: 2601 }, (_, i) => {
    const v = i / 10 - 140;
    return {
      m: sig((v + 32) / 5.5), ais: sig((v + 38) / 5.5), h: sig(-(v + 52) / 5.8),
      hRate: rate(0.65 + 4.5 * sig(-(v + 42) / 6)),
      k: sig((v + 23) / 7.5), kRate: rate(1.25 + 3 * sig(-(v + 32) / 8)),
      a: sig((v + 43) / 8), b: sig(-(v + 72) / 6),
      bRate: rate(18 + 42 * sig(-(v + 50) / 8)),
      kir: sig(-(v + 72) / 5), q: sig((v + 38) / 9),
      l: sig((v + 38) / 6), t: sig((v + 52) / 5), u: sig(-(v + 75) / 5),
      hcn: sig(-(v + 82) / 7), bk: sig((v + 12) / 8)
    };
  });
  const lookup = v => table[Math.max(0, Math.min(2600, Math.round(1400 + 10 * v)))];
  function gates(v) {
    const f = lookup(v);
    return { m: f.m, h: f.h, k: f.k, a: f.a, b: f.b, q: f.q, l: f.l, t: f.t, u: f.u,
      hcn: f.hcn, gA: 0, gL: 0, gT: 0, gM: 0, gKir: 0, gBK: 0 };
  }

  function step(x, ais) {
    const y = x.gates, f = lookup(x.v);
    y.m += ((ais ? f.ais : f.m) - y.m) * 0.7135;
    y.h += (f.h - y.h) * f.hRate;
    y.k += (f.k - y.k) * f.kRate;
    y.a += (f.a - y.a) * 0.1175;
    y.b += (f.b - y.b) * f.bRate;
    y.l += (f.l - y.l) * 0.0645;
    return f;
  }

  // Striatal dendrites: lower NaV density distally, transient Kv4,
  // non-inactivating M, inward rectifier and separate L/T calcium gates.
  function dendrite(x, p, mod) {
    const y = x.gates, f = step(x, false), c = x.cap;
    y.t += (f.t - y.t) * 0.0952;
    y.u += (f.u - y.u) * 0.00399;
    y.q += (f.q - y.q) * 0.001998;
    y.gA = c * p.kv4 * 1.6 * y.a ** 3 * y.b;
    y.gM = c * p.kv7 * 0.046 * y.q;
    y.gKir = c * p.kir2 * 0.045 * f.kir;
    y.gBK = c * p.bk * 0.8 * f.bk * x.ca / (0.45 + x.ca);
    y.gL = c * p.cav13 * 0.017 * y.l ** 2 * (1 + 0.22 * mod);
    y.gT = c * p.cav3 * 0.055 * y.t ** 2 * y.u;
    x.gNa = p.nav * p.dendNa * c * 6 / (1 + x.um / 90) * y.m ** 3 * y.h;
    x.gK = p.kv * (c * 3 * y.k ** 4 + y.gA + y.gM + y.gBK) + y.gKir;
  }
  return { gates, step, dendrite };
}
const ActiveChannels = makeActiveChannels();
if (typeof module !== "undefined") module.exports = ActiveChannels;
