"use strict";

// Local extracellular sample, not an anatomical reconstruction of the axon.
// Each 1 um^3 voxel stores uM in its extracellular fraction, including label.
function makeReleaseField() {
  const side = 9, plane = side * side, count = plane * side, middle = (count - 1) / 2;
  const molecules = 602.2 * count;
  const defaults = { mode: "spatial", sites: 76, probability: 0.06, quantum: 3000,
    distance: 1, tortuosity: 1.54, seed: 42 };
  const edges = [];
  for (let j = 0; j < count; j++) {
    if (j % side) edges.push(j, j - 1);
    if (j % plane >= side) edges.push(j, j - side);
    if (j >= plane) edges.push(j, j - plane);
  }
  const pairs = Uint16Array.from(edges);
  function random(f) {
    f.random = (Math.imul(f.random, 1664525) + 1013904223) >>> 0;
    return f.random / 4294967296;
  }

  function settings(options = {}) {
    const o = { ...defaults, ...options };
    const integer = (x, max) => Number.isInteger(x) && x >= 0 && x <= max;
    if (!["spatial", "quantal", "mean"].includes(o.mode) || !integer(o.sites, count) || !o.sites ||
        !integer(o.quantum, 20000) || !integer(o.seed, 0xffffffff) || !integer(o.distance, 4) ||
        !(o.probability >= 0 && o.probability <= 1) || !(o.tortuosity >= 1 && o.tortuosity <= 3))
      throw RangeError("Invalid release settings");
    return o;
  }
  function create(options, volume, concentration, arrivals = 0, bath = 0) {
    const o = settings(options);
    if (!(Number.isFinite(volume) && volume > 0)) throw RangeError("Invalid extracellular volume fraction");
    if (!(Number.isFinite(bath) && Number.isFinite(concentration) && bath >= 0 && concentration >= bath)) throw RangeError("Invalid background concentration");
    if (!(Number.isSafeInteger(arrivals) && arrivals >= 0)) throw RangeError("Invalid arrival counter");
    const f = { options: o, volume, previous: arrivals, random: o.seed, sites: [middle], time: 0,
      events: [], fusions: 0, last: 0, bath, local: concentration, center: concentration,
      da: new Float64Array(count).fill(concentration - bath), label: new Float64Array(count),
      work: new Float64Array(count), marked: new Float64Array(count) };
    // Fixed layout. Changing the fusion seed does not move any release site.
    const layout = { random: 879 };
    while (f.sites.length < o.sites) {
      const j = Math.floor(count * random(layout));
      if (!f.sites.includes(j)) f.sites.push(j);
    }
    return f;
  }

  function probability(o, fusion) {
    return Math.min(1, o.probability * fusion);
  }
  const size = (o, store) => Math.round(o.quantum * Math.min(1, store / 81));
  const expected = (o, store, fusion) => o.sites * probability(o, fusion) * size(o, store) / molecules;

  // U(B+x)-U(B) = x * slope. A matched external population maintains B;
  // charge the modeled projection only for its incremental uptake.
  const slope = (vmax, km, bath, excess) => vmax * km / ((km + bath) * (km + bath + excess));

  // Reflecting boundaries: each face contributes equal and opposite fluxes.
  // Explicit substeps keep 6 D* dt / dx^2 <= 1, including at lambda = 1.
  function diffuse(f) {
    const d = 0.763 / f.options.tortuosity ** 2;
    const steps = Math.max(4, Math.ceil(6 * d)), factor = d / steps;
    for (let step = 0; step < steps; step++) {
      const { da, label, work, marked } = f;
      work.set(da);
      marked.set(label);
      for (let k = 0; k < pairs.length; k += 2) {
        const i = pairs[k], j = pairs[k + 1];
        const q = factor * (da[i] - da[j]), tag = factor * (label[i] - label[j]);
        work[i] -= q; work[j] += q;
        marked[i] -= tag; marked[j] += tag;
      }
      f.da = work; f.work = da;
      f.label = marked; f.marked = label;
    }
  }

  function step(f, arrivals, fusion, store, labeled, sinks) {
    const o = f.options, spatial = o.mode === "spatial", share = f.volume / count;
    if (!(Number.isSafeInteger(arrivals) && arrivals >= f.previous)) throw RangeError("Invalid arrival counter");
    if (!(Number.isFinite(fusion) && fusion >= 0 && Number.isFinite(store) && store >= 0 && Number.isFinite(labeled) && labeled >= -1e-10 && labeled <= store + 1e-10)) throw RangeError("Invalid release inventory");
    if (!sinks || ![sinks.vmax,sinks.comt,sinks.loss].every(x => Number.isFinite(x) && x >= 0) || ![sinks.km,sinks.kCOMT].every(x => Number.isFinite(x) && x > 0)) throw RangeError("Invalid clearance rates");
    // Permit only floating-point roundoff at the passive-label bounds.
    labeled = Math.max(0, Math.min(store, labeled));
    const prob = probability(o, fusion), quantum = size(o, store);
    const ratio = store ? labeled / store : 0;
    f.time++;
    f.last = 0;
    let released = 0;
    for (; f.previous < arrivals; f.previous++) {
      const sites = [];
      for (let i = 0; i < o.sites; i++) {
        // Always draw, even for a blocked site, so paired trials share attempts.
        if (random(f) >= prob || !quantum || released + quantum > store * molecules) continue;
        sites.push(i);
        released += quantum;
        if (spatial) {
          const j = f.sites[i], c = quantum / (602.2 * f.volume);
          f.da[j] += c;
          f.label[j] += c * ratio;
        }
      }
      f.events.push({ ms: f.time, probability: prob, quantum, sites });
      f.last += sites.length;
    }
    f.fusions += f.last;
    if (spatial) diffuse(f);
    else {
      const c = released / (molecules * f.volume);
      f.da[0] += c;
      f.label[0] += c * ratio;
    }
    const result = { release: released / molecules, tagged: released * ratio / molecules,
      uptake: 0, taggedUptake: 0, methyl: 0, taggedMethyl: 0, loss: 0, taggedLoss: 0, remaining: 0, taggedRemaining: 0 };
    const volume = spatial ? share : f.volume;
    for (let i = 0; i < (spatial ? count : 1); i++) {
      const c = f.da[i], tag = f.label[i];
      const dat = slope(sinks.vmax, sinks.km, f.bath, c);
      const comt = slope(sinks.comt, sinks.kCOMT, f.bath, c);
      const total = dat + comt + sinks.loss;
      const dt = total ? -Math.expm1(-total * 0.001) / total : 0.001;
      const q = c * dt * volume, mark = tag * dt * volume;
      result.uptake += q * dat; result.taggedUptake += mark * dat;
      result.methyl += q * comt; result.taggedMethyl += mark * comt;
      result.loss += q * sinks.loss; result.taggedLoss += mark * sinks.loss;
      f.da[i] *= 1 - total * dt;
      f.label[i] *= 1 - total * dt;
      result.remaining += f.da[i] * volume;
      result.taggedRemaining += f.label[i] * volume;
    }
    const probe = spatial ? middle + o.distance : 0;
    f.center = f.bath + f.da[spatial ? middle : 0];
    f.local = f.bath + f.da[probe];
    f.localLabel = f.label[probe];
    return result;
  }
  function slice(f) {
    return Float32Array.from(f.da.subarray(4 * plane, 5 * plane), c => (f.bath + c) * 1000);
  }
  return { settings, create, defaults, expected, step, slice, slope, side, middle, molecules };
}

const ReleaseField = makeReleaseField();
if (typeof module !== "undefined") module.exports = ReleaseField;
