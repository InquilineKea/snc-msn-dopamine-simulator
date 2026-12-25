"use strict";

// Common host/worker layout. The first 13 fields and the mobile pools
// evolve. Inputs and fixed pool totals are never replaced on the live cell.
function makeMolecularBatch(spines) {
  const fields = ["camk", "calcineurin", "pp1", "tag", "s845", "trkb", "mtor", "rac", "cdc42", "rho",
    "cofilin", "actin", "slots"];
  const pools = ["a12", "a23", "nmda"];
  const params = ["calcineurin", "camk", "bdnf", "translation", "injury", "age", "polymerize", "sever",
    "trafficking", "endocytosis"];
  const stride = 32;
  const side = 33;
  const tolerance = 5e-5;

  function pack(data, i, z) {
    for (const key of fields) data[i++] = z[key];
    for (const key of pools) {
      const r = z[key];
      data[i++] = r.recycling;
      data[i++] = r.surface;
      data[i++] = r.psd;
      data[i++] = r.total;
    }
  }
  function unpack(data, i, z, totals) {
    for (const key of fields) z[key] = data[i++];
    for (const key of pools) {
      const r = z[key];
      r.recycling = data[i++];
      r.surface = data[i++];
      r.psd = data[i++];
      if (totals) r.total = data[i];
      i++;
    }
  }
  function live(c, p, reward, pp1) {
    const sites = c.sites.filter(s => s.alive);
    const data = new Float64Array(sites.length * stride);
    for (let j = 0; j < sites.length; j++) {
      const s = sites[j], x = c.nodes[s.node], i = j * stride;
      pack(data, i, s.mol);
      data[i + 25] = s.mol.caSum / 10;
      data[i + 26] = x.atp;
      data[i + 27] = x.localProtein[0];
      data[i + 28] = x.localProtein[1];
      data[i + 29] = x.localProtein[2];
      data[i + 30] = p.psd95;
      data[i + 31] = p.exocytosis;
    }
    return { sites, job: { data, p: { ...p }, reward, pp1, steps: 1 } };
  }
  function commit(sites, result) {
    for (let j = 0; j < sites.length; j++) {
      unpack(result, j * stride, sites[j].mol, false);
      spines.apply(sites[j]);
    }
  }

  // A controlled, isolated-contact experiment. The same initial state is
  // copied to each lane. Axes are absolute multipliers from zero to two.
  function sweep(p, site, x) {
    if (!site?.mol) {
      site = { head: 0.55, width: 0.15, resistance: 70 };
      spines.initialize(site);
      x = { atp: 1, localProtein: [1, 1, 1] };
    }
    const data = new Float64Array(side * side * stride);
    for (let j = 0; j < side * side; j++) {
      const i = j * stride;
      pack(data, i, site.mol);
      data.set([0.8, x.atp, ...x.localProtein.slice(0, 3), 2 * (j % side) / (side - 1),
        2 * Math.floor(j / side) / (side - 1)], i + 25);
    }
    return { data, p: { ...p }, reward: 0.9, pp1: 0.4, steps: 160 };
  }

  function solve(job, start = 0, end = job.data.length / stride) {
    const { data, reward, pp1, steps } = job;
    const output = data.slice(start * stride, end * stride);
    const p = { ...job.p }, z = { a12: {}, a23: {}, nmda: {} };
    for (let i = 0; i < output.length; i += stride) {
      unpack(output, i, z, true);
      p.psd95 = output[i + 30];
      p.exocytosis = output[i + 31];
      for (let k = 0; k < steps; k++) {
        const pulse = steps === 1 || k < 20, cue = steps === 1 || (k >= 40 && k < 80);
        spines.step(z, p, pulse ? output[i + 25] : 0, cue ? reward : 0, pp1,
          output[i + 26], output[i + 27], output[i + 28], output[i + 29]);
      }
      pack(output, i, z);
    }
    return output;
  }

  function error(actual, expected, offset = 0) {
    if (!expected.length || actual.length < offset + expected.length) return Infinity;
    let max = 0;
    for (let i = 0; i < expected.length; i++) {
      const e = Math.abs(actual[offset + i] - expected[i]) / Math.max(1, Math.abs(expected[i]));
      if (!Number.isFinite(e)) return Infinity;
      max = Math.max(max, e);
    }
    return max;
  }

  function validate(job, result) {
    if (result.length !== job.data.length) throw Error("Incomplete molecular result");
    for (let i = 0; i < result.length; i += stride) {
      for (let k = i; k < i + 25; k++) {
        if (!Number.isFinite(result[k]) || result[k] < -1e-6) throw Error("Invalid molecular state");
      }
      for (let k = i + 13; k < i + 25; k += 4) {
        const total = job.data[k + 3];
        if (Math.abs(result[k] + result[k + 1] + result[k + 2] - total) > total * tolerance)
          throw Error("Receptor balance outside tolerance");
      }
    }
  }
  const gain = (data, i) => 100 * (data[i + 15] + data[i + 19]) / (0.4 * (data[i + 16] + data[i + 20]));
  return { fields, params, side, stride, tolerance, live, commit, sweep, solve, error, validate, gain };
}

const MolecularBatch = makeMolecularBatch(typeof module === "undefined" ? SpineDynamics : require("./spine-dynamics.js"));
if (typeof module !== "undefined") module.exports = MolecularBatch;
