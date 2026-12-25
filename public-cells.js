"use strict";
function makeCells() {
  let seed = 14291;
  const rand = () => (seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 4294967296;
  const noise = () => 2 * rand() - 1;
  const circle = 2 * Math.PI;

  function path(origin, angle, tilt, length, width, taper = 0.82) {
    const result = [[...origin.slice(0, 3), width]];
    const n = Math.ceil(length / 5), step = length / n;
    for (let j = 1; j <= n; j++) {
      const [x, y, z] = result[j - 1];
      angle += 0.14 * noise();
      tilt = Math.max(-0.95, Math.min(0.95, tilt + 0.09 * noise()));
      const span = step * Math.cos(tilt);
      result.push([x + span * Math.cos(angle), y + span * Math.sin(angle), z + step * Math.sin(tilt),
        width * (1 - (1 - taper) * j / n)]);
    }
    return result;
  }

  function receiver(cortical) {
    const rows = [[1, 1, 0, 0, 0, cortical ? 10 : 8, -1]];
    function tree(parent, kind, angle, tilt, depth, width) {
      const start = rows[parent - 1].slice(2, 5);
      const points = path(start, angle, tilt, (cortical ? 43 : 37) + 9 * noise(), width);
      for (const [x, y, z, d] of points.slice(1)) {
        rows.push([rows.length + 1, kind, x, y, z, d / 2, parent]);
        parent = rows.length;
      }
      if (!depth) return;
      for (const sign of [-1, 1]) {
        tree(parent, kind, angle + sign * (0.25 + 0.22 * rand()), tilt * 0.6 + 0.45 * noise(),
          depth - 1, width * 0.77);
      }
    }
    for (let j = 0; j < (cortical ? 6 : 8); j++) {
      const angle = cortical ? -3.31 + 0.69 * j : circle * j / 8;
      tree(1, 3, angle + 0.13 * noise(), 0.58 * noise(), 3, 1.85 + 0.2 * noise());
    }
    if (cortical) {
      let trunk = 1;
      for (let j = 0; j < 8; j++) {
        const origin = rows[trunk - 1].slice(2, 5);
        for (const [x, y, z, d] of path(origin, Math.PI / 2, 0, 36, 3.7 - 0.25 * j).slice(1)) {
          rows.push([rows.length + 1, 4, x, y, z, d / 2, trunk]);
          trunk = rows.length;
        }
        tree(trunk, 4, (j % 2 ? 0.3 : 2.84) + 0.15 * noise(), 0.48 * noise(), 2, 1.45);
      }
      tree(trunk, 4, Math.PI / 2, 0.15, 4, 1.85);
    }
    return rows;
  }

  const l3 = receiver(true), spines = [];
  for (const [id, , x, y, z] of l3.slice(1)) {
    const count = 1 + Math.floor(3 * rand());
    for (let k = 0; k < count; k++) {
      const type = k === 0 ? 1 : rand() < 0.7 ? 0 : 2;
      const head = [0.42, 0.59, 0.3][type] * (1 + 0.25 * noise());
      const neck = [0.34, 0.15, 0.1][type] * (1 + 0.18 * noise());
      const span = head / 2 + [0.15, 0.8, 1.1][type] * (1 + 0.4 * noise());
      const a = circle * rand(), h = noise(), r = span * Math.sqrt(1 - h * h);
      spines.push([spines.length + 1, id, type, x + r * Math.cos(a), y + r * Math.sin(a),
        z + span * h, head, neck, x, y, z]);
    }
  }
  const cells = { synthetic: true, msn: receiver(false), l3, spines, rest: -65, threshold: -45, spikes: [] };

  const paths = [[[0, -12, 0, 23], [0, 0, 0, 26], [0, 12, 0, 23]]], parents = [-1];
  function branch(parent, angle, tilt, length, width, taper) {
    const origin = parent ? paths[parent].at(-1) : [0, 0, 0];
    parents.push(parent);
    return paths.push(path(origin, angle, tilt, length, width, taper)) - 1;
  }
  for (let j = 0; j < 7; j++) {
    const a = j * circle / 7 + 0.22 * noise();
    const primary = branch(0, a, 0.6 * noise(), 51 + 13 * noise(), 2.45);
    for (const sign of [-1, 1]) {
      const b = a + sign * 0.32;
      const secondary = branch(primary, b, 0.55 * noise(), 78 + 23 * noise(), 1.52);
      for (const fork of [-1, 1]) branch(secondary, b + fork * 0.27, 0.5 * noise(), 115 + 35 * noise(), 1);
    }
  }
  // The AIS arises from an axon-bearing dendrite. It and the terminal
  // axon are the final two paths, as required by the SNc solver.
  for (let j = 0; j < 7; j++) branch(2 + 7 * j, j * circle / 7 - 0.8, 0.4, 76, 1);
  const stem = branch(0, -2.3, -0.1, 37, 2.2);
  const ais = branch(stem, -2.55, -0.05, 31, 1.5);
  branch(ais, -2.9, 0, 315, 0.9, 1);
  return { cells, nigra: { paths, parents } };
}
const { cells: CellTraces, nigra: NigraTrace } = makeCells();
