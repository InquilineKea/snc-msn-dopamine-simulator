"use strict";

// A rolling record of parameter epochs, synchronized with the 1 ms sample ring.
// This is provenance for the retained observations, not a complete replay of state.
const RecordingProvenance = (() => {
  const own = (obj, key) => Object.prototype.hasOwnProperty.call(obj, key);
  const clone = value => JSON.parse(JSON.stringify(value));
  const plainSame = (a, b) => {
    if (!a || !b) return false;
    let count = 0;
    for (const key of Object.keys(a)) {
      count++;
      if (!own(b, key) || !Object.is(a[key], b[key])) return false;
    }
    return count === Object.keys(b).length;
  };
  function create(capacity) {
    if (!Number.isSafeInteger(capacity) || capacity <= 0) throw new RangeError("Recording capacity must be positive");
    const slots = new Array(capacity).fill(null);
    const epochs = new Map();
    let segment = 0, nextId = 1, current = null, lastTime = null, meta = {};
    function reset(info = {}) {
      segment++;
      nextId = 1;
      slots.fill(null);
      epochs.clear();
      current = null;
      lastTime = null;
      meta = clone(info);
    }
    function observe(time, parameters, context) {
      if (!Number.isSafeInteger(time) || time < 0 || (lastTime !== null && time !== lastTime + 1))
        throw new RangeError("Recording observations must be contiguous within a segment");
      // The model's parameter dictionary is flat (numbers, strings, booleans).
      // Snapshot only at a change; avoid copying the entire dictionary every ms.
      if (!current || !plainSame(parameters, current.parameters) || !plainSame(context, current.context)) {
        current = { id: nextId++, start_ms: time, end_ms: time, retained: 0, parameters: clone(parameters), context: clone(context) };
        epochs.set(current.id, current);
      }
      const slot = time % capacity, former = slots[slot];
      if (former !== null) {
        const old = epochs.get(former);
        old.retained--;
        if (!old.retained && old !== current) epochs.delete(former);
      }
      slots[slot] = current.id;
      current.retained++;
      current.end_ms = time;
      lastTime = time;
      return current.id;
    }
    function bundle(rows, parametersAtExport) {
      if (!Array.isArray(rows) || !rows.length) throw new RangeError("No recorded samples");
      const ranges = new Map();
      for (let i = 0; i < rows.length; i++) {
        const row = rows[i];
        if (!row || !Number.isSafeInteger(row.time_ms) || !epochs.has(row.parameter_epoch) ||
            (i > 0 && row.time_ms !== rows[i-1].time_ms + 1) ||
            slots[row.time_ms % capacity] !== row.parameter_epoch)
          throw new Error("Sample/parameter epoch mismatch");
        const range = ranges.get(row.parameter_epoch) || { first: row.time_ms, last: row.time_ms, count: 0 };
        range.last = row.time_ms;
        range.count++;
        ranges.set(row.parameter_epoch, range);
      }
      return {
        schema: "spike-to-spine-recording/v1",
        sample_interval_ms: 1,
        internal_voltage_step_ms: 0.1,
        ring_capacity_samples: capacity,
        segment,
        segment_initialization: clone(meta),
        retained_first_ms: rows[0].time_ms,
        retained_last_ms: rows[rows.length-1].time_ms,
        retained_samples: rows.length,
        parameter_epochs: [...ranges.entries()].map(([id,range]) => {
          const e=epochs.get(id);
          return { id, start_ms: e.start_ms, end_ms: e.end_ms, retained_first_ms: range.first,
            retained_last_ms: range.last, retained_samples: range.count,
            parameters: clone(e.parameters), context: clone(e.context) };
        }),
        parameters_at_export: clone(parametersAtExport),
        reproducibility_boundary: "Parameters and observation context are recorded at every retained sample via epoch IDs. Manual events and full internal state are not archived, so this is not a complete executable replay. The 0.1 ms capture is not in this 1 ms ring. Units and relative/illustrative quantities follow original model definitions.",
        samples: clone(rows)
      };
    }
    return {reset, observe, bundle, get segment(){return segment;}, get retainedEpochs(){return epochs.size;}};
  }
  function csvField(v) {
    if (v === null || v === undefined) return "";
    if (typeof v === "number") return Number.isFinite(v) ? String(v) : "";
    let s = typeof v === "object" ? JSON.stringify(v) : String(v);
    // Guard text cells against spreadsheet formula evaluation; numbers remain numeric.
    if (typeof v === "string" && /^[\t\r\n ]*[=+\-@]/.test(s)) s = "'" + s;
    return /[",\r\n]/.test(s) ? '"' + s.replace(/"/g,'""') + '"' : s;
  }
  function csv(rows) {
    if (!rows.length) return "";
    const keys = [...new Set(rows.flatMap(row => Object.keys(row)))];
    return [keys.map(csvField).join(","), ...rows.map(row => keys.map(k => csvField(row[k])).join(","))].join("\r\n") + "\r\n";
  }
  return {create, csv};
})();
if (typeof module !== "undefined") module.exports = RecordingProvenance;
