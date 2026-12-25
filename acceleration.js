"use strict";

const Acceleration = (() => {
  const batch = MolecularBatch;
  const state = {
    mode: "auto", live: "cpu", sweep: "cpu", suite: "cpu", workers: 0, adapter: "",
    times: {}, failures: {}, status: "Not timed yet", error: null, gpu: null, completed: 0, busy: false
  };
  let gpu, pool, ready, pending, epoch = 0, sample = 0;
  const pause = () => new Promise(resolve => setTimeout(resolve, 0));
  const median = times => times.sort((a, b) => a - b)[Math.floor(times.length / 2)];

  function select() {
    for (const kind of ["live", "sweep", "suite"]) {
      const choices = Object.keys(state.times).filter(key => !state.failures[key] && Number.isFinite(state.times[key][kind]));
      if (state.mode === "auto") {
        choices.sort((a, b) => state.times[a][kind] - state.times[b][kind]);
        state[kind] = choices[0] || "cpu";
      } else state[kind] = choices.includes(state.mode) ? state.mode : "cpu";
    }
  }

  function fail(key, message) {
    state.failures[key] = message;
    if (key === "gpu") {
      gpu?.close();
      gpu = null;
    } else {
      pool?.close();
      pool = null;
      state.workers = 0;
    }
    select();
  }

  function check(key, result, expected, offset = 0) {
    const error = batch.error(result, expected, offset);
    if (error > (key === "gpu" ? batch.tolerance : 0)) throw Error("Numerical check failed");
    return error;
  }
  async function execute(key, job) {
    if (key === "cpu") {
      const before = performance.now(), result = batch.solve(job);
      return { result, ms: performance.now() - before };
    }
    const backend = key === "gpu" ? gpu : pool;
    const response = await backend.run(job);
    if (key === "gpu" && gpu === backend) {
      const { groups, kernel, ms } = response;
      state.gpu = { groups, kernel, ms, steps: job.data.length / batch.stride * job.steps, at: performance.now() };
    }
    return response;
  }

  // Use real model updates for both sizes. Timings exclude the reference
  // comparison but include copies, dispatch, waiting and GPU readback.
  async function benchmark(generation) {
    state.busy = true;
    const sweep = batch.sweep(Striatum.defaults("D1", "circuit"));
    const circuit = Striatum.create(Striatum.defaults("D1", "circuit"));
    const initial = circuit.c.sites.filter(s => s.alive);
    const signals = { pka: 0.125, darpp: 0.5, pp1: 0.4 };
    const reward = signals.pka * 6;
    for (const s of initial) s.mol.caSum = (s.i % 23) / 3;
    const live = batch.live(circuit.c, circuit.p, reward, signals.pp1).job;
    const expected = {};
    for (const key of ["cpu", "workers", "gpu"]) {
      if (generation !== epoch) return;
      state.status = `Checking ${key === "cpu" ? "CPU reference" : key === "gpu" ? "WebGPU" : "multicore CPU"}...`;
      try {
        await pause();
        if (generation !== epoch) return;
        if (key === "gpu") {
          const adapter = await SpineGPU.open(reason => {
            if (generation === epoch) fail("gpu", reason);
          });
          if (generation !== epoch) { adapter.close(); return; }
          gpu = adapter;
          state.adapter = gpu.name;
        }
        if (key === "workers") {
          pool = ComputeWorkers.open();
          state.workers = pool.count;
        }
        const row = { error: 0 };
        for (const [kind, job] of Object.entries({ live, sweep })) {
          const times = [];
          for (let i = 0; i < 4; i++) {
            if (generation !== epoch) return;
            let result, ms;
            if (kind === "live") {
              batch.commit(initial, live.data);
              for (let j = 0; j < initial.length; j++) initial[j].mol.caSum = live.data[j * batch.stride + 25] * 10;
              const started = performance.now();
              if (key === "cpu") {
                SpineDynamics.update(circuit.c, circuit.p, signals, 0);
              } else {
                const packet = batch.live(circuit.c, circuit.p, reward, signals.pp1);
                const reply = await execute(key, packet.job);
                batch.validate(packet.job, reply.result);
                batch.commit(packet.sites, reply.result);
              }
              ms = performance.now() - started;
              result = batch.live(circuit.c, circuit.p, reward, signals.pp1).job.data;
            } else {
              ({ result, ms } = await execute(key, job));
            }
            batch.validate(job, result);
            if (key === "cpu" && !i) expected[kind] = result;
            row.error = Math.max(row.error, check(key, result, expected[kind]));
            if (i) times.push(ms);
            await pause();
          }
          row[kind] = median(times);
        }
        if (generation === epoch) state.times[key] = row;
      } catch (e) {
        if (generation !== epoch) return;
        if (key === "cpu") throw e;
        fail(key, e.message);
      }
    }
    if (generation !== epoch) return;
    select();
    state.status = "Verified against CPU reference";
  }

  function ensure() {
    if (state.mode === "cpu") return Promise.resolve();
    if (!ready) {
      const generation = epoch;
      ready = benchmark(generation).catch(e => {
        if (generation === epoch) state.status = `Reference check failed: ${e.message}`;
      }).finally(() => {
        if (generation === epoch) state.busy = false;
      });
    }
    return ready;
  }

  // An async boundary is a single transaction: no subsequent cable tick
  // runs before it commits. Interactions settle the original input on CPU.
  function finish(task, result, error) {
    if (pending !== task) return;
    clearTimeout(task.timer);
    pending = null;
    batch.commit(task.sites, result);
    state.error = error;
    state.completed++;
    task.record();
  }
  function flush() {
    if (pending) finish(pending, batch.solve(pending.job), 0);
  }
  function dispatch(c, p, reward, pp1) {
    const key = state.live;
    if (key === "cpu") return false;
    const { sites, job } = batch.live(c, p, reward, pp1);
    if (!sites.length) return false;
    const task = pending = { sites, job };
    function recover(e) {
      if (pending !== task) return;
      fail(key, e.message);
      flush();
    }
    task.timer = setTimeout(() => recover(Error("Compute timeout")), 2500);
    execute(key, job).then(({ result }) => {
      if (pending !== task) return;
      batch.validate(job, result);
      const i = sample++ % sites.length;
      const error = check(key, result, batch.solve(job, i, i + 1), i * batch.stride);
      finish(task, result, error);
    }).catch(recover);
    return true;
  }

  function mode(value) {
    flush();
    if (value === "cpu" && state.busy) reset();
    state.mode = value;
    state.error = null;
    select();
    return ensure();
  }
  function reset() {
    flush();
    epoch++;
    gpu?.close();
    pool?.close();
    gpu = pool = ready = null;
    Object.assign(state, { times: {}, failures: {}, adapter: "", workers: 0, gpu: null,
      error: null, completed: 0, status: "Not timed yet", busy: false });
    select();
  }

  async function sweep(job) {
    await ensure();
    const key = state.sweep;
    const start = performance.now();
    try {
      const { result, ms } = await execute(key, job);
      batch.validate(job, result);
      let error = 0;
      if (key !== "cpu") {
        const reference = key === "gpu" && pool ? await pool.run(job).then(r => r.result).catch(e => {
          fail("workers", e.message);
          return batch.solve(job);
        }) : batch.solve(job);
        error = check(key, result, reference);
      }
      return { result, ms, error, key, total: performance.now() - start };
    } catch (e) {
      if (key === "cpu") throw e;
      fail(key, e.message);
      return { ...await execute("cpu", job), key: "cpu", error: 0, total: performance.now() - start };
    }
  }

  // Full spatial experiments are independent double-precision JS jobs,
  // not a WGSL approximation. Verify a complete fast protocol before use.
  async function trialPool() {
    await ensure();
    if (!pool || state.mode === "cpu" || state.mode === "gpu") return null;
    const workers = pool;
    try {
      if (!state.times.workers.suite) {
        await workers.initializeTrials();
        const args = ["spine", "D1", 7];
        const task = CellTrials.run(...args);
        let step, single = 0;
        do {
          const start = performance.now();
          do { step = task.next(); } while (!step.done && performance.now() - start < 16);
          single += performance.now() - start;
          if (!step.done) await pause();
        } while (!step.done);
        const ref = CellTrials.csv([step.value]);
        await Promise.all(Array.from({ length: workers.count }, (_, i) => workers.trial(i, args)));
        const t = performance.now();
        const results = await Promise.all(Array.from({ length: workers.count }, (_, i) => workers.trial(i, args)));
        const elapsed = performance.now() - t;
        if (results.some(result => CellTrials.csv([result]) !== ref)) throw Error("Worker protocol mismatch");
        state.times.cpu.suite = single * workers.count;
        state.times.workers.suite = elapsed;
        select();
      }
      return state.suite === "workers" ? workers : null;
    } catch (e) {
      if (pool === workers) fail("workers", e.message);
      return null;
    }
  }
  function stopTrials(workers, reason) {
    if (pool !== workers) return;
    if (reason) return fail("workers", reason);
    workers.close();
    try {
      pool = ComputeWorkers.open();
      delete state.times.workers.suite;
      select();
    } catch (e) { fail("workers", e.message); }
  }

  return { state, ensure, dispatch, flush, mode, reset, sweep, trialPool, stopTrials,
    onCommit: record => { pending.record = record; },
    waiting: () => !!pending };
})();
