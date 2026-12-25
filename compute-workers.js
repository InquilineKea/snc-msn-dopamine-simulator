"use strict";

const ComputeWorkers = (() => {
  // file: pages cannot reliably import worker scripts. Bundle only the
  // application's local, closed-over factories. All input travels as data.
  function workerMain() {
    const batch = makeMolecularBatch(SpineDynamics);
    let trials;
    self.onmessage = ({ data: { id, kind, input } }) => {
      try {
        if (kind === "solve") {
          const result = batch.solve(input);
          self.postMessage({ id, result }, [result.buffer]);
        } else if (kind === "init") {
          CellTraces = input;
          ActiveChannels = makeActiveChannels();
          Nigra = makeNigra();
          Anatomy = makeAnatomy();
          Homeostasis = makeHomeostasis();
          CellSystems = makeCellSystems();
          SpinyCable = makeSpinyCable();
          Striatum = makeStriatum();
          trials = makeCellTrials();
          self.postMessage({ id, result: true });
        } else if (kind === "trial") {
          const task = trials.run(...input);
          let step;
          do {
            step = task.next();
            if (!step.done && step.value % 50 === 0) self.postMessage({ id, progress: step.value });
          } while (!step.done);
          self.postMessage({ id, result: step.value });
        }
      } catch (e) {
        self.postMessage({ id, error: e.message });
      }
    };
  }

  function open() {
    const count = Math.min(6, (navigator.hardwareConcurrency || 2) - 1);
    if (count < 2 || !window.Worker) throw Error("Multicore workers unavailable");
    const factories = [makeMolecularBatch, makeSpineDynamics, makeActiveChannels, makeNigra,
      makeAnatomy, makeHomeostasis, makeCellSystems, makeSpinyCable, makeStriatum, makeCellTrials];
    const url = URL.createObjectURL(new Blob([
      `"use strict"; let CellTraces, NigraTrace, ActiveChannels, Nigra, Anatomy, Homeostasis, CellSystems, SpinyCable, Striatum;
       ${factories.join("\n")}
       const SpineDynamics = makeSpineDynamics();
       (${workerMain})();`
    ], { type: "text/javascript" }));
    const workers = [], pending = new Map();
    let sequence = 0, closed = false, initialized = false;
    function close(reason = "Worker task stopped") {
      if (closed) return;
      closed = true;
      for (const worker of workers) worker.terminate();
      for (const job of pending.values()) job.reject(Error(reason));
      pending.clear();
      URL.revokeObjectURL(url);
    }
    try {
      for (let i = 0; i < count; i++) {
        const worker = new Worker(url);
        workers.push(worker);
        worker.onerror = event => { event.preventDefault(); close("Worker unavailable"); };
        worker.onmessageerror = () => close("Worker message failed");
        worker.onmessage = ({ data }) => {
          const job = pending.get(data.id);
          if (!job) return;
          if (data.progress) return job.progress?.(data.progress);
          pending.delete(data.id);
          if (data.error) job.reject(Error(data.error));
          else job.resolve(data.result);
        };
      }
    } catch (e) { close(); throw e; }
    function call(i, kind, input, progress) {
      if (closed) return Promise.reject(Error("Worker pool stopped"));
      return new Promise((resolve, reject) => {
        const id = ++sequence;
        const timer = setTimeout(() => close("Worker timeout"), kind === "trial" ? 180000 : 10000);
        pending.set(id, {
          resolve: result => { clearTimeout(timer); resolve(result); },
          reject: error => { clearTimeout(timer); reject(error); }, progress
        });
        workers[i].postMessage({ id, kind, input }, kind === "solve" ? [input.data.buffer] : []);
      });
    }
    async function run(job) {
      const start = performance.now(), stride = MolecularBatch.stride;
      const lanes = job.data.length / stride, used = Math.min(lanes, count);
      const result = new Float64Array(job.data.length);
      await Promise.all(workers.slice(0, used).map(async (_, i) => {
        const from = stride * Math.floor(i * lanes / used);
        const data = job.data.slice(from, stride * Math.floor((i + 1) * lanes / used));
        result.set(await call(i, "solve", { ...job, data }), from);
      }));
      return { result, ms: performance.now() - start };
    }
    async function initializeTrials() {
      if (initialized) return;
      await Promise.all(workers.map((_, i) => call(i, "init", CellTraces)));
      initialized = true;
    }
    const trial = (i, args, progress) => call(i % count, "trial", args, progress);
    return { close, run, count, initializeTrials, trial };
  }
  return { open };
})();
