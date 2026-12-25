"use strict";

// One invocation owns an entire receptor/actin trajectory. The 160-step
// sweep stays on the device until all endpoints are ready.
const SpineGPU = (() => {
  const batch = MolecularBatch;
  const shader = `
struct Pool { recycling:f32, surface:f32, psd:f32, total:f32 }
struct Site {
  ${batch.fields.map(name => `${name}:f32`).join(", ")},
  a12:Pool, a23:Pool, nmda:Pool,
  ca:f32, atp:f32, glua1:f32, scaffold:f32, arc:f32, psd95:f32, exocytosis:f32
}
struct Config {
  ${batch.params.map(name => `${name}:f32`).join(", ")},
  reward:f32, pp1:f32, steps:f32
}
@group(0) @binding(0) var<storage, read_write> sites:array<Site>;
@group(0) @binding(1) var<storage, read> p:Config;

fn transfer(r:Pool, insertion:f32, capture:f32, releaseRate:f32, removal:f32, speed:f32) -> Pool {
  let exo = r.recycling * saturate(0.012 * insertion * speed);
  let unbind = r.psd * saturate(0.015 * releaseRate * speed);
  let scale = r.surface / max(1.0, speed * (0.03 * capture + 0.024 * removal));
  let docking = scale * 0.03 * capture * speed;
  let endo = scale * 0.024 * removal * speed;
  return Pool(r.recycling + (endo - exo), r.surface + (exo + unbind - docking - endo),
              r.psd + (docking - unbind), r.total);
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id:vec3u) {
  if (id.x >= arrayLength(&sites)) { return; }
  var z = sites[id.x];
  for (var k = 0u; k < u32(p.steps); k++) {
    let ca = select(0.0, z.ca, k < 20u);
    let reward = select(0.0, p.reward, p.steps == 1.0 || (k >= 40u && k < 80u));
    let caM = ca * ca / (0.04 + ca * ca);
    z.calcineurin += 0.08 * (p.calcineurin * ca / (0.06 + ca) - z.calcineurin);
    z.pp1 += 0.05 * (p.pp1 * (1.0 + z.calcineurin) - z.pp1);
    let autophos = 0.014 * z.camk * z.camk;
    z.camk = saturate(z.camk + p.camk * (0.12 * caM + autophos) * (1.0 - z.camk) - 0.032 * z.pp1 * z.camk);
    z.tag += 0.035 * (z.camk - z.tag);
    z.s845 += 0.07 * (reward * (1.0 - z.s845) - z.pp1 * z.s845);
    let paired = z.tag * z.s845;
    z.trkb += 0.035 * (saturate(p.bdnf * (caM + 1.8 * paired)) - z.trkb);
    z.mtor += 0.021 * (z.trkb * z.atp * p.translation - z.mtor);
    z.rac += 0.065 * (saturate(3.0 * paired + 0.12 * z.camk) - z.rac);
    z.cdc42 += 0.025 * (saturate(z.rac + z.mtor * paired) - z.cdc42);
    z.rho += 0.045 * (saturate(z.calcineurin * (1.0 - z.camk) + p.injury) - z.rho);
    z.cofilin += 0.06 * (saturate(0.5 + 0.5 * z.rho - 0.5 * z.rac) - z.cofilin);
    let grow = z.atp * (z.rac + z.cdc42) * (0.2 + z.mtor) * (1.0 - 0.7 * p.age);
    let cut = (0.3 + z.cofilin) * (z.rho + 0.25 * p.age);
    z.actin = saturate(z.actin + 0.036 * (p.polymerize * grow * (1.0 - z.actin) -
      p.sever * cut * z.actin) + 0.002 * (0.5 - z.actin));
    z.slots += 0.035 * (min(2.0, z.psd95 * z.scaffold * (0.5 + z.actin)) - z.slots);
    let initial = 0.4 * (z.a12.total + z.a23.total);
    let slots = max(0.0, 2.0 * z.slots - (z.a12.psd + z.a23.psd) / initial);
    let insertion = z.exocytosis * p.trafficking * z.atp;
    let endo = p.endocytosis * z.arc * (1.0 + z.calcineurin);
    let loss = 1.0 + 1.4 * z.calcineurin + 2.0 * max(0.0, 1.0 - z.slots);
    z.a12 = transfer(z.a12, insertion * z.glua1 * (1.0 + 5.0 * z.s845),
      slots * (1.0 + 5.0 * paired + z.camk), loss / (1.0 + paired), endo, 1.0);
    z.a23 = transfer(z.a23, insertion, slots * (1.0 + z.cdc42), loss, endo, 0.55);
    z.nmda = transfer(z.nmda, insertion, z.slots, 1.0 + z.calcineurin, p.endocytosis, 0.3);
  }
  sites[id.x] = z;
}`;

  async function open(onLoss) {
    const adapter = await navigator.gpu?.requestAdapter({ powerPreference: "high-performance" });
    if (!adapter || adapter.info?.isFallbackAdapter || adapter.isFallbackAdapter) throw Error("No WebGPU hardware adapter");
    const timer = adapter.features.has("timestamp-query");
    const device = await adapter.requestDevice({ requiredFeatures: timer ? ["timestamp-query"] : [] });
    device.lost.then(info => {
      if (info.reason !== "destroyed") onLoss("GPU device lost");
    });
    device.addEventListener("uncapturederror", event => {
      event.preventDefault();
      onLoss(event.error.message);
    });
    let pipeline;
    try {
      const module = device.createShaderModule({ code: shader });
      pipeline = await device.createComputePipelineAsync({ layout: "auto", compute: { module } });
    } catch (e) {
      device.destroy();
      throw e;
    }

    async function run(job) {
      const started = performance.now();
      const usage = GPUBufferUsage;
      const data = Float32Array.from(job.data);
      const config = new Float32Array([...batch.params.map(key => job.p[key]), job.reward, job.pp1, job.steps]);
      const size = data.byteLength, groups = Math.ceil(data.length / batch.stride / 64);
      const buffers = [];
      function buffer(bytes, flags) {
        const b = device.createBuffer({ size: bytes, usage: flags });
        buffers.push(b);
        return b;
      }
      const query = timer && device.createQuerySet({ type: "timestamp", count: 2 });
      try {
        const state = buffer(size, usage.STORAGE | usage.COPY_DST | usage.COPY_SRC);
        const params = buffer(config.byteLength, usage.STORAGE | usage.COPY_DST);
        const read = buffer(size + (timer ? 16 : 0), usage.COPY_DST | usage.MAP_READ);
        device.queue.writeBuffer(state, 0, data);
        device.queue.writeBuffer(params, 0, config);
        const group = device.createBindGroup({ layout: pipeline.getBindGroupLayout(0),
          entries: [state, params].map((buffer, binding) => ({ binding, resource: { buffer } })) });
        const encoder = device.createCommandEncoder();
        const pass = encoder.beginComputePass(timer ? { timestampWrites: {
          querySet: query, beginningOfPassWriteIndex: 0, endOfPassWriteIndex: 1
        } } : {});
        pass.setPipeline(pipeline);
        pass.setBindGroup(0, group);
        pass.dispatchWorkgroups(groups);
        pass.end();
        encoder.copyBufferToBuffer(state, 0, read, 0, size);
        if (timer) {
          const times = buffer(16, usage.QUERY_RESOLVE | usage.COPY_SRC);
          encoder.resolveQuerySet(query, 0, 2, times, 0);
          encoder.copyBufferToBuffer(times, 0, read, size, 16);
        }
        device.queue.submit([encoder.finish()]);
        await read.mapAsync(GPUMapMode.READ);
        const bytes = read.getMappedRange();
        const result = new Float32Array(bytes, 0, data.length).slice();
        const times = timer && new BigUint64Array(bytes, size, 2);
        const kernel = timer && times[1] >= times[0] ? Number(times[1] - times[0]) / 1e6 : null;
        read.unmap();
        return { result, groups, kernel, ms: performance.now() - started };
      } finally {
        for (const b of buffers) b.destroy();
        if (timer) query.destroy();
      }
    }
    return { run, close: () => device.destroy(),
      name: [adapter.info?.vendor, adapter.info?.architecture].filter(Boolean).join(" ") || "WebGPU adapter" };
  }
  return { open };
})();
