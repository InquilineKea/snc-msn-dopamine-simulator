"use strict";
const RunCompare = (() => {
  const numeric = x => typeof x === "number" && Number.isFinite(x);
  const integer = Number.isSafeInteger;
  const fail = msg => { throw new Error(msg); };
  const plain = x => x && typeof x === "object" && !Array.isArray(x);
  function validate(run) {
    if (!plain(run) || run.schema !== "spike-to-spine-recording/v1" || run.sample_interval_ms !== 1)
      fail("Expected Spike to Spine Run JSON v1 with 1 ms samples.");
    if (!Array.isArray(run.samples) || !run.samples.length || run.samples.length > 10000 ||
        !Array.isArray(run.parameter_epochs) || !run.parameter_epochs.length || run.parameter_epochs.length > run.samples.length ||
        run.retained_samples !== run.samples.length) fail("Invalid sample or epoch count.");
    const epochs = new Map();
    for (const e of run.parameter_epochs) {
      if (!plain(e) || !integer(e.id) || epochs.has(e.id) || !plain(e.parameters) || !plain(e.context) ||
          !integer(e.start_ms) || !integer(e.end_ms) || !integer(e.retained_first_ms) || !integer(e.retained_last_ms) ||
          !integer(e.retained_samples) || e.retained_samples < 1 || e.start_ms > e.retained_first_ms ||
          e.end_ms < e.retained_last_ms || e.retained_last_ms - e.retained_first_ms + 1 !== e.retained_samples)
        fail("Malformed parameter epoch.");
      epochs.set(e.id, { ...e, rows:[] });
    }
    let first = run.samples[0]?.time_ms;
    if (!integer(first) || first < 0 || first !== run.retained_first_ms || first + run.samples.length - 1 !== run.retained_last_ms)
      fail("Invalid retained time range.");
    for (let i=0;i<run.samples.length;i++) {
      const r = run.samples[i], e = epochs.get(r?.parameter_epoch);
      if (!plain(r) || r.time_ms !== first+i || !e || r.time_ms < e.retained_first_ms || r.time_ms > e.retained_last_ms)
        fail("Inconsistent sample time or parameter epoch.");
      e.rows.push(r);
    }
    for (const e of epochs.values()) {
      if (e.rows.length !== e.retained_samples || e.rows[0].time_ms !== e.retained_first_ms ||
          e.rows.at(-1).time_ms !== e.retained_last_ms) fail("Epoch range disagrees with samples.");
    }
    const natural = [...epochs.values()].sort((a,b)=>a.retained_first_ms-b.retained_first_ms);
    return {run, epochs:natural};
  }
  const excluded = new Set(["time_ms","parameter_epoch","probe_id","contact_index","rng_state_after_sample","spine_id"]);
  function fields(e) {
    const f = new Set();
    for (const row of e.rows) for (const k of Object.keys(row)) if (!excluded.has(k) && numeric(row[k])) f.add(k);
    return [...f].sort();
  }
  function differences(a,b) {
    const x = a.parameters,y=b.parameters, result=[];
    for (const k of new Set([...Object.keys(x),...Object.keys(y)]))
      if (!Object.is(x[k],y[k])) result.push([k,x[k],y[k]]);
    for (const k of new Set([...Object.keys(a.context),...Object.keys(b.context)]))
      if (!Object.is(a.context[k],b.context[k])) result.push(["context."+k,a.context[k],b.context[k]]);
    for (const epoch of [a,b]) {
      const probes=new Set(epoch.rows.map(r=>r.probe_id)),contacts=new Set(epoch.rows.map(r=>r.contact_index));
      if (probes.size!==1 || contacts.size!==1) result.push(["within-epoch probe/contact changes",probes.size+" probe IDs",contacts.size+" contact indices"]);
    }
    for (const k of ["specimen","probe","probe_id","contact_index","spine_id"])
      if (!Object.is(a.rows[0][k],b.rows[0][k])) result.push(["initial sample "+k,a.rows[0][k],b.rows[0][k]]);
    return result;
  }
  function compare(a,b,field,alignment="elapsed",limit=Infinity) {
    if (!fields(a).includes(field) || (b && !fields(b).includes(field))) fail("Select a numeric signal present in both selections.");
    if (!["elapsed","absolute"].includes(alignment)) fail("Unknown alignment.");
    const start = alignment==="absolute" ? Math.max(a.retained_first_ms,b?.retained_first_ms??a.retained_first_ms) : 0;
    const end = alignment==="absolute" ? Math.min(a.retained_last_ms,b?.retained_last_ms??a.retained_last_ms)
      : Math.min(a.rows.length,b?.rows.length??a.rows.length)-1;
    if (end<start) return {rows:[], stats:null,start,end};
    const rows=[];
    const read = (e,t) => e.rows[alignment==="absolute" ? t-e.retained_first_ms : t];
    for(let t=start;t<=Math.min(end,start+limit-1);t++) {
      const ar=read(a,t), br=b?read(b,t):null;
      // A probe-local value must not masquerade as a fixed spatial measurement if the user changes the probe.
      const local=/^(probe_|head_|shaft_|spine_|GRIA1$|DLG4$|ARC$|ATP1A3$|local_glu$|dye$|Na_i$|K_i$|Cl_i$|K_o$|neck_|anchored_|GluA|NMDA_|F_actin$|calcineurin$|cofilin$|Rac1$|Cdc42$|RhoA$|Ser845$|mTOR$)/.test(field) || field==="reference_AMPA_pct" || field==="reference_head_um";
      const comparable = !local || !b || ["specimen","probe_id","contact_index","spine_id"].every(k=>Object.is(ar[k],br[k]));
      const x=numeric(ar[field])?ar[field]:null, y=br&&numeric(br[field])?br[field]:null;
      rows.push({t,x,y,d:comparable&&x!==null&&y!==null?y-x:null,comparable});
    }
    function metrics(key) {
      let count=0,sum=0,lo=Infinity,hi=-Infinity,area=0,intervals=0,prev=null,peakTime=null;
      for(const r of rows) {
        const z=r[key];
        if(z===null) {prev=null;continue;}
        count++;sum+=z;lo=Math.min(lo,z);
        if(z>hi){hi=z;peakTime=r.t;}
        if(prev!==null){area+=(z+prev)*.5;intervals++;}
        prev=z;
      }
      return {count,min:count?lo:null,max:count?hi:null,mean:count?sum/count:null,peakTime,integral:intervals?area:null,intervals};
    }
    return {rows,stats:{a:metrics("x"),b:b?metrics("y"):null,delta:b?metrics("d"):null},start,end:rows.at(-1)?.t??end};
  }
  return {validate,fields,differences,compare};
})();
if(typeof module!=="undefined")module.exports=RunCompare;
