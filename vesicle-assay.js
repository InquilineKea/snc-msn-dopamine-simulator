"use strict";

function makeVesicleAssay(B,P,X,A) {
  const count=12, buffer=100, turnCost=100000, period=1.6;
  const grid=Array.from({length:16},(_,i)=>(i+1)*1000);
  const defaults={mode:"prefill",seconds:64,prefillCap:16000,vmat:1,daLeak:1,hLeak:1,pumps:1,
    efficiency:.75,old:.2,wear:1,replacement:1,leakPower:1,oldLeak:1,supply:1,holo:1,route:"peroxide"};
  const range={vmat:[0,2],daLeak:[0,3],hLeak:[0,4],pumps:[0,2],efficiency:[.25,1],
    old:[0,1],wear:[0,3],replacement:[0,4],leakPower:[1,2],oldLeak:[0,1],supply:[.5,2]};
  const sum=(xs,f)=>xs.reduce((v,x)=>v+f(x),0);
  const ratio=(a,b)=>b>0?a/b:null;
  const frac=x=>-Math.expm1(-x);
  // Fixed, illustrative 40 nm inner diameter; total DA, not free activity.
  const toMM=q=>q*B.cmol/(1000*(4*Math.PI/3)*.02**3);
  function settings(options={}) {
    const o=Object.fromEntries(Object.entries(defaults).map(([k,v])=>[k,options[k]??v]));
    for(const [k,[lo,hi]] of Object.entries(range))
      if(!Number.isFinite(o[k]) || o[k]<lo || o[k]>hi) throw RangeError(`Invalid ${k}`);
    if(!["prefill","ceiling"].includes(o.mode) || ![16000,24000].includes(o.prefillCap) || ![1,.4,.05].includes(o.holo) ||
       !["peroxide","shuttle"].includes(o.route) || !Number.isInteger(o.seconds) ||
       o.seconds<64 || o.seconds>14400 || o.seconds%64) throw RangeError("Invalid filling experiment");
    return o;
  }

  function storage(o,q) {
    if(!Number.isInteger(q) || q<1000 || q>16000) throw RangeError("Invalid vesicle content");
    const initial=(o.mode==="prefill"?q:1000)*count/B.units;
    const ceiling=(o.mode==="ceiling"?q:o.prefillCap)*count/B.units;
    const coupling=10/3*o.efficiency;
    function create() {
      return {count,initial,ceiling,buffer,h:buffer,old:o.old,wear:o.wear/300,
        worn:0,replaced:0,passive:0,recycled:0,pumped:0,permeated:0,vented:0,discarded:0,
        pumpATP:0,replaceATP:0,stepATP:0,attempts:0};
    }
    function prepare(a,dt,kout) {
      const s=a.store, energy=a.atp/(a.atp+250);
      const aged=(1-s.old)*frac(dt*o.wear/86400);
      const renewed=s.old*frac(dt*o.replacement*energy/86400);
      s.worn+=aged; s.old+=aged-renewed; s.replaced+=renewed;
      // Replacement returns resident DA to cytosol, not to the synapse.
      // Discharged buffer must be re-acidified by the same finite pump.
      const recycled=a.ves*renewed,discarded=s.h*renewed;
      s.recycled+=recycled; s.h-=discarded; s.discarded+=discarded;
      const fill=a.ves*B.units/(count*8000);
      const permeability=1+o.oldLeak*s.old;
      const passive=(a.ves-recycled)*frac(dt*kout*o.daLeak*permeability*fill**(o.leakPower-1));
      s.passive+=passive;
      const lost=s.h*frac(dt*7.5*o.hLeak*permeability/buffer);
      s.h-=lost; s.permeated+=lost;
      const exchange=Math.min(buffer-s.h,dt*80*o.pumps*energy*coupling);
      s.h+=exchange; s.pumped+=exchange;
      const replaceATP=renewed*count*turnCost/B.units;
      s.pumpATP+=exchange/coupling; s.replaceATP+=replaceATP;
      s.stepATP=exchange/coupling+replaceATP;
      return passive+recycled;
    }
    return {create,prepare};
  }

  function audit(a,o) {
    const s=a.store;
    const checks=[
      [s.initial+a.loaded-a.sent/B.units-s.passive-s.recycled-a.ves,s.initial+a.loaded],
      [buffer+s.pumped-s.h-2*a.loaded-s.permeated-s.vented-s.discarded,buffer+s.pumped],
      [s.pumpATP*o.efficiency*(10/3)-s.pumped,s.pumped],
      [s.pumpATP+s.replaceATP-a.pumpCost,a.pumpCost],
      [o.old+s.worn-s.replaced-s.old,1]
    ];
    const error=Math.max(...checks.map(([x,scale])=>Math.abs(x)/Math.max(1,scale)));
    if(!(error<1e-9 && s.h>=0 && s.h<=buffer && s.old>=0 && s.old<=1 &&
      a.ves>=-1e-10 && a.ves<=s.ceiling+1e-10)) throw Error("Vesicle ledger failed");
    return error;
  }

  function run(options,q,context,progress=()=>{}) {
    const o=settings(options),{kernel,dtMs,input}=context;
    const p=B.config(7,{defense:{route:o.route},sourceBias:.6,holo:o.holo,
      th:o.supply,vmat:.8*o.vmat,storage:storage(o,q)});
    // Compare equal-length windows ending at the same phase of the 8-site
    // rotation, including when the initial contents have washed out.
    const start=(o.seconds-64)*1000,cycles=64/period;
    const snap=cells=>({
      atp:sum(cells,a=>a.spent),storage:sum(cells,a=>a.pumpCost),da:sum(cells,a=>a.sent),
      hits:sum(cells,a=>a.dQ+a.dD),leak:sum(cells,a=>a.store.passive),
      content:sum(cells,a=>a.ves),h:sum(cells,a=>a.store.h)
    });
    let before=null,fill=0,h=0,cyt=0,samples=0;
    const train=P.train(p,A.events,o.seconds,dtMs,kernel,null,(ms,cells)=>{
      if(ms===start) before=snap(cells);
      if(ms<=start) return;
      for(const a of cells) { fill+=a.ves; h+=a.store.h; cyt+=a.cyt; samples++; }
    });
    let step;
    while(!(step=train.next()).done) progress(.75*step.value);
    const {cells,released,relativeError}=step.value,n=cells.length,unit=B.units;
    const after=snap(cells),initial=sum(cells,a=>a.store.initial);
    if(!before) before={atp:0,storage:0,da:0,hits:0,leak:0,content:initial,h:n*buffer};
    const delta=k=>after[k]-before[k];
    const avg=k=>sum(cells,a=>a.store[k])/n;
    const windowATP=delta("atp")*unit,windowHits=delta("hits")*unit;
    const row={...o,settingDA:q,dtMs,anatomy:input.synthetic?"generated":"research",
      initialDA:avg("initial")*unit/count,ceilingDA:avg("ceiling")*unit/count,
      meanDA:fill*unit/(samples*count),meanMM:toMM(fill*unit/(samples*count)),
      finalDA:after.content*unit/(count*n),meanCyt_uM:cyt/samples,gradient:h/(buffer*samples),
      finalOld:avg("old"),replacements:avg("replaced")*count,
      attempts:avg("attempts")*n,releasedDA:released,loadedDA:sum(cells,a=>a.loaded)*unit,
      passiveDA:avg("passive")*unit*n,recycledDA:avg("recycled")*unit*n,
      pumpedH:avg("pumped")*unit*n,permeatedH:avg("permeated")*unit*n,
      ventedH:avg("vented")*unit*n,discardedH:avg("discarded")*unit*n,
      pumpATP:avg("pumpATP")*unit*n,replaceATP:avg("replaceATP")*unit*n,totalATP:after.atp*unit,
      minATP_uM:Math.min(...cells.map(a=>a.minATP)),initialLoadATP:2*initial*unit/(10/3*o.efficiency),
      quinone:sum(cells,a=>a.dQ)*unit,dopal:sum(cells,a=>a.dD)*unit,
      windowDA:delta("da"),windowATP,windowHits,windowStorageATP:delta("storage")*unit,
      windowLeak:delta("leak")*unit,windowChangeDA:delta("content")*unit,windowChangeH:delta("h")*unit,
      daPerATP:ratio(delta("da"),windowATP),leakPerDA:ratio(unit*delta("leak"),delta("da")),
      daPerStorageATP:ratio(delta("da"),delta("storage")*unit),
      maxResidual:Math.max(relativeError,A.check(cells),...cells.map(a=>audit(a,o)))};
    row.daPerATPWithLoad=ratio(released,row.totalATP+row.initialLoadATP);
    // A lower bound on the pumping work to restore a depleted store. No
    // refund for gains, no additional DA made or ATP spent in the solver.
    row.refillDebtATP=(2*Math.max(0,-row.windowChangeDA)+Math.max(0,-row.windowChangeH))/(10/3*o.efficiency);
    progress(.76);
    const probe=X.cycle(X.cube(1,1,X.tonic),cells,p,A.events);
    row.probeDA=sum(probe.released,x=>x);
    row.probeError=Math.abs(probe.error);
    if(!(row.probeError<1e-8)) throw Error("Unbalanced probe");
    row.maxResidual=Math.max(row.maxResidual,A.check(cells),...cells.map(a=>audit(a,o)));
    A.contrast(row,probe,context,progress);
    const area=probe.sensors.map(sensor=>sum(sensor.trace,x=>x));
    row.d1ContrastMs=area[0]-Math.max(...area.slice(2));
    // A single standardized probe is compared to the mean cost of one
    // preceding 1.6 s train, never presented as cumulative learning or bits.
    row.s30PerMATP=ratio(row.contrast_ampa30*1e6*cycles,windowATP);
    row.s30WithRefill=ratio(row.contrast_ampa30*1e6*cycles,windowATP+row.refillDebtATP);
    // An effectively empty deterministic pool can leave a sub-molecule
    // packet and roundoff-sized contrast. Do not rank that quotient.
    row.s30PerMDA=row.probeDA>=1?row.contrast_ampa30*1e6/row.probeDA:null;
    row.s30PerHit=ratio(row.contrast_ampa30*cycles,windowHits);
    for(const [k,x] of Object.entries(row))
      if(x!==null && typeof x!=="string" && !Number.isFinite(x)) throw Error(`Invalid ${k}`);
    return row;
  }

  function peak(rows,key) {
    const valid=rows.filter(r=>Number.isFinite(r[key]));
    if(!valid.length) return null;
    const best=valid.reduce((a,b)=>a[key]>=b[key]?a:b);
    const near=valid.filter(x=>best[key]-x[key]<=Math.abs(best[key])*.01);
    return {best,near,edge:near.includes(valid[0]) || near.includes(valid.at(-1))};
  }
  return {grid,defaults,settings,toMM,storage,audit,run,peak};
}
const VesicleAssay=typeof module==="undefined"?
  makeVesicleAssay(Bouton,BurstProtocol,StriatalField,DefenseAssay):
  makeVesicleAssay(require("./bouton.js"),require("./burst-protocol.js"),
    require("./striatal-field.js"),require("./defense-assay.js"));
if(typeof module!=="undefined") module.exports=VesicleAssay;
