"use strict";

function makeWaveformAssay(B,X,P,M,S) {
  const distances=[.6,2,4,8],names=["target","off2","off4","off8"];
  const defaults={dose:1450,dat:1,uptake:"saturable",delay:400,neighbor:0,
    kinetics:1,count:1,align:"onset",source:"conditioned",fine:false};
  function settings(options={}) {
    const o=Object.fromEntries(Object.entries(defaults).map(([k,v])=>[k,options[k]??v]));
    if(!(Number.isFinite(o.dose) && o.dose>=0 && o.dose<=30000 &&
      Number.isFinite(o.dat) && o.dat>=0 && o.dat<=10 &&
      Number.isInteger(o.delay) && o.delay>=-300 && o.delay<=1000 &&
      Number.isInteger(o.neighbor) && Math.abs(o.neighbor)<=200 &&
      [1,5,10].includes(o.count) && [.25,1,4].includes(o.kinetics) &&
      ["saturable","linear"].includes(o.uptake) && ["onset","centroid"].includes(o.align) &&
      ["conditioned","fresh"].includes(o.source) && typeof o.fine==="boolean"))
      throw RangeError("Invalid waveform challenge");
    return o;
  }
  function receptors(speed) {
    return [["D1",1.5,10,1],["D2",.02,25,1],["D3",.02,15,.7],["D4",.095,15,.6],["D5",.075,10,.75]]
      .map(([id,kd,on,gain])=>({id,kd,on:on*speed,gain,bath:X.tonic,rest:X.tonic/(X.tonic+kd),
        offBath:on*speed*(X.tonic+kd)}));
  }

  // Integrate each event onto a shared clock before averaging. No peak
  // normalization: preserve the fraction of the dose in every time bin.
  function source(job,events,dt) {
    const model=M.model(job),duration=job.openMs+(job.flickers-1)*job.gapMs;
    const bins=new Float64Array(Math.round(duration/dt));
    const starts=events??[model.initialState(6)];
    let total=0;
    for(const start of starts) {
      const {series,out}=model.simulate(start,true);
      total+=out;
      let j=1,last=0;
      for(let i=0;i<bins.length;i++) {
        const t=(i+1)*dt;
        while(j<series.length-1 && series[j].ms<t) j++;
        const a=series[j-1],b=series[j];
        const cumulative=i===bins.length-1?out:a.outDA+(b.outDA-a.outDA)*(t-a.ms)/(b.ms-a.ms);
        bins[i]+=cumulative-last; last=cumulative;
      }
    }
    const cdf=new Float64Array(bins.length+1);
    let centroid=0;
    for(let i=0;i<bins.length;i++) {
      cdf[i+1]=cdf[i]+bins[i]/total;
      centroid+=(i+.5)*dt*bins[i]/total;
    }
    if(!(Math.abs(cdf.at(-1)-1)<1e-10)) throw Error("Invalid pore integral");
    cdf[bins.length]=1;
    return {cdf,dt,centroid,rawDA:total/starts.length,openMs:job.openMs};
  }
  function sources(o,progress=()=>{}) {
    const stepUs=o.fine?2.5:5,context=o.source==="conditioned"?{dtMs:10,kernel:P.response(1,10)}:null;
    const jobs=M.design({seconds:640,stepUs},"output").filter(j=>j.openMs===.6 || j.openMs===2.6);
    return jobs.map((job,i)=>{
      const prior=o.source==="conditioned"?M.run(job,context,p=>progress((i+p)/2),true):null;
      const shape=source(job,prior?.events,stepUs/1000);
      return {...shape,shape:i?"Broad":"Sharp",parentATP:prior?prior.row.windowATP/160:null};
    });
  }
  function cumulative(src,ms) {
    const j=ms/src.dt,i=Math.floor(j);
    if(j<=0) return 0;
    if(i>=src.cdf.length-1) return 1;
    return src.cdf[i]+(j-i)*(src.cdf[i+1]-src.cdf[i]);
  }

  // Concentric finite volumes for an isotropic 3D source. Store molecules,
  // not concentration. Pre-factor backward Euler for each clock interval.
  function field(o) {
    const dr=o.fine ? .05 : .1,n=Math.round(60/dr);
    const q=new Float64Array(n),toUM=new Float64Array(n),plans=new Map();
    const D=X.D/1000,volume=4*Math.PI*dr**3/3;
    for(let i=0;i<n;i++) toUM[i]=B.cmol/(X.alpha*volume*(3*i*i+3*i+1));
    function plan(dt) {
      const a=new Float64Array(n),inv=new Float64Array(n),upper=new Float64Array(n);
      const h=3*D*dt/(dr*dr),scale=i=>h/(3*i*i+3*i+1);
      for(let i=0;i<n;i++) {
        const inner=i*i,outer=(i+1)**2;
        a[i]=i?inner*scale(i-1):0;
        const b=1+(inner+(i===n-1?2:1)*outer)*scale(i);
        inv[i]=1/(b-(i?a[i]*upper[i-1]:0));
        upper[i]=i===n-1?0:outer*scale(i+1)*inv[i];
      }
      const coefficients={a,inv,upper,edge:2*n*n*scale(n-1)};
      plans.set(dt,coefficients);
      return coefficients;
    }
    const vmax=4.5*o.dat*X.km/(X.km+X.tonic)/1000,k=X.km+X.tonic;
    const summary={datDA:0,farDAT:0,escapedDA:0,outside2:0,outside8:0,blockedDA:0};
    const r2=Math.round(2/dr),r8=Math.round(8/dr);
    function advance(injected,dt) {
      const {a,inv,upper,edge}=plans.get(dt)??plan(dt);
      q[0]=(q[0]+injected)*inv[0];
      for(let i=1;i<n;i++) q[i]=(q[i]+a[i]*q[i-1])*inv[i];
      for(let i=n-2;i>=0;i--) q[i]+=upper[i]*q[i+1];
      summary.escapedDA+=q[n-1]*edge;
      let taken=0,far=0,m2=0,m8=0,blocked=0;
      const capacity=vmax*dt,linear=capacity/(k+capacity);
      for(let i=0;i<n;i++) {
        const available=q[i];
        // Tonic removal is already paid for by the background population.
        // Linear control is tangent to the saturable sink at the bath.
        const removed=available*(o.uptake==="linear"?linear:capacity/(k+capacity+available*toUM[i]));
        q[i]-=removed;
        taken+=removed;
        blocked+=available*linear-removed;
        if(i>=r2) m2+=q[i];
        if(i>=r8) { m8+=q[i]; far+=removed; }
      }
      summary.datDA+=taken; summary.farDAT+=far; summary.blockedDA+=blocked;
      summary.outside2=Math.max(summary.outside2,m2);
      summary.outside8=Math.max(summary.outside8,m8);
    }
    function sample(r) {
      const i=Math.round(r/dr);
      return (q[i-1]*toUM[i-1]+q[i]*toUM[i])/2;
    }
    return {advance,sample,summary,mass:()=>q.reduce((a,b)=>a+b,0)};
  }

  function exposure(o,src,shift=0,record=false) {
    const grid=field(o),types=receptors(o.kinetics),trace=[];
    const sensors=distances.map(r=>({r,peak:0,peakMs:0,auc:0,datPeak:0,
      binding:types.map(k=>({k,bound:k.rest,peak:0,peakMs:0,auc:0,ms:new Float64Array(1600)}))}));
    let injected=0,fluxPeak=0,delivered=0;
    for(let ms=0;ms<1600;ms++) {
      const pulse=Math.min(o.count-1,Math.floor(ms/33)),age=ms-pulse*33;
      const bins=(age<10?200:age<40?40:age<120?8:1)*(o.fine?2:1),dt=1/bins;
      for(let sub=1;sub<=bins;sub++) {
        const t=ms+sub*dt,target=o.dose*(pulse+cumulative(src,age+sub*dt-shift));
        const amount=target-delivered;
        if(amount< -1e-8) throw Error("Negative release");
        delivered=target;
        injected+=amount;
        fluxPeak=Math.max(fluxPeak,amount/dt);
        grid.advance(amount,dt);
        const save=record && (ms<6 || (ms<50 && sub%Math.max(1,bins/10)===0) || sub===bins);
        const point=save?{ms:t,rate:amount/dt,injected,datDA:grid.summary.datDA}:null;
        for(let j=0;j<sensors.length;j++) {
          // Use the implicit step's flux concentration for the full bin.
          // Trapezoids at grid transitions bias the linear equal-area control.
          const s=sensors[j],value=grid.sample(s.r);
          s.auc+=value*dt;
          if(value>s.peak) { s.peak=value; s.peakMs=t; }
          const c=value+X.tonic;
          s.datPeak=Math.max(s.datPeak,o.dat && o.uptake==="saturable"?c/(X.km+c):0);
          if(save) point[names[j]]=value;
          for(const b of s.binding) {
            const {k}=b,change=c/(c+k.kd)-b.bound,z=k.on*(c+k.kd)*dt/1000;
            const frac=-Math.expm1(-z);
            const mean=b.bound+change*(1-frac/z);
            b.bound+=change*frac;
            b.ms[ms]+=mean*dt;
            b.auc+=(mean-k.rest)*dt;
            if(b.bound-k.rest>b.peak) { b.peak=b.bound-k.rest; b.peakMs=t; }
            if(save) point[`${names[j]}_${k.id}`]=b.bound-k.rest;
          }
        }
        if(save) trace.push(point);
      }
    }
    const remainingDA=grid.mass(),dose=o.dose*o.count;
    const error=Math.abs(injected-remainingDA-grid.summary.datDA-grid.summary.escapedDA);
    if(!(Math.abs(injected-dose)<1e-7 && error<1e-8*Math.max(1,dose))) throw Error("Extracellular DA imbalance");
    return {sensors,trace,row:{...o,shape:src.shape,rawDA:src.rawDA,openMs:src.openMs,shift,fluxPeak,
      parentATP:src.parentATP,injected,...grid.summary,remainingDA,error,datATP:grid.summary.datDA*2/3}};
  }

  function run(options,input,shapes,progress=()=>{},record=false) {
    const o=settings(options),controls=new Map(),tonic=[];
    const center=Math.max(...shapes.map(s=>s.centroid));
    function response(k,tagAt,occupancy,persistent,trace) {
      const key=`${k.id}:${tagAt}`;
      if(!controls.has(key)) controls.set(key,S.waveform(input,k,tagAt,null,persistent,trace?tonic:null));
      const raw=S.waveform(input,k,tagAt,occupancy,persistent,trace),ref=controls.get(key);
      if(trace) for(let i=0;i<trace.length;i++) for(const name of ["camp","pka","t34","t75","ampa"])
        trace[i][name]-=tonic[i][name];
      return Object.fromEntries(Object.keys(raw).map(name=>[name,raw[name]-ref[name]]));
    }
    return shapes.map((src,index)=>{
      const {row,sensors,trace}=exposure(o,src,o.align==="centroid"?center-src.centroid:0,record);
      const cascade=[];
      for(let j=0;j<sensors.length;j++) {
        const s=sensors[j],prefix=names[j];
        const at=(j?o.neighbor:0)-o.delay;
        for(const name of ["peak","peakMs","auc","datPeak"]) row[`${prefix}_${name}`]=s[name];
        for(const b of s.binding) {
          const id=b.k.id,base=`${prefix}_${id}`;
          row[`${base}_peak`]=b.peak; row[`${base}_peakMs`]=b.peakMs;
          row[`${base}_auc`]=b.auc; row[`${base}_width`]=b.peak>1e-14?b.auc/b.peak:null;
          const watch=record && !j && id==="D1"?cascade:null;
          const delta=response(b.k,at,b.ms,id==="D1",watch);
          for(const [key,v] of Object.entries(delta)) row[`${base}_${key}`]=v;
        }
        progress((index+(j+1)/5)/shapes.length);
      }
      const b=sensors[0].binding[0];
      const quiet=response(b.k,null,b.ms,true);
      for(const [k,v] of Object.entries(quiet)) row[`untagged_D1_${k}`]=v;
      row.neighbor30=Math.max(...["untagged",...names.slice(1)].map(x=>row[`${x}_D1_ampa30`]));
      row.s30=row.target_D1_ampa30-row.neighbor30;
      row.specificity=row.target_D1_ampa30>1e-10?row.s30/row.target_D1_ampa30:null;
      row.perDA=row.injected?row.s30/row.injected:null;
      row.anatomy=input.synthetic?"generated":"research";
      for(const [k,v] of Object.entries(row))
        if(typeof v==="number" && !Number.isFinite(v)) throw Error(`Invalid ${k}`);
      progress((index+1)/shapes.length);
      return {row,trace,cascade};
    });
  }
  return {settings,defaults,sources,field,exposure,receptors,run,distances,names};
}
const WaveformAssay=typeof module==="undefined"?
  makeWaveformAssay(Bouton,StriatalField,BurstProtocol,PoreMobilization,SpineAssay):
  makeWaveformAssay(require("./bouton.js"),require("./striatal-field.js"),require("./burst-protocol.js"),
    require("./pore-mobilization.js"),require("./spine-assay.js"));
if(typeof module!=="undefined") module.exports=WaveformAssay;
