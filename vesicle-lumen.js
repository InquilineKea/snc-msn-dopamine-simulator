"use strict";

function makeVesicleLumen(B,P,X,A) {
  const count=12,U=B.units,thermal=26.7,decade=thermal*Math.LN10;
  const mM=B.cmol/(1000*4*Math.PI*.02**3/3);
  const capacitance=.314,coupling=2.5,cytPH=7.2;
  const defaults={seed:187,seconds:64,initialDA:8000,sites:10000,kd:80,attraction:20,
    expansion:.6,fusion:"pore",poreMs:.2,exchangeMs:.5,initialPH:5.5,initialMV:35,
    buffer:420,shunt:8,pump:1,vmat:1,permeability:1};
  const ranges={seed:[1,2147483647],seconds:[64,14400],initialDA:[1000,32000],
    sites:[0,32000],kd:[1,500],attraction:[0,60],expansion:[0,1.5],
    poreMs:[.025,5],exchangeMs:[.05,10],initialPH:[5,7.2],initialMV:[0,80],
    buffer:[200,1000],shunt:[2,40],pump:[0,2],vmat:[0,2],permeability:[0,3]};
  function settings(options={}) {
    const o=Object.fromEntries(Object.keys(defaults).map(k=>[k,options[k]??defaults[k]]));
    for(const [key,[min,max]] of Object.entries(ranges))
      if(!Number.isFinite(o[key]) || o[key]<min || o[key]>max) throw RangeError(`Invalid ${key}`);
    if(!Number.isInteger(o.seed) || o.seconds%64 || !["pore","full"].includes(o.fusion))
      throw RangeError("Invalid lumen protocol");
    return o;
  }
  function arms(options) {
    const o=settings(options);
    return [{...o,sites:0,expansion:0},{...o,expansion:0},{...o,sites:0},o];
  }
  const arm=o=>o.sites?(o.expansion?"Both":"Binding"):(o.expansion?"Expansion":"Neither");
  const sum=(xs,f)=>xs.reduce((a,x)=>a+f(x),0);
  const fraction=x=>-Math.expm1(-x);
  const ratio=(x,y)=>y>0?x/y:null;

  // Finite sites: q = f + N*f/(K+f). Use the stable root on either
  // side of saturation. K is in molecules in the *current* water volume.
  function unbound(q,sites,K) {
    if(!sites || !q) return q;
    const b=K+sites-q,d=Math.sqrt(b*b+4*K*q);
    return b>=0?2*K*q/(d+b):(d-b)/2;
  }
  const affinity=o=>o.kd*Math.exp(-o.attraction/thermal)/mM;
  const targetVolume=(freeMM,o)=>1+Math.min(1.5,o.expansion*freeMM/300);
  function initial(o) {
    const K=affinity(o),q=o.initialDA;
    let lo=1,hi=2.5;
    for(let j=0;j<48 && o.expansion;j++) {
      const mid=(lo+hi)/2;
      if(targetVolume(mM*unbound(q,o.sites,K*mid)/mid,o)>mid) lo=mid;
      else hi=mid;
    }
    const volume=lo,free=unbound(q,o.sites,K*volume);
    return {volume,free,bound:q-free,freeMM:free*mM/volume,totalMM:q*mM/volume};
  }
  // Water is slow on the pore timescale. DA leaves the free pool;
  // bound DA can replenish it, but need not fully equilibrate in one flicker.
  function escape(q,volume,o) {
    if(o.fusion==="full") return q;
    const K=affinity(o)*volume,n=Math.ceil(o.poreMs/.01),dt=o.poreMs/n;
    const leave=fraction(1.6*dt/volume),exchange=fraction(dt/o.exchangeMs);
    let f=unbound(q,o.sites,K),remaining=q;
    for(let j=0;j<n;j++) {
      const out=f*leave;
      remaining-=out; f-=out;
      f+=(unbound(remaining,o.sites,K)-f)*exchange;
    }
    return q-remaining;
  }
  const wear=v=>Math.min(1,v.age/48+v.fusions/300);
  const area=volume=>Math.cbrt(volume)**2;
  const voltage=v=>v.charge/(capacitance*area(v.volume));
  function snapshot(v,o) {
    const free=unbound(v.q,o.sites,affinity(o)*v.volume);
    return {bouton:v.bouton,slot:v.slot,generation:v.generation,ageHours:v.age,
      fusions:v.fusions,transporters:v.copies,pumps:v.pumps,totalDA:v.q,freeDA:free,boundDA:v.q-free,
      freeMM:free*mM/v.volume,totalMM:v.q*mM/v.volume,relativeVolume:v.volume,
      pH:cytPH-v.h/o.buffer,mV:voltage(v),passiveDA:v.passive,loadedDA:v.loaded,
      releasedDA:v.released,pumpATP:v.pumped/coupling,renewalDA:v.returned,
      lifetimeLeak:v.passive-v.birthLeak,lifetimeRelease:v.released-v.birthRelease};
  }
  function storage(o,record=true,mobilizer=null) {
    const K=affinity(o),init=initial(o);
    let next=0;
    const history=[];
    function create() {
      const bouton=next++;
      // Fixed draws per birth and per stimulus. Neither pore duration nor
      // chemistry can change the next slot in a matched comparison.
      let state=(o.seed^Math.imul(bouton+1,0x9e3779b9))>>>0;
      let schedule=state^0x85ebca6b;
      const draw=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)+.5)/4294967296;
      function birth(v) {
        v.copies=4+Math.floor(9*draw());
        v.pumps=1+Math.floor(2*draw());
        v.age=v.generation?0:24*draw();
        v.fusions=0;
        v.birthLeak=v.passive; v.birthRelease=v.released;
        if(mobilizer) mobilizer.reset(v);
      }
      const items=Array.from({length:count},(_,slot)=>{
        const v={bouton,slot,generation:0,q:o.initialDA,volume:init.volume,
          h:(cytPH-o.initialPH)*o.buffer,charge:o.initialMV*capacitance*area(init.volume),
          passive:0,released:0,loaded:0,returned:0,pumped:0,hLoss:0,vented:0,
          shunted:0,discharged:0,attempts:0};
        birth(v);
        if(record) history.push({seconds:0,...snapshot(v,o)});
        return v;
      });
      const s={items,initial:count*o.initialDA/U,stepATP:0,ms:0,events:[],birth};
      s.fuse=(ca=0)=>{
        schedule=(Math.imul(schedule,1664525)+1013904223)>>>0;
        const v=items[Math.floor(schedule/4294967296*count)],before=v.q,pre=record?snapshot(v,o):null;
        const pore=mobilizer?.open(v,ca,s.ms);
        const out=pore?pore.out:escape(before,v.volume,o);
        v.q-=out; v.released+=out; v.fusions++; v.attempts++;
        const vent=pore?pore.vent:v.h*(o.fusion==="full"?1:fraction(o.poreMs/.4));
        v.h-=vent; v.vented+=vent;
        // The open pore electrically shorts the lumen even if it retains DA.
        v.discharged+=v.charge; v.charge=0;
        if(record) s.events.push({...pre,seconds:s.ms/1000,event:"fusion",outDA:out,retainedDA:v.q,
          postPH:cytPH-v.h/o.buffer,postMV:0});
        return out;
      };
      s.load=(cyt,budget,km)=>load(s,cyt,budget,km);
      return s;
    }
    function prepare(a,dt,kout) {
      const s=a.store,energy=a.atp/(a.atp+250),water=fraction(dt/.25);
      s.stepATP=0; s.dt=dt;
      let back=0;
      for(const v of s.items) {
        // Defer a whole replacement if the terminal cannot fund it now.
        if(wear(v)>=1 && a.atp-s.stepATP>=100000/U+100) {
          if(record) s.events.push({...snapshot(v,o),seconds:s.ms/1000,event:"renewal",
            outDA:0,retainedDA:0,postPH:cytPH,postMV:0});
          back+=v.q; v.returned+=v.q; v.q=0; v.volume=1;
          v.vented+=v.h; v.h=0; v.discharged+=v.charge; v.charge=0;
          v.generation++; s.birth(v); s.stepATP+=100000/U;
        }
        v.age+=dt/3600;
        const old=wear(v);
        if(mobilizer) s.stepATP+=mobilizer.recover(v,dt)/U;
        if(o.expansion) {
          const freeMM=mM*(mobilizer?mobilizer.free(v):unbound(v.q,o.sites,K*v.volume))/v.volume;
          v.volume+=water*(targetVolume(freeMM,o)-v.volume);
        }
        const surface=area(v.volume),free=mobilizer?mobilizer.free(v):unbound(v.q,o.sites,K*v.volume);
        const leak=free*fraction(dt*kout*o.permeability*(1+old)*surface/v.volume);
        back+=leak; v.passive+=leak; v.q-=leak;

        // Buffer is a fixed number of titratable sites. Charge, in elementary
        // units, is a second state; water changes the membrane capacitance.
        const mv=v.charge/(capacitance*surface),dpH=v.h/o.buffer;
        const drive=decade*dpH+mv;
        const lost=Math.min(v.h,dt*48*(1+old)*surface*Math.max(0,drive/140));
        v.h-=lost; v.hLoss+=lost;
        const pump=Math.min((cytPH-5)*o.buffer-v.h,
          dt*900*v.pumps*o.pump*energy*Math.max(0,Math.min(1,1-drive/135)));
        v.h+=pump; v.pumped+=pump; s.stepATP+=pump/(U*coupling);
        // Forward transport stalls at the free DA activity ratio for
        // 2 H+ out / DA+ in. Use the pre-step gradients for the driving force.
        v.threshold=1000*mM*(mobilizer?mobilizer.free(v):unbound(v.q,o.sites,K*v.volume))/v.volume*
          Math.exp(-2*Math.LN10*dpH-mv/thermal);
        v.charge+=pump-lost-leak;
        v.capacity=v.copies/8*(1-.4*old);
        v.capacitance=capacitance*surface;
      }
      s.ms+=dt*1000;
      return back/U;
    }
    function load(s,cyt,budget,km) {
      // One shared substrate pool, not twelve independent draws from cyt.
      // Solve C0-C = sum_i b_i*(C-threshold_i)+/(Km+C). Removing
      // inactive sites can only decrease C, so the active set shrinks.
      let post=cyt;
      for(const v of s.items)
        v.rate=Math.min(v.h/(2*U),budget*v.capacity/count);
      for(let pass=0;pass<=count;pass++) {
        let total=0,offset=0,highest=0;
        for(const v of s.items) if(v.threshold<post && v.rate>0) {
          total+=v.rate; offset+=v.rate*v.threshold;
          highest=Math.max(highest,v.threshold);
        }
        const b=km+total-cyt,c=cyt*km+offset,d=Math.sqrt(b*b+4*c);
        post=b>=0?2*c/(b+d):(d-b)/2;
        if(post>=highest) break;
      }
      let taken=0;
      for(const v of s.items) {
        const da=U*v.rate*Math.max(0,post-v.threshold)/(km+post);
        v.q+=da; v.loaded+=da; v.h-=2*da; taken+=da;
        // Net -1 charge per antiport. Implicit counterion conductance
        // avoids explicit instability of a sub-fF capacitor.
        const source=v.charge-da;
        v.charge=source/(1+s.dt*o.shunt/v.capacitance);
        v.shunted+=source-v.charge;
      }
      return taken/U;
    }
    return {create,prepare,history};
  }

  function audit(a,o) {
    const init=initial(o),items=a.store.items;
    let residual=0;
    function check(value,scale) {
      residual=Math.max(residual,Math.abs(value)/Math.max(1,scale));
    }
    for(const v of items) {
      const startH=(cytPH-o.initialPH)*o.buffer,charge=o.initialMV*capacitance*area(init.volume);
      check(o.initialDA+v.loaded-v.q-v.passive-v.released-v.returned,o.initialDA+v.loaded);
      check(startH+v.pumped-v.h-2*v.loaded-v.hLoss-v.vented,startH+v.pumped);
      check(charge+v.pumped-v.hLoss-v.passive-v.loaded-v.discharged-v.shunted-v.charge,
        charge+v.pumped+v.passive+v.loaded);
      if(!(v.q>=0 && v.h>=0 && v.h<=o.buffer*2.2+1e-8 && v.volume>=1 && v.volume<=2.5))
        throw Error("Invalid lumen state");
    }
    check(sum(items,v=>v.q)-a.ves*U,count*o.initialDA+a.loaded*U);
    check(sum(items,v=>v.released)-a.sent,a.sent);
    check(sum(items,v=>v.loaded)-a.loaded*U,a.loaded*U);
    check(sum(items,v=>v.pumped/coupling+v.generation*100000+(v.ionATP??0))-a.pumpCost*U,a.pumpCost*U);
    if(!(residual<1e-8)) throw Error(`Lumen imbalance: ${residual}`);
    return residual;
  }

  function run(options,context,progress=()=>{},record=true,mobilizer=null) {
    const o=settings(options),{dtMs,kernel}=context,init=initial(o);
    const p=B.config(7,{defense:{},sourceBias:.6,vmat:.8*o.vmat,storage:storage(o,record,mobilizer)});
    const {history}=p.storage;
    const start=(o.seconds-64)*1000,interval=o.seconds*1000/64,K=affinity(o);
    let before={released:0,passive:0,atp:0,hits:0},n=0,content=0,free=0,conc=0,volume=0;
    const totals=cells=>({released:sum(cells,a=>a.sent),passive:sum(cells,a=>sum(a.store.items,v=>v.passive)),
      atp:U*sum(cells,a=>a.spent),hits:U*sum(cells,a=>a.dQ+a.dD)});
    const train=P.train(p,A.events,o.seconds,dtMs,kernel,null,(ms,cells)=>{
      if(ms===start) before=totals(cells);
      const sample=record && ms%interval===0;
      if(!sample && ms<=start) return;
      for(const a of cells) for(const v of a.store.items) {
        if(sample) history.push({seconds:ms/1000,...snapshot(v,o)});
        if(ms<=start) continue;
        const f=mobilizer?mobilizer.free(v):unbound(v.q,o.sites,K*v.volume);
        n++; content+=v.q; free+=f; conc+=f*mM/v.volume; volume+=v.volume;
      }
    });
    let step;
    while(!(step=train.next()).done) progress(.75*step.value);
    const {cells,relativeError}=step.value,items=cells.flatMap(a=>a.store.items);
    const after=totals(cells),delta=k=>after[k]-before[k];
    const events=record?cells.flatMap(a=>a.store.events).sort((a,b)=>a.seconds-b.seconds):[];
    const check=()=>Math.max(A.check(cells),...cells.map(a=>audit(a,o)),mobilizer?mobilizer.audit(items):0);
    const leaks=items.map(v=>v.passive).sort((a,b)=>a-b);
    const row={...o,arm:arm(o),dtMs,anatomy:context.input?.synthetic?"generated":"research",
      startFreeMM:init.freeMM,startTotalMM:init.totalMM,startFreeDA:init.free,startBoundDA:init.bound,
      startVolume:init.volume,firstPacketDA:mobilizer?mobilizer.initialPacket:escape(o.initialDA,init.volume,o),
      meanDA:content/n,meanFreeDA:free/n,meanBoundDA:(content-free)/n,meanFreeMM:conc/n,meanVolume:volume/n,
      windowDA:delta("released"),windowLeak:delta("passive"),windowATP:delta("atp"),windowHits:delta("hits"),
      meanPerEvent:delta("released")/160,
      releasedDA:after.released,passiveDA:after.passive,totalATP:after.atp,hits:after.hits,
      loadedDA:U*sum(cells,a=>a.loaded),recycledDA:sum(items,v=>v.returned),
      producedDA:U*sum(cells,a=>a.produced),datDA:sum(cells,a=>a.received),
      finalDA:sum(items,v=>v.q),finalCytUM:sum(cells,a=>a.cyt)/cells.length,
      attempts:sum(items,v=>v.attempts),renewals:sum(items,v=>v.generation),
      pumpATP:sum(items,v=>v.pumped/coupling),p95SlotLeak:leaks[Math.ceil(.95*items.length)-1],
      endPH:sum(items,v=>cytPH-v.h/o.buffer)/items.length,endMV:sum(items,voltage)/items.length,
      maxResidual:Math.max(relativeError,check())};
    row.leakPerReleased=ratio(row.windowLeak,row.windowDA);
    row.daPerATP=ratio(row.windowDA,row.windowATP);
    if(mobilizer) Object.assign(row,mobilizer.summary(items));
    if(context.input) {
      // History and totals describe conditioning only, not the fresh probe.
      progress(.76);
      const probe=X.cycle(X.cube(1,1,X.tonic),cells,p,A.events);
      row.probeDA=sum(probe.released,q=>q);
      row.probeError=Math.abs(probe.error);
      if(!(row.probeError<1e-8)) throw Error("Unbalanced lumen probe");
      row.maxResidual=Math.max(row.maxResidual,check());
      A.contrast(row,probe,context,progress);
      row.s30PerMATP=ratio(row.contrast_ampa30*40e6,row.windowATP);
    }
    for(const [key,x] of Object.entries(row))
      if(x!==null && typeof x!=="string" && !Number.isFinite(x)) throw Error(`Invalid ${key}`);
    return {row,history,events};
  }
  return {defaults,settings,arms,arm,unbound,initial,escape,snapshot,storage,audit,run,mM,cytPH};
}
const VesicleLumen=typeof module==="undefined"?
  makeVesicleLumen(Bouton,BurstProtocol,StriatalField,DefenseAssay):
  makeVesicleLumen(require("./bouton.js"),require("./burst-protocol.js"),
    require("./striatal-field.js"),require("./defense-assay.js"));
if(typeof module!=="undefined") module.exports=VesicleLumen;
