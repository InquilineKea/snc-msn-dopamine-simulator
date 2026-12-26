"use strict";

function makePoreMobilization(B,L,A) {
  // Effective sites, not measured luminal concentrations. The matched
  // resting Kd separates differences in kinetics from starting inventory.
  const profiles={
    ATP:{tau:.15,pH:.65,competition:90},
    polyP:{tau:.6,pH:.3,competition:30},
    protein:{tau:1.5,pH:1,competition:60}
  };
  const defaults={seed:187,seconds:64,initialDA:8000,sites:10000,bufferType:"mixed",
    pHFactor:10,screen:1,weak:false,openMs:.6,flickers:3,gapMs:.2,dilation:1,
    ionMs:.3,clearMs:200,ionCost:1/3,kinetics:1,stepUs:5};
  const ranges={pHFactor:[.01,100],screen:[0,2],openMs:[.05,3],flickers:[1,6],
    gapMs:[0,1],dilation:[0,2],ionMs:[.05,5],clearMs:[10,2000],ionCost:[0,1],
    kinetics:[.1,10],stepUs:[1,10]};
  const ratio=(x,y)=>y>0?x/y:null;
  const fraction=x=>-Math.expm1(-x);
  function settings(options={}) {
    const o=Object.fromEntries(Object.keys(defaults).map(k=>[k,options[k]??defaults[k]]));
    for(const [key,[lo,hi]] of Object.entries(ranges))
      if(!Number.isFinite(o[key]) || o[key]<lo || o[key]>hi) throw RangeError(`Invalid ${key}`);
    if(!Number.isInteger(o.flickers) || typeof o.weak!=="boolean" ||
      !["mixed",...Object.keys(profiles)].includes(o.bufferType)) throw RangeError("Invalid pore design");
    const base=L.settings({...o,poreMs:o.openMs,kd:o.weak?400:80});
    return {...base,...o};
  }
  function design(options={},mode="pair") {
    const o=settings(options),single={flickers:1,dilation:0},fixed={pHFactor:1,screen:0};
    const make=(condition,changes)=>({...settings({...o,...changes}),condition});
    const pair=(label,changes)=>[make(`${label} fixed`,{...changes,...fixed}),make(`${label} switch`,changes)];
    switch(mode) {
      case "pair": return pair(o.bufferType,{});
      case "chemistry": return [make("Fixed",fixed),make("pH only",{screen:0}),make("Ions only",{pHFactor:1}),
        make("Switch",{}),make("Opposite pH",{pHFactor:1/o.pHFactor}),make("Weak",{...fixed,weak:true})];
      case "geometry": return [...pair("Single",single),...pair("Flicker",{dilation:0}),
        ...pair("Dilate",{flickers:1}),...pair("Combined",{})];
      case "buffers": return ["ATP","polyP","protein","mixed"].flatMap(bufferType=>pair(bufferType,{bufferType}));
      case "output": return [make("Switch",{}),...[2,2.2,2.4,2.6,2.8,3].map(openMs=>
        make(`Fixed ${openMs} ms`,{...fixed,openMs}))];
      default: throw RangeError("Unknown comparison");
    }
  }

  function model(o,record=false) {
    const types=o.bufferType==="mixed"?Object.keys(profiles):[o.bufferType];
    const pools=types.map(key=>({key,...profiles[key],size:o.sites/types.length}));
    const restKd=o.kd*Math.exp(-o.attraction/26.7);
    const events=[];
    const active=o.screen!==0 || o.pHFactor!==1;
    const logFactor=Math.log(o.pHFactor);
    // Incoming salt represents charge-balanced pairs. Reduced electrostatic
    // attraction and competition by the cation each increase apparent Kd.
    function dissociation(pool,pH,excess) {
      const alkaline=Math.max(0,pH-5.5)/1.7;
      const screen=o.screen*(1-Math.sqrt(50/(50+excess)));
      return restKd*Math.exp(logFactor*pool.pH*alkaline+o.attraction/26.7*screen)*
        (1+o.screen*excess/pool.competition);
    }
    // Solve f + sum N_i*f/(K_i+f) = q. Starting from zero on this
    // increasing concave function keeps Newton iterates below the root.
    function shared(q) {
      if(q<=0) return 0;
      if(pools.length===1) return L.unbound(q,pools[0].available,pools[0].K);
      let f=0;
      for(let j=0;j<24;j++) {
        let error=q-f,slope=1;
        for(const p of pools) {
          const r=p.available/(p.K+f);
          error-=r*f; slope+=r*p.K/(p.K+f);
        }
        if(Math.abs(error)<1e-10) return f;
        f+=error/slope;
      }
      throw Error("Binding equilibrium failed");
    }
    function free(v) {
      const factor=v.volume/L.mM;
      if(!active || (v.h>=1.7*o.buffer && !v.salt)) return L.unbound(v.q,o.sites,restKd*factor);
      const pH=L.cytPH-v.h/o.buffer;
      for(const p of pools) {
        p.available=p.size;
        p.K=dissociation(p,pH,v.salt/factor)*factor;
      }
      return shared(v.q);
    }

    function simulate(start,trace=false) {
      const {totalDA,volume,prePH,preSaltMM,ca}=start;
      const factor=volume/L.mM,activation=ca/(4+ca);
      const series=[],parts=[];
      let q=totalDA,f=0,pH=prePH,ions=preSaltMM,elapsed=0,open=0,integral=0,early=0;
      let peak=0,maxResidual=0,radius=1;
      for(const p of pools) {
        p.available=p.size; p.K=factor*dissociation(p,pH,ions);
      }
      f=shared(q);
      for(const p of pools) p.bound=p.size*f/(p.K+f);
      const startFree=f;
      function point(index,phase,rate) {
        if(!trace) return;
        const r={ms:elapsed,index,phase,pH,excessMM:ions,radius,freeDA:f,outDA:totalDA-q,
          rateDAperMs:rate,ATPbound:0,polyPbound:0,proteinBound:0};
        for(const p of pools) r[p.key==="protein"?"proteinBound":p.key+"bound"]=p.bound;
        series.push(r);
      }
      point(0,"start",0);
      function advance(duration,index,isOpen) {
        if(!duration) return;
        const n=Math.ceil(duration*1000/o.stepUs),dt=duration/n;
        for(let j=0;j<n;j++) {
          // Open time, not elapsed time, controls radius. Equal cumulative
          // open time therefore gives the same aperture history across gaps.
          radius=isOpen?1+o.dilation*activation*fraction((open+dt/2)/.1):0;
          const exposure=radius*radius*dt;
          integral+=exposure;
          const out=f*fraction(1.6*exposure/volume);
          q-=out;
          pH+=(L.cytPH-pH)*fraction(exposure/.4);
          ions+=(100-ions)*fraction(exposure/(o.ionMs*volume));
          if(elapsed<.2) early+=out*Math.min(1,(.2-elapsed)/dt);
          peak=Math.max(peak,out/dt);
          // Backward Euler for dB_i/dt = kon_i*f*(N_i-B_i)-koff_i*B_i.
          // All classes compete for ONE free pool, including while closed.
          let left=q;
          for(const p of pools) {
            const kon=1/(restKd*p.tau*o.kinetics),d=1+dt*kon*dissociation(p,pH,ions);
            p.retained=p.bound/d;
            p.available=p.size-p.retained; p.K=factor*d/(dt*kon);
            left-=p.retained;
          }
          f=shared(left);
          let check=q-f;
          for(const p of pools) {
            p.bound=p.retained+p.available*f/(p.K+f);
            check-=p.bound;
          }
          maxResidual=Math.max(maxResidual,Math.abs(check)/Math.max(1,q));
          elapsed+=dt;
          if(isOpen) open+=dt;
          point(index,isOpen?"open":"gap",out/dt);
        }
      }
      for(let i=1;i<=o.flickers;i++) {
        if(i>1) advance(o.gapMs,i,false);
        const before=q,available=f;
        advance(o.openMs/o.flickers,i,true);
        if(trace) parts.push({index:i,freeBefore:available,outDA:before-q,retainedDA:q,pH,excessMM:ions});
      }
      if(!(maxResidual<1e-8 && q>=0 && f>=0 && f<=q+1e-8)) throw Error("Pore DA imbalance");
      return {series,parts,out:totalDA-q,retained:q,startFree,endFree:f,peak,early,postPH:pH,postSaltMM:ions,
        vent:(pH-prePH)*o.buffer,areaMs:integral,elapsed,maxResidual};
    }
    const init=L.initial(o);
    const initialState=ca=>({totalDA:o.initialDA,volume:init.volume,prePH:o.initialPH,preSaltMM:0,ca});
    let worst=0,windowIons=0,windowPeak=0,windowEarly=0,windowArea=0,windowN=0;
    let burst=0,quiet=0,burstN=0,quietN=0;
    function reset(v) {
      if(v.salt==null) {
        v.saltIn=0; v.saltOut=0; v.ionATP=0;
      } else v.saltOut+=v.salt;
      v.salt=0;
    }
    function open(v,ca,ms) {
      const start={totalDA:v.q,volume:v.volume,prePH:L.cytPH-v.h/o.buffer,preSaltMM:v.salt*L.mM/v.volume,ca};
      const r=simulate(start);
      r.vent=Math.min(v.h,r.vent);
      const incoming=(r.postSaltMM-start.preSaltMM)*v.volume/L.mM;
      v.saltIn+=incoming; v.salt+=incoming;
      worst=Math.max(worst,r.maxResidual);
      if(ms>=(o.seconds-64)*1000 && ms<o.seconds*1000) {
        windowN++; windowIons+=incoming; windowPeak+=r.peak; windowEarly+=r.early; windowArea+=r.areaMs;
        if(ca>=2) { burst+=r.out; burstN++; }
        else { quiet+=r.out; quietN++; }
        if(record) events.push({...start,ms,bouton:v.bouton+1,slot:v.slot+1,generation:v.generation+1,
          outDA:r.out,retainedDA:r.retained,postPH:r.postPH,postSaltMM:r.postSaltMM,peak:r.peak,early:r.early});
      }
      return r;
    }
    function recover(v,dt) {
      if(!v.salt) return 0;
      const cleared=v.salt<1e-8?v.salt:v.salt*fraction(1000*dt/o.clearMs);
      v.salt-=cleared; v.saltOut+=cleared;
      v.ionATP+=cleared*o.ionCost;
      return cleared*o.ionCost;
    }
    function audit(items) {
      for(const v of items) worst=Math.max(worst,Math.abs(v.saltIn-v.saltOut-v.salt)/Math.max(1,v.saltIn));
      if(!(worst<1e-8)) throw Error("Ion exchange imbalance");
      return worst;
    }
    function summary(items) {
      if(windowN!==160) throw Error("Incomplete pore window");
      return {meanPeak:windowPeak/windowN,meanEarly:windowEarly/windowN,meanAreaMs:windowArea/windowN,
        burstDA:ratio(burst,burstN),quietDA:ratio(quiet,quietN),burstN,quietN,
        windowIons,ionATP:items.reduce((n,v)=>n+v.ionATP,0)};
    }
    return {reset,free,simulate,initialState,initialPacket:simulate(initialState(0)).out,
      open,recover,audit,summary,events};
  }

  function resting(o,dtMs) {
    const m=model(o),p=B.config(7,{defense:{},sourceBias:.6,vmat:.8*o.vmat,storage:L.storage(o,false,m)});
    const cells=Array.from({length:8},()=>B.create(p));
    for(let ms=0;ms<16000;ms+=dtMs) for(const a of cells) B.step(a,p,dtMs/1000);
    const items=cells.flatMap(a=>a.store.items);
    const restResidual=Math.max(...cells.map(a=>L.audit(a,o)),m.audit(items),A.check(cells));
    return {restResidual,restATP:B.units*cells.reduce((n,a)=>n+a.spent,0),
      restLeak:items.reduce((n,v)=>n+v.passive,0),
      restFreeMM:items.reduce((n,v)=>n+L.mM*m.free(v)/v.volume,0)/items.length};
  }
  function run(options,context,progress=()=>{},record=false) {
    const o=settings(options),m=model(o,record),rest=resting(o,context.dtMs);
    const {row}=L.run(o,context,progress,false,m);
    const {arm,exchangeMs,poreMs,...data}=row;
    const inputs=Object.fromEntries(Object.keys(defaults).map(key=>[key,o[key]]));
    return {row:{condition:options.condition??"Custom",...inputs,...data,...rest,
      maxResidual:Math.max(rest.restResidual,row.maxResidual)},events:m.events};
  }
  return {defaults,settings,design,model,run,profiles};
}
const PoreMobilization=typeof module==="undefined"?makePoreMobilization(Bouton,VesicleLumen,DefenseAssay):
  makePoreMobilization(require("./bouton.js"),require("./vesicle-lumen.js"),require("./defense-assay.js"));
if(typeof module!=="undefined") module.exports=PoreMobilization;
