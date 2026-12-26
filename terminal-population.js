"use strict";

function makeTerminalPopulation(B,D,N,A) {
  const U=B.units;
  const designs=["uniform","independent","aligned"];
  const traits=["occupancy","age","reserve","vesicleLeak","vmat","abundance","stability",
    "fad","importGSH","nadphSupply","replacement","deliverySeconds","astroSupport"];
  const holds={none:[],mitochondria:["occupancy","age","reserve"],storage:["vesicleLeak","vmat"],
    nqo:["abundance","stability","fad"],matrix:["importGSH","nadphSupply"],
    repair:["replacement","deliverySeconds"],astrocyte:["astroSupport"]};
  const repeats=2;

  function settings(options={}) {
    const {profiles=8,design="independent",spread=1,route="peroxide",seconds=64,
      seed=187,dtMs=20,binMs=200,hold="none"}=options;
    if(!Number.isInteger(profiles) || profiles<2 || profiles>256 ||
       !designs.includes(design) || !Object.hasOwn(holds,hold) || !(spread>=0 && spread<=1 && Number.isFinite(spread)))
      throw RangeError("Invalid terminal population");
    const o=N.settings({seed,trials:profiles*repeats,seconds,route,dtMs,binMs});
    return {...o,profiles,design,spread,hold};
  }

  // Stratify every marginal once. Aligned ranks are a stress test, not
  // an inferred correlation between genotype and organelle health.
  function population(options) {
    const o=settings(options);
    const ranks=traits.map((_,i)=>{
      const draw=N.stream(o.seed,0,10000000+(o.design==="aligned"?0:i));
      const values=Array.from({length:o.profiles},(_,j)=>
        o.design==="uniform" || holds[o.hold].includes(traits[i])?0:o.spread*((2*j+1)/o.profiles-1));
      for(let j=values.length-1;j>0;j--) {
        const k=Math.floor(draw()*(j+1));
        [values[k],values[j]]=[values[j],values[k]];
      }
      return values;
    });
    return Array.from({length:o.profiles},(_,profile)=>{
      const z=ranks.map(r=>r[profile]);
      return {profile,occupancy:.8-.16*z[0],age:.5+.4*z[1],reserve:1-.20*z[2],
        vesicleLeak:1+.4*z[3],vmat:1-.3*z[4],abundance:1-.45*z[5],stability:.75-.225*z[6],
        fad:.75-.225*z[7],importGSH:1-.65*z[8],nadphSupply:1-.55*z[9],
        replacement:1-.65*z[10],deliverySeconds:1800+900*z[11],astroSupport:1-.8*z[12]};
    });
  }

  // Replay only the neighboring seven terminals' DAT contribution. The
  // focal terminal releases its own packet and gets its own return kernel.
  function prepare(options,progress) {
    const o=settings(options),steps=o.seconds*1000/o.dtMs;
    const neighbor=new Float64Array(steps),ap=new Uint8Array(steps),fusion=new Uint8Array(steps);
    let sent=0,received=0,spikes=0,kernel;
    const {reference,v,imsV,startGSH}=N.drive(o,progress,(ms,a,response)=>{
      const j=ms/o.dtMs-1;
      if(!kernel) kernel=Float64Array.from(response.out,x=>x[0]);
      const q=a.sent-sent;
      if(q>0) {
        fusion[j]=1;
        for(let k=0;k<kernel.length && j+k<steps;k++) neighbor[j+k]-=q*kernel[k];
      }
      neighbor[j]+=a.received-received;
      if(neighbor[j]<-1e-6) throw Error("Unbalanced neighboring DAT input");
      neighbor[j]=Math.max(0,neighbor[j]);
      ap[j]=(a.apCost-spikes)/2;
      sent=a.sent; received=a.received; spikes=a.apCost;
    });
    return {o,neighbor,ap,fusion,kernel,reference,v,imsV,startGSH,cohort:population(o)};
  }

  function parameters(o,x,holo,feedback) {
    const respiratoryCapacity=x.occupancy/.8*x.reserve*(1-.25*(x.age-.5));
    const enzyme=x.abundance*x.stability*x.fad/(.75*.75);
    const p=B.config(7,{vmat:.8*x.vmat,vesicleLeak:x.vesicleLeak,respiratoryCapacity,
      holo,damage:feedback,sampledFunction:D.targets.map(()=>1),sampledDopal:0,
      defense:{route:o.route,astroSupport:x.astroSupport,delivery:1800/x.deliverySeconds}});
    const scale=p.defense.scale;
    scale.nqo*=enzyme;
    scale.import*=x.importGSH;
    scale.matrix*=x.nadphSupply;
    scale.repair*=x.replacement;
    return p;
  }

  function run(context,profile,repeat,holo,feedback) {
    const {o,cohort,neighbor,kernel,ap,fusion}=context,x=cohort[profile];
    if(!x || !Number.isInteger(profile) || ![0,1].includes(repeat) ||
       !N.activities.includes(holo) || typeof feedback!=="boolean") throw RangeError("Invalid population arm");
    const p=parameters(o,x,holo,feedback),a=B.create(p),n=a.net;
    const local=new Float64Array(kernel.length),sample=N.sampler(o);
    const dt=o.dtMs/1000,stepsPerBin=o.binMs/o.dtMs;
    const bins=o.seconds*1000/o.binMs, stride=Math.ceil(bins/40);
    const prior=D.targets.map(()=>0),lost=prior.slice();
    const timeline=[];
    let boundary,bin=0,atpSum=0;

    // Sampled loss replaces the functional readout of the mean-field
    // ledgers. Apply only completed bins, with no look-ahead or double hit.
    function update(s) {
      const elapsed=o.binMs/1000;
      for(const [i,t] of D.targets.entries()) {
        const hits=i===1?s.lipidDamage:i===2?s.hits:s[t.key];
        if(i===2) lost[i]=hits-s.replaced;
        else {
          const turnover=Math.LN2*boundary.repair*x.replacement/(3600*t.hours);
          const renewal=i<=4?boundary.delivery:0;
          lost[i]=lost[i]*Math.exp(-elapsed*(turnover+renewal))+(hits-prior[i]);
        }
        prior[i]=hits;
        p.sampledFunction[i]=1/(1+(lost[i]/(U*t.reserve))**2);
        n.proteins[i].active=feedback?p.sampledFunction[i]:1;
      }
      p.sampledDopal=s.dopal/U;
      if(bin%stride===0 || bin===bins) timeline.push({seconds:bin*elapsed,atp:a.atp,
        gsh:s.g,nadph:s.mp,hits:s.surface+s.shell+s.other+s.acAdduct,dopal:s.dopal,
        gpx4:p.sampledFunction[2],respiration:p.sampledFunction[0],sent:a.sent});
    }
    const live={
      advance(k,s) {
        if(k) update(s);
        for(let j=k*stepsPerBin;j<(k+1)*stepsPerBin;j++) {
          const slot=j%kernel.length;
          if(fusion[j]) {
            const q=B.release(a);
            for(let lag=0;lag<kernel.length;lag++) local[(j+lag)%kernel.length]+=q*kernel[lag];
          }
          B.step(a,p,dt,neighbor[j]+local[slot],ap[j]);
          local[slot]=0;
          boundary=sample((j+1)*o.dtMs,a);
          atpSum+=a.atp;
        }
        bin=k+1;
        return boundary;
      },
      finish(s) {
        update(s);
        if(prior.reduce((v,y)=>v+y,0)!==s.dopal+s.surface+s.shell+s.other+s.acAdduct+s.lipidDamage)
          throw Error("Target hits do not balance");
      }
    };
    const row=N.simulate({...context,p,live},profile*repeats+repeat,holo);
    const residual=A.check([a]);
    const functional=Object.fromEntries(D.targets.map((t,i)=>[`${t.key}Remaining`,p.sampledFunction[i]]));
    return {row:{...row,...x,repeat,feedback:+feedback,respiratoryCapacity:p.respiratoryCapacity,
      effectiveNQO1:p.defense.scale.nqo*holo,meanATP:atpSum/ap.length,minATP:a.minATP,finalATP:a.atp,
      released:a.sent,returned:a.received,qualityATP:n.qualityATP,delivered:n.delivery,importGSHFlux:n.imported,
      astroGiven:n.astroGiven,continuousQ:a.dQ*U,continuousDopal:a.dD*U,
      cytGSH:a.gsh,weightedHits:D.targets.reduce((v,t,i)=>v+(i===1?0:10*prior[i]/t.reserve),0),
      residual,...functional},timeline};
  }

  function block(context,profile) {
    const output=[];
    for(let r=0;r<repeats;r++) for(const feedback of [false,true])
      for(const h of N.activities) output.push(run(context,profile,r,h,feedback));
    return output;
  }

  const mean=xs=>xs.reduce((a,b)=>a+b,0)/xs.length;
  const variance=xs=>{
    const m=mean(xs);
    return xs.reduce((v,x)=>v+(x-m)**2,0)/(xs.length-1);
  };
  function estimate(xs) {
    return {mean:mean(xs),se:Math.sqrt(variance(xs)/xs.length)};
  }

  function summarize(rows) {
    const o=settings(rows[0]),count=o.profiles;
    if(rows.length!==count*repeats*6) throw Error("Incomplete profile set");
    const lookup=new Map(rows.map(r=>[[r.profile,r.repeat,r.holo,r.feedback].join("/"),r]));
    const pairs=(h,f)=>Array.from({length:count},(_,i)=>[0,1].map(r=>{
      const row=lookup.get([i,r,h,f].join("/")),base=lookup.get([i,0,1,0].join("/"));
      if(!row || !base || row.seed!==o.seed || row.highCut!==rows[0].highCut ||
        row.seconds!==o.seconds || row.design!==o.design || row.route!==o.route || row.hold!==o.hold ||
        traits.some(k=>row[k]!==base[k])) throw Error("Mismatched profiles");
      return row;
    }));
    const groups=[];
    for(const feedback of [0,1]) for(const holo of N.activities) {
      const data=pairs(holo,feedback),flat=data.flat(),control=pairs(holo,0),wt=pairs(1,feedback);
      const q=flat.map(x=>x.quinone).sort((a,b)=>a-b);
      const means=data.map(pair=>mean(pair.map(x=>x.quinone)));
      const within=mean(data.map(pair=>variance(pair.map(x=>x.quinone))));
      const between=variance(means)-within/repeats;
      const high=x=>x.quinone>=x.highCut;
      const diff=(other,key)=>estimate(data.map((pair,i)=>mean(pair.map((x,j)=>x[key]-other[i][j][key]))));
      groups.push({holo,feedback,mean:mean(q),p95:q[Math.ceil(q.length*.95)-1],max:q.at(-1),
        high:flat.filter(high).length,both:data.filter(pair=>pair.every(high)).length,
        lowGPX4:flat.filter(x=>x.minGPX4<.95).length,lowGSH:flat.filter(x=>x.longestLow>=1).length,
        meanATP:mean(flat.map(x=>x.meanATP)),released:mean(flat.map(x=>x.released)),
        within,between,repeatability:between+within>0?between/(between+within):null,
        vsWT:diff(wt,"quinone"),vsOff:diff(control,"quinone"),releaseVsOff:diff(control,"released")});
    }
    const interaction=estimate(Array.from({length:count},(_,i)=>mean([0,1].map(r=>{
      const q=(h,f)=>lookup.get([i,r,h,f].join("/")).quinone;
      return (q(.05,1)-q(1,1))-(q(.05,0)-q(1,0));
    }))));
    return {options:o,highCut:rows[0].highCut,groups,interaction,
      maxResidual:Math.max(...rows.map(x=>x.residual))};
  }
  return {traits,designs,repeats,settings,population,prepare,parameters,run,block,summarize};
}
const TerminalPopulation=typeof module==="undefined"?
  makeTerminalPopulation(Bouton,TerminalDefense,MolecularNoise,DefenseAssay):
  makeTerminalPopulation(require("./bouton.js"),require("./terminal-defense.js"),
    require("./molecular-noise.js"),require("./defense-assay.js"));
if(typeof module!=="undefined") module.exports=TerminalPopulation;
