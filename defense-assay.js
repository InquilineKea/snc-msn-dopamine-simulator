"use strict";

function makeDefenseAssay(B,X,P,D,S) {
  // Synthetic 13-arrival high-duty stimulus; freeze the same release attempts
  // across conditioning, probe and all matched arms, not the vesicle fill.
  const events=X.schedule([250,400,430,460,490,520,550,580,610,640,670,1250,1440],42);
  const sum=xs=>xs.reduce((a,b)=>a+b,0);
  const poolNames=["bulk","near","ims","matrix"];
  const labels=["target","untagged","off2","off4","off8"];
  function matrix(options={}) {
    const jobs=[];
    for(const route of ["peroxide","shuttle"]) for(const holo of [1,.4,.05])
      for(const arm of Object.keys(D.cases)) jobs.push({...options,arm,route,holo,expression:1,matrixGR:.25});
    return jobs;
  }
  function setup(dtMs=20) {
    const input=S.replay();
    const tonic=new Float64Array(1600).fill(X.tonic/(1.5+X.tonic));
    const blank=[false,true].map(tag=>S.readout(input,tag,tonic,X.tonic));
    return {input,blank,kernel:P.response(1,dtMs),dtMs};
  }

  function check(cells) {
    let worst=0;
    for(const a of cells) {
      const n=a.net;
      const scale={carbon:Math.max(1,a.received),atp:a.spent,costs:a.spent,generation:a.generated,
        thiol:n.initial,astro:2000,matrixThiol:a.startGsh*.1,cysteine:a.startCys+a.importedCys,
        reducing:a.replenished,cytP:a.replenished,matrixP:n.nnt+n.idh2,cytH:60,matrixH:n.supplyM,
        peroxide:n.peroxideMade,mao:n.mao,oxygen:n.oxygen,protons:n.respired*10,quality:n.qualityATP,
        trx:n.trxr,targets:a.dQ+a.dD,lipids:n.lipidMade};
      for(const [key,value] of Object.entries(B.audit(a))) {
        const relative=Math.abs(value)/Math.max(1,scale[key]??1);
        if(!(relative<1e-9)) throw Error(`${key} imbalance: ${value}`);
        worst=Math.max(worst,relative);
      }
    }
    return worst;
  }

  function report(cells,p) {
    const mean=f=>sum(cells.map(f))/cells.length;
    const net=key=>mean(a=>a.net[key]);
    const d=p.defense;
    const row={arm:d.arm,route:d.route,holo:p.holo,proteinBudget:d.total,expression:d.expression,
      grMatrix:d.grMatrix,grNear:d.grNear,grBulk:d.grBulk,nqoNear:p.nqoNear,sourceBias:p.sourceBias,
      shuttleFraction:d.route==="shuttle"?d.shuttle:0,susceptibility:d.susceptibility,astroSupport:d.astroSupport,
      cytNADPH:mean(a=>a.nadph),matrixNADPH:10*net("mp"),matrixNADH:10*net("mtH"),cytNADH:net("cyH"),
      D_quinone:mean(a=>a.dQ),D_DOPAL:mean(a=>a.dD),surfaceAdduct:mean(a=>a.domains.surfaceAdduct),
      nearNQO1:mean(a=>a.domains.nearReduction),GSHexport:mean(a=>a.conjugated),
      newGSH:mean(a=>a.newGsh),totalATP:mean(a=>a.spent),defenseATP:net("maintenanceATP")+mean(a=>a.gshCost),
      atpPerO2:net("oxATP")/net("oxygen"),potential_mV:-net("gradient"),maxResidual:check(cells)};
    for(const key of ["g6pd","idh1","idh2","nnt","nadhUse","transfer","pink1","lysosome","delivery","protease"])
      row[`setting_${key}`]=d[key];
    for(const [key,value] of Object.entries(d.cost)) row[`budget_${key}`]=value;
    for(const key of ["ppp","idh1","idh2","nnt","shuttle","nqoH","nqoP","trxr","prx","imported","astroGiven",
      "astroATP","mao","maoPeroxide","maoETC","oxATP","glyATP","oxygen","leak","weighted","qualityATP",
      "lipidCleared","fission","fusion","mitophagy","clearance","biogenesis","delivery","cargo","transit",
      "importATP","foldATP","proteaseATP","dynamicsATP","mitophagyATP","lysosomeATP","biogenesisATP","deliveryATP"])
      row[key]=net(key);
    for(const [j,name] of poolNames.entries()) {
      const local=k=>mean(a=>a.net.pools[j][k]/a.net.pools[j].v);
      row[`${name}_GSH`]=local("g");
      row[`${name}_GSSG`]=local("ss");
      row[`${name}_GR`]=mean(a=>a.net.pools[j].cycled);
      const potentials=cells.map(a=>D.potential(a.net.pools[j],j===3?7.8:7.2));
      row[`${name}_mV`]=potentials.includes(null)?null:sum(potentials)/cells.length;
    }
    for(const [j,t] of D.targets.entries()) for(const key of ["total","lost","replaced","active"])
      row[`${t.key}_${key}`]=mean(a=>a.net.proteins[j][key]);
    row.weightedProtein=row.weighted-row.lipids_total*10*cells[0].net.proteins[1].sensitivity/D.targets[1].reserve;
    return row;
  }

  // Compare with an otherwise identical silent fork: an aged terminal can
  // already be recovering from a previous burst when the final probe starts.
  function recovery(samples,key) {
    const low=samples.reduce((a,b)=>a[key]<b[key]?a:b);
    if(low[key]>=-1e-8) return {nadir:null,t90:null,status:"no deficit"};
    const last=samples.findLastIndex(s=>s[key]<.1*low[key]);
    const t90=samples[last+1]?.ms;
    return {nadir:low[key],t90:t90==null?null:t90-low.ms,status:t90==null?"censored":"recovered"};
  }

  function run(options,context,progress=()=>{}) {
    const {input,kernel,dtMs}=context;
    const {seconds=14400,holo=1,sourceBias=.6,...defense}=options;
    if(![1,.4,.05].includes(holo) || !(seconds>0 && seconds<=14400)) throw RangeError("Invalid exposure");
    const p=B.config(7,{defense,holo,sourceBias});
    let quinone300=null;
    const job=P.train(p,events,seconds,dtMs,kernel,(t,cells)=>{
      if(t===300000) quinone300=sum(cells.map(a=>a.dQ))/cells.length;
    });
    let step;
    while(!(step=job.next()).done) progress(step.value*.8);
    const {cells,released,relativeError,postNadir}=step.value;
    const row={...report(cells,p),seconds,dtMs,anatomy:input.synthetic?"generated":"research",
      released,relativeError,postNadir,quinone300};
    progress(.8);
    const control=structuredClone(cells[6]),samples=[];
    function record(ms,a) {
      samples.push({ms,cyt:a.nadph-control.nadph,matrix:10*(a.net.mp-control.net.mp)});
    }
    const probe=X.cycle(X.cube(1,1,X.tonic),cells,p,events,1600,(ms,a)=>{
      B.step(control,p,.001);
      record(ms,a);
    });
    row.probeError=Math.abs(probe.error);
    if(!(row.probeError<1e-9)) throw Error("Probe field imbalance");
    row.probeDA=sum(probe.released);
    row.probeATP=probe.history.at(-1)[6];
    for(let ms=1610;ms<=120000;ms+=10) {
      B.step(control,p,.01); B.step(cells[6],p,.01);
      record(ms,cells[6]);
    }
    row.maxResidual=Math.max(row.maxResidual,check([...cells,control]));
    for(const key of ["cyt","matrix"]) {
      const {nadir,t90,status}=recovery(samples,key);
      row[`${key}Deficit`]=nadir;
      row[`${key}T90_ms`]=t90;
      row[`${key}Recovery`]=status;
    }
    contrast(row,probe,context,progress);
    row.perDamage=row.weightedProtein>0?row.contrast_ampa30/row.weightedProtein:null;
    for(const [key,x] of Object.entries(row))
      if(x!==null && typeof x!=="string" && !Number.isFinite(x)) throw Error(`Invalid ${key}`);
    return row;
  }
  function contrast(row,probe,{input,blank},progress=()=>{}) {
    const deltas=probe.sensors.map((sensor,i)=>{
      progress(.85+i*.03);
      const tag=i!==1,raw=S.readout(input,tag,sensor.trace,X.tonic);
      const delta={};
      for(const key of ["ampa10","ampa30","pka","camk"]) {
        delta[key]=raw[key]-blank[+tag][key];
        row[`${labels[i]}_${key}`]=delta[key];
      }
      return delta;
    });
    for(const key of ["ampa10","ampa30","pka","camk"])
      row[`contrast_${key}`]=deltas[0][key]-Math.max(...deltas.slice(1).map(x=>x[key]));
  }
  function csv(rows) {
    const keys=Object.keys(rows[0]);
    return [keys.join(","),...rows.map(r=>keys.map(k=>r[k]??"").join(","))].join("\r\n");
  }
  return {events,matrix,setup,check,report,recovery,contrast,run,csv};
}
const DefenseAssay=typeof module==="undefined"?makeDefenseAssay(Bouton,StriatalField,BurstProtocol,TerminalDefense,SpineAssay):
  makeDefenseAssay(require("./bouton.js"),require("./striatal-field.js"),require("./burst-protocol.js"),
    require("./terminal-defense.js"),require("./spine-assay.js"));
if(typeof module!=="undefined") module.exports=DefenseAssay;
