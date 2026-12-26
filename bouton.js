"use strict";

function makeBouton(rates,kinetics,defense) {

const volume = 0.18 * 0.70;
const cmol = 1.6605e-3;
const units = volume / cmol; // molecules per cytosolic uM, including DA equivalents
const packet = 10000, capacity = 12 * packet / units;
const scale = 729 / 76 / volume;
const regimes = {
  1: {},
  2: { thiol: 0.5, cys: 0.5 },
  3: { vmat: 0.75 },
  4: { ppp: 0.5 },
  5: { iron: 4 },
  6: { aldh: 0.5 },
  7: { thiol: 0.7, vmat: 0.8, iron: 2, high: true }
};
const base = { ...kinetics.defaults, vmat: 1, aldh: 1, iron: 1, thiol: 1, ppp: 1, high: false,
  holo: 1, wt: 1, th: 1, damage: true, leakH: 7.5, oxidation: 0.001 };

function config(regime, modifiers = {}) {
  if (!regimes[regime]) throw RangeError("Unknown stress regime");
  const p={ ...base, ...regimes[regime], ...modifiers, regime };
  if(p.defense) {
    p.defense=defense.plan(p.defense);
    p.microdomains=true;
    p.nqoNear=p.defense.nqoNear;
  }
  return p;
}
const sat = (x,km) => x/(x+km);
const frac = x => -Math.expm1(-x);
const pools = ["cyt","ves","dopal","daq","amino","leuko","dopac","exported","dD","dQ"];
const carbon = a => pools.reduce((v,key)=>v+a[key],0);
// Compensate the largest pools: long trains transfer very small increments
// to and from stores of thousands of uM. Never correct from a target balance.
function add(a,key,amount) {
  const y=amount-a.roundoff[key], next=a[key]+y;
  a.roundoff[key]=(next-a[key])-y;
  a[key]=next;
}
function create(p) {
  const a = { cyt:2.65,ves:capacity*.8,dopal:.5,daq:0,amino:0,leuko:0,dopac:0,
    exported:0,dD:0,dQ:0,produced:0,received:0,sent:0,atp:2500,ca:0,peroxide:0,
    ...kinetics.initialize(p,2000*p.thiol),nadph:100,nadp:0,
    nqo:0,cycle:0,gr:0,replenished:0,generated:0,spent:0,loaded:0,peakQ:0,
    minATP:2500,peakCyt:0,keff:0,mitoDamage:0,pmca:0,ncx:0,serca:0,apCost:0,
    datCost:0,pumpCost:0,maintenance:0,gshCost:0 };
  if(p.storage) {
    a.store=p.storage.create();
    a.ves=a.store.initial;
  }
  a.initial=carbon(a);
  if(p.defense) a.net=defense.create(a,p);
  a.roundoff = Object.fromEntries(Object.keys(a).map(k=>[k,0]));
  return a;
}
function release(a) {
  let q;
  if(a.store?.fuse) q=a.store.fuse(a.ca);
  else if(a.store) {
    const s=a.store, fraction=(1-.4*s.old)/s.count;
    q=a.ves*units*fraction;
    const vented=s.h*fraction;
    s.h-=vented; s.vented+=vented; s.attempts++;
    const worn=(1-s.old)*s.wear/s.count;
    s.worn+=worn; s.old+=worn;
  } else q=packet*Math.min(1,a.ves/capacity);
  add(a,"ves",-q/units);
  add(a,"sent",q);
  return q;
}
function returnDAT(a,molecules) {
  add(a,"cyt",molecules/units);
  add(a,"received",molecules);
  a.peakCyt = Math.max(a.peakCyt,a.cyt);
}

// Substrate-capped two-electron and one-electron paths. An optional DAQ
// return consumes NADPH even though the DA moiety can subsequently reoxidize.
function redox(a,p,dt,mao=0) {
  if(a.net) return oxidation(a,p,dt,defense.prepare(a,p,dt,mao));
  const supply = Math.min(a.nadp,dt*2*p.ppp*sat(a.nadp,5));
  a.nadp-=supply; a.nadph+=supply; a.replenished+=supply;
  const gpx = Math.min(a.gsh/2,a.peroxide*frac(dt*.4*a.gsh/2000));
  a.gsh-=2*gpx; a.gssg+=gpx; a.peroxide-=gpx;
  a.peroxide*=Math.exp(-dt*.1);
  const gr = Math.min(a.gssg,a.nadph,dt*2*sat(a.gssg,1)*sat(a.nadph,10));
  a.gsh+=2*gr; a.gssg-=gr; a.gr+=gr; a.nadph-=gr; a.nadp+=gr;
  return oxidation(a,p,dt,a.nadph);
}

function oxidation(a,p,dt,available) {
  const oxid = a.cyt*frac(p.oxidation*p.iron*dt);
  add(a,"cyt",-oxid);
  const b=kinetics.compete(a,p,a.daq,oxid,a.amino,a.leuko,p.wt*p.holo*(p.defense?.scale.nqo??1),available,dt);
  a.keff=b.kQ;
  a.daq+=oxid-b.gsDA-b.cys-b.asc-b.reducedQ-b.protein-b.cyclized;
  add(a,"cyt",b.asc+b.reducedQ);
  a.dQ+=b.protein+b.adduct;
  a.leuko+=b.cyclized+b.reducedAC-b.reoxidized;
  a.amino+=b.reoxidized-b.reducedAC-b.gsAC-b.rearranged-b.adduct;
  add(a,"exported",b.gsDA+b.cys+b.gsAC+b.rearranged);
  a.peakQ=Math.max(a.peakQ,a.daq);
  const load=b.reducedQ+b.reducedAC;
  const fromH=a.net && available ? load*(a.net.cyH*p.defense.nadhUse/available) : 0;
  if(a.net) { a.net.cyH-=fromH; a.net.nqoH+=fromH; a.net.nqoP+=load-fromH; }
  a.nadph-=load-fromH; a.nadp+=load-fromH; a.nqo+=load;
  // Effective semiquinone cycle returns the carbon to quinone. Two
  // one-electron turns use one NADPH and generate one peroxide equivalent.
  const turns=Math.min(2*a.nadph,.05*p.iron*dt*(a.daq+a.amino));
  a.nadph-=turns/2; a.nadp+=turns/2; a.cycle+=turns;
  if(a.net) return defense.finish(a,p,dt,b,oxid,turns);
  a.peroxide+=oxid+turns/2+b.reoxidized;
  return kinetics.turnover(a,p,dt);
}

// Concentrations in cytosolic uM; dt in seconds. AP and Ca costs are local
// loads, not an allocation of the distant SNc soma to this varicosity.
function step(a,p,dt,uptake=0,ap=0) {
  returnDAT(a,uptake);
  const made=.0075*scale*p.th*dt/(1+a.cyt/rates.kiCda);
  add(a,"cyt",made); add(a,"produced",made);
  const store=a.store;
  const leak=store?p.storage.prepare(a,dt,rates.kout):a.ves*frac(rates.kout*(p.vesicleLeak??1)*dt);
  add(a,"ves",-leak); add(a,"cyt",leak);
  const burden=p.sampledDopal??a.dD;
  const injury=p.damage ? burden/(100+burden) : 0;
  let loaded;
  if(store?.load) {
    loaded=store.load(a.cyt,dt*scale*rates.vmaxMAT*p.vmat*(1-.5*injury),rates.kMAT);
  } else {
    const gradient=store?store.h/store.buffer:sat(a.atp,250);
    const limit=store?store.ceiling:capacity;
    // Solve L = dt * Vmax * (C-L)/(Km+C-L) at the post-pump concentration.
    // Clipping an explicit flux to C otherwise drains every last molecule at
    // coarse steps and makes oxidation spuriously disappear.
    const maxLoad=dt*scale*rates.vmaxMAT*p.vmat*gradient*(1-.5*injury)*
      Math.min(1,(limit-a.ves)/(.2*limit));
    const b=a.cyt+rates.kMAT+maxLoad;
    loaded=Math.min(limit-a.ves,store?store.h/2:Infinity,
      2*maxLoad*a.cyt/(b+Math.sqrt(b*b-4*maxLoad*a.cyt)));
    if(store) store.h-=2*loaded;
  }
  add(a,"cyt",-loaded); add(a,"ves",loaded); a.loaded+=loaded;
  const mao=Math.min(a.cyt,dt*scale*(rates.vmaxMAOA*sat(a.cyt,rates.kMAOA)+rates.vmaxMAOB*sat(a.cyt,rates.kMAOB)));
  add(a,"cyt",-mao); a.dopal+=mao;
  if(!a.net) a.peroxide+=mao;
  const cleared=Math.min(a.dopal,dt*scale*rates.vmaxALDH*p.aldh*sat(a.dopal,rates.kALDH));
  a.dopal-=cleared; add(a,"dopac",cleared);
  const captured=a.dopal*frac(.001*dt);
  a.dopal-=captured; a.dD+=captured;
  const beforeQ=a.dQ, beforeSurface=a.domains?.surfaceAdduct;
  const synthesis=redox(a,p,dt,mao);

  a.ca+=5*ap;
  const clearedCa=a.ca*frac(dt/.06);
  a.ca-=clearedCa;
  const pmca=.50*clearedCa, ncx=.25*clearedCa, serca=.25*clearedCa/2;
  const spike=2*ap, dat=uptake/units*(2/3);
  const pump=store?store.stepATP:(2*loaded+p.leakH*p.vmat*dt)/2.5;
  const defenseCost=dt*(p.thiol+p.wt)*(a.net?p.defense.total/100:1);
  const maintenance=dt*(3+p.vmat+p.aldh)+defenseCost;
  let generation,quality=0;
  if(a.net) {
    a.net.maintenanceATP+=defenseCost;
    const surface=a.domains.surfaceAdduct-beforeSurface;
    quality=defense.quality(a,p,dt,surface,a.dQ-beforeQ-surface,captured);
    generation=defense.energy(a,dt);
  } else {
    a.mitoDamage=p.damage ? (a.dD+a.dQ)/(200+a.dD+a.dQ) : 0;
    generation=dt*(160*(1-a.mitoDamage)+40)*(1-a.atp/3000);
  }
  const used=spike+pmca+ncx+serca+dat+pump+maintenance+2*synthesis+quality;
  a.atp+=generation-used;
  if (!(a.atp>=0 && a.atp<=3000 && a.gsh>=0 && a.nadph>=0 && a.daq>=-1e-12))
    throw Error("Budget infeasible: reduce dt or check the stress regime");
  a.generated+=generation; a.spent+=used; a.apCost+=spike; a.datCost+=dat;
  a.pmca+=pmca; a.ncx+=ncx; a.serca+=serca; a.gshCost+=2*synthesis;
  a.pumpCost+=pump; a.maintenance+=maintenance;
  a.minATP=Math.min(a.minATP,a.atp);
}
function audit(a) {
  return {
    carbon:(carbon(a)-a.initial-a.produced)*units+a.sent-a.received,
    ...kinetics.balance(a),
    ...kinetics.fieldBalance(a,a.daq),
    cofactor:a.nadph+a.nadp-100,
    reducing:a.nadph-100-a.replenished+a.gr+a.nqo+a.cycle/2,
    atp:a.atp-2500-a.generated+a.spent,
    costs:a.spent-a.apCost-a.pmca-a.ncx-a.serca-a.datCost-a.pumpCost-a.maintenance-a.gshCost-(a.net?.qualityATP??0),
    ...(a.net?defense.audit(a):{})
  };
}
return {volume,units,cmol,packet,capacity,regimes,config,create,carbon,release,returnDAT,redox,step,audit};
}
const Bouton=typeof module==="undefined"?makeBouton(PathwayData.rates,RedoxKinetics,TerminalDefense):
  makeBouton(require("./sources/pathway-data.js").rates,require("./redox-kinetics.js"),require("./terminal-defense.js"));
if(typeof module!=="undefined") module.exports=Bouton;
