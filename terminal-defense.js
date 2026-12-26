"use strict";

// All pool inventories and flux integrals are uM equivalents in one bouton
// cytosolic volume. Divide by v only for local concentrations and kinetics.
function makeTerminalDefense() {
  const sat = (x, k) => x / (x + k);
  const fraction = x => -Math.expm1(-x);
  const cases = { A: "Reference", B: "Matrix GR", C: "Cytosolic GR", D: "Near NQO1",
    E: "GSH import", F: "Matrix NADPH", G: "GSH synthesis", H: "Matrix thioredoxin", I: "Protein replacement" };
  // Budget units, not measured protein masses. B-D redistribute; E-I buy
  // five units by reducing every other class proportionally.
  const baseline = { gr: 20, nqo: 10, import: 10, matrix: 15, synthesis: 15, trx: 10, repair: 20 };
  const purchases = { E: "import", F: "matrix", G: "synthesis", H: "trx", I: "repair" };
  const targets = [
    // key, hours half-life, ATP equivalents, reserve uM, sensitivity range,
    // fractional attribution of surface / other quinone / DOPAL injury
    ["respiration", 36, 2200, 12, .5, 2, .23, .11, .15],
    ["lipids",       8,   40,  6, .4, 2.5, 0, 0, 0],
    ["gpx4",        18,  800,  4, .3, 3, .12, .08, .04],
    ["chaperones",  30, 2600,  9, .6, 1.8, .18, .19, .22],
    ["mitofilin",   72, 3000,  8, .5, 2.2, .23, .07, .06],
    ["parkin",      24, 1800,  7, .4, 2.4, .18, .27, .25],
    ["gcase",       48, 2100, 11, .5, 2.6, .06, .28, .28]
  ].map(([key,hours,cost,reserve,low,high,surface,bulk,dopal]) =>
    ({key,hours,cost,reserve,low,high,surface,bulk,dopal}));
  const defaults = { arm:"A", route:"peroxide", shuttle:0.65, expression:1, matrixGR:0.25,
    nearGR:0.1, astroSupport:1, g6pd:1, idh1:1, idh2:1, nnt:1, transfer:1, nadhUse:0.5,
    susceptibility:0, pink1:1, lysosome:1, delivery:1, protease:1 };

  function plan(options={}) {
    const p={...defaults,...options};
    if(!Object.hasOwn(cases,p.arm) || !["peroxide","shuttle"].includes(p.route)) throw RangeError("Invalid defense protocol");
    for(const key of Object.keys(defaults)) {
      if(typeof defaults[key]!=="number") continue;
      const bounded=["matrixGR","nearGR","shuttle","nadhUse","susceptibility"].includes(key);
      if(!Number.isFinite(p[key]) || p[key]<(key==="susceptibility"?-1:0) || p[key]>(bounded?1:4))
        throw RangeError(`Invalid ${key}`);
    }
    const cost={...baseline}, buy=purchases[p.arm];
    if(buy) for(const key of Object.keys(cost)) {
      if(key===buy) cost[key]+=5;
      else cost[key]*=1-5/(100-baseline[buy]);
    }
    cost.gr*=p.expression;
    const total=Object.values(cost).reduce((a,b)=>a+b,0);
    const scale=Object.fromEntries(Object.keys(cost).map(k=>[k,cost[k]/baseline[k]]));
    const share=p.arm==="B" ? .6 : p.arm==="C" ? .05 : p.matrixGR;
    const max=2*scale.gr;
    return {...p,total,cost,scale,grMatrix:max*share,grNear:max*(1-share)*p.nearGR,
      grBulk:max*(1-share)*(1-p.nearGR),nqoNear:p.arm==="D"?8:1};
  }

  function pool(v,gsh,gr) {
    return {v,g:gsh*v,ss:0,h:0,gr,cycled:0,gpx:0};
  }
  function create(a,p) {
    const d=p.defense;
    const v=a.domains.weight.slice(0,a.domains.near).reduce((x,y)=>x+y,0);
    const g=a.startGsh;
    const pools=[pool(1-v,g,d.grBulk),pool(v,g,d.grNear),pool(.02,g,0),pool(.1,g,d.grMatrix)];
    const proteins=targets.map(t=>({lost:0,total:0,replaced:0,active:1,
      sensitivity:d.susceptibility<0?t.low**-d.susceptibility:t.high**d.susceptibility}));
    return {pools,proteins,astro:pool(.5,4000,0),astroMade:0,astroGiven:0,astroATP:0,
      initial:g*1.12,imported:0,matrixLoss:0,nearUsed:0,bulkUsed:0,
      mp:10,cyH:60,mtH:70,thioredoxin:2,ppp:0,idh1:0,idh2:0,shuttle:0,nnt:0,
      supplyH:0,supplyM:0,nqoH:0,nqoP:0,trxr:0,prx:0,lipid:0,lipidMade:0,lipidCleared:0,
      mao:0,maoPeroxide:0,maoETC:0,oxidized:0,peroxideMade:0,otherRemoval:0,
      gradient:135,leak:0,respired:0,oxygen:0,oxATP:0,glyATP:0,
      weighted:0,fragment:0,cargo:0,vacant:0,transit:0,pink:0,
      fission:0,fusion:0,mitophagy:0,clearance:0,biogenesis:0,delivery:0,
      importATP:0,foldATP:0,proteaseATP:0,dynamicsATP:0,mitophagyATP:0,
      lysosomeATP:0,biogenesisATP:0,deliveryATP:0,qualityATP:0,maintenanceATP:0};
  }

  // Exact two-volume exchange. Equal/opposite transfers, even for dt >> tau.
  function mix(x,y,key,amount) {
    const q=(x[key]*y.v-y[key]*x.v)/(x.v+y.v)*amount;
    x[key]-=q; y[key]+=q;
  }
  function prepare(a,p,dt,mao) {
    const n=a.net,d=p.defense,[c,r,i,m]=n.pools;
    const psi=n.gradient/150, capacity=(1-n.vacant-n.transit-n.cargo)*(p.respiratoryCapacity??1);
    const headroom=dt*64*capacity*n.proteins[0].active*Math.min(1,4*(1-psi));
    const routed=d.route==="shuttle"?Math.min(mao*d.shuttle,headroom):0;
    const direct=mao-routed;
    n.mao+=mao; n.maoETC+=routed; n.maoPeroxide+=direct;
    r.h+=direct; n.peroxideMade+=direct;
    n.headroom=headroom-routed; n.routed=routed;
    const fast=fraction(400*dt), pore=fraction(25*dt);
    mix(c,r,"g",fast); mix(c,r,"ss",fast); mix(c,r,"h",fast);
    mix(r,i,"g",pore); mix(r,i,"ss",pore); mix(r,i,"h",pore);
    mix(i,m,"h",fraction(1.2*dt));

    // Open substrate supply. Oxidized cofactors = total less reduced pool.
    const cytSupply=Math.min(100-a.nadph,dt*(1.5*p.ppp*d.g6pd+.5*d.idh1)*sat(100-a.nadph,5));
    const fromPPP=cytSupply*(1.5*p.ppp*d.g6pd)/(1.5*p.ppp*d.g6pd+.5*d.idh1 || 1);
    n.ppp+=fromPPP; n.idh1+=cytSupply-fromPPP; a.nadph+=cytSupply;
    const idh=Math.min(10-n.mp,dt*.35*d.idh2*d.scale.matrix*sat(10-n.mp,.5));
    n.mp+=idh; n.idh2+=idh;
    const nh=Math.min(60-n.cyH,dt*.6*sat(60-n.cyH,2));
    const mh=Math.min(70-n.mtH,dt*90*capacity*sat(70-n.mtH,5));
    n.cyH+=nh; n.supplyH+=nh; n.mtH+=mh; n.supplyM+=mh;
    const nnt=Math.min(10-n.mp,n.mtH,n.gradient,dt*.7*d.nnt*d.scale.matrix*psi*sat(n.mtH,8)*sat(10-n.mp,.5));
    n.mtH-=nnt; n.mp+=nnt; n.nnt+=nnt; n.gradient-=nnt;
    // Isocitrate/alpha-KG transfer is in redox equivalents, never NADPH transport.
    const transfer=(a.nadph/100-n.mp/10)*fraction(d.transfer*.12*dt)/.11;
    a.nadph-=transfer; n.mp+=transfer; n.shuttle+=transfer;
    const oxidized=2-n.thioredoxin;
    const trxr=Math.min(n.mp,oxidized,dt*.6*d.scale.trx*sat(n.mp,1)*sat(oxidized,.05));
    n.mp-=trxr; n.trxr+=trxr; n.thioredoxin+=trxr;
    const prx=Math.min(n.thioredoxin,m.h*fraction(1.5*dt*n.thioredoxin/2));
    m.h-=prx; n.prx+=prx; n.thioredoxin-=prx;
    for(const x of n.pools) {
      const gpx=Math.min(x.g/2,x.h*fraction(dt*.4*x.g/(2000*x.v)));
      x.g-=2*gpx; x.ss+=gpx; x.h-=gpx; x.gpx+=gpx;
      const loss=x.h*fraction(.1*dt);
      n.otherRemoval+=loss; x.h-=loss;
      const donor=x===m?n.mp:a.nadph;
      const gr=Math.min(x.ss,donor,dt*x.gr*sat(x.ss,x.v)*sat(donor,x===m?1:10));
      x.ss-=gr; x.g+=2*gr; x.cycled+=gr;
      if(x===m) n.mp-=gr; else a.nadph-=gr;
      a.gr+=gr;
    }
    a.gsh=c.g+r.g; a.gssg=c.ss+r.ss;
    return a.nadph+n.cyH*d.nadhUse;
  }

  function finish(a,p,dt,b,oxid,turns) {
    const n=a.net,d=p.defense,[c,r,i,m]=n.pools;
    c.g-=n.bulkUsed; r.g-=n.nearUsed;
    const fromBulk=c.g+r.g>0?Math.min(c.g,b.gsAC*c.g/(c.g+r.g)):0;
    c.g-=fromBulk; r.g-=b.gsAC-fromBulk;
    c.h+=oxid+turns/2+b.reoxidized;
    n.oxidized+=oxid;
    n.peroxideMade+=oxid+turns/2+b.reoxidized;
    a.peroxide=c.h+r.h+i.h+m.h;
    a.nadp=100-a.nadph;
    a.replenished=n.ppp+n.idh1+n.idh2+n.nnt;
    // Basal loss occurs everywhere, but synthesis occurs only in the cytosol.
    const loss=fraction(dt/(3600*p.turnoverHours));
    n.matrixLoss+=m.g*loss;
    let inventory=0;
    for(const x of n.pools) {
      a.basalLoss+=x.g*loss; x.g-=x.g*loss; inventory+=x.g+2*x.ss;
    }
    const supply=Math.min(n.astro.g,dt*p.cys*p.cysteineCap*d.astroSupport,
      Math.max(0,a.startCys-a.freeCys));
    n.astro.g-=supply; n.astroGiven+=supply; a.importedCys+=supply; a.freeCys+=supply;
    const refill=Math.min(Math.max(0,2000-n.astro.g),dt*.05*d.astroSupport);
    n.astro.g+=refill; n.astroMade+=refill; n.astroATP+=2*refill;
    const rate=p.gcl*d.scale.synthesis*n.initial/(3600*p.turnoverHours);
    const made=Math.min(a.freeCys,Math.max(0,n.initial-inventory),
      dt*rate*sat(a.freeCys,p.kmGcl)/sat(50,p.kmGcl));
    c.g+=made; a.freeCys-=made; a.newGsh+=made;
    const deficit=Math.max(0,a.startGsh*m.v-m.g-2*m.ss);
    const imported=Math.min(i.g,deficit,dt*.014*d.scale.import*sat(i.g,500*i.v)*sat(deficit,.5));
    i.g-=imported; m.g+=imported; n.imported+=imported;
    a.gsh=c.g+r.g; a.gssg=c.ss+r.ss;
    return made;
  }

  function quality(a,p,dt,surface,other,dopal) {
    const n=a.net,d=p.defense,f=n.proteins,m=n.pools[3];
    const energy=sat(a.atp,300), psi=n.gradient/150;
    // GPX4 removes lipid hydroperoxides, not protein adducts. The substrate
    // that propagates instead becomes irreversible membrane injury.
    const lipidMade=p.iron*(.04*surface+dt*(.0004*m.h/m.v+.002*n.lipid));
    n.lipid+=lipidMade; n.lipidMade+=lipidMade;
    const safe=Math.min(m.g/2,n.lipid*fraction(dt*.4*f[2].active*sat(m.g,500*m.v)));
    m.g-=2*safe; m.ss+=safe; n.lipid-=safe; n.lipidCleared+=safe;
    const lipid=n.lipid*fraction(.05*dt);
    n.lipid-=lipid;
    const turnover=energy*d.scale.repair*d.protease*f[3].active*psi;
    let proteinATP=0;
    for(let j=0;j<targets.length;j++) {
      const t=targets[j],x=f[j];
      const hit=j===1?lipid:t.surface*surface+t.bulk*other+t.dopal*dopal;
      n.weighted+=hit*x.sensitivity*10/t.reserve;
      x.total+=hit; x.lost+=hit;
      const replaced=x.lost*fraction(dt*Math.LN2*turnover/(t.hours*3600));
      x.lost-=replaced; x.replaced+=replaced;
      proteinATP+=replaced*t.cost;
    }
    n.proteaseATP+=proteinATP*.1; n.importATP+=proteinATP*.65; n.foldATP+=proteinATP*.25;
    const stress=Math.min(1,(1-f[0].active)+(1-f[1].active)+Math.max(0,.8-psi));
    n.pink+=(stress-n.pink)*fraction(dt/60);
    const intact=Math.max(0,1-n.fragment-n.cargo-n.vacant-n.transit);
    const split=intact*fraction(dt*energy*(.02+stress)/600);
    const fuse=n.fragment*fraction(dt*energy*psi/450);
    const tag=(n.fragment-fuse)*fraction(dt*d.pink1*n.pink*f[5].active*energy/900);
    const clear=n.cargo*fraction(dt*d.lysosome*f[6].active*energy/1800);
    const born=n.vacant*fraction(dt*d.scale.repair*energy/3600);
    const delivered=n.transit*fraction(dt*d.delivery*energy/1800);
    n.fragment+=split-fuse-tag; n.cargo+=tag-clear; n.vacant+=clear-born; n.transit+=born-delivered;
    n.fission+=split; n.fusion+=fuse; n.mitophagy+=tag; n.clearance+=clear;
    n.biogenesis+=born; n.delivery+=delivered;
    // Only completed replacement renews resident mitochondrial targets.
    for(let j=0;j<targets.length;j++) {
      const x=f[j], renewed=j<=4?delivered*x.lost:0;
      x.lost-=renewed; x.replaced+=renewed;
      // Population runs substitute sampled function, never add the same
      // adduct twice to the continuous protein or replacement-cost ledgers.
      x.active=p.damage?(p.sampledFunction?.[j]??1/(1+(x.lost*x.sensitivity/targets[j].reserve)**2)):1;
    }
    const dynamics=400*(split+fuse);
    n.dynamicsATP+=dynamics; n.mitophagyATP+=tag*600; n.lysosomeATP+=clear*1000;
    n.biogenesisATP+=born*30000; n.deliveryATP+=delivered*2000;
    const cost=proteinATP+dynamics+tag*600+clear*1000+born*30000+delivered*2000;
    n.qualityATP+=cost;
    return cost;
  }

  function energy(a,dt) {
    const n=a.net,f=n.proteins,psi=n.gradient/150,adp=1-a.atp/3000;
    const e=Math.min(n.mtH,n.headroom*sat(n.mtH,5));
    n.mtH-=e; n.respired+=e;
    n.oxygen+=(e+n.routed)/2;
    n.gradient+=10*e+6*n.routed;
    const leak=Math.min(n.gradient,dt*30*psi*(1+4*(1-f[1].active)));
    n.leak+=leak; n.gradient-=leak;
    const ox=Math.min(n.gradient/4,dt*180*adp*psi*f[4].active*(1-n.cargo-n.vacant-n.transit));
    n.gradient-=4*ox; n.oxATP+=ox;
    const gly=dt*40*adp;
    n.glyATP+=gly;
    if(!(n.gradient>=0 && n.gradient<=150 && n.mp>=0 && n.mp<=10 && n.cyH>=0 && n.mtH>=0))
      throw Error("Infeasible proton or donor budget");
    return ox+gly;
  }

  function audit(a) {
    const n=a.net,[c,r,i,m]=n.pools;
    if(n.pools.some(x=>!(x.g>=0 && x.ss>=0 && x.h>=0)) ||
      ![n.cargo,n.fragment,n.transit,n.vacant,1-n.fragment-n.transit-n.vacant-n.cargo].every(x=>x>=0 && x<=1))
      throw Error("Invalid compartment inventory");
    const total=n.pools.reduce((v,x)=>v+x.g+2*x.ss,0);
    const sum=n.proteins.reduce((v,x)=>v+x.total,0);
    return {
      thiol:total+a.conjugated+a.basalLoss-a.newGsh-n.initial,
      astro:n.astro.g-2000+n.astroGiven-n.astroMade,
      precursor:n.astroGiven-a.importedCys,
      matrixThiol:m.g+2*m.ss-a.startGsh*m.v-n.imported+n.matrixLoss,
      cytP:a.nadph-100-n.ppp-n.idh1+n.shuttle+c.cycled+r.cycled+n.nqoP+a.cycle/2,
      matrixP:n.mp-10-n.idh2-n.nnt-n.shuttle+m.cycled+n.trxr,
      cytH:n.cyH-60-n.supplyH+n.nqoH, matrixH:n.mtH-70-n.supplyM+n.nnt+n.respired,
      reducing:a.nadph+n.mp-110-a.replenished+a.gr+n.nqoP+a.cycle/2+n.trxr,
      trx:n.thioredoxin-2+n.prx-n.trxr, nqo:a.nqo-n.nqoH-n.nqoP,
      peroxide:a.peroxide+n.otherRemoval+n.prx+c.gpx+r.gpx+i.gpx+m.gpx-n.peroxideMade,
      mao:n.mao-n.maoPeroxide-n.maoETC, oxygen:2*n.oxygen-n.respired-n.maoETC,
      protons:n.gradient-135+n.leak+n.nnt+4*n.oxATP-10*n.respired-6*n.maoETC,
      generation:a.generated-n.glyATP-n.oxATP,
      targets:sum-a.dQ-a.dD-n.proteins[1].total,
      lipids:n.lipid+n.lipidCleared+n.proteins[1].total-n.lipidMade,
      repair:Math.max(...n.proteins.map(x=>Math.abs(x.total-x.lost-x.replaced))),
      quality:n.qualityATP-n.importATP-n.foldATP-n.proteaseATP-n.dynamicsATP-n.mitophagyATP-
        n.lysosomeATP-n.biogenesisATP-n.deliveryATP,
      mass:n.fragment+n.cargo+n.vacant+n.transit-n.fission+n.fusion+n.delivery
    };
  }

  function potential(x,ph) {
    return x.g>0 && x.ss>0 ? -240-61.54*(ph-7)+30.77*Math.log10(1e6*x.ss*x.v/(x.g*x.g)) : null;
  }
  return { cases,targets,plan,create,prepare,finish,quality,energy,audit,potential };
}
const TerminalDefense=makeTerminalDefense();
if(typeof module!=="undefined") module.exports=TerminalDefense;
