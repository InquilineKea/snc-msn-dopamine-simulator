// Public-edition reproducibility checks: node audit-check.cjs
// --full also reruns the slower 2 s generated-MSN current-step profiles.
// The public build omits private/research morphology files by design;
// load the actual browser globals in script order rather than require the research build.
// These tests assert selected numerical invariants, not biological validity.
'use strict';
const vm=require('node:vm'),fs=require('node:fs'),assert=require('node:assert/strict'),path=require('node:path');
const c=vm.createContext({console,performance,structuredClone});
for(const f of ['public-cells.js','channels.js','nigra.js','spine-dynamics.js','anatomy.js','homeostasis.js','systems.js','cable.js','model.js','sources/pathway-data.js','release-field.js','oxidative-domains.js','redox-kinetics.js','dopamine-pathway.js','pulse-trace.js','terminal-defense.js','bouton.js','striatal-field.js','burst-protocol.js','spine-assay.js','defense-assay.js','vesicle-lumen.js','pore-mobilization.js']) vm.runInContext(fs.readFileSync(path.join(__dirname,f),'utf8'),c,{filename:f});
const M=vm.runInContext('Striatum',c),P=vm.runInContext('DopaminePathway',c),N=vm.runInContext('Nigra',c),R=vm.runInContext('ReleaseField',c);
const out={scope:'public generated-anatomy edition; independent selected numerical checks',geometry:{},clamp:[],legacy:[],ledger:[]};
for(const k of ['msn','l3']){const g=M.cable.anatomy.geometry(k);assert.ok(g.segments.every((n,i)=>i===0?n.parent===-1:n.parent>=0&&n.parent<i));assert.ok(g.segments.every(n=>n.cap>0&&Number.isFinite(n.cap)));out.geometry[k]={name:g.name,segments:g.segments.length,vertices:g.vertices};}
const snc=N.reconstruct();assert.ok(snc.sections.every((n,i)=>i===0?n.parent===-1:n.parent>=0&&n.parent<i));out.geometry.snc={segments:snc.sections.length};
for(const type of ['D1','D2']){const p=M.defaults(type),targets=M.data[type];for(const [da,target] of [[25,targets.current],[60000,targets.bath]]){const m=M.membrane(p,M.steady(p,da)),predicted=M.sweep(p,m);assert.ok(Math.abs(predicted-target)<=1,'Original reduced-tree anchor drift');out.clamp.push({type,modelDA_nM:da,target_pA:target,sim_pA:predicted,error_pA:predicted-target});}}
if(process.argv.includes('--full')){out.generatedSteps=[];for(const type of ['D1','D2']){const p=M.defaults(type,'msn');for(const da of [25,60000]){const m=M.membrane(p,M.steady(p,da));out.generatedSteps.push({type,modelDA_nM:da,spikes:[200,300,400].map(current=>({current_pA:current,count:M.step(p,m,current).length}))});}}}
const cases=[{}, {dat:0},{vmat:0},{pump:0},{nqo1:0},{stress:2},{refill:2,leak:0}];
for(const change of cases){const p={...M.defaults('D1'),...change},sim=M.create(p);let min=Infinity,maxFill=0,minGradient=1;for(let i=0;i<6000;i++){M.chemistry(sim.t,p,i>=3000&&i<3028?32:4,10);for(const v of Object.values(sim.t)){assert.ok(Number.isFinite(v));min=Math.min(min,v);}const f=M.filling(sim.t);maxFill=Math.max(maxFill,f.reserve,f.ready);minGradient=Math.min(minGradient,sim.t.gradient);}assert.ok(min>=-1e-9);assert.ok(maxFill<=1+1e-8);out.legacy.push({change,min,maxFill,minGradient,finalDA_nM:sim.t.da});}
const testSim=M.create(M.defaults('D1','circuit'));const prior=JSON.stringify(testSim.t),params=JSON.stringify(testSim.p);
const arms=M.compareLoading({...testSim,p:{...testSim.p,vmat:0}});assert.equal(JSON.stringify(testSim.t),prior);assert.equal(JSON.stringify(testSim.p),params);assert.ok(arms[0].rise>arms[1].rise);out.guidedComparison={liveUnchanged:true,referenceRise_nM:arms[0].rise,blockedRise_nM:arms[1].rise};
for(const profile of ['best','striatal'])for(const competition of ['lab','qc'])for(const mode of ['mean','spatial']){
 const p=M.defaults('D1','circuit'),s=P.create({profile,competition,tonicNM:10.2});let max=0,min=Infinity,arrivals=0;const q={...R.defaults,mode,seed:42};
 if(mode!=='mean'){s.quanta=q;s.field=R.create(q,P.profiles[profile].volume,P.external(s),0,s.bath);}
 for(let i=0;i<1000;i++){if(i%100===0)arrivals++;P.advance(s,p,10,1,.001,true,arrivals);for(const v of Object.values(P.residuals(s))){assert.ok(Number.isFinite(v));max=Math.max(max,Math.abs(v));}for(const v of Object.values(s.x)){assert.ok(Number.isFinite(v));min=Math.min(min,v);}}
 assert.ok(max<1e-7,'ledger error');assert.ok(min>=-1e-10,'negative pool');out.ledger.push({profile,competition,mode,maxAbsoluteResidual:max,minPool:min,finalExtracellular_uM:P.external(s),released:s.released});}
const sinks={vmax:4.1,km:.21,comt:.00833,kCOMT:3,loss:.007};
assert.throws(()=>R.create(R.defaults,0,.02),/Invalid extracellular volume/);
assert.throws(()=>R.create(R.defaults,.21,Infinity),/Invalid background/);
assert.throws(()=>R.create(R.defaults,.21,.02,.5),/Invalid arrival/);
const validField=R.create(R.defaults,.21,.02);
assert.throws(()=>R.step(validField,.5,1,1,0,sinks),/Invalid arrival/);
assert.throws(()=>R.step(validField,1,1,1,2,sinks),/Invalid release inventory/);
assert.throws(()=>R.step(validField,1,1,1,0,{...sinks,km:0}),/Invalid clearance rates/);
out.invalidFieldInputs='six rejected';
let latticeCases=0,maxAmount=0,maxTag=0;
for(const mode of ['spatial','quantal'])for(const volume of [.21,1])for(const tortuosity of [1,1.54,3]){
 const f=R.create({...R.defaults,mode,tortuosity,probability:1,sites:14,quantum:3000},volume,.025,0,.01);
 let store=1,labeled=.25,removed=0,markedRemoved=0,released=0,markedReleased=0,last;
 for(let i=0;i<1000;i++){const x=R.step(f,Math.floor(i/100)+1,1,store,labeled,sinks);store-=x.release;labeled-=x.tagged;removed+=x.uptake+x.methyl+x.loss;markedRemoved+=x.taggedUptake+x.taggedMethyl+x.taggedLoss;released+=x.release;markedReleased+=x.tagged;last=x;}
 maxAmount=Math.max(maxAmount,Math.abs(last.remaining+removed-released-(.025-.01)*volume));
 maxTag=Math.max(maxTag,Math.abs(last.taggedRemaining+markedRemoved-markedReleased));
 assert.ok(maxAmount<1e-10&&maxTag<1e-10);assert.ok(f.da.every(x=>Number.isFinite(x)&&x>=0));latticeCases++;
}
out.releaseLattice={cases:latticeCases,maxAmount,maxTag};
const Pore=vm.runInContext('PoreMobilization',c),Lumen=vm.runInContext('VesicleLumen',c),Bouton=vm.runInContext('Bouton',c);
let poreCases=0,maxPore=0,lumenCases=0;
for(const initialDA of [1000,8000,32000])for(const sites of [0,10000,32000])for(const pHFactor of [.01,1,100])for(const screen of [0,2]){
 const o=Pore.settings({initialDA,sites,pHFactor,screen,openMs:3,flickers:6,gapMs:1,stepUs:10,dilation:2}),m=Pore.model(o),r=m.simulate(m.initialState(6));
 assert.ok(r.maxResidual<1e-8&&r.out>=0&&r.out<=initialDA);maxPore=Math.max(maxPore,r.maxResidual);poreCases++;
}
for(const initialDA of [1000,8000,32000])for(const sites of [0,10000,32000])for(const cyt of [.01,2.65,100,1000])for(const budget of [0,1,200]){
 const o=Lumen.settings({initialDA,sites}),st=Lumen.storage(o,false),s=st.create(),a={store:s,atp:2500};st.prepare(a,.02,.011111);const taken=s.load(cyt,budget,3);
 assert.ok(Math.abs(taken-s.items.reduce((n,v)=>n+v.loaded,0)/Bouton.units)<1e-10);
 assert.ok(taken<=cyt+1e-8&&taken>=0&&s.items.every(v=>v.h>=-1e-9&&v.q>=0));lumenCases++;
}
out.pores={cases:poreCases,maxResidual:maxPore};out.lumen={cases:lumenCases};
let domainCases=0,maxDomain=0;
for(const profile of ['best','striatal'])for(const competition of ['lab','qc'])for(const microdomains of [false,true])for(const gsh of [0,1]){
 const p=M.defaults('D1'),s=P.create({profile,competition,microdomains,gsh,tonicNM:10});
 for(let j=0;j<2000;j++)P.advance(s,p,4,1,.005,true);
 maxDomain=Math.max(maxDomain,...Object.values(P.residuals(s)).map(Math.abs));
 assert.ok(maxDomain<1e-7);assert.ok(Object.values(s.x).every(v=>Number.isFinite(v)&&v>=0));domainCases++;
}
out.domains={cases:domainCases,maxResidual:maxDomain};
const pc=M.defaults('D1','circuit'),sc=M.create(pc),initial=M.cable.ions.totals(sc.c);let maxIon=0;
for(let i=0;i<1200;i++){if(i===100)M.fire(sc,'burst');M.tick(sc,false);const v=M.cable.ions.totals(sc.c);maxIon=Math.max(maxIon,...v.map((x,k)=>Math.abs(x-initial[k])/Math.max(1,initial[k])));assert.ok(maxIon<1e-10);assert.ok(sc.c.nodes.every(n=>Number.isFinite(n.v)&&[...n.ions,...n.outside,n.buffer,n.erPool,n.mitoPool].every(x=>Number.isFinite(x)&&x>=0)));}
assert.ok(sc.snc.arrivals>0);out.circuit={arrivals:sc.snc.arrivals,maxRelativeIonResidual:maxIon};

console.log(JSON.stringify(out,null,2));
