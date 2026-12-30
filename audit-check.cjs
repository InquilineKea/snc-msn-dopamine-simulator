// Public-edition reproducibility checks: node audit-check.cjs
// --full also reruns the slower 2 s generated-MSN current-step profiles.
// The public build omits private/research morphology files by design;
// load the actual browser globals in script order rather than require the research build.
// These tests assert selected numerical invariants, not biological validity.
'use strict';
const vm=require('node:vm'),fs=require('node:fs'),assert=require('node:assert/strict'),path=require('node:path');
const c=vm.createContext({console,performance,structuredClone});
for(const f of ['public-cells.js','channels.js','nigra.js','spine-dynamics.js','anatomy.js','homeostasis.js','systems.js','cable.js','model.js','sources/pathway-data.js','release-field.js','oxidative-domains.js','redox-kinetics.js','dopamine-pathway.js']) vm.runInContext(fs.readFileSync(path.join(__dirname,f),'utf8'),c,{filename:f});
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
console.log(JSON.stringify(out,null,2));
