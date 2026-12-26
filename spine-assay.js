"use strict";

function makeSpineAssay(M,T,spines) {
  // Use the same recorded model calcium trajectory at every tagged position.
  // Neither a change in cable location nor a different train identifies target.
  function replay(count=5,intervalMs=20) {
    const source=M.create(M.defaults("D1","circuit")), index=M.cable.anatomy.synthetic?636:474;
    for(let t=0;t<200;t++) M.tick(source);
    const initial=T.start(source,index,{dataset:"native"});
    const traces=[];
    for(const train of [false,true]) {
      const s=structuredClone(initial), site=s.c.sites[index], trace=[];
      s.snc=null;
      const hooks={
        terminal(cell) { cell.t.da=0; return {release:0}; },
        signaling(cell) { T.signaling(cell); trace.push(site.calcium); }
      };
      for(let t=0;t<1600;t++) {
        if(train && t<count*intervalMs && t%intervalMs===0) M.fire(s,"eps",site.node,1,index);
        M.tick(s,false,0,null,null,hooks);
      }
      traces.push(trace);
    }
    if(!(Math.max(...traces[1])>Math.max(...traces[0]))) throw Error("Missing calcium response");
    return {traces,site:initial.c.sites[index],p:initial.p,synthetic:M.cable.anatomy.synthetic};
  }
  function readout(input,tagged,bound,bath=0) {
    const site=structuredClone(input.site), z=site.mol;
    const s={p:input.p,target:0,c:{sites:[site]},pathway:{field:{local:bath}},kineticD1:true};
    if(bath) for(let i=0;i<10000;i++) T.signaling(s);
    if(z.memory) z.memory.restingD1=bath/(1.5+bath)*input.p.d1;
    let eligibility=0,gate=0,pka=0,camk=0;
    for(let t=0;t<bound.length;t++) {
      site.calcium=input.traces[+tagged][t];
      const activity=site.calcium/(.08+site.calcium);
      z.caSum+=activity;
      T.signaling(s,bound[t]);
      // Driven by local calcium from Glu input; tau_E = 1 s.
      eligibility=eligibility*Math.exp(-.001)+(tagged?activity:0)*.001;
      gate+=eligibility*bound[t]*.001;
      pka+=z.local.pka*.001;
      camk+=z.local.camk*.001;
      if(t%10===9) {
        spines.step(z,s.p,z.caSum/10,0,z.local.pp1,1,1,1,1);
        spines.apply(site);
      }
    }
    const {site:recovered,snapshots:[ten,thirty]}=T.recovery(s,bath);
    const m=recovered.mol.memory;
    if(m && !(Math.abs(m.made-m.lost-m.protein-m.scaffold)<1e-9)) throw Error("Capture imbalance");
    return {pka,camk,gate,ampa:site.efficacy*100,ampa10:ten.ampa,ampa30:thirty.ampa,
      tag:z.memory?.tag??0,scaffold10:ten.scaffold,scaffold30:thirty.scaffold};
  }
  return {replay,readout};
}
const SpineAssay=typeof module==="undefined"?makeSpineAssay(Striatum,PulseTrace,SpineDynamics):
  makeSpineAssay(require("./model.js"),require("./pulse-trace.js"),require("./spine-dynamics.js"));
if(typeof module!=="undefined") module.exports=SpineAssay;
