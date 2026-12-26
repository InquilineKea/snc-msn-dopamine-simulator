"use strict";

function makeBurstProtocol(B,X) {
  const sum=xs=>xs.reduce((v,x)=>v+x,0);
  // Tabulate one isolated packet. The finite-volume tail remains extracellular.
  function response(dat,dtMs,q=8000,bath=X.tonic) {
    if(!Number.isInteger(dtMs) || dtMs<=0 || 1600%dtMs || 1000%dtMs) throw RangeError("Invalid packet step");
    const grid=X.cube(dat,1,bath),out=[];
    for(let t=0;t<1600;t++) {
      if(t%dtMs===0) out.push(new Float64Array(8));
      const uptake=grid.advance(t===0?[[0,q]]:[]);
      for(let i=0;i<8;i++) out.at(-1)[i]+=uptake[i]/q;
    }
    const tail=grid.mass()/q;
    if(Math.abs(sum(out.map(sum))+tail-1)>=1e-10) throw Error("Invalid DAT kernel");
    return {out,tail,bath,ambientPerSecond:grid.ambientPerSecond};
  }

  function* train(p,events,seconds,dtMs,kernel,observe,observeStep) {
    const n=1600/dtMs,dt=dtMs/1000,steps=seconds*1000/dtMs;
    if(!Number.isInteger(steps) || steps<=0 || kernel.out.length!==n) throw RangeError("Mismatched exposure grid");
    const cells=X.sites.map(()=>B.create(p));
    const ring=Array.from({length:n},()=>new Float64Array(8));
    const schedule=Array.from({length:n},()=>({ap:0,events:[]}));
    for(const [ms,ids] of events) {
      const slot=schedule[Math.floor((ms-1)/dtMs)];
      slot.ap++; slot.events.push(...ids);
    }
    let tau=null,tauTotal=null,postNadir=Infinity;
    for(let i=0;i<steps;i++) {
      const j=i%n,{ap,events}=schedule[j];
      // Translate by half-box symmetries to rotate the metabolic load.
      const shift=Math.floor(i/n)%8;
      for(const id of events) {
        const src=id^shift,q=B.release(cells[src]);
        for(let lag=0;lag<n;lag++) {
          const bin=ring[(j+lag)%n],weights=kernel.out[lag];
          for(let k=0;k<8;k++) bin[k^src]+=q*weights[k];
        }
      }
      for(let k=0;k<8;k++) {
        const a=cells[k];
        B.step(a,p,dt,ring[j][k],ap);
        ring[j][k]=0;
        if(j*dtMs>=(p.high?689:505) && j*dtMs<900) postNadir=Math.min(postNadir,a.atp);
        if(tau===null && a.gsh<=a.startGsh*.5) tau=(i+1)*dt;
        if(tauTotal===null && a.gsh+2*a.gssg<=a.startGsh*.5) tauTotal=(i+1)*dt;
      }
      const t=(i+1)*dtMs;
      if(observeStep) observeStep(t,cells);
      if(observe && (t%1000===0 || t<=1000)) observe(t,cells);
      if(i%400===399) yield (i+1)/steps;
    }
    const released=sum(cells.map(a=>a.sent));
    const left=sum(ring.map(sum))+released*kernel.tail;
    const net=left+sum(cells.map(a=>(B.carbon(a)-a.initial-a.produced)*B.units));
    const relativeError=Math.abs(net)/Math.max(1,released);
    if(!(relativeError<1e-9)) throw Error("Unbalanced DAT return");
    return {cells,released,net,relativeError,tau,tauTotal,postNadir};
  }
  return {response,train};
}
const BurstProtocol=typeof module==="undefined"?makeBurstProtocol(Bouton,StriatalField):
  makeBurstProtocol(require("./bouton.js"),require("./striatal-field.js"));
if(typeof module!=="undefined") module.exports=BurstProtocol;
