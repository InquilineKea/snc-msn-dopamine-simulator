"use strict";

function makeStriatalField(B) {
const L=20, alpha=.21, D=310, km=.2, tau=.001;
const tonic=.0102; // uM; rat anterior striatal no-net-flux estimate, PMID 1279321
const sites=Array.from({length:8},(_,i)=>[1,2,4].map(bit=>5.5+((i&bit)?10:0)));
const wrap=x=>x-L*Math.round(x/L);
const offset=(a,b)=>Math.hypot(...a.map((x,i)=>wrap(x-b[i])));
function green(q,r,t) {
  return q*B.cmol/alpha*Math.exp(-r*r/(4*D*t))/(4*Math.PI*D*t)**1.5;
}
function schedule(times,seed=42) {
  const events=new Map();
  for(const t of times) {
    const fusions=[];
    for(let j=0;j<sites.length;j++) {
      seed=(Math.imul(1664525,seed)+1013904223)>>>0;
      if(seed/4294967296<.06) fusions.push(j);
    }
    events.set(t,fusions);
  }
  return events;
}

// The active quarter of 32 synthetic varicosities owns a periodic Voronoi
// partition. Each finite volume credits its entire DAT flux exactly once.
function cube(dat,dx=1,bath=0) {
  const n=L/dx, count=n**3, toUM=B.cmol/(alpha*dx**3), vmax=4.5*dat;
  if(![1,.5].includes(dx) || !(Number.isFinite(bath) && bath>=0 && Number.isFinite(dat) && dat>=0))
    throw RangeError("Invalid extracellular grid");
  // Store ONLY the excess over a steady external population. Its uniform
  // source J(B) cancels basal DAT removal. Each voxel returns J(B+x)-J(B)
  // to the modeled cells, not J(x) or the entire population's basal flux.
  const ambientPerSecond=vmax*bath/(km+bath)*alpha*L**3/B.cmol;
  const effective=vmax*km/(km+bath);
  const c=new Float64Array(count), tmp=new Float64Array(count);
  const owner=new Uint8Array(count), kernels=sites.map(()=>[]);
  const index=(x,y,z)=>((z+n)%n*n+(y+n)%n)*n+(x+n)%n;
  const center=i=>i*dx+(1-dx)/2;
  for(let z=0;z<n;z++) for(let y=0;y<n;y++) for(let x=0;x<n;x++) {
    const i=index(x,y,z),position=[center(x),center(y),center(z)];
    let nearest=Infinity;
    sites.forEach((site,j)=>{
      const r=offset(position,site);
      if(r<nearest) { nearest=r; owner[i]=j; }
      if(r<6) kernels[j].push([i,green(1,r,tau)/toUM]);
    });
  }
  for(const entries of kernels) {
    const norm=entries.reduce((s,e)=>s+e[1],0);
    for(const e of entries) e[1]/=norm;
  }
  // Periodized heat kernel sampled at mesh nodes, truncated beyond ~6 SD.
  // Each 1 ms heat step is three normalized cyclic convolutions.
  const reach=Math.ceil(5/dx);
  const weights=Array.from({length:reach+1},(_,k)=>Math.exp(-((dx*k)**2)/(4*D*tau)));
  const norm=2*weights.reduce((a,b)=>a+b)-1;
  const lookup=new Int32Array(n*2*reach);
  for(let i=0;i<n;i++) for(let k=1;k<=reach;k++) {
    lookup[(i*reach+k-1)*2]=(i+k)%n-i;
    lookup[(i*reach+k-1)*2+1]=(i-k+n)%n-i;
  }
  function blur(a,b,stride) {
    for(let j=0;j<count;j+=n*stride) for(let i=0;i<n;i++) {
      const start=j+i*stride, base=2*i*reach;
      for(let h=start;h<start+stride;h++) {
        const centerValue=a[h];
        let delta=0;
        for(let k=0;k<reach;k++) {
          const u=base+2*k;
          delta+=weights[k+1]*((a[h+lookup[u]*stride]-centerValue)+(a[h+lookup[u+1]*stride]-centerValue));
        }
        b[h]=centerValue+delta/norm;
      }
    }
  }
  function excess(point) {
    const base=point.map(x=>(x-center(0))/dx);
    // The log of a free-space Gaussian is quadratic. Linear interpolation
    // just after handoff suppressed a 0.6 um probe by 33% on the 1 um grid.
    // Use the local log parabola where the whole stencil is positive.
    const nearest=base.map(Math.round);
    const coeff=base.map((x,i)=>{
      const t=x-nearest[i];
      return [.5*t*(t-1),1-t*t,.5*t*(t+1)];
    });
    let log=0, complete=true;
    stencil: for(let z=0;z<3;z++) for(let y=0;y<3;y++) for(let x=0;x<3;x++) {
      const v=c[index(nearest[0]+x-1,nearest[1]+y-1,nearest[2]+z-1)];
      if(v<=0) { complete=false; break stencil; }
      log+=coeff[0][x]*coeff[1][y]*coeff[2][z]*Math.log(v);
    }
    if(complete) return Math.exp(log)*toUM;
    const xyz=base.map(Math.floor);
    const d=base.map((x,i)=>x-xyz[i]);
    let result=0;
    for(let j=0;j<8;j++) {
      const x=j&1,y=(j>>1)&1,z=j>>2;
      result+=c[index(xyz[0]+x,xyz[1]+y,xyz[2]+z)]*(x?d[0]:1-d[0])*
        (y?d[1]:1-d[1])*(z?d[2]:1-d[2]);
    }
    return result*toUM;
  }
  function advance(packets) {
    blur(c,tmp,1); blur(tmp,c,n); blur(c,tmp,n*n);
    for(const [id,q] of packets) for(const [i,w] of kernels[id]) tmp[i]+=q*w;
    const returned=new Float64Array(sites.length);
    for(let i=0;i<count;i++) {
      const v=tmp[i];
      const removed=v*-Math.expm1(-tau*effective/(km+bath+v*toUM));
      c[i]=v-removed;
      returned[owner[i]]+=removed;
    }
    return returned;
  }
  return {c,advance,bath,ambientPerSecond,sample:point=>bath+excess(point),mass:()=>c.reduce((a,b)=>a+b,0)};
}

const origin=sites[6];
const along=r=>[origin[0]+r,origin[1],origin[2]];
const probes=[along(.6),[origin[0],origin[1]+.6,origin[2]],along(2),along(4),along(8)];
const radial=Array.from({length:99},(_,j)=>along(.2+j*.1));
function receptors(bath) {
  return probes.map(()=>({d1:bath/(1.5+bath),d2:bath/(.02+bath),peakD1:0,peakD2:0,peak:0,trace:[],concentration:[]}));
}
function bind(x,c,dt) {
  // Assumed association rates in uM^-1 s^-1. k_off = Kd * k_on.
  x.d1+=(c/(1.5+c)-x.d1)*-Math.expm1(-10*(1.5+c)*dt);
  x.d2+=(c/(.02+c)-x.d2)*-Math.expm1(-25*(.02+c)*dt);
  x.peakD1=Math.max(x.peakD1,x.d1); x.peakD2=Math.max(x.peakD2,x.d2);
  x.peak=Math.max(x.peak,c);
}
function cycle(cubeState,terminals,p,events,duration=1600,observe) {
  const sensors=receptors(cubeState.bath), maxima=radial.map(()=>0), ledger=[], history=[], packetsSent=[];
  const start=cubeState.mass(), released=terminals.map(()=>0), removed=terminals.map(()=>0);
  for(let t=1;t<=duration;t++) {
    const ids=events.get(t)||[];
    const packets=ids.map(j=>[j,B.release(terminals[j])]);
    for(const [id,q] of packets) { packetsSent.push({t,id,q}); released[id]+=q; }
    const prior=probes.map(cubeState.sample);
    if(packets.length) {
      // Free 3D point solution during the first ms (2 us midpoint samples).
      // The packet is NOT present in the coarse field until handoff.
      const distances=probes.map(pos=>packets.map(([j])=>offset(pos,sites[j])));
      for(let k=0;k<500;k++) {
        const age=(k+.5)*tau/500;
        for(let j=0;j<probes.length;j++) {
          let value=prior[j];
          for(let i=0;i<packets.length;i++) value+=green(packets[i][1],distances[j][i],age);
          bind(sensors[j],value,tau/500);
        }
      }
      if(ids.includes(6)) radial.forEach((pos,j)=>{
        const r=.2+j*.1, age=Math.min(tau,r*r/(6*D));
        const v=packets.reduce((s,[id,q])=>s+green(q,offset(pos,sites[id]),age),cubeState.sample(pos));
        maxima[j]=Math.max(maxima[j],v);
      });
    }
    const uptake=cubeState.advance(packets);
    for(let j=0;j<terminals.length;j++) {
      B.step(terminals[j],p,tau,uptake[j],+events.has(t));
      removed[j]+=uptake[j];
    }
    for(let j=0;j<probes.length;j++) {
      const value=cubeState.sample(probes[j]), s=sensors[j];
      if(!packets.length) bind(s,(prior[j]+value)/2,tau);
      s.trace.push(s.d1);
      s.concentration.push(value);
    }
    radial.forEach((pos,j)=>{maxima[j]=Math.max(maxima[j],cubeState.sample(pos));});
    ledger.push(uptake);
    const a=terminals[6];
    if(observe) observe(t,a);
    history.push([t,sensors[0].concentration.at(-1),sensors[0].d1,sensors[0].d2,
      uptake[6],a.cyt,a.atp,a.ca,a.gsh,a.dD,a.dQ]);
  }
  const error=cubeState.mass()-start+removed.reduce((x,y)=>x+y)-released.reduce((x,y)=>x+y);
  const reach=kd=>{
    const first=maxima.findIndex(c=>c<kd);
    return first===0?0:first<0?10:(first+1)/10;
  };
  return {ledger,sensors,history,released,removed,error,packetsSent,bath:cubeState.bath,
    ambientTurnover:cubeState.ambientPerSecond*duration*tau,rD1:reach(1.5),rD2:reach(.02)};
}
return {D,alpha,km,L,tau,tonic,green,offset,sites,probes,schedule,cube,cycle,bind};
}
const StriatalField=makeStriatalField(typeof module==="undefined"?Bouton:require("./bouton.js"));
if(typeof module!=="undefined") module.exports=StriatalField;
