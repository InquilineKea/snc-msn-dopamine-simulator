"use strict";

const WaveformPanel=(()=>{
  const W=WaveformAssay,colors=["#66ead3","#ffb461"];
  const preview=W.sources(W.settings({source:"fresh"}));
  const fmt=x=>x==null?"\u2014":Math.abs(x)<1e-10?"0":String(+x.toPrecision(5));
  const percent=(a,b)=>Math.abs(b)<1e-10?"\u2014":`${a>b?"+":""}${fmt(100*(a-b)/Math.abs(b))}%`;
  let worker,factory,pair;
  function options() {
    const o={};
    for(const [key,value] of Object.entries(W.defaults)) {
      const text=$(`wave-${key}`).value;
      o[key]=typeof value==="string"?text:typeof value==="boolean"?text==="1":+text;
    }
    return W.settings(o);
  }
  function chart(lines,end) {
    let low=0,high=0;
    for(const points of lines) for(const [,y] of points) {
      high=Math.max(high,y); low=Math.min(low,y);
    }
    if(high===low) high=1;
    const X=t=>100+510*t/end,Y=v=>160-142*(v-low)/(high-low);
    const grid=[0,.5,1].map(f=>{
      const value=low+f*(high-low),y=Y(value);
      return `<path d="M100 ${y}H610" stroke="#345364" stroke-dasharray="3 4"/>
        <text x="93" y="${y+4}" text-anchor="end">${fmt(value)}</text>`;
    });
    const waves=lines.map((points,i)=>`<polyline points="${points.map(([t,v])=>
      `${X(t).toFixed(2)},${Y(v).toFixed(2)}`).join(" ")}" fill="none" stroke="${colors[i]}"
      stroke-width="2.4" ${i?'stroke-dasharray="6 4"':""}/>`);
    $("wavePlot").innerHTML=`<svg viewBox="0 0 630 195" role="img" aria-label="Sharp and broad pulses at equal dose">
      <g fill="#b7cdd8">${grid.join("")}<text x="100" y="184">0 ms</text>
      <text x="355" y="184" text-anchor="middle">${end/2} ms</text>
      <text x="610" y="184" text-anchor="end">${end} ms</text></g>${waves.join("")}</svg>`;
  }
  function plan() {
    const o=options();
    for(const key of ["dose","delay","neighbor"]) {
      const el=$(`wave-${key}`);
      el.style.setProperty("--progress",`${100*(+el.value-el.min)/(el.max-el.min)}%`);
      $(`wave${key[0].toUpperCase()+key.slice(1)}`).textContent=o[key]+(key==="dose"?"":" ms");
    }
    if(pair) {
      $("waveStatus").textContent="Settings changed. Results and CSV still show the last completed pair.";
      return;
    }
    $("waveCaption").textContent="Fresh vesicle / preview";
    const center=Math.max(...preview.map(x=>x.centroid));
    chart(preview.map(x=>{
      const shift=o.align==="centroid"?center-x.centroid:0;
      const points=[[0,0]];
      for(let j=1;j<x.cdf.length;j++) points.push([shift+j*x.dt,o.dose*(x.cdf[j]-x.cdf[j-1])/x.dt]);
      points.push([shift+x.dt*x.cdf.length,0],[4,0]);
      return points;
    }),4);
    $("waveHint").textContent=`Preview: first pulse from a fresh vesicle, DA/ms. Both curves integrate to ${o.dose} DA. Run the pair for diffusion, receptor signaling and plasticity.`;
    $("waveStatus").textContent="Ready. A conditioned run first replays both 640 s trains. Closing stops the worker.";
  }
  function draw() {
    const metric=$("waveMetric").value,site=$("waveDistance").value,id=$("waveReceptor").value;
    const span=+$("waveSpan").value,local=["camp","t34","pka","ampa"].includes(metric);
    const key=metric==="da"?site:metric==="binding"?`${site}_${id}`:metric;
    chart(pair.map(x=>[[0,0],...x[local?"cascade":"trace"].filter(v=>v.ms<=span).map(v=>[v.ms,v[key]])]),span);
    $("waveHint").textContent=local?"Target D1 response above the matched glutamate-only replay. The signaling clock is 1 ms.":
      metric==="binding"?"Fraction bound above tonic. Closely overlapping lines indicate similar receptor occupancy.":
      metric==="datDA"?"Cumulative molecules removed by DAT above the tonic background.":
      metric==="da"?"Dopamine above the 10.2 nM background. Distance is measured from one release site.":
      "Molecules per millisecond. Each event is normalized by area, not peak.";
    const [a,b]=pair.map(x=>x.row);
    function add(body,label,k) {
      const tr=$(body).insertRow();
      for(const value of [label,fmt(a[k]),fmt(b[k]),percent(a[k],b[k])]) tr.insertCell().textContent=value;
    }
    $("waveRows").replaceChildren();
    const base=`${site}_${id}`,distance=$("waveDistance").selectedOptions[0].text;
    const metrics=[["Injected DA","injected"],["Peak DA / ms","fluxPeak"],[`Peak at ${distance} (uM)`,`${site}_peak`],
      ["DA area (uM ms)",`${site}_auc`],["Peak DA beyond 8 um (count)","outside8"],
      ["DAT capture beyond 8 um","farDAT"],[`${id} peak above tonic`,`${base}_peak`],
      [`${id} effective width (ms)`,`${base}_width`],[`${id} cAMP integral`,`${base}_camp`],
      [`${id} PKA integral`,`${base}_pka`],[`${id} Thr34 integral`,`${base}_t34`],
      ["Target D1 coincidence","target_D1_gate"],["D1 contrast S30 (pp)","s30"],["S30 / target","specificity"]];
    if(a.dat && a.uptake==="saturable") metrics.splice(4,0,["Peak DAT utilization",`${site}_datPeak`]);
    for(const [title,k] of metrics) add("waveRows",title,k);
    $("waveSpines").replaceChildren();
    for(const [name,title] of [["target","Target / 0.6 um"],["untagged","Untagged / 0.6 um"],
      ["off2","Neighbor / 2 um"],["off4","Neighbor / 4 um"],["off8","Neighbor / 8 um"]])
      add("waveSpines",title,`${name}_D1_ampa30`);
    $("waveResult").textContent=`Sharp vs broad: peak release ${fmt(a.fluxPeak/b.fluxPeak)}x; `+
      `AMPA contrast ${percent(a.s30,b.s30)} (${fmt(a.s30-b.s30)} percentage points). `+
      `Source: ${a.source}; ${a.align} alignment; delay ${a.delay} ms; neighbor ${a.neighbor} ms.`;
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    DefensePanel.lockTabs(false);
    $("waveFields").disabled=$("resetWave").disabled=false;
    $("runWave").textContent="Run pair";
    $("waveProgress").hidden=true;
    $("waveStatus").textContent=message;
  }
  function close() {
    if(worker) stop("Stopped. No partial pair was used.");
  }
  function run() {
    if(worker) return close();
    const job=options();
    DefensePanel.lockTabs(true);
    $("waveFields").disabled=$("resetWave").disabled=true;
    $("waveProgress").value=0; $("waveProgress").hidden=false;
    $("runWave").textContent="Stop";
    $("waveStatus").textContent="Resolving pore waveforms...";
    try {
      const active=worker=factory();
      active.onerror=e=>{ if(worker===active) stop(e.message || "Worker unavailable."); };
      active.onmessage=({data})=>{
        if(worker!==active) return;
        if(data.error) return stop(data.error);
        if(data.pair) {
          pair=data.pair;
          $("waveTools").hidden=$("waveResults").hidden=false;
          $("saveWave").disabled=$("saveWaveTrace").disabled=false;
          $("waveCaption").textContent=`${job.count} x ${job.dose} DA / ${job.dat}x DAT / ${job.uptake}`;
          draw();
          return stop("Pair complete. The live circuit is unchanged.");
        }
        $("waveProgress").value=data.progress;
        $("waveStatus").textContent=data.progress<.45?"Replaying both pore histories...":
          data.progress<.55?"Matching glutamate and calcium...":"Comparing diffusion and 30-minute retention...";
      };
      active.postMessage({wave:true,job,cells:CellTraces,nigra:NigraTrace,
        path:{rates:PathwayData.rates,initial:PathwayData.initial}});
    } catch(e) { stop(e.message); }
  }
  function initialize(createWorker) {
    factory=createWorker;
    $("openWave").onclick=()=>DefensePanel.open("waveforms");
    $("runWave").onclick=run;
    $("waveFields").oninput=plan;
    $("resetWave").onclick=()=>{
      for(const [key,value] of Object.entries(W.defaults)) $(`wave-${key}`).value=typeof value==="boolean"?+value:value;
      plan();
    };
    $("waveTools").onchange=e=>{
      if(e.target.id==="waveMetric") {
        const k=e.target.value;
        $("waveSpan").value=k==="rate"?6:k==="da"?50:k==="binding"?350:1600;
      }
      draw();
    };
    $("saveWave").onclick=()=>downloadCSV(DefenseAssay.csv(pair.map(x=>x.row)),"Striatum-waveforms.csv");
    $("saveWaveTrace").onclick=()=>{
      const rows=pair.flatMap(({row,trace,cascade})=>{
        const header={...W.settings(row),shape:row.shape};
        return trace.map(point=>{
          const local=cascade[point.ms-1];
          return {...header,...point,calcium:local?.calcium,ac1:local?.ac1,camp:local?.camp,pka:local?.pka,
            t34:local?.t34,t75:local?.t75,ampa:local?.ampa};
        });
      });
      downloadCSV(DefenseAssay.csv(rows),"Striatum-waveform-traces.csv");
    };
    plan();
  }
  return {initialize,close};
})();
