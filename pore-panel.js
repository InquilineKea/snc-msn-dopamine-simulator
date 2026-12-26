"use strict";

const PorePanel=(()=>{
  const M=PoreMobilization;
  const knobs=[
    ["openMs","Total open time",.05,3,.05," ms"],["flickers","Openings",1,6,1,""],
    ["gapMs","Closed interval",0,1,.05," ms"],["dilation","Ca-driven dilation",0,2,.1,"x"],
    ["pHFactor","pH effect on Kd",.1,30,.1,"x"],["screen","Ion screening",0,2,.1,"x"]
  ];
  const rates=[
    ["initialDA","Starting DA",1000,32000,500,""],["sites","Total sites",0,32000,500,""],
    ["kinetics","Binding time scale",.1,10,.1,"x"],["ionMs","Ion entry time",.05,5,.05," ms"],
    ["clearMs","Salt clearance",10,2000,10," ms"],["ionCost","ATP per salt pair",0,1,1/30,""]
  ];
  const fmt=n=>n==null?"\u2014":String(+n.toPrecision(4));
  const colors=["#69e3c1","#ffb467","#89baff"];
  let factory,worker,results=[],jobs=[],trace,source,previewing=true;
  const pick=()=>+$("porePick").value;
  const selected=()=>previewing?jobs[pick()]:results[pick()].row;
  const refIndex=()=>selected().condition.endsWith(" switch")?pick()-1:0;
  const row=(id,values)=>{
    const tr=$(id).insertRow();
    for(const v of values) tr.insertCell().textContent=typeof v==="number"?fmt(v):v;
    return tr;
  };
  function sliders(list) {
    return list.map(([key,title,min,max,step])=>`<label>${title}<output id="poreOut-${key}"></output>
      <input id="pore-${key}" type="range" min="${min}" max="${max}" step="${step}" value="${M.defaults[key]}"></label>`).join("");
  }
  function preview() {
    const mode=$("poreDesign").value;
    const o={bufferType:$("poreBuffer").value,seconds:+$("poreSeconds").value,
      seed:$("poreSeed").validity.valid?+$("poreSeed").value:187};
    $("poreBuffer").disabled=mode==="buffers";
    for(const [k,,,,,unit] of [...knobs,...rates]) {
      const el=$(`pore-${k}`),v=o[k]=+el.value;
      el.style.setProperty("--progress",`${100*(v-el.min)/(el.max-el.min)}%`);
      $(`poreOut-${k}`).textContent=fmt(v)+unit;
    }
    jobs=M.design(o,mode);
    previewing=true;
    $("runPores").textContent=jobs.length===2?"Run pair":`Run ${jobs.length}`;
    $("poreStatus").textContent=results.length?"Preview changed. Select a saved row to replay it, or run to replace results.":
      mode==="output"?"Open time sets the switching arm. Six fixed controls span 2 to 3 ms. The closest output is highlighted after the run.":
      o.seconds===14400?"Four-hour trains may take several minutes per arm.":"Preview only. Run to compare resting and stimulated terminals.";
    $("porePick").replaceChildren(...jobs.map((x,i)=>new Option(x.condition,i)));
    $("porePick").value=mode==="output"?0:mode==="chemistry"?3:jobs.length-1;
    $("poreEvent").replaceChildren(new Option("Low calcium",0),new Option("High calcium",6));
    $("poreEvent").value=6;
    $("savePoreEvents").disabled=true;
    draw();
  }
  function replay(i) {
    const previous=previewing?0:+$("poreEvent").value;
    previewing=false;
    $("porePick").replaceChildren(...results.map((x,j)=>new Option(x.row.condition,j)));
    $("porePick").value=i;
    const {events,row:r}=results[i],base=results[refIndex()].row;
    $("poreEvent").replaceChildren(...events.map((e,j)=>new Option(`${e.ms/1000} s / B${e.bouton} V${e.slot}`,j)));
    $("poreEvent").value=previous;
    $("savePoreEvents").disabled=false;
    for(const tr of $("poreRows").rows) tr.classList.toggle("chosen",tr.sectionRowIndex===i);
    const diff=k=>base[k]?`${r[k]>=base[k]?"+":""}${fmt(100*(r[k]/base[k]-1))}%`:"n/a";
    $("poreCompare").textContent=r===base?"Reference. Select another row for paired changes.":
      `${r.condition} vs ${base.condition}: release ${diff("windowDA")}, first 0.2 ms ${diff("meanEarly")}, `+
      `DA per ATP ${diff("daPerATP")}, protein hits ${diff("windowHits")}.`;
    const metrics=[["Mean DA / vesicle",r.meanDA],["Free mM",r.meanFreeMM],["Rest ATP (k)",r.restATP/1000],
      ["Low Ca / event",r.quietDA],["High Ca / event",r.burstDA],["S30 / M ATP",r.s30PerMATP]];
    $("poreDetail").innerHTML=metrics.map(([k,v])=>`<div>${k}<b>${fmt(v)}</b></div>`).join("");
    draw();
  }
  function draw() {
    const o=selected(),m=M.model(M.settings(o)),which=+$("poreEvent").value;
    source=previewing?m.initialState(which):results[pick()].events[which];
    trace=m.simulate(source,true);
    const metric=$("poreMetric").value,bound=metric==="bound";
    const lines=bound?["ATPbound","polyPbound","proteinBound"]:[metric];
    const {series,elapsed}=trace;
    const values=series.flatMap(s=>lines.map(k=>s[k]));
    const low=metric==="pH"?Math.min(...values):0,high=Math.max(...values,low+1e-6);
    const x=t=>72+510*t/elapsed,y=v=>154-114*(v-low)/(high-low);
    const bands=trace.parts.map(({index})=>{
      const width=o.openMs/o.flickers,left=(index-1)*(width+o.gapMs);
      return `<rect x="${x(left)}" y="40" width="${x(width)-72}" height="114" fill="#184345" opacity=".65"/>`;
    });
    const plot=lines.map((key,j)=>{
      const points=series.map(s=>`${x(s.ms)},${y(s[key])}`).join(" ");
      const title=bound?["ATP","PolyP","Protein"][j]:$("poreMetric").selectedOptions[0].text;
      return `<text x="${72+j*117}" y="24" fill="${colors[j]}">${title}</text>
        <polyline points="${points}" fill="none" stroke="${colors[j]}" stroke-width="2.5"/>`;
    });
    $("poreSource").textContent=previewing?"Initial inventory / preview":`Train / ${source.ms} ms`;
    $("poreStats").innerHTML=[["DA released",trace.out],["First 0.2 ms",trace.early],["Peak DA / ms",trace.peak]]
      .map(([k,v])=>`<div>${k}<b>${fmt(v)}</b></div>`).join("");
    $("porePlot").innerHTML=`<svg viewBox="0 0 608 185" role="img" aria-label="Fusion event time course">
      ${bands.join("")}<path d="M72 40H582M72 154H582" stroke="#486074"/>
      <g fill="#b6cddd"><text x="65" y="45" text-anchor="end">${fmt(high)}</text>
      <text x="65" y="154" text-anchor="end">${fmt(low)}</text><text x="72" y="176">0 ms</text>
      <text x="582" y="176" text-anchor="end">${fmt(elapsed)} ms</text></g>${plot.join("")}
      <path id="poreMarker" d="M72 35V154" stroke="white" stroke-dasharray="4 3"/></svg>`;
    const t=$("poreTime");
    t.max=series.length-1;
    t.value=series.findIndex(s=>s.rateDAperMs===trace.peak);
    scrub();
    $("poreParts").replaceChildren();
    for(const part of trace.parts) row("poreParts",[part.index,part.freeBefore,part.outDA,part.retainedDA,part.pH,part.excessMM]);
    $("poreNote").textContent=`Green bands: pore open. ${fmt(o.openMs)} ms open / ${fmt(elapsed)} ms elapsed. `+
      `Residual Ca: ${fmt(source.ca)} model units.`;
  }
  function scrub() {
    const input=$("poreTime"),s=trace.series[+input.value],fraction=s.ms/trace.elapsed;
    $("poreMarker").setAttribute("transform",`translate(${510*fraction} 0)`);
    input.style.setProperty("--progress",`${fraction*100}%`);
    $("poreTimeLabel").textContent=`${fmt(s.ms)} ms / ${s.phase}`;
    $("poreReadout").textContent=`${fmt(s.freeDA)} free DA  |  pH ${fmt(s.pH)}  |  +${fmt(s.excessMM)} mM salt`;
  }
  function busy(on) {
    DefensePanel.lockTabs(on);
    $("poreFields").disabled=$("resetPores").disabled=on;
    $("poreProgress").hidden=!on;
    $("runPores").textContent=on?"Stop":jobs.length===2?"Run pair":`Run ${jobs.length}`;
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    busy(false);
    $("poreStatus").textContent=message;
  }
  function close() {
    if(worker) stop(`Stopped. ${results.length} completed conditions.`);
  }
  function closestOutput() {
    const target=results[0].row;
    const error=i=>Math.abs(results[i].row.meanPerEvent/target.meanPerEvent-1);
    let best=1;
    for(let i=2;i<results.length;i++) if(error(i)<error(best)) best=i;
    const ref=results[best].row;
    $("poreMatch").hidden=false;
    $("poreMatch").textContent=`Closest tested: ${ref.condition} vs ${fmt(target.openMs)} ms switching. `+
      `Mean release differs by ${fmt(100*error(best))}% of target. `+
      `Switching / fixed: ${fmt(target.meanEarly/ref.meanEarly)}x in the first 0.2 ms, ${fmt(target.meanPeak/ref.meanPeak)}x peak rate.`;
    replay(best);
  }
  function run() {
    if(worker) return close();
    if(!$("poreSeed").reportValidity()) return;
    results=[]; preview(); busy(true);
    $("poreResults").hidden=$("poreMatch").hidden=$("savePores").disabled=true;
    $("poreRows").replaceChildren();
    $("poreProgress").value=0;
    $("poreStatus").textContent="Preparing the matched challenge...";
    $("poreCaption").textContent=`${jobs[0].seconds} s / seed ${jobs[0].seed}`;
    try {
      const active=worker=factory();
      active.onerror=e=>{ if(worker===active) stop(e.message || "Worker unavailable."); };
      active.onmessage=({data})=>{
        if(worker!==active) return;
        if(data.error) return stop(data.error);
        if(data.row) {
          const r=data.row,i=results.push(data)-1;
          const tr=row("poreRows",[r.condition,r.restLeak/1000,r.meanPerEvent,r.meanEarly,r.windowLeak/1000,r.windowATP/1e6,r.windowHits]);
          tr.onclick=()=>replay(i);
          $("poreResults").hidden=$("savePores").disabled=false;
          replay(i);
          if(results.length===jobs.length) {
            if($("poreDesign").value==="output") closestOutput();
            return stop(`${jobs.length} conditions complete. Live circuit unchanged.`);
          }
          active.postMessage({pore:true,job:jobs[i+1]});
        }
        $("poreProgress").value=(results.length+(data.progress??0))/jobs.length;
        $("poreStatus").textContent=`${results.length} / ${jobs.length} complete. ${jobs[results.length].condition}...`;
      };
      active.postMessage({pore:true,job:jobs[0],cells:CellTraces,nigra:NigraTrace,
        path:{rates:PathwayData.rates,initial:PathwayData.initial}});
    } catch(error) { stop(error.message); }
  }
  function save(traceOnly) {
    const r=selected(),meta={condition:r.condition,...Object.fromEntries(Object.keys(M.defaults).map(k=>[k,r[k]]))};
    const rows=traceOnly?trace.series.map(s=>({...meta,eventMs:source.ms??null,bouton:source.bouton,slot:source.slot,
      ca:source.ca,totalDA:source.totalDA,volume:source.volume,...s})):results[pick()].events.map(e=>({...meta,...e}));
    downloadCSV(DefenseAssay.csv(rows),`Striatum-pore-${traceOnly?"trace":"events"}.csv`);
  }
  function initialize(createWorker) {
    factory=createWorker;
    $("poreKnobs").innerHTML=sliders(knobs);
    $("poreRates").innerHTML=sliders(rates);
    $("openPores").onclick=()=>DefensePanel.open("pores");
    $("poreFields").oninput=preview;
    $("poreTime").oninput=scrub;
    $("poreMetric").onchange=$("poreEvent").onchange=draw;
    $("porePick").onchange=()=>previewing?draw():replay(pick());
    $("runPores").onclick=run;
    $("resetPores").onclick=()=>{
      for(const el of $("poreFields").querySelectorAll("input")) el.value=el.defaultValue;
      for(const el of $("poreFields").querySelectorAll("select")) el.selectedIndex=0;
      preview();
    };
    $("savePores").onclick=()=>downloadCSV(DefenseAssay.csv(results.map(x=>x.row)),"Striatum-pores.csv");
    $("savePoreTrace").onclick=()=>save(true);
    $("savePoreEvents").onclick=()=>save(false);
    preview();
  }
  return {initialize,close};
})();
