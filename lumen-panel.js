"use strict";

const LumenPanel=(()=>{
  const L=VesicleLumen;
  const controls=[
    ["initialDA","Initial DA",1000,32000,500,""],["sites","Buffer sites",500,32000,500,""],
    ["kd","Intrinsic affinity (Kd)",5,500,5," mM"],["attraction","Site attraction",0,60,1," mV"],
    ["expansion","Osmotic compliance",.1,1.5,.05,"x"],["poreMs","Pore duration",.025,5,.025," ms"],
    ["exchangeMs","Rebinding time",.05,10,.05," ms"]
  ];
  const rates=[
    ["initialPH","Initial lumen pH",5,7.2,.1,""],["initialMV","Initial voltage",0,80,1," mV"],
    ["buffer","Buffer / pH unit",200,1000,20," H+"],["shunt","Counterion shunt",2,40,1," e/s/mV"],
    ["vmat","VMAT2 turnover",0,2,.05,"x"],["pump","V-ATPase activity",0,2,.05,"x"],
    ["permeability","DA permeability",0,3,.05,"x"]
  ];
  const fmt=x=>x==null?"\u2014":Number(x.toPrecision(4)).toString();
  const pct=x=>`${fmt(x*100)}%`;
  const label=r=>`${r.arm} / ${r.fusion}`;
  let createWorker,worker,results=[],trace=[],events=[];
  const selected=()=>results[+$("lumenPick").value];

  function knobs(list) {
    return list.map(([k,title,min,max,step])=>`<label>${title}<output id="lum-out-${k}"></output>
      <input id="lum-${k}" type="range" min="${min}" max="${max}" step="${step}" value="${L.defaults[k]}"></label>`).join("");
  }
  function settings() {
    const mode=$("lumenFusion").value;
    const o={fusion:mode==="full"?"full":"pore",seconds:+$("lumenSeconds").value,
      seed:$("lumenSeed").validity.valid?+$("lumenSeed").value:L.defaults.seed};
    for(const [key,,,,,units] of [...controls,...rates]) {
      const el=$(`lum-${key}`),v=o[key]=+el.value;
      el.style.setProperty("--progress",pct((v-el.min)/(el.max-el.min)));
      $(`lum-out-${key}`).textContent=fmt(v)+units;
    }
    $("lum-poreMs").disabled=$("lum-exchangeMs").disabled=mode==="full";
    return L.settings(o);
  }
  function addRow(body,values) {
    const tr=body.insertRow();
    for(const value of values) tr.insertCell().textContent=typeof value==="number"?fmt(value):value;
    return tr;
  }
  function preview() {
    const o=settings(),both=$("lumenFusion").value==="pair",v=L.initial(o);
    const radius=54*Math.cbrt(v.volume);
    const dots=Array.from({length:100},(_,j)=>{
      const free=j<Math.round(100*v.free/o.initialDA);
      const r=free?radius*.72*Math.sqrt((j+.5)/(100*v.free/o.initialDA)):radius*(.81+.09*(j%2));
      const angle=j*2.39996;
      return `<circle cx="${r*Math.cos(angle)}" cy="${r*Math.sin(angle)}" r="2.1" fill="${free?"#64e8d0":"#ffb564"}"/>`;
    });
    $("lumenDiagram").innerHTML=`<svg viewBox="-85 -85 170 170" role="img" aria-label="Initial free and bound dopamine">
      <circle r="${radius}" stroke="#58899b" stroke-width="4" fill="#0a1926"/>
      <circle r="54" fill="none" stroke="#8bb3bb" stroke-dasharray="2 4"/>${dots.join("")}</svg>`;
    $("lumenInitial").innerHTML=`<b>${fmt(v.freeMM)} mM free</b> of ${fmt(v.totalMM)} mM total<br>
      <strong>${pct(v.bound/o.initialDA)} bound</strong> &middot; ${fmt(40*Math.cbrt(v.volume))} nm lumen`;
    const release=L.escape(o.initialDA,v.volume,o);
    $("lumenPore").textContent=o.fusion==="full"?"Complete emptying releases all cargo by assumption.":
      `${fmt(o.poreMs)} ms pore: ${Math.round(release)} DA released, ${Math.round(o.initialDA-release)} retained.`+
      (both?" Complete emptying is tested separately.":"");
    $("lumenPacket").textContent=o.fusion==="full"?"Full out":"Pore out";
    $("lumenPreview").replaceChildren();
    for(const job of L.arms(o)) {
      const start=L.initial(job),out=L.escape(job.initialDA,start.volume,job);
      addRow($("lumenPreview"),[L.arm(job),start.freeMM,Math.round(start.bound),
        `${fmt(start.volume)}x`,Math.round(out),Math.round(job.initialDA-out)]);
    }
    $("runLumen").textContent=both?"Run eight":"Run four";
    $("lumenStatus").textContent=results.length?"Preview updated. Run to replace the previous results.":
      o.seconds===14400?"Four-hour runs can take several minutes.":"Preview updates immediately. Run to follow 96 vesicles.";
  }

  function busy(on) {
    DefensePanel.lockTabs(on);
    $("lumenFields").disabled=$("resetLumen").disabled=on;
    $("lumenProgress").hidden=!on;
    $("runLumen").textContent=on?"Stop":$("lumenFusion").value==="pair"?"Run eight":"Run four";
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    busy(false);
    $("lumenStatus").textContent=message;
  }
  function close() {
    if(worker) stop(`Stopped. ${results.length} completed conditions.`);
  }
  function run() {
    if(worker) return close();
    if(!$("lumenSeed").reportValidity()) return;
    const o=settings(),jobs=L.arms(o);
    if($("lumenFusion").value==="pair") jobs.push(...L.arms({...o,fusion:"full"}));
    results=[];
    $("lumenResults").hidden=$("saveLumen").disabled=true;
    $("lumenRows").replaceChildren();
    $("lumenPick").replaceChildren();
    $("lumenProgress").value=0;
    $("lumenCaption").textContent=`${o.seconds} s / ${o.initialDA} DA / seed ${o.seed}`;
    $("lumenStatus").textContent="Preparing the matched D1 challenge...";
    busy(true);
    try {
      const active=worker=createWorker();
      active.onerror=e=>{ if(worker===active) stop(e.message || "Worker unavailable."); };
      active.onmessage=({data})=>{
        if(worker!==active) return;
        if(data.error) return stop(data.error);
        if(data.row) {
          const r=data.row,i=results.push(data)-1;
          $("lumenPick").add(new Option(label(r),i));
          const tr=addRow($("lumenRows"),[label(r),Math.round(r.meanDA),r.meanFreeMM,r.meanPerEvent,
            r.windowLeak/1000,r.windowATP/1e6,r.windowHits,r.s30PerMATP]);
          tr.onclick=()=>{ $("lumenPick").value=i; inspect(); };
          $("lumenResults").hidden=$("saveLumen").disabled=false;
          if(!i) most();
          if(results.length===jobs.length) {
            $("lumenPick").value=i;
            inspect();
            return stop(`${jobs.length} conditions complete. Live circuit unchanged.`);
          }
          active.postMessage({lumen:true,job:jobs[i+1]});
        }
        const job=jobs[results.length];
        $("lumenProgress").value=(results.length+(data.progress??0))/jobs.length;
        $("lumenStatus").textContent=`${results.length} / ${jobs.length} complete. ${label({...job,arm:L.arm(job)})}...`;
      };
      active.postMessage({lumen:true,job:jobs[0],cells:CellTraces,nigra:NigraTrace,
        path:{rates:PathwayData.rates,initial:PathwayData.initial}});
    } catch(e) { stop(e.message); }
  }
  function most() {
    const counts=new Array(96).fill(0);
    for(const e of selected().events) if(e.event==="fusion") counts[e.bouton*12+e.slot]++;
    const i=counts.indexOf(Math.max(...counts));
    $("lumenBouton").value=Math.floor(i/12);
    $("lumenSlot").value=i%12;
    inspect();
  }
  function inspect() {
    const {row:r,history,events:allEvents}=selected();
    const match=x=>x.bouton===+$("lumenBouton").value && x.slot===+$("lumenSlot").value;
    trace=history.filter(match); events=allEvents.filter(match);
    const base=results.find(x=>x.row.fusion===r.fusion).row;
    const difference=(key,title)=>base[key]===0?`${title}: baseline zero`:
      `${title} ${r[key]>=base[key]?"+":""}${pct(r[key]/base[key]-1)}`;
    $("lumenComparison").textContent=r===base?"Reference: unbound DA in a fixed volume. Select another condition to compare.":
      `${label(r)} vs neither: `+[difference("meanDA","inventory"),difference("meanFreeMM","free concentration"),
        difference("windowLeak","leak"),difference("windowDA","release")].join(", ")+".";
    if(history.some(x=>Math.abs(x.mV)>150))
      $("lumenComparison").textContent+=" Extreme voltage sampled (>150 mV). The linear counterion model is not reliable here.";
    for(const tr of $("lumenRows").rows) tr.classList.toggle("chosen",tr.sectionRowIndex===+$("lumenPick").value);
    const body=$("lumenEvents");
    body.replaceChildren();
    for(const e of events) addRow(body,[e.seconds,e.event,e.totalDA,e.outDA,e.retainedDA,e.pH,e.postPH]);
    if(!events.length) addRow(body,["No events in this slot"]).cells[0].colSpan=7;
    draw();
  }
  function draw() {
    const i=+$("lumenTime").value,r=trace[i],metric=$("lumenMetric").value;
    const pools=metric==="totalDA",keys=pools?["totalDA","freeDA","boundDA"]:[metric];
    const colors=pools?["#d6e4f2","#64e8d0","#ffb564"]:["#64e8d0"];
    const values=trace.flatMap(x=>keys.map(k=>x[k]));
    const low=pools?0:Math.min(...values),high=Math.max(...values,low+1e-5);
    const x=t=>72+529*t/trace.at(-1).seconds,y=v=>151-116*(v-low)/(high-low);
    const lines=keys.map((k,j)=>`<polyline points="${trace.map(s=>`${x(s.seconds)},${y(s[k])}`).join(" ")}"
      stroke="${colors[j]}" fill="none" stroke-width="2.5"/>`);
    const ticks=events.map(e=>`M${x(e.seconds)} 35v116`).join("");
    const legend=pools?`<text x="72" y="20">Total</text><text x="162" y="20" fill="${colors[1]}">Free</text>
      <text x="247" y="20" fill="${colors[2]}">Bound</text>`:`<text x="72" y="20">${$("lumenMetric").selectedOptions[0].text}</text>`;
    $("lumenPlot").innerHTML=`<svg viewBox="0 0 625 180" role="img" aria-label="Selected vesicle history">
      <g fill="#c9d8e6">${legend}<text x="62" y="40" text-anchor="end">${fmt(high)}</text>
      <text x="62" y="154" text-anchor="end">${fmt(low)}</text>
      <text x="72" y="173">0 s</text><text x="601" y="173" text-anchor="end">${trace.at(-1).seconds} s</text></g>
      <path d="M72 35H601M72 151H601" stroke="#365167"/><path d="${ticks}" stroke="#72a1b4" opacity=".3"/>
      ${lines.join("")}<path d="M${x(r.seconds)} 30V156" stroke="white" stroke-dasharray="3 4"/>
      <circle cx="${x(r.seconds)}" cy="${y(r[metric])}" fill="white" r="4"/></svg>`;
    $("lumenTime").style.setProperty("--progress",pct(i/64));
    $("lumenAt").textContent=`${r.seconds} s`;
    const metrics=[["Free / bound DA",`${fmt(r.freeDA)} / ${fmt(r.boundDA)}`],["Free concentration",`${fmt(r.freeMM)} mM`],
      ["Relative volume",`${fmt(r.relativeVolume)}x`],["Lumen pH",fmt(r.pH)],["Voltage",`${fmt(r.mV)} mV`],
      ["VMAT2 / pumps",`${r.transporters} / ${r.pumps}`]];
    $("lumenReadout").innerHTML=metrics.map(([key,v])=>`<div>${key}<b>${v}</b></div>`).join("");
    $("lumenLifetime").textContent=`Generation ${r.generation+1}, age ${fmt(r.ageHours)} h. `+
      `${r.fusions} fusions, ${fmt(r.lifetimeRelease)} DA released and ${fmt(r.lifetimeLeak)} DA leaked while tracking this generation.`;
  }
  function exportTrace(key) {
    const data=selected(),r=data.row;
    const {seconds,...inputs}=L.settings(r);
    const meta={...inputs,arm:r.arm,exposureSeconds:seconds,dtMs:r.dtMs,anatomy:r.anatomy};
    downloadCSV(DefenseAssay.csv(data[key].map(x=>({...meta,...x,bouton:x.bouton+1,slot:x.slot+1,
      generation:x.generation+1}))),`Striatum-vesicle-${key}.csv`);
  }
  function initialize(factory) {
    createWorker=factory;
    $("lumenKnobs").innerHTML=knobs(controls);
    $("lumenRates").innerHTML=knobs(rates);
    for(const [key,n] of [["lumenBouton",8],["lumenSlot",12]])
      for(let i=0;i<n;i++) $(key).add(new Option(String(i+1),i));
    $("openLumens").onclick=()=>DefensePanel.open("lumens");
    $("runLumen").onclick=run;
    $("lumenFields").oninput=preview;
    $("resetLumen").onclick=()=>{
      for(const el of $("lumenFields").querySelectorAll("input")) el.value=el.defaultValue;
      for(const el of $("lumenFields").querySelectorAll("select")) el.selectedIndex=0;
      preview();
    };
    $("lumenPick").onchange=$("lumenBouton").onchange=$("lumenSlot").onchange=inspect;
    $("lumenTime").oninput=$("lumenMetric").onchange=draw;
    $("lumenMost").onclick=most;
    $("saveLumen").onclick=()=>downloadCSV(DefenseAssay.csv(results.map(x=>x.row)),"Striatum-lumens.csv");
    $("saveLumenEvents").onclick=()=>exportTrace("events");
    $("saveLumenHistory").onclick=()=>exportTrace("history");
    preview();
  }
  return {initialize,close};
})();
