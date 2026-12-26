"use strict";

const StoragePanel=(()=>{
  const V=VesicleAssay;
  const knobs=[
    ["vmat","VMAT2 capacity",0,2],["daLeak","Passive DA leak",0,3],
    ["hLeak","Proton permeability",0,4],["pumps","V-ATPase abundance",0,2],
    ["efficiency","Pump coupling",.25,1],["old","Initially worn",0,1],
    ["wear","Vesicle wear",0,3],["replacement","Replacement rate",0,4]
  ];
  const num=x=>x==null?"\u2014":Number(x.toPrecision(4)).toString();
  const pct=x=>`${num(100*x)}%`;
  const label=r=>`${r.settingDA/1000}k DA`;
  let createWorker,worker,started=false,rows=[],previous=[],settings,points,selected=0;
  function options() {
    $("storageCap").disabled=$("storageMode").value==="ceiling";
    const values={mode:$("storageMode").value,seconds:+$("storageTime").value,
      prefillCap:$("storageCap").disabled?16000:+$("storageCap").value,
      leakPower:+$("storageLaw").value,oldLeak:+$("storageAgeLeak").value,supply:+$("storageSupply").value,
      holo:+$("storageHolo").value,route:$("storageRoute").value};
    for(const [key] of knobs) {
      const slider=$(`storage-${key}`),x=values[key]=+slider.value;
      slider.style.setProperty("--progress",pct((x-slider.min)/(slider.max-slider.min)));
      $(`storage-out-${key}`).textContent=key==="old"?pct(x):
        key==="efficiency"?`${num(x*10/3)} H+/ATP`:`${num(x)}x`;
    }
    return V.settings(values);
  }
  function plan() {
    const o=options();
    $("storagePlan").textContent=(o.mode==="ceiling"?
      "Start every vesicle at 1,000 DA. Long runs allow time to approach the ceiling.":
      `Start at different fills with a common ${o.prefillCap/1000}k DA ceiling. Early release can draw on stored DA.`)+
      " Each setting includes a 3D probe and 30 min of simulated recovery. "+
      (o.seconds>=3584?"Long sweeps may take many minutes. ":"")+"Closing stops the worker.";
    if(rows.length && !worker) $("storageStatus").textContent="Controls changed. Run again to update the curve.";
  }
  function busy(on) {
    DefensePanel.lockTabs(on);
    $("storageFields").disabled=$("resetStorage").disabled=on;
    $("storageProgress").hidden=!on;
    $("runStorage").textContent=on?"Stop":"Run sweep";
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    busy(false);
    if(!rows.length) $("storagePeak").textContent="Choose settings and run a sweep to plot the response.";
    else if(rows.length<points.length) $("storagePeak").textContent="Incomplete sweep. Only completed settings are available.";
    $("storageStatus").textContent=message;
  }
  function close() {
    if(worker) stop(`Stopped. ${rows.length} settings complete.`);
  }
  function run() {
    if(worker) return close();
    const next=options();
    if(rows.length===points?.length) previous=rows;
    if(previous[0]?.mode!==next.mode || previous[0]?.seconds!==next.seconds) previous=[];
    settings=next;
    points=V.grid.filter((_,i)=>$("storageGrid").value==="16" || i%3===0);
    rows=[]; selected=0;
    $("storageResults").hidden=$("saveStorage").disabled=true;
    $("storagePlot").replaceChildren();
    $("storagePeak").textContent="Preparing matched D1 calcium and tonic controls...";
    $("storagePick").replaceChildren();
    $("storageBadge").textContent=`${settings.seconds} s / ${points.length} settings`;
    $("storageLead").textContent=`${settings.mode==="prefill"?"Starting content":"Refill ceiling"}: 1k to 16k molecules per vesicle. `+
      `${settings.leakPower===1?"Linear":"Quadratic"} DA leak, ${settings.supply}x synthesis. S30 measures retained AMPA contrast after a matched dopamine probe.`;
    $("storageProgress").value=0;
    $("storageStatus").textContent="Preparing the local simulation...";
    busy(true);
    try {
      const active=worker=createWorker();
      const send=()=>active.postMessage({job:settings,settingDA:points[rows.length],
        ...(!rows.length?{cells:CellTraces,nigra:NigraTrace,path:{rates:PathwayData.rates,initial:PathwayData.initial}}:{})});
      active.onerror=e=>{ if(active===worker) stop(e.message || "Worker unavailable."); };
      active.onmessage=({data})=>{
        if(worker!==active) return;
        if(data.error) return stop(data.error);
        if(data.row) {
          rows.push(data.row);
          $("storagePick").add(new Option(label(data.row),rows.length-1));
          $("storageResults").hidden=$("saveStorage").disabled=false;
          if(rows.length===points.length) {
            stop(`${rows.length} settings complete. Live circuit unchanged.`);
            const top=V.peak(rows,$("storageMetric").value);
            draw(top?rows.indexOf(top.best):0);
            return;
          }
          draw(selected);
          send();
        }
        $("storageProgress").value=(rows.length+(data.progress??0))/points.length;
        $("storageStatus").textContent=`${rows.length} / ${points.length} complete. Testing ${points[rows.length]/1000}k DA...`;
      };
      send();
    } catch(e) { stop(e.message); }
  }

  function curve(key,peak) {
    const valid=r=>Number.isFinite(r[key]),series=[...rows,...previous].filter(valid);
    if(!series.length) {
      $("storagePlot").textContent="No finite ratio: the denominator is zero.";
      return;
    }
    const limit=Math.max(...series.map(r=>r.meanMM),1)*1.05;
    const low=Math.min(0,...series.map(r=>r[key])),high=Math.max(0,...series.map(r=>r[key]));
    const x=r=>79+515*r.meanMM/limit,y=v=>174-143*(v-low)/(high-low || 1);
    const line=data=>data.filter(valid).map(r=>`${x(r)},${y(r[key])}`).join(" ");
    const ticks=[0,.5,1].map(t=>{
      const v=low+t*(high-low);
      return `<path d="M79 ${y(v)}H594" stroke="#2a4358"/><text x="69" y="${y(v)+4}" text-anchor="end">${num(v)}</text>
        <text x="${79+515*t}" y="193" text-anchor="middle">${Math.round(limit*t)}</text>`;
    }).join("");
    const dots=rows.map((r,i)=>valid(r)?`<circle data-index="${i}" cx="${x(r)}" cy="${y(r[key])}"
      fill="${peak.near.includes(r)?"#ffb161":"#61e2cc"}" r="${i===selected?6:4}"
      stroke="${i===selected?"white":"#132534"}" stroke-width="2">
      <title>${label(r)} / ${num(r.meanMM)} mM / ${num(r[key])}</title></circle>`:"");
    dots.push(dots.splice(selected,1)[0]);
    $("storagePlot").innerHTML=`<svg viewBox="0 0 634 224" role="img" aria-label="Selected response versus achieved vesicle concentration">
      <g fill="#adc4da">${ticks}<text x="337" y="215" text-anchor="middle">Mean vesicular DA (mM)</text></g>
      <path d="M${x(rows[selected])} 30V174" stroke="#8297a8" stroke-dasharray="2 4"/>
      <g stroke-width="2.5" fill="none" stroke-linejoin="round">
        <polyline stroke="#9aabbd" stroke-dasharray="6 4" points="${line(previous)}"/>
        <polyline stroke="#61e2cc" points="${line(rows)}"/></g>${dots.join("")}</svg>`;
  }
  function draw(index) {
    if(!rows.length) return;
    selected=index;
    const r=rows[index],key=$("storageMetric").value,peak=V.peak(rows,key);
    $("storagePick").value=index;
    curve(key,peak);
    const complete=rows.length===points.length;
    $("storagePeak").textContent=!peak?"Metric unavailable.":!complete?"Partial sweep. More points are needed to compare settings.":
      `Best tested: ${num(peak.best[key])} at ${label(peak.best)} (${num(peak.best.meanMM)} mM achieved). `+
      `Gold: ${peak.near.length} within 1%. `+(peak.edge?"This includes a grid edge; no distinct interior optimum.":"Interior peak on this grid only.");
    const values=[["Mean vesicular DA",`${num(r.meanMM)} mM`],["Gradient",pct(r.gradient)],
      ["Final worn fraction",pct(r.finalOld)],["S30 contrast",`${num(r.contrast_ampa30)} pp`],
      ["DA out / ATP",num(r.daPerATP)],["Hits / 64 s",num(r.windowHits)]];
    $("storageMetrics").innerHTML=values.map(([k,v])=>`<div>${k}<b>${v}</b></div>`).join("");
    $("storageDetail").textContent=`Final 64 s: ${num(r.windowDA/1000)}k DA released, ${num(r.windowLeak/1000)}k leaked into cytosol. `+
      `Vesicle inventory ${r.windowChangeDA>=0?"+":""}${num(r.windowChangeDA/1000)}k DA. Refill estimate: ${num(r.refillDebtATP/1000)}k ATP.`;
    const share=r.pumpATP/r.totalATP,renew=r.replaceATP/r.totalATP;
    $("storageCosts").innerHTML=`<div><i style="width:${pct(share)}"></i><i style="width:${pct(renew)}"></i></div>
      Whole run: <b>${pct(share)} pump</b> &middot; <strong>${pct(renew)} replacement</strong> &middot; ${pct(1-share-renew)} other ATP`;
    const prior=previous.find(a=>a.settingDA===r.settingDA);
    const changes=previous.length?Object.keys(settings).filter(k=>settings[k]!==previous[0][k])
      .map(k=>`${k}: ${previous[0][k]} to ${settings[k]}`).join(", "):"";
    $("storageChange").textContent=previous.length?`Dashed: previous sweep (${changes || "same controls"}). `+
      (prior?`At ${label(r)}: ${num(prior[key])} before, ${num(r[key])} now.`:""):"Change one control and rerun to overlay the previous sweep.";
    const body=$("storageRows");
    body.replaceChildren();
    rows.forEach((a,i)=>{
      const tr=body.insertRow();
      if(i===index) tr.className="chosen";
      tr.onclick=()=>draw(i);
      for(const v of [a.settingDA,a.meanMM,a.windowDA/1000,a.windowLeak/1000,a.windowATP/1e6,a.windowHits,a.contrast_ampa30])
        tr.insertCell().textContent=num(v);
    });
  }
  function initialize(factory) {
    createWorker=factory;
    $("storageKnobs").innerHTML=knobs.map(([key,title,min,max])=>`<label>${title}
      <output id="storage-out-${key}"></output><input type="range" id="storage-${key}" min="${min}"
      max="${max}" step=".05" value="${V.defaults[key]}"></label>`).join("");
    $("openStorage").onclick=()=>DefensePanel.open("storage");
    $("runStorage").onclick=run;
    $("resetStorage").onclick=()=>{
      for(const input of $("storageFields").querySelectorAll("input")) input.value=input.defaultValue;
      for(const select of $("storageFields").querySelectorAll("select")) select.selectedIndex=0;
      plan();
    };
    $("storageFields").oninput=plan;
    $("storageMetric").onchange=()=>draw(selected);
    $("storagePick").onchange=e=>draw(+e.target.value);
    $("storagePlot").onclick=e=>{
      const id=e.target.closest("circle")?.dataset.index;
      if(id!=null) draw(+id);
    };
    $("saveStorage").onclick=()=>downloadCSV(DefenseAssay.csv(rows),"Striatum-vesicle-storage.csv");
    plan();
  }
  function preview() {
    if(!started) { started=true; run(); }
  }
  return {initialize,preview,close};
})();
