"use strict";

const NoisePanel=(()=>{
  const N=MolecularNoise;
  const colors=["#5de2e2","#69e3ac","#ffb161"];
  const num=x=>Number(x.toPrecision(4)).toString();
  const pct=x=>`${num(100*x)}%`;
  const band=x=>`${pct(x.fraction)} (${pct(x.lo)} to ${pct(x.hi)})`;
  const name=h=>h===1?"WT":pct(h);
  let worker,rows=[],summary,reference,trace=[],selected,request=0,previewed=false;

  // Do not pass the live anatomy or circuit to this isolated experiment.
  function workerMain() {
    let model,driver,cache;
    self.onmessage=({data})=>{
      try {
        if(data.options) {
          const f=makeOxidativeDomains(),k=makeRedoxKinetics(f),d=makeTerminalDefense();
          const b=makeBouton(data.rates,k,d),x=makeStriatalField(b);
          model=makeMolecularNoise(b,d,f,k,makeBurstProtocol(b,x),data.events);
          driver=model.drive(data.options,progress=>postMessage({progress}));
          postMessage({reference:driver.reference});
          if(data.replayOnly) return;
          let batch=[];
          for(let i=0;i<driver.o.trials;i++) {
            for(const h of model.activities) batch.push(model.simulate(driver,i,h));
            if(batch.length>=24 || i+1===driver.o.trials) {
              postMessage({batch});
              batch=[];
            }
          }
        } else {
          const {trial,holo,start,id}=data;
          if(!cache || cache.trial!==trial || cache.holo!==holo) {
            const path=[];
            model.simulate(driver,trial,holo,path);
            cache={trial,holo,path};
          }
          const {path}=cache;
          const end=Math.min(start+30,driver.o.seconds);
          let left=0,right=path.length;
          while(right-left>1) {
            const mid=(right+left)>>1;
            if(path[mid].seconds<=start) left=mid; else right=mid;
          }
          const trace=[{...path[left],seconds:start}];
          while(right<path.length && path[right].seconds<=end) trace.push(path[right++]);
          if(trace.at(-1).seconds<end) trace.push({...trace.at(-1),seconds:end});
          postMessage({id,trace});
        }
      } catch(error) { postMessage({error:error.message}); }
    };
  }

  function table(headers,body) {
    return `<div class="defense-scroll"><table><thead><tr>${headers.map(x=>`<th>${x}</th>`).join("")}</tr></thead>`+
      `<tbody>${body.map(row=>`<tr>${row.map(x=>`<td>${x}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  }

  function distribution() {
    const low=Math.min(...rows.map(r=>r.quinone)),high=Math.max(...rows.map(r=>r.quinone));
    const step=Math.max(1,Math.ceil((high-low+1)/40)),n=Math.floor((high-low)/step)+1;
    const bins=N.activities.map(()=>Array(n).fill(0));
    for(const r of rows) bins[N.activities.indexOf(r.holo)][Math.floor((r.quinone-low)/step)]++;
    const peak=Math.max(...bins.flat()),width=510/n;
    const tick=x=>72+(x-low+.5)*width/step;
    const highlight=Math.floor((selected.quinone-low)/step);
    const layers=bins.map((counts,i)=>{
      const y=48+i*51;
      const bars=counts.map((count,j)=>{
        const h=count/peak*36,from=low+j*step;
        return `<rect x="${72+j*width}" y="${y-h}" width="${width-1}" height="${h}"
          opacity="${j===highlight && selected.holo===N.activities[i]?1:.64}">
          <title>${from}${step>1?` to ${from+step-1}`:""} adducts: ${count} terminals</title></rect>`;
      }).join("");
      return `<g fill="${colors[i]}"><text x="8" y="${y-10}">${name(N.activities[i])}</text>
        <path d="M72 ${y}h510" stroke="#3b5266"/>${bars}</g>`;
    }).join("");
    const x=tick(reference.quinone);
    $("noiseDistribution").innerHTML=`<svg viewBox="0 0 612 181" role="img" aria-label="Quinone adduct distributions for matched terminals, common count and frequency scales">
      ${layers}<path d="M${x} 5V151" stroke="#eee" stroke-dasharray="3 4"/>
      <g fill="#b1c6d6"><text x="72" y="172">${low}</text><text x="327" y="172" text-anchor="middle">adducts</text>
      <text x="582" y="172" text-anchor="end">${low+n*step-1}</text></g></svg>
      <p>Dashed: continuous WT (${num(reference.quinone)}). Bars count terminals in bins of ${step}; tallest bar: ${peak}. Bright bin: selected terminal.</p>`;
  }

  function results() {
    const o=rows[0];
    summary=N.summarize(rows);
    const [wt,,low]=summary;
    $("noiseBadge").textContent=`${wt.n} per activity`;
    $("noiseLead").textContent=`${o.arm} / ${o.route} / ${o.seconds} s / seed ${o.seed} / ${
      o.copies?`${o.copies} mean WT sites`:"fixed activity"} / DAQ bias ${o.sourceBias}. Same inputs in each triplet.`;
    $("noiseTail").innerHTML=table(["NQO1","Mean","P50","P95","P99",`At least ${wt.highCut} (95% CI)`],
      summary.map(x=>[name(x.holo),num(x.quinone.mean),x.quinone.median,x.quinone.p95,
        x.n>=100?x.quinone.p99:"&mdash;",band(x.high)]));
    $("noiseContrast").textContent=`High burden = at least 110% of continuous WT. At 5% activity, ${low.enter.hits} entered and ${low.leave.hits} left that tail vs matched WT. ${low.changed.hits} of ${wt.n} pairs differed in adduct count. ${
      wt.n<100?"P99 hidden below 100 trials. ":""}Intervals reflect sampling, not biological uncertainty.`;
    const columns=(label,fn)=>[label,...summary.map(fn)];
    $("noiseRisk").innerHTML=table(["Readout","WT","40%","5%"],[
      columns("Mean GSSG count",x=>num(x.meanSS)),
      columns("Time at 0 GSSG",x=>pct(x.zeroFraction)),
      columns("Minimum GSH, P05",x=>x.minG.p05),
      columns("GSH low for 1 s",x=>`${x.depleted.hits}/${x.n}`),
      columns("Minimum GPX4, P05",x=>pct(x.minGPX4.p05)),
      columns("GPX4 below 95%",x=>`${x.impaired.hits}/${x.n}`),
      columns("Mean NQO1 turns",x=>num(x.nqo.mean)),
      columns("No NQO1 turns",x=>pct(x.noTurn.fraction)),
      ...(o.copies?[columns("No active sites",x=>pct(x.noSites.fraction))]:[])
    ]);
    $("noiseFoot").textContent=`Continuous WT averages ${num(reference.meanSS)} matrix GSSG molecules. Zero oxidized GSSG is not GSH depletion. Low GSH means less than 90% of ${o.startGSH} starting molecules for at least 1 s. At 5%, low GSH: ${band(low.depleted)}; GPX4 below 95%: ${band(low.impaired)}. Thresholds are illustrative.`;
    const trial=$("noiseTrial");
    trial.replaceChildren();
    for(let i=0;i<wt.n;i++) trial.add(new Option(`#${i+1}`,i));
    $("noiseWindow").max=o.seconds-30;
    $("noiseWindow").value=0;
    $("noiseResults").hidden=false;
    inspect();
  }

  function inspect() {
    const trial=+$("noiseTrial").value,holo=+$("noiseHolo").value;
    selected=rows.find(r=>r.trial===trial && r.holo===holo);
    distribution();
    const r=selected;
    const pair=rows.filter(x=>x.trial===trial);
    $("noiseTurn").disabled=!rows.some(x=>x.holo===holo && x.nqo);
    $("noiseReadout").textContent=`Full run: ${r.quinone} quinone adducts (${r.surface} surface), ${r.nqo} NQO1 turns${r.copies?`, ${r.activeSites} active sites`:""}. Minimum GSH ${r.minG}; peak GSSG ${r.peakSS}. Longest low GSH interval ${num(r.longestLow)} s. Matched WT / 40% / 5%: ${pair.map(x=>x.quinone).join(" / ")} adducts and ${pair.map(x=>x.nqo).join(" / ")} NQO1 turns.`;
    slice();
  }
  function slice() {
    trace=[];
    $("saveNoiseTrace").disabled=true;
    $("noisePlot").textContent="Replaying terminal...";
    if(!worker) launch(N.settings(rows[0]),true);
    worker?.postMessage({trial:selected.trial,holo:selected.holo,start:+$("noiseWindow").value,id:++request});
  }
  function plot() {
    if(!trace.length) return;
    const key=$("noiseMetric").value,start=trace[0].seconds,end=trace.at(-1).seconds;
    const values=trace.map(x=>x[key]),min=Math.min(...values),max=Math.max(min+1,...values);
    const y=x=>106-(x-min)/(max-min)*84;
    let path=`M70 ${y(values[0])}`,last=values[0];
    for(const r of trace) if(r[key]!==last) {
      path+=`H${70+515*(r.seconds-start)/(end-start)}V${y(r[key])}`;
      last=r[key];
    }
    const label=$("noiseMetric").selectedOptions[0].text;
    $("noisePlot").innerHTML=`<svg viewBox="0 0 612 140" role="img" aria-label="${label}, ${start} to ${end} seconds">
      <g stroke="#294154"><path d="M70 22H585M70 106H585M327 22V106" /></g>
      <path fill="none" stroke="${colors[N.activities.indexOf(selected.holo)]}" stroke-width="1.8" d="${path}H585"/>
      <g fill="#c2d1df"><text x="60" y="27" text-anchor="end">${max}</text><text x="60" y="111" text-anchor="end">${min}</text>
      <text x="70" y="130">${start} s</text><text x="327" y="130" text-anchor="middle">${label}</text>
      <text x="585" y="130" text-anchor="end">${end} s</text></g></svg>`;
  }

  function busy(on) {
    $("noiseFields").disabled=on;
    DefensePanel.lockTabs(on);
    $("runNoise").textContent=on?"Stop":"Run ensemble";
    $("noiseProgress").hidden=!on;
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    busy(false);
    $("noiseStatus").textContent=message;
  }
  function launch(options,replayOnly=false) {
    const factories=[makeOxidativeDomains,makeRedoxKinetics,makeTerminalDefense,makeBouton,
      makeStriatalField,makeBurstProtocol,makeMolecularNoise];
    const url=URL.createObjectURL(new Blob([`"use strict";\n${factories.join("\n")}\n(${workerMain})();`],
      {type:"text/javascript"}));
    try {
      const current=worker=new Worker(url);
      current.onerror=e=>{ if(current===worker) stop(e.message || "Worker unavailable."); };
      current.onmessage=({data})=>{
        if(current!==worker) return;
        if(data.error) return stop(data.error);
        if(data.reference) reference=data.reference;
        if(data.progress!=null && !replayOnly) $("noiseProgress").value=data.progress*.25;
        if(data.batch) {
          rows.push(...data.batch);
          const n=rows.length/3;
          $("saveNoise").disabled=false;
          $("noiseProgress").value=.25+.75*n/options.trials;
          $("noiseStatus").textContent=`${n} / ${options.trials} triplets complete.`;
          if(n===options.trials) {
            busy(false);
            results();
          }
        }
        if(data.trace && data.id===request) {
          trace=data.trace;
          plot();
          $("saveNoiseTrace").disabled=false;
        }
      };
      current.postMessage({options,events:DefenseAssay.events,rates:PathwayData.rates,replayOnly});
    } catch(error) { stop(error.message); }
    finally { URL.revokeObjectURL(url); }
  }
  function run() {
    if($("noiseFields").disabled) return stop(`Stopped. ${rows.length/3} triplets available for CSV.`);
    if(!$("noiseSeed").reportValidity()) return;
    const options=N.settings({trials:+$("noiseTrials").value,seconds:+$("noiseTime").value,
      seed:+$("noiseSeed").value,arm:$("noiseArm").value,route:$("noiseRoute").value,
      copies:+$("noiseCopies").value,sourceBias:+$("noiseSource").value});
    worker?.terminate();
    rows=[]; trace=[];
    $("noiseResults").hidden=$("saveNoise").disabled=true;
    $("noiseProgress").value=0;
    $("noiseBadge").textContent="";
    $("noiseLead").textContent="Calculating the common WT environment, then sampling individual reactions at 100%, 40% and 5% NQO1 activity.";
    $("noiseStatus").textContent="Conditioning eight terminals...";
    busy(true);
    launch(options);
  }
  function plan() {
    const n=+$("noiseTrials").value;
    $("noisePlan").textContent=`${3*n} simulations on one device. `+
      (n*+$("noiseTime").value>=900000?"Large runs can take several minutes. ":"")+
      "Closing stops the worker. CSV includes completed triplets.";
  }
  function show(mode) {
    for(const [key,value] of [["defense",false],["noise",true],["profile","profiles"],["storage","storage"],
      ["lumen","lumens"],["pore","pores"],["wave","waveforms"]]) {
      $(`${key}Tab`).setAttribute("aria-pressed",mode===value);
      $(`${key}Lab`).hidden=mode!==value;
    }
    if(mode==="storage") StoragePanel.preview();
    if(mode==="profiles") PopulationPanel.preview();
    if(mode===true && !previewed) { previewed=true; run(); }
  }
  function initialize() {
    for(const [key,label] of Object.entries(TerminalDefense.cases))
      $("noiseArm").add(new Option(`${key} / ${label}`,key));
    $("defenseTab").onclick=()=>show(false);
    $("noiseTab").onclick=()=>show(true);
    $("profileTab").onclick=()=>show("profiles");
    $("storageTab").onclick=()=>show("storage");
    $("lumenTab").onclick=()=>show("lumens");
    $("poreTab").onclick=()=>show("pores");
    $("waveTab").onclick=()=>show("waveforms");
    $("runNoise").onclick=run;
    $("noiseFields").oninput=plan;
    $("noiseHolo").onchange=$("noiseTrial").onchange=inspect;
    $("noiseWindow").oninput=slice;
    $("noiseMetric").onchange=plot;
    $("noiseTurn").onclick=()=>{
      const turns=rows.filter(x=>x.holo===selected.holo && x.nqo);
      const hit=turns.find(x=>x.trial>selected.trial)??turns[0];
      $("noiseTrial").value=hit.trial;
      $("noiseWindow").value=Math.floor(hit.firstNqo)-15;
      $("noiseMetric").value="nqo";
      inspect();
    };
    $("noiseExtreme").onclick=()=>{
      const high=rows.filter(r=>r.holo===+$("noiseHolo").value).reduce((a,b)=>a.quinone>=b.quinone?a:b);
      $("noiseTrial").value=high.trial;
      inspect();
    };
    $("saveNoise").onclick=()=>downloadCSV(N.csv(rows),"Striatum-noise.csv");
    $("saveNoiseTrace").onclick=()=>{
      const {seconds,...o}=N.settings(selected);
      downloadCSV(N.csv(trace.map(r=>({...o,duration_s:seconds,trial:selected.trial,holo:selected.holo,...r}))),
        "Striatum-molecule-trace.csv");
    };
    plan();
  }
  function close() {
    if(worker) stop($("noiseFields").disabled?`Stopped. ${rows.length/3} triplets available for CSV.`:$("noiseStatus").textContent);
  }
  return {initialize,show,close};
})();
