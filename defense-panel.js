"use strict";

const DefensePanel=(()=>{
  const D=TerminalDefense;
  const knobs=[
    ["expression","GR expression",0,2,1],["matrixGR","GR to matrix",0,1,.25],
    ["nearGR","Cytosolic GR within 40 nm",0,1,.1],["sourceBias","DAQ: rim to outer membrane",-1,1,.6],
    ["astroSupport","Astrocyte support",0,2,1],["shuttle","MAO shuttle fraction",0,1,.65]
  ];
  const rates=[
    ["g6pd","G6PD / PPP"],["idh1","IDH1"],["idh2","IDH2"],["nnt","NNT"],
    ["transfer","Redox shuttle"],["nadhUse","NQO1 NADH availability",0,1,.5],
    ["susceptibility","Target sensitivity: low to high",-1,1,0],
    ["protease","Proteases"],["pink1","PINK1"],["lysosome","Lysosomes"],["delivery","Axonal delivery"]
  ];
  const controls=[...knobs,...rates];
  const names=["Respiratory complexes","Membrane lipids","GPX4","Chaperones","Mitofilin","Parkin","GCase"];
  const fmt=x=>x==null?"\u2014":Number(x.toPrecision(6)).toString();
  const percent=x=>`${fmt(100*x)}%`;
  const title=r=>`${r.arm} / ${percent(r.holo)} / ${r.route}`;
  const rows=[];
  let worker;

  // Only local factories enter the blob. Pass anatomy and settings as data,
  // never as source. A separate cell and clock keep the live circuit untouched.
  function workerMain() {
    let ctx;
    self.onmessage=({data})=>{
      try {
        if(!ctx) {
          CellTraces=data.cells; NigraTrace=data.nigra;
          ActiveChannels=makeActiveChannels(); Nigra=makeNigra(); SpineDynamics=makeSpineDynamics();
          Anatomy=makeAnatomy(); Homeostasis=makeHomeostasis(); CellSystems=makeCellSystems();
          SpinyCable=makeSpinyCable();
          const model=makeStriatum(),chem=makeRedoxKinetics(makeOxidativeDomains());
          const field=makeReleaseField(),pathway=makeDopaminePathway(data.path,field,chem);
          const pulse=makePulseTrace(model,pathway,SpineDynamics,data.path,field);
          const defense=makeTerminalDefense(),bouton=makeBouton(data.path.rates,chem,defense);
          const tissue=makeStriatalField(bouton);
          const protocol=makeBurstProtocol(bouton,tissue);
          const spines=makeSpineAssay(model,pulse,SpineDynamics);
          const assay=makeDefenseAssay(bouton,tissue,protocol,defense,spines);
          const lumen=makeVesicleLumen(bouton,protocol,tissue,assay);
          const pore=makePoreMobilization(bouton,lumen,assay);
          if(data.wave) {
            const waves=makeWaveformAssay(bouton,tissue,protocol,pore,spines);
            const options=waves.settings(data.job);
            const shapes=waves.sources(options,progress=>self.postMessage({progress:progress*.45}));
            self.postMessage({progress:.45});
            const input=spines.replay();
            const pair=waves.run(options,input,shapes,progress=>self.postMessage({progress:.55+.45*progress}),true);
            return self.postMessage({pair});
          }
          ctx={assay,context:assay.setup(data.lumen || data.pore?10:20),
            storage:makeVesicleAssay(bouton,protocol,tissue,assay),lumen,pore};
        }
        const report=progress=>self.postMessage({progress});
        if(data.pore) return self.postMessage(ctx.pore.run(data.job,ctx.context,report,true));
        if(data.lumen) return self.postMessage(ctx.lumen.run(data.job,ctx.context,report));
        const row=data.settingDA?ctx.storage.run(data.job,data.settingDA,ctx.context,report):
          ctx.assay.run(data.job,ctx.context,report);
        self.postMessage({row});
      } catch(error) { self.postMessage({error:error.message}); }
    };
  }
  function createWorker() {
    const factories=[makeActiveChannels,makeNigra,makeSpineDynamics,makeAnatomy,makeHomeostasis,makeCellSystems,
      makeSpinyCable,makeStriatum,makeRedoxKinetics,makeOxidativeDomains,makeReleaseField,makeDopaminePathway,
      makePulseTrace,makeTerminalDefense,makeBouton,makeStriatalField,makeDefenseAssay,makeBurstProtocol,makeSpineAssay,
      makeVesicleAssay,makeVesicleLumen,makePoreMobilization,makeWaveformAssay];
    const url=URL.createObjectURL(new Blob([`"use strict";
      let CellTraces,NigraTrace,ActiveChannels,Nigra,SpineDynamics,Anatomy,Homeostasis,CellSystems,SpinyCable;
      ${factories.join("\n")}
      (${workerMain})();`],{type:"text/javascript"}));
    try { return new Worker(url); } finally { URL.revokeObjectURL(url); }
  }

  function settings() {
    const group=$("defenseMode").value;
    const fixed=group==="all" || group==="nine";
    const arm=$("defenseArm").value;
    $("defenseArm").disabled=fixed;
    $("defenseHolo").disabled=group==="all";
    $("defenseRoute").disabled=group==="all" || group==="pair";
    $("def-expression").disabled=fixed;
    $("def-matrixGR").disabled=fixed || arm==="B" || arm==="C";
    const job={arm,seconds:+$("defenseTime").value,holo:+$("defenseHolo").value,route:$("defenseRoute").value};
    for(const [key,,,,initial=1] of controls) {
      const input=$(`def-${key}`);
      const v=job[key]=input.disabled?initial:+input.value;
      input.style.setProperty("--progress",`${100*(v-input.min)/(input.max-input.min)}%`);
      $(`def-out-${key}`).textContent=fmt(v);
    }
    if(!fixed && (arm==="B" || arm==="C")) $("def-out-matrixGR").textContent="preset";
    if(fixed) {
      const all=DefenseAssay.matrix(job);
      return group==="all"?all:all.filter(x=>x.holo===job.holo && x.route===job.route);
    }
    return group==="pair"?["peroxide","shuttle"].map(route=>({...job,route})):[job];
  }

  function diagram(d) {
    const total=d.grBulk+d.grNear+d.grMatrix;
    for(const name of ["Bulk","Near","Matrix"])
      $(`share${name}`).textContent=total?percent(d[`gr${name}`]/total):"off";
    $("defenseBudget").textContent=`${fmt(d.total)} protein units`;
    $("defenseName").textContent=`${d.arm} / ${D.cases[d.arm]}`;
    $("defenseDescription").textContent=d.arm==="D"?"8:1 near-to-bulk NQO1 density, with fixed total enzyme.":
      d.arm>="E"?"Five units move to this class, paid for proportionally by the others.":
      "GR is shared between two cytosolic regions and the matrix. The intermembrane space exchanges glutathione without resident GR.";
    $("defenseCapacity").textContent=`Total GR capacity ${fmt(total)} \u00b5M eq/s`;
  }
  function prepare() {
    const jobs=settings(),first=jobs[0];
    diagram(D.plan(first));
    $("defenseHeading").textContent=jobs.length>2?"Starting allocation":"Planned GR distribution";
    $("defensePlan").textContent=`${jobs.length} scenario${jobs.length===1?"":"s"} \u00b7 ${first.seconds.toLocaleString()} s each. `+
      (jobs.length>2?"A\u2013I use a fixed budget. ":"")+
      (first.seconds>=3600 || jobs.length>2?"Long comparisons may take several minutes. Export finished rows at any time.":"The first run also generates a matched calcium trace.");
    if(!worker) $("runDefense").textContent=jobs.length===2?"Run pair":`Run ${jobs.length}`;
  }
  function table(headers,data) {
    return `<div class="defense-scroll"><table><thead><tr>${headers.map(x=>`<th>${x}</th>`).join("")}</tr></thead>
      <tbody>${data.map(r=>`<tr>${r.map(x=>`<td>${x}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
  }
  function inspect(index) {
    const r=rows[index];
    $("defenseInspect").value=index;
    for(const tr of $("defenseRows").children) tr.classList.toggle("chosen",tr.sectionRowIndex===index);
    const recovery=key=>r[`${key}T90_ms`]==null?r[`${key}Recovery`]:`${fmt(r[`${key}T90_ms`]/1000)} s`;
    const metrics=[["Membrane potential",`${fmt(r.potential_mV)} mV`],["ATP / O&#8322;",fmt(r.atpPerO2)],
      ["Proton leak / s",fmt(r.leak/r.seconds)],["Defense ATP",fmt(r.defenseATP)],["Quality ATP",fmt(r.qualityATP)],
      ["Astrocyte ATP",fmt(r.astroATP)],["Cytosol NADPH t90",recovery("cyt")],["Matrix NADPH t90",recovery("matrix")],
      ["GR to matrix",r.grMatrix+r.grNear+r.grBulk?percent(r.grMatrix/(r.grMatrix+r.grNear+r.grBulk)):"off"]];
    $("defenseDetail").innerHTML=`<h3>${title(r)} &middot; ${r.seconds} s &middot; ${fmt(r.proteinBudget)} units</h3>
      <div class="defense-metrics">${metrics.map(([k,v])=>`<div>${k}<b>${v}</b></div>`).join("")}</div>
      <p>ATP and proton costs in &micro;M equivalents per bouton. ATP/O&#8322; uses oxidative ATP and respiratory oxygen only. NADPH t90 measures recovery from peak deficit vs a silent copy, observed for 120 s.</p>
      <h3>Glutathione by compartment</h3>`+
      table(["Location","GSH (&micro;M)","GSSG (&micro;M)","E (mV)","GR turns"],
        ["bulk","near","ims","matrix"].map((key,i)=>[["Cytosol","Near","IMS","Matrix"][i],
          ...["GSH","GSSG","mV","GR"].map(x=>fmt(r[`${key}_${x}`]))]))+
      `<p>GR turns are cumulative GSSG reductions (&micro;M eq). Matrix import: ${fmt(r.imported)}. Irreversible GSH conjugation: ${fmt(r.GSHexport)}.</p>
      <p>Matrix GSSG can average less than one molecule per terminal. Treat E as a continuous model estimate, not a measured voltage in a single mitochondrion.</p>
      <h3>Electron donors &amp; MAO</h3>`+
      table(["Pool","NADPH (&micro;M)","NADH (&micro;M)","GR cost (&micro;M eq)"],[
        ["Cytosol",fmt(r.cytNADPH),fmt(r.cytNADH),fmt(r.bulk_GR+r.near_GR)],
        ["Matrix",fmt(r.matrixNADPH),fmt(r.matrixNADH),fmt(r.matrix_GR)]])+
      `<p>MAO &rarr; peroxide: ${fmt(r.maoPeroxide)} &middot; MAO &rarr; respiratory chain: ${fmt(r.maoETC)}.
      NQO1 used ${fmt(r.nqoP)} NADPH and ${fmt(r.nqoH)} NADH; thioredoxin reductase used ${fmt(r.trxr)} NADPH (&micro;M eq).</p>
      <h3>Functional reserve</h3>`+
      table(["Target","Active","Injury","Replaced"],D.targets.map(({key},i)=>[names[i],percent(r[`${key}_active`]),
        fmt(r[`${key}_total`]),fmt(r[`${key}_replaced`])]))+
      `<p>DAQ + aminochrome: ${fmt(r.D_quinone)} &middot; DOPAL: ${fmt(r.D_DOPAL)} &micro;M eq. Individual targets are illustrative allocations, not measured binding sites.</p>
      <h3>Persistent D1 response</h3>`+
      table(["Spine","10 min (pp)","30 min (pp)"],["target","untagged","off2","off4","off8","contrast"].map((key,i)=>
        [["Target","Untagged","2 &micro;m","4 &micro;m","8 &micro;m","Contrast"][i],fmt(r[`${key}_ampa10`]),fmt(r[`${key}_ampa30`])]))+
      `<p>Largest scaled ledger error: ${r.maxResidual.toExponential(2)}. Probe field error: ${r.probeError.toExponential(2)} molecules.</p>`;
  }
  function add(row) {
    const index=rows.push(row)-1, tr=$("defenseRows").insertRow();
    for(const value of [row.arm,percent(row.holo),row.route,fmt(row.atpPerO2),fmt(row.weightedProtein),
      fmt(row.contrast_ampa30),fmt(row.perDamage)]) tr.insertCell().textContent=value;
    tr.onclick=()=>inspect(index);
    $("defenseInspect").add(new Option(title(row),index));
    $("saveDefense").disabled=false;
    $("defenseResults").hidden=false;
    if(!index) inspect(0);
  }
  function stop(message) {
    worker?.terminate(); worker=null;
    lockTabs(false);
    $("defenseProgress").hidden=true;
    $("defenseFields").disabled=false;
    $("defenseStatus").textContent=message;
    prepare();
  }
  function run() {
    if(worker) return stop(`Stopped. ${rows.length} completed.`);
    const jobs=settings();
    rows.length=0;
    $("defenseRows").replaceChildren(); $("defenseInspect").replaceChildren();
    $("defenseResults").hidden=$("saveDefense").disabled=true;
    $("defenseFields").disabled=true;
    lockTabs(true);
    $("runDefense").textContent="Stop";
    $("defenseProgress").hidden=false; $("defenseProgress").value=0;
    $("defenseStatus").textContent="Generating D1 calcium and tonic controls...";
    try {
      const current=worker=createWorker();
      current.onerror=e=>{ if(worker===current) stop(e.message || "Local worker unavailable."); };
      current.onmessage=({data})=>{
        if(worker!==current) return;
        if(data.error) return stop(data.error);
        if(data.row) {
          add(data.row);
          if(rows.length===jobs.length) return stop(`${rows.length} complete. Live circuit unchanged.`);
          worker.postMessage({job:jobs[rows.length]});
        }
        const job=jobs[rows.length];
        $("defenseStatus").textContent=`${rows.length+1} of ${jobs.length} \u00b7 ${title(job)}`;
        $("defenseProgress").value=(rows.length+(data.progress??0))/jobs.length;
      };
      worker.postMessage({job:jobs[0],cells:CellTraces,nigra:NigraTrace,
        path:{rates:PathwayData.rates,initial:PathwayData.initial}});
    } catch(error) { stop(error.message); }
  }
  function lockTabs(on) {
    for(const tab of all("#defensePanel .modal-head .group button"))
      tab.disabled=on && tab.getAttribute("aria-pressed")!=="true";
  }
  function open(noise=false) {
    if(running) toggle();
    $("defensePanel").showModal();
    NoisePanel.show(["profiles","storage","lumens","pores","waveforms"].includes(noise)?noise:noise===true);
    $("defenseLab").scrollTop=0;
    prepare();
  }
  function initialize() {
    NoisePanel.initialize();
    PopulationPanel.initialize();
    StoragePanel.initialize(createWorker);
    LumenPanel.initialize(createWorker);
    PorePanel.initialize(createWorker);
    WaveformPanel.initialize(createWorker);
    for(const [key,label] of Object.entries(D.cases)) $("defenseArm").add(new Option(`${key} / ${label}`,key));
    function sliders(items) {
      return items.map(([key,label,min=0,max=2,initial=1])=>`<label>${label}<output id="def-out-${key}"></output>
        <input type="range" min="${min}" max="${max}" step=".05" value="${initial}" id="def-${key}"></label>`).join("");
    }
    $("defenseKnobs").innerHTML=sliders(knobs);
    $("defenseRates").innerHTML=sliders(rates);
    $("openDefense").onclick=open;
    $("pulseDefense").onclick=()=>{ $("pulsePanel").close(); open(); };
    $("closeDefense").onclick=()=>$("defensePanel").close();
    $("defensePanel").onclose=()=>{
      if(worker) stop(`Stopped. ${rows.length} completed.`);
      NoisePanel.close();
      PopulationPanel.close();
      StoragePanel.close();
      LumenPanel.close();
      PorePanel.close();
      WaveformPanel.close();
    };
    $("defenseFields").oninput=prepare;
    $("runDefense").onclick=run;
    $("saveDefense").onclick=()=>downloadCSV(DefenseAssay.csv(rows),"Striatum-defenses.csv");
    $("defenseInspect").onchange=e=>inspect(+e.target.value);
    $("resetDefense").onclick=()=>{
      for(const input of $("defenseFields").querySelectorAll("input")) input.value=input.defaultValue;
      for(const select of $("defenseFields").querySelectorAll("select")) select.selectedIndex=0;
      prepare();
    };
  }
  return {initialize,open,lockTabs};
})();
