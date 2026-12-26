"use strict";

const PopulationPanel=(()=>{
  const T=TerminalPopulation;
  const labels={uniform:"Identical",independent:"Independent",aligned:"Aligned"};
  const names=["Mito occupancy","Age index","Resp. reserve","Vesicle leak","VMAT2","NQO1 amount",
    "Stable fraction","FAD occupancy","GSH import","NADPH supply","Replacement","Delivery time","Astrocytes"];
  const fmt=x=>x==null?"\u2014":Number(x.toPrecision(4)).toString();
  const signed=x=>(x>0?"+":"")+fmt(x);
  const pct=x=>`${fmt(x*100)}%`;
  let worker,output=[],summary,started=false;

  function workerMain() {
    self.onmessage=({data})=>{
      try {
        const f=makeOxidativeDomains(),k=makeRedoxKinetics(f),d=makeTerminalDefense();
        const b=makeBouton(data.rates,k,d),x=makeStriatalField(b),p=makeBurstProtocol(b,x);
        const a=makeDefenseAssay(b,x,p,d,null);
        const n=makeMolecularNoise(b,d,f,k,p,a.events);
        const model=makeTerminalPopulation(b,d,n,a);
        const c=model.prepare(data.options,progress=>postMessage({progress}));
        for(let i=0;i<c.o.profiles;i++) {
          const batch=[];
          for(let r=0;r<model.repeats;r++) for(const feedback of [false,true]) for(const h of n.activities) {
            batch.push(model.run(c,i,r,h,feedback));
            postMessage({index:i,done:batch.length});
          }
          postMessage({batch});
        }
      } catch(error) { postMessage({error:error.message}); }
    };
  }

  function plan() {
    const uniform=$("profileDesign").value==="uniform";
    $("profileHold").disabled=$("profileSpread").disabled=uniform;
    const count=+$("profileCount").value*12;
    $("profilePlan").textContent=`${count} runs. `+
      (+$("profileTime").value>=3600?"Long runs can take tens of minutes. ":"")+
      "Closing stops the run. CSV includes only complete profiles.";
  }

  function stop(message) {
    worker?.terminate(); worker=null;
    DefensePanel.lockTabs(false);
    $("profileFields").disabled=false;
    $("runProfiles").textContent="Run profiles";
    $("profileProgress").hidden=true;
    $("profileStatus").textContent=message;
  }
  function close() {
    if(worker) stop(`Stopped. ${output.length/12} complete profiles.`);
  }
  function run() {
    if(worker) return close();
    if(!$("profileSeed").reportValidity()) return;
    const options=T.settings({seed:+$("profileSeed").value,profiles:+$("profileCount").value,
      design:$("profileDesign").value,route:$("profileRoute").value,seconds:+$("profileTime").value,
      hold:$("profileHold").disabled?"none":$("profileHold").value,
      spread:$("profileSpread").disabled?0:+$("profileSpread").value});
    const factories=[makeOxidativeDomains,makeRedoxKinetics,makeTerminalDefense,makeBouton,
      makeStriatalField,makeBurstProtocol,makeDefenseAssay,makeMolecularNoise,makeTerminalPopulation];
    const url=URL.createObjectURL(new Blob([`"use strict";\n${factories.join("\n")}\n(${workerMain})();`],
      {type:"text/javascript"}));
    output=[];
    $("profileResults").hidden=$("saveProfiles").disabled=true;
    $("profileProgress").hidden=false; $("profileProgress").value=0;
    $("profileBadge").textContent=`${options.profiles} profiles`;
    $("profileLead").textContent=`${labels[options.design]} / ${options.seconds} s / ${options.route} / seed ${options.seed} / spread ${options.spread} / held: ${options.hold}.`;
    $("profileStatus").textContent="Calculating shared neighbor input...";
    $("runProfiles").textContent="Stop";
    DefensePanel.lockTabs(true);
    $("profileFields").disabled=true;
    try {
      const current=worker=new Worker(url);
      current.onerror=e=>{ if(worker===current) stop(e.message || "Worker unavailable."); };
      current.onmessage=({data})=>{
        if(worker!==current) return;
        if(data.error) return stop(data.error);
        if(data.progress!=null) $("profileProgress").value=.1*data.progress;
        if(data.done) {
          $("profileStatus").textContent=`Profile ${data.index+1} of ${options.profiles} / run ${data.done} of 12`;
          $("profileProgress").value=.1+.9*(data.index+data.done/12)/options.profiles;
        }
        if(data.batch) {
          output.push(...data.batch);
          $("saveProfiles").disabled=false;
          if(output.length===options.profiles*12) {
            stop(`${output.length} complete. Live circuit unchanged.`);
            summary=T.summarize(output.map(x=>x.row));
            const select=$("profileInspect");
            select.replaceChildren();
            for(let i=0;i<options.profiles;i++) select.add(new Option(`#${i+1}`,i));
            $("profileResults").hidden=false;
            draw();
          }
        }
      };
      current.postMessage({options,rates:PathwayData.rates});
    } catch(error) { stop(error.message); }
    finally { URL.revokeObjectURL(url); }
  }

  function paired() {
    const h=+$("profileHolo").value,f=+$("profileFeedback").value;
    return summary.groups.find(x=>x.holo===h && x.feedback===f);
  }
  function points() {
    const {holo,feedback}=paired();
    const rows=output.map(x=>x.row).filter(r=>r.holo===holo && r.feedback===feedback);
    return Array.from({length:summary.options.profiles},(_,id)=>rows.filter(r=>r.profile===id));
  }
  function draw() {
    const {options:o,highCut:cut,interaction,groups}=summary,group=paired();
    const profile=+$("profileInspect").value,pairs=points();
    const max=Math.max(cut,...groups.map(g=>g.max))*1.06;
    const at=x=>x/max*204;
    const dots=pairs.map(([a,b],id)=>{
      const chosen=id===profile,high=a.quinone>=cut && b.quinone>=cut;
      return `<circle data-id="${id}" cx="${53+at(a.quinone)}" cy="${222-at(b.quinone)}"
        r="${chosen?6:4}" fill="${high?"#ffb161":"#5de2e2"}" stroke="${chosen?"white":"#132738"}" stroke-width="${chosen?2:1}">
        <title>Profile #${id+1}: ${a.quinone}, ${b.quinone}</title></circle>`;
    });
    dots.push(dots.splice(profile,1)[0]);
    $("profilePlot").innerHTML=`<svg viewBox="0 0 294 260" role="img" aria-label="Quinone adducts in repeat one against repeat two, one point per profile">
      <rect x="${53+at(cut)}" y="18" width="${204-at(cut)}" height="${204-at(cut)}" fill="#ffb16117"/>
      <path d="M53 18V222H257" fill="none" stroke="#608496"/>
      <path d="M53 222L257 18" stroke="#507181" stroke-dasharray="2 4"/>
      <path d="M${53+at(cut)} 18V222M53 ${222-at(cut)}H257" stroke="#ffb161" stroke-dasharray="4 4"/>
      <g fill="#b5cedc" font-size="11"><text x="39" y="226">0</text><text x="155" y="250" text-anchor="middle">Repeat 1</text>
      <text x="${53+at(cut)}" y="236" text-anchor="middle">${cut}</text>
      <text x="46" y="${226-at(cut)}" text-anchor="end">${cut}</text>
      <text transform="translate(14 120) rotate(-90)" text-anchor="middle">Repeat 2</text></g>
      ${dots.join("")}</svg>`;
    const stats=[["High in both repeats",`${group.both} / ${o.profiles}`],
      ["Repeatability (ICC)",fmt(group.repeatability)],["Mean vs feedback off",`${signed(group.vsOff.mean)} hits`],
      ["Mean vs matched WT",`${signed(group.vsWT.mean)} hits`]];
    $("profileStats").innerHTML=stats.map(([key,v])=>`<div>${key}<b>${v}</b></div>`).join("");
    $("profileNote").textContent=`One dot per profile. Gold: both repeats reached ${cut} quinone adducts (110% of continuous WT, rounded up). The diagonal marks equal counts. ${
      group.repeatability<0?"Negative ICC means variation within profiles exceeded the estimated between-profile signal.":"ICC estimates how consistently profiles differ."}`;
    const lines=groups.filter(x=>x.feedback===group.feedback).map(x=>
      `<tr><td>${x.holo===1?"WT":pct(x.holo)}</td><td>${fmt(x.mean)}</td><td>${x.p95}</td><td>${x.high}/${2*o.profiles}</td>
       <td>${x.lowGPX4}/${2*o.profiles}</td><td>${fmt(x.meanATP)}</td><td>${fmt(x.released/1000)}</td></tr>`);
    $("profileTable").innerHTML=`<div class="defense-scroll"><table><thead><tr><th>NQO1</th><th>Mean hits</th><th>P95</th>
      <th>High</th><th>GPX4 &lt;95%</th><th>ATP (&micro;M)</th><th>DA (k)</th></tr></thead><tbody>${lines.join("")}</tbody></table></div>`;
    $("profileEffect").textContent=`Feedback ${group.feedback?"on":"off"} above. Switching it on changed the 5% minus WT difference by ${signed(interaction.mean)} hits (profile SE ${fmt(interaction.se)}). DA is mean molecules released in thousands.`;
    const [first,second]=pairs[profile];
    $("profileName").textContent=`Profile #${profile+1} / ${first.quinone} and ${second.quinone} hits`;
    $("profileTraits").innerHTML=T.traits.map((key,i)=>{
      const value=["occupancy","fad","stability"].includes(key)?pct(first[key]):
        key==="deliverySeconds"?`${fmt(first[key]/60)} min`:fmt(first[key])+(key==="age"?"":"x");
      return `<div>${names[i]} <b>${value}</b></div>`;
    }).join("");
    $("profileFoot").textContent=`Effective NQO1 ${pct(first.effectiveNQO1)} of nominal WT. Respiratory capacity ${pct(first.respiratoryCapacity)} of reference. Minimum ATP: ${fmt(first.minATP)} / ${fmt(second.minATP)} \u00b5M. Minimum GPX4: ${pct(first.minGPX4)} / ${pct(second.minGPX4)}.`;
    historyPlot();
  }

  function histories() {
    return output.filter(({row})=>row.profile===+$("profileInspect").value && row.holo===+$("profileHolo").value);
  }
  function historyPlot() {
    const key=$("profileMetric").value,items=histories(),seconds=summary.options.seconds;
    const value=x=>x[key]*(["respiration","gpx4"].includes(key)?100:1);
    const values=items.flatMap(({timeline})=>timeline.map(value));
    const min=Math.min(...values),max=Math.max(min+.001,...values);
    const paths=items.map(({row,timeline})=>{
      const points=timeline.map(x=>`${80+485*x.seconds/seconds},${116-96*(value(x)-min)/(max-min)}`);
      return `<polyline points="${points.join(" ")}" stroke="${row.repeat?"#ffb161":"#5de2e2"}" stroke-width="1.8" ${row.feedback?"":'stroke-dasharray="4 4"'}/>`;
    });
    $("profileHistory").innerHTML=`<svg viewBox="0 0 600 146" role="img" aria-label="Selected profile histories, feedback on and off">
      <g fill="none"><path d="M80 20H565M80 116H565" stroke="#2c4156"/>${paths.join("")}</g>
      <g fill="#c2d1df"><text x="72" y="25" text-anchor="end">${fmt(max)}</text><text x="72" y="120" text-anchor="end">${fmt(min)}</text>
      <text x="80" y="137">${items[0].timeline[0].seconds.toFixed(1)} s</text><text x="565" y="137" text-anchor="end">${seconds} s</text></g></svg>`;
  }

  function initialize() {
    $("runProfiles").onclick=run;
    $("profileFields").oninput=plan;
    for(const id of ["profileHolo","profileFeedback","profileInspect"]) $(id).onchange=draw;
    $("profileMetric").onchange=historyPlot;
    $("profilePlot").onclick=e=>{
      const id=e.target.closest("circle")?.dataset.id;
      if(id!=null) { $("profileInspect").value=id; draw(); }
    };
    $("profileWorst").onclick=()=>{
      const top=points().reduce((a,b)=>a[0].quinone+a[1].quinone>=b[0].quinone+b[1].quinone?a:b);
      $("profileInspect").value=top[0].profile;
      draw();
    };
    $("saveProfiles").onclick=()=>downloadCSV(MolecularNoise.csv(output.map(x=>x.row)),"Striatum-profiles.csv");
    $("saveProfileTrace").onclick=()=>{
      const {seconds,...o}=summary.options;
      const data=histories().flatMap(({row,timeline})=>timeline.map(x=>({...o,duration_s:seconds,profile:row.profile,
        repeat:row.repeat,holo:row.holo,feedback:row.feedback,...x})));
      downloadCSV(MolecularNoise.csv(data),"Striatum-profile-history.csv");
    };
    plan();
  }
  function preview() {
    if(!started) { started=true; run(); }
  }
  return {initialize,preview,close};
})();
