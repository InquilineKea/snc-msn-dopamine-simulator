"use strict";
// Teaching shortcuts use the same public simulator controls and model as
// the existing workspaces. Entering a route alone does not apply an intervention.
(() => {
  const dock=document.getElementById("reviewDock");
  if(!dock)return;
  const run=document.getElementById("reviewRun"),hint=document.getElementById("reviewHint");
  const text = {
    circuit:{summary:"SNc stimulation → distal propagation → modeled DA release → MSN response. Compare Spikes and DA; the 8 ms connection is a model assumption.",run:"Stimulate SNc (+300 pA)",mode:"circuit"},
    loading:{summary:"VMAT2 loading depends on a proton gradient. Stored dopamine can still be released when loading is blocked. Compare matched 60 s terminal histories.",run:"Set blocked + compare",mode:"loading"},
    redox:{summary:"Compare WT, P187S and R139W enzyme scenarios from the same starting pools. The modeled quinone/ROS values are not human carrier effects.",run:"Compare variants (60 s)",mode:"redox"},
    other:{summary:"Select a guided experiment; all original controls, recordings and model notes remain available.",run:"",mode:"other"}
  };
  function current(){
    return workspace==="cell"&&page==="circuit"?"circuit":
      workspace==="cell"&&page==="vesicles"?"loading":
      workspace==="loops"&&feedback.mode==="redox"?"redox":"other";
  }
  function sync(){
    const key=current(),v=text[key];
    for(const b of dock.querySelectorAll("[data-review-route]")) b.setAttribute("aria-pressed", b.dataset.reviewRoute===key?"true":"false");
    if(hint.textContent!==v.summary)hint.textContent=v.summary;
    run.hidden=!v.run;
    if(run.textContent!==v.run)run.textContent=v.run;
    dock.dataset.current=key;
  }
  for(const b of dock.querySelectorAll("[data-review-route]")) b.addEventListener("click",()=>{
    const key=b.dataset.reviewRoute;
    if(key==="redox")switchWorkspace("loops","redox");
    else{
      if(workspace!=="cell")switchWorkspace("cell");
      tab(key==="circuit"?"circuit":"vesicles");
    }
    sync();
  });
  run.addEventListener("click",()=>{
    const key=current();
    if(key==="circuit")stimulate("burst");
    else if(key==="loading"){
      const blocked=document.querySelector('#loadingModes [data-vmat="0"]');
      blocked.click();
      document.getElementById("compare").click();
    }else if(key==="redox")document.getElementById("compareVariants").click();
    sync();
  });
  document.addEventListener("click",()=>requestAnimationFrame(sync),{passive:true});
  document.addEventListener("change",()=>requestAnimationFrame(sync),{passive:true});
  sync();
})();
