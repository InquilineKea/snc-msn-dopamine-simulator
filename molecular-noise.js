"use strict";

// Conditional single-bouton experiment. The WT field supplies rates, not
// observations to jitter. All changing inventories below are molecule counts.
function makeMolecularNoise(B, D, F, K, P, events) {
  const U = B.units;
  const activities = [1, .4, .05];
  const gpx4 = D.targets.find(t => t.key === "gpx4");
  const remainingTargets = D.targets.filter(t=>t!==gpx4 && t.key!=="lipids");
  const sat = (x, k) => x / (x + k);

  // xoshiro128**. Separate input, fate, enzyme and internal reaction streams
  // keep exposure paired even if a reaction changes the next jump time.
  function stream(seed, trial, channel) {
    function mix(x) {
      x = Math.imul(x ^ (x >>> 16), 0x7feb352d);
      x = Math.imul(x ^ (x >>> 15), 0x846ca68b);
      return (x ^ (x >>> 16)) >>> 0;
    }
    let a = mix(seed), b = mix(trial + 1), c = mix(channel + 1), d = mix(a ^ b ^ c);
    function random() {
      const v = Math.imul(b, 5), result = Math.imul((v << 7) | (v >>> 25), 9);
      const t = b << 9;
      c ^= a; d ^= b; b ^= c; a ^= d; c ^= t; d = (d << 11) | (d >>> 21);
      return ((result >>> 0) + .5) / 4294967296;
    }
    for (let i = 0; i < 16; i++) random();
    return random;
  }

  function settings(options) {
    const defaults = { seed: 187, seconds: 300, trials: 64, arm: "A", route: "peroxide",
      sourceBias: .6, copies: 0, binMs: 200, dtMs: 20 };
    const o = Object.fromEntries(Object.entries(defaults).map(([key,value])=>[key,options?.[key]??value]));
    if (!Number.isInteger(o.seed) || o.seed < 0 || o.seed > 0xffffffff ||
        !Number.isInteger(o.trials) || o.trials < 1 || o.trials > 4096 ||
        !Number.isInteger(o.seconds) || o.seconds < 1 || o.seconds > 14400 ||
        ![10, 20].includes(o.dtMs) || ![20, 50, 100, 200, 500].includes(o.binMs) || o.binMs % o.dtMs ||
        ![0, 1, 10, 100].includes(o.copies) || !Number.isFinite(o.sourceBias) || Math.abs(o.sourceBias) > 1)
      throw RangeError("Invalid molecular experiment settings");
    D.plan({ arm: o.arm, route: o.route });
    return o;
  }

  // Integrate arrivals by differencing cumulative ledgers, not by sampling
  // burst peaks. Used by both the clamped and live per-terminal boundaries.
  function sampler(o) {
    const weight = o.dtMs / o.binMs;
    const dt = o.binMs / 1000;
    let lastQ = 0, lastD = 0, lastDelivery = 0;
    let b;
    return (t,a) => {
      const n = a.net, [bulk, near, ims] = n.pools;
      if ((t-o.dtMs) % o.binMs === 0) b = { bulk: 0, near: 0, cys: 0, imsG: 0, imsH: 0,
        cytP: 0, cytH: 0, nnt: 0, repair: 0 };
      b.bulk += weight * bulk.g / bulk.v;
      b.near += weight * near.g / near.v;
      b.cys += weight * a.freeCys;
      b.imsG += weight * ims.g / ims.v;
      b.imsH += weight * ims.h / ims.v;
      b.cytP += weight * a.nadph;
      b.cytH += weight * n.cyH;
      b.nnt += weight * n.gradient / 150 * sat(n.mtH, 8);
      b.repair += weight * sat(a.atp, 300) * n.gradient / 150 * n.proteins[3].active;
      if (t % o.binMs) return;
      b.cytP = Math.min(100,b.cytP);
      b.oxidation = (n.oxidized-lastQ) * U / dt;
      b.dopal = (a.dD-lastD) * U / dt;
      b.delivery = (n.delivery-lastDelivery) / dt;
      lastQ = n.oxidized; lastD = a.dD; lastDelivery = n.delivery;
      return b;
    };
  }

  function drive(options, progress = () => {}, observe = null) {
    const o = settings(options);
    const p = B.config(7, { defense: { arm: o.arm, route: o.route }, sourceBias: o.sourceBias });
    const kernel = P.response(1, o.dtMs);
    const bins = [], sample = sampler(o);
    let timeSS = 0;
    const job = P.train(p, events, o.seconds, o.dtMs, kernel, null, (t, cells) => {
      const a=cells[6], b=sample(t,a);
      if(observe) observe(t,a,kernel);
      timeSS += a.net.pools[3].ss * U * o.dtMs / 1000;
      if(b) bins.push(b);
    });
    let step;
    while (!(step = job.next()).done) progress(step.value);
    const a = step.value.cells[6], n = a.net, m = n.pools[3];
    const reference = { meanSS: timeSS / o.seconds, finalSS: m.ss * U, finalGSH: m.g * U,
      quinone: a.dQ * U, surface: a.domains.surfaceAdduct * U, dopal: a.dD * U,
      gr: m.cycled * U, nqo: a.nqo * U, gpx4Hits: n.proteins[2].total * U,
      gpx4Active: n.proteins[2].active, relativeError: step.value.relativeError };
    return { o, p, bins, reference, v: m.v, imsV: n.pools[2].v, startGSH: Math.round(a.startGsh * m.v * U) };
  }

  function sites(p, random, copies, holo) {
    const m = F.create(p);
    const counts = new Int32Array(p.shells);
    let allocated = 0;
    for (let i = 0; i < p.shells; i++) {
      counts[i] = Math.round(m.sites[i] * U * m.weight[i]);
      m.sites[i] = counts[i] / (U * m.weight[i]);
      allocated += counts[i];
    }
    const surface = Math.round(m.surfaceSites * U);
    m.surfaceSites = surface / U;
    let active = null;
    if (copies) {
      // Independent Poisson placements, thinned with the same marks for
      // all activities. The expected integrated WT capacity stays fixed.
      active = 0;
      for (let i = 0; i < p.shells; i++) {
        const mean = copies * m.weight[i] * m.enzyme[i];
        let count = 0;
        for (let x = -Math.log(random()); x < mean; x -= Math.log(random()))
          if (random() < holo) count++;
        active += count;
        m.enzyme[i] = count / (copies * m.weight[i]);
      }
    } else {
      for (let i = 0; i < p.shells; i++) m.enzyme[i] *= holo;
    }
    return { m, counts, initial: allocated + surface, surface, active, activity: copies ? active / copies : holo };
  }

  // One DAQ particle is absorbed once. The integrated Green function sums
  // the many sub-microsecond shell hops before a sink wins the competition.
  function probabilities(field, p, b, amino) {
    const {m} = field;
    const k = K.branches({ gsh: 1, freeCys: b.cys }, p);
    const thiol = K.thiolRate(p), otherProtein = k.protein - thiol;
    const other = k.cys + k.asc + k.cyclize + otherProtein;
    const donor = b.cytP + p.defense.nadhUse * b.cytH;
    const vmax = p.vmaxQ * p.defense.scale.nqo * sat(donor, 10);
    const {surfaceRate} = F.transport(m, p, other, k.g*b.near, k.g*b.bulk,
      thiol / 100, 1, amino / U, vmax, 1, true);
    let near = 0, bulk = 0, reduce = 0, protein = 0;
    for (let i = 0; i < m.q.length; i++) {
      const residence = m.q[i] * m.weight[i];
      if (i < m.near) near += residence; else bulk += residence;
      reduce += residence * m.rate[i];
      protein += residence * m.sites[i] * thiol / 100;
      m.factor[i] = protein;
    }
    const time = near + bulk;
    const fate = { reduce, surface: surfaceRate * m.surface, protein, other: time * otherProtein,
      cyclize: time * k.cyclize, near: near * k.g * b.near, bulk: bulk * k.g * b.bulk,
      cys: time * k.cys, asc: time * k.asc };
    const total = Object.values(fate).reduce((x, y) => x+y, 0);
    if (!(Math.abs(total-1) < 1e-9)) throw Error("Unbalanced single-particle absorption");
    return fate;
  }

  function assign(s, mark, source) {
    if(mark<gpx4[source]) { s.hits++; return; }
    if(s.respiration===undefined) return;
    mark-=gpx4[source];
    for(const target of remainingTargets) {
      if((mark-=target[source])<0) { s[target.key]++; return; }
    }
    throw Error("Unassigned protein hit");
  }

  function absorb(s, field, p, b, rng) {
    const f = probabilities(field, p, b, s.amino);
    // Always draw the same marks, even if an earlier branch captures DAQ.
    const gate = rng(), choice = rng(), target = rng(), lipid = rng();
    s.oxidized++;
    if (gate < f.reduce) { s.reducedQ++; return; }
    let u = choice * (1-f.reduce);
    if ((u -= f.surface) < 0) {
      if (!field.surface) throw Error("No surface site");
      field.m.surfaceSites = --field.surface / U;
      s.surface++;
      if (lipid < .04*p.iron) { s.lipid++; s.lipidMade++; }
      assign(s,target,"surface");
    } else if (u < f.protein) {
      const i = field.m.factor.findIndex(x => x > u);
      if (i < 0 || !field.counts[i]) throw Error("No shell site");
      field.m.sites[i] = --field.counts[i] / (U*field.m.weight[i]);
      s.shell++;
      assign(s,target,"bulk");
    } else if ((u -= f.protein + f.other) < 0) {
      s.other++;
      assign(s,target,"bulk");
    } else if ((u -= f.cyclize) < 0) { s.leuko++; s.cyclized++; }
    else if ((u -= f.near) < 0) s.near++;
    else if ((u -= f.bulk) < 0) s.bulk++;
    else if ((u -= f.cys) < 0) s.cys++;
    else s.asc++;
  }

  const maxP = Math.round(10*U), maxTrx = Math.round(2*U);
  function initial(g) {
    return { g, ss:0, h:0, mp:maxP, trx:maxTrx, lipid:0, amino:0, leuko:0,
      imported:0, loss:0, hIn:0, hOut:0, gpx:0, gr:0, prx:0, trxr:0, idh:0, nnt:0,
      transferIn:0, transferOut:0, lipidMade:0, lipidSafe:0, lipidDamage:0,
      oxidized:0, reducedQ:0, surface:0, shell:0, other:0, near:0, bulk:0, cys:0, asc:0,
      cyclized:0, reducedAC:0, acAdduct:0, gsAC:0, rearranged:0, reoxidized:0, cycles:0,
      dopal:0, hits:0, replaced:0 };
  }

  function audit(s, field, start) {
    const residuals = [
      s.g+2*s.ss+s.loss-s.imported-start,
      s.ss+s.gr-s.gpx-s.lipidSafe,
      s.h+s.hOut+s.gpx+s.prx-s.hIn,
      s.mp+s.gr+s.trxr+s.transferOut-maxP-s.nnt-s.idh-s.transferIn,
      s.trx+s.prx-maxTrx-s.trxr,
      s.lipid+s.lipidSafe+s.lipidDamage-s.lipidMade,
      s.oxidized-s.reducedQ-s.surface-s.shell-s.other-s.near-s.bulk-s.cys-s.asc-s.cyclized,
      s.leuko+s.reoxidized-s.cyclized-s.reducedAC,
      s.amino+s.reducedAC+s.acAdduct+s.gsAC+s.rearranged-s.reoxidized,
      field.counts.reduce((x,y)=>x+y,field.surface)+s.surface+s.shell-field.initial
    ];
    if (residuals.some(x=>x!==0) || Object.values(s).some(x=>!Number.isSafeInteger(x) || x<0) ||
        s.mp>maxP || s.trx>maxTrx || s.replaced>s.hits) throw Error("Molecular ledger failed");
  }

  // Gillespie direct method for matrix reactions and slower cyclic DA
  // substrates. The IMS, cytosolic donors and energetic state are open
  // boundaries. No GSSG transport through the inner membrane.
  function hazards(r, s, b, d, v, start, outRate, activity, p) {
    const mh = s.h, donor = sat(s.mp,U), deficit = Math.max(0,start-s.g-2*s.ss);
    const oxidized = sat(maxP-s.mp,.5*U);
    const functional = p.damage?1/(1+((s.hits-s.replaced)/(gpx4.reserve*U))**2):1;
    r[0] = mh*(outRate+.1);
    r[1] = s.g<2 ? 0 : mh*.4*s.g/(2000*v*U);
    r[2] = mh*1.5*s.trx/maxTrx;
    r[3] = U*d.grMatrix*sat(s.ss,v*U)*donor;
    r[4] = U*.6*d.scale.trx*donor*sat(maxTrx-s.trx,.05*U);
    r[5] = .35*U*d.scale.matrix*oxidized;
    r[6] = .7*U*d.scale.matrix*b.nnt*oxidized;
    // Opposite jumps realize the net isocitrate-shuttle flux in expectation.
    r[7] = U*.12/.11*(b.cytP/100)*(1-s.mp/maxP);
    r[8] = U*.12/.11*(1-b.cytP/100)*(s.mp/maxP);
    r[9] = U*.014*d.scale.import*sat(b.imsG,500)*sat(deficit,.5*U);
    r[10] = s.g/(3600*p.turnoverHours);
    r[11] = p.iron*(.0004*mh/v+.002*s.lipid);
    r[12] = s.g<2 ? 0 : .4*s.lipid*functional*sat(s.g,500*v*U);
    r[13] = .05*s.lipid;
    r[14] = (s.hits-s.replaced)*(Math.LN2*b.repair*d.scale.repair/(3600*gpx4.hours)+b.delivery);
    r[15] = s.leuko*p.reoxidation;
    r[16] = s.amino*p.vmaxQ*d.scale.nqo*activity*sat(b.cytP+d.nadhUse*b.cytH,10)/(p.kmQ+s.amino/U);
    r[17] = s.amino*p.acTrapping*p.gst*b.bulk/2000;
    r[18] = s.amino*.02;
    r[19] = s.amino*p.rearrange;
    r[20] = s.amino*.05*p.iron;
    let total=0;
    for(let i=0;i<r.length;i++) total+=r[i];
    return total;
  }

  function jump(s, j, rng) {
    switch(j) {
      case 0: s.h--; s.hOut++; break;
      case 1: s.h--; s.g-=2; s.ss++; s.gpx++; break;
      case 2: s.h--; s.trx--; s.prx++; break;
      case 3: s.ss--; s.mp--; s.g+=2; s.gr++; break;
      case 4: s.mp--; s.trx++; s.trxr++; break;
      case 5: s.mp++; s.idh++; break;
      case 6: s.mp++; s.nnt++; break;
      case 7: s.mp++; s.transferIn++; break;
      case 8: s.mp--; s.transferOut++; break;
      case 9: s.g++; s.imported++; break;
      case 10: s.g--; s.loss++; break;
      case 11: s.lipid++; s.lipidMade++; break;
      case 12: s.lipid--; s.g-=2; s.ss++; s.lipidSafe++; break;
      case 13: s.lipid--; s.lipidDamage++; break;
      case 14: s.replaced++; break;
      case 15: s.leuko--; s.amino++; s.reoxidized++; break;
      case 16: s.amino--; s.leuko++; s.reducedAC++; break;
      case 17: s.amino--; s.gsAC++; break;
      case 18: s.amino--; s.acAdduct++; assign(s,rng(),"bulk"); break;
      case 19: s.amino--; s.rearranged++; break;
      case 20: s.cycles++; break;
      default: throw Error("Unknown jump");
    }
  }

  function simulate(driver, trial, holo, trace = null) {
    if(![...activities,0].includes(holo) || !Number.isInteger(trial) || trial<0 || trial>=4096)
      throw RangeError("Invalid trajectory");
    const {o,p,v,imsV,startGSH,bins,live} = driver;
    let rng=stream(o.seed,trial,0), input=stream(o.seed,trial,1), fate=stream(o.seed,trial,2);
    const field=sites(p,stream(o.seed,trial,3),o.copies,holo);
    const s=initial(startGSH), rates=new Float64Array(21), dt=o.binMs/1000;
    if(live) for(const target of remainingTargets) s[target.key]=0;
    const outRate=1.2*imsV/(v+imsV), threshold=.90*startGSH;
    let zero=0, area=0, low=0, longestLow=0, minG=startGSH, minP=maxP, peakSS=0, peakHits=0;
    let firstLow=null, firstHit=null, firstNqo=null, t=0;
    const active=x=>1/(1+(x/(U*gpx4.reserve))**2);
    if(trace) trace.push({seconds:0,g:s.g,ss:0,h:0,mp:s.mp,quinone:0,nqo:0,unrepaired:0,gpx4Active:1});
    const count=live?o.seconds*1000/o.binMs:bins.length;
    for(let k=0;k<count;k++) {
      if(live) {
        // When a profile changes a rate, preserve common random numbers
        // in subsequent bins without forcing the number of events to match.
        rng=stream(o.seed,trial,4+3*k);
        input=stream(o.seed,trial,5+3*k);
        fate=stream(o.seed,trial,6+3*k);
      }
      const b=live?live.advance(k,s):bins[k], end=(k+1)*dt;
      const arrival=b.oxidation+b.dopal+outRate*v*U*b.imsH;
      // An independent immigration clock prevents an NQO1 event from
      // shifting later exposures. Restart at a bin edge by memorylessness.
      let external=t-Math.log(input())/arrival;
      while(t<end) {
        const total=hazards(rates,s,b,p.defense,v,startGSH,outRate,field.activity,p);
        const next=Math.min(end,external,t-Math.log(rng())/total);
        const dwell=next-t;
        area+=s.ss*dwell;
        if(!s.ss) zero+=dwell;
        if(s.g<threshold) {
          low+=dwell;
          if(low>=1 && firstLow===null) firstLow=next-low;
          longestLow=Math.max(longestLow,low);
        } else low=0;
        t=next;
        if(t>=end) break;
        if(t===external) {
          const u=input()*arrival;
          if(u<b.oxidation) absorb(s,field,p,b,fate);
          else if(u<b.oxidation+b.dopal) { s.dopal++; assign(s,fate(),"dopal"); }
          else { s.hIn++; s.h++; }
          external=t-Math.log(input())/arrival;
        } else {
          let u=rng()*total,j=0;
          while(j<rates.length-1 && u>=rates[j]) u-=rates[j++];
          jump(s,j,rng);
        }
        if(s.g<0 || s.ss<0 || s.h<0 || s.mp<0 || s.mp>maxP || s.trx<0 || s.trx>maxTrx ||
           s.lipid<0 || s.amino<0 || s.leuko<0) throw Error("Invalid molecular inventory");
        if(firstNqo===null && s.reducedQ+s.reducedAC) firstNqo=t;
        if(firstHit===null && s.surface+s.shell+s.other+s.acAdduct) firstHit=t;
        peakHits=Math.max(peakHits,s.hits-s.replaced);
        minG=Math.min(minG,s.g); minP=Math.min(minP,s.mp); peakSS=Math.max(peakSS,s.ss);
        if(trace && (s.ss!==trace.at(-1).ss || s.g!==trace.at(-1).g || s.h!==trace.at(-1).h ||
          s.mp!==trace.at(-1).mp || s.reducedQ+s.reducedAC!==trace.at(-1).nqo ||
          s.hits-s.replaced!==trace.at(-1).unrepaired ||
          s.surface+s.shell+s.other+s.acAdduct!==trace.at(-1).quinone))
          trace.push({seconds:t,g:s.g,ss:s.ss,h:s.h,mp:s.mp,quinone:s.surface+s.shell+s.other+s.acAdduct,
            nqo:s.reducedQ+s.reducedAC,unrepaired:s.hits-s.replaced,gpx4Active:active(s.hits-s.replaced)});
      }
    }
    audit(s,field,startGSH);
    if(live) live.finish(s);
    if(trace) trace.push({...trace.at(-1),seconds:o.seconds});
    return {...o,trial,holo,activeSites:field.active,startGSH,...s,
      referenceQ:driver.reference.quinone,referenceSS:driver.reference.meanSS,
      highCut:Math.ceil(1.10*driver.reference.quinone),
      nqo:s.reducedQ+s.reducedAC,quinone:s.surface+s.shell+s.other+s.acAdduct,
      firstHit,firstNqo,meanSS:area/o.seconds,zeroFraction:zero/o.seconds,peakSS,
      minG,minP,longestLow,firstLow,gpx4Active:active(s.hits-s.replaced),minGPX4:active(peakHits)};
  }

  function interval(hits,n) {
    const z=1.959964,p=hits/n,k=z*z/n,center=p+k/2,width=z*Math.sqrt((p*(1-p)+k/4)/n);
    return {hits,n,fraction:p,lo:Math.max(0,(center-width)/(1+k)),hi:Math.min(1,(center+width)/(1+k))};
  }
  function summarize(rows) {
    const wt=rows.filter(x=>x.holo===1);
    if(rows.length!==wt.length*activities.length || new Set(wt.map(r=>r.trial)).size!==wt.length)
      throw Error("Invalid trial set");
    return activities.map(holo=>{
      const group=rows.filter(x=>x.holo===holo), n=group.length;
      if(!n || n!==wt.length || group.some((r,i)=>r.trial!==wt[i].trial || r.seed!==wt[i].seed ||
        r.oxidized!==wt[i].oxidized || r.dopal!==wt[i].dopal || r.hIn!==wt[i].hIn ||
        r.highCut!==wt[0].highCut || r.seconds!==wt[0].seconds || r.copies!==wt[0].copies))
        throw Error("Unmatched terminal inputs");
      const mean=fn=>group.reduce((v,x,i)=>v+fn(x,i),0)/n;
      const risk=fn=>interval(group.filter(fn).length,n);
      const quantiles=key=>{
        const a=group.map(x=>x[key]).sort((x,y)=>x-y);
        const q=p=>a[Math.ceil(n*p)-1];
        return {mean:mean(x=>x[key]),p05:q(.05),median:q(.5),p95:q(.95),p99:q(.99),max:a[n-1]};
      };
      const delta=mean((x,i)=>x.quinone-wt[i].quinone);
      const se=n>1?Math.sqrt(mean((x,i)=>(x.quinone-wt[i].quinone-delta)**2)/(n-1)):null;
      const high=x=>x.quinone>=x.highCut;
      return {holo,n,quinone:quantiles("quinone"),surface:quantiles("surface"),nqo:quantiles("nqo"),
        highCut:wt[0].highCut,high:risk(high),enter:risk((x,i)=>high(x)&&!high(wt[i])),
        leave:risk((x,i)=>!high(x)&&high(wt[i])),noSites:wt[0].copies?risk(x=>!x.activeSites):null,
        meanSS:mean(x=>x.meanSS),zeroFraction:mean(x=>x.zeroFraction),minG:quantiles("minG"),
        minGPX4:quantiles("minGPX4"),noTurn:risk(x=>!x.nqo),depleted:risk(x=>x.longestLow>=1),
        impaired:risk(x=>x.minGPX4<.95),changed:risk((x,i)=>x.quinone!==wt[i].quinone),delta,se};
    });
  }
  function csv(rows) {
    const keys=Object.keys(rows[0]);
    return [keys.join(","),...rows.map(row=>keys.map(k=>row[k]??"").join(","))].join("\r\n");
  }
  return {activities,settings,drive,sampler,simulate,summarize,csv,interval,stream,sites,probabilities,audit,initial,hazards,jump};
}
const MolecularNoise=typeof module==="undefined"?
  makeMolecularNoise(Bouton,TerminalDefense,OxidativeDomains,RedoxKinetics,BurstProtocol,DefenseAssay.events):
  makeMolecularNoise(require("./bouton.js"),require("./terminal-defense.js"),require("./oxidative-domains.js"),
    require("./redox-kinetics.js"),require("./burst-protocol.js"),require("./defense-assay.js").events);
if(typeof module!=="undefined") module.exports=MolecularNoise;
