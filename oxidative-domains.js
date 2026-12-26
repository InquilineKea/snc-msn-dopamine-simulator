"use strict";

// Radial finite volumes for a mitochondrion-containing bouton. Concentrations
// are local uM; integrals are uM equivalents in the caller's cytosolic volume.
function makeOxidativeDomains() {
  const inner = 0.15, outer = 0.35, volume = outer ** 3 - inner ** 3;
  const defaults = { microdomains: false, shells: 20, dq: 206, sourceBias: 0.6,
    surfaceFraction: 0.25, nqoNear: 1, proteinSites: 100 };

  function create(o) {
    if (!o.microdomains) return null;
    const n = o.shells, dr = (outer - inner) / n;
    if (!Number.isInteger(n) || n < 5 || n > 320 || n % 5 || !(o.dq > 0) ||
        !(o.sourceBias >= -1 && o.sourceBias <= 1 && o.surfaceFraction >= 0 && o.surfaceFraction <= 1))
      throw RangeError("Invalid oxidative microdomain geometry or source");
    const vector = () => new Float64Array(n);
    const weight = vector(), edge = vector(), enzyme = vector(), sites = vector();
    const near = n / 5; // fixed 40 nm band, independent of mesh
    let total = 0;
    for (let i = 0; i < n; i++) {
      const a = inner + i * dr, b = a + dr;
      weight[i] = (b ** 3 - a ** 3) / volume;
      if (i < n - 1) edge[i] = 3 * o.dq * b * b / (dr * volume);
      sites[i] = o.proteinSites * (1 - o.surfaceFraction);
      enzyme[i] = i < near ? o.nqoNear : 1;
      total += weight[i] * enzyme[i];
    }
    for (let i = 0; i < n; i++) enzyme[i] /= total;
    return { weight, edge, enzyme, sites, near, dr, q: vector(), factor: vector(), rate: vector(),
      initialSites: o.proteinSites, surfaceSites: o.proteinSites * o.surfaceFraction,
      surfaceAdduct: 0, bulkAdduct: 0, surface: 0, rim: 0, peak: 0, mean: 0,
      surfaceArea: 0, meanArea: 0, rimArea: 0, nearReduction: 0, maxResidual: 0, steps: 0 };
  }

  // For a single dilute impulse, integrate the same linear diffusion and
  // killing operator to infinity. With no storage term q is the integrated
  // residence density, not the concentration at the end of a time step.
  function transport(m, o, other, gNear, gBulk, perSite, formed, ac, vmax, dt, impulse) {
    const { weight, edge, enzyme, sites, q, factor, rate, dr } = m, n = q.length;
    const inside = formed * Math.max(0, o.sourceBias);
    const outside = formed * Math.max(0, -o.sourceBias);
    const uniform = formed * (1 - Math.abs(o.sourceBias));
    // Eliminate the inner face using F = source - k_surface * Q_face
    // and the half-cell diffusion resistance. Only the net flux enters cell 0.
    const resistance = dr * volume / (6 * o.dq * inner ** 2);
    const surfaceRate = perSite * m.surfaceSites;
    const pass = 1 / (1 + resistance * surfaceRate);
    let left = 0, rhs = 0, k = 0;
    for (let i = 0; i < n; i++) {
      const w = weight[i];
      const local = vmax * enzyme[i] / (o.kmQ + ac + (impulse ? 0 : o.daqAffinity * (q[i] + formed / 2)));
      k += w * local;
      rate[i] = local * o.daqAffinity;
      const loss = other + (i < m.near ? gNear : gBulk) + perSite * sites[i] + rate[i];
      const diagonal = left + w * ((impulse ? 0 : 1) + dt * loss) + (i === 0 ? dt * surfaceRate * pass : 0);
      rhs += w * ((impulse ? 0 : q[i]) + uniform) + (i === 0 ? inside * pass : i === n - 1 ? outside : 0);
      // Positive Schur complement of the tridiagonal backward Euler system.
      // Avoid subtracting two large conductances when mixing is very fast.
      const pivot = diagonal + dt * edge[i];
      factor[i] = dt * edge[i] / pivot;
      q[i] = rhs / pivot;
      left = diagonal * factor[i];
      rhs *= factor[i];
    }
    for (let i = n - 2; i >= 0; i--) q[i] += factor[i] * q[i + 1];
    m.surface = pass * (q[0] + resistance * inside / dt);
    m.rim = q[n - 1] + dr * volume * outside / (6 * o.dq * outer ** 2 * dt);
    return { k, surfaceRate };
  }

  function solve(s, o, b, thiol, old, formed, ac, vmax, nadph, dt) {
    const m = s.domains;
    const { weight, enzyme, sites, q, factor, rate } = m, n = q.length;
    if (!m.steps && old) q.fill(old);
    else if (Math.abs(old - m.mean) > 1e-9 * Math.max(1, old))
      throw Error("DAQ field and terminal inventory disagree");
    const other = b.cys + b.asc + b.cyclize + (b.protein - thiol);
    const net = s.net, bulk = net?.pools[0], nearPool = net?.pools[1];
    const gRate = s.gsh ? b.g / s.gsh : 0;
    const gBulk = net ? gRate * bulk.g / bulk.v : b.g;
    const gNear = net ? gRate * nearPool.g / nearPool.v : b.g;
    const perSite = thiol / 100;
    const { k, surfaceRate } = transport(m, o, other, gNear, gBulk, perSite, formed, ac, vmax, dt, false);
    const atSurface = Math.min(m.surfaceSites, dt * surfaceRate * m.surface);
    m.surfaceSites -= atSurface;
    m.surfaceAdduct += atSurface;
    let share = 0, nearShare = 0, requested = 0, bulkTraps = 0, near = 0, mean = 0;
    for (let i = 0; i < n; i++) {
      const exposure = dt * q[i];
      factor[i] = exposure;
      share += weight[i] * exposure;
      if (i < m.near) nearShare += weight[i] * exposure;
      const reduction = Math.min(vmax * enzyme[i] * dt, rate[i] * exposure);
      requested += weight[i] * reduction;
      if (i < m.near) near += weight[i] * reduction;
      const trap = perSite * sites[i] * exposure, bound = Math.min(sites[i], trap);
      sites[i] -= bound;
      bulkTraps += weight[i] * bound;
      // A reactant cannot disappear when a frozen hazard exhausts its donor.
      q[i] += (trap - bound) + (rate[i] * exposure - reduction);
      rate[i] = reduction;
    }
    m.bulkAdduct += bulkTraps;
    const reducedQ = Math.min(nadph, requested);
    const unfunded = requested ? 1 - reducedQ / requested : 0;
    let gsDA = Math.min(s.gsh, share * b.g);
    const cys = Math.min(s.freeCys, share * b.cys);
    let returnNear = 0, returnBulk = 0;
    if (net) {
      const farShare = share - nearShare;
      net.nearUsed = Math.min(nearPool.g, nearShare * gNear);
      net.bulkUsed = Math.min(bulk.g, farShare * gBulk);
      gsDA = net.nearUsed + net.bulkUsed;
      if (nearShare) returnNear = (nearShare * gNear - net.nearUsed) / nearShare;
      if (farShare) returnBulk = (farShare * gBulk - net.bulkUsed) / farShare;
    } else if (share) returnNear = returnBulk = (share * b.g - gsDA) / share;
    const returned = share ? (share * b.cys - cys) / share : 0;
    q[0] += (dt * surfaceRate * m.surface - atSurface) / weight[0];
    for (let i = 0; i < n; i++) {
      q[i] += unfunded * rate[i] + (returned + (i < m.near ? returnNear : returnBulk)) * factor[i];
      if (!(q[i] >= 0 && Number.isFinite(q[i]))) throw Error("Invalid DAQ shell");
      mean += weight[i] * q[i];
    }
    m.nearReduction += near * (1 - unfunded);
    m.peak = Math.max(m.peak, m.surface, m.rim);
    m.surfaceArea += dt * m.surface;
    m.rimArea += dt * m.rim;
    m.meanArea += dt * mean;
    m.mean = mean;
    m.steps++;
    const protein = bulkTraps + atSurface + (b.protein - thiol) * share;
    const residual = old + formed - mean - gsDA - cys - reducedQ - protein - share * (b.asc + b.cyclize);
    m.maxResidual = Math.max(m.maxResidual, Math.abs(residual));
    return { k, kQ: share ? reducedQ / share : k * o.daqAffinity, share, gsDA, cys, reducedQ, protein };
  }

  function balance(m) {
    let sites = m.surfaceSites + m.surfaceAdduct + m.bulkAdduct;
    for (let i = 0; i < m.q.length; i++) sites += m.weight[i] * m.sites[i];
    return sites - m.initialSites;
  }
  return { defaults, inner, outer, create, solve, balance, transport };
}
const OxidativeDomains = makeOxidativeDomains();
if (typeof module !== "undefined") module.exports = OxidativeDomains;
