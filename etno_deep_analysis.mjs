// Deep Statistical & Observational-Bias Analysis of Harvard MPC Distant.txt (v2)
// Zero-dependency Node.js script for planet9-pilot
// Outputs:
//  - results/mpc_distant_deep_analysis.json
//  - results/mpc_distant_deep_analysis.svg (4-panel publication-grade diagnostic dashboard)

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { eclToInv } from "./nox_nbody_constraints.mjs"; // invariable-plane rotation (Omega=107.582, i=1.578 deg)

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;
const RAD = 180 / Math.PI;

function solveKepler(Mrad, e) {
  let E = Mrad + e * Math.sin(Mrad);
  for (let iter = 0; iter < 15; iter++) {
    const f = E - e * Math.sin(E) - Mrad;
    const fp = 1 - e * Math.cos(E);
    const dE = f / fp;
    E -= dE;
    if (Math.abs(dE) < 1e-12) break;
  }
  return E;
}

function eclToEq(lonDeg, latDeg) {
  const l = lonDeg * DEG, b = latDeg * DEG, eps = 23.439291 * DEG;
  const xe = Math.cos(b) * Math.cos(l), ye = Math.cos(b) * Math.sin(l), ze = Math.sin(b);
  const x = xe, y = ye * Math.cos(eps) - ze * Math.sin(eps), z = ye * Math.sin(eps) + ze * Math.cos(eps);
  const ra = ((Math.atan2(y, x) * RAD) % 360 + 360) % 360;
  const dec = Math.asin(Math.max(-1, Math.min(1, z))) * RAD;
  return { ra, dec };
}

function eqToGal(raDeg, decDeg) {
  const ra = raDeg * DEG, dec = decDeg * DEG;
  const raG = 192.85948 * DEG, decG = 27.12825 * DEG, lNCP = 122.93192 * DEG;
  const sinB = Math.sin(dec) * Math.sin(decG) + Math.cos(dec) * Math.cos(decG) * Math.cos(ra - raG);
  const b = Math.asin(Math.max(-1, Math.min(1, sinB))) * RAD;
  const y = Math.cos(dec) * Math.sin(ra - raG);
  const x = Math.sin(dec) * Math.cos(decG) - Math.cos(dec) * Math.sin(decG) * Math.cos(ra - raG);
  const l = (((lNCP - Math.atan2(y, x)) * RAD) % 360 + 360) % 360;
  return { l, b };
}

function eclToGal(lonDeg, latDeg) {
  const eq = eclToEq(lonDeg, latDeg);
  return { ...eq, ...eqToGal(eq.ra, eq.dec) };
}

function constellationHint(ra, dec) {
  const r = ((ra % 360) + 360) % 360;
  if (r < 28) return dec < -5 ? "Cetus / Pisces" : "Pisces";
  if (r < 52) return dec < 5 ? "Cetus / Eridanus" : "Aries / Taurus";
  if (r < 85) return dec < 0 ? "Eridanus / Orion" : "Taurus / Orion";
  if (r < 118) return "Gemini / Monoceros";
  if (r < 142) return "Cancer / Hydra";
  if (r < 178) return "Leo / Sextans";
  if (r < 225) return "Virgo / Libra";
  if (r < 258) return "Libra / Scorpius";
  if (r < 298) return "Sagittarius";
  if (r < 328) return "Capricornus / Aquarius";
  return "Aquarius / Pisces";
}

function parseMpcorbLine(line) {
  if (line.length < 166) return null;
  const desig = line.slice(0, 7).trim();
  const H = parseFloat(line.slice(8, 13));
  const M = parseFloat(line.slice(26, 35));
  const omega = parseFloat(line.slice(37, 46));
  const Omega = parseFloat(line.slice(48, 57));
  const inc = parseFloat(line.slice(59, 68));
  const e = parseFloat(line.slice(70, 79));
  const a = parseFloat(line.slice(92, 103));
  const uStr = line.slice(105, 106).trim();
  const U = /^[0-9]$/.test(uStr) ? parseInt(uStr, 10) : (uStr === "" ? null : 99);
  const nObs = parseInt(line.slice(117, 122).trim(), 10) || 0;
  const nOpp = parseInt(line.slice(123, 126).trim(), 10) || 0;
  const arcStr = line.slice(127, 136).trim();
  const rms = parseFloat(line.slice(137, 141));
  const name = line.slice(166, 194).trim() || desig;
  const lastObs = line.slice(194, 202).trim();

  if (!Number.isFinite(a) || !Number.isFinite(e) || !Number.isFinite(omega) || !Number.isFinite(Omega) || !Number.isFinite(inc)) return null;
  const q = a * (1 - e);
  const Q = a * (1 + e);
  const varpi = ((Omega + omega) % 360 + 360) % 360;

  let arcYears = 0, firstYear = null;
  const mRange = arcStr.match(/^(\d{4})-(\d{4})$/);
  const mDays = arcStr.match(/^(\d+)\s*days?$/i);
  if (mRange) {
    firstYear = parseInt(mRange[1], 10);
    arcYears = parseInt(mRange[2], 10) - firstYear;
  } else if (mDays) {
    arcYears = parseInt(mDays[1], 10) / 365.25;
  }

  // NOTE: "discYear" = provisional-designation year if the name carries one, else the FIRST OBSERVATION year of the
  // arc (which can be a precovery), else the last-observation year. It is not an official discovery date.
  let discYear = firstYear;
  const mProv = name.match(/\b(19\d{2}|20\d{2})\s+[A-Z]{2}/);
  if (mProv) discYear = parseInt(mProv[1], 10);
  else if (!discYear && lastObs && /^\d{8}$/.test(lastObs)) discYear = parseInt(lastObs.slice(0, 4), 10);

  const Mrad = (Number.isFinite(M) ? M : 0) * DEG;
  const E = solveKepler(Mrad, Math.min(0.9999, e));
  const cosNu = (Math.cos(E) - e) / (1 - e * Math.cos(E));
  const sinNu = (Math.sqrt(Math.max(0, 1 - e * e)) * Math.sin(E)) / (1 - e * Math.cos(E));
  const nu = Math.atan2(sinNu, cosNu);
  const rNow = a * (1 - e * Math.cos(E));
  const u = omega * DEG + nu;
  const OmR = Omega * DEG, incR = inc * DEG;
  const xEcl = rNow * (Math.cos(OmR) * Math.cos(u) - Math.sin(OmR) * Math.sin(u) * Math.cos(incR));
  const yEcl = rNow * (Math.sin(OmR) * Math.cos(u) + Math.cos(OmR) * Math.sin(u) * Math.cos(incR));
  const zEcl = rNow * (Math.sin(u) * Math.sin(incR));
  const lonNow = ((Math.atan2(yEcl, xEcl) * RAD) % 360 + 360) % 360;
  const latNow = Math.asin(Math.max(-1, Math.min(1, zEcl / Math.max(1e-9, rNow)))) * RAD;
  const eqNow = eclToEq(lonNow, latNow);
  const galNow = eqToGal(eqNow.ra, eqNow.dec);

  // Orbit pole: ecliptic components, and components in the INVARIABLE-plane frame (used for all pole tests)
  const pxE = Math.sin(incR) * Math.sin(OmR);
  const pyE = -Math.sin(incR) * Math.cos(OmR);
  const pzE = Math.cos(incR);
  const [px, py, pz] = eclToInv([pxE, pyE, pzE]);
  const incInv = Math.acos(Math.max(-1, Math.min(1, pz))) * RAD;

  const omR = omega * DEG;
  const ex = Math.cos(OmR) * Math.cos(omR) - Math.sin(OmR) * Math.sin(omR) * Math.cos(incR);
  const ey = Math.sin(OmR) * Math.cos(omR) + Math.cos(OmR) * Math.sin(omR) * Math.cos(incR);
  const ez = Math.sin(omR) * Math.sin(incR);
  const periLonTrue = ((Math.atan2(ey, ex) * RAD) % 360 + 360) % 360;
  const periLatTrue = Math.asin(Math.max(-1, Math.min(1, ez))) * RAD;

  return {
    desig, name, H, M, omega, Omega, inc, e, a, q, Q, varpi,
    U, uStr, nObs, nOpp, arcStr, arcYears, rms, discYear, firstYear, lastObs,
    rNow, lonNow, latNow, raNow: eqNow.ra, decNow: eqNow.dec, galL: galNow.l, galB: galNow.b,
    px, py, pz, pxE, pyE, pzE, incInv, periLonTrue, periLatTrue
  };
}

// Ecliptic orbit (inc, Omega) -> pole (x, y) components in the invariable frame
function poleInvXY(incDeg, OmDeg) {
  const i = incDeg * DEG, O = OmDeg * DEG;
  const [x, y] = eclToInv([Math.sin(i) * Math.sin(O), -Math.sin(i) * Math.cos(O), Math.cos(i)]);
  return [x, y];
}

function makeRng(seed = 20261207) {
  let a = seed >>> 0;
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function rayleighHarmonic(anglesDeg, m = 1) {
  const n = anglesDeg.length;
  if (n < 2) return { n, meanDeg: 0, R: 0, Z: 0, pVal: 1 };
  let sx = 0, sy = 0;
  for (const ang of anglesDeg) {
    sx += Math.cos(m * ang * DEG);
    sy += Math.sin(m * ang * DEG);
  }
  const R = Math.hypot(sx, sy) / n;
  const meanDeg = ((((Math.atan2(sy, sx) * RAD) / m) % (360 / m)) + (360 / m)) % (360 / m);
  const Z = n * R * R;
  const pVal = Math.exp(-Z) * (1 + (2 * Z - Z * Z) / (4 * n) - (24 * Z - 132 * Z * Z + 76 * Z ** 3 - 9 * Z ** 4) / (288 * n * n));
  return { n, meanDeg, R, Z, pVal: Math.max(1e-12, Math.min(1, pVal)) };
}

function kuiperTest(anglesDeg) {
  const n = anglesDeg.length;
  if (n < 3) return { V: 0, Vstar: 0, pVal: 1 };
  const u = anglesDeg.map((a) => (((a % 360) + 360) % 360) / 360).sort((a, b) => a - b);
  let dPlus = 0, dMinus = 0;
  for (let i = 0; i < n; i++) {
    const dp = (i + 1) / n - u[i];
    const dm = u[i] - i / n;
    if (dp > dPlus) dPlus = dp;
    if (dm > dMinus) dMinus = dm;
  }
  const V = dPlus + dMinus;
  const Vstar = V * (Math.sqrt(n) + 0.155 + 0.24 / Math.sqrt(n));
  let p = 0;
  for (let j = 1; j <= 10; j++) {
    const t = j * j * Vstar * Vstar;
    p += 2 * (4 * t - 1) * Math.exp(-2 * t);
  }
  return { V, Vstar, pVal: Math.max(1e-12, Math.min(1, p)) };
}

// Inclination-matched control pools (inclination w.r.t. the invariable plane, +-3 deg, widened if sparse)
function buildIncPools(objs, controlObjs) {
  return objs.map((o) => {
    let pool = controlObjs.filter((c) => Math.abs(c.incInv - o.incInv) <= 3.0);
    if (pool.length < 25) pool = controlObjs.filter((c) => Math.abs(c.incInv - o.incInv) <= 6.0);
    if (pool.length < 15) pool = controlObjs;
    return pool;
  });
}

// Joint (varpi-clustering + mean-pole) Monte-Carlo test that PRESERVES the dependence between the two statistics
// (both depend on Omega): each synthetic object is drawn as ONE object, so its varpi and its pole move together.
//   mode "iso":  rotate each real orbit rigidly about the invariable pole by a random phi (keeps i, e, omega):
//                pole node -> node + phi, varpi -> varpi + phi.
//                ponytail: varpi shift = phi is exact for rotation about the ecliptic pole; off by O(1.6 deg) here.
//   mode "bias": draw one inclination-matched control TNO per object; pole = control pole, varpi = control's current
//                longitude - a resampled observed (lon - varpi) offset (same sky-bias treatment as the varpi MC).
// Statistic: min(p_varpi, p_pole) with both marginal p-values ranked within the same MC draws.
export function jointDependenceMC(etnos, pools, offsets, trials, rng, mode) {
  const n = etnos.length;
  if (n < 4) return { pJoint: 1, pVarpi: 1, pPole: 1 };
  const obsR1 = rayleighHarmonic(etnos.map((o) => o.varpi), 1).R;
  let ox = 0, oy = 0;
  for (const o of etnos) { ox += o.px; oy += o.py; }
  const obsPole = Math.hypot(ox, oy) / n;
  const r1s = new Float64Array(trials), poles = new Float64Array(trials);
  const vp = new Array(n);
  for (let t = 0; t < trials; t++) {
    let bx = 0, by = 0;
    for (let i = 0; i < n; i++) {
      if (mode === "iso") {
        const phi = rng() * 2 * Math.PI, c = Math.cos(phi), sn = Math.sin(phi);
        const o = etnos[i];
        bx += o.px * c - o.py * sn;
        by += o.px * sn + o.py * c;
        vp[i] = o.varpi + phi * RAD;
      } else {
        const pool = pools[i];
        const ctl = pool[Math.floor(rng() * pool.length)];
        bx += ctl.px;
        by += ctl.py;
        vp[i] = ctl.lonNow - offsets[Math.floor(rng() * n)];
      }
    }
    r1s[t] = rayleighHarmonic(vp, 1).R;
    poles[t] = Math.hypot(bx, by) / n;
  }
  const sR = Float64Array.from(r1s).sort(), sP = Float64Array.from(poles).sort();
  const countGE = (sorted, x) => { let lo = 0, hi = sorted.length; while (lo < hi) { const m = (lo + hi) >> 1; if (sorted[m] < x) lo = m + 1; else hi = m; } return sorted.length - lo; };
  const pv = (sorted, x) => (countGE(sorted, x) + 1) / (trials + 1);
  const pObs = Math.min(pv(sR, obsR1), pv(sP, obsPole));
  let ge = 0;
  for (let t = 0; t < trials; t++) if (Math.min(pv(sR, r1s[t]), pv(sP, poles[t])) <= pObs) ge++;
  return { pJoint: (ge + 1) / (trials + 1), pVarpi: pv(sR, obsR1), pPole: pv(sP, obsPole) };
}

// 3D Orbital Pole test with:
//  (a) Hotelling T^2 vs (0,0)
//  (b) Isotropic random-node MC about the INVARIABLE pole (keeps observed inclinations w.r.t. the invariable plane)
//  (c) Inclination-matched Control-TNO MC (draws from real discovered control TNOs in same inclination bins!
//      Directly tests whether ETNO pole tilt EXCEEDS survey-footprint + invariable-plane bias!)
function poleBiasMC(objs, controlObjs, trials = 20000, rng) {
  const n = objs.length;
  if (n < 4) return { n, meanIncDeg: 0, meanNodeDeg: 0, R_pole: 0, pHotelling: 1, pIsoMC: 1, pCtrlMagMC: 1, pCtrlDiffMC: 1 };
  let mx = 0, my = 0;
  for (const o of objs) { mx += o.px; my += o.py; }
  mx /= n; my /= n;
  const R_pole = Math.hypot(mx, my);
  const meanIncDeg = Math.asin(Math.min(1, R_pole)) * RAD;
  const meanNodeDeg = ((Math.atan2(mx, -my) * RAD) % 360 + 360) % 360;

  let sxx = 0, syy = 0, sxy = 0;
  for (const o of objs) {
    const dx = o.px - mx, dy = o.py - my;
    sxx += dx * dx; syy += dy * dy; sxy += dx * dy;
  }
  sxx /= (n - 1); syy /= (n - 1); sxy /= (n - 1);
  const det = sxx * syy - sxy * sxy;
  let pHotelling = 1;
  if (det > 1e-14) {
    const invxx = syy / det, invyy = sxx / det, invxy = -sxy / det;
    const T2 = n * (mx * mx * invxx + 2 * mx * my * invxy + my * my * invyy);
    const d2 = n - 2;
    const F = (d2 / (2 * (n - 1))) * T2;
    pHotelling = Math.pow(1 + (2 * F) / d2, -d2 / 2);
  }

  // Build inclination-matched pools from controlObjs (within +-3 deg of each ETNO's invariable-plane inclination)
  const pools = buildIncPools(objs, controlObjs);

  // Compute expected survey-biased control mean pole for this exact inclination distribution!
  let cmx = 0, cmy = 0;
  for (const pool of pools) {
    let px = 0, py = 0;
    for (const c of pool) { px += c.px; py += c.py; }
    cmx += px / pool.length;
    cmy += py / pool.length;
  }
  cmx /= n; cmy /= n;
  const ctrlExpInc = Math.asin(Math.min(1, Math.hypot(cmx, cmy))) * RAD;
  const ctrlExpNode = ((Math.atan2(cmx, -cmy) * RAD) % 360 + 360) % 360;
  const obsDiffFromCtrl = Math.hypot(mx - cmx, my - cmy);

  const sinIs = objs.map((o) => Math.sin(o.incInv * DEG));
  let geIso = 0, geCtrlMag = 0, geCtrlDiff = 0;
  for (let t = 0; t < trials; t++) {
    let ix = 0, iy = 0, bx = 0, by = 0;
    for (let i = 0; i < n; i++) {
      const om = rng() * 2 * Math.PI;
      ix += sinIs[i] * Math.sin(om);
      iy += -sinIs[i] * Math.cos(om);
      const pool = pools[i];
      const pick = pool[Math.floor(rng() * pool.length)];
      bx += pick.px;
      by += pick.py;
    }
    if (Math.hypot(ix, iy) / n >= R_pole) geIso++;
    bx /= n; by /= n;
    if (Math.hypot(bx, by) >= R_pole) geCtrlMag++;
    if (Math.hypot(bx - cmx, by - cmy) >= obsDiffFromCtrl) geCtrlDiff++;
  }

  return {
    n, mx, my, R_pole, meanIncDeg, meanNodeDeg,
    ctrlExpectedIncDeg: ctrlExpInc,
    ctrlExpectedNodeDeg: ctrlExpNode,
    excessPoleDeg: Math.asin(Math.min(1, obsDiffFromCtrl)) * RAD,
    pHotelling,
    pIsoMC: (geIso + 1) / (trials + 1),
    pCtrlMagMC: (geCtrlMag + 1) / (trials + 1),   // P(inc-matched survey control has |mean pole| >= observed)
    pCtrlDiffMC: (geCtrlDiff + 1) / (trials + 1)  // P(inc-matched survey control deviates from control mean by >= observed)
  };
}

// Forward-model Sky-Bias MC for varpi + dependence-preserving joint MC (varpi + inc-matched pole)
function fullBiasTest(etnos, controlDeep, trials = 20000, rng) {
  const n = etnos.length;
  const obsR1 = rayleighHarmonic(etnos.map((o) => o.varpi), 1);
  const obsR2 = rayleighHarmonic(etnos.map((o) => o.varpi), 2);
  const obsK = kuiperTest(etnos.map((o) => o.varpi));
  const pole = poleBiasMC(etnos, controlDeep, trials, rng);

  // Observed (lonNow - varpi) perihelion-offset distribution
  const offsets = etnos.map((o) => ((o.lonNow - o.varpi + 540) % 360) - 180);
  const nCtrl = controlDeep.length;
  const ctrlLons = controlDeep.map((o) => o.lonNow);

  let geR1 = 0, geR2 = 0, geK = 0;
  for (let t = 0; t < trials; t++) {
    const synVp = new Array(n);
    for (let i = 0; i < n; i++) {
      const lon = ctrlLons[Math.floor(rng() * nCtrl)];
      const off = offsets[Math.floor(rng() * n)];
      synVp[i] = ((lon - off) % 360 + 360) % 360;
    }
    if (rayleighHarmonic(synVp, 1).R >= obsR1.R) geR1++;
    if (rayleighHarmonic(synVp, 2).R >= obsR2.R) geR2++;
    if (kuiperTest(synVp).V >= obsK.V) geK++;
  }
  const pBiasR1 = (geR1 + 1) / (trials + 1);
  const pBiasR2 = (geR2 + 1) / (trials + 1);
  const pBiasK = (geK + 1) / (trials + 1);
  const pools = buildIncPools(etnos, controlDeep);
  const pJointUniform = jointDependenceMC(etnos, pools, offsets, trials, rng, "iso").pJoint;
  const pJointBias = jointDependenceMC(etnos, pools, offsets, trials, rng, "bias").pJoint;

  return {
    n,
    varpi: { ...obsR1, pBiasMC: pBiasR1 },
    bimodal: { ...obsR2, pBiasMC: pBiasR2 },
    kuiper: { ...obsK, pBiasMC: pBiasK },
    pole,
    pJointUniform,
    pJointBias
  };
}

function main() {
  const txtPath = path.join(__dirname, "data", "mpc_distant.txt");
  const raw = fs.readFileSync(txtPath, "utf8");
  const all = [];
  for (const line of raw.split(/\r?\n/)) {
    const o = parseMpcorbLine(line);
    if (o && o.a > 28 && o.e < 0.995) all.push(o);
  }
  const rng = makeRng(20261207);

  // Control populations (multi-opp TNOs, 35 <= a <= 120 AU, rNow >= 38 AU)
  const ctrlDeep = all.filter((o) => o.a >= 35 && o.a <= 120 && o.rNow >= 38 && o.nOpp >= 2 && o.inc <= 45);
  const ctrlCold = all.filter((o) => o.a >= 35 && o.a <= 50 && o.nOpp >= 2 && o.inc < 5);
  const ctrlHot = all.filter((o) => o.a >= 35 && o.a <= 50 && o.nOpp >= 2 && o.inc >= 5 && o.inc <= 40);
  const ctrlMid = all.filter((o) => o.a >= 50 && o.a <= 100 && o.nOpp >= 2 && o.inc <= 40);

  // Key ETNO cuts
  const etnoRaw = all.filter((o) => o.a >= 150 && o.q >= 38);
  const etno1opp = etnoRaw.filter((o) => o.nOpp <= 1);
  const etnoMulti = etnoRaw.filter((o) => o.nOpp >= 2 && o.inc <= 40);
  const etnoClean = etnoMulti.filter((o) => o.U !== null && o.U <= 6);
  const etnoBB19 = all.filter((o) => o.a >= 150 && o.q >= 40 && o.nOpp >= 2 && o.inc <= 40);
  const etnoQ45 = all.filter((o) => o.a >= 150 && o.q >= 45 && o.nOpp >= 2 && o.inc <= 40);
  const etno250 = all.filter((o) => o.a >= 250 && o.q >= 40 && o.nOpp >= 2 && o.inc <= 40);
  const sednoidsMulti = all.filter((o) => o.a >= 150 && o.q >= 50 && o.nOpp >= 2);
  const outerDet80 = all.filter((o) => o.a >= 80 && o.a < 150 && o.q >= 38 && o.nOpp >= 2 && o.inc <= 40);

  // 2024-2026 influx audit across ALL TNOs (a > 28)
  const byYear = {};
  for (const o of all) {
    const y = o.discYear || 0;
    if (y >= 2015 && y <= 2026) {
      if (!byYear[y]) byYear[y] = { total: 0, oneOpp: 0, multiOpp: 0, etno1opp: 0, etnoMulti: 0 };
      byYear[y].total++;
      if (o.nOpp <= 1) byYear[y].oneOpp++; else byYear[y].multiOpp++;
      if (o.a >= 150 && o.q >= 38) {
        if (o.nOpp <= 1) byYear[y].etno1opp++; else byYear[y].etnoMulti++;
      }
    }
  }

  console.log("=== 1. YEAR-BY-YEAR MPC Distant.txt INFLUX (2015-2026; year = designation year, else first-obs year incl. precoveries) ===");
  for (const y of Object.keys(byYear).sort()) {
    const b = byYear[y];
    console.log(`  ${y}: total=${String(b.total).padStart(4)} (1-opp=${String(b.oneOpp).padStart(4)}, multi=${String(b.multiOpp).padStart(4)}) | ETNO(a>=150,q>=38): 1-opp=${b.etno1opp}, multi=${b.etnoMulti}`);
  }

  console.log("\n=== 2. INCLINATION-MATCHED POLE + SKY-BIAS MONTE CARLO (20,000 TRIALS) ===");
  const sampleDefs = [
    { key: "outerDet80", label: "Outer Det 80-150 AU (q>=38, opp>=2)", list: outerDet80 },
    { key: "etnoMulti",  label: "ETNO Multi-opp (a>=150, q>=38, i<=40)", list: etnoMulti },
    { key: "etnoClean",  label: "ETNO Clean U<=6 (a>=150, q>=38, i<=40)", list: etnoClean },
    { key: "etnoBB19",   label: "ETNO BB19 (a>=150, q>=40, i<=40, opp>=2)", list: etnoBB19 },
    { key: "etnoQ45",    label: "ETNO Detached (a>=150, q>=45, i<=40, opp>=2)", list: etnoQ45 },
    { key: "etno250",    label: "ETNO Extreme (a>=250, q>=40, i<=40, opp>=2)", list: etno250 },
    { key: "sednoids",   label: "Sednoids Multi-opp (a>=150, q>=50)", list: sednoidsMulti }
  ];

  const stats = {};
  for (const s of sampleDefs) {
    const res = fullBiasTest(s.list, ctrlDeep, 20000, rng);
    stats[s.key] = { label: s.label, ...res };
    console.log(`\n  [${s.label}] N=${res.n}`);
    console.log(`    ϖ unimodal: <ϖ>=${res.varpi.meanDeg.toFixed(1)}° R=${res.varpi.R.toFixed(3)} | p_unif=${res.varpi.pVal.toExponential(2)} | p_biasMC=${res.varpi.pBiasMC.toExponential(2)}`);
    console.log(`    2ϖ bimodal: axis=${res.bimodal.meanDeg.toFixed(1)}°/${(res.bimodal.meanDeg+180).toFixed(1)}° R2=${res.bimodal.R.toFixed(3)} | p_unif=${res.bimodal.pVal.toExponential(2)} | p_biasMC=${res.bimodal.pBiasMC.toExponential(2)}`);
    console.log(`    3D Pole (w.r.t. invariable plane): obs i=${res.pole.meanIncDeg.toFixed(2)}° Ω=${res.pole.meanNodeDeg.toFixed(1)}° | inc-matched ctrl i=${res.pole.ctrlExpectedIncDeg.toFixed(2)}° Ω=${res.pole.ctrlExpectedNodeDeg.toFixed(1)}° | excess=${res.pole.excessPoleDeg.toFixed(2)}°`);
    console.log(`                p_iso=${res.pole.pIsoMC.toExponential(2)} | p_ctrlMagMC=${res.pole.pCtrlMagMC.toExponential(2)} | p_ctrlDiffMC=${res.pole.pCtrlDiffMC.toExponential(2)}`);
    console.log(`    JOINT (ϖ+Pole, dependence-preserving MC): p_iso=${res.pJointUniform.toExponential(2)} | p_biasMC=${res.pJointBias.toExponential(2)}`);
  }
  // Multiple testing: the same joint test is run on N_CUTS overlapping sample cuts -> Bonferroni factor N_CUTS.
  const N_CUTS = sampleDefs.length;
  console.log(`\n  Look-elsewhere: ${N_CUTS} sample cuts × 2 joint tests (iso, bias) = ${2 * N_CUTS} joint p-values. Bonferroni (×${N_CUTS} per test):`);
  for (const s of sampleDefs) {
    const st = stats[s.key];
    st.nCuts = N_CUTS;
    st.pJointUniformBonf = Math.min(1, N_CUTS * st.pJointUniform);
    st.pJointBiasBonf = Math.min(1, N_CUTS * st.pJointBias);
    console.log(`    ${s.label.padEnd(46)} p_iso,Bonf=${st.pJointUniformBonf.toExponential(2)} | p_bias,Bonf=${st.pJointBiasBonf.toExponential(2)}`);
  }

  // Temporal evolution of BB19 (exact cumulative + post-2016)
  const eras = [
    { year: 2016, label: "≤2016 (BB16)", list: etnoBB19.filter((o) => o.discYear <= 2016) },
    { year: 2019, label: "≤2019 (BB19)", list: etnoBB19.filter((o) => o.discYear <= 2019) },
    { year: 2021, label: "≤2021 (BB21)", list: etnoBB19.filter((o) => o.discYear <= 2021) },
    { year: 2023, label: "≤2023",        list: etnoBB19.filter((o) => o.discYear <= 2023) },
    { year: 2026, label: "≤2026 (Now)",  list: etnoBB19 },
    { year: 9999, label: "2017–2026",    list: etnoBB19.filter((o) => o.discYear >= 2017) }
  ];
  const eraSeries = eras.map((e) => {
    const r1 = rayleighHarmonic(e.list.map((o) => o.varpi), 1);
    const pole = poleBiasMC(e.list, ctrlDeep, 5000, rng);
    return {
      label: e.label, n: e.list.length,
      meanVarpi: +r1.meanDeg.toFixed(1), R1: +r1.R.toFixed(3), pVarpi: r1.pVal,
      poleInc: +pole.meanIncDeg.toFixed(2), poleNode: +pole.meanNodeDeg.toFixed(1),
      pPoleIso: pole.pIsoMC, pPoleCtrl: pole.pCtrlMagMC
    };
  });

  // Control sky density S(lambda) in 24 sectors (15 deg) + Galactic plane + our coverage from survey_ledger.json
  const ledger = JSON.parse(fs.readFileSync(path.join(__dirname, "results", "survey_ledger.json"), "utf8"));
  const ourCamps = ledger.campaigns || [];
  const ourOrbits = JSON.parse(fs.readFileSync(path.join(__dirname, "results", "precovery_3opp_orbits.json"), "utf8"));

  // Compute P9 canonical track (ASSUMED i=16, Omega=97, aphelion=67) AND an "empirical" track with ASSUMED i=16 and
  // Omega = ecliptic node of the BB19 mean orbit pole (computed below).
  // Latitude of the point at ecliptic longitude lon on a great circle (i, Omega): tan(beta) = tan(i) sin(lon - Omega)
  // (exact; asin(sin i sin(.)) would only hold for the argument of latitude u, not for lon).
  const trackLat = (incDeg, OmDeg, lonDeg) => Math.atan(Math.tan(incDeg * DEG) * Math.sin((lonDeg - OmDeg) * DEG)) * RAD;
  let ex = 0, ey = 0;
  for (const o of etnoBB19) { ex += o.pxE; ey += o.pyE; }
  const empNode = ((Math.atan2(ex, -ey) * RAD) % 360 + 360) % 360; // ecliptic node of BB19 mean pole
  const sectors = [];
  const meanCtrlPerSec = ctrlDeep.length / 24;
  for (let lon = 7.5; lon < 360; lon += 15) {
    const betaP9 = trackLat(16, 97, lon);
    const sky = eclToGal(lon, betaP9);
    const betaEmp = trackLat(16, empNode, lon);
    const skyEmp = eclToGal(lon, betaEmp);
    const inSec = (ang) => Math.abs(((ang - lon + 540) % 360) - 180) <= 7.5;

    const nCtrl = ctrlDeep.filter((o) => inSec(o.lonNow)).length;
    const surveyRatio = nCtrl / meanCtrlPerSec;
    const nBB19 = etnoBB19.filter((o) => inSec(o.varpi)).length;
    const nQ45 = etnoQ45.filter((o) => inSec(o.varpi)).length;
    const n1opp = etno1opp.filter((o) => inSec(o.varpi)).length;
    const ourRubin = ourCamps.filter((c) => c.isRubin && c.ecliptic && inSec(c.ecliptic.lambda)).length;
    const ourDecam = ourCamps.filter((c) => c.isDECam && c.ecliptic && inSec(c.ecliptic.lambda)).length;

    // Priority score for UNSCANNED Rubin/DECam Nox aphelion search:
    // Model A (BB21/24 canonical aphelion λ=67°±35°) + Model B (q>=45 empirical <ϖ>=49°±35°)
    // Penalize (NOT exclude) Galactic plane |b|<20° (x0.55 for 12-20°, x0.12 below 12°), penalize high Northern Dec > +20° (inaccessible to Rubin),
    // reward low historical survey coverage AND low our-own Rubin coverage!
    const dCanon = Math.abs(((lon - 67 + 540) % 360) - 180);
    const dQ45 = Math.abs(((lon - stats.etnoQ45.varpi.meanDeg + 540) % 360) - 180);
    const pAph = 0.6 * Math.exp(-0.5 * (dCanon / 36) ** 2) + 0.4 * Math.exp(-0.5 * (dQ45 / 36) ** 2);
    const galF = Math.abs(sky.b) >= 20 ? 1.0 : (Math.abs(sky.b) >= 12 ? 0.55 : 0.12);
    const decF = sky.dec <= 16 ? 1.0 : (sky.dec <= 23 ? 0.55 : 0.15);
    const rubinNovelty = ourRubin === 0 ? 1.15 : 0.65;
    const underSurvey = Math.min(1.6, 1 / Math.max(0.45, Math.sqrt(surveyRatio)));
    const score = pAph * galF * decF * rubinNovelty * underSurvey * 100;

    sectors.push({
      lon, betaP9: +betaP9.toFixed(1), ra: +sky.ra.toFixed(1), dec: +sky.dec.toFixed(1),
      raEmp: +skyEmp.ra.toFixed(1), decEmp: +skyEmp.dec.toFixed(1),
      galB: +sky.b.toFixed(1), constellation: constellationHint(sky.ra, sky.dec),
      nCtrl, surveyRatio: +surveyRatio.toFixed(2), nBB19, nQ45, n1opp, ourRubin, ourDecam,
      score: +score.toFixed(1)
    });
  }

  const topZones = [...sectors].sort((a, b) => b.score - a.score).slice(0, 6);
  console.log("\n=== 3. TOP 6 SCORED RUBIN/DECAM NOX PRIORITY ZONES (heuristic score) ===");
  for (const z of topZones) {
    console.log(`  ★ λ=${z.lon.toFixed(1).padStart(5)}° | BB21: RA=${z.ra.toFixed(1)}°, Dec=${z.dec.toFixed(1)}° (EmpΩ${empNode.toFixed(0)}: RA=${z.raEmp.toFixed(1)}°, Dec=${z.decEmp.toFixed(1)}°) | ${z.constellation.padEnd(18)} | |b|=${Math.abs(z.galB).toFixed(0)}° | S=${z.surveyRatio}x | OurRubin=${z.ourRubin} | Score=${z.score}`);
  }

  // Save full JSON
  const outJson = {
    generatedAt: new Date().toISOString(),
    catalogTotals: {
      totalTNOs: all.length,
      ctrlDeep: ctrlDeep.length,
      etnoRaw: etnoRaw.length,
      etno1opp: etno1opp.length,
      etnoMulti: etnoMulti.length,
      etnoBB19: etnoBB19.length,
      etnoQ45: etnoQ45.length,
      sednoidsMulti: sednoidsMulti.length
    },
    yearlyInflux: byYear,
    yearNote: "year = provisional-designation year, else first-observation year of the arc (may be a precovery)",
    poleFrame: "pole tests (px, py, i, node) are w.r.t. the invariable plane (Omega=107.582, i=1.578 deg on J2000 ecliptic)",
    empiricalTrackNodeEcl: +empNode.toFixed(1),
    stats,
    eraSeries,
    sectors,
    topZones
  };
  const jsonPath = path.join(__dirname, "results", "mpc_distant_deep_analysis.json");
  fs.writeFileSync(jsonPath, JSON.stringify(outJson, null, 2));

  // ==================== BUILD 4-PANEL SVG REPORT ====================
  const W = 1360, H = 900;
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#090f1d;font-family:Segoe UI,Arial,sans-serif">`;
  svg += `<text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-size="21" font-weight="bold">DEEP MPC Distant.txt AUDIT (${all.length.toLocaleString()} TNOs) — CLUSTERING, BIAS &amp; NOX TARGETING</text>`;
  svg += `<text x="${W / 2}" y="56" text-anchor="middle" fill="#38bdf8" font-size="13">20,000-Trial Inclination- &amp; Sky-Bias-Matched Monte Carlo | Separating 1-Opp Survey Artifacts from Multi-Opp ETNOs (Dec 2026)</text>`;

  // ---- PANEL 1 (TOP LEFT): TEMPORAL EROSION OF varpi vs PERSISTENCE OF 3D POLE ----
  const p1x = 22, p1y = 74, p1w = 648, p1h = 378;
  svg += `<rect x="${p1x}" y="${p1y}" width="${p1w}" height="${p1h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p1x + p1w / 2}" y="${p1y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">1. Temporal Evolution (BB19 Cut: a≥150, q≥40, i≤40, nOpp≥2)</text>`;
  svg += `<text x="${p1x + p1w / 2}" y="${p1y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">R₁: ${eraSeries[0].R1} (${eraSeries[0].label}) → ${eraSeries[4].R1} (${eraSeries[4].label}) | pole node (inv. frame): ${eraSeries[0].poleNode}° → ${eraSeries[4].poleNode}° | year = desig./first-obs year</text>`;

  const cumEras = eraSeries.slice(0, 5);
  const g1x = p1x + 58, g1y = p1y + 68, g1w = p1w - 116, g1h = 205;
  // Grid & dual y-axes: Left = Rayleigh R1 (0 to 0.65), Right = Pole Tilt i_p (0 to 10 deg)
  for (let i = 0; i <= 5; i++) {
    const yy = g1y + g1h - (i / 5) * g1h;
    svg += `<line x1="${g1x}" y1="${yy.toFixed(1)}" x2="${g1x + g1w}" y2="${yy.toFixed(1)}" stroke="#1e293b" stroke-width="1"/>`;
    svg += `<text x="${g1x - 8}" y="${(yy + 4).toFixed(1)}" text-anchor="end" fill="#fbbf24" font-size="10">${(i * 0.12).toFixed(2)}</text>`;
    svg += `<text x="${g1x + g1w + 8}" y="${(yy + 4).toFixed(1)}" text-anchor="start" fill="#38bdf8" font-size="10">${(i * 2).toFixed(0)}°</text>`;
  }
  svg += `<text x="${p1x + 16}" y="${g1y + g1h / 2}" text-anchor="middle" fill="#fbbf24" font-size="11" transform="rotate(-90 ${p1x + 16} ${g1y + g1h / 2})">Perihelion Clustering R₁</text>`;
  svg += `<text x="${p1x + p1w - 14}" y="${g1y + g1h / 2}" text-anchor="middle" fill="#38bdf8" font-size="11" transform="rotate(90 ${p1x + p1w - 14} ${g1y + g1h / 2})">3D Mean Pole Tilt i_p (°)</text>`;

  // Control-expected pole tilt dashed reference line (from stats.etnoBB19.pole.ctrlExpectedIncDeg)
  const ctrlIncY = g1y + g1h - (stats.etnoBB19.pole.ctrlExpectedIncDeg / 10) * g1h;
  svg += `<line x1="${g1x}" y1="${ctrlIncY.toFixed(1)}" x2="${g1x + g1w}" y2="${ctrlIncY.toFixed(1)}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="5,4"/>`;
  svg += `<text x="${g1x + g1w - 4}" y="${(ctrlIncY - 5).toFixed(1)}" text-anchor="end" fill="#94a3b8" font-size="9.5">Survey-biased control baseline (i=${stats.etnoBB19.pole.ctrlExpectedIncDeg.toFixed(1)}°)</text>`;

  let polyR1 = "", polyPole = "";
  for (let i = 0; i < cumEras.length; i++) {
    const e = cumEras[i];
    const xx = g1x + (i / (cumEras.length - 1)) * g1w;
    const yR = g1y + g1h - Math.min(1, e.R1 / 0.60) * g1h;
    const yP = g1y + g1h - Math.min(1, e.poleInc / 10.0) * g1h;
    polyR1 += `${xx.toFixed(1)},${yR.toFixed(1)} `;
    polyPole += `${xx.toFixed(1)},${yP.toFixed(1)} `;
    svg += `<text x="${xx.toFixed(1)}" y="${g1y + g1h + 16}" text-anchor="middle" fill="#cbd5e1" font-size="10.5">${e.label}</text>`;
    svg += `<text x="${xx.toFixed(1)}" y="${g1y + g1h + 30}" text-anchor="middle" fill="#64748b" font-size="9.5">N=${e.n}</text>`;
  }
  svg += `<polyline points="${polyR1.trim()}" fill="none" stroke="#fbbf24" stroke-width="2.6"/>`;
  svg += `<polyline points="${polyPole.trim()}" fill="none" stroke="#38bdf8" stroke-width="2.6"/>`;
  for (let i = 0; i < cumEras.length; i++) {
    const e = cumEras[i];
    const xx = g1x + (i / (cumEras.length - 1)) * g1w;
    const yR = g1y + g1h - Math.min(1, e.R1 / 0.60) * g1h;
    const yP = g1y + g1h - Math.min(1, e.poleInc / 10.0) * g1h;
    svg += `<circle cx="${xx.toFixed(1)}" cy="${yR.toFixed(1)}" r="4.5" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>`;
    svg += `<text x="${xx.toFixed(1)}" y="${(yR + 15).toFixed(1)}" text-anchor="middle" fill="#fbbf24" font-size="9.5">p=${e.pVarpi < 0.01 ? e.pVarpi.toExponential(0) : e.pVarpi.toFixed(2)}</text>`;
    svg += `<circle cx="${xx.toFixed(1)}" cy="${yP.toFixed(1)}" r="4.5" fill="#38bdf8" stroke="#0f172a" stroke-width="1.2"/>`;
    svg += `<text x="${xx.toFixed(1)}" y="${(yP - 8).toFixed(1)}" text-anchor="middle" fill="#38bdf8" font-size="9.5">${e.poleInc.toFixed(1)}° (Ω=${e.poleNode.toFixed(0)}°)</text>`;
  }

  // Callout box at bottom of Panel 1
  const post16 = eraSeries[5];
  const r1opp = rayleighHarmonic(etno1opp.map((o) => o.varpi), 1);
  svg += `<rect x="${p1x + 20}" y="${p1y + 314}" width="${p1w - 40}" height="50" rx="7" fill="#131c31" stroke="#334155"/>`;
  svg += `<text x="${p1x + 32}" y="${p1y + 334}" fill="#e2e8f0" font-size="11"><tspan fill="#f43f5e" font-weight="bold">2017–2026 Post-P9 Discoveries (N=${post16.n}):</tspan> ⟨ϖ⟩ = ${post16.meanVarpi}° (R₁=${post16.R1}, p=${post16.pVarpi.toExponential(1)}), pole node (inv.) Ω=${post16.poleNode}°</text>`;
  svg += `<text x="${p1x + 32}" y="${p1y + 353}" fill="#94a3b8" font-size="10.5">Raw ETNO cut (N=${etnoRaw.length}) includes ${etno1opp.length} 1-opp objects: ⟨ϖ⟩=${r1opp.meanDeg.toFixed(0)}°, R₁=${r1opp.R.toFixed(2)}, p_unif=${r1opp.pVal.toExponential(1)}.</text>`;

  // ---- PANEL 2 (TOP RIGHT): 3D ORBITAL POLE PROJECTION (px, py) ----
  const p2x = 690, p2y = 74, p2w = 648, p2h = 378;
  svg += `<rect x="${p2x}" y="${p2y}" width="${p2w}" height="${p2h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p2x + p2w / 2}" y="${p2y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">2. Orbital Pole Plane (invariable frame): (sin i sin Ω, -sin i cos Ω)</text>`;
  svg += `<text x="${p2x + p2w / 2}" y="${p2y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">Comparing ETNO Mean Pole against Invariable Plane &amp; Survey-Biased Control Populations</text>`;

  const cx2 = p2x + 210, cy2 = p2y + 212, R2px = 142, maxSin = 0.55; // ~33 deg
  for (const degR of [5, 10, 20, 30]) {
    const rr = (Math.sin(degR * DEG) / maxSin) * R2px;
    svg += `<circle cx="${cx2}" cy="${cy2}" r="${rr.toFixed(1)}" fill="none" stroke="#1e293b" stroke-width="1"/>`;
    svg += `<text x="${cx2 + 4}" y="${(cy2 - rr + 11).toFixed(1)}" fill="#64748b" font-size="9">${degR}°</text>`;
  }
  svg += `<line x1="${cx2 - R2px}" y1="${cy2}" x2="${cx2 + R2px}" y2="${cy2}" stroke="#1e293b"/>`;
  svg += `<line x1="${cx2}" y1="${cy2 - R2px}" x2="${cx2}" y2="${cy2 + R2px}" stroke="#1e293b"/>`;
  // Plot individual BB19 ETNO poles
  for (const o of etnoBB19) {
    const px = cx2 + (o.px / maxSin) * R2px, py = cy2 - (o.py / maxSin) * R2px;
    if (Math.hypot(px - cx2, py - cy2) > R2px) continue;
    const isSed = o.q >= 50;
    svg += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${isSed ? 4.5 : 3.2}" fill="${isSed ? "#f43f5e" : "#fbbf24"}" fill-opacity="0.85"/>`;
  }
  // Plot XMM-KBO-5 pole!
  const kbo5 = ourOrbits.find((x) => x.id === "XMM-KBO-5");
  if (kbo5) {
    const [k5x, k5y] = poleInvXY(kbo5.orbit3Opp.i_deg, kbo5.orbit3Opp.Omega_deg);
    const px = cx2 + (k5x / maxSin) * R2px;
    const py = cy2 - (k5y / maxSin) * R2px;
    svg += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="5.5" fill="#38ef7d" stroke="#fff" stroke-width="1.4"/>`;
  }

  // Mean pole vectors (all in the invariable frame): Cold Classicals, Inc-Matched Control, ETNO BB19, and BB21 P9 plane
  let cxs = 0, cys = 0;
  for (const o of ctrlCold) { cxs += o.px; cys += o.py; }
  cxs /= Math.max(1, ctrlCold.length); cys /= Math.max(1, ctrlCold.length);
  const coldInc = Math.asin(Math.min(1, Math.hypot(cxs, cys))) * RAD, coldNode = ((Math.atan2(cxs, -cys) * RAD) % 360 + 360) % 360;
  const xyOf = (iDeg, omDeg) => [Math.sin(iDeg * DEG) * Math.sin(omDeg * DEG), -Math.sin(iDeg * DEG) * Math.cos(omDeg * DEG)];
  const poleVecs = [
    { name: `Cold Class N=${ctrlCold.length} (${coldInc.toFixed(1)}°, Ω=${coldNode.toFixed(0)}°)`, xy: [cxs, cys], col: "#94a3b8" },
    { name: `Inc-Match Ctrl (${stats.etnoBB19.pole.ctrlExpectedIncDeg.toFixed(1)}°, Ω=${stats.etnoBB19.pole.ctrlExpectedNodeDeg.toFixed(0)}°)`, xy: xyOf(stats.etnoBB19.pole.ctrlExpectedIncDeg, stats.etnoBB19.pole.ctrlExpectedNodeDeg), col: "#a855f7" },
    { name: `ETNO BB19 (${stats.etnoBB19.pole.meanIncDeg.toFixed(1)}°, Ω=${stats.etnoBB19.pole.meanNodeDeg.toFixed(0)}°)`, xy: xyOf(stats.etnoBB19.pole.meanIncDeg, stats.etnoBB19.pole.meanNodeDeg), col: "#38bdf8" },
    { name: "BB21 P9 Plane (ecl. 16°, Ω=97°)", xy: poleInvXY(16, 97), col: "#f43f5e" }
  ];
  for (const pv of poleVecs) {
    const px = cx2 + (pv.xy[0] / maxSin) * R2px;
    const py = cy2 - (pv.xy[1] / maxSin) * R2px;
    svg += `<line x1="${cx2}" y1="${cy2}" x2="${px.toFixed(1)}" y2="${py.toFixed(1)}" stroke="${pv.col}" stroke-width="2.2"/>`;
    svg += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="4.5" fill="${pv.col}" stroke="#fff" stroke-width="1"/>`;
  }

  // Right-side bias-corrected p-value summary table inside Panel 2
  const tx = p2x + 372, ty = p2y + 72;
  svg += `<rect x="${tx}" y="${ty}" width="258" height="286" rx="8" fill="#131c31" stroke="#1e293b"/>`;
  svg += `<text x="${tx + 12}" y="${ty + 22}" fill="#38bdf8" font-size="11.5" font-weight="bold">BIAS-CORRECTED MC RESULTS (20k)</text>`;
  const rows = [
    [`BB19 (N=${stats.etnoBB19.n}, q≥40):`, null],
    ["  ϖ p_unif / p_bias:", `${stats.etnoBB19.varpi.pVal.toFixed(2)} / ${stats.etnoBB19.varpi.pBiasMC.toFixed(2)}`],
    ["  Pole i / Ctrl i:", `${stats.etnoBB19.pole.meanIncDeg.toFixed(1)}° vs ${stats.etnoBB19.pole.ctrlExpectedIncDeg.toFixed(1)}°`],
    ["  Pole p_iso / p_ctrl:", `${stats.etnoBB19.pole.pIsoMC.toFixed(3)} / ${stats.etnoBB19.pole.pCtrlMagMC.toFixed(3)}`],
    ["  JOINT p_bias / Bonf:", `${stats.etnoBB19.pJointBias.toFixed(3)} / ${stats.etnoBB19.pJointBiasBonf.toFixed(3)}`],
    [`Clean U≤6 (N=${stats.etnoClean.n}, q≥38):`, null],
    ["  ϖ p_unif / p_bias:", `${stats.etnoClean.varpi.pVal.toFixed(3)} / ${stats.etnoClean.varpi.pBiasMC.toFixed(3)}`],
    ["  Pole p_iso / p_ctrl:", `${stats.etnoClean.pole.pIsoMC.toFixed(3)} / ${stats.etnoClean.pole.pCtrlMagMC.toFixed(3)}`],
    ["  JOINT p_bias / Bonf:", `${stats.etnoClean.pJointBias.toFixed(3)} / ${stats.etnoClean.pJointBiasBonf.toFixed(3)}`],
    [`Detached q≥45 (N=${stats.etnoQ45.n}):`, null],
    ["  ϖ ⟨ϖ⟩ / p_bias:", `${stats.etnoQ45.varpi.meanDeg.toFixed(0)}° / ${stats.etnoQ45.varpi.pBiasMC.toFixed(2)}`],
    ["  Pole p_ctrl:", `${stats.etnoQ45.pole.pCtrlMagMC.toFixed(3)}`]
  ];
  let ry = ty + 44;
  for (const [k, v] of rows) {
    if (v === null) {
      svg += `<text x="${tx + 12}" y="${ry}" fill="#fbbf24" font-size="10.5" font-weight="bold">${k}</text>`;
      ry += 17;
    } else {
      svg += `<text x="${tx + 12}" y="${ry}" fill="#94a3b8" font-size="10">${k}</text>`;
      svg += `<text x="${tx + 246}" y="${ry}" text-anchor="end" fill="#f8fafc" font-size="10" font-weight="bold">${v}</text>`;
      ry += 16;
    }
  }
  // Mini legend under pole circle
  let ly2 = ty + 236;
  for (const pv of poleVecs) {
    svg += `<circle cx="${p2x + 34}" cy="${ly2 - 3}" r="3.5" fill="${pv.col}"/>`;
    svg += `<text x="${p2x + 44}" y="${ly2}" fill="#cbd5e1" font-size="9.5">${pv.name}</text>`;
    ly2 += 14;
  }

  // ---- PANEL 3 (BOTTOM LEFT): OBSERVATIONAL SELECTION FUNCTION S(lambda) vs ETNO DISTRIBUTION ----
  const p3x = 22, p3y = 468, p3w = 648, p3h = 408;
  const ctrlR2 = rayleighHarmonic(ctrlDeep.map((o) => o.lonNow), 2);
  svg += `<rect x="${p3x}" y="${p3y}" width="${p3w}" height="${p3h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p3x + p3w / 2}" y="${p3y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">3. Survey Selection Bias S(λ) vs ETNO ϖ &amp; 1-Opp Artifacts</text>`;
  svg += `<text x="${p3x + p3w / 2}" y="${p3y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">Control TNOs (N=${ctrlDeep.length}, r≥38 AU) show 2λ quadrupole R₂=${ctrlR2.R.toFixed(2)}, p${ctrlR2.pVal <= 1e-12 ? "≤10⁻¹²" : "=" + ctrlR2.pVal.toExponential(1)}</text>`;

  const g3x = p3x + 52, g3y = p3y + 66, g3w = p3w - 76, g3h = 250;
  const maxS = Math.max(...sectors.map((s) => s.surveyRatio), 2.6);
  const maxE = Math.max(...sectors.map((s) => s.nBB19 + s.n1opp), 5);
  // Shade Galactic Plane crossings (|b| < 15 deg along P9 track)
  for (let i = 0; i < sectors.length; i++) {
    const s = sectors[i];
    const bw = g3w / 24, bx = g3x + i * bw;
    if (Math.abs(s.galB) < 15) {
      svg += `<rect x="${bx.toFixed(1)}" y="${g3y}" width="${bw.toFixed(1)}" height="${g3h}" fill="#ef4444" fill-opacity="0.11"/>`;
    }
    // Bars for BB19 ETNOs (amber) and 1-opp contaminants (red hatched/translucent stacked)
    const hBB = (s.nBB19 / maxE) * (g3h * 0.85);
    const h1 = (s.n1opp / maxE) * (g3h * 0.85);
    if (s.nBB19 > 0) {
      svg += `<rect x="${(bx + 2).toFixed(1)}" y="${(g3y + g3h - hBB).toFixed(1)}" width="${(bw - 4).toFixed(1)}" height="${hBB.toFixed(1)}" fill="#fbbf24" fill-opacity="0.82" rx="2"/>`;
    }
    if (s.n1opp > 0) {
      svg += `<rect x="${(bx + 2).toFixed(1)}" y="${(g3y + g3h - hBB - h1).toFixed(1)}" width="${(bw - 4).toFixed(1)}" height="${h1.toFixed(1)}" fill="#f43f5e" fill-opacity="0.55" rx="2"/>`;
    }
    if (i % 2 === 0) {
      svg += `<text x="${(bx + bw / 2).toFixed(1)}" y="${g3y + g3h + 15}" text-anchor="middle" fill="#94a3b8" font-size="9.5">${Math.round(s.lon - 7.5)}°</text>`;
    }
  }
  // Overlay smooth line of Survey Density S(lambda)/S_bar (cyan)
  let polyS = "";
  for (let i = 0; i < sectors.length; i++) {
    const s = sectors[i];
    const bw = g3w / 24, xx = g3x + (i + 0.5) * bw;
    const yy = g3y + g3h - (s.surveyRatio / maxS) * g3h;
    polyS += `${xx.toFixed(1)},${yy.toFixed(1)} `;
  }
  svg += `<polyline points="${polyS.trim()}" fill="none" stroke="#38bdf8" stroke-width="2.5"/>`;
  // 1.0x uniform survey dashed line
  const y1x = g3y + g3h - (1.0 / maxS) * g3h;
  svg += `<line x1="${g3x}" y1="${y1x.toFixed(1)}" x2="${g3x + g3w}" y2="${y1x.toFixed(1)}" stroke="#38bdf8" stroke-opacity="0.45" stroke-dasharray="4,3"/>`;
  svg += `<text x="${g3x + 6}" y="${(y1x - 5).toFixed(1)}" fill="#38bdf8" font-size="9.5">Uniform survey S/S̄ = 1.0×</text>`;
  svg += `<text x="${g3x + g3w / 2}" y="${g3y + g3h + 33}" text-anchor="middle" fill="#cbd5e1" font-size="11">Ecliptic Longitude λ / Perihelion Longitude ϖ (°)</text>`;

  // Legend Panel 3
  svg += `<g transform="translate(${p3x + 36}, ${p3y + 372})" font-size="10.5" fill="#cbd5e1">`;
  svg += `<line x1="0" y1="0" x2="18" y2="0" stroke="#38bdf8" stroke-width="2.5"/><text x="24" y="4">Survey Density S(λ)/S̄</text>`;
  svg += `<rect x="160" y="-6" width="12" height="12" fill="#fbbf24" rx="2"/><text x="178" y="4">BB19 ETNO (N=${etnoBB19.length})</text>`;
  svg += `<rect x="300" y="-6" width="12" height="12" fill="#f43f5e" fill-opacity="0.7" rx="2"/><text x="318" y="4">1-Opp (N=${etno1opp.length})</text>`;
  svg += `<rect x="462" y="-6" width="12" height="12" fill="#ef4444" fill-opacity="0.22"/><text x="480" y="4">Galactic Plane (|b|&lt;15°)</text>`;
  svg += `</g>`;

  // ---- PANEL 4 (BOTTOM RIGHT): NOX ORBITAL TRACK, OUR 120.47 DEG² COVERAGE & PRIORITY TARGETS ----
  const p4x = 690, p4y = 468, p4w = 648, p4h = 408;
  svg += `<rect x="${p4x}" y="${p4y}" width="${p4w}" height="${p4h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p4x + p4w / 2}" y="${p4y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">4. Actionable Nox Sky Track (RA vs Dec) &amp; Unscanned Priority Zones</text>`;
  svg += `<text x="${p4x + p4w / 2}" y="${p4y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">BB21 P9 Track (i=16°, Ω=97°) vs track with i=16° (assumed), Ω=${empNode.toFixed(0)}° (BB19 mean-pole node), Galactic Band &amp; ${ourCamps.length} pilot campaigns</text>`;

  const g4x = p4x + 52, g4y = p4y + 66, g4w = p4w - 76, g4h = 200;
  const mapRA = (ra) => g4x + ((((ra % 360) + 360) % 360) / 360) * g4w;
  const mapDec = (dec) => g4y + g4h - ((Math.max(-65, Math.min(45, dec)) + 65) / 110) * g4h;

  // Rubin visibility band (Dec <= +18 deg)
  const yRub = mapDec(18);
  svg += `<rect x="${g4x}" y="${yRub.toFixed(1)}" width="${g4w}" height="${(g4y + g4h - yRub).toFixed(1)}" fill="#38bdf8" fill-opacity="0.05"/>`;
  svg += `<line x1="${g4x}" y1="${yRub.toFixed(1)}" x2="${g4x + g4w}" y2="${yRub.toFixed(1)}" stroke="#38bdf8" stroke-opacity="0.35" stroke-dasharray="4,3"/>`;
  svg += `<text x="${g4x + g4w - 4}" y="${(yRub - 4).toFixed(1)}" text-anchor="end" fill="#38bdf8" font-size="9">Rubin X05 easy horizon (Dec ≤ +18°)</text>`;

  // Grid RA / Dec
  for (let ra = 0; ra <= 360; ra += 60) {
    const xx = g4x + (ra / 360) * g4w;
    svg += `<line x1="${xx.toFixed(1)}" y1="${g4y}" x2="${xx.toFixed(1)}" y2="${g4y + g4h}" stroke="#1e293b"/>`;
    svg += `<text x="${xx.toFixed(1)}" y="${g4y + g4h + 14}" text-anchor="middle" fill="#94a3b8" font-size="9.5">${ra}°</text>`;
  }
  for (const dec of [-60, -30, 0, 30]) {
    const yy = mapDec(dec);
    svg += `<line x1="${g4x}" y1="${yy.toFixed(1)}" x2="${g4x + g4w}" y2="${yy.toFixed(1)}" stroke="#1e293b"/>`;
    svg += `<text x="${g4x - 6}" y="${(yy + 3).toFixed(1)}" text-anchor="end" fill="#94a3b8" font-size="9.5">${dec}°</text>`;
  }

  // Plot Galactic equator (b = 0) dots
  for (let gl = 0; gl < 360; gl += 3) {
    // Convert galactic (gl, 0) to eq using inverse transform
    const l = gl * DEG, raG = 192.85948 * DEG, decG = 27.12825 * DEG, lNCP = 122.93192 * DEG;
    const sinDec = Math.cos(decG) * Math.cos(lNCP - l);
    const dec = Math.asin(Math.max(-1, Math.min(1, sinDec))) * RAD;
    const y = Math.sin(lNCP - l);
    const x = -Math.sin(decG) * Math.cos(lNCP - l);
    const ra = (((raG + Math.atan2(y, x)) * RAD) % 360 + 360) % 360;
    if (dec >= -65 && dec <= 45) {
      svg += `<circle cx="${mapRA(ra).toFixed(1)}" cy="${mapDec(dec).toFixed(1)}" r="4.5" fill="#ef4444" fill-opacity="0.16"/>`;
    }
  }

  // Plot P9 Track (BB21 Ω=97° cyan, empirical-node track purple dashed)
  for (let lon = 0; lon < 360; lon += 3) {
    const eq1 = eclToEq(lon, trackLat(16, 97, lon));
    const eq2 = eclToEq(lon, trackLat(16, empNode, lon));
    svg += `<circle cx="${mapRA(eq1.ra).toFixed(1)}" cy="${mapDec(eq1.dec).toFixed(1)}" r="1.8" fill="#fbbf24"/>`;
    svg += `<circle cx="${mapRA(eq2.ra).toFixed(1)}" cy="${mapDec(eq2.dec).toFixed(1)}" r="1.3" fill="#a855f7" fill-opacity="0.8"/>`;
  }

  // Plot our already-scanned campaigns (Rubin = green rings, DECam = small green dots)
  for (const c of ourCamps) {
    if (!c.center) continue;
    const xx = mapRA(c.center.ra), yy = mapDec(c.center.dec);
    if (c.isRubin) {
      svg += `<circle cx="${xx.toFixed(1)}" cy="${yy.toFixed(1)}" r="5" fill="#38ef7d" fill-opacity="0.35" stroke="#38ef7d" stroke-width="1.3"/>`;
    } else {
      svg += `<circle cx="${xx.toFixed(1)}" cy="${yy.toFixed(1)}" r="2.2" fill="#38ef7d" fill-opacity="0.75"/>`;
    }
  }

  // Highlight TOP 3 unscanned/high-priority Nox aphelion target zones with stars/boxes!
  for (let i = 0; i < 3; i++) {
    const z = topZones[i];
    const xx = mapRA(z.ra), yy = mapDec(z.dec);
    svg += `<circle cx="${xx.toFixed(1)}" cy="${yy.toFixed(1)}" r="9" fill="none" stroke="#f43f5e" stroke-width="2"/>`;
    svg += `<text x="${xx.toFixed(1)}" y="${(yy - 12).toFixed(1)}" text-anchor="middle" fill="#f43f5e" font-size="10" font-weight="bold">#${i + 1}</text>`;
  }

  // Target recommendation table at bottom of Panel 4
  svg += `<rect x="${p4x + 20}" y="${p4y + 292}" width="${p4w - 40}" height="102" rx="8" fill="#131c31" stroke="#38bdf8" stroke-opacity="0.4"/>`;
  svg += `<text x="${p4x + 32}" y="${p4y + 312}" fill="#38bdf8" font-size="11.5" font-weight="bold">TOP-SCORED NOX ZONES (score penalises, does not exclude, |b|&lt;20° and high Dec):</text>`;
  for (let i = 0; i < 4; i++) {
    const z = topZones[i];
    const yy = p4y + 331 + i * 16;
    svg += `<text x="${p4x + 32}" y="${yy}" fill="${i < 2 ? "#fbbf24" : "#cbd5e1"}" font-size="10.5">#${i + 1} λ=${z.lon.toFixed(0)}° (${z.constellation}): RA=${z.ra.toFixed(1)}°, Dec=${z.dec.toFixed(1)}° | |b|=${Math.abs(z.galB).toFixed(0)}° | Survey=${z.surveyRatio}× | RubinOurs=${z.ourRubin} | Score=${z.score}</text>`;
  }

  svg += `</svg>`;
  const svgPath = path.join(__dirname, "results", "mpc_distant_deep_analysis.svg");
  fs.writeFileSync(svgPath, svg);
  console.log(`\nSaved JSON -> ${jsonPath}`);
  console.log(`Saved SVG  -> ${svgPath}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
