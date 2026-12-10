// Ranking of CFHT MegaCam archive areas by the probability that Planet Nine was in the field at the time of observation,
// taking into account what earlier surveys (ZTF, DES, Pan-STARRS) already excluded.
//
// Model:  Brown & Batygin (2021, AJ 162:219) "Planet Nine reference population" v3.0 (CaltechDATA, doi:10.22002/8fjad-x7y61):
//         100 000 synthetic P9 (elements + position + V at JD 2458270.0) with per-member flags ZTF/DES/PS1 = "would have been detected".
//         Members with any flag = 1 are treated as excluded.  Orbits are propagated (2-body Kepler + Earth from low-precision solar theory)
//         to the epoch of every CFHT area; V is rescaled by 5 log10(r*Delta).
// Archive: s_region polygons of CADC ObsCore MegaPrime exposures (cache data/cfht_inventory/ra*_dec-45_45_sr.csv, fetched with --fetch).
//         For every band separately, on an equal-area 3' grid a cell is "covered" if it lies in an exposure polygon (>=60 s);
//         the best window of <= --max-span nights containing >= minN distinct nights (and >= --min-total-s seconds) is taken per cell,
//         cells are merged into areas (8-connected, overlapping windows).
// Usage:  node p9_cfht_ranking.mjs [--fetch] [--fetch-only] [--max-span=7] [--min-total-s=180] [--max-total-s=2880] [--r-depth-720=24.2] [--max-ecl-lat=25]
//                                  [--cpu-h-per-deg2=1] [--bands=g,r,i]
// Output: results/p9_cfht_ranking.json (the .md is written by hand from it / see results/p9_cfht_ranking.md)
// Pure Node, no dependencies.  Downloaded data (data/p9_reference_population/) is parsed only as data.

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { parseCSVLine, parseRegion, inPoly, nightKey, eclLat, galLat } from "./cfht_inventory.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180, EPS = 23.4392911 * DEG;
const TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync";
const A = Object.fromEntries(process.argv.slice(2).map((s) => s.replace(/^--/, "").split("=")).map(([k, v]) => [k, v ?? true]));
const O = {
  maxSpan: +(A["max-span"] ?? 7), minTotalS: +(A["min-total-s"] ?? 180), maxTotalS: +(A["max-total-s"] ?? 2880), r720: +(A["r-depth-720"] ?? 24.2), maxEclLat: +(A["max-ecl-lat"] ?? 25),
  cpuHPerDeg2: +(A["cpu-h-per-deg2"] ?? 1), bands: (A.bands || "g,r,i").split(","), step: 0.05, VminusR: 0.2, minExp: 60,
};
const INV = path.join(__dirname, "data", "cfht_inventory"), POP = path.join(__dirname, "data", "p9_reference_population", "reference_population.csv");
const band = (lamNm) => (lamNm < 400 ? "u" : lamNm < 550 ? "g" : lamNm < 690 ? "r" : lamNm < 830 ? "i" : "z");
const dateOf = (n) => new Date((n + 1 - 40587) * 864e5).toISOString().slice(0, 10);

// ---------------------------------------------------------------- TAP fetch (polite, cached, same query as cfht_inventory.mjs)
async function fetchChunk(r0, r1, file) {
  const adql = `SELECT obs_id, target_name, s_ra, s_dec, s_region, t_min, t_exptime, em_min, em_max FROM ivoa.ObsCore
    WHERE obs_collection='CFHT' AND instrument_name='MegaPrime' AND dataproduct_type='image' AND calib_level=2
      AND s_ra >= ${r0} AND s_ra < ${r1} AND s_dec BETWEEN -45 AND 45`;
  const body = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql }).toString();
  let err;
  for (let att = 1; att <= 3; att++) {
    try {
      const r = await fetch(TAP, { method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body, signal: AbortSignal.timeout(600000) });
      const txt = await r.text();
      if (r.ok && txt.startsWith("obs_id,")) { fs.writeFileSync(file, txt); return; }
      err = `HTTP ${r.status}: ${txt.slice(0, 150)}`;
    } catch (e) { err = e.message; }
    await new Promise((s) => setTimeout(s, 5000 * att));
  }
  throw new Error(`TAP chunk ${r0}-${r1} failed: ${err}`);
}
async function ensureCache() {
  for (let r0 = 0; r0 < 360; r0 += 15) {
    const f = path.join(INV, `ra${r0}-${r0 + 15}_dec-45_45_sr.csv`);
    if (fs.existsSync(f)) continue;
    if (!A.fetch && !A["fetch-only"]) throw new Error(`missing ${f}; run with --fetch`);
    console.log(`fetching RA ${r0}-${r0 + 15} ...`); await fetchChunk(r0, r0 + 15, f);
    await new Promise((s) => setTimeout(s, 3000));
  }
}

// ---------------------------------------------------------------- orbital model
const JD0 = 2458270.0, K = 0.01720209895;
function earthHelio(jd) { // J2000 ecliptic, AU (Meeus low-precision Sun; ~0.0002 AU)
  const T = (jd - 2451545) / 36525, L0 = 280.46646 + 36000.76983 * T, M = (357.52911 + 35999.05029 * T) * DEG, e = 0.016708634 - 0.000042037 * T;
  const C = (1.914602 - 0.004817 * T) * Math.sin(M) + 0.019993 * Math.sin(2 * M) + 0.000289 * Math.sin(3 * M);
  const lam = (L0 + C) * DEG - 0.01397 * DEG * (T * 100) /* precession to J2000 */, nu = M + C * DEG, R = 1.000001018 * (1 - e * e) / (1 + e * Math.cos(nu));
  const sl = lam + Math.PI; // Earth = -Sun
  return [R * Math.cos(sl), R * Math.sin(sl), 0];
}
function kepler(E0, M, e) { let E = e < 0.8 ? M : Math.PI; for (let k = 0; k < 30; k++) { const d = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E)); E -= d; if (Math.abs(d) < 1e-12) break; } return E; }
function precompute(p) { // rotation matrix perifocal -> ecliptic
  const i = p.inc * DEG, O = p.Omega * DEG, w = (p.varpi - p.Omega) * DEG;
  const cO = Math.cos(O), sO = Math.sin(O), ci = Math.cos(i), si = Math.sin(i), cw = Math.cos(w), sw = Math.sin(w);
  p.P = [cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si]; p.Q = [-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si];
  p.n = K / Math.pow(p.a, 1.5); p.b = Math.sqrt(1 - p.e * p.e);
}
function ephem(p, jd, ea) { // -> {ra, dec, r, d}
  const M = (p.M * DEG + p.n * (jd - JD0)) % (2 * Math.PI), E = kepler(0, M, p.e);
  const x = p.a * (Math.cos(E) - p.e), y = p.a * p.b * Math.sin(E);
  const X = p.P[0] * x + p.Q[0] * y - ea[0], Y = p.P[1] * x + p.Q[1] * y - ea[1], Z = p.P[2] * x + p.Q[2] * y - ea[2];
  const r = Math.hypot(p.P[0] * x + p.Q[0] * y, p.P[1] * x + p.Q[1] * y, p.P[2] * x + p.Q[2] * y), d = Math.hypot(X, Y, Z);
  const ce = Math.cos(EPS), se = Math.sin(EPS), xe = X, ye = Y * ce - Z * se, ze = Y * se + Z * ce;
  return { ra: ((Math.atan2(ye, xe) / DEG) + 360) % 360, dec: Math.asin(ze / d) / DEG, r, d };
}
function loadPop() {
  const lines = fs.readFileSync(POP, "utf8").split(/\r?\n/).filter((l) => l && !l.startsWith("#"));
  const hdr = lines[0].split(",").map((s) => s.trim()), pop = [];
  for (const l of lines.slice(1)) {
    const v = l.split(",").map(Number), o = Object.fromEntries(hdr.map((h, i) => [h, v[i]]));
    const p = { a: o.a, e: o.e, inc: o.inc, varpi: o.varpi, Omega: o.Omega, M: o.M, ra0: o.ra, dec0: o.dec, R0: o.R, V0: o.V, ex: o.ZTF || o.DES || o.PS1 ? 1 : 0, ztf: o.ZTF, des: o.DES, ps1: o.PS1 };
    precompute(p); pop.push(p);
  }
  return pop;
}

// ---------------------------------------------------------------- archive -> cells
const ST = O.step, rowOf = (dec) => Math.floor((dec + 90) / ST), rowDec = (j) => -90 + (j + 0.5) * ST;
const dra = (j) => ST / Math.cos(rowDec(j) * DEG), cellKey = (j, i) => j * 20000 + i;
const cellArea = ST * ST;

function loadExposures() {
  const out = [];
  for (let r0 = 0; r0 < 360; r0 += 15) {
    const lines = fs.readFileSync(path.join(INV, `ra${r0}-${r0 + 15}_dec-45_45_sr.csv`), "utf8").trim().split(/\r?\n/), hdr = parseCSVLine(lines[0]);
    for (const l of lines.slice(1)) {
      const v = parseCSVLine(l), o = {}; hdr.forEach((h, i) => (o[h] = v[i]));
      const ra = +o.s_ra, dec = +o.s_dec, exp = +o.t_exptime, mjd = +o.t_min + exp / 172800;
      if (!(exp >= O.minExp) || !Number.isFinite(mjd) || Math.abs(eclLat(ra, dec)) > O.maxEclLat) continue;
      const b = band(((+o.em_min + +o.em_max) / 2) * 1e9);
      if (!O.bands.includes(b)) continue;
      out.push({ ra, dec, exp, mjd, night: nightKey(mjd), b, sreg: o.s_region });
    }
  }
  return out;
}
// cheap prefilter: keep an exposure only if, within ~1.5 deg of it, another night <= maxSpan days apart was observed in the same band
// (coarse on purpose: dithers/offsets between nights are ~0.5 deg; the exact test is the per-cell window below)
function prefilter(exps) {
  const H = 1.5, hash = new Map(), kk = (e) => [Math.floor(e.dec / H), Math.floor((e.ra * Math.cos(e.dec * DEG)) / H)];
  for (const e of exps) { const [y, x] = kk(e), k = `${e.b},${y},${x}`; (hash.get(k) || hash.set(k, new Set()).get(k)).add(e.night); }
  return exps.filter((e) => {
    const [y, x] = kk(e);
    for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) for (const n of hash.get(`${e.b},${y + dy},${x + dx}`) || []) if (n !== e.night && Math.abs(n - e.night) <= O.maxSpan) return true;
    return false;
  });
}
function bestWindow(ns, W) { // ns: sorted [{n, s}] -> best window (max #nights, then total exposure)
  let best = null;
  for (let s = 0; s < ns.length; s++) {
    let e = s, tot = 0; while (e + 1 < ns.length && ns[e + 1].n - ns[s].n <= W) e++;
    for (let k = s; k <= e; k++) tot += ns[k].s;
    const cnt = e - s + 1;
    if (!best || cnt > best.cnt || (cnt === best.cnt && tot > best.tot)) best = { cnt, tot, a: ns[s].n, b: ns[e].n };
  }
  return best;
}
function buildCells(exps, b) { // -> Map key -> {cnt, tot, a, b} for cells with >= 2 nights in a window
  const res = new Map(), SL = 10, E = exps.filter((e) => e.b === b);
  for (let s0 = 0; s0 < 360; s0 += SL) {
    const cells = new Map();
    for (const e of E) {
      const dd = ((e.ra - s0 - SL / 2 + 540) % 360) - 180; if (Math.abs(dd) > SL / 2 + 1.8) continue;
      const seen = new Set();
      for (const poly of parseRegion(e.sreg)) {
        const r0 = poly[0][0], ras = poly.map((v) => ((v[0] - r0 + 540) % 360) - 180 + r0), decs = poly.map((v) => v[1]);
        const dMin = Math.min(...decs), dMax = Math.max(...decs), rMin = Math.min(...ras), rMax = Math.max(...ras);
        for (let j = rowOf(dMin); rowDec(j) <= dMax; j++) {
          if (rowDec(j) < dMin) continue;
          const d = rowDec(j), w = dra(j);
          for (let i = Math.floor(rMin / w); (i + 0.5) * w <= rMax; i++) {
            const ra = (((i + 0.5) * w) % 360 + 360) % 360; if (ra < s0 || ra >= s0 + SL) continue;
            if (!inPoly(ra, d, poly)) continue;
            const iw = Math.floor(ra / w), k = cellKey(j, iw);
            if (seen.has(k)) continue; seen.add(k);
            let c = cells.get(k); if (!c) cells.set(k, (c = []));
            const last = c.find((x) => x.n === e.night);
            if (last) last.s += e.exp; else c.push({ n: e.night, s: e.exp });
          }
        }
      }
    }
    for (const [k, c] of cells) {
      if (c.length < 2) continue;
      c.sort((x, y) => x.n - y.n);
      const w = bestWindow(c, O.maxSpan);
      if (w.cnt >= 2) res.set(k, w);
    }
  }
  return res;
}

// ---------------------------------------------------------------- areas = connected components of qualifying cells
function neighbours(j, i) {
  const out = [], ra = ((i + 0.5) * dra(j)) % 360;
  for (let dj = -1; dj <= 1; dj++) {
    const jj = j + dj, w = dra(jj), i0 = Math.floor(ra / w);
    for (let di = -1; di <= 1; di++) if (dj || di) out.push(cellKey(jj, i0 + di)); // i0+di also covers same row (di=+-1)
  }
  return out;
}
const rLim = (totS) => O.r720 + 1.25 * Math.log10(Math.min(totS, O.maxTotalS) / 720); // r-equivalent depth; sqrt(t) gain for a shift-and-stack
function makeAreas(cells, b, minN) {
  const q = new Map();
  for (const [k, w] of cells) if (w.cnt >= minN && w.tot >= O.minTotalS) q.set(k, w);
  const seen = new Set(), areas = [];
  for (const [k0] of q) {
    if (seen.has(k0)) continue;
    seen.add(k0);
    const st = [k0], ks = [];
    while (st.length) {
      const k = st.pop(); ks.push(k);
      const w = q.get(k), j = Math.floor(k / 20000), i = k - j * 20000;
      for (const kk of neighbours(j, i)) {
        const u = q.get(kk);
        if (u && !seen.has(kk) && u.a <= w.b && w.a <= u.b) { seen.add(kk); st.push(kk); }
      }
    }
    areas.push({ band: b, minN, keys: ks, q });
  }
  return areas;
}
function describe(A_) {
  let c5 = 0, a0 = 1e9, b1 = -1e9, sumMid = 0, deg2 = 0, cnt3 = 0, rr = [], tots = [], raS = 0, raC = 0, decS = 0, rMin = [1e9, 1e9], jMin = 1e9, jMax = -1e9, ras = [];
  const nights = new Set(), cnts = [];
  for (const k of A_.keys) {
    const w = A_.q.get(k), j = Math.floor(k / 20000), i = k - j * 20000, ra = ((i + 0.5) * dra(j)) % 360, dec = rowDec(j);
    a0 = Math.min(a0, w.a); b1 = Math.max(b1, w.b); sumMid += (w.a + w.b) / 2; deg2 += cellArea; if (w.cnt >= 3) cnt3++; if (w.b - w.a <= 5) c5++;
    rr.push(rLim(w.tot)); tots.push(w.tot); cnts.push(w.cnt);
    raS += Math.cos(ra * DEG); raC += Math.sin(ra * DEG); decS += dec; jMin = Math.min(jMin, j); jMax = Math.max(jMax, j); ras.push(ra);
  }
  const n = A_.keys.length, med = (x) => x.slice().sort((p, q) => p - q)[x.length >> 1];
  const raCen = ((Math.atan2(raC, raS) / DEG) + 360) % 360;
  const rel = ras.map((r) => ((r - raCen + 540) % 360) - 180);
  Object.assign(A_, {
    fracCellsSpan5d: +(c5 / A_.keys.length).toFixed(2),
    deg2: n * cellArea, deg2ge3: cnt3 * cellArea, nights: [dateOf(a0), dateOf(b1)], spanDays: b1 - a0, epochMjd: sumMid / n + 1.4, // night key + 1.4 d ~ local midnight at Maunakea (UT ~ 10 h)
    ra: +raCen.toFixed(2), dec: +(decS / n).toFixed(2), raMin: +((raCen + Math.min(...rel) + 360) % 360).toFixed(2), raMax: +((raCen + Math.max(...rel) + 360) % 360).toFixed(2),
    decMin: +(rowDec(jMin) - ST / 2).toFixed(2), decMax: +(rowDec(jMax) + ST / 2).toFixed(2), rLimMed: +med(rr).toFixed(2), medTotS: Math.round(med(tots)), medNights: med(cnts),
  });
  A_.eclLat = +eclLat(A_.ra, A_.dec).toFixed(1); A_.galLat = +galLat(A_.ra, A_.dec).toFixed(1);
}

// ---------------------------------------------------------------- P9 mass inside areas
const epochCache = new Map();
function popAt(pop, mjd) { // positions at ~5-day binned epoch
  const jdb = Math.round((mjd + 2400000.5) / 5) * 5, hit = epochCache.get(jdb);
  if (hit) return hit;
  const ea = earthHelio(jdb), ra = new Float32Array(pop.length), dec = new Float32Array(pop.length), V = new Float32Array(pop.length);
  for (let m = 0; m < pop.length; m++) {
    const p = pop[m], e = ephem(p, jdb, ea);
    ra[m] = e.ra; dec[m] = e.dec; V[m] = p.V0 + 5 * Math.log10((e.r * e.d) / p.rd0);
  }
  const o = { ra, dec, V }; epochCache.set(jdb, o); if (epochCache.size > 40) epochCache.delete(epochCache.keys().next().value);
  return o;
}
function massOf(pop, area, restrictBox) {
  const pos = popAt(pop, area.epochMjd), keyset = new Set(area.keys); let nPrior = 0, nAlive = 0, nAliveFaint = 0;
  const cellLim = new Map(); // r-limit per cell -> V limit
  for (let m = 0; m < pop.length; m++) {
    const ra = pos.ra[m], dec = pos.dec[m], j = rowOf(dec), k = cellKey(j, Math.floor(ra / dra(j)));
    if (!keyset.has(k)) continue;
    if (restrictBox && !(ra >= restrictBox.raMin && ra <= restrictBox.raMax && dec >= restrictBox.decMin && dec <= restrictBox.decMax)) continue;
    const Vlim = rLim(area.q.get(k).tot) + O.VminusR;
    if (pos.V[m] > Vlim) continue;
    nPrior++;
    if (!pop[m].ex) { nAlive++; if (pos.V[m] > 21) nAliveFaint++; }
  }
  return { nPrior, nAlive, nAliveFaint };
}

async function main() {
  await ensureCache();
  if (A["fetch-only"]) return;
  const t0 = Date.now(), pop = loadPop();
  // validate the propagator against the epoch positions shipped with the population
  const ea0 = earthHelio(JD0); let worst = 0, dV = 0;
  for (const p of pop) { const e = ephem(p, JD0, ea0); p.rd0 = e.r * e.d; worst = Math.max(worst, Math.hypot((((e.ra - p.ra0 + 540) % 360) - 180) * Math.cos(p.dec0 * DEG), e.dec - p.dec0)); dV = Math.max(dV, Math.abs(e.r - p.R0)); }
  const popAlive = pop.filter((p) => !p.ex).length;
  console.log(`P9 population ${pop.length}, not excluded by ZTF/DES/PS1: ${popAlive} (${(100 * popAlive / pop.length).toFixed(1)}%); propagator check at epoch: max position residual ${worst.toFixed(4)} deg, max |dR| ${dV.toFixed(3)} AU`);
  let exps = loadExposures(); console.log(`exposures (>=${O.minExp}s, ${O.bands}, |beta|<=${O.maxEclLat}): ${exps.length}`);
  exps = prefilter(exps); console.log(`after multi-night pointing prefilter: ${exps.length}`);
  const all = { 3: [], 2: [] };
  for (const b of O.bands) {
    const cells = buildCells(exps, b); console.log(`band ${b}: ${cells.size} cells with >=2 nights (${(cells.size * cellArea).toFixed(1)} deg2)  [${((Date.now() - t0) / 1000).toFixed(0)} s]`);
    for (const minN of [3, 2]) for (const ar of makeAreas(cells, b, minN)) { describe(ar); all[minN].push(ar); }
  }
  const out = { generated: new Date().toISOString(), options: O, population: { n: pop.length, notExcluded: popAlive, propagatorCheck: { maxPosResidualDeg: +worst.toFixed(4), maxDRAU: +dV.toFixed(3) } }, rankings: {} };
  for (const minN of [3, 2]) {
    const list = all[minN].filter((a) => a.deg2 >= 0.1);
    for (const a of list) {
      const m = massOf(pop, a); Object.assign(a, m);
      a.massPct = +(100 * m.nAlive / popAlive).toFixed(4); a.priorPct = +(100 * m.nPrior / pop.length).toFixed(4);
      a.sigmaPct = +(100 * Math.sqrt(Math.max(m.nAlive, 1)) / popAlive).toFixed(4);
      a.massPerDeg2 = +(a.massPct / a.deg2).toFixed(5); a.cpuH = +(a.deg2 * O.cpuHPerDeg2).toFixed(2); a.massPerCpuH = +(a.massPct / a.cpuH).toFixed(5);
      a.multiNightMinN = minN;
    }
    list.sort((x, y) => y.massPct - x.massPct || y.deg2 - x.deg2);
    const sky = new Set(); // sky cells already covered by higher-ranked areas (any band/epoch)
    for (const a of list) { a.overlapFrac = +(a.keys.filter((k) => sky.has(k)).length / a.keys.length).toFixed(2); a.scanC5d = a.fracCellsSpan5d >= 0.5; a.keys.forEach((k) => sky.add(k)); }
    out.rankings[minN === 3 ? "ge3nights" : "ge2nights"] = list.map((a, i) => { const { keys, q, ...r } = a; r.rank = i + 1; r.keys = undefined; return r; });
    out["_" + minN] = list;
  }
  // 2015 belt for comparison
  const box = { raMin: 75.5, raMax: 90.5, decMin: 9, decMax: 14.75 }, belt = [];
  for (const a of out._3) {
    if (!(a.epochMjd > 57300 && a.epochMjd < 57320)) continue;
    const m = massOf(pop, a, box);
    if (m.nPrior || m.nAlive) belt.push({ band: a.band, nights: a.nights, areaDeg2: a.deg2, ...m });
  }
  const beltCells = [];
  for (const a of out._3) if (a.epochMjd > 57300 && a.epochMjd < 57320 && a.raMin < 90.6 && a.raMax > 75.4 && a.decMin < 14.8 && a.decMax > 9) {
    let n = 0; for (const k of a.keys) { const j = Math.floor(k / 20000), i = k - j * 20000, ra = ((i + 0.5) * dra(j)) % 360, d = rowDec(j); if (ra >= box.raMin && ra <= box.raMax && d >= box.decMin && d <= box.decMax) n++; }
    const m = massOf(pop, a, box); beltCells.push({ band: a.band, nights: a.nights, deg2InBox: +(n * cellArea).toFixed(2), rank: out.rankings.ge3nights.find((r) => r.ra === a.ra && r.dec === a.dec && r.band === a.band)?.rank, massPctInBox: +(100 * m.nAlive / popAlive).toFixed(4), nAliveInBox: m.nAlive, rLimMed: a.rLimMed });
  }
  out.belt2015 = { box, areasOverlapping: beltCells };
  delete out._3; delete out._2;
  fs.writeFileSync(path.join(__dirname, "results", "p9_cfht_ranking.json"), JSON.stringify(out, (k, v) => (k === "keys" ? undefined : v)));
  writeMd(out);
  console.log(`done in ${((Date.now() - t0) / 1000).toFixed(0)} s`);
  for (const [nm, l] of Object.entries(out.rankings)) { console.log(nm); console.table(l.slice(0, 15).map((a) => ({ rank: a.rank, band: a.band, ra: a.ra, dec: a.dec, n: a.nights.join(".."), deg2: +a.deg2.toFixed(1), r: a.rLimMed, nAlive: a.nAlive, massPct: a.massPct, perDeg2: a.massPerDeg2 }))); }
  console.log(JSON.stringify(out.belt2015, null, 1));
}

function writeMd(out) {
  const R = out.rankings, f = (x, d = 2) => (+x).toFixed(d), row = (a, i) => `| ${i} | ${a.band} | ${f(a.ra, 1)} / ${f(a.dec, 1)} | ${a.nights[0]}..${a.nights[1].slice(5)} (${a.medNights} n, ${a.spanDays} d) | ${f(a.deg2, 1)} | ${a.rLimMed} | ${a.nAlive} | ${f(a.massPct, 3)} +-${f(a.sigmaPct, 3)} | ${f(a.massPerDeg2, 4)} | ${a.overlapFrac} | ${f(a.galLat, 0)} |`;
  const head = "| # | band | RA / Dec | nights (best <=7 d window) | deg2 | r_lim | N P9 | P9 mass % | % per deg2 | overlap w/ higher | b deg |\n|---|---|---|---|---|---|---|---|---|---|---|";
  const indep = (l) => l.filter((a) => a.overlapFrac < 0.5);
  const t3 = indep(R.ge3nights), t2 = indep(R.ge2nights), byD = t3.filter((a) => a.deg2 >= 1).sort((x, y) => y.massPerDeg2 - x.massPerDeg2);
  const b = out.belt2015.areasOverlapping[0];
  const md = `# P9 x CFHT MegaCam: ranking of multi-night areas by the probability of Planet Nine being in the field

Generated by p9_cfht_ranking.mjs (${out.generated.slice(0, 10)}). Full table: results/p9_cfht_ranking.json (${R.ge3nights.length} areas with >=3 nights, ${R.ge2nights.length} with >=2 nights).
"P9 mass %" = share of the not-yet-excluded reference population (${out.population.notExcluded} of ${out.population.n} members with ZTF=DES=PS1=0) whose propagated position at the epoch lies in cells of the area AND whose V is brighter than the area's V limit. +-1 sigma is Poisson only. "overlap" = fraction of the area's cells already covered by a higher-ranked area (other band/epoch of the same sky); tables below list only areas with overlap < 0.5.

Summed mass of all independent (overlap<0.5) >=3-night areas: ${f(t3.reduce((x, a) => x + a.massPct, 0), 2)}% (>=2-night: ${f(t2.reduce((x, a) => x + a.massPct, 0), 2)}%), (upper bounds if overlaps between epochs were ignored; all CFHT multi-night data in |beta|<=${O.maxEclLat}); areas at |b| < ~5 deg (Galactic plane, crowded) are not penalised.\n\n## Top 15, >=3 nights within <=7 d (Scan C candidates; \`scanC5d\` flag in JSON = most cells within <=5 d)
${head}
${t3.slice(0, 15).map((a, i) => row(a, i + 1)).join("\n")}

## Top 10 by P9 mass per deg2 (>=3 nights, area >= 1 deg2; cost ~ deg2, so also mass per CPU-h up to the constant ${O.cpuHPerDeg2} CPU-h/deg2 assumed)
${head}
${byD.slice(0, 10).map((a, i) => row(a, i + 1)).join("\n")}

## Top 10, >=2 nights within <=7 d (Scan B only)
${head}
${t2.slice(0, 10).map((a, i) => row(a, i + 1)).join("\n")}

## Current 2015 belt (RA 75.5-90.5, Dec 9-14.75, 2015-10-15/18/19)
${b ? `Found as r-band area RA/Dec centre ${R.ge3nights.find((a) => a.rank === b.rank)?.ra}/${R.ge3nights.find((a) => a.rank === b.rank)?.dec}, ${b.deg2InBox} deg2 inside the box, r_lim ~ ${b.rLimMed}; P9 mass inside the box ${b.massPctInBox}% (N=${b.nAliveInBox}); the whole area ranks #${b.rank} of ${R.ge3nights.length} in the >=3-night list (${R.ge3nights[b.rank - 1].massPct}%).` : "not found"}

## Assumptions and approximations
- Population: Brown & Batygin 2021 reference population v3.0 (CaltechDATA 8fjad-x7y61, doi:10.22002/8fjad-x7y61), used as shipped; 78.3% of members are flagged detected by ZTF (Brown & Batygin 2022), DES (Belyakov et al. 2022) or Pan-STARRS (Brown, Holman & Batygin 2023/24) and treated as excluded. The flags refer to the epoch JD 2458270 (2018); positions move ~0.03 deg/yr, so a member excluded in 2018 is assumed to stay excluded at the CFHT epoch.
- Propagation: heliocentric 2-body Kepler from the J2000 osculating elements + Earth from a low-precision solar theory (~0.0002 AU); no barycentre correction, no aberration/light time. Check at the shipped epoch: median position residual ~0.015 deg (<1'), max ${out.population.propagatorCheck.maxPosResidualDeg} deg (~6'), i.e. small compared with the ~1 deg MegaCam field. V rescaled as V0 + 5 log10(r*Delta / r0*Delta0), phase angle ignored.
- Archive: CADC ObsCore MegaPrime calib_level 2 images, exposure >= 60 s, bands g/r/i by mean wavelength, |ecliptic latitude| <= ${O.maxEclLat} deg of the exposure centre, Dec -45..45; footprints are the s_region polygons (full mosaic outline, chip gaps not removed) sampled on a 3' equal-area grid; bands are never mixed. Nights by Maunakea local noon (nightKey of cfht_inventory.mjs). A cell needs >= ${O.minTotalS} s total in the window.
- Window per cell: the window of <= ${O.maxSpan} nights span containing the most distinct nights; areas are 8-connected cells with overlapping windows, so an area's total span can exceed 7 d (see fracCellsSpan5d in JSON).
- Depth (not measured!): r_lim = ${O.r720} + 1.25 log10(T/720 s), T = summed exposure time of the window (capped at ${O.maxTotalS} s), i.e. the stated pipeline depth of 24.0-24.4 at 12x60 s with a sqrt(t) gain; same for g and i (no colour/sky/seeing corrections); V_lim = r_lim + ${O.VminusR} (solar colour). Real depth varies with seeing and moon.
- Not modelled: stacking efficiency along the actual P9 motion, crowding near the Galactic plane (low |b| areas are not penalised), other past surveys not in the flags (e.g. DECaLS/Legacy, CFHT itself), possible earlier CFHT searches. Mass is an unnormalised-by-coverage prior: the same sky observed in several campaigns appears several times (use the overlap column).
- Cost: no measured CPU cost per deg2 in the repo; cost is assumed proportional to area (${O.cpuHPerDeg2} CPU-h/deg2, option --cpu-h-per-deg2), so mass/CPU-h ranks like mass/deg2.
- Poisson noise: areas with N < ~30 members have > 18% relative error; differences between neighbours in the table are mostly not significant.
`;
  fs.writeFileSync(path.join(__dirname, "results", "p9_cfht_ranking.md"), md);
}
main().catch((e) => { console.error(e.stack || e.message); process.exit(1); });
