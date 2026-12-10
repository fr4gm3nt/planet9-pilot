// CFHT MegaCam archive inventory for slow-mover (Planet Nine) searches.
// Queries CADC ObsCore for calibrated MegaPrime exposures, groups them into ~1 deg fields and rates each field by:
//   motionNights : nights with >=3 exposures (>=60 s) spanning >=1.5 h  (intra-night motion, ~0.3"/h at 500 AU)
//   epochYears   : distinct years with >=2 exposures in one night        (cross-year differencing; P9 moves arcmin/yr)
// Usage:
//   node cfht_inventory.mjs [--ra-min=0 --ra-max=360 --dec-min=-45 --dec-max=45 --max-ecl-lat=20] [--name=ecliptic20] [--refresh]
//     [--coverage [--year=2015]]   true multi-night overlap from s_region polygons (1' grid) -> results/cfht_coverage_<name>.json
//     [--min-exp=60] [--motion-min-exps=3] [--motion-min-span-h=1.5] [--epoch-min-exps=2] [--pair-max-days=30]
// NOTE: pairedNights / areaPairedDeg2 are field-CENTRE heuristics (1 deg clusters, dither and chip gaps ignored) and overstate overlap;
// use --coverage for the real per-cell number of distinct nights.
// Raw TAP chunks are cached in data/cfht_inventory/, summary goes to results/cfht_inventory_<name>.json.

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;
const TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync";
const MK_LON = -155.47; // Maunakea
const EPS = 23.4392911 * DEG;

export function parseCSVLine(l) {
  const o = []; let c = "", q = false;
  for (const ch of l) { if (ch === '"') q = !q; else if (ch === "," && !q) { o.push(c); c = ""; } else c += ch; }
  o.push(c); return o;
}
export const nightKey = (mjd) => Math.floor(mjd + MK_LON / 360 - 0.5); // local-noon boundary
export const eclLat = (ra, dec) => Math.asin(Math.sin(dec * DEG) * Math.cos(EPS) - Math.cos(dec * DEG) * Math.sin(EPS) * Math.sin(ra * DEG)) / DEG;
export const galLat = (ra, dec) => Math.asin(Math.sin(dec * DEG) * Math.sin(27.12825 * DEG) + Math.cos(dec * DEG) * Math.cos(27.12825 * DEG) * Math.cos((ra - 192.85948) * DEG)) / DEG;
const band = (lamNm) => (lamNm < 400 ? "u" : lamNm < 550 ? "g" : lamNm < 690 ? "r" : lamNm < 830 ? "i" : "z");
export const DEFAULTS = { minExp: 60, motionMinExps: 3, motionMinSpanH: 1.5, epochMinExps: 2, pairMaxDays: 30 };
const yearOf = (k) => new Date((k + 1 - 40587) * 864e5).getUTCFullYear();

async function tapChunk(raMin, raMax, decMin, decMax, cacheFile, refresh) {
  if (!refresh && fs.existsSync(cacheFile)) return fs.readFileSync(cacheFile, "utf8");
  const adql = `SELECT obs_id, target_name, s_ra, s_dec, s_region, t_min, t_exptime, em_min, em_max FROM ivoa.ObsCore
    WHERE obs_collection='CFHT' AND instrument_name='MegaPrime' AND dataproduct_type='image' AND calib_level=2
      AND s_ra >= ${raMin} AND s_ra < ${raMax} AND s_dec BETWEEN ${decMin} AND ${decMax}`;
  const body = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql }).toString();
  let lastErr;
  for (let att = 1; att <= 3; att++) {
    try {
      const r = await fetch(TAP, { method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body, redirect: "follow", signal: AbortSignal.timeout(300000) });
      const txt = await r.text();
      if (r.ok && txt.startsWith("obs_id,")) { fs.writeFileSync(cacheFile, txt); return txt; }
      lastErr = `HTTP ${r.status}: ${txt.slice(0, 200)}`;
    } catch (e) { lastErr = e.message; }
    await new Promise((res) => setTimeout(res, 3000 * att));
  }
  throw new Error(`CADC TAP chunk RA ${raMin}-${raMax} failed: ${lastErr}`); // never treat a failed chunk as "no data"
}

export function summarize(exps, o = DEFAULTS) {
  // Greedy clustering within 0.5 deg using a 0.5 deg spatial hash (MegaCam FOV ~1 deg; dithers stay in one field).
  const fields = [], hash = new Map();
  const cell = (ra, dec) => [Math.floor(dec / 0.5), Math.floor((ra * Math.cos(dec * DEG)) / 0.5)];
  for (const e of exps) {
    const [cy, cx] = cell(e.ra, e.dec);
    let f = null;
    for (let dy = -1; dy <= 1 && !f; dy++) for (let dx = -1; dx <= 1 && !f; dx++)
      for (const g of hash.get(`${cy + dy},${cx + dx}`) || [])
        if (Math.hypot(((((g.ra - e.ra + 540) % 360) - 180) * Math.cos(g.dec * DEG)), g.dec - e.dec) < 0.5) { f = g; break; }
    if (!f) { f = { ra: e.ra, dec: e.dec, e: [] }; fields.push(f); const k = `${cy},${cx}`; (hash.get(k) || hash.set(k, []).get(k)).push(f); }
    f.e.push(e);
  }
  return fields.map((f) => {
    const nights = new Map();
    for (const e of f.e) { if (e.exp < o.minExp) continue; const k = nightKey(e.mjd); (nights.get(k) || nights.set(k, []).get(k)).push(e); }
    const motion = [], epochYears = new Set();
    for (const [k, es] of nights) {
      if (es.length >= o.epochMinExps) epochYears.add(yearOf(k));
      const t = es.map((e) => e.mjd).sort((a, b) => a - b);
      const spanH = (t.at(-1) - t[0]) * 24;
      if (es.length >= o.motionMinExps && spanH >= o.motionMinSpanH) motion.push({ night: k, year: yearOf(k), n: es.length, spanH: +spanH.toFixed(2), bands: [...new Set(es.map((e) => e.b))].join(""), medExp: es.map((e) => e.exp).sort((a, b) => a - b)[es.length >> 1] });
    }
    motion.sort((a, b) => a.night - b.night);
    const pairedNights = motion.filter((g) => motion.some((h) => h !== g && Math.abs(h.night - g.night) <= o.pairMaxDays)).length;
    return {
      ra: +f.ra.toFixed(2), dec: +f.dec.toFixed(2), eclLat: +eclLat(f.ra, f.dec).toFixed(1), galLat: +galLat(f.ra, f.dec).toFixed(1),
      nExp: f.e.length, motionNights: motion.length, pairedNights, motionYears: [...new Set(motion.map((m) => m.year))],
      epochYears: [...epochYears].sort(), bands: [...new Set(f.e.map((e) => e.b))].join(""),
      targets: [...new Set(f.e.map((e) => e.tgt))].slice(0, 4), motion,
    };
  });
}

export function centreAreaDeg2(fields, pred) {
  // Union sky area on a 0.1 deg grid, MegaCam footprint ~0.96 x 0.94 deg around each qualifying field centre.
  const s = new Set();
  for (const f of fields.filter(pred)) for (let dy = -4; dy <= 4; dy++) for (let dx = -4; dx <= 4; dx++) {
    const dec = f.dec + dy * 0.1; s.add(`${Math.round(dec * 10)},${Math.round(((f.ra + (dx * 0.1) / Math.cos(dec * DEG)) * Math.cos(dec * DEG)) * 10)}`);
  }
  return +(s.size * 0.01).toFixed(1); // field-centre footprint: ignores dither spread and chip gaps (see --coverage)
}

// "Polygon ICRS ra dec ra dec ..." (possibly several / Union) -> [[[ra,dec],...], ...]
export function parseRegion(str) {
  return (str || "").split(/polygon/i).slice(1).map((p) => {
    const n = p.replace(/[^0-9eE+.\- ]/g, " ").trim().split(/\s+/).map(Number).filter(Number.isFinite);
    const v = []; for (let i = 0; i + 1 < n.length; i += 2) v.push([n[i], n[i + 1]]);
    return v;
  }).filter((v) => v.length >= 3);
}
// Point in polygon in a local flat frame (RA offset wrapped around the point, scaled by cos(dec)); fine for ~1 deg polygons.
export function inPoly(ra, dec, poly) {
  const c = Math.cos(dec * DEG), X = (r) => ((((r - ra) % 360) + 540) % 360 - 180) * c;
  let ins = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [xi, yi] = [X(poly[i][0]), poly[i][1] - dec], [xj, yj] = [X(poly[j][0]), poly[j][1] - dec];
    if ((yi > 0) !== (yj > 0) && 0 < ((xj - xi) * (0 - yi)) / (yj - yi) + xi) ins = !ins;
  }
  return ins;
}
// exps: {sreg, mjd, exp}. A cell counts for a night if its centre lies in any polygon of any exposure of that night.
// Returns {cells: Map(key -> Set(nights)), step, cosC, ra0, dec0, nx, ny}; cell area = stepRA*step*cos(dec).
export function nightGrid(exps, box, { step = 1 / 60, minExp = 60 } = {}) {
  const cosC = Math.cos(((box.decMin + box.decMax) / 2) * DEG), sr = step / cosC, cells = new Map();
  for (const e of exps) {
    if (e.exp < minExp) continue;
    const night = nightKey(e.mjd);
    for (const poly of parseRegion(e.sreg)) {
      const ras = poly.map((v) => ((v[0] - poly[0][0] + 540) % 360) - 180 + poly[0][0]), decs = poly.map((v) => v[1]);
      const dMin = Math.max(box.decMin, Math.min(...decs)), dMax = Math.min(box.decMax, Math.max(...decs));
      const rMin = Math.max(box.raMin, Math.min(...ras)), rMax = Math.min(box.raMax, Math.max(...ras));
      for (let j = Math.floor((dMin - box.decMin) / step); box.decMin + (j + 0.5) * step <= dMax; j++) {
        const dec = box.decMin + (j + 0.5) * step;
        for (let i = Math.floor((rMin - box.raMin) / sr); box.raMin + (i + 0.5) * sr <= rMax; i++) {
          const ra = box.raMin + (i + 0.5) * sr, k = `${j},${i}`;
          const ns = cells.get(k);
          if (ns?.has(night)) continue;
          if (inPoly(ra, dec, poly)) (ns || cells.set(k, new Set()).get(k)).add(night);
        }
      }
    }
  }
  return { cells, step, sr, box };
}
export function coverage({ cells, step, sr, box }, minN = 2) {
  const area = (j) => sr * step * Math.cos((box.decMin + (j + 0.5) * step) * DEG);
  const tot = { ge1: 0, ge2: 0, ge3: 0 }, seen = new Set(), regions = [];
  for (const [k, ns] of cells) {
    const [j, i] = k.split(",").map(Number), a = area(j);
    tot.ge1 += a; if (ns.size >= 2) tot.ge2 += a; if (ns.size >= 3) tot.ge3 += a;
  }
  for (const [k0, n0] of cells) { // 8-connected components of cells with >=minN nights
    if (n0.size < minN || seen.has(k0)) continue;
    const st = [k0], R = { deg2: 0, deg2ge3: 0, maxNights: 0, nights: new Set(), jMin: 1e9, jMax: -1e9, iMin: 1e9, iMax: -1e9, cells: 0 };
    seen.add(k0);
    while (st.length) {
      const k = st.pop(), [j, i] = k.split(",").map(Number), ns = cells.get(k), a = area(j);
      R.cells++; R.deg2 += a; if (ns.size >= 3) R.deg2ge3 += a; R.maxNights = Math.max(R.maxNights, ns.size); ns.forEach((n) => R.nights.add(n));
      R.jMin = Math.min(R.jMin, j); R.jMax = Math.max(R.jMax, j); R.iMin = Math.min(R.iMin, i); R.iMax = Math.max(R.iMax, i);
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        const kk = `${j + dj},${i + di}`;
        if (!seen.has(kk) && (cells.get(kk)?.size ?? 0) >= minN) { seen.add(kk); st.push(kk); }
      }
    }
    const f = (x) => +x.toFixed(2), d = (n) => new Date((n + 1 - 40587) * 864e5).toISOString().slice(0, 10);
    regions.push({
      raMin: f(box.raMin + R.iMin * sr), raMax: f(box.raMin + (R.iMax + 1) * sr), decMin: f(box.decMin + R.jMin * step), decMax: f(box.decMin + (R.jMax + 1) * step),
      deg2: +R.deg2.toFixed(3), deg2ge3: +R.deg2ge3.toFixed(3), maxNights: R.maxNights, nights: [...R.nights].sort().map(d),
    });
  }
  regions.sort((a, b) => b.deg2ge3 - a.deg2ge3 || b.deg2 - a.deg2);
  return { deg2ge1: +tot.ge1.toFixed(2), deg2ge2: +tot.ge2.toFixed(2), deg2ge3: +tot.ge3.toFixed(2), regions };
}

async function main() {
  const a = Object.fromEntries(process.argv.slice(2).map((s) => s.replace(/^--/, "").split("=")).map(([k, v]) => [k, v ?? true]));
  const raMin = +(a["ra-min"] ?? 0), raMax = +(a["ra-max"] ?? 360), decMin = +(a["dec-min"] ?? -45), decMax = +(a["dec-max"] ?? 45);
  const maxB = +(a["max-ecl-lat"] ?? 90), name = a.name || "inventory";
  const cacheDir = path.join(__dirname, "data", "cfht_inventory");
  fs.mkdirSync(cacheDir, { recursive: true });
  fs.mkdirSync(path.join(__dirname, "results"), { recursive: true });

  const exps = [];
  for (let r0 = raMin; r0 < raMax; r0 += 15) {
    const r1 = Math.min(raMax, r0 + 15);
    const txt = await tapChunk(r0, r1, decMin, decMax, path.join(cacheDir, `ra${r0}-${r1}_dec${decMin}_${decMax}_sr.csv`), !!a.refresh);
    const lines = txt.trim().split(/\r?\n/), hdr = parseCSVLine(lines[0]);
    let n = 0;
    for (const l of lines.slice(1)) {
      const o = Object.fromEntries(parseCSVLine(l).map((v, i) => [hdr[i], v]));
      const e = { id: o.obs_id, tgt: o.target_name, sreg: o.s_region, ra: +o.s_ra, dec: +o.s_dec, mjd: +o.t_min + +o.t_exptime / 172800, exp: +o.t_exptime, b: band(((+o.em_min + +o.em_max) / 2) * 1e9) };
      if (!Number.isFinite(e.mjd) || Math.abs(eclLat(e.ra, e.dec)) > maxB) continue;
      exps.push(e); n++;
    }
    console.log(`RA ${r0}-${r1}: ${lines.length - 1} exposures, ${n} within |beta|<=${maxB}`);
  }

  const opts = { minExp: +(a["min-exp"] ?? DEFAULTS.minExp), motionMinExps: +(a["motion-min-exps"] ?? DEFAULTS.motionMinExps), motionMinSpanH: +(a["motion-min-span-h"] ?? DEFAULTS.motionMinSpanH), epochMinExps: +(a["epoch-min-exps"] ?? DEFAULTS.epochMinExps), pairMaxDays: +(a["pair-max-days"] ?? DEFAULTS.pairMaxDays) };
  const fields = summarize(exps, opts);
  if (a.coverage) {
    const yr = a.year ? +a.year : null, sel = exps.filter((e) => (!yr || yearOf(nightKey(e.mjd)) === yr) && e.ra >= raMin && e.ra <= raMax && e.dec >= decMin && e.dec <= decMax);
    const grid = nightGrid(sel, { raMin, raMax, decMin, decMax }, { minExp: opts.minExp }), cov = coverage(grid);
    cov.regionsGe3 = coverage(grid, 3).regions;
    const oldF = summarize(sel, opts);
    const res = { query: { raMin, raMax, decMin, decMax, year: yr, gridArcmin: 1, ...opts }, exposures: sel.length, nights: new Set(sel.map((e) => nightKey(e.mjd))).size,
      ...cov, old: { note: "field-centre heuristic, motion nights only (>=3 exps, >=1.5h)", areaPairedDeg2: centreAreaDeg2(oldF, (f) => f.pairedNights >= 2), fieldsPaired: oldF.filter((f) => f.pairedNights >= 2).length } };
    const o2 = path.join(__dirname, "results", `cfht_coverage_${name}.json`);
    fs.writeFileSync(o2, JSON.stringify(res, null, 1));
    console.log(JSON.stringify({ ...res, regions: res.regions.length, regionsGe3: res.regionsGe3.length }, null, 1)); console.table(res.regionsGe3.slice(0, 25).map((r) => ({ ...r, nights: r.nights.join(" ") })));
    console.log(`-> ${o2}`); return;
  }
  // Union sky area on a 0.1 deg grid, MegaCam footprint ~0.96 x 0.94 deg around each qualifying exposure.
  const area = (pred) => centreAreaDeg2(fields, pred);
  const sum = {
    query: { raMin, raMax, decMin, decMax, maxEclLat: maxB, ...opts, date: new Date().toISOString() },
    exposures: exps.length, fields: fields.length,
    areaMotionDeg2: area((f) => f.motionNights > 0), areaPairedDeg2: area((f) => f.pairedNights >= 2), areaMultiYearDeg2: area((f) => f.epochYears.length >= 2),
    fieldsMotion: fields.filter((f) => f.motionNights > 0).length, fieldsPaired: fields.filter((f) => f.pairedNights >= 2).length, fieldsMultiYear: fields.filter((f) => f.epochYears.length >= 2).length,
  };
  const byRA = [];
  for (let r = 0; r < 360; r += 30) {
    const fs_ = fields.filter((f) => f.ra >= r && f.ra < r + 30);
    byRA.push({ ra: `${r}-${r + 30}`, fields: fs_.length, motion: fs_.filter((f) => f.motionNights).length, paired: fs_.filter((f) => f.pairedNights >= 2).length, multiYear: fs_.filter((f) => f.epochYears.length >= 2).length, lowGalLatMotion: fs_.filter((f) => f.motionNights && Math.abs(f.galLat) < 15).length });
  }
  fields.sort((x, y) => y.pairedNights - x.pairedNights || y.motionYears.length - x.motionYears.length || y.motionNights - x.motionNights);
  const out = path.join(__dirname, "results", `cfht_inventory_${name}.json`);
  fs.writeFileSync(out, JSON.stringify({ summary: sum, byRA, fields }, null, 1));
  console.log(JSON.stringify(sum, null, 1));
  console.table(byRA);
  console.log(`-> ${out}`);
}

if (process.argv[1] === fileURLToPath(import.meta.url)) main().catch((e) => { console.error(e.message); process.exit(1); });
