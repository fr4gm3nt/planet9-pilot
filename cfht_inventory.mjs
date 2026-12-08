// CFHT MegaCam archive inventory for slow-mover (Planet Nine) searches.
// Queries CADC ObsCore for calibrated MegaPrime exposures, groups them into ~1 deg fields and rates each field by:
//   motionNights : nights with >=3 exposures (>=60 s) spanning >=1.5 h  (intra-night motion, ~0.3"/h at 500 AU)
//   epochYears   : distinct years with >=2 exposures in one night        (cross-year differencing; P9 moves arcmin/yr)
// Usage:
//   node cfht_inventory.mjs [--ra-min=0 --ra-max=360 --dec-min=-45 --dec-max=45 --max-ecl-lat=20] [--name=ecliptic20] [--refresh]
//     [--min-exp=60] [--motion-min-exps=3] [--motion-min-span-h=1.5] [--epoch-min-exps=2] [--pair-max-days=30]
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
  const adql = `SELECT obs_id, target_name, s_ra, s_dec, t_min, t_exptime, em_min, em_max FROM ivoa.ObsCore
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
    const txt = await tapChunk(r0, r1, decMin, decMax, path.join(cacheDir, `ra${r0}-${r1}_dec${decMin}_${decMax}.csv`), !!a.refresh);
    const lines = txt.trim().split(/\r?\n/), hdr = parseCSVLine(lines[0]);
    let n = 0;
    for (const l of lines.slice(1)) {
      const o = Object.fromEntries(parseCSVLine(l).map((v, i) => [hdr[i], v]));
      const e = { id: o.obs_id, tgt: o.target_name, ra: +o.s_ra, dec: +o.s_dec, mjd: +o.t_min + +o.t_exptime / 172800, exp: +o.t_exptime, b: band(((+o.em_min + +o.em_max) / 2) * 1e9) };
      if (!Number.isFinite(e.mjd) || Math.abs(eclLat(e.ra, e.dec)) > maxB) continue;
      exps.push(e); n++;
    }
    console.log(`RA ${r0}-${r1}: ${lines.length - 1} exposures, ${n} within |beta|<=${maxB}`);
  }

  const opts = { minExp: +(a["min-exp"] ?? DEFAULTS.minExp), motionMinExps: +(a["motion-min-exps"] ?? DEFAULTS.motionMinExps), motionMinSpanH: +(a["motion-min-span-h"] ?? DEFAULTS.motionMinSpanH), epochMinExps: +(a["epoch-min-exps"] ?? DEFAULTS.epochMinExps), pairMaxDays: +(a["pair-max-days"] ?? DEFAULTS.pairMaxDays) };
  const fields = summarize(exps, opts);
  // Union sky area on a 0.1 deg grid, MegaCam footprint ~0.96 x 0.94 deg around each qualifying exposure.
  const area = (pred) => {
    const s = new Set();
    for (const f of fields.filter(pred)) for (let dy = -4; dy <= 4; dy++) for (let dx = -4; dx <= 4; dx++) {
      const dec = f.dec + dy * 0.1; s.add(`${Math.round(dec * 10)},${Math.round(((f.ra + (dx * 0.1) / Math.cos(dec * DEG)) * Math.cos(dec * DEG)) * 10)}`);
    }
    return +(s.size * 0.01).toFixed(1); // ponytail: field-centre footprint, ignores dither spread and chip gaps
  };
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
