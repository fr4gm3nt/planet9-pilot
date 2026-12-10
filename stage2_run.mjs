#!/usr/bin/env node
// Stage 2: scan the whole >=3-night strip of the CFHT 2015-10-15/18/19 campaign (RA 75.5-90.5, Dec 9-14.75).
// Builds a global tile lattice, keeps tiles touching >=3-night sky (s_region coverage), groups them into GxG
// chunks (one cfht_area_a_hunter run each, --only-tiles) and runs P chunks in parallel. Resumable: a chunk whose
// catalog JSON exists is skipped. Every Nth chunk also runs --null-test (seeded by chunk index).
//
//   node stage2_run.mjs --dry-run          # plan only: chunks, tiles, area
//   other field: --box=raMin,raMax,decMin,decMax --dates=YYYY-MM-DD..YYYY-MM-DD [--band=r] [--prefix=cfht_p9s2]  (needs cached *_sr.csv)
//   node stage2_run.mjs [--jobs=15] [--chunk=4] [--null-every=5] [--gates=B|def] [--max-hours=4]
//   --max-hours: stop starting chunks once now + mean chunk time would pass N h; running chunks finish, rerun resumes.
import fs from "node:fs";
import path from "node:path";
import { spawn } from "node:child_process";
import { fileURLToPath } from "node:url";
import { parseCSVLine, nightGrid } from "./cfht_inventory.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const A = Object.fromEntries(process.argv.slice(2).map((s) => s.replace(/^--/, "").split("=")).map(([k, v]) => [k, v ?? true]));
const JOBS = +(A.jobs ?? 15), G = +(A.chunk ?? 4), NULL_EVERY = +(A["null-every"] ?? 5), DRY = !!A["dry-run"];
const GATES = (A.gates ?? "B") === "B" ? ["--gate-night2=1.5", "--gate-night3=1.0", "--coarse-thresh-c=5.6", "--min-loo-c=5.8"] : [];
const [bRa0, bRa1, bDec0, bDec1] = (A.box ?? "75.2,90.8,8.9,14.9").split(",").map(Number);
const BOX = { raMin: bRa0, raMax: bRa1, decMin: bDec0, decMax: bDec1 };
const [DATE_MIN, DATE_MAX] = (A.dates ?? "2015-10-14..2015-10-20").split("..");
const BAND = A.band ?? "r", PREFIX = A.prefix ?? "cfht_p9s2";
const [LAM0, LAM1] = { r: [550, 690], g: [400, 550], i: [690, 850] }[BAND] ?? (() => { throw new Error("unsupported --band"); })();
const STEP = 3.85 / 60, DEG = Math.PI / 180, MJD0 = Date.parse(DATE_MIN) / 864e5 + 40587, MJD1 = Date.parse(DATE_MAX) / 864e5 + 40588;
const LOG_DIR = path.join(__dirname, "results", "stage2_logs");

// ---- >=3-night r-band coverage from cached s_region inventory (cfht_inventory.mjs --coverage)
const exps = [];
const invDir = path.join(__dirname, "data", "cfht_inventory");
// 2015 default: the two small strip CSVs; otherwise every cached s_region CSV whose RA range overlaps the box
const srFiles = A.box ? fs.readdirSync(invDir).filter((f) => { const m = f.match(/^ra(\d+)-(\d+)_dec-45_45_sr\.csv$/); return m && +m[1] < BOX.raMax && +m[2] > BOX.raMin; }) : ["ra73-88_dec9_15_sr.csv", "ra88-93_dec9_15_sr.csv"];
if (!srFiles.length) throw new Error("no cached s_region CSV covers the box (run cfht_inventory.mjs fetch first)");
for (const f of srFiles) {
  const lines = fs.readFileSync(path.join(invDir, f), "utf8").trim().split(/\r?\n/), h = parseCSVLine(lines[0]);
  for (const l of lines.slice(1)) {
    const o = Object.fromEntries(parseCSVLine(l).map((v, i) => [h[i], v]));
    const lam = ((+o.em_min + +o.em_max) / 2) * 1e9, mjd = +o.t_min + +o.t_exptime / 172800;
    if (lam >= LAM0 && lam < LAM1 && mjd >= MJD0 && mjd < MJD1) exps.push({ sreg: o.s_region, mjd, exp: +o.t_exptime });
  }
}
const grid = nightGrid(exps, BOX);
const nightsAt = (ra, dec) => grid.cells.get(`${Math.floor((dec - BOX.decMin) / grid.step)},${Math.floor((ra - BOX.raMin) / grid.sr)}`)?.size ?? 0;
// ponytail: tile kept if its centre or a corner (+-1.5') has >=3 nights; the hunter's own frame/overlap filter drops the rest.
const touches3 = (ra, dec, cosD) => [[0, 0], [1, 1], [1, -1], [-1, 1], [-1, -1]].some(([a, b]) => nightsAt(ra + (a * 0.025) / cosD, dec + b * 0.025) >= 3);

// ---- chunk lattice; tile centres follow cfht_area_a_hunter exactly (--fix-center: grid centred on --ra/--dec;
//      --select-ra/--select-dec: point whose footprint picks the exposures, defaults to --ra/--dec)
const chunks = [];
const W = G * STEP;
for (let r = 0, dec = BOX.decMin + W / 2; dec - W / 2 < BOX.decMax; r++, dec += W) {
  const cosD = Math.cos(dec * DEG), Wra = W / cosD;
  for (let c = 0, ra = BOX.raMin + Wra / 2; ra - Wra / 2 < BOX.raMax; c++, ra += Wra) {
    const tiles = [];
    let sel = null, best = 1e9; // exposure-selection point: chunk centre, else the nearest >=3-night tile centre
    for (let tr = 0; tr < G; tr++) for (let tc = 0; tc < G; tc++) {
      const td = dec + (tr - (G - 1) / 2) * STEP, ta = ra + ((tc - (G - 1) / 2) * STEP) / cosD;
      if (touches3(ta, td, cosD)) tiles.push(`CFHT_T${tr}_${tc}`);
      const d = (tr - (G - 1) / 2) ** 2 + (tc - (G - 1) / 2) ** 2;
      if (nightsAt(ta, td) >= 3 && d < best) { best = d; sel = [ta, td]; }
    }
    if (nightsAt(ra, dec) >= 3) sel = [ra, dec];
    if (tiles.length) chunks.push({ id: `${PREFIX}_r${String(r).padStart(2, "0")}_c${String(c).padStart(2, "0")}`, ra: +ra.toFixed(5), dec: +dec.toFixed(5), sel: sel && sel.map((x) => +x.toFixed(5)), tiles });
  }
}
chunks.forEach((ch, i) => (ch.nullSeed = i % NULL_EVERY === 0 ? i + 1 : null));
const nTiles = chunks.reduce((s, c) => s + c.tiles.length, 0), tileDeg2 = STEP * STEP;
console.log(`exposures(${BAND}, ${DATE_MIN}..${DATE_MAX})=${exps.length} | chunks=${chunks.length} (${G}x${G}) | tiles=${nTiles} (~${(nTiles * tileDeg2).toFixed(2)} deg2) | null-test chunks=${chunks.filter((c) => c.nullSeed).length} | jobs=${JOBS}`);
if (!A.box && !(nTiles * tileDeg2 > 4 && nTiles * tileDeg2 < 9)) throw new Error("sanity: tile area should be ~6-7 deg2 (>=3-night strip 5.95 deg2 plus edges)");
if (!nTiles) throw new Error("no >=3-night tiles in box/dates");
const moved = chunks.filter((ch) => ch.sel && (ch.sel[0] !== ch.ra || ch.sel[1] !== ch.dec)), orphan = chunks.filter((ch) => !ch.sel);
console.log(`frame selection moved off chunk centre: ${moved.length} chunks | no >=3-night tile centre (corner-only, may yield nothing): ${orphan.length} chunks, ${orphan.reduce((s, c) => s + c.tiles.length, 0)} tiles`);
if (DRY) process.exit(0);

// ---- run pool (resumable). A chunk counts as done only if its catalog exists AND its log has < MAX_CUTOUT_FAILS
// failed cutouts; otherwise the catalog is renamed *_partial.json and the chunk is retried on the next run.
const MAX_CUTOUT_FAILS = +(A["max-cutout-fails"] ?? 5);
const PROBE = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?ID=cadc%3ACFHT%2F1837817p.fits.fz&CIRCLE=81.3335+11.3491+0.045";
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
async function cadcUp() { // ponytail: one probe cutout gates every chunk start; CADC was down for hours on 2026-12-09
  for (let warned = false; ; await sleep(60e3)) {
    try { const r = await fetch(PROBE, { signal: AbortSignal.timeout(60e3) }); if (r.ok) return; if (!warned) console.log(`CADC cutouts HTTP ${r.status} — waiting...`); }
    catch (e) { if (!warned) console.log(`CADC cutouts unreachable (${e.message}) — waiting...`); }
    warned = true;
  }
}
fs.mkdirSync(LOG_DIR, { recursive: true });
const catPath = (ch) => path.join(__dirname, "results", `${ch.id}_catalog.json`);
const queue = chunks.filter((ch) => !fs.existsSync(catPath(ch)));
console.log(`to run: ${queue.length} (already done: ${chunks.length - queue.length})`);
let finished = 0, failed = 0, stopped = false;
if (queue.length) await cadcUp(); // --max-hours clock starts when CADC is up, not while waiting for it
const t0 = Date.now(), deadline = A["max-hours"] ? t0 + +A["max-hours"] * 36e5 : Infinity, durs = [];
const meanDur = () => (durs.length ? durs.reduce((a, b) => a + b, 0) / durs.length : 0); // ponytail: first wave always starts
async function worker() {
  for (let ch; (ch = queue[0]); ) {
    if (Date.now() + meanDur() > deadline) { stopped = true; return; }
    queue.shift();
    await cadcUp();
    const tc = Date.now();
    const logPath = path.join(LOG_DIR, `${ch.id}.log`), log = fs.openSync(logPath, "w");
    const args = ["cfht_area_a_hunter.mjs", `--ra=${ch.ra}`, `--dec=${ch.dec}`, "--fix-center", ...(ch.sel ? [`--select-ra=${ch.sel[0]}`, `--select-dec=${ch.sel[1]}`] : []), `--band=${BAND}`, `--date-min=${DATE_MIN}`, `--date-max=${DATE_MAX}`,
      `--grid=${G}`, "--max-frames=12", "--min-overlap=0.5", `--only-tiles=${ch.tiles.join(",")}`, `--prefix=${ch.id}`, ...GATES,
      ...(ch.nullSeed ? ["--null-test", `--null-seed=${ch.nullSeed}`] : [])];
    const code = await new Promise((res) => spawn("node", args, { cwd: __dirname, stdio: ["ignore", log, log] }).on("exit", res));
    fs.closeSync(log);
    const fails = (fs.readFileSync(logPath, "utf8").match(/Cutout failed/g) || []).length;
    let status = "ok";
    if (code !== 0 || !fs.existsSync(catPath(ch))) status = `FAILED exit=${code}`;
    else if (fails >= MAX_CUTOUT_FAILS) { fs.renameSync(catPath(ch), catPath(ch).replace("_catalog.json", "_partial.json")); status = `PARTIAL (${fails} cutouts failed)`; }
    status === "ok" ? finished++ : failed++;
    durs.push(Date.now() - tc);
    console.log(`[${new Date().toISOString().slice(11, 19)}] ${ch.id} ${status} | ok=${finished} retry-later=${failed} left=${queue.length}`);
  }
}
await Promise.all(Array.from({ length: Math.min(JOBS, queue.length) }, worker));
console.log(`${stopped ? `STOPPED at --max-hours (${queue.length} chunks left, rerun to continue)` : "ALL DONE"}: ok=${finished} retry-later=${failed} in ${((Date.now() - t0) / 36e5).toFixed(1)} h${failed ? " — rerun the script to retry them" : ""}`);
