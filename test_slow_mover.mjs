// Offline check that Scan C recovers a SLOW mover (P9 at 850-900 AU) through the real static-sky subtraction.
// Builds synthetic CFHT-like warps (12 frames / 3 nights, 960x960 px at 0.25"/px, ZP 30, sky sigma 8 ADU, FWHM 3.5 px,
// static stars) with the mover injected BEFORE the static template is built (as in real data), writes a wild_manifest
// + stack exactly like cfht_area_a_hunter.mjs, runs the real wild_scan_run.mjs and checks the recovery.
//   node test_slow_mover.mjs            -> assert-based check (850+900 AU, r=24.0, default gates, D>=655 AU only), ~2 min
//   node test_slow_mover.mjs --report   -> full matrix (D x mag x gates x template mode), prints a table, ~10+ min
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath, pathToFileURL } from "node:url";
import { predictSkyPosition, wcsSkyToPixel, wcsPixelToSky } from "./wild_scan_run.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const N = 960, PX = 0.25, RA0 = 81.3, DEC0 = 11.4, SKY_SIGMA = 8, FWHM = 3.5, ZP = 30;
const MJDS = [57310.5, 57313.5, 57314.5].flatMap((m0) => [0, 1, 2, 3].map((k) => m0 + (k * 15) / 1440));
const HDR = { CTYPE1: "RA---TAN", CTYPE2: "DEC--TAN", CRVAL1: RA0, CRVAL2: DEC0, CRPIX1: N / 2 + 0.5, CRPIX2: N / 2 + 0.5,
  CDELT1: -PX / 3600, CDELT2: PX / 3600, PC001001: 1.0, PC002002: 1.0 };

function rng(seed) { // mulberry32
  let a = seed >>> 0;
  return () => { a = (a + 0x6d2b79f5) >>> 0; let t = Math.imul(a ^ (a >>> 15), a | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
const gauss = (r) => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(2 * Math.PI * r());

function writeFITS(file, data, cards) {
  const c = [];
  const add = (k, v) => c.push((k.padEnd(8) + "= " + (typeof v === "boolean" ? (v ? "T" : "F").padStart(20) : typeof v === "number" ? (Number.isInteger(v) ? String(v).padStart(20) : v.toExponential(10).replace("e", "E").padStart(20)) : `'${v}'`.padEnd(20))).padEnd(80));
  add("SIMPLE", true); add("BITPIX", -32); add("NAXIS", 2); add("NAXIS1", N); add("NAXIS2", N);
  for (const [k, v] of Object.entries(cards)) add(k, v);
  c.push("END".padEnd(80));
  while (c.length % 36) c.push(" ".repeat(80));
  const buf = Buffer.alloc(Math.ceil(N * N * 4 / 2880) * 2880);
  for (let i = 0; i < N * N; i++) buf.writeFloatBE(data[i], i * 4);
  fs.writeFileSync(file, Buffer.concat([Buffer.from(c.join(""), "ascii"), buf]));
}

function addPsf(img, x, y, flux, sg) {
  const amp = flux / (2 * Math.PI * sg * sg), R = Math.ceil(5 * sg);
  for (let yy = Math.max(0, Math.round(y) - R); yy <= Math.min(N - 1, Math.round(y) + R); yy++)
    for (let xx = Math.max(0, Math.round(x) - R); xx <= Math.min(N - 1, Math.round(x) + R); xx++)
      img[yy * N + xx] += amp * Math.exp(-0.5 * ((xx - x) ** 2 + (yy - y) ** 2) / (sg * sg));
}

const median = (a) => { const s = [...a].sort((p, q) => p - q), n = s.length; return n % 2 ? s[n >> 1] : 0.5 * (s[n / 2 - 1] + s[n / 2]); };
// Same recipe as cfht_area_a_hunter.buildPerNightMedianStack: median of frames within a night, then median across nights.
const nightOf = (i) => Math.floor(MJDS[i] - 0.72);
function perNightMedianStack(frames, excludeNight = null) {
  const nights = new Map();
  frames.forEach((f, i) => { const k = nightOf(i); if (k === excludeNight) return; if (!nights.has(k)) nights.set(k, []); nights.get(k).push(f); });
  const nm = [...nights.values()].map((arr) => { const o = new Float32Array(N * N); for (let i = 0; i < N * N; i++) o[i] = median(arr.map((f) => f[i])); return o; });
  const out = new Float32Array(N * N);
  for (let i = 0; i < N * N; i++) out[i] = median(nm.map((m) => m[i]));
  return out;
}

const DEFAULT_START = [[190, 200], [700, 230], [230, 720], [700, 700]];
// objs: [{D, x0, y0}] ; returns {dir, truth}. templateMode: "loo" (production: per-night template from the OTHER nights,
// mover in the frames), "hunter" (old recipe: one all-night template incl. the mover's own night) or "oracle" (template
// from the mover-free frames, like wild_scan_run --self-test; no self-subtraction possible).
export function makeField(dir, { objs, mag, seed = 7, templateMode = "loo" }) {
  fs.mkdirSync(dir, { recursive: true });
  const r = rng(seed);
  const truth = objs.map(({ D, x0, y0 }, k) => {
    const s0 = wcsPixelToSky(HDR, x0, y0), sp = Math.sqrt(480 / D), ang = (k + 1) * 1.1;
    const vE = 0.09 * sp * Math.cos(ang) * 1.0, vN = 0.09 * sp * Math.sin(ang);
    const track = MJDS.map((m) => { const s = predictSkyPosition(s0.ra, s0.dec, MJDS[0], D, vE, vN, m); return wcsSkyToPixel(HDR, s.ra, s.dec); });
    return { D, vE, vN, ra0: s0.ra, dec0: s0.dec, mjd0: MJDS[0], track };
  });
  // static stars (r 19-23.5), none within 20 px of any injected track
  const stars = [];
  while (stars.length < 150) {
    const x = 20 + r() * (N - 40), y = 20 + r() * (N - 40), m = 19 + 4.5 * Math.pow(r(), 0.6);
    if (truth.some((t) => t.track.some((p) => Math.hypot(p.x - x, p.y - y) < 20))) continue;
    stars.push({ x, y, m });
  }
  const noise = MJDS.map((_, i) => { const rr = rng(seed * 1000 + i), a = new Float32Array(N * N); for (let k = 0; k < N * N; k++) a[k] = SKY_SIGMA * gauss(rr); return a; });
  const base = noise.map((n) => { const a = Float32Array.from(n); for (const s of stars) addPsf(a, s.x, s.y, 10 ** (-0.4 * (s.m - ZP)), FWHM / 2.3548); return a; });
  const withMover = base.map((b, i) => { const a = Float32Array.from(b); truth.forEach((t) => addPsf(a, t.track[i].x, t.track[i].y, 10 ** (-0.4 * (mag - ZP)), FWHM / 2.3548)); return a; });
  const stack = perNightMedianStack(templateMode === "oracle" ? base : withMover);
  writeFITS(path.join(dir, "wild_stack_r.fits"), stack, { ...HDR, FILTER: "r", SURVEY: "SYN", MAGZERO: ZP });
  const nightStack = new Map();
  if (templateMode === "loo") for (const nk of new Set(MJDS.map((_, i) => nightOf(i)))) {
    nightStack.set(nk, `wild_stack_r_xn${nk}.fits`);
    writeFITS(path.join(dir, nightStack.get(nk)), perNightMedianStack(withMover, nk), { ...HDR, FILTER: "r", SURVEY: "SYN", MAGZERO: ZP });
  }
  const warps = withMover.map((a, i) => {
    const file = `wild_warp_${String(i).padStart(2, "0")}_r.fits`;
    writeFITS(path.join(dir, file), a, { ...HDR, "MJD-OBS": MJDS[i], EXPTIME: 60, FILTER: "r", MAGZERO: ZP, FWHM });
    return { index: i, filter: "r", ...(nightStack.size ? { stack: nightStack.get(nightOf(i)) } : {}), mjd: MJDS[i], exptime: 60, file, fwhmPx: FWHM, depth5Sigma: 23.7 };
  });
  fs.writeFileSync(path.join(dir, "wild_manifest.json"), JSON.stringify({ survey: "SYN", depth5Sigma: 23.7, target: { ra: RA0, dec: DEC0, sizePx: N, sizeArcmin: 4 }, warps, stacks: { r: "wild_stack_r.fits" }, skybot: [] }));
  const sources = stars.map((s) => { const p = wcsPixelToSky(HDR, s.x, s.y); return { ra: p.ra, dec: p.dec, mag: s.m, src: "syn" }; });
  fs.writeFileSync(path.join(dir, "static_sources.json"), JSON.stringify({ sources, ps1: { ok: true } }));
  return { dir, truth, stars };
}

export function runScanC(dir, extraArgs = []) {
  const out = path.join(dir, "out");
  const run = spawnSync(process.execPath, [path.join(HERE, "wild_scan_run.mjs"), `--dir=${dir}`, `--out=${out}`, "--outfile=res.json", ...extraArgs], { encoding: "utf8", maxBuffer: 50e6 });
  assert.equal(run.status, 0, `wild_scan_run failed: ${run.stderr}`);
  return JSON.parse(fs.readFileSync(path.join(out, "res.json"), "utf8")).detections.scanC_extreme_p9;
}

export function recovery(truth, cands) {
  return truth.map((t) => {
    const hit = cands.find((c) => { const p = predictSkyPosition(t.ra0, t.dec0, t.mjd0, t.D, t.vE, t.vN, c.mjdRef); return Math.hypot((c.ra - p.ra) * Math.cos(c.dec * Math.PI / 180), c.dec - p.dec) * 3600 < 5; });
    const arc = Math.hypot(t.track[11].x - t.track[0].x, t.track[11].y - t.track[0].y) * PX;
    return { D: t.D, arcArcsec: Number(arc.toFixed(1)), recovered: !!hit, recD: hit?.distAU ?? null, snr: hit?.snr ?? null, loo: hit?.looSnr ?? null };
  });
}

const GATES_B = ["--gate-night2=1.5", "--gate-night3=1.0", "--coarse-thresh-c=5.6", "--min-loo-c=5.8"];

const MAIN = import.meta.url === (process.argv[1] && pathToFileURL(process.argv[1]).href); // importable without running the checks
if (MAIN && process.argv.includes("--report")) {
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "slowmover-"));
  const D4 = [480, 750, 850, 900];
  const cases = [];
  for (const mag of [23.5, 24.0, 24.3, 25.0, 25.3]) for (const mode of ["loo", "hunter", "oracle"]) cases.push({ mag, mode, gates: "default" });
  for (const mag of [24.3, 24.6, 25.0]) for (const mode of ["loo", "hunter"]) cases.push({ mag, mode, gates: "B" });
  const only = process.argv.find((a) => a.startsWith("--only="))?.slice(7); // e.g. --only=25:hunter:B
  if (only && !cases.some((c) => only === `${c.mag}:${c.mode}:${c.gates}`)) throw new Error("--only= matches no case");
  for (const c of cases) {
    if (only && only !== `${c.mag}:${c.mode}:${c.gates}`) continue;
    const f = makeField(path.join(tmp, `m${c.mag}_${c.mode}_${c.gates}`), { objs: D4.map((D, i) => ({ D, x0: DEFAULT_START[i][0], y0: DEFAULT_START[i][1] })), mag: c.mag, templateMode: c.mode });
    const t0 = Date.now();
    const res = recovery(f.truth, runScanC(f.dir, c.gates === "B" ? GATES_B : []));
    console.log(`r=${c.mag} template=${c.mode} gates=${c.gates} (${((Date.now() - t0) / 1000).toFixed(0)} s)`);
    for (const r of res) console.log(`   D=${r.D} AU arc=${r.arcArcsec}" -> ${r.recovered ? `YES recD=${r.recD} SNR=${r.snr} LOO=${r.loo}` : "no"}`);
  }
  fs.rmSync(tmp, { recursive: true, force: true });
} else if (MAIN) {
  // Regression check: 850 AU and 900 AU at r=24.0 (stack SNR ~ 15-18, far above the 6.4/6.8 gates) must be recovered
  // with the production (leave-own-night-out) template recipe. --max-trials-c=400 limits Scan C to D >= ~655 AU (150 trials) to keep it fast.
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "slowmover-"));
  try {
    const objs = [850, 900].map((D, i) => ({ D, x0: DEFAULT_START[i][0], y0: DEFAULT_START[i][1] }));
    const f = makeField(path.join(tmp, "f"), { objs, mag: 24.0 });
    const res = recovery(f.truth, runScanC(f.dir, ["--max-trials-c=400"]));
    for (const r of res) console.log(`D=${r.D} AU (arc ${r.arcArcsec}") recovered=${r.recovered} recD=${r.recD} SNR=${r.snr} LOO=${r.loo}`);
    for (const r of res) {
      assert.ok(r.recovered, `${r.D} AU mover at r=24.0 NOT recovered (static subtraction eats slow movers?)`);
      assert.ok(r.loo >= 6.8 && r.snr >= 10, `${r.D} AU: SNR ${r.snr} / LOO ${r.loo} far below the expected ~15 (self-subtraction?)`);
      assert.ok(Math.abs(r.recD - r.D) <= 0.15 * r.D, `${r.D} AU recovered at ${r.recD} AU`);
    }
    console.log("ALL TESTS PASSED");
  } finally { fs.rmSync(tmp, { recursive: true, force: true }); }
}
