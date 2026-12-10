#!/usr/bin/env node
// Survey Coverage & Orbit Ledger for planet9-pilot
// Automatically scans all *_catalog.json mosaic files in results/ (plus matching followup_*.json),
// deduplicates re-scanned tiles for true unique sky area (deg^2), computes ecliptic/Galactic coords,
// and generates a visual sky progress dashboard (results/survey_ledger.svg + results/survey_ledger.json).
//
// Usage:
//   node survey_ledger.mjs [--dir=results] [--out=results]

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;

function parseArgs() {
  const args = {};
  for (const a of process.argv.slice(2)) {
    const m = a.match(/^--([^=]+)=(.*)$/);
    if (m) args[m[1]] = m[2];
  }
  return args;
}
const CLI = parseArgs();
const RESULTS_DIR = CLI.dir ? path.resolve(CLI.dir) : (process.env.PLANET9_OUT_DIR || path.join(__dirname, "results"));
const OUT_DIR = CLI.out ? path.resolve(CLI.out) : RESULTS_DIR;
fs.mkdirSync(OUT_DIR, { recursive: true });

// Exact ICRS (RA, Dec) -> Ecliptic (lambda, beta) and Galactic (l, b)
function icrsToEcliptic(raDeg, decDeg) {
  const eps = 23.439291 * DEG;
  const a = raDeg * DEG, d = decDeg * DEG;
  const sinB = Math.sin(d) * Math.cos(eps) - Math.cos(d) * Math.sin(eps) * Math.sin(a);
  const y = Math.sin(a) * Math.cos(eps) + Math.tan(d) * Math.sin(eps);
  const x = Math.cos(a);
  const lam = ((Math.atan2(y, x) / DEG) % 360 + 360) % 360;
  const bet = Math.asin(Math.max(-1, Math.min(1, sinB))) / DEG;
  return { lambda: Number(lam.toFixed(2)), beta: Number(bet.toFixed(2)) };
}

function icrsToGalactic(raDeg, decDeg) {
  // J2000 North Galactic Pole: RA=192.85948 deg, Dec=+27.12825 deg, l_NCP=122.93192 deg
  const a0 = 192.85948 * DEG, d0 = 27.12825 * DEG, l0 = 122.93192 * DEG;
  const a = raDeg * DEG, d = decDeg * DEG;
  const sinB = Math.sin(d0) * Math.sin(d) + Math.cos(d0) * Math.cos(d) * Math.cos(a - a0);
  const y = Math.cos(d) * Math.sin(a - a0);
  const x = Math.sin(d) * Math.cos(d0) - Math.cos(d) * Math.sin(d0) * Math.cos(a - a0);
  const l = (((l0 - Math.atan2(y, x)) / DEG) % 360 + 360) % 360;
  const b = Math.asin(Math.max(-1, Math.min(1, sinB))) / DEG;
  return { l: Number(l.toFixed(2)), b: Number(b.toFixed(2)) };
}

function classifyCatalog(filename) {
  const isRubin = /_rubin_catalog\.json$/i.test(filename);
  const isCFHT = !isRubin && /^cfht_/i.test(filename);
  const isDECam = !isRubin && !isCFHT && /^decam_/i.test(filename);
  const survey = isRubin ? "Vera Rubin 8.4m" : (isCFHT ? "CFHT 3.6m" : (isDECam ? "DECam 4m" : "Pan-STARRS1"));
  let version = "v1";
  if (isRubin) version = /v62|v6\.2/i.test(filename) ? "v6.2 (Deep)" : (/v61|v6\.1/i.test(filename) ? "v6.1 (HelioLinC)" : "v6 (Pilot)");
  else if (isCFHT) version = "v1 (SODA)";
  else if (/decam_v5/i.test(filename)) version = "v5 (2025-26)";
  else if (/decam_v4/i.test(filename)) version = "v4 (LS-DR10)";
  else if (/decam_v3/i.test(filename)) version = "v3 (NSC-ref)";
  else if (/v3riz/i.test(filename)) version = "v3-riz";
  else if (/v3/i.test(filename)) version = "v3";
  else if (/v2/i.test(filename)) version = "v2";
  const prefix = filename.replace(/_rubin_catalog\.json$/i, "").replace(/_catalog\.json$/i, "");
  return { survey, version, prefix, isDECam, isCFHT, isRubin };
}

// Count vetting statuses of real (non-synthetic) tracks/detections straight from catalog JSON.
export function countStatuses(items) {
  const c = { total: 0, unknown: 0, unverified: 0, known: 0, mbaCrossLink: 0, notVetted: 0, other: 0 };
  for (const it of items) {
    if (it.synthetic) continue;
    c.total++;
    const st = it.skybot?.status || it.status || "";
    if (st === "TRUE_UNKNOWN_CANDIDATE" || st === "UNKNOWN_CANDIDATE") c.unknown++;
    else if (st === "UNVERIFIED_QUERY_FAILED") c.unverified++;
    else if (/^(KNOWN_|CONFIRMED_KNOWN)/.test(st)) c.known++;
    else if (st === "MBA_CROSS_LINK") c.mbaCrossLink++;
    else if (!st) c.notVetted++;
    else c.other++;
  }
  return c;
}

export function farText(nullTest) {
  return nullTest && Number.isFinite(nullTest.nTracks) ? `FAR: ${nullTest.nTracks} null-test tracks` : "FAR: not measured";
}

export function summarizeCounts(sc, nullTest) {
  if (sc.total === 0) return `0 detections; ${farText(nullTest)}`;
  const parts = [`${sc.unknown} unknown`, `${sc.known} known`, `${sc.unverified} unverified (query failed)`];
  if (sc.mbaCrossLink) parts.push(`${sc.mbaCrossLink} MBA x-link`);
  if (sc.notVetted) parts.push(`${sc.notVetted} not vetted`);
  if (sc.other) parts.push(`${sc.other} other`);
  return `${parts.join(", ")}; ${farText(nullTest)}`;
}

function loadFollowupStats(prefix) {
  const fp = path.join(RESULTS_DIR, `followup_${prefix.replace(/^mosaic_/, "")}.json`);
  const fp2 = path.join(RESULTS_DIR, `followup_${prefix}.json`);
  const chosen = fs.existsSync(fp2) ? fp2 : (fs.existsSync(fp) ? fp : null);
  if (!chosen) return null;
  try {
    const j = JSON.parse(fs.readFileSync(chosen, "utf8"));
    const targets = j.targets || [];
    const counts = {};
    for (const t of targets) {
      const v = t.verdict?.verdict || "UNKNOWN";
      counts[v] = (counts[v] || 0) + 1;
    }
    return { file: path.basename(chosen), totalChecked: targets.length, counts };
  } catch {
    return null;
  }
}

function generateLedgerSVG(ledger) {
  const W = 1240, H = Math.max(980, 595 + ledger.campaigns.length * 27);
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");

  // Top KPI Cards
  const kpis = [
    {
      label: "Unique Searched Area (4 Telescopes)",
      val: `${ledger.totals.uniqueAreaDeg2.toFixed(2)} deg²`,
      sub: `Rubin: ${ledger.totals.uniqueAreaRubin.toFixed(2)} | DECam: ${ledger.totals.uniqueAreaDECam.toFixed(2)} | CFHT: ${ledger.totals.uniqueAreaCFHT.toFixed(2)} | PS1: ${ledger.totals.uniqueAreaPS1.toFixed(2)}`,
      col: "#38bdf8",
    },
    {
      label: "3D Orbits & Rubin Alerts",
      val: `${(ledger.totals.totalOrbitsTested / 1e6).toFixed(2)}M / ${(ledger.totals.rubinAlertsScanned / 1e3).toFixed(0)}k`,
      sub: `${ledger.totals.totalOrbitsTested.toLocaleString()} PS1+DECam orbits | ${ledger.totals.rubinAlertsScanned.toLocaleString()} live Rubin alerts`,
      col: "#a78bfa",
    },
    {
      label: "False-Alarm Rate (null tests)",
      val: ledger.totals.nullTestCatalogs > 0 ? `${ledger.totals.nullTestTracks} null tracks` : "FAR: not measured",
      sub: `${ledger.totals.nullTestCatalogs}/${ledger.totals.campaigns} catalogs with a time-scrambled null test`,
      col: ledger.totals.nullTestCatalogs > 0 ? "#22c55e" : "#94a3b8",
    },
    {
      label: "Vetted Detections (from catalogs)",
      val: `${ledger.totals.unknownCandidates} unknown / ${ledger.totals.knownRecovered} known`,
      sub: `${ledger.totals.unverifiedQueryFailed} unverified (SkyBoT query failed) — not counted as discoveries`,
      col: "#f59e0b",
    },
  ];

  const kpiCards = kpis.map((k, i) => {
    const x = 30 + i * 300;
    return `
      <rect x="${x}" y="78" width="286" height="86" rx="8" fill="#1e293b" stroke="#334155"/>
      <text x="${x + 14}" y="100" fill="#94a3b8" font-size="11.5" font-weight="600">${esc(k.label)}</text>
      <text x="${x + 14}" y="131" fill="${k.col}" font-size="22" font-weight="700">${esc(k.val)}</text>
      <text x="${x + 14}" y="152" fill="#cbd5e1" font-size="9.5">${esc(k.sub)}</text>
    `;
  }).join("");

  // All-sky equatorial/ecliptic strip plot (RA 0..360, Dec -58..+34)
  const map = { x: 60, y: 205, w: 1140, h: 280 };
  const DEC_MIN = -58, DEC_MAX = 34;
  const toX = (ra) => map.x + map.w - (ra / 360) * map.w; // East (+RA) left convention!
  const toY = (dec) => map.y + ((DEC_MAX - dec) / (DEC_MAX - DEC_MIN)) * map.h;

  // Ecliptic curve (beta = 0)
  const eclPts = [];
  for (let ra = 0; ra <= 360; ra += 3) {
    const dec = Math.atan(Math.tan(23.439 * DEG) * Math.sin(ra * DEG)) / DEG;
    eclPts.push(`${toX(ra).toFixed(1)},${toY(dec).toFixed(1)}`);
  }

  // Galactic Plane curve (b = 0) — sample galactic longitude l = 0..360
  const galSegments = [];
  let curSeg = [];
  const a0 = 192.85948 * DEG, d0 = 27.12825 * DEG;
  for (let lDeg = 0; lDeg <= 360; lDeg += 2) {
    const l = lDeg * DEG;
    const decRad = Math.asin(Math.cos(d0) * Math.sin(l - 32.93192 * DEG));
    const raRad = a0 + Math.atan2(Math.cos(l - 32.93192 * DEG), -Math.sin(d0) * Math.sin(l - 32.93192 * DEG));
    const raD = ((raRad / DEG) % 360 + 360) % 360;
    const decD = decRad / DEG;
    if (decD >= DEC_MIN + 2 && decD <= DEC_MAX - 2) {
      if (curSeg.length > 0 && Math.abs(toX(raD) - curSeg[curSeg.length - 1][0]) > 150) {
        galSegments.push(curSeg);
        curSeg = [];
      }
      curSeg.push([toX(raD), toY(decD)]);
    } else if (curSeg.length > 0) {
      galSegments.push(curSeg);
      curSeg = [];
    }
  }
  if (curSeg.length > 0) galSegments.push(curSeg);
  const galPaths = galSegments
    .filter((s) => s.length >= 2)
    .map((s) => `<polyline fill="none" stroke="#475569" stroke-width="14" stroke-opacity="0.25" stroke-linecap="round" points="${s.map((p) => `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(" ")}"/>`)
    .join("");

  // Grid lines
  const raTicks = [0, 45, 90, 135, 180, 225, 270, 315, 360].map((ra) => {
    const x = toX(ra);
    return `<line x1="${x.toFixed(1)}" y1="${map.y}" x2="${x.toFixed(1)}" y2="${map.y + map.h}" stroke="#1e293b" stroke-dasharray="3,3"/>
            <text x="${x.toFixed(1)}" y="${map.y + map.h + 15}" text-anchor="middle" fill="#64748b" font-size="10">${ra}°</text>`;
  }).join("");
  const decTicks = [-50, -30, -10, 0, 10, 20, 30].map((dec) => {
    const y = toY(dec);
    return `<line x1="${map.x}" y1="${y.toFixed(1)}" x2="${map.x + map.w}" y2="${y.toFixed(1)}" stroke="#1e293b" stroke-dasharray="3,3"/>
            <text x="${map.x - 8}" y="${(y + 3).toFixed(1)}" text-anchor="end" fill="#64748b" font-size="10">${dec > 0 ? "+" : ""}${dec}°</text>`;
  }).join("");

  // Planet Nine Northern Aphelion Hot Zone box (RA 55..95, Dec +15..+27)
  const p9x = toX(95), p9w = toX(55) - toX(95), p9y = toY(27), p9h = toY(15) - toY(27);

  // Campaign sky markers
  const markers = ledger.campaigns.map((c) => {
    const x = toX(c.center.ra), y = toY(c.center.dec);
    if (c.isRubin) {
      const r = c.areaDeg2 >= 5 ? 11 : 6.5;
      return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="#f43f5e" fill-opacity="0.28" stroke="#fb7185" stroke-width="2"/>`;
    }
    const col = c.isCFHT ? "#facc15" : (c.isDECam ? (c.version.startsWith("v5") ? "#a855f7" : (c.version.startsWith("v4") ? "#22c55e" : "#f59e0b")) : "#38bdf8");
    const r = c.activeTiles > 0 ? 6 : 4;
    return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}" fill="${col}" fill-opacity="0.75" stroke="#0f172a" stroke-width="1.2"/>`;
  }).join("");

  // Key cluster labels on all-sky map (region names only; results come from the catalogs, not from labels)
  const clusterLabels = [
    { ra: 85.0, dec: 30.0, txt: "PS1 Galactic Anticenter", col: "#38bdf8" },
    { ra: 65.1, dec: 12.2, txt: "DECam Taurus-Orion", col: "#c084fc" },
    { ra: 35.7, dec: -12.5, txt: "Rubin XMM-LSS", col: "#fb7185" },
    { ra: 150.1, dec: 10.5, txt: "Rubin COSMOS", col: "#fb7185" },
    { ra: 186.0, dec: 16.5, txt: "Rubin Virgo", col: "#fb7185" },
    { ra: 53.1, dec: -35.5, txt: "Rubin ECDFS", col: "#fb7185" },
    { ra: 58.9, dec: -55.0, txt: "Rubin EDFS-a", col: "#fda4af" },
    { ra: 14.0, dec: -50.0, txt: "Rubin ELAIS-S1", col: "#fda4af" },
    { ra: 181.0, dec: -9.5, txt: "DECam Virgo / Leo-Virgo", col: "#22c55e" },
    { ra: 229.0, dec: -25.0, txt: "DECam v4 VR", col: "#22c55e" },
  ].map((l) => `<text x="${toX(l.ra).toFixed(1)}" y="${toY(l.dec).toFixed(1)}" text-anchor="middle" fill="${l.col}" font-size="10" font-weight="600">${esc(l.txt)}</text>`).join("");

  // Known KBOs recovered by our own (non-synthetic) Rubin tracks, positioned from the catalog
  const kboStarMarkers = ledger.totals.skybotKBOs
    .filter((k) => k.recovered && Number.isFinite(k.ra) && Number.isFinite(k.dec))
    .map((k) => `<circle cx="${toX(k.ra).toFixed(1)}" cy="${toY(k.dec).toFixed(1)}" r="4.8" fill="#f472b6" stroke="#ffffff" stroke-width="1.2"/>`).join("");

  // Campaign Table
  const tableY = 535;
  const rows = ledger.campaigns.map((c, idx) => {
    const y = tableY + 34 + idx * 27;
    const bg = idx % 2 === 0 ? "#0f172a" : "#162033";
    const survCol = c.isRubin ? "#fb7185" : (c.isCFHT ? "#facc15" : (c.isDECam ? "#4ade80" : "#38bdf8"));
    const detCol = c.rawBlindDetections === 0 ? "#22c55e" : (c.isRubin ? "#f472b6" : (c.version.includes("v4") || c.version.includes("v3") ? "#f59e0b" : "#94a3b8"));
    const tilesOrArea = c.isRubin ? `${c.areaDeg2.toFixed(2)} deg²` : `${c.activeTiles}/${c.tilesCompleted}`;
    const orbitsOrAlerts = c.isRubin ? `${c.rubinAlerts.toLocaleString()} al.` : c.orbitsTested.toLocaleString();
    const skyOrNights = c.isRubin ? `${c.rubinNights}n` : `${c.skybotObjects}`;
    return `
      <rect x="30" y="${y - 16}" width="1180" height="25" fill="${bg}"/>
      <text x="42" y="${y}" fill="#e2e8f0" font-size="10.2" font-weight="600">${esc(c.prefix)}</text>
      <text x="268" y="${y}" fill="${survCol}" font-size="10.2">${esc(c.survey)} ${esc(c.version)}</text>
      <text x="455" y="${y}" fill="#cbd5e1" font-size="10.2">${c.center.ra.toFixed(2)}°, ${c.center.dec >= 0 ? "+" : ""}${c.center.dec.toFixed(2)}°</text>
      <text x="580" y="${y}" fill="#94a3b8" font-size="10.2">β=${c.ecliptic.beta >= 0 ? "+" : ""}${c.ecliptic.beta}°, b=${c.galactic.b >= 0 ? "+" : ""}${c.galactic.b}°</text>
      <text x="735" y="${y}" fill="#cbd5e1" font-size="10.2" text-anchor="end">${esc(tilesOrArea)}</text>
      <text x="845" y="${y}" fill="#e2e8f0" font-size="10.2" text-anchor="end">${esc(orbitsOrAlerts)}</text>
      <text x="920" y="${y}" fill="#94a3b8" font-size="10.2" text-anchor="end">${esc(skyOrNights)}</text>
      <text x="992" y="${y}" fill="${detCol}" font-size="10.2" font-weight="700" text-anchor="end">${c.rawBlindDetections}</text>
      <text x="1012" y="${y}" fill="#94a3b8" font-size="9.8">${esc(c.vettingSummary)}</text>
    `;
  }).join("");

  return `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="22" font-weight="700">planet9-pilot — 4-Telescope Outer Solar System Survey Coverage &amp; Orbit Ledger</text>
  <text x="${W / 2}" y="56" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="12.5">Updated ${esc(ledger.generatedAt.slice(0, 16).replace("T", " "))} UTC | Pan-STARRS1 (1.8m) + CFHT MegaCam (3.6m) + DECam (4.0m) + Vera C. Rubin LSST (8.4m) + Gaia DR4 + SkyBoT</text>

  ${kpiCards}

  <!-- All-Sky Ecliptic Strip -->
  <text x="60" y="194" fill="#f1f5f9" font-size="13.5" font-weight="700">All-Sky Ecliptic Progress Map (RA 0°–360°, Dec -58°..+34°)</text>
  <rect x="${map.x}" y="${map.y}" width="${map.w}" height="${map.h}" rx="6" fill="#020617" stroke="#334155" stroke-width="1.5"/>
  ${raTicks}
  ${decTicks}
  ${galPaths}
  <rect x="${p9x.toFixed(1)}" y="${p9y.toFixed(1)}" width="${p9w.toFixed(1)}" height="${p9h.toFixed(1)}" fill="#a855f7" fill-opacity="0.12" stroke="#a855f7" stroke-dasharray="4,3"/>
  <text x="${(p9x + p9w / 2).toFixed(1)}" y="${(p9y + 13).toFixed(1)}" text-anchor="middle" fill="#c084fc" font-size="9.5">Planet Nine Aphelion Zone</text>
  <polyline fill="none" stroke="#eab308" stroke-width="1.6" stroke-dasharray="5,3" points="${eclPts.join(" ")}"/>
  ${markers}
  ${kboStarMarkers}
  ${clusterLabels}
  <text x="${map.x + map.w - 10}" y="${map.y + 18}" text-anchor="end" fill="#eab308" font-size="10">--- Ecliptic (β = 0°)</text>
  <text x="${map.x + map.w - 10}" y="${map.y + 32}" text-anchor="end" fill="#64748b" font-size="10">━━ Galactic Plane (b = 0°)</text>
  <text x="${map.x + map.w - 10}" y="${map.y + 46}" text-anchor="end" fill="#fb7185" font-size="10">◯ Vera C. Rubin 8.4m LSST</text>

  <!-- Campaign Ledger Table -->
  <text x="30" y="${tableY - 8}" fill="#f1f5f9" font-size="13.5" font-weight="700">Scanned Campaigns (${ledger.campaigns.length} catalogs: PS1 + CFHT 3.6m + DECam 4m + Vera Rubin 8.4m)</text>
  <rect x="30" y="${tableY}" width="1180" height="24" fill="#1e293b"/>
  <text x="42" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700">Campaign</text>
  <text x="268" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700">Survey / Engine</text>
  <text x="455" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700">Center (RA, Dec)</text>
  <text x="580" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700">Ecliptic / Galactic</text>
  <text x="735" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700" text-anchor="end">Tiles/Area</text>
  <text x="845" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700" text-anchor="end">Orbits/Alerts</text>
  <text x="920" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700" text-anchor="end">Sky/Nts</text>
  <text x="992" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700" text-anchor="end">Dets</text>
  <text x="1012" y="${tableY + 16}" fill="#94a3b8" font-size="10.2" font-weight="700">Vetting / Outcome</text>
  ${rows}
</svg>`;
}

function main() {
  const files = fs.readdirSync(RESULTS_DIR)
    .filter((f) => f.endsWith("_catalog.json") && !/selftest/i.test(f))
    .sort();
  if (files.length === 0) {
    console.log("No *_catalog.json files found in", RESULTS_DIR);
    process.exit(0);
  }

  const campaigns = [];
  const uniqueTilesAll = [];
  const uniqueTilesPS1 = [];
  const uniqueTilesDECam = [];
  const uniqueTilesCFHT = [];
  const uniqueRubinFields = []; // { ra, dec, areaDeg2, prefix }
  const uniqueSkyBoTNames = new Set();
  const skybotKBOs = [];
  let totalOrbitsTested = 0;
  let activeTileRuns = 0;
  let cleanEngineOrbits = 0;
  let rubinAlertsScanned = 0;
  let rubinCleanOrphans = 0;
  const statusTotals = { unknown: 0, unverified: 0, known: 0 };
  let nullTestCatalogs = 0, nullTestTracks = 0;

  const addUniqueTile = (list, ra, dec) => {
    const cosD = Math.cos(dec * DEG);
    const exists = list.some((t) => Math.hypot((t.ra - ra) * cosD * 60, (t.dec - dec) * 60) < 2.2);
    if (!exists) list.push({ ra, dec });
  };

  for (const file of files) {
    const cat = JSON.parse(fs.readFileSync(path.join(RESULTS_DIR, file), "utf8"));
    const meta = classifyCatalog(file);
    if (cat.selfTest) continue; // injected-track runs are never results
    if (cat.nullTest && Number.isFinite(cat.nullTest.nTracks)) { nullTestCatalogs++; nullTestTracks += cat.nullTest.nTracks; }

    if (meta.isRubin) {
      const center = { ra: cat.field?.ra ?? 0, dec: cat.field?.dec ?? 0 };
      const ecl = icrsToEcliptic(center.ra, center.dec);
      const gal = icrsToGalactic(center.ra, center.dec);
      const areaDeg2 = Number(cat.stats?.areaDeg2 || 0);
      const alerts = Number(cat.stats?.totalRaw || 0);
      const orphans = Number(cat.stats?.kept || 0);
      const nights = Number(cat.stats?.distinctNights || 0);
      const cands = (cat.candidates || []).filter((c) => !c.synthetic);

      // Deduplicate active Rubin fields (nights >= 3) by center proximity (< 1.0 deg), keeping max areaDeg2
      if (nights >= 3 && alerts > 0) {
        const cosD = Math.cos(center.dec * DEG);
        const existing = uniqueRubinFields.find((f) => Math.hypot((f.ra - center.ra) * cosD, f.dec - center.dec) < 1.0);
        if (existing) {
          if (areaDeg2 > existing.areaDeg2) {
            existing.areaDeg2 = areaDeg2;
            existing.alerts = alerts;
            existing.orphans = orphans;
            existing.prefix = meta.prefix;
          }
        } else {
          uniqueRubinFields.push({ ra: center.ra, dec: center.dec, areaDeg2, alerts, orphans, prefix: meta.prefix });
        }
      }

      const sc = countStatuses(cands);
      // ponytail: overlapping re-scans of the same field are counted per catalog (no cross-catalog track dedup).
      statusTotals.unknown += sc.unknown; statusTotals.unverified += sc.unverified; statusTotals.known += sc.known;
      const vettingSummary = nights === 0 ? "No Rubin footprint yet (0 alerts)" : summarizeCounts(sc, cat.nullTest);

      for (const c of cands) {
        if (c.skybot?.status === "CONFIRMED_KNOWN_KBO" && c.skybot?.match?.name) {
          const nm = c.skybot.match.name;
          uniqueSkyBoTNames.add(nm);
          if (!skybotKBOs.some((k) => k.name === nm)) {
            skybotKBOs.push({ name: nm, objClass: c.skybot.match.objClass || "KBO", vMag: c.meanMag, helioDistAU: c.distAU, campaign: meta.prefix, recovered: true, ra: c.raRef, dec: c.decRef });
          }
        }
      }

      campaigns.push({
        file,
        prefix: meta.prefix,
        survey: meta.survey,
        version: cat.version === "v2-soda-wcsfixed" ? "v2 (WCS-fix)" : (cat.version === "v5.2-wcsfixed" ? "v5.2 (WCS-fix)" : meta.version),
        isDECam: false,
        isRubin: true,
        generatedAt: cat.generatedAt,
        center,
        ecliptic: ecl,
        galactic: gal,
        areaDeg2,
        rubinAlerts: alerts,
        rubinOrphans: orphans,
        rubinNights: nights,
        tilesCompleted: cat.field?.conesQueried || 1,
        activeTiles: cat.field?.activeCones || 1,
        orbitsTested: Number(cat.stats?.pairsTested || 0),
        skybotObjects: 0,
        rawBlindDetections: cands.length,
        statusCounts: sc,
        nullTest: cat.nullTest ?? null,
        followup: null,
        vettingSummary,
      });
      continue;
    }

    const tiles = cat.tiles || [];
    const activeTiles = tiles.filter((t) => (t.orbitsTested?.total || 0) > 0);
    const orbits = cat.totalOrbitsTested ?? tiles.reduce((a, t) => a + (t.orbitsTested?.total || 0), 0);
    const realDets = (cat.blindDetections || []).filter((d) => !d.synthetic);
    const rawDets = realDets.length;
    const sc = countStatuses(realDets);
    statusTotals.unknown += sc.unknown; statusTotals.unverified += sc.unverified; statusTotals.known += sc.known;
    const skybot = cat.knownSkyBoTObjectsInMosaic || cat.skybotObjects || [];
    const ecl = icrsToEcliptic(cat.center.ra, cat.center.dec);
    const gal = icrsToGalactic(cat.center.ra, cat.center.dec);
    const fu = loadFollowupStats(meta.prefix);

    totalOrbitsTested += orbits;
    activeTileRuns += activeTiles.length;
    const isCleanEngine = meta.isCFHT || meta.version === "v3" || meta.version === "v3-riz" || meta.version.startsWith("v4") || meta.version.startsWith("v5");
    if (isCleanEngine) cleanEngineOrbits += orbits;

    for (const t of activeTiles) {
      addUniqueTile(uniqueTilesAll, t.ra, t.dec);
      if (meta.isCFHT) addUniqueTile(uniqueTilesCFHT, t.ra, t.dec);
      else if (meta.isDECam) addUniqueTile(uniqueTilesDECam, t.ra, t.dec);
      else addUniqueTile(uniqueTilesPS1, t.ra, t.dec);
    }

    for (const o of skybot) {
      if (o.name) uniqueSkyBoTNames.add(o.name);
      if (/KBO|TNO|Centaur|SDO|Detached/i.test(o.objClass || "")) {
        if (!skybotKBOs.some((k) => k.name === o.name)) {
          skybotKBOs.push({ name: o.name, objClass: o.objClass, vMag: o.vMag, helioDistAU: o.helioDistAU, campaign: meta.prefix });
        }
      }
    }

    let vettingSummary = summarizeCounts(sc, cat.nullTest);
    if (fu) {
      const parts = Object.entries(fu.counts).map(([k, v]) => `${v}× ${k.replace(/_/g, " ")}`);
      vettingSummary += ` | follow-up: ${parts.join(", ")}`;
    }

    campaigns.push({
      file,
      prefix: meta.prefix,
      survey: meta.survey,
      version: cat.version === "v2-soda-wcsfixed" ? "v2 (WCS-fix)" : (cat.version === "v5.2-wcsfixed" ? "v5.2 (WCS-fix)" : meta.version),
      isDECam: meta.isDECam,
      isCFHT: meta.isCFHT,
      isRubin: false,
      generatedAt: cat.generatedAt,
      center: cat.center,
      ecliptic: ecl,
      galactic: gal,
      tilesCompleted: tiles.length,
      activeTiles: activeTiles.length,
      orbitsTested: orbits,
      skybotObjects: skybot.length,
      rawBlindDetections: rawDets,
      statusCounts: sc,
      nullTest: cat.nullTest ?? null,
      followup: fu,
      vettingSummary,
    });
  }

  const uniqueAreaRubin = uniqueRubinFields.reduce((a, f) => a + f.areaDeg2, 0);
  rubinAlertsScanned = uniqueRubinFields.reduce((a, f) => a + f.alerts, 0);
  rubinCleanOrphans = uniqueRubinFields.reduce((a, f) => a + f.orphans, 0);

  // Each 4'x4' tile with 3.8' spacing covers ~ (3.85/60)^2 = 0.00412 deg^2 net
  const TILE_AREA_DEG2 = (3.85 / 60) ** 2;
  const uniqueAreaPS1 = Number((uniqueTilesPS1.length * TILE_AREA_DEG2).toFixed(4));
  const uniqueAreaDECam = Number((uniqueTilesDECam.length * TILE_AREA_DEG2).toFixed(4));
  const uniqueAreaCFHT = Number((uniqueTilesCFHT.length * TILE_AREA_DEG2).toFixed(4));
  const uniqueAreaPS1DECam = Number((uniqueTilesAll.length * TILE_AREA_DEG2).toFixed(4));
  const ledger = {
    generatedAt: new Date().toISOString(),
    totals: {
      campaigns: campaigns.length,
      activeTileRuns,
      uniqueTilesTotal: uniqueTilesAll.length,
      uniqueTilesPS1: uniqueTilesPS1.length,
      uniqueTilesDECam: uniqueTilesDECam.length,
      uniqueTilesCFHT: uniqueTilesCFHT.length,
      uniqueAreaDeg2: Number((uniqueAreaPS1DECam + uniqueAreaRubin).toFixed(4)),
      uniqueAreaPS1,
      uniqueAreaDECam,
      uniqueAreaCFHT,
      uniqueAreaRubin: Number(uniqueAreaRubin.toFixed(4)),
      rubinFields: uniqueRubinFields.length,
      rubinAlertsScanned,
      rubinCleanOrphans,
      totalOrbitsTested,
      cleanEngineOrbits,
      unknownCandidates: statusTotals.unknown,
      unverifiedQueryFailed: statusTotals.unverified,
      knownRecovered: statusTotals.known,
      nullTestCatalogs,
      nullTestTracks: nullTestCatalogs > 0 ? nullTestTracks : null, // null = FAR not measured
      uniqueSkyBoTBodies: uniqueSkyBoTNames.size,
      skybotKBOs,
    },
    campaigns,
  };

  const outJson = path.join(OUT_DIR, "survey_ledger.json");
  const outSvg = path.join(OUT_DIR, "survey_ledger.svg");
  fs.writeFileSync(outJson, JSON.stringify(ledger, null, 2));
  fs.writeFileSync(outSvg, generateLedgerSVG(ledger));

  console.log("=== PLANET9-PILOT 4-TELESCOPE SURVEY COVERAGE LEDGER ===");
  console.log(`Campaigns indexed:         ${ledger.totals.campaigns}`);
  console.log(`Unique searched sky area:  ${ledger.totals.uniqueAreaDeg2} deg² (Rubin 8.4m: ${ledger.totals.uniqueAreaRubin} deg², DECam 4m: ${ledger.totals.uniqueAreaDECam} deg², CFHT 3.6m: ${ledger.totals.uniqueAreaCFHT} deg², PS1: ${ledger.totals.uniqueAreaPS1} deg²)`);
  console.log(`PS1+DECam 3D orbits:       ${ledger.totals.totalOrbitsTested.toLocaleString()} (clean v3/v4/v5: ${ledger.totals.cleanEngineOrbits.toLocaleString()})`);
  console.log(`Vera Rubin live alerts:    ${ledger.totals.rubinAlertsScanned.toLocaleString()} raw -> ${ledger.totals.rubinCleanOrphans.toLocaleString()} clean orphans across ${ledger.totals.rubinFields} unique fields`);
  console.log(`Unique SkyBoT bodies seen: ${ledger.totals.uniqueSkyBoTBodies} (known KBOs: ${skybotKBOs.map((k) => `${k.name}`).join(", ") || "none"})`);
  console.log(`Saved dashboard SVG:       ${outSvg}`);
  console.log(`Saved ledger JSON:         ${outJson}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
