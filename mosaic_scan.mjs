// Step 3: Automated 3x3 Ecliptic Mosaic Scanner (9 tiles x 4'x4' = 11.6' x 11.6' = 0.037 deg^2)
// Centered on RA = 85.00 deg, Dec = +23.35 deg (beta = -0.01 deg, b = -4.01 deg)
// Workflow per tile:
//  1. Fetch shared Gaia DR4 catalog ONCE for the entire 13'x13' mosaic (from ARI Heidelberg)
//  2. For each of the 9 tiles:
//     - Run wild_scan_fetch.mjs (probes 16x16 coverage, downloads best verified multi-night PS1 burst + SkyBoT catalog)
//     - Run wild_scan_run.mjs (3-tier blind scan: Fast Asteroids, KBOs 20-120 AU, Extreme TNOs/Planet Nine 120-800 AU)
//     - Clean up heavy .fits files after scanning (keeps JSON manifests & any candidate metadata)
//     - Update results/mosaic_catalog.json incrementally
//  3. Generate results/mosaic_sky_map.svg summarizing all 9 tiles, Gaia stars, SkyBoT bodies & blind detections!

import fs from "node:fs";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
function parseArgs() {
  const args = { flags: new Set() };
  for (const a of process.argv.slice(2)) {
    if (a === "--include-asteroids") args.flags.add("includeAsteroids");
    else if (a === "--null-test") args.flags.add("nullTest");
    else {
      const m = a.match(/^--([^=]+)=(.*)$/);
      if (m) args[m[1]] = m[2];
    }
  }
  return args;
}
const CLI = parseArgs();
const INCLUDE_ASTEROIDS = CLI.flags.has("includeAsteroids");
const NULL_TEST = CLI.flags.has("nullTest");
const SURVEY = (CLI.survey || "ps1").toLowerCase(); // "ps1" or "decam"
const FETCH_SCRIPT = SURVEY === "decam" ? "decam_scan_fetch.mjs" : "wild_scan_fetch.mjs";
const SURVEY_LABEL = SURVEY === "decam" ? "DECam 4m (NSC DR2)" : "Pan-STARRS1";
const CENTER_RA = CLI.ra !== undefined ? Number(CLI.ra) : 85.0;
const CENTER_DEC = CLI.dec !== undefined ? Number(CLI.dec) : 23.35;
const GRID_N = CLI.grid !== undefined ? Number(CLI.grid) : 3;
const STEP_ARCMIN = 3.8; // 4.0' tiles spaced by 3.8' -> 12" overlap, zero gaps!
// ponytail: per-tile area counted as STEP^2 (overlap-free share); outer-edge strips (0.1' wide) are ignored.
const TILE_AREA_DEG2 = (STEP_ARCMIN / 60) ** 2;
const skybotStatusLabel = (d) => (d.skybot?.status === "KNOWN_MPC" ? "KNOWN" : d.skybot?.status === "UNVERIFIED_QUERY_FAILED" ? "UNVERIFIED" : "UNK");
// Merge detections of the same object found in two overlapping tiles: within 2" at the same epoch (|dMJD| < 0.001 d).
function isDuplicateDetection(a, b) {
  if (Math.abs((a.mjdRef ?? 0) - (b.mjdRef ?? 0)) > 0.001) return false;
  const cosD = Math.cos((a.dec * Math.PI) / 180);
  return Math.hypot((a.ra - b.ra) * cosD, a.dec - b.dec) * 3600 <= 2.0;
}
const PREFIX = CLI.prefix || "mosaic";
const WORK_DIR = CLI.workdir ? path.resolve(CLI.workdir) : path.join(__dirname, CLI.prefix ? `data_${PREFIX}` : "data_mosaic");
const OUT_DIR = CLI.out ? path.resolve(CLI.out) : (process.env.PLANET9_OUT_DIR || path.join(__dirname, "results"));
fs.mkdirSync(WORK_DIR, { recursive: true });
fs.mkdirSync(OUT_DIR, { recursive: true });

function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/).filter((l) => l.length > 0);
  if (lines.length === 0) return { headers: [], rows: [] };
  return { headers: lines[0].split(","), rows: lines.slice(1).map((l) => l.split(",")) };
}

async function fetchSharedGaia(ra0, dec0, boxArcmin = 14.0) {
  const cachePath = path.join(WORK_DIR, "gaia_dr4_mosaic.json");
  if (fs.existsSync(cachePath)) {
    const cached = JSON.parse(fs.readFileSync(cachePath, "utf8"));
    console.log(`Reusing cached shared Gaia DR4 catalog (${cached.count} stars).`);
    return { cachePath, stars: cached.stars };
  }
  console.log(`Fetching shared Gaia DR4 catalog (${boxArcmin}' x ${boxArcmin}') around RA=${ra0}, Dec=${dec0}...`);
  const halfDec = boxArcmin / 120;
  const halfRa = halfDec / Math.cos((dec0 * Math.PI) / 180);
  const adql = `
    SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, ruwe
    FROM gaiadr4.gaia_source
    WHERE ra BETWEEN ${ra0 - halfRa} AND ${ra0 + halfRa}
      AND dec BETWEEN ${dec0 - halfDec} AND ${dec0 + halfDec}
  `;
  const params = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql });
  const endpoints = [
    "https://gaia.ari.uni-heidelberg.de/tap/sync",
    "https://gaia.aip.org/tap/sync",
    "https://gea.esac.esa.int/tap-server/tap/sync",
  ];
  let text = null;
  for (const ep of endpoints) {
    try {
      const res = await fetch(ep, {
        method: "POST",
        headers: { "Content-Type": "application/x-www-form-urlencoded" },
        body: params.toString(),
      });
      if (res.ok) { text = await res.text(); break; }
    } catch {}
  }
  if (!text) throw new Error("All Gaia DR4 TAP mirrors failed");
  const csv = parseCSV(text);
  const stars = csv.rows.map((r) => {
    const obj = {};
    csv.headers.forEach((h, i) => {
      obj[h] = h === "source_id" ? r[i] : r[i] === "" || r[i] == null ? null : Number(r[i]);
    });
    return obj;
  });
  fs.writeFileSync(cachePath, JSON.stringify({ ra: ra0, dec: dec0, boxArcmin, count: stars.length, stars }, null, 2));
  console.log(`Saved ${stars.length} real Gaia DR4 stars for the entire 3x3 mosaic!`);
  return { cachePath, stars };
}

function runNode(scriptName, args) {
  const res = spawnSync(process.execPath, [path.join(__dirname, scriptName), ...args], {
    encoding: "utf8",
    maxBuffer: 10 * 1024 * 1024,
  });
  if (res.status !== 0) {
    throw new Error(`${scriptName} failed (code ${res.status}): ${(res.stderr || res.stdout || "").slice(-400)}`);
  }
  return res.stdout;
}

function cleanupFits(tileDir) {
  let removedBytes = 0;
  for (const f of fs.readdirSync(tileDir)) {
    if (f.endsWith(".fits")) {
      const fp = path.join(tileDir, f);
      removedBytes += fs.statSync(fp).size;
      fs.unlinkSync(fp);
    }
  }
  return removedBytes;
}

function generateMosaicSVG(tiles, gaiaStars, allKnownChecks, allBlindDetections) {
  const W = 1040, H = 760;
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");

  const map = { x: 60, y: 90, w: 560, h: 560 };
  const spanArcmin = GRID_N * STEP_ARCMIN + 0.2;
  const halfArcmin = (spanArcmin + 1.0) / 2;
  const areaDeg2 = (tiles.filter((t) => t.scanBRan || t.scanCRan).length * TILE_AREA_DEG2).toFixed(4);
  const cosD = Math.cos((CENTER_DEC * Math.PI) / 180);
  // Sky convention: East (+RA) LEFT, North (+Dec) UP
  const toX = (ra) => map.x + map.w / 2 - (((ra - CENTER_RA) * cosD * 60) / halfArcmin) * (map.w / 2);
  const toY = (dec) => map.y + map.h / 2 - (((dec - CENTER_DEC) * 60) / halfArcmin) * (map.h / 2);
  const scalePx = (arcmin) => (arcmin / halfArcmin) * (map.w / 2);

  // Draw 9 tile footprints
  const tileRects = tiles
    .map((t) => {
      const cx = toX(t.ra), cy = toY(t.dec);
      const sz = scalePx(4.0);
      const hasDet = t.totalBlindDetections > 0;
      return `
        <rect x="${(cx - sz / 2).toFixed(1)}" y="${(cy - sz / 2).toFixed(1)}" width="${sz.toFixed(1)}" height="${sz.toFixed(1)}" fill="${hasDet ? "#14532d" : "#1e293b"}" fill-opacity="0.45" stroke="${hasDet ? "#22c55e" : "#475569"}" stroke-width="1.2"/>
        <text x="${(cx - sz / 2 + 6).toFixed(1)}" y="${(cy - sz / 2 + 14).toFixed(1)}" fill="#94a3b8" font-size="10">${esc(t.id)} (${t.framesUsed}f)</text>
      `;
    })
    .join("");

  // Draw real Gaia DR4 stars (G < 18.5)
  const starDots = gaiaStars
    .filter((s) => s.phot_g_mean_mag != null && s.phot_g_mean_mag < 18.5)
    .map((s) => {
      const sx = toX(s.ra), sy = toY(s.dec);
      if (sx < map.x || sx > map.x + map.w || sy < map.y || sy > map.y + map.h) return "";
      const r = s.phot_g_mean_mag < 12 ? 4.2 : s.phot_g_mean_mag < 14 ? 2.6 : 1.3;
      const col = s.phot_g_mean_mag < 12 ? "#fde047" : "#cbd5e1";
      return `<circle cx="${sx.toFixed(1)}" cy="${sy.toFixed(1)}" r="${r}" fill="${col}" fill-opacity="0.75"/>`;
    })
    .join("");

  // Draw SkyBoT known bodies (blue diamonds)
  const sbMarkers = allKnownChecks
    .filter((o) => o.raDeg && o.decDeg)
    .map((o) => {
      const sx = toX(o.raDeg), sy = toY(o.decDeg);
      if (sx < map.x || sx > map.x + map.w || sy < map.y || sy > map.y + map.h) return "";
      return `
        <circle cx="${sx.toFixed(1)}" cy="${sy.toFixed(1)}" r="5" fill="none" stroke="#38bdf8" stroke-width="1.6"/>
        <text x="${(sx + 7).toFixed(1)}" y="${(sy + 3).toFixed(1)}" fill="#7dd3fc" font-size="9.5">${esc(o.name)}</text>
      `;
    })
    .join("");

  // Draw blind vetted detections (green for KNOWN, bright orange for POTENTIALLY UNKNOWN!)
  const detMarkers = allBlindDetections
    .map((d) => {
      const sx = toX(d.ra), sy = toY(d.dec);
      const st = skybotStatusLabel(d);
      const col = st === "UNK" ? "#f97316" : st === "UNVERIFIED" ? "#eab308" : "#22c55e";
      return `
        <circle cx="${sx.toFixed(1)}" cy="${sy.toFixed(1)}" r="7" fill="none" stroke="${col}" stroke-width="2.2"/>
        <text x="${(sx + 9).toFixed(1)}" y="${(sy - 4).toFixed(1)}" fill="${col}" font-size="10" font-weight="700">${esc(d.label)}</text>
      `;
    })
    .join("");

  // Summary panel on the right
  const totalOrbits = tiles.reduce((a, t) => a + (t.orbitsTested?.total || 0), 0);
  const totalGhosts = tiles.reduce((a, t) => a + (t.ghostsRejectedA || 0), 0);
  const totalUnknown = allBlindDetections.filter((d) => skybotStatusLabel(d) === "UNK").length;
  const totalUnverified = allBlindDetections.filter((d) => skybotStatusLabel(d) === "UNVERIFIED").length;
  const totalKnownRecovered = allBlindDetections.filter((d) => d.skybot?.status === "KNOWN_MPC").length;

  const listItems = allBlindDetections.slice(0, 12).map((d, i) => {
    const y = 395 + i * 24;
    const st = skybotStatusLabel(d);
    const col = st === "UNK" ? "#fb923c" : st === "UNVERIFIED" ? "#facc15" : "#86efac";
    return `<text x="665" y="${y}" fill="${col}" font-size="11">${esc(d.tileId)} | ${esc(d.label)} | SNR=${d.snr}σ (r~${d.approxRmag})</text>`;
  }).join("");

  return `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="20" font-weight="700">${GRID_N}×${GRID_N} Ecliptic Blind Mosaic Scan (${spanArcmin.toFixed(1)}' × ${spanArcmin.toFixed(1)}' footprint, ${areaDeg2} deg² actually scanned)</text>
  <text x="${W / 2}" y="55" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="12.5">Center: RA = ${CENTER_RA.toFixed(2)}°, Dec = ${CENTER_DEC >= 0 ? "+" : ""}${CENTER_DEC.toFixed(2)}° | Mode: ${INCLUDE_ASTEROIDS ? "All Ranges (A+B+C)" : "Outer Solar System v3 (D >= 30 AU)"} | ${SURVEY_LABEL} + Gaia DR4 + SkyBoT</text>

  <!-- Sky Map -->
  <rect x="${map.x}" y="${map.y}" width="${map.w}" height="${map.h}" rx="6" fill="#020617" stroke="#334155" stroke-width="1.5"/>
  ${tileRects}
  ${starDots}
  ${sbMarkers}
  ${detMarkers}
  <text x="${map.x + map.w / 2}" y="${map.y + map.h + 22}" text-anchor="middle" fill="#94a3b8" font-size="11">← East (+RA) | ${(halfArcmin * 2).toFixed(1)}' × ${(halfArcmin * 2).toFixed(1)}' Field | North (+Dec) ↑</text>

  <!-- Right Stats Panel -->
  <rect x="645" y="90" width="360" height="560" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="665" y="118" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="14" font-weight="700">Mosaic Scan Summary</text>
  <text x="665" y="148" fill="#cbd5e1" font-size="12">Tiles scanned: ${tiles.length} / ${GRID_N * GRID_N} (4'×4' each)</text>
  <text x="665" y="172" fill="#cbd5e1" font-size="12">Total 3D orbits tested: ${totalOrbits.toLocaleString()}</text>
  <text x="665" y="196" fill="#cbd5e1" font-size="12">Gaia DR4 stars masked: ${gaiaStars.length}</text>
  <text x="665" y="220" fill="#cbd5e1" font-size="12">SkyBoT known bodies in tiles: ${allKnownChecks.length}</text>
  <text x="665" y="244" fill="#cbd5e1" font-size="12">Optical ghosts auto-rejected: ${totalGhosts}</text>
  <text x="665" y="276" fill="#22c55e" font-size="13" font-weight="700">Blind KNOWN MPC recoveries: ${totalKnownRecovered}</text>
  <text x="665" y="300" fill="#f97316" font-size="13" font-weight="700">Blind POTENTIALLY UNKNOWN: ${totalUnknown} | UNVERIFIED (SkyBoT failed): ${totalUnverified}</text>

  <line x1="665" y1="322" x2="985" y2="322" stroke="#334155"/>
  <text x="665" y="346" fill="#f1f5f9" font-size="12.5" font-weight="600">Legend</text>
  <circle cx="673" cy="364" r="4" fill="#fde047"/><text x="685" y="368" fill="#94a3b8" font-size="11">Bright Gaia DR4 star (G &lt; 12, masked)</text>
  <circle cx="673" cy="380" r="4.5" fill="none" stroke="#38bdf8" stroke-width="1.5"/><text x="685" y="384" fill="#94a3b8" font-size="11">Known SkyBoT Solar System body</text>
  ${listItems || '<text x="665" y="420" fill="#94a3b8" font-size="11.5">Clean background — 0 unvetted artifacts!</text>'}
</svg>`;
}

// Area only from tiles that were actually scanned; Scan C vs B-only reported separately, plus Scan C completeness.
function areaAndCoverage(tiles) {
  const c = tiles.filter((t) => t.scanCRan);
  const bOnly = tiles.filter((t) => t.scanBRan && !t.scanCRan);
  const nulls = tiles.filter((t) => t.nullTest);
  return {
    footprintDeg2: Number((((GRID_N * STEP_ARCMIN + 0.2) / 60) ** 2).toFixed(4)),
    areaDeg2: Number(((c.length + bOnly.length) * TILE_AREA_DEG2).toFixed(4)),
    areaDeg2ScanC: Number((c.length * TILE_AREA_DEG2).toFixed(4)),
    areaDeg2ScanBOnly: Number((bOnly.length * TILE_AREA_DEG2).toFixed(4)),
    tilesFailed: tiles.filter((t) => t.error).map((t) => t.id),
    tilesScanCComplete: c.filter((t) => t.coverageC?.complete).map((t) => t.id),
    tilesScanCIncomplete: tiles.filter((t) => !t.error && !t.coverageC?.complete).map((t) => ({ id: t.id, reason: t.coverageC?.reason || "no Scan C coverage", dMin: t.coverageC?.dMin ?? null })),
    nullTest: nulls.length ? { tiles: nulls.length, nPeaks: nulls.reduce((a, t) => a + t.nullTest.nPeaks, 0), seeds: [...new Set(nulls.map((t) => t.nullTest.seed))] } : null,
  };
}

async function main() {
  const t0 = Date.now();
  console.log(`=== AUTOMATED ${GRID_N}x${GRID_N} ECLIPTIC MOSAIC SCAN (RA=${CENTER_RA}, Dec=+${CENTER_DEC}, mode=${INCLUDE_ASTEROIDS ? "A+B+C" : "Outer_D>=30AU_v2"}) ===`);
  const gaiaBoxArcmin = Number((GRID_N * STEP_ARCMIN + 3.0).toFixed(1));
  const { cachePath: sharedGaiaPath, stars: gaiaStars } = await fetchSharedGaia(CENTER_RA, CENTER_DEC, gaiaBoxArcmin);

  const cosD = Math.cos((CENTER_DEC * Math.PI) / 180);
  const grid = [];
  const half = (GRID_N - 1) / 2;
  let idx = 0;
  for (let r = 0; r < GRID_N; r++) {
    for (let c = 0; c < GRID_N; c++) {
      idx++;
      const row = r - half;
      const col = c - half;
      const ra = Number((CENTER_RA + (col * STEP_ARCMIN) / (60 * cosD)).toFixed(5));
      const dec = Number((CENTER_DEC + (row * STEP_ARCMIN) / 60).toFixed(5));
      grid.push({ id: `T${r}_${c}`, num: idx, ra, dec });
    }
  }

  const tileSummaries = [];
  const allBlindDetections = [];
  const allKnownInFrame = [];
  const knownSeen = new Set();

  for (const tile of grid) {
    const tTile = Date.now();
    const tileDir = path.join(WORK_DIR, tile.id);
    const outFile = `tile_${tile.id}.json`;
    console.log(`\n--- [${tile.num}/${grid.length}] Tile ${tile.id} (RA=${tile.ra}, Dec=${tile.dec}) ---`);

    try {
      // 1. Fetch best verified burst + SkyBoT catalog (reusing shared Gaia DR4!)
      runNode(FETCH_SCRIPT, [
        `--ra=${tile.ra}`,
        `--dec=${tile.dec}`,
        `--dir=${tileDir}`,
        `--gaia=${sharedGaiaPath}`,
      ]);

      // 2. Run blind scan (Outer Solar System D >= 30 AU by default; add --include-asteroids for MBAs/Trojans)
      const runArgs = [`--dir=${tileDir}`, `--out=${WORK_DIR}`, `--outfile=${outFile}`];
      if (INCLUDE_ASTEROIDS) runArgs.push("--include-asteroids");
      if (NULL_TEST) runArgs.push("--null-test");
      if (CLI["max-trials-c"] !== undefined) runArgs.push(`--max-trials-c=${CLI["max-trials-c"]}`);
      runNode("wild_scan_run.mjs", runArgs);

      const tileRes = JSON.parse(fs.readFileSync(path.join(WORK_DIR, outFile), "utf8"));
      const manifest = JSON.parse(fs.readFileSync(path.join(tileDir, "wild_manifest.json"), "utf8"));

      // Collect unique SkyBoT objects inside this tile's burst
      for (const night of manifest.skybot || []) {
        for (const obj of night.objects || []) {
          const key = `${obj.name}_${Math.floor(night.mjd)}`;
          if (!knownSeen.has(key) && obj.distFromCenterArcsec <= 160) {
            knownSeen.add(key);
            allKnownInFrame.push({ tileId: tile.id, mjd: night.mjd, ...obj });
          }
        }
      }

      const dets = [
        ...tileRes.detections.scanA_fast,
        ...tileRes.detections.scanB_kbo,
        ...tileRes.detections.scanC_extreme_p9,
      ];
      let mergedDups = 0;
      for (const d of dets) {
        const st = skybotStatusLabel(d);
        const label = st === "KNOWN"
          ? `KNOWN:${d.skybot.match.name}`
          : `${st}:${d.scan === "SCAN_A_FAST" ? "FAST" : (d.distAU + "AU")}`;
        const rec = { tileId: tile.id, label, ...d };
        const dupIdx = allBlindDetections.findIndex((o) => isDuplicateDetection(o, rec));
        if (dupIdx < 0) { allBlindDetections.push(rec); continue; }
        mergedDups++;
        const o = allBlindDetections[dupIdx];
        const keep = (rec.looSnr ?? 0) > (o.looSnr ?? 0) ? rec : o;
        allBlindDetections[dupIdx] = { ...keep, alsoInTiles: [...new Set([...(o.alsoInTiles || []), o.tileId, rec.tileId])].filter((t) => t !== keep.tileId) };
      }

      // 3. Clean up heavy .fits files immediately (keeps JSON manifests & results tiny!)
      const freedMB = (cleanupFits(tileDir) / 1e6).toFixed(1);
      const dtSec = ((Date.now() - tTile) / 1000).toFixed(1);

      const tSum = {
        id: tile.id,
        ra: tile.ra,
        dec: tile.dec,
        framesUsed: tileRes.framesUsed,
        orbitsTested: tileRes.orbitsTested,
        scanBRan: (tileRes.orbitsTested?.scanB || 0) > 0,
        scanCRan: (tileRes.orbitsTested?.scanC || 0) > 0,
        coverageC: tileRes.coverage?.scanC || null,
        nullTest: tileRes.nullTest || null,
        mergedOverlapDuplicates: mergedDups,
        ghostsRejectedA: tileRes.ghostsRejectedA,
        skybotInFrameCount: tileRes.skybotInFrameChecks.length,
        totalBlindDetections: dets.length,
        elapsedSeconds: Number(dtSec),
      };
      tileSummaries.push(tSum);
      console.log(
        `   Done in ${dtSec}s | frames=${tileRes.framesUsed} | orbits=${tileRes.orbitsTested.total} | ghosts_rej=${tileRes.ghostsRejectedA} | blind_dets=${dets.length} | SkyBoT_in_frame=${tileRes.skybotInFrameChecks.length} | freed ${freedMB} MB`
      );
      dets.forEach((d) => {
        const st = skybotStatusLabel(d);
        const tag = st === "KNOWN" ? `KNOWN ${d.skybot.match.name}` : st === "UNVERIFIED" ? "UNVERIFIED (SkyBoT query failed)" : "*** UNKNOWN ***";
        console.log(`     >>> [${d.scan}] ${tag} | RA=${d.ra}, Dec=${d.dec} | SNR=${d.snr}s (LOO=${d.looSnr}s) | r~${d.approxRmag}`);
      });

      // Save incremental catalog after every tile!
      const catalog = {
        generatedAt: new Date().toISOString(),
        center: { ra: CENTER_RA, dec: CENTER_DEC },
        grid: `${GRID_N}x${GRID_N}`,
        ...areaAndCoverage(tileSummaries),
        tilesCompleted: tileSummaries.length,
        totalOrbitsTested: tileSummaries.reduce((a, t) => a + (t.orbitsTested?.total || 0), 0),
        totalGhostsRejected: tileSummaries.reduce((a, t) => a + (t.ghostsRejectedA || 0), 0),
        knownSkyBoTObjectsInMosaic: allKnownInFrame,
        blindDetections: allBlindDetections,
        tiles: tileSummaries,
      };
      fs.writeFileSync(path.join(OUT_DIR, `${PREFIX}_catalog.json`), JSON.stringify(catalog, null, 2));
    } catch (e) {
      console.error(`   Tile ${tile.id} error:`, e.message);
      tileSummaries.push({ id: tile.id, ra: tile.ra, dec: tile.dec, error: e.message, framesUsed: 0, totalBlindDetections: 0 });
    }
  }

  // Generate final visual sky map SVG
  const svg = generateMosaicSVG(tileSummaries, gaiaStars, allKnownInFrame, allBlindDetections);
  fs.writeFileSync(path.join(OUT_DIR, `${PREFIX}_sky_map.svg`), svg);

  const totalMin = ((Date.now() - t0) / 60000).toFixed(1);
  console.log(`\n=== ${GRID_N}x${GRID_N} MOSAIC SCAN COMPLETE in ${totalMin} min! ===`);
  const ac = areaAndCoverage(tileSummaries);
  console.log(`Total blind detections: ${allBlindDetections.length} | Known SkyBoT bodies across mosaic: ${allKnownInFrame.length}`);
  console.log(`Scanned area: ${ac.areaDeg2} deg² (Scan C ${ac.areaDeg2ScanC}, B-only ${ac.areaDeg2ScanBOnly}) of ${ac.footprintDeg2} deg² footprint | failed tiles: ${ac.tilesFailed.length} | Scan C complete: ${ac.tilesScanCComplete.length}, incomplete: ${ac.tilesScanCIncomplete.length}`);
  if (ac.nullTest) console.log(`Null test (shuffled epochs): ${ac.nullTest.nPeaks} false-alarm peaks over ${ac.nullTest.tiles} tiles`);
  console.log(`Catalog & Sky Map saved to: ${path.join(OUT_DIR, `${PREFIX}_catalog.json`)} & ${path.join(OUT_DIR, `${PREFIX}_sky_map.svg`)}`);
}

main().catch((err) => {
  console.error("FATAL:", err);
  process.exit(1);
});
