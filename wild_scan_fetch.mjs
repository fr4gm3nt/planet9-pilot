// Step 2A: Wild Scan Data Fetcher for RA = 85.00 deg, Dec = +23.35 deg (4' x 4' = 960 x 960 px)
// Target: Northern Galactic Plane x Ecliptic sweet spot (beta = -0.01 deg, b = -4.01 deg)
// Downloads:
//  1. Best multi-night Pan-STARRS1 r/i single-epoch warp burst (960x960 px FITS) + static stacks
//  2. Full Gaia DR4 star catalog (4.5' x 4.5') from ARI Heidelberg for proper-motion masking
//  3. IMCCE SkyBoT (MPC) known Solar System object catalog at each observing night (observer F51 = Pan-STARRS1)

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));

function parseArgs() {
  const args = {};
  for (const a of process.argv.slice(2)) {
    const m = a.match(/^--([^=]+)=(.*)$/);
    if (m) args[m[1]] = m[2];
  }
  return args;
}
const CLI = parseArgs();
const TARGET_RA = CLI.ra ? Number(CLI.ra) : 85.0;
const TARGET_DEC = CLI.dec ? Number(CLI.dec) : 23.35;
const SIZE_PX = CLI.size ? Number(CLI.size) : 960; // 960 * 0.25" = 240" = 4.0 arcminutes!
const OUT_DIR = CLI.dir ? path.resolve(CLI.dir) : path.join(__dirname, "data_wild");
const SHARED_GAIA = CLI.gaia ? path.resolve(CLI.gaia) : null;
fs.mkdirSync(OUT_DIR, { recursive: true });

async function queryPS1Filenames(ra, dec, filters = "r,i", type = "warp") {
  const url = `https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&filters=${filters}&type=${type}`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`PS1 list HTTP ${res.status}`);
  const txt = await res.text();
  const lines = txt.trim().split(/\r?\n/).filter((l) => l.trim().length > 0);
  if (lines.length < 2) return [];
  const headers = lines[0].trim().split(/\s+/);
  return lines.slice(1).map((line) => {
    const vals = line.trim().split(/\s+/);
    const obj = {};
    headers.forEach((h, i) => (obj[h] = vals[i]));
    obj.mjd = Number(obj.mjd);
    return obj;
  });
}

async function downloadBinary(url, destPath) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`Download HTTP ${res.status} for ${url}`);
  const buf = Buffer.from(await res.arrayBuffer());
  fs.writeFileSync(destPath, buf);
  return buf.length;
}

function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/).filter((l) => l.length > 0);
  if (lines.length === 0) return { headers: [], rows: [] };
  const headers = lines[0].split(",");
  const rows = lines.slice(1).map((l) => l.split(","));
  return { headers, rows };
}

async function fetchGaiaDR4Box(ra0, dec0, boxArcmin = 4.8) {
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
  return csv.rows.map((r) => {
    const obj = {};
    csv.headers.forEach((h, i) => {
      obj[h] = h === "source_id" ? r[i] : r[i] === "" || r[i] == null ? null : Number(r[i]);
    });
    return obj;
  });
}

async function querySkyBoT(ra0, dec0, mjd, radiusDeg = 0.08) {
  const jd = mjd + 2400000.5;
  const url = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ra=${ra0.toFixed(5)}&-dec=${dec0.toFixed(5)}&-rd=${radiusDeg}&-ep=${jd.toFixed(6)}&-loc=F51&-mime=text`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`SkyBoT HTTP ${res.status}`);
  const txt = await res.text();
  const lines = txt.trim().split(/\r?\n/);
  const objects = [];
  for (const line of lines) {
    if (line.startsWith("#") || line.trim().length === 0) continue;
    if (/No solar system object was found/i.test(line)) continue;
    const parts = line.split("|").map((p) => p.trim());
    if (parts.length < 8) continue;
    // SkyBoT text columns: Num | Name | RA(h) | DE(deg) | Class | Mv | Err(arcsec) | d(arcsec) | dRAcosDE("/h) | dDEC("/h) | Dg(AU) | Dh(AU) | ...
    // Parse sexagesimal RA (HH MM SS.sss) and DE (+DD MM SS.ss)
    const parseSexa = (s, isRa) => {
      const m = s.match(/([+-]?)(\d+)\s+(\d+)\s+([\d.]+)/);
      if (!m) return Number(s);
      const sign = m[1] === "-" ? -1 : 1;
      const deg = sign * (Number(m[2]) + Number(m[3]) / 60 + Number(m[4]) / 3600);
      return isRa ? deg * 15 : deg;
    };
    objects.push({
      num: parts[0],
      name: parts[1],
      raDeg: Number(parseSexa(parts[2], true).toFixed(6)),
      decDeg: Number(parseSexa(parts[3], false).toFixed(6)),
      objClass: parts[4],
      vMag: Number(parts[5]),
      errArcsec: Number(parts[6]),
      distFromCenterArcsec: Number(parts[7]),
      dRaArcsecHr: Number(parts[8]),
      dDecArcsecHr: Number(parts[9]),
      geoDistAU: parts[10] ? Number(parts[10]) : null,
      helioDistAU: parts[11] ? Number(parts[11]) : null,
    });
  }
  return { jd, mjd, count: objects.length, objects, rawPreview: txt.slice(0, 600) };
}

// Fast 16x16 px (~6 KB) FITS probe to measure real non-NaN coverage of a PS1 warp at (ra, dec)
async function probeWarpCoverage(filename, ra, dec) {
  const url = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(filename)}&ra=${ra}&dec=${dec}&size=16&format=fits`;
  try {
    const res = await fetch(url);
    if (!res.ok) return 0;
    const buf = Buffer.from(await res.arrayBuffer());
    let off = 0;
    while (off < buf.length) {
      let end = false;
      for (let i = 0; i < 36; i++) {
        if (buf.toString("ascii", off + i * 80, off + i * 80 + 8).trim() === "END") { end = true; break; }
      }
      off += 2880;
      if (end) break;
    }
    let valid = 0;
    const total = Math.min(256, Math.floor((buf.length - off) / 4));
    for (let i = 0; i < total; i++) {
      if (Number.isFinite(buf.readFloatBE(off + i * 4))) valid++;
    }
    return total > 0 ? valid / total : 0;
  } catch {
    return 0;
  }
}

async function main() {
  console.log(`1) Querying Pan-STARRS1 single-epoch r/i/z warps at RA=${TARGET_RA}, Dec=${TARGET_DEC}...`);
  const allWarps = (await queryPS1Filenames(TARGET_RA, TARGET_DEC, "r,i,z", "warp"))
    .filter((w) => Number.isFinite(w.mjd))
    .sort((a, b) => a.mjd - b.mjd);

  console.log(`   Found ${allWarps.length} total r/i/z warps. Probing 16x16 px coverage to filter out chip-gap empty warps...`);
  const validWarps = [];
  for (let i = 0; i < allWarps.length; i += 8) {
    const batch = allWarps.slice(i, i + 8);
    const covs = await Promise.all(batch.map((w) => probeWarpCoverage(w.filename, TARGET_RA, TARGET_DEC)));
    batch.forEach((w, j) => {
      if (covs[j] >= 0.75) validWarps.push({ ...w, cov: covs[j] });
    });
  }
  console.log(`   Verified ${validWarps.length} REAL full-coverage (>75% non-NaN) r/i/z warps at RA=${TARGET_RA}, Dec=${TARGET_DEC}!`);

  // Helper: pick up to maxFrames warps balanced across all distinct nights in a window (never truncating off the 3rd night!)
  const selectBalanced = (win, maxFrames = 10) => {
    if (win.length <= maxFrames) return win;
    const byNight = new Map();
    for (const w of win) {
      const n = Math.floor(w.mjd);
      if (!byNight.has(n)) byNight.set(n, []);
      byNight.get(n).push(w);
    }
    // Prefer r, then i, then z within each night; round-robin across nights until maxFrames reached
    const fRank = { r: 0, i: 1, z: 2 };
    const queues = [...byNight.entries()]
      .sort((a, b) => a[0] - b[0])
      .map(([, arr]) => [...arr].sort((a, b) => (fRank[a.filter] ?? 9) - (fRank[b.filter] ?? 9) || a.mjd - b.mjd));
    const picked = [];
    while (picked.length < maxFrames) {
      let added = false;
      for (const q of queues) {
        if (q.length > 0 && picked.length < maxFrames) {
          picked.push(q.shift());
          added = true;
        }
      }
      if (!added) break;
    }
    return picked.sort((a, b) => a.mjd - b.mjd);
  };

  // Pick the richest multi-night burst (preferring >= 3 distinct nights & >= 5 frames within 45-105 days for v3 Scan B+C!)
  let bestBurst = [];
  let bestScore = -1;
  for (const winDays of [45, 65, 105]) {
    for (let i = 0; i < validWarps.length; i++) {
      const rawWin = validWarps.filter((w) => w.mjd >= validWarps[i].mjd && w.mjd <= validWarps[i].mjd + winDays);
      const win = selectBalanced(rawWin, 10);
      const nights = new Set(win.map((w) => Math.floor(w.mjd))).size;
      const perNightCounts = {};
      win.forEach((w) => { const n = Math.floor(w.mjd); perNightCounts[n] = (perNightCounts[n] || 0) + 1; });
      const multiFrameNights = Object.values(perNightCounts).filter((c) => c >= 2).length;
      // Check if window also contains a 2.5-day pair with >= 4 frames (unlocks Scan B KBOs!)
      let hasScanBPair = false;
      for (let j = 0; j < win.length; j++) {
        const sub = win.filter((w) => w.mjd >= win[j].mjd && w.mjd <= win[j].mjd + 2.5);
        if (sub.length >= 4 && new Set(sub.map((w) => Math.floor(w.mjd))).size >= 2) { hasScanBPair = true; break; }
      }
      const meetsScanC = nights >= 3 && win.length >= 5;
      const riBonus = win.filter((w) => w.filter === "r" || w.filter === "i").length * 0.6;
      const score =
        (meetsScanC ? 120 : 0) +
        (hasScanBPair ? 25 : 0) +
        nights * 12 +
        multiFrameNights * 6 +
        win.length * 2 +
        riBonus -
        (winDays > 65 ? 12 : winDays > 45 ? 4 : 0);
      if (score > bestScore) {
        bestScore = score;
        bestBurst = win;
      }
    }
    const curNights = new Set(bestBurst.map((w) => Math.floor(w.mjd))).size;
    if (curNights >= 3 && bestBurst.length >= 6) break;
  }
  const chosen = bestBurst;
  const distinctNights = [...new Set(chosen.map((w) => Math.floor(w.mjd)))];
  console.log(`   Selected best verified burst: ${chosen.length} r/i/z warps across ${distinctNights.length} distinct nights (span = ${(chosen[chosen.length - 1].mjd - chosen[0].mjd).toFixed(2)} days):`);
  chosen.forEach((w, idx) => {
    const iso = new Date((w.mjd - 40587) * 86400000).toISOString().slice(0, 19);
    console.log(`     [${idx}] ${iso} (MJD ${w.mjd.toFixed(5)}) | ${w.filter}-band | cov=${(w.cov * 100).toFixed(0)}%`);
  });

  // Download 960x960 px (4' x 4') warps + matching static stacks
  console.log(`2) Downloading ${chosen.length} real 4'x4' (${SIZE_PX}x${SIZE_PX} px) PS1 warps + static stacks...`);
  const warpRecords = [];
  const neededFilters = [...new Set(chosen.map((w) => w.filter))];

  for (let i = 0; i < chosen.length; i++) {
    const w = chosen[i];
    const url = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(w.filename)}&ra=${TARGET_RA}&dec=${TARGET_DEC}&size=${SIZE_PX}&format=fits`;
    const fname = `wild_warp_${String(i).padStart(2, "0")}_${w.filter}.fits`;
    const bytes = await downloadBinary(url, path.join(OUT_DIR, fname));
    warpRecords.push({ index: i, filter: w.filter, mjd: w.mjd, file: fname, bytes, ps1Filename: w.filename });
    console.log(`   Warp ${i + 1}/${chosen.length}: ${fname} (${(bytes / 1e6).toFixed(2)} MB)`);
  }

  const stackRecords = {};
  const stacks = await queryPS1Filenames(TARGET_RA, TARGET_DEC, neededFilters.join(","), "stack");
  for (const st of stacks) {
    const url = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(st.filename)}&ra=${TARGET_RA}&dec=${TARGET_DEC}&size=${SIZE_PX}&format=fits`;
    const fname = `wild_stack_${st.filter}.fits`;
    const bytes = await downloadBinary(url, path.join(OUT_DIR, fname));
    stackRecords[st.filter] = fname;
    console.log(`   Stack (${st.filter}): ${fname} (${(bytes / 1e6).toFixed(2)} MB)`);
  }

  // Reuse shared mosaic Gaia catalog or fetch Gaia DR4 star catalog for this 4.8' x 4.8' field
  const gaiaPath = path.join(OUT_DIR, "gaia_dr4_wild.json");
  let gaiaStars;
  if (SHARED_GAIA && fs.existsSync(SHARED_GAIA)) {
    const allGaia = JSON.parse(fs.readFileSync(SHARED_GAIA, "utf8")).stars;
    const halfDeg = 2.6 / 60;
    const cosD = Math.cos((TARGET_DEC * Math.PI) / 180);
    gaiaStars = allGaia.filter((s) => Math.abs(s.dec - TARGET_DEC) <= halfDeg && Math.abs(s.ra - TARGET_RA) * cosD <= halfDeg);
    fs.writeFileSync(gaiaPath, JSON.stringify({ ra: TARGET_RA, dec: TARGET_DEC, count: gaiaStars.length, stars: gaiaStars }, null, 2));
    console.log(`3) Sliced ${gaiaStars.length} real Gaia DR4 stars from shared mosaic catalog.`);
  } else if (fs.existsSync(gaiaPath)) {
    gaiaStars = JSON.parse(fs.readFileSync(gaiaPath, "utf8")).stars;
    console.log(`3) Reusing cached Gaia DR4 catalog (${gaiaStars.length} real stars).`);
  } else {
    console.log(`3) Querying Gaia DR4 stars (4.8' x 4.8') from ARI Heidelberg...`);
    gaiaStars = await fetchGaiaDR4Box(TARGET_RA, TARGET_DEC, 4.8);
    console.log(`   Retrieved ${gaiaStars.length} real Gaia DR4 stars for masking!`);
    fs.writeFileSync(gaiaPath, JSON.stringify({ ra: TARGET_RA, dec: TARGET_DEC, count: gaiaStars.length, stars: gaiaStars }, null, 2));
  }

  // Query IMCCE SkyBoT (MPC) at the first epoch of each distinct night in our burst!
  console.log(`4) Querying IMCCE SkyBoT (MPC) for known Solar System bodies on each observing night...`);
  const skybotByNight = [];
  for (const nightMjd of distinctNights) {
    const firstOnNight = chosen.find((w) => Math.floor(w.mjd) === nightMjd);
    try {
      // Retry once; on a second failure keep the night with skybotFailed so the scanner reports UNVERIFIED, not UNKNOWN.
      const sb = await querySkyBoT(TARGET_RA, TARGET_DEC, firstOnNight.mjd, 0.08)
        .catch(() => querySkyBoT(TARGET_RA, TARGET_DEC, firstOnNight.mjd, 0.08));
      skybotByNight.push(sb);
      console.log(`   Night MJD ${firstOnNight.mjd.toFixed(4)} (${new Date((firstOnNight.mjd - 40587) * 86400000).toISOString().slice(0, 10)}): ${sb.count} known Solar System objects in 4.8' cone!`);
      sb.objects.forEach((o) => {
        console.log(`     -> ${o.name} (${o.objClass}, V=${o.vMag}, d=${o.distFromCenterArcsec.toFixed(1)}", rate=(${o.dRaArcsecHr.toFixed(1)}, ${o.dDecArcsecHr.toFixed(1)})"/h, Dh=${o.helioDistAU} AU)`);
      });
    } catch (e) {
      console.log(`   SkyBoT error on MJD ${firstOnNight.mjd.toFixed(4)} (after 1 retry):`, e.message);
      skybotByNight.push({ jd: firstOnNight.mjd + 2400000.5, mjd: firstOnNight.mjd, count: 0, objects: [], skybotFailed: true, error: e.message });
    }
  }

  fs.writeFileSync(
    path.join(OUT_DIR, "wild_manifest.json"),
    JSON.stringify({ target: { ra: TARGET_RA, dec: TARGET_DEC, sizePx: SIZE_PX, sizeArcmin: 4.0 }, warps: warpRecords, stacks: stackRecords, gaiaCount: gaiaStars.length, skybot: skybotByNight }, null, 2)
  );
  console.log("SUCCESS! Wild scan dataset saved to:", OUT_DIR);
}

main().catch((err) => {
  console.error("FATAL:", err);
  process.exit(1);
});
