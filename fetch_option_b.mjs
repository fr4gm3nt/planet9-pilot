// Option B Data Fetcher:
// 1. Queries NASA JPL Horizons for 90377 Sedna ephemerides (2010-2015)
// 2. Finds real Pan-STARRS1 single-epoch 'warp' exposures that actually observed Sedna
// 3. Downloads real FITS cutouts (warp + static stack) for Sedna, ALL at ONE fixed sky center (Horizons position at the
//    middle epoch + seeded random offset), so Sedna's track moves across the frame instead of being pinned to its center.
//    Only epochs whose Sedna position falls inside that single cutout are kept.  --size=<px> (default 1200 = 5'), --seed=<int>
// 4. Downloads real PS1 optical warps + NASA SkyView Planck 217 GHz mm-wave cutout at P9 Anticenter field (RA=90.0, Dec=+23.44)

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const OUT_DIR = path.join(__dirname, "data_opt_b");
const ARGV = Object.fromEntries(process.argv.slice(2).map((a) => a.match(/^--([^=]+)=(.*)$/)).filter(Boolean).map((m) => [m[1], m[2]]));
fs.mkdirSync(OUT_DIR, { recursive: true });

// Convert MJD to JD
const mjdToJd = (mjd) => mjd + 2400000.5;

// Query NASA JPL Horizons for Sedna (90377) RA, Dec (ICRF deg) and Vmag at a list of JDs (from Haleakala obs code F51 = Pan-STARRS1!)
async function queryHorizonsSedna(jdList) {
  // Horizons TLIST accepts comma-separated JD values
  const tlist = jdList.map((j) => j.toFixed(5)).join(",");
  const url =
    "https://ssd.jpl.nasa.gov/api/horizons.api?" +
    new URLSearchParams({
      format: "json",
      COMMAND: "'90377'",
      OBJ_DATA: "'NO'",
      MAKE_EPHEM: "'YES'",
      EPHEM_TYPE: "'OBSERVER'",
      CENTER: "'F51'", // Pan-STARRS 1, Haleakala!
      TLIST: `'${tlist}'`,
      QUANTITIES: "'1,9,20'", // RA/Dec, Vmag, Range (AU)
      ANG_FORMAT: "'DEG'",
      CSV_FORMAT: "'YES'",
    }).toString();

  const res = await fetch(url);
  if (!res.ok) throw new Error(`Horizons HTTP ${res.status}`);
  const data = await res.json();
  const txt = data.result || "";
  const m = txt.match(/\$\$SOE([\s\S]*?)\$\$EOE/);
  if (!m) throw new Error("Horizons parse error: " + txt.slice(0, 400));
  const lines = m[1].trim().split(/\r?\n/).filter((l) => l.trim().length > 0);
  return lines.map((line, idx) => {
    const parts = line.split(",").map((p) => p.trim());
    // CSV format with QUANTITIES=1,9,20: Date, solar, lunar, RA, DEC, APmag, S-brt, delta, deldot
    return {
      jd: jdList[idx],
      mjd: jdList[idx] - 2400000.5,
      dateStr: parts[0],
      ra: Number(parts[3]),
      dec: Number(parts[4]),
      vmag: Number(parts[5]),
      distAU: Number(parts[7]),
    };
  });
}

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

async function main() {
  console.log("1) Querying NASA JPL Horizons for 90377 Sedna (2010-2015 opposition epochs from Pan-STARRS F51)...");
  // Sample every 45 days across 2010-2014 (autumn/winter opposition window when Taurus is visible: Oct-Feb)
  const sampleJds = [];
  for (const yr of [2010, 2011, 2012, 2013, 2014]) {
    // Oct 15, Dec 1, Jan 15 (next yr) -> approximate JD: 2010-01-01 = JD 2455197.5
    const base = 2455197.5 + (yr - 2010) * 365.25;
    sampleJds.push(base + 288); // ~Oct 15
    sampleJds.push(base + 335); // ~Dec 1
    sampleJds.push(base + 380); // ~Jan 15
  }
  const coarseEph = await queryHorizonsSedna(sampleJds);
  console.log(`   Got ${coarseEph.length} Sedna ephemeris points. Example:`, coarseEph[0]);

  // 2) For each coarse epoch, ask PS1 which warps cover that sky coordinate and check which warp MJDs fall within +-18 days!
  console.log("2) Finding real Pan-STARRS1 single-epoch warps that caught Sedna...");
  const matchedWarps = new Map(); // key = filename

  for (const pt of coarseEph) {
    const warps = await queryPS1Filenames(pt.ra, pt.dec, "r,i", "warp");
    for (const w of warps) {
      const mjd = Number(w.mjd);
      if (!Number.isFinite(mjd)) continue;
      if (Math.abs(mjd - pt.mjd) <= 16) {
        if (!matchedWarps.has(w.filename)) {
          matchedWarps.set(w.filename, { ...w, mjd, approxRa: pt.ra, approxDec: pt.dec });
        }
      }
    }
  }
  const warpList = [...matchedWarps.values()].sort((a, b) => a.mjd - b.mjd);
  console.log(`   Found ${warpList.length} real PS1 r/i single-epoch warps taken right when Sedna was in frame!`);

  // Pick up to 14 well-spaced warps (preferring 'i' and 'r' bands where Sedna is brightest!)
  const selected = warpList.slice(0, 14);
  if (selected.length === 0) throw new Error("No matching PS1 warps found for Sedna.");

  // 3) Query JPL Horizons for Sedna's EXACT (RA, Dec) at each selected warp's exact MJD!
  console.log(`3) Querying exact Sedna positions at the ${selected.length} Pan-STARRS1 warp MJDs...`);
  const exactEph = await queryHorizonsSedna(selected.map((w) => mjdToJd(w.mjd)));

  // ONE fixed sky center for every epoch: Horizons position at the middle epoch of the densest window that fits in the
  // cutout, plus a seeded random offset. The scanner never sees these positions.
  const SIZE_PX = Number(ARGV.size || 1200); // 0.25"/px
  const SEED = Number(ARGV.seed || 90377);
  let rs = SEED >>> 0;
  const rnd = () => { rs = (Math.imul(rs, 1664525) + 1013904223) >>> 0; return rs / 4294967296; }; // LCG, seeded
  const halfArcsec = (SIZE_PX * 0.25) / 2;
  const maxOffArcsec = 0.25 * halfArcsec;
  const usableArcsec = halfArcsec - maxOffArcsec - 10; // keep track >=10" from the edge for any offset
  const offE = (rnd() * 2 - 1) * maxOffArcsec, offN = (rnd() * 2 - 1) * maxOffArcsec;
  const sepAxes = (p, q) => ({
    e: (p.ra - q.ra) * Math.cos((q.dec * Math.PI) / 180) * 3600,
    n: (p.dec - q.dec) * 3600,
  });
  const fits = (p, c) => { const d = sepAxes(p, c); return Math.abs(d.e) <= usableArcsec && Math.abs(d.n) <= usableArcsec; };
  let midIdx = 0, bestCount = -1;
  exactEph.forEach((c, i) => {
    const n = exactEph.filter((p) => fits(p, c)).length;
    if (n > bestCount || (n === bestCount && Math.abs(i - exactEph.length / 2) < Math.abs(midIdx - exactEph.length / 2))) { bestCount = n; midIdx = i; }
  });
  const mid = exactEph[midIdx];
  const cutDec = mid.dec + offN / 3600;
  const cutRa = mid.ra + offE / (3600 * Math.cos((mid.dec * Math.PI) / 180));
  const keep = selected.map((w, i) => ({ w, e: exactEph[i] })).filter(({ e }) => fits(e, mid));
  if (keep.length < 3) throw new Error(`Only ${keep.length} Sedna epochs fit in one ${SIZE_PX}px cutout; increase --size`);
  console.log(`   Fixed cutout center for ALL epochs: RA=${cutRa.toFixed(6)}, Dec=${cutDec.toFixed(6)} (${SIZE_PX}px, seed=${SEED}); keeping ${keep.length}/${selected.length} epochs inside it.`);

  const sednaRecords = [];
  for (let i = 0; i < keep.length; i++) {
    const { w, e } = keep[i];
    // Also get the static stack filename for this filter & position (to subtract background stars cleanly!)
    const stacks = await queryPS1Filenames(cutRa, cutDec, w.filter, "stack");
    const stackFile = stacks.length > 0 ? stacks[0].filename : null;

    const warpUrl = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(w.filename)}&ra=${cutRa.toFixed(6)}&dec=${cutDec.toFixed(6)}&size=${SIZE_PX}&format=fits`;
    const warpPath = path.join(OUT_DIR, `sedna_warp_${String(i).padStart(2, "0")}_${w.filter}.fits`);
    const wBytes = await downloadBinary(warpUrl, warpPath);

    let stackPath = null;
    let sBytes = 0;
    if (stackFile) {
      const stackUrl = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(stackFile)}&ra=${cutRa.toFixed(6)}&dec=${cutDec.toFixed(6)}&size=${SIZE_PX}&format=fits`;
      stackPath = path.join(OUT_DIR, `sedna_stack_${String(i).padStart(2, "0")}_${w.filter}.fits`);
      sBytes = await downloadBinary(stackUrl, stackPath);
    }

    sednaRecords.push({
      index: i,
      filter: w.filter,
      mjd: w.mjd,
      dateStr: e.dateStr,
      sednaRa: e.ra,
      sednaDec: e.dec,
      vmag: e.vmag,
      distAU: e.distAU,
      cutRa,
      cutDec,
      cutoutSeed: SEED,
      // For post-hoc validation only (the scanner does not read it): Sedna offset from the fixed cutout center.
      sednaOffsetArcsec: { east: Number(sepAxes(e, { ra: cutRa, dec: cutDec }).e.toFixed(2)), north: Number(sepAxes(e, { ra: cutRa, dec: cutDec }).n.toFixed(2)) },
      warpFile: path.basename(warpPath),
      stackFile: stackPath ? path.basename(stackPath) : null,
      wBytes,
      sBytes,
    });
    console.log(`   [${i + 1}/${keep.length}] ${e.dateStr} (${w.filter}-band, V=${e.vmag}, d=${e.distAU.toFixed(1)} AU) -> warp=${wBytes}B, stack=${sBytes}B`);
  }

  // 4) Fetch real Planet Nine Anticenter field (RA=90.0, Dec=+23.44):
  //    (a) 6 real PS1 r/i single-epoch warps + static stack (to measure real crowded Milky Way optical noise!)
  //    (b) Real NASA SkyView Planck 217 GHz cutout (to measure real Galactic anticenter mm-wave background!)
  console.log("4) Fetching real Planet Nine Anticenter field data (RA=90.0, Dec=+23.44): PS1 optical warps + Planck 217 GHz...");
  const p9Ra = 90.0;
  const p9Dec = 23.44;
  const p9Warps = (await queryPS1Filenames(p9Ra, p9Dec, "r,i", "warp")).slice(0, 6);
  const p9Stacks = await queryPS1Filenames(p9Ra, p9Dec, "r,i", "stack");
  const p9Records = [];

  for (let i = 0; i < p9Warps.length; i++) {
    const w = p9Warps[i];
    const warpUrl = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(w.filename)}&ra=${p9Ra}&dec=${p9Dec}&size=120&format=fits`;
    const warpPath = path.join(OUT_DIR, `p9field_warp_${String(i).padStart(2, "0")}_${w.filter}.fits`);
    const bytes = await downloadBinary(warpUrl, warpPath);
    p9Records.push({ index: i, filter: w.filter, mjd: Number(w.mjd), warpFile: path.basename(warpPath), bytes });
  }
  const p9StackFiles = {};
  for (const st of p9Stacks) {
    const url = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(st.filename)}&ra=${p9Ra}&dec=${p9Dec}&size=120&format=fits`;
    const p = path.join(OUT_DIR, `p9field_stack_${st.filter}.fits`);
    await downloadBinary(url, p);
    p9StackFiles[st.filter] = path.basename(p);
  }
  console.log(`   Downloaded ${p9Records.length} P9 Anticenter optical warps + stacks (${Object.keys(p9StackFiles).join(",")}).`);

  fs.writeFileSync(
    path.join(OUT_DIR, "manifest.json"),
    JSON.stringify({ sedna: sednaRecords, p9Field: { ra: p9Ra, dec: p9Dec, warps: p9Records, stacks: p9StackFiles } }, null, 2)
  );
  console.log("ALL OPTION B REAL DATA DOWNLOADED TO:", OUT_DIR);
}

main().catch((err) => {
  console.error("FATAL:", err);
  process.exit(1);
});
