// CFHT MegaCam 10-20 Year Archival Epoch-Blink Forensic Verifier
// Zero-dependency Node.js tool for planet9-pilot
//
// For every blind candidate from cfht_area_a_hunter.mjs (or ad-hoc --ra/--dec/--mjd):
//  1. Queries CADC ObsCore for historical CFHT MegaCam frames (>= 5 years earlier, e.g. 2004-2016)
//  2. Fetches tiny 30"x30" CADC SODA cutouts for BOTH the oldest/deepest archival CFHT epoch AND the discovery epoch
//  3. Fetches a 30"x30" Pan-STARRS1 deep static stack cutout (~2010-2014, r/i band)
//  4. Measures exact local SNR at (ra, dec) across all three eras -> instantly separates static Galactic stars/galaxies
//     (present 10-20 years ago!) from genuine moving Outer Solar System bodies (ABSENT 10-20 years ago!)
//  5. Outputs forensic JSON + side-by-side Epoch-Blink SVG board!
//
// Usage:
//   node cfht_epoch_blink.mjs --catalog=results/cfht_areaA_core_ra92p27_catalog.json [--top=15]
//   node cfht_epoch_blink.mjs --ra=92.187463 --dec=24.335547 --mjd=60231.58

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

async function fetchHard(url, opts = {}, timeoutMs = 25000) {
  const ac = new AbortController();
  const timer = setTimeout(() => ac.abort(), timeoutMs);
  try {
    const r = await fetch(url, { ...opts, signal: ac.signal });
    const buf = Buffer.from(await r.arrayBuffer());
    return { ok: r.ok, status: r.status, buf, text: () => buf.toString("utf8") };
  } finally {
    clearTimeout(timer);
  }
}

function parseHeaderAt(buf, startOff) {
  const header = {};
  let off = startOff, foundEnd = false;
  while (off + 2880 <= buf.length && !foundEnd) {
    for (let i = 0; i < 36; i++) {
      const card = buf.toString("ascii", off + i * 80, off + (i + 1) * 80);
      const key = card.slice(0, 8).trim();
      if (key === "END") { foundEnd = true; break; }
      if (card[8] === "=" && card[9] === " ") {
        let valStr = card.slice(10).split("/")[0].trim();
        if (valStr.startsWith("'")) header[key] = valStr.replace(/^'|'$/g, "").trim();
        else if (valStr === "T" || valStr === "F") header[key] = valStr === "T";
        else { const n = Number(valStr); header[key] = Number.isNaN(n) ? valStr : n; }
      }
    }
    off += 2880;
  }
  return { header, dataStart: off, foundEnd };
}

// Big-endian FITS pixel readers: [bytes per pixel, reader, isInteger]
const PIXEL_READERS = {
  16: [2, (b, p) => b.readInt16BE(p), true],
  32: [4, (b, p) => b.readInt32BE(p), true],
  [-32]: [4, (b, p) => b.readFloatBE(p), false],
  [-64]: [8, (b, p) => b.readDoubleBE(p), false],
};

export function parseAllImageHDUs(buf) {
  const images = [];
  let off = 0, primaryHdr = {}, idx = 0;
  while (off + 2880 <= buf.length) {
    const p = parseHeaderAt(buf, off);
    if (!p.foundEnd) break;
    const h = p.header;
    if (idx === 0) primaryHdr = h;
    const naxis = Number(h.NAXIS || 0), bitpix = Number(h.BITPIX || 8);
    let dataBytes = 0;
    if (naxis > 0) {
      dataBytes = Math.abs(bitpix) / 8;
      for (let k = 1; k <= naxis; k++) dataBytes *= Number(h[`NAXIS${k}`] || 0);
      dataBytes += Number(h.PCOUNT || 0);
    }
    const nextOff = p.dataStart + Math.ceil(dataBytes / 2880) * 2880;
    if (naxis === 2 && (idx === 0 || String(h.XTENSION || "").toUpperCase() === "IMAGE")) {
      const nx = Number(h.NAXIS1), ny = Number(h.NAXIS2);
      const bscale = Number.isFinite(h.BSCALE) ? h.BSCALE : 1.0;
      const bzero = Number.isFinite(h.BZERO) ? h.BZERO : 0.0;
      const blank = Number.isFinite(h.BLANK) ? h.BLANK : null;
      const data = new Float32Array(nx * ny);
      const ds = p.dataStart;
      const rd = PIXEL_READERS[bitpix];
      if (!rd) throw new Error(`Unsupported FITS BITPIX=${bitpix}`);
      const [nb, read, isInt] = rd;
      for (let i = 0; i < nx * ny; i++) {
        const pos = ds + i * nb;
        if (pos + nb > buf.length) { data[i] = NaN; continue; }
        const raw = read(buf, pos);
        // BLANK applies to integer data only; legacy -32768 sentinel kept for BITPIX 16
        if (isInt && ((blank !== null && raw === blank) || (bitpix === 16 && raw === -32768))) data[i] = NaN;
        else data[i] = bzero + bscale * raw;
      }
      images.push({ header: { ...primaryHdr, ...h }, nx, ny, data });
    }
    off = nextOff;
    idx++;
  }
  return images;
}

function buildWcsSkyToPixel(header, isCenteredCutout = false, nx = 0, ny = 0) {
  if (isCenteredCutout && nx > 0 && ny > 0) {
    return () => ({ x: nx / 2 - 0.5, y: ny / 2 - 0.5 });
  }
  const crval1 = header.CRVAL1, crval2 = header.CRVAL2;
  const crpix1 = header.CRPIX1, crpix2 = header.CRPIX2;
  const cd11 = header.CD1_1 ?? header.CDELT1 ?? 0, cd12 = header.CD1_2 ?? 0;
  const cd21 = header.CD2_1 ?? 0, cd22 = header.CD2_2 ?? header.CDELT2 ?? 0;
  const det = cd11 * cd22 - cd12 * cd21;
  if (!Number.isFinite(det) || Math.abs(det) < 1e-18) return null;
  const p1 = Array.from({ length: 11 }, (_, i) => header[`PV1_${i}`] ?? (i === 1 ? 1 : 0));
  const p2 = Array.from({ length: 11 }, (_, i) => header[`PV2_${i}`] ?? (i === 1 ? 1 : 0));
  const hasPV = Object.keys(header).some((k) => k.startsWith("PV1_"));
  const evalPV = (u, v) => {
    const r = Math.hypot(u, v), u2 = u * u, v2 = v * v, uv = u * v;
    return [
      p1[0] + p1[1] * u + p1[2] * v + p1[3] * r + p1[4] * u2 + p1[5] * uv + p1[6] * v2 + p1[7] * u2 * u + p1[8] * u2 * v + p1[9] * u * v2 + p1[10] * v2 * v,
      p2[0] + p2[1] * v + p2[2] * u + p2[3] * r + p2[4] * v2 + p2[5] * uv + p2[6] * u2 + p2[7] * v2 * v + p2[8] * v2 * u + p2[9] * v * u2 + p2[10] * u2 * u,
    ];
  };
  return (raDeg, decDeg) => {
    const ra0 = crval1 * DEG, dec0 = crval2 * DEG, ra = raDeg * DEG, dec = decDeg * DEG, dRa = ra - ra0;
    const denom = Math.sin(dec0) * Math.sin(dec) + Math.cos(dec0) * Math.cos(dec) * Math.cos(dRa);
    const xi = ((Math.cos(dec) * Math.sin(dRa)) / denom) / DEG;
    const eta = ((Math.cos(dec0) * Math.sin(dec) - Math.sin(dec0) * Math.cos(dec) * Math.cos(dRa)) / denom) / DEG;
    let u = xi, v = eta;
    if (hasPV) {
      const h = 1e-5;
      for (let it = 0; it < 4; it++) {
        const [f0, g0] = evalPV(u, v), df = f0 - xi, dg = g0 - eta;
        if (Math.hypot(df, dg) < 1e-9) break;
        const [fu, gu] = evalPV(u + h, v), [fv, gv] = evalPV(u, v + h);
        const j11 = (fu - f0) / h, j12 = (fv - f0) / h, j21 = (gu - g0) / h, j22 = (gv - g0) / h, jDet = j11 * j22 - j12 * j21;
        if (Math.abs(jDet) < 1e-18) break;
        u -= (j22 * df - j12 * dg) / jDet; v -= (-j21 * df + j11 * dg) / jDet;
      }
    }
    return { x: crpix1 + (cd22 * u - cd12 * v) / det - 1, y: crpix2 + (-cd21 * u + cd11 * v) / det - 1 };
  };
}

// Measured cross-survey WCS jitter; static-source search radius must be >= 3x this.
const WCS_JITTER_ARCSEC = 1.48;
// ponytail: PS1 3pi stack 5-sigma point-source depths are the published nominal values (Chambers+2016), not measured per cutout.
const PS1_STACK_DEPTH = { g: 23.3, r: 23.2, i: 23.1, z: 22.3, y: 21.4 };

function pixelScaleArcsec(h) {
  if (Number.isFinite(h.CD1_1)) return Math.sqrt(Math.abs(h.CD1_1 * (h.CD2_2 ?? 0) - (h.CD1_2 ?? 0) * (h.CD2_1 ?? 0))) * 3600;
  if (Number.isFinite(h.CDELT1) && Number.isFinite(h.CDELT2)) return Math.sqrt(Math.abs(h.CDELT1 * h.CDELT2)) * 3600;
  return NaN;
}
export const searchRadiusPx = (scaleArcsec) => Math.ceil((3 * WCS_JITTER_ARCSEC) / scaleArcsec);

// 5-sigma depth in a 1" radius aperture from the frame's own header ZP; null when the header carries no ZP.
// ponytail: assumes MAGZERO is a total-counts ZP and Elixir PHOT_C is per-second (adds 2.5 log10 EXPTIME).
function headerDepth5Sigma(h, sig, scale) {
  const zp = Number.isFinite(h.MAGZERO) ? h.MAGZERO
    : Number.isFinite(h.PHOT_C) && h.EXPTIME > 0 ? h.PHOT_C + 2.5 * Math.log10(h.EXPTIME) : null;
  if (zp === null) return null;
  return Number((zp - 2.5 * Math.log10(5 * sig * Math.sqrt(Math.PI) * (1.0 / scale))).toFixed(2));
}

function measureAtSky(images, ra, dec, isCentered = false, depthFn = null) {
  for (const img of images) {
    const scale = pixelScaleArcsec(img.header);
    if (!(scale > 0)) continue;
    const searchRadPx = searchRadiusPx(scale);
    const rIn = searchRadPx + 6, rOut = rIn + 16;
    const fn = buildWcsSkyToPixel(img.header, isCentered, img.nx, img.ny);
    if (!fn) continue;
    const p = fn(ra, dec);
    if (!p) continue;
    const cx = Math.round(p.x), cy = Math.round(p.y);
    if (cx < rOut || cx >= img.nx - rOut || cy < rOut || cy >= img.ny - rOut) continue;
    // Background annulus outside the search circle
    const bg = [];
    for (let dy = -rOut; dy <= rOut; dy++) for (let dx = -rOut; dx <= rOut; dx++) {
      const r2 = dx * dx + dy * dy;
      if (r2 < rIn * rIn || r2 > rOut * rOut) continue;
      const x = cx + dx, y = cy + dy;
      if (x < 0 || x >= img.nx || y < 0 || y >= img.ny) continue;
      const v = img.data[y * img.nx + x];
      if (Number.isFinite(v)) bg.push(v);
    }
    if (bg.length < 30) continue;
    bg.sort((a, b) => a - b);
    const med = bg[bg.length >> 1];
    const sig = (bg.map((v) => Math.abs(v - med)).sort((a, b) => a - b)[bg.length >> 1] || 1) * 1.4826;
    const ctrSnr = (img.data[cy * img.nx + cx] - med) / sig;
    // Peak of the 3x3 box-sum SNR (white-noise sigma = 3*sig) inside the search circle; nSearchPx feeds the trials correction.
    let peakSnr = -99, pkDx = 0, pkDy = 0, nSearchPx = 0;
    for (let dy = -searchRadPx; dy <= searchRadPx; dy++) for (let dx = -searchRadPx; dx <= searchRadPx; dx++) {
      if (dx * dx + dy * dy > searchRadPx * searchRadPx) continue;
      let sum = 0;
      for (let by = -1; by <= 1; by++) for (let bx = -1; bx <= 1; bx++) sum += img.data[(cy + dy + by) * img.nx + (cx + dx + bx)] - med;
      const s = sum / (3 * sig);
      if (!Number.isFinite(s)) continue;
      nSearchPx++;
      if (s > peakSnr) { peakSnr = s; pkDx = dx; pkDy = dy; }
    }
    // Extract 25x25 patch centered on (cx, cy) normalized by (v - med) / sig
    const patch = new Float32Array(25 * 25);
    for (let j = 0; j < 25; j++) for (let i = 0; i < 25; i++) {
      const x = cx + i - 12, y = cy + j - 12;
      const v = (x >= 0 && x < img.nx && y >= 0 && y < img.ny) ? img.data[y * img.nx + x] : NaN;
      patch[j * 25 + i] = Number.isFinite(v) ? (v - med) / sig : 0;
    }
    const depth5Sigma = depthFn ? depthFn(img.header, sig, scale) : null;
    return { valid: true, ctrSnr: +ctrSnr.toFixed(2), peakSnr: +peakSnr.toFixed(2), pkDx, pkDy, searchRadPx, nSearchPx, depth5Sigma, patch, filter: img.header.FILTER || "?" };
  }
  return { valid: false, ctrSnr: null, peakSnr: null, patch: null };
}

// Per-survey status at the candidate position. Thresholds are raised by the look-elsewhere floor sqrt(2 ln N)
// because the (>= 3x jitter) search circle contains N independent-ish trials.
export function archivalStatus(m, candMag) {
  if (!m?.valid) return "NO_DATA";
  const floor = Math.sqrt(2 * Math.log(Math.max(2, m.nSearchPx || 2)));
  if (m.peakSnr >= Math.max(4, floor + 1)) return "DETECTED";
  if (m.peakSnr >= Math.max(3, floor)) return "FAINT";
  // A non-detection only means "absent" if the survey is deep enough to have seen the candidate.
  if (Number.isFinite(candMag) && Number.isFinite(m.depth5Sigma) && candMag <= m.depth5Sigma) return "ABSENT";
  return "TOO_SHALLOW";
}

export function blinkVerdict(mPs1, mOld, mDisc, candMag) {
  const st = [archivalStatus(mPs1, candMag), archivalStatus(mOld, candMag)];
  if (st.includes("DETECTED")) return "REJECTED_STATIC_STAR_OR_GALAXY";
  if (st.includes("FAINT")) return "LIKELY_FAINT_STATIC_SOURCE";
  if (st.includes("ABSENT")) return archivalStatus(mDisc, -Infinity) === "DETECTED" ? "PASS_GENUINE_MOVING_OR_TRANSIENT" : "EMPTY_IN_ARCHIVE_WEAK_IN_DISC";
  if (st.includes("TOO_SHALLOW")) return "INCONCLUSIVE (too shallow)";
  return "NEEDS_MANUAL_CHECK";
}

// Discovery frame = exposure closest in time to the candidate's reference epoch.
export function nearestExposure(exposures, mjdRef) {
  const withMjd = (exposures || []).filter((e) => Number.isFinite(Number(e.mjd)));
  if (!withMjd.length || !Number.isFinite(mjdRef)) return (exposures || [])[0] || null;
  return withMjd.reduce((b, e) => (Math.abs(e.mjd - mjdRef) < Math.abs(b.mjd - mjdRef) ? e : b));
}

async function fetchPS1StackCutout(ra, dec, band = "r") {
  try {
    const listUrl = `https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=${ra.toFixed(5)}&dec=${dec.toFixed(5)}&filters=${band}&type=stack`;
    const lr = await fetchHard(listUrl, {}, 15000);
    if (!lr.ok) return null;
    const lines = lr.text().trim().split(/\r?\n/);
    if (lines.length < 2) return null;
    const cols = lines[0].trim().split(/\s+/), vals = lines[1].trim().split(/\s+/);
    const fname = vals[cols.indexOf("filename")];
    if (!fname) return null;
    const cutUrl = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(fname)}&ra=${ra.toFixed(5)}&dec=${dec.toFixed(5)}&size=120&format=fits`;
    const cr = await fetchHard(cutUrl, {}, 20000);
    if (!cr.ok || cr.buf.length < 2880) return null;
    return parseAllImageHDUs(cr.buf);
  } catch { return null; }
}

async function queryArchivalCFHT(ra, dec, maxMjd) {
  const adql = `
    SELECT TOP 500 obs_id, t_min, t_exptime, em_min, em_max
    FROM ivoa.ObsCore
    WHERE obs_collection='CFHT' AND instrument_name='MegaPrime' AND calib_level>=2
      AND dataproduct_type='image' AND t_exptime>=60
      AND CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', ${ra.toFixed(4)}, ${dec.toFixed(4)}, 0.45))=1
    ORDER BY t_min ASC
  `;
  const params = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql });
  try {
    const r = await fetchHard("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync", {
      method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body: params.toString()
    }, 30000);
    if (!r.ok) return [];
    const lines = r.text().trim().split(/\r?\n/);
    if (lines.length < 2) return [];
    const hdr = lines[0].split(",");
    return lines.slice(1).map((l) => {
      const p = l.split(","), o = {};
      hdr.forEach((h, i) => (o[h] = p[i]));
      const mjd = Number(o.t_min);
      const lam = Math.round(((Number(o.em_min) + Number(o.em_max)) / 2) * 1e9);
      return { obsId: String(o.obs_id).trim(), mjd, date: new Date((mjd - 40587) * 86400000).toISOString().slice(0, 10), exptime: Number(o.t_exptime), lam };
    }).filter((x) => Number.isFinite(x.mjd) && x.mjd < maxMjd - 365 * 4); // at least 4 years earlier!
  } catch { return []; }
}

async function fetchCadcMiniCutout(obsId, ra, dec) {
  const id = `cadc:CFHT/${obsId}p.fits.fz`;
  const u = `https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?ID=${encodeURIComponent(id)}&CIRCLE=${ra.toFixed(5)}+${dec.toFixed(5)}+0.008`;
  try {
    const r = await fetchHard(u, {}, 25000);
    if (!r.ok || r.buf.length < 2880) return null;
    return parseAllImageHDUs(r.buf);
  } catch { return null; }
}

function patchToSvgRects(patch, x0, y0, cellPx = 4) {
  if (!patch) return `<rect x="${x0}" y="${y0}" width="${25 * cellPx}" height="${25 * cellPx}" fill="#020617"/><text x="${x0 + 50}" y="${y0 + 54}" text-anchor="middle" fill="#64748b" font-size="10">N/A</text>`;
  let s = "";
  for (let j = 0; j < 25; j++) {
    for (let i = 0; i < 25; i++) {
      const v = patch[(24 - j) * 25 + i]; // North up
      const norm = Math.max(0, Math.min(1, (v + 1.5) / 10));
      const g = Math.round(norm * 255);
      const col = v > 6 ? `rgb(255,${Math.max(120, 255 - Math.round((v - 6) * 15))},60)` : `rgb(${Math.round(g * 0.7)},${Math.round(g * 0.85)},${g})`;
      s += `<rect x="${x0 + i * cellPx}" y="${y0 + j * cellPx}" width="${cellPx}" height="${cellPx}" fill="${col}"/>`;
    }
  }
  // Center reticle
  const cx = x0 + 12.5 * cellPx, cy = y0 + 12.5 * cellPx;
  s += `<circle cx="${cx}" cy="${cy}" r="10" fill="none" stroke="#38bdf8" stroke-width="1.2" stroke-dasharray="2,2"/>`;
  return s;
}

async function main() {
  let targets = [];
  let outPrefix = "cfht_epoch_blink";

  if (CLI.catalog) {
    const cat = JSON.parse(fs.readFileSync(CLI.catalog, "utf8"));
    const topN = CLI.top ? Number(CLI.top) : 15;
    outPrefix = `blink_${cat.prefix || path.basename(CLI.catalog, "_catalog.json")}`;
    targets = (cat.blindDetections || [])
      .sort((a, b) => (b.looSnr || b.snr || 0) - (a.looSnr || a.snr || 0))
      .slice(0, topN)
      .map((d, i) => ({
        name: `${d.tileId || "T"}_${d.scan === "SCAN_C_EXTREME_TNO_P9" ? "C" : "B"}${i + 1}`,
        ra: d.ra, dec: d.dec, mjdRef: d.mjdRef, distAU: d.distAU, snr: d.snr, looSnr: d.looSnr, rMag: d.approxRmag ?? null,
        discObsId: nearestExposure(cat.exposuresUsed, d.mjdRef)?.obsId || null,
      }));
  } else if (CLI.ra && CLI.dec) {
    targets = [{ name: "ADHOC", ra: Number(CLI.ra), dec: Number(CLI.dec), mjdRef: Number(CLI.mjd || 60231), distAU: Number(CLI.dist || 500), snr: 0, looSnr: 0, rMag: CLI.mag ? Number(CLI.mag) : null, discObsId: CLI.obs || null }];
  } else {
    console.log("Usage: node cfht_epoch_blink.mjs --catalog=results/cfht_*_catalog.json [--top=15]");
    process.exit(0);
  }

  console.log(`=== CFHT 10-20 YEAR ARCHIVAL EPOCH-BLINK VERIFIER (${targets.length} candidates) ===`);
  if (!targets.length) { console.log("No candidates to verify!"); process.exit(0); }

  // Query archival CFHT frames (>= 4 years earlier) ONCE for the field center!
  const cRa = targets.reduce((s, t) => s + t.ra, 0) / targets.length;
  const cDec = targets.reduce((s, t) => s + t.dec, 0) / targets.length;
  const minMjd = Math.min(...targets.map((t) => t.mjdRef || 60000));
  const oldFrames = await queryArchivalCFHT(cRa, cDec, minMjd);
  // Prefer r/i/g deep frame >= 60s
  oldFrames.sort((a, b) => ((b.lam >= 540 && b.lam <= 720 ? 200 : 0) + b.exptime) - ((a.lam >= 540 && a.lam <= 720 ? 200 : 0) + a.exptime));
  const bestOld = oldFrames[0] || null;
  console.log(`Historical CFHT frames (>=4 yr older) covering field: ${oldFrames.length}` + (bestOld ? ` | Best: obs=${bestOld.obsId} (${bestOld.date}, ${Math.round(bestOld.exptime)}s, ~${bestOld.lam}nm)` : " (will use PS1 deep stack)"));

  const results = [];
  for (const t of targets) {
    const [ps1Imgs, oldImgs, discImgs] = await Promise.all([
      fetchPS1StackCutout(t.ra, t.dec, "r"),
      bestOld ? fetchCadcMiniCutout(bestOld.obsId, t.ra, t.dec) : Promise.resolve(null),
      t.discObsId ? fetchCadcMiniCutout(t.discObsId, t.ra, t.dec) : Promise.resolve(null),
    ]);
    const mPs1 = ps1Imgs ? measureAtSky(ps1Imgs, t.ra, t.dec, true, () => PS1_STACK_DEPTH.r) : { valid: false };
    const mOld = oldImgs ? measureAtSky(oldImgs, t.ra, t.dec, false, headerDepth5Sigma) : { valid: false };
    const mDisc = discImgs ? measureAtSky(discImgs, t.ra, t.dec, false) : { valid: false };

    const verdict = blinkVerdict(mPs1, mOld, mDisc, t.rMag);

    console.log(`  [${t.name}] RA=${t.ra.toFixed(5)} Dec=${t.dec.toFixed(5)} (D~${t.distAU}AU SNR=${t.snr}σ) | PS1_pk=${mPs1.peakSnr ?? "N/A"}σ | OldCFHT(${bestOld?.date || "none"})_pk=${mOld.peakSnr ?? "N/A"}σ | Disc_pk=${mDisc.peakSnr ?? "N/A"}σ -> ${verdict}`);
    results.push({ ...t, bestOldDate: bestOld?.date || null, mPs1: { valid: mPs1.valid, ctrSnr: mPs1.ctrSnr, peakSnr: mPs1.peakSnr, depth5Sigma: mPs1.depth5Sigma ?? null, searchRadPx: mPs1.searchRadPx ?? null, status: archivalStatus(mPs1, t.rMag) }, mOld: { valid: mOld.valid, ctrSnr: mOld.ctrSnr, peakSnr: mOld.peakSnr, depth5Sigma: mOld.depth5Sigma ?? null, searchRadPx: mOld.searchRadPx ?? null, status: archivalStatus(mOld, t.rMag) }, mDisc: { valid: mDisc.valid, ctrSnr: mDisc.ctrSnr, peakSnr: mDisc.peakSnr }, verdict, _patches: { old: mOld.patch, ps1: mPs1.patch, disc: mDisc.patch } });
  }

  // Render SVG Epoch-Blink Board
  const W = 960, rowH = 132, H = 85 + results.length * rowH;
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#090f1d;font-family:Segoe UI,Arial,sans-serif">`;
  svg += `<text x="${W / 2}" y="32" text-anchor="middle" fill="#f8fafc" font-size="18" font-weight="bold">CFHT 10–20 YEAR EPOCH-BLINK FORENSIC BOARD (${outPrefix})</text>`;
  svg += `<text x="${W / 2}" y="52" text-anchor="middle" fill="#94a3b8" font-size="11.5">Left: Historical CFHT (${bestOld?.date || "N/A"}) | Center: Pan-STARRS1 Stack (2010–2014) | Right: 2023 Discovery Frame | 100px = 4.7"–6.2"</text>`;

  results.forEach((r, idx) => {
    const y0 = 72 + idx * rowH;
    const vCol = r.verdict.startsWith("PASS") ? "#22c55e" : (r.verdict.startsWith("REJECT") ? "#ef4444" : "#f59e0b");
    svg += `<rect x="18" y="${y0}" width="${W - 36}" height="${rowH - 12}" rx="8" fill="#0f172a" stroke="#1e293b"/>`;
    svg += patchToSvgRects(r._patches.old, 32, y0 + 10, 4);
    svg += patchToSvgRects(r._patches.ps1, 148, y0 + 10, 4);
    svg += patchToSvgRects(r._patches.disc, 264, y0 + 10, 4);
    svg += `<text x="384" y="${y0 + 28}" fill="#f8fafc" font-size="13" font-weight="bold">${r.name}  (D ~ ${r.distAU} AU, r ~ ${r.rMag})</text>`;
    svg += `<text x="384" y="${y0 + 48}" fill="#94a3b8" font-size="11">RA = ${r.ra.toFixed(5)}°, Dec = +${r.dec.toFixed(5)}° | Blind SNR = ${r.snr}σ (LOO ${r.looSnr}σ)</text>`;
    svg += `<text x="384" y="${y0 + 68}" fill="#cbd5e1" font-size="11">Archival CFHT (${r.bestOldDate || "N/A"}): pk=${r.mOld.peakSnr ?? "N/A"}σ | PS1 Stack: pk=${r.mPs1.peakSnr ?? "N/A"}σ | 2023 Disc: pk=${r.mDisc.peakSnr ?? "N/A"}σ</text>`;
    svg += `<rect x="384" y="${y0 + 80}" width="320" height="24" rx="5" fill="${vCol}" fill-opacity="0.18" stroke="${vCol}"/>`;
    svg += `<text x="544" y="${y0 + 96}" text-anchor="middle" fill="${vCol}" font-size="11" font-weight="bold">${r.verdict}</text>`;
  });
  svg += `</svg>`;

  const outJson = path.join(__dirname, "results", `${outPrefix}.json`);
  const outSvg = path.join(__dirname, "results", `${outPrefix}.svg`);
  fs.writeFileSync(outJson, JSON.stringify({ generatedAt: new Date().toISOString(), bestOldFrame: bestOld, targets: results.map(({ _patches, ...rest }) => rest) }, null, 2));
  fs.writeFileSync(outSvg, svg);
  console.log(`\nSaved Epoch-Blink JSON -> ${outJson}`);
  console.log(`Saved Epoch-Blink SVG  -> ${outSvg}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  main().catch((e) => { console.error("FATAL:", e); process.exit(1); });
}
