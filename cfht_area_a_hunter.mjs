// CFHT MegaCam 3.6m (Maunakea, MPC 568) — Area A Galactic-Anticenter SODA Cutout Hunter
// Zero-dependency Node.js engine for planet9-pilot
//
// Targets the Area A blind spot (RA 75-105 deg, Dec +14..+26 deg, |b| < 12 deg) where DECam & DES have 0 bursts
// and Legacy Survey DR10 has no coverage, by:
//  1. Querying public CADC IVOA ObsCore TAP for calibrated (calib_level >= 2) MegaPrime exposures
//  2. Streaming server-side uncompressed FITS cutouts via CADC SODA (caom2ops/sync, ~2-5 MB per frame!)
//  3. Stitching multi-CCD cutouts onto a 960x960 (4'x4', 0.25"/px) North-up TAN grid via exact TPV/TAN WCS
//  4. Measuring empirical Gaia DR4 astrometry, photometric zeropoint ZP, and seeing FWHM; rejecting cloudy/bad-seeing frames
//  5. Flux-scaling all passing warps to ZP=30.0 and building a per-night median static stack (100% matched CFHT PSF/filter,
//     works seamlessly even at |b| = 2 deg in the Galactic Plane with zero moving-object self-subtraction!)
//  6. Running wild_scan_run.mjs (3D parallax Shift-and-Stack: Scan B 30-120 AU & Scan C 130-900 AU) + SkyBoT (MPC 568)
//
// Usage:
//   node cfht_area_a_hunter.mjs --ra=78.061 --dec=18.975 --band=r --date-min=2023-09-01 --date-max=2023-10-01 --prefix=cfht_areaA_ra78p06 [--grid=3] [--max-frames=12] [--self-test]

import fs from "node:fs";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;

function parseArgs() {
  const args = { flags: new Set() };
  for (const a of process.argv.slice(2)) {
    const m = a.match(/^--([^=]+)=(.*)$/);
    if (m) args[m[1]] = m[2];
    else if (a.startsWith("--")) args.flags.add(a.slice(2));
  }
  return args;
}

const CLI = parseArgs();
const FIELD_RA = CLI.ra !== undefined ? Number(CLI.ra) : 78.061;
const FIELD_DEC = CLI.dec !== undefined ? Number(CLI.dec) : 18.975;
const FIX_CENTER = CLI.flags.has("fix-center"); // tile grid centred exactly on --ra/--dec (+offsets), not on the mean exposure centre
const SELECT_RA = CLI["select-ra"] !== undefined ? Number(CLI["select-ra"]) : FIELD_RA; // exposures are picked by footprint containing this point
const SELECT_DEC = CLI["select-dec"] !== undefined ? Number(CLI["select-dec"]) : FIELD_DEC;
const BAND = (CLI.band || "r").toLowerCase();
const DATE_MIN = CLI["date-min"] || "2008-01-01";
const DATE_MAX = CLI["date-max"] || "2026-12-31";
const MIN_EXPTIME = CLI.minexp ? Number(CLI.minexp) : 60;
const MAX_FRAMES = CLI["max-frames"] ? Number(CLI["max-frames"]) : 12;
const MAX_SPAN_DAYS = CLI["max-span"] ? Number(CLI["max-span"]) : 45;
const GRID_N = CLI.grid ? Math.max(1, Number(CLI.grid)) : 3; // 3x3 = 9 tiles (~0.04 deg^2), 5x5 = 25 tiles (~0.11 deg^2)
const OFFSET_RA_DEG = CLI["offset-ra"] ? Number(CLI["offset-ra"]) : 0;
const OFFSET_DEC_DEG = CLI["offset-dec"] ? Number(CLI["offset-dec"]) : 0;
const TILE_STEP_ARCMIN = CLI["tile-step"] ? Number(CLI["tile-step"]) : 3.85;
const MAX_FWHM_PX = CLI["max-fwhm"] ? Number(CLI["max-fwhm"]) : 6.0; // 6.0 px @ 0.25"/px = 1.50"
const MAX_ZP_DROP = CLI["max-zp-drop"] ? Number(CLI["max-zp-drop"]) : 0.85; // reject frames >0.85 mag cloudier than field median
const SIZE_PX = 960; // 4' x 4' at 0.25"/px
const SELF_TEST = CLI.flags.has("self-test");
const KEEP_FITS = CLI.flags.has("keep-fits");
const REF_OLD = CLI.flags.has("ref-old"); // Use 10-20 yr archival CFHT frame as static reference stack (zero self-sub for >600 AU!)
const REUSE_CATALOG = CLI["reuse-catalog"] ? path.resolve(CLI["reuse-catalog"]) : null;
const PREFIX = CLI.prefix || `cfht_areaA_ra${FIELD_RA.toFixed(2).replace(".", "p")}`;
const WORK_DIR = path.resolve(CLI.workdir || path.join(__dirname, `data_${PREFIX}`));
const OUT_DIR = path.resolve(CLI.out || path.join(__dirname, "results"));
const MIN_GAIA_MATCHES = CLI["min-gaia"] ? Number(CLI["min-gaia"]) : 5; // frames with fewer matched Gaia stars have no measured ZP/FWHM -> rejected
const MIN_OVERLAP = CLI["min-overlap"] ? Number(CLI["min-overlap"]) : 0.65; // MegaCam inter-row CCD gaps (~80") can cut ~1/3 of a 4' tile; chip-gap NaNs are handled downstream
const ONLY_TILES = CLI["only-tiles"] ? new Set(CLI["only-tiles"].split(",").map((x) => x.trim()).filter(Boolean)) : null; // e.g. CFHT_T2_2 (re-run selected tiles only; grid geometry unchanged)
const EXCLUDE_OBS = new Set((CLI["exclude-obs"] || "").split(",").map((x) => x.trim()).filter(Boolean)); // obsIds dropped per-tile AFTER planning (tile centres stay identical)
const NEG_HOLE_K = CLI["neg-k"] ? Number(CLI["neg-k"]) : 5.0; // static-stack negative-defect cut at median - K*sigma

// ======================== FITS READER (MULTI-EXTENSION UNCOMPRESSED IMAGE) & WRITER ========================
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

function parseAllImageHDUs(buf) {
  const images = [];
  let off = 0;
  let primaryHdr = {};
  let idx = 0;
  while (off + 2880 <= buf.length) {
    const p = parseHeaderAt(buf, off);
    if (!p.foundEnd) break;
    const h = p.header;
    if (idx === 0) primaryHdr = h;
    const naxis = Number(h.NAXIS || 0);
    const bitpix = Number(h.BITPIX || 8);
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
      if (bitpix === 16) {
        for (let i = 0; i < nx * ny; i++) {
          const pos = ds + i * 2;
          if (pos + 2 > buf.length) { data[i] = NaN; continue; }
          const raw = buf.readInt16BE(pos);
          if ((blank !== null && raw === blank) || raw === -32768) data[i] = NaN;
          else data[i] = bzero + bscale * raw;
        }
      } else if (bitpix === -32) {
        for (let i = 0; i < nx * ny; i++) {
          const pos = ds + i * 4;
          data[i] = pos + 4 <= buf.length ? buf.readFloatBE(pos) : NaN;
        }
      } else if (bitpix === 32) {
        for (let i = 0; i < nx * ny; i++) {
          const pos = ds + i * 4;
          data[i] = pos + 4 <= buf.length ? bzero + bscale * buf.readInt32BE(pos) : NaN;
        }
      }
      images.push({ header: { ...primaryHdr, ...h }, nx, ny, data });
    }
    off = nextOff;
    idx++;
  }
  return images;
}

function writeFITS(filePath, nx, ny, data, headerCards) {
  const cards = [];
  const addCard = (key, val) => {
    const k = key.padEnd(8, " ").slice(0, 8);
    let v;
    if (typeof val === "boolean") v = (val ? "T" : "F").padStart(20, " ");
    else if (typeof val === "number") v = Number.isInteger(val) ? String(val).padStart(20, " ") : val.toExponential(10).replace("e", "E").padStart(20, " ");
    else v = `'${String(val).slice(0, 60)}'`.padEnd(20, " ");
    cards.push(`${k}= ${v}`.padEnd(80, " ").slice(0, 80));
  };
  addCard("SIMPLE", true);
  addCard("BITPIX", -32);
  addCard("NAXIS", 2);
  addCard("NAXIS1", nx);
  addCard("NAXIS2", ny);
  for (const [k, v] of Object.entries(headerCards)) addCard(k, v);
  cards.push("END".padEnd(80, " "));
  while (cards.length % 36 !== 0) cards.push(" ".repeat(80));
  const hdrBuf = Buffer.from(cards.join(""), "ascii");
  const dataBytes = nx * ny * 4;
  const padded = Math.ceil(dataBytes / 2880) * 2880;
  const dataBuf = Buffer.alloc(padded);
  for (let i = 0; i < nx * ny; i++) dataBuf.writeFloatBE(data[i], i * 4);
  fs.writeFileSync(filePath, Buffer.concat([hdrBuf, dataBuf]));
  return hdrBuf.length + dataBuf.length;
}

// ======================== EXACT TPV / TAN WCS + MULTI-CCD STITCHING REPROJECTION ========================
function buildTPV(header) {
  const crval1 = header.CRVAL1, crval2 = header.CRVAL2;
  const crpix1 = header.CRPIX1, crpix2 = header.CRPIX2;
  const cd11 = header.CD1_1 ?? 0, cd12 = header.CD1_2 ?? 0;
  const cd21 = header.CD2_1 ?? 0, cd22 = header.CD2_2 ?? 0;
  const det = cd11 * cd22 - cd12 * cd21;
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

  const skyToPixel = (raDeg, decDeg) => {
    const ra0 = crval1 * DEG, dec0 = crval2 * DEG;
    const ra = raDeg * DEG, dec = decDeg * DEG;
    const dRa = ra - ra0;
    const denom = Math.sin(dec0) * Math.sin(dec) + Math.cos(dec0) * Math.cos(dec) * Math.cos(dRa);
    const xi = ((Math.cos(dec) * Math.sin(dRa)) / denom) / DEG;
    const eta = ((Math.cos(dec0) * Math.sin(dec) - Math.sin(dec0) * Math.cos(dec) * Math.cos(dRa)) / denom) / DEG;
    let u = xi, v = eta;
    if (hasPV) {
      const h = 1e-5;
      for (let it = 0; it < 4; it++) {
        const [f0, g0] = evalPV(u, v);
        const df = f0 - xi, dg = g0 - eta;
        if (Math.hypot(df, dg) < 1e-9) break;
        const [fu, gu] = evalPV(u + h, v), [fv, gv] = evalPV(u, v + h);
        const j11 = (fu - f0) / h, j12 = (fv - f0) / h, j21 = (gu - g0) / h, j22 = (gv - g0) / h;
        const jDet = j11 * j22 - j12 * j21;
        if (Math.abs(jDet) < 1e-18) break;
        u -= (j22 * df - j12 * dg) / jDet;
        v -= (-j21 * df + j11 * dg) / jDet;
      }
    }
    return { x: crpix1 + (cd22 * u - cd12 * v) / det - 1, y: crpix2 + (-cd21 * u + cd11 * v) / det - 1 };
  };
  return { skyToPixel };
}

function targetPixelToSky(ra0Deg, dec0Deg, nx, ny, x, y) {
  const cdelt = 0.25 / 3600;
  const xi = -(x - (nx / 2 - 0.5)) * cdelt * DEG;
  const eta = (y - (ny / 2 - 0.5)) * cdelt * DEG;
  const ra0 = ra0Deg * DEG, dec0 = dec0Deg * DEG;
  const denom = Math.cos(dec0) - eta * Math.sin(dec0);
  const ra = (((ra0 + Math.atan2(xi, denom)) / DEG) % 360 + 360) % 360;
  const dec = Math.atan2(Math.sin(dec0) + eta * Math.cos(dec0), Math.hypot(xi, denom)) / DEG;
  return { ra, dec };
}

function targetSkyToPixel(ra0Deg, dec0Deg, nx, ny, raDeg, decDeg) {
  const cdelt = 0.25 / 3600;
  const ra0 = ra0Deg * DEG, dec0 = dec0Deg * DEG;
  const ra = raDeg * DEG, dec = decDeg * DEG;
  const dRa = ra - ra0;
  const denom = Math.sin(dec0) * Math.sin(dec) + Math.cos(dec0) * Math.cos(dec) * Math.cos(dRa);
  const xi = (Math.cos(dec) * Math.sin(dRa)) / denom;
  const eta = (Math.cos(dec0) * Math.sin(dec) - Math.sin(dec0) * Math.cos(dec) * Math.cos(dRa)) / denom;
  return { x: nx / 2 - 0.5 - xi / (cdelt * DEG), y: ny / 2 - 0.5 + eta / (cdelt * DEG) };
}

// Reproject & stitch all overlapping CCD HDUs in a CADC cutout FITS onto a 960x960 TAN tile
function reprojectMultiCCD(images, ra0, dec0, nx, ny) {
  const out = new Float32Array(nx * ny).fill(NaN);
  const step = 16, gx = Math.ceil(nx / step) + 1, gy = Math.ceil(ny / step) + 1;

  for (const src of images) {
    if (!Number.isFinite(src.header.CRVAL1) || !Number.isFinite(src.header.CD1_1)) continue;
    const tpv = buildTPV(src.header);
    const mapX = new Float64Array(gx * gy), mapY = new Float64Array(gx * gy);
    for (let j = 0; j < gy; j++) {
      const py = Math.min(ny - 1, j * step);
      for (let i = 0; i < gx; i++) {
        const px = Math.min(nx - 1, i * step);
        const sky = targetPixelToSky(ra0, dec0, nx, ny, px, py);
        const sp = tpv.skyToPixel(sky.ra, sky.dec);
        mapX[j * gx + i] = sp.x;
        mapY[j * gx + i] = sp.y;
      }
    }
    const snx = src.nx, sny = src.ny, sdata = src.data;
    // Subtract per-CCD sky median & reject negative dead pixels / chip-edge undershoots (< -7 sigma)!
    const sv = [];
    for (let k = 0; k < sdata.length; k += 17) if (Number.isFinite(sdata[k])) sv.push(sdata[k]);
    sv.sort((a, b) => a - b);
    const ccdMed = sv[sv.length >> 1] || 0;
    const ccdSig = (sv.map((v) => Math.abs(v - ccdMed)).sort((a, b) => a - b)[sv.length >> 1] || 1) * 1.4826;
    const negCut = ccdMed - 7.0 * ccdSig;

    for (let y = 0; y < ny; y++) {
      const j0 = Math.min(gy - 2, Math.floor(y / step)), ty = (y - j0 * step) / step;
      for (let x = 0; x < nx; x++) {
        if (Number.isFinite(out[y * nx + x])) continue;
        const i0 = Math.min(gx - 2, Math.floor(x / step)), tx = (x - i0 * step) / step;
        const idx = j0 * gx + i0;
        const sx = (1 - tx) * (1 - ty) * mapX[idx] + tx * (1 - ty) * mapX[idx + 1] + (1 - tx) * ty * mapX[idx + gx] + tx * ty * mapX[idx + gx + 1];
        const sy = (1 - tx) * (1 - ty) * mapY[idx] + tx * (1 - ty) * mapY[idx + 1] + (1 - tx) * ty * mapY[idx + gx] + tx * ty * mapY[idx + gx + 1];
        const ix = Math.floor(sx), iy = Math.floor(sy);
        if (ix < 2 || ix >= snx - 3 || iy < 2 || iy >= sny - 3) continue;
        const fx = sx - ix, fy = sy - iy;
        const v00 = sdata[iy * snx + ix], v10 = sdata[iy * snx + ix + 1];
        const v01 = sdata[(iy + 1) * snx + ix], v11 = sdata[(iy + 1) * snx + ix + 1];
        if (!Number.isFinite(v00) || !Number.isFinite(v10) || !Number.isFinite(v01) || !Number.isFinite(v11)) continue;
        if (v00 < negCut || v10 < negCut || v01 < negCut || v11 < negCut) continue;
        out[y * nx + x] = ((1 - fx) * (1 - fy) * v00 + fx * (1 - fy) * v10 + (1 - fx) * fy * v01 + fx * fy * v11) - ccdMed;
      }
    }
  }
  let valid = 0;
  for (let i = 0; i < out.length; i++) if (Number.isFinite(out[i])) valid++;
  return { data: out, validFrac: valid / (nx * ny) };
}

// ======================== CADC TAP QUERY, CUTOUT STREAMER, GAIA DR4 & SKYBOT (568) ========================
const sleepMs = (ms) => new Promise((res) => setTimeout(res, ms));
// Transient = network error/timeout (thrown), 408, 429, any 5xx (CADC haproxy returns 503 "No server is available" in bursts).
const isTransientStatus = (st) => st === 408 || st === 429 || st >= 500;
// Single choke point for all HTTP: retries transient failures with exponential backoff (1.5s, 3s, 6s...) so that the
// set of tiles/frames processed does not depend on momentary archive hiccups. Permanent 4xx is returned immediately.
async function fetchHard(url, opts = {}, timeoutMs = 30000, attempts = 4) {
  let lastErr = null, last = null;
  for (let att = 1; att <= attempts; att++) {
    const ac = new AbortController();
    const timer = setTimeout(() => ac.abort(), timeoutMs);
    try {
      const r = await fetch(url, { ...opts, signal: ac.signal });
      const buf = Buffer.from(await r.arrayBuffer());
      last = { ok: r.ok, status: r.status, buf, text: () => buf.toString("utf8") };
      lastErr = null;
      if (!isTransientStatus(r.status)) return last;
    } catch (e) {
      lastErr = e;
    } finally {
      clearTimeout(timer);
    }
    if (att < attempts) await sleepMs(1500 * 2 ** (att - 1));
  }
  if (lastErr && !last) throw lastErr;
  return last;
}

function lambdaToBand(emMinM, emMaxM) {
  const lam = ((emMinM + emMaxM) / 2) * 1e9;
  if (lam < 430) return "u";
  if (lam < 540) return "g";
  if (lam < 690) return "r";
  if (lam < 830) return "i";
  return "z";
}

async function queryCadcCFHT(ra, dec, band) {
  const minMjd = Date.parse(`${DATE_MIN}T00:00:00Z`) / 86400000 + 40587;
  const maxMjd = Date.parse(`${DATE_MAX}T23:59:59Z`) / 86400000 + 40587;
  const adql = `
    SELECT TOP 500 obs_id, s_ra, s_dec, t_min, t_exptime, em_min, em_max, calib_level
    FROM ivoa.ObsCore
    WHERE obs_collection='CFHT' AND instrument_name='MegaPrime' AND calib_level>=2
      AND dataproduct_type='image' AND t_exptime>=${MIN_EXPTIME}
      AND CONTAINS(POINT('ICRS', ${ra}, ${dec}), s_region)=1 -- footprint covers the field centre (pointing centres may be ~0.5 deg away)
      AND t_min>=${(minMjd - 1).toFixed(3)} AND t_min<=${maxMjd.toFixed(3)} -- date window server-side, so TOP 500 cannot cut off the requested epoch
    ORDER BY t_min ASC
  `;
  const params = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql });
  let r = null;
  for (let att = 1; att <= 3; att++) {
    try {
      r = await fetchHard("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync", {
        method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body: params.toString()
      }, 60000);
      if (r.ok) break;
    } catch {}
    await new Promise((res) => setTimeout(res, 2000 * att));
  }
  if (!r || !r.ok) throw new Error(`CADC TAP failed after 3 attempts (HTTP ${r?.status})`);
  const lines = r.text().trim().split(/\r?\n/);
  if (lines.length < 2) return [];
  const hdr = lines[0].split(",");
  const exps = [];
  for (const l of lines.slice(1)) {
    const p = l.split(",");
    const o = {};
    hdr.forEach((h, i) => (o[h] = p[i]));
    const flt = lambdaToBand(Number(o.em_min), Number(o.em_max));
    if (flt !== band) continue;
    const mjd = Number(o.t_min) + Number(o.t_exptime) / 172800; // mid-exposure (t_min + exptime/2)
    if (mjd < minMjd || mjd > maxMjd) continue;
    exps.push({
      obsId: String(o.obs_id).trim(),
      artifactId: `cadc:CFHT/${String(o.obs_id).trim()}p.fits.fz`,
      ra: Number(o.s_ra),
      dec: Number(o.s_dec),
      mjd,
      dateObs: new Date((mjd - 40587) * 86400000).toISOString().slice(0, 19),
      exptime: Number(o.t_exptime),
      filter: flt,
    });
  }
  return exps;
}

function selectMultiNightBurst(exps) {
  const obsNight = (mjd) => Math.floor(mjd - 0.72);
  let best = null, bestScore = -1;
  for (const a of exps) {
    // Every exposure already covers the field centre (s_region footprint query), so no pointing-centre proximity cut.
    const near = exps.filter(
      (e) =>
        e.mjd >= a.mjd - 0.05 &&
        e.mjd <= a.mjd + MAX_SPAN_DAYS
    );
    const nights = new Set(near.map((e) => obsNight(e.mjd))).size;
    if (nights < 3 || near.length < 4) continue;
    const medExp = near.map((e) => e.exptime).sort((u, v) => u - v)[near.length >> 1];
    const span = near[near.length - 1].mjd - near[0].mjd;
    const score = nights * 60 + Math.min(MAX_FRAMES, near.length) * 18 + Math.sqrt(medExp) * 12 + Math.min(30, span) * 2;
    if (score > bestScore) { bestScore = score; best = near; }
  }
  if (!best) return [];
  // Balance evenly across distinct observing nights up to MAX_FRAMES
  const byNight = new Map();
  for (const e of best) {
    const nk = obsNight(e.mjd);
    if (!byNight.has(nk)) byNight.set(nk, []);
    byNight.get(nk).push(e);
  }
  for (const arr of byNight.values()) arr.sort((a, b) => b.exptime - a.exptime);
  const keys = [...byNight.keys()].sort((a, b) => a - b);
  const picked = [];
  let round = 0;
  while (picked.length < MAX_FRAMES) {
    let added = false;
    for (const nk of keys) {
      const arr = byNight.get(nk);
      if (round < arr.length) {
        picked.push(arr[round]);
        added = true;
        if (picked.length >= MAX_FRAMES) break;
      }
    }
    if (!added) break;
    round++;
  }
  return picked.sort((a, b) => a.mjd - b.mjd);
}

async function fetchCadcCutout(exp, ra, dec, radiusDeg = 0.045) {
  const url = `https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?ID=${encodeURIComponent(exp.artifactId)}&CIRCLE=${ra.toFixed(5)}+${dec.toFixed(5)}+${radiusDeg.toFixed(4)}`;
  try {
    const r = await fetchHard(url, {}, 35000); // retries/backoff handled in fetchHard
    if (r.ok && r.buf.length > 2880) return r.buf;
  } catch {}
  return null;
}

async function fetchGaiaDR4(ra, dec, boxHalfDeg = 0.25) {
  const halfRa = boxHalfDeg / Math.cos(dec * DEG);
  const adql = `SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE ra BETWEEN ${(ra - halfRa).toFixed(5)} AND ${(ra + halfRa).toFixed(5)} AND dec BETWEEN ${(dec - boxHalfDeg).toFixed(5)} AND ${(dec + boxHalfDeg).toFixed(5)} AND phot_g_mean_mag < 21.2`;
  const endpoints = [
    "https://gaia.ari.uni-heidelberg.de/tap/sync",
    "https://gea.esac.esa.int/tap-server/tap/sync",
  ];
  for (const ep of endpoints) {
    try {
      const params = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql });
      const r = await fetchHard(ep, { method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body: params.toString() }, 30000);
      if (!r.ok) continue;
      const lines = r.text().trim().split(/\r?\n/);
      if (lines.length < 2) continue;
      const stars = [];
      for (const l of lines.slice(1)) {
        const p = l.split(",");
        const sra = Number(p[1]), sdec = Number(p[2]), g = Number(p[5]);
        if (Number.isFinite(sra) && Number.isFinite(sdec)) {
          stars.push({ source_id: p[0], ra: sra, dec: sdec, pmra: Number(p[3]) || 0, pmdec: Number(p[4]) || 0, phot_g_mean_mag: g });
        }
      }
      if (stars.length > 0) return stars;
    } catch {}
  }
  return [];
}

// PS1 DR2 stack point sources (MAST) for the static-source veto: ONE cone query per field, cached on disk, retried by fetchHard.
// Returns { ok, reason, sources:[{ra,dec,mag,src:"ps1"}] }; ok=false on any failure/truncation (callers flag candidates unchecked).
const PS1_PAGESIZE = 200000;
async function fetchPS1Static(ra, dec, radiusDeg) {
  const cacheDir = path.join(__dirname, "cache_ps1");
  const cacheFile = path.join(cacheDir, `ps1_dr2_stack_${ra.toFixed(3)}_${dec.toFixed(3)}_${radiusDeg.toFixed(3)}.csv`);
  let text = null, fromCache = false;
  if (fs.existsSync(cacheFile)) { text = fs.readFileSync(cacheFile, "utf8"); fromCache = true; }
  else {
    const url = `https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv?ra=${ra.toFixed(5)}&dec=${dec.toFixed(5)}&radius=${radiusDeg.toFixed(4)}&columns=[objID,raMean,decMean,rPSFMag,iPSFMag,gPSFMag,primaryDetection]&primaryDetection=1&pagesize=${PS1_PAGESIZE}`;
    try {
      const r = await fetchHard(url, {}, 120000);
      if (!r || !r.ok) return { ok: false, reason: `PS1 HTTP ${r?.status}`, sources: [] };
      text = r.text();
    } catch (e) { return { ok: false, reason: `PS1 fetch error: ${e.message}`, sources: [] }; }
  }
  const lines = text.trim().split(/\r?\n/);
  if (!lines[0]?.startsWith("objID") || lines.length < 2) return { ok: false, reason: "PS1 reply empty/malformed", sources: [] };
  if (lines.length - 1 >= PS1_PAGESIZE) return { ok: false, reason: `PS1 reply truncated at ${PS1_PAGESIZE} rows`, sources: [] };
  if (!fromCache) { fs.mkdirSync(cacheDir, { recursive: true }); fs.writeFileSync(cacheFile + ".tmp", text); fs.renameSync(cacheFile + ".tmp", cacheFile); }
  const sources = [];
  for (const l of lines.slice(1)) {
    const p = l.split(",");
    const sra = Number(p[1]), sdec = Number(p[2]);
    if (!Number.isFinite(sra) || !Number.isFinite(sdec)) continue;
    const mag = [p[3], p[4], p[5]].map(Number).find((m) => Number.isFinite(m) && m > -900 && m < 40); // r, else i, else g
    sources.push({ ra: sra, dec: sdec, mag: mag ?? null, src: "ps1" });
  }
  return { ok: true, reason: fromCache ? "cache" : "mast", sources };
}

// Returns objects[] (each tagged with its epochMjd) or null when the query failed after one retry.
async function querySkyBoT568(ra, dec, mjd, srDeg = 0.25) {
  for (let att = 1; att <= 2; att++) {
    const objs = await querySkyBoT568Once(ra, dec, mjd, srDeg);
    if (objs) return objs;
    if (att === 1) await new Promise((r) => setTimeout(r, 2000));
  }
  return null;
}

// Linear propagation of a cached SkyBoT body to another epoch using its own sky rate (arcsec/hr).
function propagateSkybotObj(o, mjd) {
  const dtHr = (mjd - o.epochMjd) * 24;
  return {
    ...o,
    raDeg: o.raDeg + (o.dRaArcsecHr * dtHr) / (3600 * Math.cos(o.decDeg * DEG)),
    decDeg: o.decDeg + (o.dDecArcsecHr * dtHr) / 3600,
    epochMjd: mjd,
    propagatedFromMjd: o.epochMjd,
  };
}

// Non-KNOWN detections in a tile where any SkyBoT night failed cannot be called unknown.
function markSkybotUnverified(dets, skybotNights) {
  if (!(skybotNights || []).some((n) => n.skybotFailed)) return dets;
  return dets.map((d) => (d.skybot?.status === "KNOWN_MPC" ? d : { ...d, skybot: { ...(d.skybot || {}), status: "UNVERIFIED_QUERY_FAILED", match: null } }));
}

// Read this run's wild_scan_run output (freshness check: a stale real/self-test result is never mixed in).
function readScanResult(dir, outfile, selfTest, sinceMs) {
  // Contract with wild_scan_run: self-test output name = name.replace(/(_catalog)?(\.[^./]+)?$/, "_selftest$1$2")
  const name = selfTest ? outfile.replace(/(_catalog)?(\.[^./]+)?$/, "_selftest$1$2") : outfile;
  const p = path.join(dir, name);
  if (fs.existsSync(p) && fs.statSync(p).mtimeMs >= sinceMs - 1000) return JSON.parse(fs.readFileSync(p, "utf8"));
  return null;
}

// Template negative-defect guard: NaN anything below median - k*sigma (noise-relative, not a fixed flux cut).
function maskNegativeHoles(data, k = NEG_HOLE_K) {
  const sample = [];
  for (let i = 0; i < data.length; i += 17) if (Number.isFinite(data[i])) sample.push(data[i]);
  if (sample.length <= 50) return data;
  sample.sort((a, b) => a - b);
  const med = sample[sample.length >> 1];
  const sig = sample.map((v) => Math.abs(v - med)).sort((a, b) => a - b)[sample.length >> 1] * 1.4826;
  const cut = med - k * Math.max(sig, 1e-6);
  for (let i = 0; i < data.length; i++) if (data[i] < cut) data[i] = NaN;
  return data;
}

async function querySkyBoT568Once(ra, dec, mjd, srDeg) {
  const url = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep=${(mjd + 2400000.5).toFixed(5)}&-ra=${ra.toFixed(5)}&-dec=${dec.toFixed(5)}&-sr=${srDeg}&-mime=text&-output=basic&-loc=568`;
  try {
    const res = await fetchHard(url, {}, 18000);
    if (!res.ok) return null;
    const objs = [];
    for (const line of res.text().split(/\r?\n/)) {
      if (!line || line.startsWith("#")) continue;
      const p = line.split("|").map((s) => s.trim());
      if (p.length < 10) continue;
      const hms = p[2].split(/\s+/).map(Number), dms = p[3].split(/\s+/).map(Number);
      const raDeg = (hms[0] + hms[1] / 60 + hms[2] / 3600) * 15;
      const sign = p[3].trim().startsWith("-") ? -1 : 1;
      const decDeg = sign * (Math.abs(dms[0]) + dms[1] / 60 + dms[2] / 3600);
      objs.push({ num: p[0], name: p[1], raDeg, decDeg, objClass: p[4], vMag: Number(p[5]), dRaArcsecHr: Number(p[8]), dDecArcsecHr: Number(p[9]), geoDistAU: Number(p[10]), helioDistAU: Number(p[11]), epochMjd: mjd });
    }
    return objs;
  } catch { return null; }
}

// Empirical Gaia DR4 astrometry, photometric ZP, seeing FWHM (px), and 5-sigma depth on a 960x960 sky-subtracted tile!
function calibrateAgainstGaia(data, nx, ny, ra0, dec0, mjd, gaiaStars) {
  const vals = [];
  for (let i = 0; i < data.length; i += 7) if (Number.isFinite(data[i])) vals.push(data[i]);
  vals.sort((a, b) => a - b);
  const med = vals[vals.length >> 1] || 0;
  const sig = (vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b)[vals.length >> 1] || 1) * 1.4826;
  const dtYr = 1858.8795 + mjd / 365.25 - 2017.5;

  const errs = [], zps = [], fwhms = [];
  for (const s of gaiaStars) {
    if (s.phot_g_mean_mag < 15.5 || s.phot_g_mean_mag > 20.5) continue;
    const raE = s.ra + ((s.pmra || 0) * dtYr) / (3600000 * Math.cos(s.dec * DEG));
    const decE = s.dec + ((s.pmdec || 0) * dtYr) / 3600000;
    const p = targetSkyToPixel(ra0, dec0, nx, ny, raE, decE);
    const ix = Math.round(p.x), iy = Math.round(p.y);
    if (ix < 14 || ix >= nx - 14 || iy < 14 || iy >= ny - 14) continue;
    let bestV = -Infinity, bx = ix, by = iy;
    for (let dy = -5; dy <= 5; dy++) for (let dx = -5; dx <= 5; dx++) {
      const v = data[(iy + dy) * nx + (ix + dx)];
      if (Number.isFinite(v) && v > bestV) { bestV = v; bx = ix + dx; by = iy + dy; }
    }
    const peak = bestV - med;
    if (peak < 10 * sig) continue;
    // Centroid + aperture flux + empirical half-max radius (FWHM)
    let wSum = 0, cx = 0, cy = 0, flux = 0, aboveHalf = 0;
    for (let dy = -5; dy <= 5; dy++) for (let dx = -5; dx <= 5; dx++) {
      const r2 = dx * dx + dy * dy;
      if (r2 > 25) continue;
      const v = data[(by + dy) * nx + (bx + dx)] - med;
      if (!Number.isFinite(v)) continue;
      flux += v;
      if (v >= 0.5 * peak) aboveHalf++;
      if (r2 <= 9 && v > 0) { wSum += v; cx += (bx + dx) * v; cy += (by + dy) * v; }
    }
    if (wSum > 0 && flux > 15 * sig) {
      errs.push(Math.hypot(cx / wSum - p.x, cy / wSum - p.y) * 0.25);
      zps.push(s.phot_g_mean_mag + 2.5 * Math.log10(flux));
      // Area >= 0.5*peak ≈ pi * (FWHM/2)^2 -> FWHM = 2 * sqrt(area / pi)
      fwhms.push(2 * Math.sqrt(Math.max(1, aboveHalf) / Math.PI));
    }
  }
  errs.sort((a, b) => a - b); zps.sort((a, b) => a - b); fwhms.sort((a, b) => a - b);
  // No matched Gaia stars -> nothing measured (null). Callers reject such frames instead of assuming nominal values.
  if (!errs.length) return { matchedStars: 0, medianAstromErrArcsec: null, zp: null, fwhmPx: null, depth5Sigma: null, skyMed: med, skySig: sig };
  const zp = zps[zps.length >> 1];
  const depth5Sigma = Number((zp - 2.5 * Math.log10(5 * sig * Math.sqrt(Math.PI * 16))).toFixed(2));
  return { matchedStars: errs.length, medianAstromErrArcsec: Number(errs[errs.length >> 1].toFixed(3)), zp: Number(zp.toFixed(3)), fwhmPx: Number(fwhms[fwhms.length >> 1].toFixed(2)), depth5Sigma, skyMed: med, skySig: sig };
}

// Build per-night median static stack across >=3 distinct nights (100% matched CFHT PSF & filter!)
// excludeNight: leave that night out (template for its own frames: a mover never biases its own template).
function buildPerNightMedianStack(scaledFrames, nx, ny, excludeNight = null) {
  const obsNight = (mjd) => Math.floor(mjd - 0.72);
  const byNight = new Map();
  for (const f of scaledFrames) {
    const nk = obsNight(f.exp.mjd);
    if (nk === excludeNight) continue;
    if (!byNight.has(nk)) byNight.set(nk, []);
    byNight.get(nk).push(f.scaled);
  }
  const nightMeds = [];
  const nPix = nx * ny;
  for (const arr of byNight.values()) {
    if (arr.length === 1) { nightMeds.push(arr[0]); continue; }
    const nm = new Float32Array(nPix).fill(NaN);
    const tmp = new Float64Array(arr.length);
    for (let i = 0; i < nPix; i++) {
      let c = 0;
      for (let k = 0; k < arr.length; k++) { const v = arr[k][i]; if (Number.isFinite(v)) tmp[c++] = v; }
      if (c === 0) continue;
      // Insertion sort tiny array
      for (let a = 1; a < c; a++) {
        const key = tmp[a]; let b = a - 1;
        while (b >= 0 && tmp[b] > key) { tmp[b + 1] = tmp[b]; b--; }
        tmp[b + 1] = key;
      }
      nm[i] = c % 2 === 1 ? tmp[c >> 1] : 0.5 * (tmp[(c >> 1) - 1] + tmp[c >> 1]);
    }
    nightMeds.push(nm);
  }

  const stack = new Float32Array(nPix).fill(NaN);
  const tmp = new Float64Array(nightMeds.length);
  for (let i = 0; i < nPix; i++) {
    let c = 0;
    for (let k = 0; k < nightMeds.length; k++) { const v = nightMeds[k][i]; if (Number.isFinite(v)) tmp[c++] = v; }
    if (c < 2) continue;
    for (let a = 1; a < c; a++) {
      const key = tmp[a]; let b = a - 1;
      while (b >= 0 && tmp[b] > key) { tmp[b + 1] = tmp[b]; b--; }
      tmp[b + 1] = key;
    }
    stack[i] = c % 2 === 1 ? tmp[c >> 1] : 0.5 * (tmp[(c >> 1) - 1] + tmp[c >> 1]);
  }
  // Guard: reject deep negative defects in static stack so warp - stack never invents fake positive sources!
  return maskNegativeHoles(stack);
}

async function queryOldArchivalRef(ra, dec, maxMjd, band) {
  const adql = `
    SELECT TOP 200 obs_id, s_ra, s_dec, t_min, t_exptime, em_min, em_max
    FROM ivoa.ObsCore
    WHERE obs_collection='CFHT' AND instrument_name='MegaPrime' AND calib_level>=2
      AND dataproduct_type='image' AND t_exptime>=${MIN_EXPTIME}
      AND CONTAINS(POINT('ICRS', ${ra.toFixed(4)}, ${dec.toFixed(4)}), s_region)=1
    ORDER BY t_min ASC
  `;
  const params = new URLSearchParams({ REQUEST: "doQuery", LANG: "ADQL", FORMAT: "csv", QUERY: adql });
  try {
    const r = await fetchHard("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync", {
      method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body: params.toString()
    }, 30000);
    if (!r.ok) return null;
    const lines = r.text().trim().split(/\r?\n/);
    if (lines.length < 2) return null;
    const hdr = lines[0].split(",");
    const olds = lines.slice(1).map((l) => {
      const p = l.split(","), o = {};
      hdr.forEach((h, i) => (o[h] = p[i]));
      const mjd = Number(o.t_min) + Number(o.t_exptime) / 172800; // mid-exposure
      const flt = lambdaToBand(Number(o.em_min), Number(o.em_max));
      return { obsId: String(o.obs_id).trim(), artifactId: `cadc:CFHT/${String(o.obs_id).trim()}p.fits.fz`, mjd, dateObs: new Date((mjd - 40587) * 86400000).toISOString().slice(0, 10), exptime: Number(o.t_exptime), filter: flt };
    }).filter((x) => Number.isFinite(x.mjd) && x.mjd < maxMjd - 365 * 4 && x.filter === band);
    olds.sort((a, b) => b.exptime - a.exptime);
    return olds[0] || null;
  } catch { return null; }
}

function generateSkyMapSVG(catalog, outSvg) {
  const W = 900, H = 560;
  const tiles = catalog.tiles;
  if (!tiles.length) return;
  const ras = tiles.map((t) => t.ra), decs = tiles.map((t) => t.dec);
  const minRa = Math.min(...ras) - 0.05, maxRa = Math.max(...ras) + 0.05;
  const minDec = Math.min(...decs) - 0.05, maxDec = Math.max(...decs) + 0.05;
  const pad = { l: 75, r: 40, t: 85, b: 60 };
  const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;
  const toX = (ra) => pad.l + ((maxRa - ra) / Math.max(0.01, maxRa - minRa)) * pw;
  const toY = (dec) => pad.t + ((maxDec - dec) / Math.max(0.01, maxDec - minDec)) * ph;

  const tileBoxes = tiles.map((t) => {
    const x1 = toX(t.ra + 0.0333 / Math.cos(t.dec * DEG));
    const x2 = toX(t.ra - 0.0333 / Math.cos(t.dec * DEG));
    const y1 = toY(t.dec + 0.0333), y2 = toY(t.dec - 0.0333);
    const col = (t.orbitsTested?.total || 0) > 0 ? "#22c55e" : "#475569";
    return `<rect x="${Math.min(x1, x2).toFixed(1)}" y="${Math.min(y1, y2).toFixed(1)}" width="${Math.abs(x2 - x1).toFixed(1)}" height="${Math.abs(y2 - y1).toFixed(1)}" fill="${col}" fill-opacity="0.16" stroke="${col}" stroke-width="1.5"/>
    <text x="${toX(t.ra).toFixed(1)}" y="${(toY(t.dec) - 4).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="11" font-weight="700">${t.tileId}</text>
    <text x="${toX(t.ra).toFixed(1)}" y="${(toY(t.dec) + 11).toFixed(1)}" text-anchor="middle" fill="#94a3b8" font-size="9.5">${(t.orbitsTested?.total || 0).toLocaleString()} orb | ${t.depth5Sigma || "?"}m</text>`;
  }).join("\n");

  const detDots = (catalog.blindDetections || []).map((d) => {
    const col = d.skybot?.status === "KNOWN_MPC" ? "#38bdf8" : "#f59e0b";
    return `<circle cx="${toX(d.ra).toFixed(1)}" cy="${toY(d.dec).toFixed(1)}" r="6" fill="${col}" stroke="#fff" stroke-width="1.5"/>`;
  }).join("\n");

  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="32" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial" font-size="18" font-weight="700">CFHT MegaCam 3.6m (Maunakea 568) — ${PREFIX}</text>
  <text x="${W / 2}" y="54" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial" font-size="11.5">Band=${BAND} (${catalog.center.ra.toFixed(3)}°, +${catalog.center.dec.toFixed(3)}°) | ${catalog.summary.activeTiles}/${catalog.tiles.length} tiles | ${catalog.summary.totalOrbitsTested.toLocaleString()} orbits | ${catalog.blindDetections.length} blind dets</text>
  <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="#020617" stroke="#334155"/>
  ${tileBoxes}
  ${detDots}
</svg>`;
  fs.writeFileSync(outSvg, svg);
}

// ======================== MAIN PIPELINE ========================
async function main() {
  const t0 = Date.now();
  console.log(`=== CFHT MegaCam 3.6m (Maunakea 568) — Area A SODA Cutout Hunter ===`);
  console.log(`Target: RA=${FIELD_RA}°, Dec=${FIELD_DEC >= 0 ? "+" : ""}${FIELD_DEC}° | band=${BAND} | dates=${DATE_MIN}..${DATE_MAX} | grid=${SELF_TEST ? "1x1 (self-test)" : `${GRID_N}x${GRID_N}`} | maxFWHM=${MAX_FWHM_PX}px`);

  fs.mkdirSync(WORK_DIR, { recursive: true });
  fs.mkdirSync(OUT_DIR, { recursive: true });
  let burst, prevSkybot = [];
  if (REUSE_CATALOG && fs.existsSync(REUSE_CATALOG)) {
    const prev = JSON.parse(fs.readFileSync(REUSE_CATALOG, "utf8"));
    prevSkybot = Array.isArray(prev.skybotObjects) ? prev.skybotObjects : [];
    // prev.center already includes that run's --offset-*; undo it so OFFSET_* below is applied exactly once.
    // ponytail: catalogs written before `offset` was recorded are assumed to have been run without an offset.
    const pOff = prev.offset || { ra: 0, dec: 0 };
    burst = (prev.exposuresUsed || []).map((e) => ({
      obsId: String(e.obsId),
      artifactId: `cadc:CFHT/${String(e.obsId)}p.fits.fz`,
      ra: Number.isFinite(e.ra) ? e.ra : prev.center.ra - pOff.ra,
      dec: Number.isFinite(e.dec) ? e.dec : prev.center.dec - pOff.dec,
      // older catalogs stored t_min (exposure start); convert to mid-exposure
      mjd: e.timeRef === "mid" ? Number(e.mjd) : Number(e.mjd) + Number(e.exptime) / 172800,
      dateObs: e.dateObs || new Date((Number(e.mjd) - 40587) * 86400000).toISOString().slice(0, 19),
      exptime: Number(e.exptime),
      filter: e.filter || BAND,
    }));
    console.log(`1) Reused ${burst.length} verified CFHT exposures directly from ${path.basename(REUSE_CATALOG)} (skipped CADC TAP!).`);
  } else {
    const allExps = await queryCadcCFHT(SELECT_RA, SELECT_DEC, BAND);
    console.log(`1) CADC TAP returned ${allExps.length} calibrated MegaPrime ${BAND}-band exposures (>=${MIN_EXPTIME}s).`);
    burst = selectMultiNightBurst(allExps);
  }
  if (burst.length < 4) {
    console.error("Not enough multi-night CFHT exposures found!");
    process.exit(1);
  }
  const obsNight = (mjd) => Math.floor(mjd - 0.72);
  const nights = new Set(burst.map((e) => obsNight(e.mjd))).size;
  const span = burst[burst.length - 1].mjd - burst[0].mjd;
  const meanRa = (FIX_CENTER ? FIELD_RA : burst.reduce((s, e) => s + e.ra, 0) / burst.length) + OFFSET_RA_DEG;
  const meanDec = (FIX_CENTER ? FIELD_DEC : burst.reduce((s, e) => s + e.dec, 0) / burst.length) + OFFSET_DEC_DEG;
  console.log(`2) Selected ${burst.length} exposures across ${nights} nights (span=${span.toFixed(1)}d, center=${meanRa.toFixed(4)}°, +${meanDec.toFixed(4)}°):`);
  burst.forEach((e, i) => console.log(`   [${i}] ${e.dateObs} | ${e.filter} | ${Math.round(e.exptime)}s | obs=${e.obsId} | RA=${e.ra.toFixed(4)} Dec=${e.dec.toFixed(4)}`));

  // Plan tile mosaic around mean pointing (avoid exact 0,0 gap by offsetting slightly if grid=1!)
  const cosD = Math.cos(meanDec * DEG);
  const stepDeg = TILE_STEP_ARCMIN / 60;
  const tilePlan = [];
  if (SELF_TEST) {
    // Pick a clean single 4'x4' tile slightly offset from exact central chip gap
    tilePlan.push({ tileId: "CFHT_T0_0", ra: Number((meanRa + 0.04 / cosD).toFixed(5)), dec: Number((meanDec + 0.04).toFixed(5)) });
  } else {
    for (let r = 0; r < GRID_N; r++) {
      const dec = meanDec + (r - (GRID_N - 1) / 2) * stepDeg;
      for (let c = 0; c < GRID_N; c++) {
        const ra = meanRa + ((c - (GRID_N - 1) / 2) * stepDeg) / cosD;
        tilePlan.push({ tileId: `CFHT_T${r}_${c}`, ra: Number(ra.toFixed(5)), dec: Number(dec.toFixed(5)) });
      }
    }
  }
  console.log(`3) Planned ${tilePlan.length} tiles (4'x4', 960x960 @ 0.25"/px). Fetching Gaia DR4 & SkyBoT (568)...`);

  const boxHalf = Math.max(0.18, (GRID_N * stepDeg) / 2 + 0.08);
  const allGaia = await fetchGaiaDR4(meanRa, meanDec, boxHalf);
  console.log(`   Retrieved ${allGaia.length} Gaia DR4 stars for field.`);

  // Static sources for the scanner's veto (Gaia + PS1 DR2 stack); one PS1 query for the whole field.
  const ps1 = CLI.flags.has("no-static-veto")
    ? { ok: false, reason: "disabled (--no-static-veto)", sources: [] }
    : await fetchPS1Static(meanRa, meanDec, boxHalf * Math.SQRT2 + 0.02);
  console.log(`   PS1 DR2 stack static sources: ${ps1.ok ? `${ps1.sources.length} (${ps1.reason})` : `UNAVAILABLE (${ps1.reason}) -> candidates will be flagged staticVetoUnchecked`}.`);

  const uniqueSkybot = new Map();
  const nightMjds = [...new Set(burst.map((e) => obsNight(e.mjd)))].map((nk) => burst.find((e) => obsNight(e.mjd) === nk).mjd);
  const fieldSkybot = [];
  // Cached bodies are only usable if we know their epoch (to propagate with their own rate).
  const cacheable = prevSkybot.filter((o) => Number.isFinite(o.epochMjd) && Number.isFinite(o.dRaArcsecHr) && Number.isFinite(o.dDecArcsecHr));
  for (const nm of nightMjds) {
    const objs = await querySkyBoT568(meanRa, meanDec, nm, boxHalf + 0.05);
    if (objs) {
      fieldSkybot.push({ mjd: nm, objects: objs });
      for (const o of objs) uniqueSkybot.set(o.name, o);
      continue;
    }
    // Query failed: never silently reuse another epoch. Propagated cache bodies may still identify KNOWN objects,
    // but the night stays flagged so unmatched detections become UNVERIFIED_QUERY_FAILED.
    const prop = cacheable.map((o) => propagateSkybotObj(o, nm));
    fieldSkybot.push({ mjd: nm, objects: prop, skybotFailed: true, source: prop.length ? "cache_propagated" : "none" });
    console.log(`   ✗ SkyBoT (568) FAILED for MJD ${nm.toFixed(4)}${prop.length ? ` — using ${prop.length} cached bodies propagated by rate (flagged)` : ""}.`);
  }
  console.log(`   Retrieved SkyBoT (568) across ${nightMjds.length} nights (${uniqueSkybot.size} unique bodies).`);

  const catalog = {
    generatedAt: new Date().toISOString(),
    prefix: PREFIX,
    survey: "CFHT MegaCam 3.6m (Maunakea 568)",
    version: "v2-soda-wcsfixed",
    selfTest: SELF_TEST,
    center: { ra: Number(meanRa.toFixed(5)), dec: Number(meanDec.toFixed(5)) },
    offset: { ra: OFFSET_RA_DEG, dec: OFFSET_DEC_DEG },
    band: BAND,
    exposuresUsed: burst.map((e) => ({ obsId: e.obsId, dateObs: e.dateObs, filter: e.filter, exptime: Math.round(e.exptime), mjd: e.mjd, timeRef: "mid", ra: e.ra, dec: e.dec })),
    tiles: [],
    blindDetections: [],
    vetoedDetections: [], // rejected by the static-source veto (kept for review, each has .staticVeto with the reason)
    staticVeto: { ps1Ok: ps1.ok, ps1Reason: ps1.reason, ps1Sources: ps1.sources.length },
    skybotObjects: [...uniqueSkybot.values()],
    summary: { tilesCompleted: 0, activeTiles: 0, totalOrbitsTested: 0, scanB: 0, scanC: 0, ghostsRejected: 0, blindDetections: 0, skybotUniqueObjects: uniqueSkybot.size, runtimeMin: 0 },
  };

  let oldRefExp = null;
  if (REF_OLD) {
    oldRefExp = await queryOldArchivalRef(meanRa, meanDec, burst[0].mjd, BAND);
    console.log(oldRefExp
      ? `   [--ref-old] Found historical CFHT ref: obs=${oldRefExp.obsId} (${oldRefExp.dateObs}, ${Math.round(oldRefExp.exptime)}s, band=${oldRefExp.filter})`
      : `   [--ref-old] No >=4yr older CFHT frame found; falling back to per-night median stack.`);
  }

  for (let ti = 0; ti < tilePlan.length; ti++) {
    const t = tilePlan[ti];
    if (ONLY_TILES && !ONLY_TILES.has(t.tileId)) continue;
    const tDir = path.join(WORK_DIR, t.tileId);
    fs.mkdirSync(tDir, { recursive: true });
    console.log(`\n--- Tile ${t.tileId} (${ti + 1}/${tilePlan.length}): RA=${t.ra}, Dec=${t.dec} ---`);

    const tileGaia = allGaia.filter((s) => Math.hypot((s.ra - t.ra) * cosD, s.dec - t.dec) <= 0.06);
    fs.writeFileSync(path.join(tDir, "gaia_dr4_wild.json"), JSON.stringify({ stars: tileGaia }));
    const tileStatic = [
      ...tileGaia.map((s) => ({ ra: s.ra, dec: s.dec, mag: Number.isFinite(s.phot_g_mean_mag) ? s.phot_g_mean_mag : null, src: "gaia" })),
      ...ps1.sources.filter((s) => Math.hypot((s.ra - t.ra) * cosD, s.dec - t.dec) <= 0.065),
    ];
    fs.writeFileSync(path.join(tDir, "static_sources.json"), JSON.stringify({ ps1: { ok: ps1.ok, reason: ps1.reason }, sources: tileStatic }));

    // Fetch CADC SODA cutouts in batches of 4
    const rawFrames = [];
    const tileBurst = burst.filter((e) => !EXCLUDE_OBS.has(e.obsId));
    for (let i = 0; i < tileBurst.length; i += 4) {
      const batch = tileBurst.slice(i, i + 4);
      const bufs = await Promise.all(batch.map((e) => fetchCadcCutout(e, t.ra, t.dec, 0.045)));
      for (let j = 0; j < batch.length; j++) {
        const exp = batch[j], buf = bufs[j];
        if (!buf) { console.log(`   ✗ Cutout failed for obs ${exp.obsId}`); continue; }
        const imgs = parseAllImageHDUs(buf);
        const rep = reprojectMultiCCD(imgs, t.ra, t.dec, SIZE_PX, SIZE_PX);
        if (rep.validFrac < MIN_OVERLAP) { console.log(`   ✗ Low overlap (${(rep.validFrac * 100).toFixed(0)}%) for obs ${exp.obsId}`); continue; }
        const cal = calibrateAgainstGaia(rep.data, SIZE_PX, SIZE_PX, t.ra, t.dec, exp.mjd, tileGaia);
        rawFrames.push({ exp, data: rep.data, cal, validFrac: rep.validFrac });
      }
    }

    if (rawFrames.length < 4) {
      console.log(`   Skipping tile ${t.tileId}: only ${rawFrames.length} valid cutouts.`);
      catalog.tiles.push({ tileId: t.tileId, ra: t.ra, dec: t.dec, warps: rawFrames.length, orbitsTested: { scanB: 0, scanC: 0, total: 0 } });
      continue;
    }

    // Quality filter: reject frames without a Gaia calibration (ZP/FWHM not measured), bad seeing (FWHM > MAX_FWHM_PX)
    // and cloudy frames (ZP < medZp - MAX_ZP_DROP); medZp only over frames that were actually calibrated.
    const calibrated = rawFrames.filter((f) => f.cal.matchedStars >= MIN_GAIA_MATCHES);
    const medZp = calibrated.map((f) => f.cal.zp).sort((a, b) => a - b)[calibrated.length >> 1];
    const cleanFrames = [];
    for (const f of rawFrames) {
      const reasons = [];
      if (f.cal.matchedStars < MIN_GAIA_MATCHES) reasons.push(`only ${f.cal.matchedStars} Gaia matches (<${MIN_GAIA_MATCHES}): ZP/FWHM not measured`);
      else {
        if (f.cal.fwhmPx > MAX_FWHM_PX) reasons.push(`FWHM=${f.cal.fwhmPx}px>${MAX_FWHM_PX}`);
        if (f.cal.zp < medZp - MAX_ZP_DROP) reasons.push(`ZP=${f.cal.zp}<${(medZp - MAX_ZP_DROP).toFixed(2)}`);
      }
      if (reasons.length) {
        console.log(`   ✗ Rejected obs ${f.exp.obsId} (${f.exp.dateObs}): ${reasons.join(", ")}`);
        continue;
      }
      // Flux-scale frame to common ZP = 30.0 (preserving zero sky median)
      const scale = Math.pow(10, 0.4 * (30.0 - f.cal.zp));
      const scaled = new Float32Array(SIZE_PX * SIZE_PX);
      for (let k = 0; k < scaled.length; k++) {
        const v = f.data[k];
        scaled[k] = Number.isFinite(v) ? (v - f.cal.skyMed) * scale : NaN;
      }
      cleanFrames.push({ ...f, scaled, zpNorm: 30.0 });
    }

    const cleanNights = new Set(cleanFrames.map((f) => obsNight(f.exp.mjd))).size;
    if (cleanNights < 3 || cleanFrames.length < 4) {
      console.log(`   Skipping tile ${t.tileId}: only ${cleanFrames.length} frames / ${cleanNights} nights passed ZP+FWHM filter.`);
      catalog.tiles.push({ tileId: t.tileId, ra: t.ra, dec: t.dec, warps: cleanFrames.length, orbitsTested: { scanB: 0, scanC: 0, total: 0 } });
      continue;
    }

    // Build static stack: use 10-20yr archival CFHT frame if --ref-old and valid, else per-night median stack!
    let staticStack = null;
    let stackSurvey = "CFHT-SELF-MEDIAN";
    if (oldRefExp) {
      const oldBuf = await fetchCadcCutout(oldRefExp, t.ra, t.dec, 0.045);
      if (oldBuf) {
        const oldImgs = parseAllImageHDUs(oldBuf);
        const oldRep = reprojectMultiCCD(oldImgs, t.ra, t.dec, SIZE_PX, SIZE_PX);
        if (oldRep.validFrac >= 0.70) {
          const oldCal = calibrateAgainstGaia(oldRep.data, SIZE_PX, SIZE_PX, t.ra, t.dec, oldRefExp.mjd, tileGaia);
          if (oldCal.matchedStars < MIN_GAIA_MATCHES) {
            console.log(`   ✗ Archival ref ${oldRefExp.obsId} rejected: only ${oldCal.matchedStars} Gaia matches (ZP not measured).`);
          } else {
            const oScale = Math.pow(10, 0.4 * (30.0 - oldCal.zp));
            staticStack = new Float32Array(SIZE_PX * SIZE_PX);
            for (let k = 0; k < staticStack.length; k++) {
              const v = oldRep.data[k];
              staticStack[k] = Number.isFinite(v) ? (v - oldCal.skyMed) * oScale : NaN;
            }
            maskNegativeHoles(staticStack);
            stackSurvey = `CFHT-ARCHIVE-${oldRefExp.dateObs}`;
          }
        }
      }
    }
    if (!staticStack) staticStack = buildPerNightMedianStack(cleanFrames, SIZE_PX, SIZE_PX);
    const stackFile = `wild_stack_${BAND}.fits`;
    const stackHdr = {
      CTYPE1: "RA---TAN", CTYPE2: "DEC--TAN", CRVAL1: t.ra, CRVAL2: t.dec,
      CRPIX1: SIZE_PX / 2 + 0.5, CRPIX2: SIZE_PX / 2 + 0.5, CDELT1: -0.25 / 3600, CDELT2: 0.25 / 3600, PC001001: 1.0, PC002002: 1.0,
      FILTER: BAND, SURVEY: stackSurvey, MAGZERO: 30.0,
    };
    writeFITS(path.join(tDir, stackFile), SIZE_PX, SIZE_PX, staticStack, stackHdr);
    // Leave-own-night-out templates: in the all-night median a mover's own night pushes the median up (it picks the
    // larger of the two empty-sky values), costing ~25% SNR (~0.3 mag, test_slow_mover.mjs). >=3 nights needed so the
    // remaining nights still give >=2 values per pixel. ponytail: rebuilds night medians per night (~3x stack time).
    const nightStack = new Map();
    if (stackSurvey === "CFHT-SELF-MEDIAN" && cleanNights >= 3) {
      for (const nk of new Set(cleanFrames.map((f) => obsNight(f.exp.mjd)))) {
        const file = `wild_stack_${BAND}_xn${nk}.fits`;
        writeFITS(path.join(tDir, file), SIZE_PX, SIZE_PX, buildPerNightMedianStack(cleanFrames, SIZE_PX, SIZE_PX, nk), { ...stackHdr, SURVEY: `${stackSurvey}-XNIGHT` });
        nightStack.set(nk, file);
      }
    }

    const warpsMeta = [];
    for (let k = 0; k < cleanFrames.length; k++) {
      const f = cleanFrames[k];
      const fname = `wild_warp_${String(k).padStart(2, "0")}_${BAND}.fits`;
      const bytes = writeFITS(path.join(tDir, fname), SIZE_PX, SIZE_PX, f.scaled, {
        CTYPE1: "RA---TAN", CTYPE2: "DEC--TAN", CRVAL1: t.ra, CRVAL2: t.dec,
        CRPIX1: SIZE_PX / 2 + 0.5, CRPIX2: SIZE_PX / 2 + 0.5, CDELT1: -0.25 / 3600, CDELT2: 0.25 / 3600, PC001001: 1.0, PC002002: 1.0,
        "MJD-OBS": f.exp.mjd, EXPTIME: f.exp.exptime, FILTER: BAND, MAGZERO: 30.0, FWHM: f.cal.fwhmPx,
      });
      warpsMeta.push({ index: k, filter: BAND, ...(nightStack.size ? { stack: nightStack.get(obsNight(f.exp.mjd)) } : {}), mjd: f.exp.mjd, exptime: f.exp.exptime, file: fname, bytes, obsId: f.exp.obsId, zpRaw: f.cal.zp, fwhmPx: f.cal.fwhmPx, depth5Sigma: f.cal.depth5Sigma });
    }

    const medAstrom = cleanFrames.map((f) => f.cal.medianAstromErrArcsec).sort((a, b) => a - b)[cleanFrames.length >> 1];
    const medDepth = cleanFrames.map((f) => f.cal.depth5Sigma).sort((a, b) => a - b)[cleanFrames.length >> 1];
    const medFwhm = cleanFrames.map((f) => f.cal.fwhmPx).sort((a, b) => a - b)[cleanFrames.length >> 1];
    const medGaia = cleanFrames[0].cal.matchedStars;
    console.log(`   Prepared ${warpsMeta.length} warps (${cleanNights} nights) | astrom=${medAstrom}" (${medGaia} Gaia) | FWHM=${medFwhm}px (${(medFwhm * 0.25).toFixed(2)}") | 5σ=${medDepth}m`);

    // Filter SkyBoT to this tile
    const tileSkybot = fieldSkybot.map((n) => ({
      mjd: n.mjd,
      ...(n.skybotFailed ? { skybotFailed: true, source: n.source } : {}),
      objects: n.objects.filter((o) => Math.hypot((o.raDeg - t.ra) * cosD, o.decDeg - t.dec) <= 0.06),
    }));

    fs.writeFileSync(path.join(tDir, "wild_manifest.json"), JSON.stringify({
      survey: "CFHT_MegaCam_3p6m",
      observatoryCode: "568",
      depth5Sigma: medDepth,
      astrometryCheck: { matchedStars: medGaia, medianAstromErrArcsec: medAstrom, fwhmPx: medFwhm, depth5Sigma: medDepth },
      target: { ra: t.ra, dec: t.dec, sizePx: SIZE_PX, sizeArcmin: 4 },
      warps: warpsMeta,
      stacks: { [BAND]: stackFile },
      skybot: tileSkybot,
    }, null, 2));

    // Run wild_scan_run.mjs (outer Solar System D >= 30 AU; --self-test also injects & recovers a synthetic planet!)
    const scanArgs = [path.join(__dirname, "wild_scan_run.mjs"), `--dir=${tDir}`, `--out=${tDir}`, `--outfile=wild_scan_results.json`];
    if (SELF_TEST) scanArgs.push("--self-test");
    if (CLI.flags.has("null-test")) scanArgs.push("--null-test");
    if (CLI.flags.has("no-static-veto")) scanArgs.push("--no-static-veto");
    for (const k of ["inject-p9-mag", "inject-kbo-mag", "max-trials-b", "max-trials-c", "gate-night2", "gate-night3", "coarse-thresh-c", "min-loo-c", "min-pos-frac", "null-seed", "static-r-faint", "static-r-bright", "static-mag-faint", "static-mag-bright"]) if (CLI[k] !== undefined) scanArgs.push(`--${k}=${CLI[k]}`);
    const tSpawn = Date.now();
    const run = spawnSync(process.execPath, scanArgs, { encoding: "utf8", maxBuffer: 20 * 1024 * 1024 });
    if (run.stdout) process.stdout.write(run.stdout);
    if (run.stderr) process.stderr.write(run.stderr);

    if (!KEEP_FITS) {
      for (const f of fs.readdirSync(tDir)) if (f.endsWith(".fits")) fs.unlinkSync(path.join(tDir, f));
    }

    const res = readScanResult(tDir, "wild_scan_results.json", SELF_TEST, tSpawn);
    const orb = res?.orbitsTested || { scanB: 0, scanC: 0, total: 0 };
    for (const [k, cv] of Object.entries(res?.coverage || {})) {
      if (cv && !cv.complete && !String(cv.reason).startsWith("skipped")) console.log(`   *** ${t.tileId} ${k} COVERAGE INCOMPLETE: ${cv.reason} ***`);
    }
    // `synthetic` flag from wild_scan_run is preserved by the spread
    const dets = markSkybotUnverified([
      ...(res?.detections?.scanB_kbo || []),
      ...(res?.detections?.scanC_extreme_p9 || []),
    ].map((d) => ({ ...d, tileId: t.tileId })), tileSkybot);

    catalog.tiles.push({ tileId: t.tileId, ra: t.ra, dec: t.dec, warps: warpsMeta.length, depth5Sigma: medDepth, astromArcsec: medAstrom, fwhmPx: medFwhm, orbitsTested: orb, detections: dets.length });
    catalog.blindDetections.push(...dets);
    const vet = [...(res?.vetoedDetections?.scanB_kbo || []), ...(res?.vetoedDetections?.scanC_extreme_p9 || [])].map((d) => ({ ...d, tileId: t.tileId }));
    catalog.vetoedDetections.push(...vet);
    catalog.summary.tilesCompleted++;
    if (orb.total > 0) catalog.summary.activeTiles++;
    catalog.summary.totalOrbitsTested += orb.total;
    catalog.summary.scanB += orb.scanB || 0;
    catalog.summary.scanC += orb.scanC || 0;
    catalog.summary.ghostsRejected += res?.ghostsRejectedA || 0;
  }

  catalog.summary.blindDetections = catalog.blindDetections.length;
  catalog.summary.staticVetoed = catalog.vetoedDetections.length;
  catalog.summary.runtimeMin = Number(((Date.now() - t0) / 60000).toFixed(2));

  // Self-test never overwrites the real catalog/map.
  const sfx = SELF_TEST ? "_selftest" : "";
  const outCat = path.join(OUT_DIR, `${PREFIX}${sfx}_catalog.json`);
  const outSvg = path.join(OUT_DIR, `${PREFIX}${sfx}_sky_map.svg`);
  fs.writeFileSync(outCat, JSON.stringify(catalog, null, 2));
  generateSkyMapSVG(catalog, outSvg);

  console.log(`\n=== CFHT MegaCam 3.6m (${PREFIX}) COMPLETE in ${catalog.summary.runtimeMin} min ===`);
  console.log(`Active tiles: ${catalog.summary.activeTiles}/${catalog.tiles.length} | Orbits: ${catalog.summary.totalOrbitsTested.toLocaleString()} | Blind detections: ${catalog.summary.blindDetections}`);
  console.log(`Saved: ${outCat}`);
  console.log(`Saved: ${outSvg}`);
}

main().catch((e) => { console.error("FATAL:", e); process.exit(1); });
