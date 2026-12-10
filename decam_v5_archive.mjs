// DECam 4m v5 — 2020–2026 Public NOIRLab Astro Archive Streaming Hunter!
// Streams ONLY HDU 0 + HDU 1 (CCD S29, ~5.2 MB instead of 320 MB = 60x bandwidth reduction!),
// decompresses FITS RICE_1 (BLOCKSIZE=32, BYTEPIX=4, ZBITPIX=-32) in pure zero-dependency Node.js,
// extracts a multi-tile 4'x4' (960x960, 0.25"/px) North-up TAN-WCS mosaic across S29's 9'x18' FOV,
// subtracts Legacy Survey DR10 (ls-dr10) 24.5-25.0 mag static sky, cross-matches Gaia DR3 (PM-propagated) + SkyBoT (W84),
// and runs wild_scan_run.mjs (Outer Solar System D >= 30 AU) + writes survey_ledger-compatible catalog & SVG!
//
// Usage:
//   node decam_v5_archive.mjs --ra=65.08 --dec=7.69 --date-min=2025-01-01 --prefix=decam_v5_2025_taurus_ra65p08 --workdir=data_decam_v5_2025_taurus_ra65p08 [--tiles=6] [--max-frames=10] [--min-zp=29.0] [--max-fwhm=6.0] [--self-test]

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
const FIELD_RA = CLI.ra !== undefined ? Number(CLI.ra) : 65.08;
const FIELD_DEC = CLI.dec !== undefined ? Number(CLI.dec) : 7.69;
const DATE_MIN = CLI["date-min"] || "2024-01-01";
const DATE_MAX = CLI["date-max"] || "2026-12-31";
const MIN_EXPTIME = CLI.minexp ? Number(CLI.minexp) : 80;
const MAX_FRAMES = CLI["max-frames"] ? Number(CLI["max-frames"]) : 10;
const MAX_SPAN_DAYS = CLI["max-span"] ? Number(CLI["max-span"]) : 75;
const MIN_ZP = CLI["min-zp"] !== undefined ? Number(CLI["min-zp"]) : 29.0;
const MAX_FWHM = CLI["max-fwhm"] !== undefined ? Number(CLI["max-fwhm"]) : 6.0;
const HDU_LIST = (CLI["hdu-list"] || "1,2,3").split(",").map(Number).filter((n) => n >= 1 && n <= 61);
const MAX_HDU = Math.max(...HDU_LIST);
const SIZE_PX = 960; // 4' x 4' at 0.25"/px
const PREFIX = CLI.prefix || `decam_v5_ra${FIELD_RA.toFixed(2).replace(".", "p")}`;
const WORK_DIR = path.resolve(CLI.workdir || path.join(__dirname, `data_${PREFIX}`));
const OUT_DIR = path.resolve(CLI.out || path.join(__dirname, "results"));
const SELF_TEST_ONLY = CLI.flags.has("self-test");
const KEEP_FITS = CLI.flags.has("keep-fits");
const PREFERRED_FILTERS = (CLI.filters || "VR,i,r,z,g").split(",").map((s) => s.trim());

// Observing-night key: local noon boundary at the observatory (CTIO lon = -70.81 deg), robust across UTC midnight.
const CTIO_LON_DEG = -70.81;
export const nightKey = (mjd, lonDeg = CTIO_LON_DEG) => Math.floor(mjd + lonDeg / 360 - 0.5);

// ======================== FITS HEADER + PURE-JS RICE_1 DECOMPRESSOR ========================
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

function riceDecomp32(buf, start, len, nx, blockSize) {
  const out = new Int32Array(nx);
  if (len < 4) return out;
  let lastpix = buf.readInt32BE(start);
  let bytePos = start + 4;
  const endPos = start + len;
  let bitBuf = 0, bitCnt = 0;

  const readBits = (n) => {
    while (bitCnt < n) {
      const b = bytePos < endPos ? buf[bytePos++] : 0;
      bitBuf = bitBuf * 256 + b;
      bitCnt += 8;
    }
    bitCnt -= n;
    const scale = 2 ** bitCnt;
    const val = Math.floor(bitBuf / scale);
    bitBuf -= val * scale;
    return val;
  };

  const readUnaryZeros = () => {
    let q = 0;
    while (true) {
      if (bitCnt === 0) {
        bitBuf = bytePos < endPos ? buf[bytePos++] : 0;
        bitCnt = 8;
      }
      bitCnt--;
      const scale = 2 ** bitCnt;
      const bit = Math.floor(bitBuf / scale);
      bitBuf -= bit * scale;
      if (bit === 1) return q;
      q++;
    }
  };

  const fsbits = 5, fsmax = 25, bbits = 32;
  let i = 0;
  while (i < nx) {
    const imax = Math.min(i + blockSize, nx);
    const fs = readBits(fsbits) - 1;
    if (fs < 0) {
      for (; i < imax; i++) out[i] = lastpix;
    } else if (fs >= fsmax) {
      for (; i < imax; i++) {
        const diff = readBits(bbits);
        const delta = (diff & 1) === 0 ? (diff >>> 1) : ~(diff >>> 1);
        lastpix = (lastpix + delta) | 0;
        out[i] = lastpix;
      }
    } else {
      for (; i < imax; i++) {
        const q = readUnaryZeros();
        const r = fs > 0 ? readBits(fs) : 0;
        const diff = ((q * (2 ** fs)) + r) >>> 0;
        const delta = (diff & 1) === 0 ? (diff >>> 1) : ~(diff >>> 1);
        lastpix = (lastpix + delta) | 0;
        out[i] = lastpix;
      }
    }
  }
  return out;
}

// FITS tiled-image-compression dither sequence (Pence et al.; FITS std 4.0 sec 10.2): N=10000, a=16807, m=2^31-1, seed=1.
const N_RANDOM = 10000;
const DITHER_RAND = (() => {
  const r = new Float32Array(N_RANDOM); // cfitsio stores these as float — keep float32 rounding for bit-exact undithering
  let seed = 1;
  for (let i = 0; i < N_RANDOM; i++) {
    const temp = 16807 * seed;
    seed = temp - 2147483647 * Math.floor(temp / 2147483647);
    r[i] = seed / 2147483647;
  }
  return r;
})();

// Dequantize one tile of quantized ints. tileIdx is 0-based; method is ZQUANTIZ.
export function dequantizeTile(ints, zscale, zzero, tileIdx, zdither0, method, out = new Float32Array(ints.length), outOff = 0) {
  const NULL_INT = -2147483647, ZERO_INT = -2147483646;
  const dither = method === "SUBTRACTIVE_DITHER_1" || method === "SUBTRACTIVE_DITHER_2";
  let iseed = dither ? (tileIdx + zdither0 - 1) % N_RANDOM : 0;
  let nextrand = dither ? Math.floor(DITHER_RAND[iseed] * 500) : 0;
  for (let i = 0; i < ints.length; i++) {
    const iv = ints[i];
    if (iv === NULL_INT) out[outOff + i] = NaN;
    else if (method === "SUBTRACTIVE_DITHER_2" && iv === ZERO_INT) out[outOff + i] = 0;
    else if (dither) out[outOff + i] = (iv - DITHER_RAND[nextrand] + 0.5) * zscale + zzero;
    else out[outOff + i] = iv * zscale + zzero;
    if (dither && ++nextrand === N_RANDOM) {
      if (++iseed === N_RANDOM) iseed = 0;
      nextrand = Math.floor(DITHER_RAND[iseed] * 500);
    }
  }
  return out;
}

function decompressHdu1(buf, hdu0, hdu1) {
  const h = hdu1.header;
  const nx = h.ZNAXIS1, ny = h.ZNAXIS2;
  if (String(h.ZCMPTYPE || "").trim() !== "RICE_1") throw new Error(`Unsupported ZCMPTYPE='${h.ZCMPTYPE}' (only RICE_1)`);
  const zquantiz = String(h.ZQUANTIZ || "NO_DITHER").trim();
  if (!["NO_DITHER", "SUBTRACTIVE_DITHER_1", "SUBTRACTIVE_DITHER_2"].includes(zquantiz)) throw new Error(`Unsupported ZQUANTIZ='${zquantiz}'`);
  if ((h.ZTILE1 ?? nx) !== nx || (h.ZTILE2 ?? 1) !== 1) throw new Error(`Unsupported tiling ZTILE=${h.ZTILE1}x${h.ZTILE2} (row tiles only)`);
  const zdither0 = Number.isFinite(h.ZDITHER0) ? h.ZDITHER0 : 1;
  const rowBytes = h.NAXIS1;
  const tableStart = hdu1.dataStart;
  const heapStart = tableStart + rowBytes * ny;
  const blockSize = h.ZVAL1 || 32;
  const data = new Float32Array(nx * ny);

  // Locate COMPRESSED_DATA, ZSCALE, ZZERO column byte offsets dynamically
  const tfields = h.TFIELDS || 3;
  let colCompOff = 0, colScaleOff = 8, colZeroOff = 16;
  let curOff = 0;
  for (let c = 1; c <= tfields; c++) {
    const ttype = String(h[`TTYPE${c}`] || "").trim();
    const tform = String(h[`TFORM${c}`] || "").trim();
    let sz = 8;
    if (tform.includes("P")) sz = 8;
    else if (tform.includes("Q")) sz = 16;
    else if (tform.endsWith("D")) sz = 8;
    else if (tform.endsWith("E") || tform.endsWith("J")) sz = 4;
    else if (tform.endsWith("I")) sz = 2;
    if (ttype === "COMPRESSED_DATA") colCompOff = curOff;
    else if (ttype === "ZSCALE") colScaleOff = curOff;
    else if (ttype === "ZZERO") colZeroOff = curOff;
    curOff += sz;
  }

  for (let y = 0; y < ny; y++) {
    const rowOff = tableStart + y * rowBytes;
    const compLen = buf.readInt32BE(rowOff + colCompOff);
    const compOff = buf.readInt32BE(rowOff + colCompOff + 4);
    const zscale = buf.readDoubleBE(rowOff + colScaleOff);
    const zzero = buf.readDoubleBE(rowOff + colZeroOff);
    const irow = riceDecomp32(buf, heapStart + compOff, compLen, nx, blockSize);
    dequantizeTile(irow, zscale, zzero, y, zdither0, zquantiz, data, y * nx);
  }
  return { header: { ...hdu0.header, ...h }, nx, ny, data };
}

function parseSimpleFITS(buf) {
  const { header, dataStart } = parseHeaderAt(buf, 0);
  const nx = header.NAXIS1 || 0, ny = header.NAXIS2 || 0;
  const data = new Float32Array(nx * ny);
  if (header.BITPIX === -32) {
    for (let i = 0; i < nx * ny; i++) data[i] = dataStart + i * 4 + 4 <= buf.length ? buf.readFloatBE(dataStart + i * 4) : NaN;
  }
  return { header, nx, ny, data };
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

// ======================== EXACT 3RD-ORDER TPV WCS ========================
function buildTPV(header) {
  const crval1 = header.CRVAL1, crval2 = header.CRVAL2;
  const crpix1 = header.CRPIX1, crpix2 = header.CRPIX2;
  const cd11 = header.CD1_1 ?? 0, cd12 = header.CD1_2 ?? 0;
  const cd21 = header.CD2_1 ?? 0, cd22 = header.CD2_2 ?? 0;
  const det = cd11 * cd22 - cd12 * cd21;
  const p1 = Array.from({ length: 11 }, (_, i) => header[`PV1_${i}`] ?? (i === 1 ? 1 : 0));
  const p2 = Array.from({ length: 11 }, (_, i) => header[`PV2_${i}`] ?? (i === 1 ? 1 : 0));
  const hasPV = String(header.CTYPE1 || "").includes("TPV") && Object.keys(header).some((k) => k.startsWith("PV1_"));

  const evalPV = (u, v) => {
    const r = Math.hypot(u, v);
    const u2 = u * u, v2 = v * v, uv = u * v;
    const xi = p1[0] + p1[1] * u + p1[2] * v + p1[3] * r + p1[4] * u2 + p1[5] * uv + p1[6] * v2 + p1[7] * u2 * u + p1[8] * u2 * v + p1[9] * u * v2 + p1[10] * v2 * v;
    const eta = p2[0] + p2[1] * v + p2[2] * u + p2[3] * r + p2[4] * v2 + p2[5] * uv + p2[6] * u2 + p2[7] * v2 * v + p2[8] * v2 * u + p2[9] * v * u2 + p2[10] * u2 * u;
    return [xi, eta];
  };

  const pixelToSky = (x, y) => {
    const dx = x + 1 - crpix1, dy = y + 1 - crpix2;
    const u = cd11 * dx + cd12 * dy;
    const v = cd21 * dx + cd22 * dy;
    const [xiDeg, etaDeg] = hasPV ? evalPV(u, v) : [u, v];
    const xi = xiDeg * DEG, eta = etaDeg * DEG;
    const ra0 = crval1 * DEG, dec0 = crval2 * DEG;
    const denom = Math.cos(dec0) - eta * Math.sin(dec0);
    const ra = ((ra0 + Math.atan2(xi, denom)) / DEG % 360 + 360) % 360;
    const dec = Math.atan2(Math.sin(dec0) + eta * Math.cos(dec0), Math.hypot(xi, denom)) / DEG;
    return { ra, dec };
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
        const [fu, gu] = evalPV(u + h, v);
        const [fv, gv] = evalPV(u, v + h);
        const j11 = (fu - f0) / h, j12 = (fv - f0) / h;
        const j21 = (gu - g0) / h, j22 = (gv - g0) / h;
        const jDet = j11 * j22 - j12 * j21;
        if (Math.abs(jDet) < 1e-18) break;
        u -= (j22 * df - j12 * dg) / jDet;
        v -= (-j21 * df + j11 * dg) / jDet;
      }
    }
    const dx1 = (cd22 * u - cd12 * v) / det;
    const dy1 = (-cd21 * u + cd11 * v) / det;
    return { x: crpix1 + dx1 - 1, y: crpix2 + dy1 - 1 };
  };

  return { pixelToSky, skyToPixel };
}

function targetPixelToSky(ra0Deg, dec0Deg, nx, ny, x, y) {
  const cdelt = 0.25 / 3600;
  const xi = -(x - (nx / 2 - 0.5)) * cdelt * DEG;
  const eta = (y - (ny / 2 - 0.5)) * cdelt * DEG;
  const ra0 = ra0Deg * DEG, dec0 = dec0Deg * DEG;
  const denom = Math.cos(dec0) - eta * Math.sin(dec0);
  const ra = ((ra0 + Math.atan2(xi, denom)) / DEG % 360 + 360) % 360;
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

function reprojectToTargetGrid(srcFits, ra0, dec0, nx, ny) {
  const tpv = buildTPV(srcFits.header);
  const out = new Float32Array(nx * ny);
  out.fill(NaN);
  const snx = srcFits.nx, sny = srcFits.ny, sdata = srcFits.data;
  let valid = 0;

  // Fast 16x16 grid bilinear interpolation of the TPV coordinate map (accurate to < 0.005 px = 0.001" across 4'!)
  const step = 16;
  const gx = Math.ceil(nx / step) + 1, gy = Math.ceil(ny / step) + 1;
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

  for (let y = 0; y < ny; y++) {
    const j0 = Math.min(gy - 2, Math.floor(y / step));
    const ty = (y - j0 * step) / step;
    for (let x = 0; x < nx; x++) {
      const i0 = Math.min(gx - 2, Math.floor(x / step));
      const tx = (x - i0 * step) / step;
      const idx00 = j0 * gx + i0, idx10 = idx00 + 1, idx01 = idx00 + gx, idx11 = idx01 + 1;
      const sx = (1 - tx) * (1 - ty) * mapX[idx00] + tx * (1 - ty) * mapX[idx10] + (1 - tx) * ty * mapX[idx01] + tx * ty * mapX[idx11];
      const sy = (1 - tx) * (1 - ty) * mapY[idx00] + tx * (1 - ty) * mapY[idx10] + (1 - tx) * ty * mapY[idx01] + tx * ty * mapY[idx11];
      const ix = Math.floor(sx), iy = Math.floor(sy);
      if (ix < 2 || ix >= snx - 3 || iy < 2 || iy >= sny - 3) continue;
      const fx = sx - ix, fy = sy - iy;
      const v00 = sdata[iy * snx + ix], v10 = sdata[iy * snx + ix + 1];
      const v01 = sdata[(iy + 1) * snx + ix], v11 = sdata[(iy + 1) * snx + ix + 1];
      if (!Number.isFinite(v00) || !Number.isFinite(v10) || !Number.isFinite(v01) || !Number.isFinite(v11)) continue;
      out[y * nx + x] = (1 - fx) * (1 - fy) * v00 + fx * (1 - fy) * v10 + (1 - fx) * fy * v01 + fx * fy * v11;
      valid++;
    }
  }
  return { data: out, validFrac: valid / (nx * ny) };
}

// ======================== ARCHIVE QUERY & HDU 1 STREAMER ========================
async function queryArchive2025(ra, dec) {
  const body = {
    outfields: ["md5sum", "archive_filename", "ra_center", "dec_center", "ifilter", "exposure", "dateobs_center", "proposal", "filesize", "release_date"],
    search: [
      ["instrument", "decam"],
      ["prod_type", "image"],
      ["proc_type", "instcal"],
      ["ra_center", ra - 0.25, ra + 0.25],
      ["dec_center", dec - 0.25, dec + 0.25],
      ["exposure", MIN_EXPTIME, 2000],
      ["dateobs_center", `${DATE_MIN}T00:00:00Z`, `${DATE_MAX}T23:59:59Z`],
    ],
  };
  const r = await fetch("https://astroarchive.noirlab.edu/api/adv_search/find/?limit=400&rectype=file", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (!r.ok) throw new Error(`AstroArchive HTTP ${r.status}`);
  const today = new Date().toISOString().slice(0, 10);
  const raw = (await r.json()).slice(1);
  const dedup = new Map();
  for (const x of raw) {
    if (!String(x.archive_filename || "").includes("_ooi_")) continue;
    const rel = String(x.release_date || "").slice(0, 10);
    if (rel && rel > today) continue;
    const mjd = Date.parse(x.dateobs_center) / 86400000 + 40587;
    const flt = String(x.ifilter || "").trim().split(/\s+/)[0];
    if (!PREFERRED_FILTERS.includes(flt)) continue;
    const rec = {
      md5: x.md5sum,
      filename: path.basename(x.archive_filename),
      ra: Number(x.ra_center),
      dec: Number(x.dec_center),
      filter: flt,
      exptime: Number(x.exposure),
      mjd,
      dateObs: String(x.dateobs_center).slice(0, 19),
      proposal: x.proposal || "",
    };
    const key = `${rec.dateObs}_${rec.filter}`;
    const prev = dedup.get(key);
    if (!prev || rec.filename > prev.filename) dedup.set(key, rec);
  }
  return [...dedup.values()].sort((a, b) => a.mjd - b.mjd);
}

// Pick best multi-night tight-pointing burst (so CCD S29 overlaps cleanly across all nights!)
function selectTightBurst(exposures) {
  // Cluster exposures by pointing center (tolerance 0.04 deg = 2.4' so S29 9'x18' has >70% shared overlap!)
  let bestCluster = null, bestScore = -1;
  const cosD = Math.cos(FIELD_DEC * DEG);

  for (const anchor of exposures) {
    const near = exposures.filter(
      (e) =>
        Math.hypot((e.ra - anchor.ra) * cosD, e.dec - anchor.dec) <= 0.045 &&
        e.mjd >= anchor.mjd - 0.05 &&
        e.mjd <= anchor.mjd + MAX_SPAN_DAYS
    );
    const nights = new Set(near.map((e) => nightKey(e.mjd))).size;
    if (nights < 3 || near.length < 5) continue;
    // Prefer single-band or 2-band deep exposures (i/r/VR/z) with balanced multi-night sampling
    const byFlt = new Map();
    for (const e of near) byFlt.set(e.filter, (byFlt.get(e.filter) || 0) + 1);
    const maxExp = Math.max(...near.map((e) => e.exptime));
    const medExp = near.map((e) => e.exptime).sort((a, b) => a - b)[Math.floor(near.length / 2)];
    const iOrVR = near.filter((e) => e.filter === "VR" || e.filter === "i" || e.filter === "r").length;
    const score = nights * 50 + Math.min(MAX_FRAMES, near.length) * 15 + Math.sqrt(medExp) * 10 + iOrVR * 8 + (maxExp >= 250 ? 40 : 0);
    if (score > bestScore) {
      bestScore = score;
      bestCluster = near;
    }
  }
  if (!bestCluster) return [];

  // Balance across distinct nights up to MAX_FRAMES, prioritizing VR > i > r > z > g and longer exptime
  const fltRank = { VR: 5, i: 4, r: 4, z: 3, g: 2 };
  const byNight = new Map();
  for (const e of bestCluster) {
    const n = nightKey(e.mjd);
    if (!byNight.has(n)) byNight.set(n, []);
    byNight.get(n).push(e);
  }
  for (const arr of byNight.values()) {
    arr.sort((a, b) => (b.exptime * (fltRank[b.filter] || 1)) - (a.exptime * (fltRank[a.filter] || 1)));
  }
  const picked = [];
  const nightKeys = [...byNight.keys()].sort((a, b) => a - b);
  let round = 0;
  while (picked.length < MAX_FRAMES) {
    let added = false;
    for (const nk of nightKeys) {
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

function hduEndOffset(parsed) {
  const h = parsed.header;
  const naxis = h.NAXIS || 0;
  if (naxis === 0) return parsed.dataStart;
  const bitpixBytes = Math.abs(h.BITPIX || 8) / 8;
  let dataSize = bitpixBytes;
  for (let i = 1; i <= naxis; i++) dataSize *= h[`NAXIS${i}`] || 0;
  dataSize += h.PCOUNT || 0;
  return parsed.dataStart + Math.ceil(dataSize / 2880) * 2880;
}

async function streamUpToHdu(exp, maxHdu, cacheDir) {
  const cachePath = path.join(cacheDir, `${exp.md5}_hdu1to${maxHdu}.bin`);
  if (fs.existsSync(cachePath) && fs.statSync(cachePath).size > 500000 * maxHdu) {
    return cachePath;
  }
  const url = `https://astroarchive.noirlab.edu/api/retrieve/${exp.md5}/`;
  for (let attempt = 1; attempt <= 3; attempt++) {
    const ac = new AbortController();
    try {
      const resp = await fetch(url, { signal: ac.signal });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const reader = resp.body.getReader();
      const chunks = [];
      let total = 0, neededBytes = Infinity;
      let parsedCount = 0; // number of HDUs parsed so far (0..maxHdu)
      let nextHduOff = 0;

      while (total < neededBytes) {
        const { done, value } = await reader.read();
        if (done) break;
        chunks.push(Buffer.from(value));
        total += value.length;

        // Only coalesce & inspect headers when we have enough bytes past nextHduOff!
        while (parsedCount <= maxHdu && total >= nextHduOff + 28800) {
          const tmp = Buffer.concat(chunks);
          chunks.length = 0;
          chunks.push(tmp);
          const p = parseHeaderAt(tmp, nextHduOff);
          if (!p.foundEnd) break;
          const endOff = hduEndOffset(p);
          parsedCount++;
          nextHduOff = endOff;
          if (parsedCount === maxHdu + 1) {
            neededBytes = endOff;
            break;
          }
        }
      }
      try { ac.abort(); } catch {}
      const buf = Buffer.concat(chunks);
      if (buf.length < neededBytes || !Number.isFinite(neededBytes)) {
        throw new Error(`Truncated stream (${buf.length}/${neededBytes}, parsed=${parsedCount}/${maxHdu + 1})`);
      }
      fs.writeFileSync(cachePath, buf.subarray(0, neededBytes));
      return cachePath;
    } catch (e) {
      try { ac.abort(); } catch {}
      if (attempt === 3) throw e;
      await new Promise((r) => setTimeout(r, 1500 * attempt));
    }
  }
}

function extractHduFromFile(cachePath, targetHduIdx) {
  const buf = fs.readFileSync(cachePath);
  const hdu0 = parseHeaderAt(buf, 0);
  let curOff = hduEndOffset(hdu0);
  for (let k = 1; k <= targetHduIdx; k++) {
    const p = parseHeaderAt(buf, curOff);
    if (!p.foundEnd) throw new Error(`Missing HDU ${k} in ${cachePath}`);
    if (k === targetHduIdx) return decompressHdu1(buf, hdu0, p);
    curOff = hduEndOffset(p);
  }
  throw new Error(`HDU ${targetHduIdx} not found`);
}

// ======================== LS-DR10, GAIA DR3, SKYBOT ========================
async function fetchWithHardTimeout(url, ms = 20000) {
  const ac = new AbortController();
  const timer = setTimeout(() => ac.abort(), ms);
  try {
    const r = await fetch(url, { signal: ac.signal });
    if (!r.ok) return { ok: false, status: r.status, buf: null, text: "" };
    const buf = Buffer.from(await r.arrayBuffer());
    return { ok: true, status: r.status, buf, text: buf.toString("utf8") };
  } finally {
    clearTimeout(timer);
  }
}

// LS-DR10 cutouts are 0 outside the survey footprint: treat 0/blank as NaN and require >= 75% coverage.
// Returns { header, nx, ny, data, validFrac } or { error: reason }. Pixel units: nanomaggies (AB ZP 22.5).
export function applyLSCoverage(fits, minValid = 0.75) {
  let ok = 0;
  for (let i = 0; i < fits.data.length; i++) {
    const v = fits.data[i];
    if (!Number.isFinite(v) || v === 0) fits.data[i] = NaN;
    else ok++;
  }
  const validFrac = fits.data.length ? ok / fits.data.length : 0;
  return validFrac >= minValid ? { ...fits, validFrac } : { error: `LS-DR10 coverage ${(validFrac * 100).toFixed(1)}% < ${minValid * 100}%` };
}

async function fetchLSDR10Stack(ra, dec, sizePx, flt) {
  const fetchBand = async (b) => {
    const url = `https://www.legacysurvey.org/viewer/cutout.fits?ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&size=${sizePx}&layer=ls-dr10&pixscale=0.25&bands=${b}`;
    for (let att = 1; att <= 2; att++) {
      try {
        const res = await fetchWithHardTimeout(url, 25000);
        if (res.ok && res.buf) return parseSimpleFITS(res.buf);
      } catch {}
    }
    return null;
  };
  if (flt === "VR") {
    const [fg, fr] = await Promise.all([fetchBand("g"), fetchBand("r")]);
    if (!fg || !fr) {
      const one = fg || fr;
      return one ? applyLSCoverage(one) : { error: "LS-DR10 g/r download failed" };
    }
    const out = new Float32Array(fg.nx * fg.ny);
    // 0 in either band = outside footprint -> blend becomes NaN via applyLSCoverage
    for (let i = 0; i < out.length; i++) out[i] = fg.data[i] === 0 || fr.data[i] === 0 ? NaN : 0.4 * fg.data[i] + 0.6 * fr.data[i];
    return applyLSCoverage({ header: fr.header, nx: fr.nx, ny: fr.ny, data: out });
  }
  const st = await fetchBand(flt);
  return st ? applyLSCoverage(st) : { error: `LS-DR10 ${flt} download failed` };
}

// Gaia DR3 (epoch J2016.0). Positions are propagated to the observation epoch with propagateGaia().
async function fetchGaiaDR3(ra, dec, radiusDeg = 0.25) {
  const adql = `SELECT source_id, ra, dec, phot_g_mean_mag, pmra, pmdec FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',${ra.toFixed(5)},${dec.toFixed(5)},${radiusDeg})) AND phot_g_mean_mag < 21.0`;
  const mirrors = [
    `https://gaia.ari.uni-heidelberg.de/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY=${encodeURIComponent(adql)}`,
    `https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY=${encodeURIComponent(adql)}`,
    `https://gaia.aip.de/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY=${encodeURIComponent(adql)}`,
  ];
  for (let round = 0; round < 2; round++) {
    for (const url of mirrors) {
      try {
        const res = await fetchWithHardTimeout(url, 30000);
        if (!res.ok) continue;
        const j = JSON.parse(res.text);
        const stars = (j.data || []).map((row) => ({
          source_id: String(row[0]),
          ra: Number(row[1]),
          dec: Number(row[2]),
          phot_g_mean_mag: Number(row[3]),
          pmra: Number(row[4]) || 0, // mas/yr, already includes cos(dec)
          pmdec: Number(row[5]) || 0,
        }));
        if (stars.length > 0) return stars;
      } catch {}
    }
    await new Promise((r) => setTimeout(r, 1500));
  }
  return [];
}

// Linear proper-motion propagation from Gaia DR3 epoch J2016.0 (MJD 57388.5) to `mjd`.
export function propagateGaia(stars, mjd) {
  const dtYr = (mjd - 57388.5) / 365.25;
  return stars.map((s) => ({
    ...s,
    ra: s.ra + ((s.pmra || 0) * dtYr) / (3600000 * Math.cos(s.dec * DEG)),
    dec: s.dec + ((s.pmdec || 0) * dtYr) / 3600000,
  }));
}

// Returns objects[] on success, null when the query failed (after one retry) — callers must NOT treat null as "no objects".
export async function querySkyBoT(ra, dec, mjd, srDeg = 0.22, retryDelayMs = 2000) {
  for (let att = 1; att <= 2; att++) {
    const objs = await querySkyBoTOnce(ra, dec, mjd, srDeg);
    if (objs) return objs;
    if (att === 1) await new Promise((r) => setTimeout(r, retryDelayMs));
  }
  return null;
}

// Non-KNOWN detections in a tile where any SkyBoT night failed cannot be called unknown.
export function markSkybotUnverified(dets, skybotNights) {
  if (!(skybotNights || []).some((n) => n.skybotFailed)) return dets;
  return dets.map((d) => (d.skybot?.status === "KNOWN_MPC" ? d : { ...d, skybot: { ...(d.skybot || {}), status: "UNVERIFIED_QUERY_FAILED", match: null } }));
}

async function querySkyBoTOnce(ra, dec, mjd, srDeg) {
  const url = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep=${(mjd + 2400000.5).toFixed(5)}&-ra=${ra.toFixed(5)}&-dec=${dec.toFixed(5)}&-sr=${srDeg}&-mime=text&-output=basic&-loc=W84`;
  try {
    const res = await fetchWithHardTimeout(url, 15000);
    if (!res.ok) return null;
    const objs = [];
    for (const line of res.text.split(/\r?\n/)) {
      if (!line || line.startsWith("#")) continue;
      const p = line.split("|").map((s) => s.trim());
      if (p.length < 10) continue;
      const hms = p[2].split(/\s+/).map(Number);
      const dms = p[3].split(/\s+/).map(Number);
      const raDeg = (hms[0] + hms[1] / 60 + hms[2] / 3600) * 15;
      const sign = p[3].trim().startsWith("-") ? -1 : 1;
      const decDeg = sign * (Math.abs(dms[0]) + dms[1] / 60 + dms[2] / 3600);
      objs.push({
        num: p[0], name: p[1], raDeg, decDeg,
        objClass: p[4], vMag: Number(p[5]),
        dRaArcsecHr: Number(p[8]), dDecArcsecHr: Number(p[9]),
        geoDistAU: Number(p[10]), helioDistAU: Number(p[11]),
      });
    }
    return objs;
  } catch { return null; }
}

function verifyAstrometryAndDepth(data, nx, ny, ra0, dec0, gaiaStars) {
  const vals = [];
  for (let i = 0; i < data.length; i += 4) if (Number.isFinite(data[i])) vals.push(data[i]);
  vals.sort((a, b) => a - b);
  const med = vals[Math.floor(vals.length / 2)] || 0;
  const devs = vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b);
  const sig = (devs[Math.floor(devs.length / 2)] || 1) * 1.4826;

  const errs = [], zps = [];
  for (const s of gaiaStars) {
    if (s.phot_g_mean_mag < 15.0 || s.phot_g_mean_mag > 20.5) continue;
    const p = targetSkyToPixel(ra0, dec0, nx, ny, s.ra, s.dec);
    const ix = Math.round(p.x), iy = Math.round(p.y);
    if (ix < 12 || ix >= nx - 12 || iy < 12 || iy >= ny - 12) continue;
    let bestV = -Infinity, bx = ix, by = iy;
    for (let dy = -5; dy <= 5; dy++) for (let dx = -5; dx <= 5; dx++) {
      const v = data[(iy + dy) * nx + (ix + dx)];
      if (Number.isFinite(v) && v > bestV) { bestV = v; bx = ix + dx; by = iy + dy; }
    }
    if ((bestV - med) / sig < 8) continue;
    // Centroid + 5px aperture flux
    let wSum = 0, cx = 0, cy = 0, flux = 0;
    for (let dy = -4; dy <= 4; dy++) for (let dx = -4; dx <= 4; dx++) {
      const r2 = dx * dx + dy * dy;
      if (r2 > 20) continue;
      const v = data[(by + dy) * nx + (bx + dx)] - med;
      if (!Number.isFinite(v)) continue;
      flux += v;
      if (r2 <= 9 && v > 0) { wSum += v; cx += (bx + dx) * v; cy += (by + dy) * v; }
    }
    if (wSum > 0 && flux > 10 * sig) {
      errs.push(Math.hypot(cx / wSum - p.x, cy / wSum - p.y) * 0.25);
      zps.push(s.phot_g_mean_mag + 2.5 * Math.log10(flux));
    }
  }
  errs.sort((a, b) => a - b);
  zps.sort((a, b) => a - b);
  // No Gaia matches -> not measured (null); never substitute a nominal ZP/depth.
  const medErr = errs.length ? Number(errs[Math.floor(errs.length / 2)].toFixed(3)) : null;
  const zp = zps.length ? zps[Math.floor(zps.length / 2)] : null;
  const depth5Sigma = zp === null ? null : Number((zp - 2.5 * Math.log10(5 * sig * Math.sqrt(Math.PI * 16))).toFixed(2));
  return { matchedStars: errs.length, medianAstromErrArcsec: medErr, depth5Sigma };
}

function generateSkyMapSVG(catalog, outSvg) {
  const W = 900, H = 560;
  const tiles = catalog.tiles;
  const ras = tiles.length ? tiles.map((t) => t.ra) : [catalog.center.ra];
  const decs = tiles.length ? tiles.map((t) => t.dec) : [catalog.center.dec];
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
  <text x="${W / 2}" y="32" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial" font-size="18" font-weight="700">DECam v5 (2025–2026 Public Archive) — ${PREFIX}</text>
  <text x="${W / 2}" y="54" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial" font-size="11.5">CCDs [${(catalog.ccdsScanned || ["S29"]).join(",")}] (${catalog.center.ra.toFixed(3)}°, ${catalog.center.dec >= 0 ? "+" : ""}${catalog.center.dec.toFixed(3)}°) | ${catalog.summary.activeTiles}/${catalog.tiles.length} tiles | ${catalog.summary.totalOrbitsTested.toLocaleString()} orbits | ${catalog.blindDetections.length} blind dets</text>
  <rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="#020617" stroke="#334155"/>
  ${tileBoxes}
  ${detDots}
</svg>`;
  fs.writeFileSync(outSvg, svg);
}

// ======================== MAIN ========================
// Read this run's wild_scan_run output (freshness check: a stale real/self-test result is never mixed in).
function readScanResult(dir, outfile, selfTest, sinceMs) {
  // Contract with wild_scan_run: self-test output name = name.replace(/(_catalog)?(\.[^./]+)?$/, "_selftest$1$2")
  const name = selfTest ? outfile.replace(/(_catalog)?(\.[^./]+)?$/, "_selftest$1$2") : outfile;
  const p = path.join(dir, name);
  if (fs.existsSync(p) && fs.statSync(p).mtimeMs >= sinceMs - 1000) return JSON.parse(fs.readFileSync(p, "utf8"));
  return null;
}

async function main() {
  const tStart = Date.now();
  fs.mkdirSync(WORK_DIR, { recursive: true });
  fs.mkdirSync(OUT_DIR, { recursive: true });
  console.log(`=== DECam v5 (2025–2026 NOIRLab Archive Streaming Hunter) ===`);
  console.log(`Field center: RA=${FIELD_RA}°, Dec=${FIELD_DEC >= 0 ? "+" : ""}${FIELD_DEC}° | dates >= ${DATE_MIN} | minexp >= ${MIN_EXPTIME}s | minZP >= ${MIN_ZP} | maxFWHM <= ${MAX_FWHM}px`);

  const allExps = await queryArchive2025(FIELD_RA, FIELD_DEC);
  console.log(`1) Found ${allExps.length} public InstCal _ooi_ exposures matching criteria.`);
  const burst = selectTightBurst(allExps);
  if (burst.length < 4) {
    console.error("Not enough tight-pointing multi-night exposures found!");
    process.exit(1);
  }
  const nights = new Set(burst.map((e) => nightKey(e.mjd))).size;
  const span = burst[burst.length - 1].mjd - burst[0].mjd;
  console.log(`2) Selected ${burst.length} exposures across ${nights} nights (span=${span.toFixed(1)}d):`);
  burst.forEach((e, i) => console.log(`   [${i}] ${e.dateObs} | ${e.filter} | ${e.exptime}s | RA=${e.ra.toFixed(4)} Dec=${e.dec.toFixed(4)} | ${e.filename}`));

  // Stream HDU 1..MAX_HDU (~5.2 MB * MAX_HDU per exposure) in parallel batches of 4!
  const cacheDir = path.join(WORK_DIR, `_hdu_cache`);
  fs.mkdirSync(cacheDir, { recursive: true });
  console.log(`\n3) Streaming HDU 1..${MAX_HDU} (targeting HDUs [${HDU_LIST.join(",")}] ~${(5.2 * MAX_HDU).toFixed(1)} MB/exp) in batches of 4...`);
  const cachedFiles = [];
  for (let i = 0; i < burst.length; i += 4) {
    const batch = burst.slice(i, i + 4);
    const res = await Promise.all(
      batch.map(async (exp) => {
        const t0 = Date.now();
        const cachePath = await streamUpToHdu(exp, MAX_HDU, cacheDir);
        const mb = (fs.statSync(cachePath).size / 1e6).toFixed(2);
        console.log(`   ✓ ${exp.dateObs} (${exp.filter} ${exp.exptime}s) -> ${mb} MB in ${((Date.now() - t0) / 1000).toFixed(1)}s`);
        return { exp, cachePath };
      })
    );
    cachedFiles.push(...res);
  }

  const tileSummaries = [];
  const allBlindDetections = [];
  const uniqueSkybot = new Map();
  const ccdsScanned = [];
  const rejectedFrames = [];
  const skippedCcds = [];
  let totalOrbits = 0, totalScanB = 0, totalScanC = 0, totalGhosts = 0;

  const obsNight = nightKey;

  for (const hduIdx of HDU_LIST) {
    console.log(`\n================ PROCESSING HDU ${hduIdx} ================`);
    const tDec0 = Date.now();
    const rawCcdFrames = cachedFiles.map(({ exp, cachePath }) => ({
      exp,
      fits: extractHduFromFile(cachePath, hduIdx),
    }));
    const ccdName = String(rawCcdFrames[0].fits.header.EXTNAME || `HDU${hduIdx}`).trim();
    console.log(`   Decompressed ${rawCcdFrames.length} frames of CCD ${ccdName} (${rawCcdFrames[0].fits.nx}x${rawCcdFrames[0].fits.ny}) in ${((Date.now() - tDec0) / 1000).toFixed(1)}s.`);

    // Frame quality filter: reject cloudy/high-extinction frames (MAGZERO < MIN_ZP) and poor-seeing frames (FWHM > MAX_FWHM)
    const ccdFrames = [];
    let ccdRejectedCount = 0;
    for (const frame of rawCcdFrames) {
      const { exp, fits } = frame;
      const zp = fits.header.MAGZERO;
      const fwhm = fits.header.FWHM;
      const reasons = [];
      if (Number.isFinite(zp) && zp < MIN_ZP) {
        reasons.push(`MAGZERO=${zp.toFixed(2)} < ${MIN_ZP}`);
      }
      if (Number.isFinite(fwhm) && fwhm > MAX_FWHM) {
        reasons.push(`FWHM=${fwhm.toFixed(2)}px > ${MAX_FWHM}px`);
      }
      if (reasons.length > 0) {
        ccdRejectedCount++;
        console.log(`   ✗ Quality reject ${ccdName} ${exp.dateObs} (${exp.filter} ${exp.exptime}s, ${exp.filename}): ${reasons.join("; ")}`);
        rejectedFrames.push({
          ccdName,
          hduIdx,
          dateObs: exp.dateObs,
          filter: exp.filter,
          exptime: exp.exptime,
          filename: exp.filename,
          magzero: Number.isFinite(zp) ? Number(zp.toFixed(3)) : null,
          fwhm: Number.isFinite(fwhm) ? Number(fwhm.toFixed(3)) : null,
          reasons,
        });
        continue;
      }
      ccdFrames.push(frame);
    }

    const remainingNights = new Set(ccdFrames.map((f) => obsNight(f.exp.mjd))).size;
    if (remainingNights < 3) {
      console.log(`   Skipping CCD ${ccdName} — only ${remainingNights} distinct observing night(s) remain (${ccdFrames.length}/${rawCcdFrames.length} frames) after quality filtering (need >= 3).`);
      skippedCcds.push({
        ccdName,
        hduIdx,
        remainingNights,
        framesKept: ccdFrames.length,
        framesTotal: rawCcdFrames.length,
        reason: "fewer_than_3_nights_after_quality_filter",
      });
      continue;
    }
    if (ccdRejectedCount > 0) {
      console.log(`   Quality filter kept ${ccdFrames.length}/${rawCcdFrames.length} frames across ${remainingNights} nights for CCD ${ccdName} (rejected ${ccdRejectedCount}).`);
    }
    ccdsScanned.push(ccdName);

    // Compute exact shared CCD sky bounding box across ALL exposures!
    const boxes = ccdFrames.map(({ fits }) => {
      const tpv = buildTPV(fits.header);
      const corners = [
        tpv.pixelToSky(40, 40),
        tpv.pixelToSky(fits.nx - 40, 40),
        tpv.pixelToSky(40, fits.ny - 40),
        tpv.pixelToSky(fits.nx - 40, fits.ny - 40),
      ];
      return {
        minRa: Math.min(...corners.map((c) => c.ra)),
        maxRa: Math.max(...corners.map((c) => c.ra)),
        minDec: Math.min(...corners.map((c) => c.dec)),
        maxDec: Math.max(...corners.map((c) => c.dec)),
      };
    });
    const sharedMinRa = Math.max(...boxes.map((b) => b.minRa));
    const sharedMaxRa = Math.min(...boxes.map((b) => b.maxRa));
    const sharedMinDec = Math.max(...boxes.map((b) => b.minDec));
    const sharedMaxDec = Math.min(...boxes.map((b) => b.maxDec));
    const ccdCenterRa = (sharedMinRa + sharedMaxRa) / 2;
    const ccdCenterDec = (sharedMinDec + sharedMaxDec) / 2;
    const cosD = Math.cos(ccdCenterDec * DEG);
    const wArcmin = (sharedMaxRa - sharedMinRa) * cosD * 60;
    const hArcmin = (sharedMaxDec - sharedMinDec) * 60;
    console.log(`   Shared CCD ${ccdName} overlap: RA=${ccdCenterRa.toFixed(4)}°, Dec=${ccdCenterDec >= 0 ? "+" : ""}${ccdCenterDec.toFixed(4)}° (${wArcmin.toFixed(1)}' x ${hArcmin.toFixed(1)}')`);

    if (wArcmin < 3.5 || hArcmin < 3.5) {
      console.log(`   Skipping CCD ${ccdName} — shared overlap too narrow.`);
      continue;
    }

    const stepDeg = 3.85 / 60;
    const nCols = Math.max(1, Math.floor((wArcmin - 0.3) / 3.85));
    const nRows = Math.max(1, Math.floor((hArcmin - 0.3) / 3.85));
    const tileList = [];
    for (let r = 0; r < nRows; r++) {
      const dec = ccdCenterDec + (r - (nRows - 1) / 2) * stepDeg;
      for (let c = 0; c < nCols; c++) {
        const ra = ccdCenterRa + ((c - (nCols - 1) / 2) * stepDeg) / cosD;
        tileList.push({ tileId: `${ccdName}_T${r}_${c}`, ra: Number(ra.toFixed(5)), dec: Number(dec.toFixed(5)) });
      }
    }
    const activeTilePlan = SELF_TEST_ONLY ? [tileList[Math.floor(tileList.length / 2)]] : tileList;
    console.log(`   Planned ${activeTilePlan.length} tiles (${nRows}x${nCols}) inside CCD ${ccdName}!`);

    const allGaiaStars = await fetchGaiaDR3(ccdCenterRa, ccdCenterDec, 0.25);
    console.log(`   Retrieved ${allGaiaStars.length} Gaia DR3 stars for CCD ${ccdName} (PM-propagated from J2016.0 to each epoch).`);
    const ccdMidMjd = ccdFrames.map((f) => f.exp.mjd).sort((a, b) => a - b)[ccdFrames.length >> 1];

    // Query SkyBoT ONCE per night for the entire CCD (sr=0.25 deg) instead of 8x per tile!
    const ccdNightMjds = [...new Set(ccdFrames.map((f) => nightKey(f.exp.mjd)))].map(
      (n) => ccdFrames.find((f) => nightKey(f.exp.mjd) === n).exp.mjd
    );
    const ccdSkybot = [];
    for (const nm of ccdNightMjds) {
      const objs = await querySkyBoT(ccdCenterRa, ccdCenterDec, nm, 0.25);
      if (objs === null) console.log(`   ✗ SkyBoT query FAILED for MJD ${nm.toFixed(4)} — detections in this CCD will be UNVERIFIED_QUERY_FAILED.`);
      ccdSkybot.push({ mjd: nm, objects: objs || [], skybotFailed: objs === null });
      for (const o of objs || []) uniqueSkybot.set(o.name, o);
    }
    console.log(`   Retrieved SkyBoT for CCD ${ccdName} across ${ccdNightMjds.length} nights (${ccdSkybot.reduce((a, n) => a + n.objects.length, 0)} epoch entries).`);

    for (let ti = 0; ti < activeTilePlan.length; ti++) {
      const t = activeTilePlan[ti];
      const tDir = path.join(WORK_DIR, t.tileId);
      fs.mkdirSync(tDir, { recursive: true });
      console.log(`\n--- Tile ${t.tileId} (${ti + 1}/${activeTilePlan.length} of ${ccdName}): RA=${t.ra}, Dec=${t.dec} ---`);

      const tileGaia = allGaiaStars.filter((s) => Math.hypot((s.ra - t.ra) * cosD, s.dec - t.dec) <= 0.055);
      // File name kept for wild_scan_run compatibility; contents are Gaia DR3 propagated to the median frame epoch.
      fs.writeFileSync(path.join(tDir, "gaia_dr4_wild.json"), JSON.stringify({ catalog: "gaiadr3", epochMjd: ccdMidMjd, stars: propagateGaia(tileGaia, ccdMidMjd) }));

      const filtersUsed = [...new Set(ccdFrames.map((f) => f.exp.filter))];
      const stacksMap = {};
      const stackSkips = [];
      for (const flt of filtersUsed) {
        const st = await fetchLSDR10Stack(t.ra, t.dec, SIZE_PX, flt);
        if (st.error) {
          console.log(`   ✗ No LS-DR10 template for ${flt}: ${st.error}`);
          stackSkips.push({ filter: flt, reason: st.error });
        } else {
          // Guard against negative background holes/defects in LS-DR10 stacks (which invert into fake positive peaks!)
          const sample = [];
          for (let k = 0; k < st.data.length; k += 17) if (Number.isFinite(st.data[k])) sample.push(st.data[k]);
          if (sample.length > 50) {
            sample.sort((a, b) => a - b);
            const sMed = sample[sample.length >> 1];
            const sSig = sample.map((v) => Math.abs(v - sMed)).sort((a, b) => a - b)[sample.length >> 1] * 1.4826;
            const negCut = sMed - 3.5 * Math.max(sSig, 1e-6);
            for (let k = 0; k < st.data.length; k++) if (st.data[k] < negCut) st.data[k] = NaN;
          }
          const fname = `wild_stack_${flt}.fits`;
          writeFITS(path.join(tDir, fname), SIZE_PX, SIZE_PX, st.data, {
            CTYPE1: "RA---TAN", CTYPE2: "DEC--TAN",
            CRVAL1: t.ra, CRVAL2: t.dec,
            CRPIX1: SIZE_PX / 2 + 0.5, CRPIX2: SIZE_PX / 2 + 0.5,
            CDELT1: -0.25 / 3600, CDELT2: 0.25 / 3600, PC001001: 1.0, PC002002: 1.0,
            FILTER: flt, SURVEY: "LS-DR10",
            MAGZERO: 22.5, BUNIT: "nanomaggy", // LS-DR10 coadds are nanomaggies: AB zeropoint 22.5 by definition
          });
          stacksMap[flt] = fname;
        }
      }

      const warps = [];
      let bestAstrom = null;
      for (let k = 0; k < ccdFrames.length; k++) {
        const { exp, fits } = ccdFrames[k];
        if (!stacksMap[exp.filter]) continue;
        const rep = reprojectToTargetGrid(fits, t.ra, t.dec, SIZE_PX, SIZE_PX);
        if (rep.validFrac < 0.7) continue;
        const fname = `wild_warp_${String(warps.length).padStart(2, "0")}_${exp.filter}.fits`;
        const warpCards = {
          CTYPE1: "RA---TAN", CTYPE2: "DEC--TAN",
          CRVAL1: t.ra, CRVAL2: t.dec,
          CRPIX1: SIZE_PX / 2 + 0.5, CRPIX2: SIZE_PX / 2 + 0.5,
          CDELT1: -0.25 / 3600, CDELT2: 0.25 / 3600, PC001001: 1.0, PC002002: 1.0,
          "MJD-OBS": exp.mjd, EXPTIME: exp.exptime, FILTER: exp.filter,
        };
        if (Number.isFinite(fits.header.MAGZERO)) warpCards.MAGZERO = fits.header.MAGZERO;
        if (Number.isFinite(fits.header.FWHM)) warpCards.FWHM = fits.header.FWHM;
        const bytes = writeFITS(path.join(tDir, fname), SIZE_PX, SIZE_PX, rep.data, warpCards);
        if (!bestAstrom || bestAstrom.depth5Sigma === null) bestAstrom = verifyAstrometryAndDepth(rep.data, SIZE_PX, SIZE_PX, t.ra, t.dec, propagateGaia(tileGaia, exp.mjd));
        const warpRec = {
          index: warps.length, filter: exp.filter, mjd: exp.mjd, exptime: exp.exptime,
          file: fname, bytes, md5: exp.md5, archiveFilename: exp.filename, hduIdx, ccdName,
        };
        if (Number.isFinite(fits.header.MAGZERO)) warpRec.magzero = Number(fits.header.MAGZERO.toFixed(3));
        if (Number.isFinite(fits.header.FWHM)) warpRec.fwhm = Number(fits.header.FWHM.toFixed(3));
        warps.push(warpRec);
      }

      if (warps.length === 0) {
        const reason = stackSkips.length ? stackSkips.map((x) => `${x.filter}: ${x.reason}`).join("; ") : "no warp with >= 70% overlap";
        console.log(`   Skipping tile ${t.tileId}: ${reason}`);
        tileSummaries.push({ tileId: t.tileId, ccdName, ra: t.ra, dec: t.dec, framesUsed: 0, depth5Sigma: null, skipped: reason, orbitsTested: { scanA: 0, scanB: 0, scanC: 0, total: 0 }, blindDetections: 0 });
        if (!KEEP_FITS) for (const f of fs.readdirSync(tDir)) if (f.endsWith(".fits")) fs.unlinkSync(path.join(tDir, f));
        continue;
      }

      // Filter pre-fetched CCD SkyBoT entries to within 0.07 deg of this tile!
      const skybot = ccdSkybot.map((n) => ({
        mjd: n.mjd,
        skybotFailed: n.skybotFailed,
        objects: n.objects.filter((o) => Math.hypot((o.raDeg - t.ra) * cosD, o.decDeg - t.dec) <= 0.07),
      }));

      const manifest = {
        survey: "DECam_Archive_v5",
        observatoryCode: "W84",
        ccdName,
        hduIdx,
        depth5Sigma: bestAstrom?.depth5Sigma ?? null, // null = not measured (no Gaia matches)
        astrometryCheck: bestAstrom,
        target: { ra: t.ra, dec: t.dec, sizePx: SIZE_PX, sizeArcmin: 4 },
        warps,
        stacks: stacksMap,
        stackSkips,
        skybot,
      };
      fs.writeFileSync(path.join(tDir, "wild_manifest.json"), JSON.stringify(manifest, null, 2));
      console.log(`   Prepared ${warps.length} warps | astrom=${bestAstrom?.medianAstromErrArcsec}" (${bestAstrom?.matchedStars} Gaia) | 5σ=${bestAstrom?.depth5Sigma}m`);

      const scanArgs = [path.join(__dirname, "wild_scan_run.mjs"), `--dir=${tDir}`, `--out=${tDir}`, `--outfile=wild_scan_results.json`];
      if (SELF_TEST_ONLY) scanArgs.push("--self-test");
      const tSpawn = Date.now();
      spawnSync(process.execPath, scanArgs, { stdio: "inherit" });

      let tileOrbits = 0, tileScanB = 0, tileScanC = 0, tileDets = [];
      const tr = readScanResult(tDir, "wild_scan_results.json", SELF_TEST_ONLY, tSpawn);
      if (tr) {
        tileScanB = tr.orbitsTested?.scanB || 0;
        tileScanC = tr.orbitsTested?.scanC || 0;
        tileOrbits = tr.orbitsTested?.total || (tileScanB + tileScanC);
        totalOrbits += tileOrbits;
        totalScanB += tileScanB;
        totalScanC += tileScanC;
        totalGhosts += tr.ghostsRejectedA || 0;
        tileDets = [
          ...(tr.detections?.scanB_kbo || []),
          ...(tr.detections?.scanC_extreme_p9 || []),
        ].map((d) => ({ ...d, tileId: t.tileId, ccdName, hduIdx }));
        tileDets = markSkybotUnverified(tileDets, skybot);
        allBlindDetections.push(...tileDets);
      }

      tileSummaries.push({
        tileId: t.tileId,
        ccdName,
        ra: t.ra,
        dec: t.dec,
        framesUsed: warps.length,
        depth5Sigma: bestAstrom?.depth5Sigma ?? null,
        astrometryArcsec: bestAstrom?.medianAstromErrArcsec ?? null,
        orbitsTested: { scanA: 0, scanB: tileScanB, scanC: tileScanC, total: tileOrbits },
        blindDetections: tileDets.length,
      });

      if (!KEEP_FITS) {
        for (const f of fs.readdirSync(tDir)) {
          if (f.endsWith(".fits")) fs.unlinkSync(path.join(tDir, f));
        }
      }
    }
    if (SELF_TEST_ONLY) break;
  }

  // Clean up HDU cache unless --keep-fits or --self-test
  if (!KEEP_FITS && !SELF_TEST_ONLY) {
    fs.rmSync(cacheDir, { recursive: true, force: true });
  }

  if (SELF_TEST_ONLY) {
    console.log(`\n=== DECam v5.1 SELF-TEST COMPLETE (${((Date.now() - tStart) / 60000).toFixed(1)} min) ===`);
    return;
  }

  const meanRa = tileSummaries.length ? tileSummaries.reduce((s, t) => s + t.ra, 0) / tileSummaries.length : FIELD_RA;
  const meanDec = tileSummaries.length ? tileSummaries.reduce((s, t) => s + t.dec, 0) / tileSummaries.length : FIELD_DEC;

  const catalog = {
    prefix: PREFIX,
    survey: "DECam_Archive_v5",
    version: "v5.2-wcsfixed",
    ccdsScanned,
    generatedAt: new Date().toISOString(),
    center: { ra: Number(meanRa.toFixed(5)), dec: Number(meanDec.toFixed(5)) },
    dateRange: { min: burst[0].dateObs, max: burst[burst.length - 1].dateObs },
    exposuresUsed: burst.map((e) => ({ dateObs: e.dateObs, filter: e.filter, exptime: e.exptime, md5: e.md5, filename: e.filename })),
    totalOrbitsTested: totalOrbits,
    summary: {
      tilesCompleted: tileSummaries.length,
      activeTiles: tileSummaries.filter((t) => (t.orbitsTested?.total || 0) > 0).length,
      totalOrbitsTested: totalOrbits,
      scanB: totalScanB,
      scanC: totalScanC,
      ghostsRejected: totalGhosts,
      blindDetections: allBlindDetections.length,
      skybotUniqueObjects: uniqueSkybot.size,
      runtimeMin: Number(((Date.now() - tStart) / 60000).toFixed(2)),
      qualityFilter: {
        minZp: MIN_ZP,
        maxFwhm: MAX_FWHM,
        framesRejected: rejectedFrames.length,
        ccdsSkipped: skippedCcds.length,
        rejectedFrames,
        skippedCcds,
      },
    },
    tiles: tileSummaries,
    knownSkyBoTObjectsInMosaic: [...uniqueSkybot.values()],
    blindDetections: allBlindDetections,
  };

  const outJson = path.join(OUT_DIR, `${PREFIX}_catalog.json`);
  const outSvg = path.join(OUT_DIR, `${PREFIX}_sky_map.svg`);
  fs.writeFileSync(outJson, JSON.stringify(catalog, null, 2));
  generateSkyMapSVG(catalog, outSvg);

  console.log(`\n=== DECam v5.1 (2025–2026 Multi-CCD [${ccdsScanned.join(",")}]) COMPLETE in ${catalog.summary.runtimeMin} min ===`);
  console.log(`Active tiles: ${catalog.summary.activeTiles}/${catalog.summary.tilesCompleted} | Orbits: ${totalOrbits.toLocaleString()} | Blind detections: ${allBlindDetections.length}`);
  console.log(`Saved: ${outJson}\nSaved: ${outSvg}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  main().catch((e) => {
    console.error("FATAL:", e);
    process.exit(1);
  });
}
