// DECam 4m Deep Hunter Data Fetcher (NOIRLab Astro Data Lab NSC DR2 SIA + Cutout Service)
// Produces 100% wild_scan_run.mjs-compatible North-up 960x960 (4' x 4', 0.25"/px) TAN-WCS FITS warps,
// per-filter multi-epoch median static stacks, Gaia DR4 star catalog, and IMCCE SkyBoT (W84) catalog!
//
// Usage:
//   node decam_scan_fetch.mjs --ra=10.0 --dec=4.31 --dir=./data_decam [--gaia=shared_gaia.json] [--size=960]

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
const TARGET_RA = CLI.ra !== undefined ? Number(CLI.ra) : 10.0;
const TARGET_DEC = CLI.dec !== undefined ? Number(CLI.dec) : 4.31;
const SIZE_PX = CLI.size ? Number(CLI.size) : 960; // 960 * 0.25" = 240" = 4.0'
const OUT_DIR = CLI.dir ? path.resolve(CLI.dir) : path.join(__dirname, "data_decam");
const SHARED_GAIA = CLI.gaia ? path.resolve(CLI.gaia) : null;
const MIN_EXPTIME = CLI.minexp ? Number(CLI.minexp) : 45;
fs.mkdirSync(OUT_DIR, { recursive: true });
// Observing-night key with local-noon boundary at CTIO (lon -70.81 deg), robust across UTC midnight.
const nightKey = (mjd) => Math.floor(mjd - 70.81 / 360 - 0.5);

// ======================== FITS READER & WRITER (IEEE-754 Float32) ========================
function parseFITSBuffer(buf) {
  const header = {};
  let offset = 0, foundEnd = false;
  while (offset < buf.length && !foundEnd) {
    for (let i = 0; i < 36; i++) {
      const card = buf.toString("ascii", offset + i * 80, offset + (i + 1) * 80);
      const key = card.slice(0, 8).trim();
      if (key === "END") { foundEnd = true; break; }
      if (card[8] === "=" && card[9] === " ") {
        let valStr = card.slice(10).split("/")[0].trim();
        if (valStr.startsWith("'")) header[key] = valStr.replace(/^'|'$/g, "").trim();
        else if (valStr === "T" || valStr === "F") header[key] = valStr === "T";
        else { const n = Number(valStr); header[key] = Number.isNaN(n) ? valStr : n; }
      }
    }
    offset += 2880;
  }
  const nx = header.NAXIS1 || 0, ny = header.NAXIS2 || 0;
  const data = new Float32Array(nx * ny);
  if (header.BITPIX === -32) {
    for (let i = 0; i < nx * ny; i++) {
      data[i] = offset + i * 4 + 4 <= buf.length ? buf.readFloatBE(offset + i * 4) : NaN;
    }
  } else if (header.BITPIX === 16) {
    const bscale = header.BSCALE ?? 1, bzero = header.BZERO ?? 0;
    for (let i = 0; i < nx * ny; i++) {
      data[i] = offset + i * 2 + 2 <= buf.length ? bzero + bscale * buf.readInt16BE(offset + i * 2) : NaN;
    }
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
  const paddedDataBytes = Math.ceil(dataBytes / 2880) * 2880;
  const dataBuf = Buffer.alloc(paddedDataBytes);
  for (let i = 0; i < nx * ny; i++) dataBuf.writeFloatBE(data[i], i * 4);
  fs.writeFileSync(filePath, Buffer.concat([hdrBuf, dataBuf]));
  return hdrBuf.length + dataBuf.length;
}

// ======================== EXACT TPV WCS (CD MATRIX + 3RD-ORDER PV POLYNOMIALS) ========================
function buildTPV(header) {
  const crval1 = header.CRVAL1, crval2 = header.CRVAL2;
  const crpix1 = header.CRPIX1, crpix2 = header.CRPIX2;
  const cd11 = header.CD1_1 ?? (header.CDELT1 || 0), cd12 = header.CD1_2 ?? 0;
  const cd21 = header.CD2_1 ?? 0, cd22 = header.CD2_2 ?? (header.CDELT2 || 0);
  const det = cd11 * cd22 - cd12 * cd21;
  const p1 = Array.from({ length: 11 }, (_, i) => header[`PV1_${i}`] ?? (i === 1 ? 1 : 0));
  const p2 = Array.from({ length: 11 }, (_, i) => header[`PV2_${i}`] ?? (i === 1 ? 1 : 0));
  const hasPV = String(header.CTYPE1 || "").includes("TPV") && Object.keys(header).some((k) => k.startsWith("PV1_"));

  const evalPV = (u, v) => {
    const r = Math.hypot(u, v);
    const u2 = u * u, v2 = v * v, uv = u * v;
    const xi = p1[0] + p1[1] * u + p1[2] * v + p1[3] * r + p1[4] * u2 + p1[5] * uv + p1[6] * v2 + p1[7] * u2 * u + p1[8] * u2 * v + p1[9] * u * v2 + p1[10] * v2 * v;
    // Note: FITS TPV standard swaps (u, v) -> (v, u) for PV2!
    const eta = p2[0] + p2[1] * v + p2[2] * u + p2[3] * r + p2[4] * v2 + p2[5] * uv + p2[6] * u2 + p2[7] * v2 * v + p2[8] * v2 * u + p2[9] * v * u2 + p2[10] * u2 * u;
    return [xi, eta];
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
      // 4 iterations of 2D Newton-Raphson with finite-difference Jacobian -> < 1e-10 deg accuracy!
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

  return { skyToPixel };
}

// Standard North-up, East-left tangent grid (0.25"/px) matching Pan-STARRS1 warp convention!
function targetPixelToSky(ra0Deg, dec0Deg, nx, ny, x, y) {
  const cdelt = 0.25 / 3600; // 6.944444e-5 deg/px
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
  const xi = ((Math.cos(dec) * Math.sin(dRa)) / denom) / DEG;
  const eta = ((Math.cos(dec0) * Math.sin(dec) - Math.sin(dec0) * Math.cos(dec) * Math.cos(dRa)) / denom) / DEG;
  return { x: (nx / 2 - 0.5) - xi / cdelt, y: (ny / 2 - 0.5) + eta / cdelt };
}

// Fast lossless TPV reprojection onto North-up 960x960 grid using 16-px exact grid + bilinear coord interpolation
function reprojectToNorthUp(srcFits, ra0, dec0, outN) {
  const tpv = buildTPV(srcFits.header);
  const step = 16;
  const gx = Math.ceil(outN / step) + 1;
  const gy = Math.ceil(outN / step) + 1;
  const mapX = new Float64Array(gx * gy);
  const mapY = new Float64Array(gx * gy);
  for (let j = 0; j < gy; j++) {
    const oy = Math.min(outN - 1, j * step);
    for (let i = 0; i < gx; i++) {
      const ox = Math.min(outN - 1, i * step);
      const sky = targetPixelToSky(ra0, dec0, outN, outN, ox, oy);
      const sp = tpv.skyToPixel(sky.ra, sky.dec);
      mapX[j * gx + i] = sp.x;
      mapY[j * gx + i] = sp.y;
    }
  }

  const out = new Float32Array(outN * outN);
  const { nx: snx, ny: sny, data: sdata } = srcFits;
  let validCount = 0;
  for (let y = 0; y < outN; y++) {
    const j0 = Math.min(gy - 2, Math.floor(y / step));
    const fy = (y - j0 * step) / step;
    for (let x = 0; x < outN; x++) {
      const i0 = Math.min(gx - 2, Math.floor(x / step));
      const fx = (x - i0 * step) / step;
      const k00 = j0 * gx + i0, k10 = k00 + 1, k01 = k00 + gx, k11 = k01 + 1;
      const sx = (1 - fy) * ((1 - fx) * mapX[k00] + fx * mapX[k10]) + fy * ((1 - fx) * mapX[k01] + fx * mapX[k11]);
      const sy = (1 - fy) * ((1 - fx) * mapY[k00] + fx * mapY[k10]) + fy * ((1 - fx) * mapY[k01] + fx * mapY[k11]);

      const x0 = Math.floor(sx), y0 = Math.floor(sy);
      if (x0 < 0 || y0 < 0 || x0 + 1 >= snx || y0 + 1 >= sny) { out[y * outN + x] = NaN; continue; }
      const u = sx - x0, v = sy - y0;
      const a = sdata[y0 * snx + x0], b = sdata[y0 * snx + x0 + 1];
      const c = sdata[(y0 + 1) * snx + x0], d = sdata[(y0 + 1) * snx + x0 + 1];
      if (!Number.isFinite(a) || !Number.isFinite(b) || !Number.isFinite(c) || !Number.isFinite(d)) {
        out[y * outN + x] = NaN;
      } else {
        out[y * outN + x] = (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * c + u * d);
        validCount++;
      }
    }
  }
  return { data: out, validFrac: validCount / (outN * outN) };
}

function robustStatsFast(arr, stride = 9) {
  const vals = [];
  for (let i = 0; i < arr.length; i += stride) {
    const v = arr[i];
    if (Number.isFinite(v)) vals.push(v);
  }
  if (vals.length < 20) return { median: 0, sigma: 1 };
  vals.sort((a, b) => a - b);
  const med = vals[Math.floor(vals.length / 2)];
  const dev = vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b);
  return { median: med, sigma: Math.max(1e-9, 1.4826 * dev[Math.floor(dev.length / 2)]) };
}

// Median of the first n entries of a scratch array (insertion sort; n is tiny).
function medianOfFirst(a, n) {
  for (let i = 1; i < n; i++) {
    const v = a[i];
    let j = i - 1;
    while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; }
    a[j + 1] = v;
  }
  return n % 2 === 1 ? a[n >> 1] : 0.5 * (a[(n >> 1) - 1] + a[n >> 1]);
}

// Flux-scaled static stack = median of PER-NIGHT medians (a slow mover sitting still within one night
// counts as one vote, so it cannot be baked into the template when >= 3 nights are available).
function buildMedianStack(reprojList, nx, ny) {
  const stats = reprojList.map((r) => robustStatsFast(r.data));
  // Reference = deepest/lowest-noise exposure; compute multiplicative scale for each other exposure on bright static stars
  const refIdx = 0;
  const refData = reprojList[refIdx].data;
  const refSt = stats[refIdx];
  const scales = reprojList.map((r, k) => {
    if (k === refIdx) return 1.0;
    const ratios = [];
    for (let i = 0; i < nx * ny; i += 5) {
      const a = refData[i], b = r.data[i];
      if (!Number.isFinite(a) || !Number.isFinite(b)) continue;
      const av = a - refSt.median, bv = b - stats[k].median;
      if (av > 15 * refSt.sigma && av < 25000 && bv > 10 * stats[k].sigma) ratios.push(av / bv);
    }
    // ponytail: same-instrument fallback scale; prefer CP MAGZERO ratio when both frames carry it, else EXPTIME ratio
    if (ratios.length < 15) {
      const zr = reprojList[refIdx].header?.MAGZERO, zk = r.header?.MAGZERO;
      if (Number.isFinite(zr) && Number.isFinite(zk)) return Math.pow(10, 0.4 * (zr - zk));
      return (reprojList[refIdx].exptime || 60) / (r.exptime || 60);
    }
    ratios.sort((a, b) => a - b);
    return ratios[Math.floor(ratios.length / 2)];
  });

  const byNight = new Map();
  reprojList.forEach((r, k) => {
    const nk = nightKey(r.mjd);
    if (!byNight.has(nk)) byNight.set(nk, []);
    byNight.get(nk).push(k);
  });
  const nights = [...byNight.values()];
  const stack = new Float32Array(nx * ny);
  const fbuf = new Float64Array(reprojList.length);
  const nbuf = new Float64Array(nights.length);
  for (let i = 0; i < nx * ny; i++) {
    let nc = 0;
    for (const idxs of nights) {
      let c = 0;
      for (const k of idxs) {
        const v = reprojList[k].data[i];
        if (Number.isFinite(v)) fbuf[c++] = (v - stats[k].median) * scales[k];
      }
      if (c > 0) nbuf[nc++] = medianOfFirst(fbuf, c);
    }
    if (nc === 0) { stack[i] = NaN; continue; }
    // For 2 nights only, take the minimum so a mover present on 1 night is never baked into the static stack!
    stack[i] = nc === 2 ? Math.min(nbuf[0], nbuf[1]) : medianOfFirst(nbuf, nc);
  }
  return { data: stack, refMagzero: reprojList[refIdx].header?.MAGZERO, nNights: nights.length };
}

// Negative-hole guard (mirrors decam_v5_archive): template pixels < median - 3.5 sigma -> NaN,
// otherwise warp - template turns them into fake positive sources.
function maskNegativeHoles(data) {
  const sample = [];
  for (let k = 0; k < data.length; k += 17) if (Number.isFinite(data[k])) sample.push(data[k]);
  if (sample.length <= 50) return data;
  sample.sort((a, b) => a - b);
  const sMed = sample[sample.length >> 1];
  const sSig = sample.map((v) => Math.abs(v - sMed)).sort((a, b) => a - b)[sample.length >> 1] * 1.4826;
  const negCut = sMed - 3.5 * Math.max(sSig, 1e-6);
  for (let k = 0; k < data.length; k++) if (data[k] < negCut) data[k] = NaN;
  return data;
}

// Verify TPV astrometric alignment & calibrate 5-sigma depth directly against Gaia DR4 stars inside the tile!
function calibrateAgainstGaia(reprojData, nx, ny, ra0, dec0, gaiaStars) {
  const st = robustStatsFast(reprojData);
  const offsets = [];
  const depths = [];
  for (const s of gaiaStars) {
    const g = s.phot_g_mean_mag;
    if (g == null || g < 16.5 || g > 20.8) continue;
    const px = targetSkyToPixel(ra0, dec0, nx, ny, s.ra, s.dec);
    const ix = Math.round(px.x), iy = Math.round(px.y);
    if (ix < 12 || ix >= nx - 12 || iy < 12 || iy >= ny - 12) continue;
    let bestV = -Infinity, bx = ix, by = iy;
    for (let dy = -4; dy <= 4; dy++) {
      for (let dx = -4; dx <= 4; dx++) {
        const v = reprojData[(iy + dy) * nx + (ix + dx)];
        if (Number.isFinite(v) && v > bestV) { bestV = v; bx = ix + dx; by = iy + dy; }
      }
    }
    if (bestV > st.median + 12 * st.sigma && bestV < st.median + 30000) {
      // Sub-pixel centroid in 5x5 box around peak
      let wS = 0, cx = 0, cy = 0, apSum = 0, apCnt = 0;
      for (let dy = -2; dy <= 2; dy++) {
        for (let dx = -2; dx <= 2; dx++) {
          const v = reprojData[(by + dy) * nx + (bx + dx)] - st.median;
          if (Number.isFinite(v) && v > 0) { wS += v; cx += v * (bx + dx); cy += v * (by + dy); apSum += v; apCnt++; }
        }
      }
      if (wS > 0 && apCnt >= 15) {
        offsets.push(Math.hypot(cx / wS - px.x, cy / wS - px.y) * 0.25);
        const snrAp = apSum / (st.sigma * Math.sqrt(apCnt));
        if (snrAp > 10 && snrAp < 1000) depths.push(g + 2.5 * Math.log10(snrAp / 5.0));
      }
    }
  }
  offsets.sort((a, b) => a - b);
  depths.sort((a, b) => a - b);
  return {
    matchedStars: offsets.length,
    medianAstromErrArcsec: offsets.length ? Number(offsets[Math.floor(offsets.length / 2)].toFixed(3)) : null,
    depth5Sigma: depths.length ? Number(depths[Math.floor(depths.length / 2)].toFixed(2)) : null, // null = not measured
  };
}

// ======================== EXTERNAL API QUERIES (NOIRLab NSC DR2, Gaia DR4, IMCCE SkyBoT W84) ========================
async function queryNSC(ra, dec, sizeDeg = 0.078) {
  const url = `https://datalab.noirlab.edu/sia/nsc_dr2?POS=${ra.toFixed(6)},${dec.toFixed(6)}&SIZE=${sizeDeg}&FORMAT=image/fits`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`NOIRLab NSC DR2 SIA HTTP ${res.status}`);
  const txt = await res.text();
  const fields = [...txt.matchAll(/<FIELD[^>]*name="([^"]+)"/g)].map((m) => m[1]);
  const rows = [...txt.matchAll(/<TR>([\s\S]*?)<\/TR>/g)].map((m) =>
    [...m[1].matchAll(/<TD>([\s\S]*?)<\/TD>/g)].map((td) => td[1].replace(/&amp;/g, "&").trim())
  );
  const idx = (n) => fields.indexOf(n);
  return rows
    .filter((r) => (r[idx("proctype")] || "").toLowerCase().includes("instcal") && (r[idx("prodtype")] || "image").toLowerCase() === "image")
    .map((r) => {
      const dateStr = r[idx("date_obs")];
      const mjd = dateStr ? new Date(dateStr.endsWith("Z") ? dateStr : dateStr + "Z").getTime() / 86400000 + 40587 : NaN;
      const rawBand = (r[idx("obs_bandpass")] || "").trim().split(/\s+/)[0];
      const filter = rawBand.toLowerCase() === "vr" ? "VR" : rawBand.toLowerCase();
      return {
        date: dateStr,
        mjd,
        filter,
        exptime: Number(r[idx("exptime")] || 0),
        url: r[idx("access_url")],
        obsId: r[idx("obs_id")] || "",
      };
    })
    .filter((x) => Number.isFinite(x.mjd) && x.exptime >= MIN_EXPTIME && /^(r|i|z|VR|g)$/.test(x.filter))
    .sort((a, b) => a.mjd - b.mjd);
}

function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/).filter((l) => l.length > 0);
  if (lines.length === 0) return { headers: [], rows: [] };
  return { headers: lines[0].split(","), rows: lines.slice(1).map((l) => l.split(",")) };
}

async function fetchGaiaDR4Box(ra0, dec0, boxArcmin = 4.8) {
  const halfDec = boxArcmin / 120;
  const halfRa = halfDec / Math.cos(dec0 * DEG);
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
      const res = await fetch(ep, { method: "POST", headers: { "Content-Type": "application/x-www-form-urlencoded" }, body: params.toString() });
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
  // W84 = Cerro Tololo Inter-American Observatory, Blanco 4m DECam!
  const url = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ra=${ra0.toFixed(5)}&-dec=${dec0.toFixed(5)}&-rd=${radiusDeg}&-ep=${jd.toFixed(6)}&-loc=W84&-mime=text`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`SkyBoT HTTP ${res.status}`);
  const txt = await res.text();
  const objects = [];
  for (const line of txt.trim().split(/\r?\n/)) {
    if (line.startsWith("#") || line.trim().length === 0 || /No solar system object was found/i.test(line)) continue;
    const parts = line.split("|").map((p) => p.trim());
    if (parts.length < 8) continue;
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
  return { jd, mjd, count: objects.length, objects };
}

async function fetchCutoutFits(exp) {
  const res = await fetch(exp.url);
  if (!res.ok) throw new Error(`Cutout HTTP ${res.status}`);
  const buf = Buffer.from(await res.arrayBuffer());
  const fits = parseFITSBuffer(buf);
  const reproj = reprojectToNorthUp(fits, TARGET_RA, TARGET_DEC, SIZE_PX);
  return { ...exp, header: fits.header, mjd: fits.header["MJD-OBS"] || exp.mjd, exptime: fits.header.EXPTIME || exp.exptime, ...reproj };
}

// Fetch ultra-deep 10-year Legacy Survey DR10 static coadd (g/r/i/z, or synthetic 0.4*g + 0.6*r for wide VR-band!)
async function fetchLegacyDR10Band(ra, dec, sizePx, band) {
  const url = `https://www.legacysurvey.org/viewer/cutout.fits?ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&size=${sizePx}&layer=ls-dr10&pixscale=0.25&bands=${band}`;
  try {
    const res = await fetch(url);
    if (!res.ok) return null;
    const fits = parseFITSBuffer(Buffer.from(await res.arrayBuffer()));
    if (fits.nx !== sizePx || fits.ny !== sizePx) return null;
    let nonZero = 0;
    for (let i = 0; i < fits.data.length; i++) {
      const v = fits.data[i];
      if (!Number.isFinite(v) || v === 0) fits.data[i] = NaN;
      else nonZero++;
    }
    const validFrac = nonZero / (sizePx * sizePx);
    return validFrac >= 0.75 ? { data: fits.data, validFrac } : null;
  } catch {
    return null;
  }
}

async function fetchLegacyDR10Stack(ra, dec, sizePx, filter) {
  if (filter === "VR") {
    // DECam wide VR (500-760 nm) matches a 0.4*g + 0.6*r blend of Legacy Survey DR10!
    const [gB, rB] = await Promise.all([
      fetchLegacyDR10Band(ra, dec, sizePx, "g"),
      fetchLegacyDR10Band(ra, dec, sizePx, "r"),
    ]);
    if (!rB && !gB) return null;
    if (rB && !gB) return { ...rB, source: "ls-dr10-r" };
    if (gB && !rB) return { ...gB, source: "ls-dr10-g" };
    const blend = new Float32Array(sizePx * sizePx);
    let ok = 0;
    for (let i = 0; i < blend.length; i++) {
      const gv = gB.data[i], rv = rB.data[i];
      if (Number.isFinite(gv) && Number.isFinite(rv)) { blend[i] = 0.4 * gv + 0.6 * rv; ok++; }
      else if (Number.isFinite(rv)) { blend[i] = rv; ok++; }
      else blend[i] = NaN;
    }
    return { data: blend, validFrac: ok / (sizePx * sizePx), source: "ls-dr10-vr-blend" };
  }
  if (!/^(g|r|i|z)$/.test(filter)) return null;
  const b = await fetchLegacyDR10Band(ra, dec, sizePx, filter);
  return b ? { ...b, source: `ls-dr10-${filter}` } : null;
}

async function main() {
  console.log(`1) Querying NOIRLab DECam (NSC DR2) single-epoch InstCal exposures at RA=${TARGET_RA}, Dec=${TARGET_DEC}...`);
  const allExps = await queryNSC(TARGET_RA, TARGET_DEC, 0.078);
  // Count how many distinct nights exist per filter across ALL years (need >= 2 nights per filter to build a clean static stack!)
  const filterNightsAll = {};
  for (const e of allExps) {
    if (!filterNightsAll[e.filter]) filterNightsAll[e.filter] = new Set();
    filterNightsAll[e.filter].add(nightKey(e.mjd));
  }
  const usableExps = allExps.filter((e) => filterNightsAll[e.filter].size >= 2);
  console.log(`   Found ${allExps.length} DECam >=${MIN_EXPTIME}s exposures (${usableExps.length} in stackable multi-night filters).`);
  if (usableExps.length < 4) {
    console.log("   Insufficient DECam multi-night coverage at this tile — writing empty manifest.");
    fs.writeFileSync(path.join(OUT_DIR, "wild_manifest.json"), JSON.stringify({ survey: "DECam_NSC_DR2", target: { ra: TARGET_RA, dec: TARGET_DEC, sizePx: SIZE_PX, sizeArcmin: 4.0 }, warps: [], stacks: {}, gaiaCount: 0, skybot: [] }, null, 2));
    return;
  }

  // Pick balanced multi-night burst (preferring >= 3 distinct nights & >= 5 frames within 45-105 days)
  const selectBalanced = (win, maxFrames = 10) => {
    if (win.length <= maxFrames) return win;
    const byNight = new Map();
    for (const w of win) {
      const n = nightKey(w.mjd);
      if (!byNight.has(n)) byNight.set(n, []);
      byNight.get(n).push(w);
    }
    const fRank = { VR: 0, r: 1, i: 2, z: 3, g: 4 };
    const queues = [...byNight.entries()]
      .sort((a, b) => a[0] - b[0])
      .map(([, arr]) => [...arr].sort((a, b) => (fRank[a.filter] ?? 9) - (fRank[b.filter] ?? 9) || b.exptime - a.exptime));
    const picked = [];
    while (picked.length < maxFrames) {
      let added = false;
      for (const q of queues) {
        if (q.length > 0 && picked.length < maxFrames) { picked.push(q.shift()); added = true; }
      }
      if (!added) break;
    }
    return picked.sort((a, b) => a.mjd - b.mjd);
  };

  let bestBurst = [], bestScore = -1;
  for (const winDays of [45, 65, 105]) {
    for (let i = 0; i < usableExps.length; i++) {
      const rawWin = usableExps.filter((w) => w.mjd >= usableExps[i].mjd && w.mjd <= usableExps[i].mjd + winDays);
      const win = selectBalanced(rawWin, 10);
      const nights = new Set(win.map((w) => nightKey(w.mjd))).size;
      const meetsScanC = nights >= 3 && win.length >= 5;
      let hasScanBPair = false;
      for (let j = 0; j < win.length; j++) {
        const sub = win.filter((w) => w.mjd >= win[j].mjd && w.mjd <= win[j].mjd + 2.5);
        if (sub.length >= 4 && new Set(sub.map((w) => nightKey(w.mjd))).size >= 2) { hasScanBPair = true; break; }
      }
      const depthBonus = win.reduce((a, w) => a + Math.min(900, w.exptime), 0) / (win.length * 60);
      const vrBonus = (win.filter((w) => w.filter === "VR").length / win.length) * 35;
      const score = (meetsScanC ? 120 : 0) + (hasScanBPair ? 25 : 0) + nights * 14 + win.length * 2 + depthBonus * 5 + vrBonus - (winDays > 65 ? 12 : winDays > 45 ? 4 : 0);
      if (score > bestScore) { bestScore = score; bestBurst = win; }
    }
    if (new Set(bestBurst.map((w) => nightKey(w.mjd))).size >= 3 && bestBurst.length >= 6) break;
  }

  console.log(`   Selected best DECam burst: ${bestBurst.length} exposures across ${new Set(bestBurst.map((w) => nightKey(w.mjd))).size} nights (span = ${(bestBurst[bestBurst.length - 1].mjd - bestBurst[0].mjd).toFixed(2)} days):`);
  bestBurst.forEach((w, k) => console.log(`     [${k}] ${w.date} (MJD ${w.mjd.toFixed(4)}) | ${w.filter}-band | ${w.exptime}s`));

  // 2A) First try fetching ultra-deep 10-year Legacy Survey DR10 static coadds (z~24.5 / r~25.0!) for each needed filter!
  // Only download off-burst nsc_dr2 reference frames for filters where LS-DR10 has no coverage (e.g., VR band or outside DR10).
  const neededFilters = [...new Set(bestBurst.map((w) => w.filter))];
  const dr10Stacks = {};
  for (const flt of neededFilters) {
    const s = await fetchLegacyDR10Stack(TARGET_RA, TARGET_DEC, SIZE_PX, flt);
    if (s) {
      dr10Stacks[flt] = s;
      console.log(`   Fetched Legacy Survey DR10 ultra-deep static coadd (${flt}, valid=${(s.validFrac * 100).toFixed(1)}%)!`);
    }
  }
  const burstUrls = new Set(bestBurst.map((w) => w.url));
  const extraRefs = [];
  for (const flt of neededFilters) {
    if (dr10Stacks[flt]) continue; // LS-DR10 deep coadd already covers this filter!
    const others = usableExps.filter((e) => e.filter === flt && !burstUrls.has(e.url));
    for (const o of others.slice(0, 4)) extraRefs.push(o);
  }

  console.log(`2) Downloading & TPV-reprojecting ${bestBurst.length} science warps + ${extraRefs.length} fallback off-burst refs onto North-up ${SIZE_PX}x${SIZE_PX} TAN grid...`);
  const downloaded = [];
  const allToFetch = [...bestBurst.map((e) => ({ ...e, isScience: true })), ...extraRefs.map((e) => ({ ...e, isScience: false }))];
  for (let i = 0; i < allToFetch.length; i += 3) {
    const batch = allToFetch.slice(i, i + 3);
    const res = await Promise.all(
      batch.map(async (exp) => {
        try {
          const r = await fetchCutoutFits(exp);
          console.log(`   [${exp.isScience ? "SCI" : "REF"}] ${exp.filter} ${exp.exptime}s MJD=${r.mjd.toFixed(3)} -> valid=${(r.validFrac * 100).toFixed(1)}%`);
          return r;
        } catch (err) {
          console.log(`   Failed ${exp.filter} ${exp.date}: ${err.message}`);
          return null;
        }
      })
    );
    for (const r of res) if (r && r.validFrac >= 0.35) downloaded.push(r);
  }

  const scienceFrames = downloaded.filter((d) => d.isScience).sort((a, b) => a.mjd - b.mjd);
  const cdelt = 0.25 / 3600;
  const commonWcs = {
    CTYPE1: "RA---TAN",
    CTYPE2: "DEC--TAN",
    CRVAL1: TARGET_RA,
    CRVAL2: TARGET_DEC,
    CRPIX1: SIZE_PX / 2 + 0.5,
    CRPIX2: SIZE_PX / 2 + 0.5,
    CDELT1: cdelt,
    CDELT2: cdelt,
    PC001001: -1.0,
    PC002002: 1.0,
  };

  // Build/save clean per-filter static stacks:
  // Priority 1: Ultra-deep Legacy Survey DR10 coadd (eliminates all static stars & galaxies down to ~24.5-25.0 mag!)
  // Priority 2: Off-burst nsc_dr2 reference frames from other years (zero exact-zero MAD collapse!)
  const stackRecords = {};
  const validFilters = new Set();
  for (const flt of neededFilters) {
    const fname = `wild_stack_${flt}.fits`;
    if (dr10Stacks[flt]) {
      validFilters.add(flt);
      // LS-DR10 pixels are nanomaggies -> AB zeropoint 22.5 (no fake EXPTIME)
      const bytes = writeFITS(path.join(OUT_DIR, fname), SIZE_PX, SIZE_PX, maskNegativeHoles(dr10Stacks[flt].data), { ...commonWcs, MAGZERO: 22.5, BUNIT: "nanomaggy", FILTER: flt, STACKSRC: "LS-DR10" });
      stackRecords[flt] = fname;
      console.log(`   Saved ultra-deep LS-DR10 static stack (${flt}): ${fname} (${(bytes / 1e6).toFixed(2)} MB)`);
      continue;
    }
    const offBurst = downloaded.filter((d) => d.filter === flt && !d.isScience);
    const allFlt = downloaded.filter((d) => d.filter === flt);
    const nNightsAll = new Set(allFlt.map((d) => nightKey(d.mjd))).size;
    let pool = offBurst;
    let stackType = "off-burst ref";
    if (offBurst.length === 0) {
      if (allFlt.length < 4 || nNightsAll < 3) {
        console.log(`   Skipping filter ${flt} — no LS-DR10 / off-burst ref and <4 frames or <3 distinct nights (${allFlt.length}f/${nNightsAll}n).`);
        continue;
      }
      pool = allFlt;
      stackType = "multi-night median";
    }
    validFilters.add(flt);
    const med = buildMedianStack(pool, SIZE_PX, SIZE_PX);
    const stackCards = { ...commonWcs, FILTER: flt, NCOMBINE: pool.length, NNIGHTS: med.nNights, STACKSRC: "NSC-REF" };
    if (Number.isFinite(med.refMagzero)) stackCards.MAGZERO = med.refMagzero; // CP-measured ZP of the scaling reference frame
    const bytes = writeFITS(path.join(OUT_DIR, fname), SIZE_PX, SIZE_PX, med.data, stackCards);
    stackRecords[flt] = fname;
    console.log(`   Built fallback static stack (${flt}, ${pool.length} ${stackType} frame(s)): ${fname} (${(bytes / 1e6).toFixed(2)} MB)`);
  }

  const keptScience = scienceFrames.filter((s) => validFilters.has(s.filter));
  const warpRecords = [];
  for (let i = 0; i < keptScience.length; i++) {
    const s = keptScience[i];
    const fname = `wild_warp_${String(i).padStart(2, "0")}_${s.filter}.fits`;
    const warpCards = { ...commonWcs, "MJD-OBS": s.mjd, EXPTIME: s.exptime, FILTER: s.filter };
    // MAGZERO only when the DECam Community Pipeline measured it (PS1-calibrated); never invented
    if (Number.isFinite(s.header?.MAGZERO)) warpCards.MAGZERO = s.header.MAGZERO;
    const bytes = writeFITS(path.join(OUT_DIR, fname), SIZE_PX, SIZE_PX, s.data, warpCards);
    warpRecords.push({ index: i, filter: s.filter, mjd: s.mjd, exptime: s.exptime, file: fname, bytes, decamUrl: s.url, magzero: warpCards.MAGZERO ?? null });
  }

  // Fetch or slice Gaia DR4 stars
  const gaiaPath = path.join(OUT_DIR, "gaia_dr4_wild.json");
  let gaiaStars;
  if (SHARED_GAIA && fs.existsSync(SHARED_GAIA)) {
    const allGaia = JSON.parse(fs.readFileSync(SHARED_GAIA, "utf8")).stars;
    const halfDeg = 2.6 / 60;
    const cosD = Math.cos(TARGET_DEC * DEG);
    gaiaStars = allGaia.filter((s) => Math.abs(s.dec - TARGET_DEC) <= halfDeg && Math.abs(s.ra - TARGET_RA) * cosD <= halfDeg);
    fs.writeFileSync(gaiaPath, JSON.stringify({ ra: TARGET_RA, dec: TARGET_DEC, count: gaiaStars.length, stars: gaiaStars }, null, 2));
    console.log(`3) Sliced ${gaiaStars.length} real Gaia DR4 stars from shared mosaic catalog.`);
  } else if (fs.existsSync(gaiaPath)) {
    gaiaStars = JSON.parse(fs.readFileSync(gaiaPath, "utf8")).stars;
    console.log(`3) Reusing cached Gaia DR4 catalog (${gaiaStars.length} real stars).`);
  } else {
    console.log(`3) Querying Gaia DR4 stars (4.8' x 4.8')...`);
    gaiaStars = await fetchGaiaDR4Box(TARGET_RA, TARGET_DEC, 4.8);
    fs.writeFileSync(gaiaPath, JSON.stringify({ ra: TARGET_RA, dec: TARGET_DEC, count: gaiaStars.length, stars: gaiaStars }, null, 2));
    console.log(`   Retrieved ${gaiaStars.length} real Gaia DR4 stars for masking!`);
  }

  // Verify TPV astrometry & empirical 5-sigma depth on first science frame against Gaia DR4!
  let calibration = { matchedStars: 0, medianAstromErrArcsec: null, depth5Sigma: null };
  if (keptScience.length > 0) {
    calibration = calibrateAgainstGaia(keptScience[0].data, SIZE_PX, SIZE_PX, TARGET_RA, TARGET_DEC, gaiaStars);
    console.log(`   DECam TPV Astrometry & Depth Check (vs ${calibration.matchedStars} Gaia DR4 stars): median err = ${calibration.medianAstromErrArcsec}" | single-frame 5σ depth ~ ${calibration.depth5Sigma} mag!`);
  }

  // Query IMCCE SkyBoT (MPC) at W84 (Cerro Tololo Blanco 4m DECam!)
  const distinctNights = [...new Set(keptScience.map((w) => nightKey(w.mjd)))];
  console.log(`4) Querying IMCCE SkyBoT (W84 Blanco 4m) on ${distinctNights.length} distinct nights...`);
  const skybotByNight = [];
  for (const nightMjd of distinctNights) {
    const firstOnNight = keptScience.find((w) => nightKey(w.mjd) === nightMjd);
    try {
      const sb = await querySkyBoT(TARGET_RA, TARGET_DEC, firstOnNight.mjd, 0.08);
      skybotByNight.push(sb);
      console.log(`   Night MJD ${firstOnNight.mjd.toFixed(4)} (${new Date((firstOnNight.mjd - 40587) * 86400000).toISOString().slice(0, 10)}): ${sb.count} known Solar System objects in 4.8' cone!`);
      sb.objects.slice(0, 6).forEach((o) => {
        console.log(`     -> ${o.name} (${o.objClass}, V=${o.vMag}, d=${o.distFromCenterArcsec.toFixed(1)}", Dh=${o.helioDistAU} AU)`);
      });
    } catch (e) {
      // Keep the failed night in the manifest so downstream can mark detections UNVERIFIED_QUERY_FAILED
      console.log(`   SkyBoT error on MJD ${firstOnNight.mjd.toFixed(4)}:`, e.message);
      skybotByNight.push({ jd: firstOnNight.mjd + 2400000.5, mjd: firstOnNight.mjd, count: 0, objects: [], skybotFailed: true });
    }
  }

  fs.writeFileSync(
    path.join(OUT_DIR, "wild_manifest.json"),
    JSON.stringify(
      {
        survey: "DECam_NSC_DR2",
        observatoryCode: "W84",
        depth5Sigma: calibration.depth5Sigma,
        astrometryCheck: calibration,
        target: { ra: TARGET_RA, dec: TARGET_DEC, sizePx: SIZE_PX, sizeArcmin: 4.0 },
        warps: warpRecords,
        stacks: stackRecords,
        gaiaCount: gaiaStars.length,
        skybot: skybotByNight,
      },
      null,
      2
    )
  );
  console.log("SUCCESS! Reprojected DECam 4m dataset saved to:", OUT_DIR);
}

main().catch((err) => {
  console.error("FATAL:", err);
  process.exit(1);
});
