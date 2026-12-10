// Wild Blind Multi-Range Sky Scanner (v2 — Outer Solar System Default, D >= 30 AU)
// Runs PSF-matched 3D parallax orbit shift-and-stack on real Pan-STARRS1 r/i warps
// masked with real Gaia DR4 stars (adaptive bright-star halos + 45-deg diffraction-spike masks):
//   Scan A (optional, --include-asteroids): Fast movers — Main Belt Asteroids / Trojans / NEAs
//   Scan B (2-day pair, >=2 nights): Kuiper Belt Objects (30-120 AU)
//   Scan C (multi-night, >=2-3 nights): Extreme TNOs / Dwarf Planets / Planet Nine (130-900 AU)
// Pass --self-test to inject synthetic 48 AU KBO + 480 AU Planet Nine on real open-sky pixels.

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
function parseArgs() {
  const args = { flags: new Set() };
  for (const a of process.argv.slice(2)) {
    if (a === "--include-asteroids") args.flags.add("includeAsteroids");
    else if (a === "--self-test") args.flags.add("selfTest");
    else if (a === "--null-test") args.flags.add("nullTest");
    else if (a === "--no-static-veto") args.flags.add("noStaticVeto");
    else {
      const m = a.match(/^--([^=]+)=(.*)$/);
      if (m) args[m[1]] = m[2];
    }
  }
  return args;
}
const CLI = parseArgs();
const DATA_DIR = CLI.dir ? path.resolve(CLI.dir) : path.join(__dirname, "data_wild");
const OUT_DIR = CLI.out ? path.resolve(CLI.out) : (process.env.PLANET9_OUT_DIR || path.join(__dirname, "results"));
const OUT_FILE = CLI.outfile || null;
const INCLUDE_ASTEROIDS = CLI.flags.has("includeAsteroids");
const SELF_TEST = CLI.flags.has("selfTest");
const NULL_TEST = CLI.flags.has("nullTest");
const NULL_SEED = CLI["null-seed"] !== undefined ? Number(CLI["null-seed"]) : 12345;
// Scan C compute budget (number of 3D trial orbits). Over budget -> nearest distances are dropped and coverage.complete=false.
// Coarse local maxima per trial orbit passed to full-resolution vetting.
const COARSE_MAX_PEAKS = CLI["coarse-max-peaks"] !== undefined ? Number(CLI["coarse-max-peaks"]) : 30;
// Default 25000: typical CFHT arc (4 d, 3 nights) needs ~4.6k (C) / ~19k (B); trials scale ~ arc^2, so longer arcs may still exceed it.
const MAX_TRIALS_C = CLI["max-trials-c"] !== undefined ? Number(CLI["max-trials-c"]) : 25000;
// Scan C per-night mean matched-filter gates (sigma) for nights 2 and 3 of a multi-frame night; defaults = production values.
const GATE_NIGHT2_C = CLI["gate-night2"] !== undefined ? Number(CLI["gate-night2"]) : 2.5;
const GATE_NIGHT3_C = CLI["gate-night3"] !== undefined ? Number(CLI["gate-night3"]) : 2.0;
// Scan C coarse-peak / leave-one-out thresholds (sigma); defaults = production values.
const COARSE_THRESH_C = CLI["coarse-thresh-c"] !== undefined ? Number(CLI["coarse-thresh-c"]) : 6.4;
const MIN_LOO_C = CLI["min-loo-c"] !== undefined ? Number(CLI["min-loo-c"]) : 6.8;
// Min fraction of frames with matched-filter value > 2 sigma on the track (vetFullRes gate, both scans); default = production.
const MIN_POS_FRAC = CLI["min-pos-frac"] !== undefined ? Number(CLI["min-pos-frac"]) : 0.7;
// Static-source veto (Scan B/C): a track passing closer than R(mag) to a catalogued static source (Gaia + PS1 DR2 stack,
// static_sources.json written by the hunter) on >= 1 night is residue of that source, not a mover. R is linear in mag:
// --static-r-faint (mag >= --static-mag-faint) .. --static-r-bright (mag <= --static-mag-bright). --no-static-veto disables.
const STATIC_VETO = { rFaint: 1.5, rBright: 3.0, magFaint: 22, magBright: 18 };
for (const [k, o] of [["static-r-faint", "rFaint"], ["static-r-bright", "rBright"], ["static-mag-faint", "magFaint"], ["static-mag-bright", "magBright"]]) {
  if (CLI[k] !== undefined) STATIC_VETO[o] = Number(CLI[k]);
}
const NO_STATIC_VETO = CLI.flags.has("noStaticVeto");
const MAX_TRIALS_B = CLI["max-trials-b"] !== undefined ? Number(CLI["max-trials-b"]) : 25000;

const DEG = Math.PI / 180;
const RAD_TO_ARCSEC = 206264.80624709636;
const AU_PER_YR_SQ_GM = 4 * Math.PI * Math.PI;
const DAYS_PER_YR = 365.25;

// ======================== FITS & WCS ========================
export function parseFITSBuffer(buf) {
  const header = {};
  let offset = 0, foundEnd = false;
  while (offset < buf.length && !foundEnd) {
    for (let i = 0; i < 36; i++) {
      const card = buf.toString("ascii", offset + i * 80, offset + (i + 1) * 80);
      const key = card.slice(0, 8).trim();
      if (key === "END") { foundEnd = true; break; }
      if (card[8] === "=" && card[9] === " ") {
        const raw = card.slice(10);
        const q = raw.match(/^\s*'((?:[^']|'')*)'/); // quoted string: '/' inside quotes is NOT a comment
        if (q) { header[key] = q[1].replace(/''/g, "'").trim(); continue; }
        const valStr = raw.split("/")[0].trim();
        if (valStr === "T" || valStr === "F") header[key] = valStr === "T";
        else { const n = Number(valStr); header[key] = Number.isNaN(n) ? valStr : n; }
      }
    }
    offset += 2880;
  }
  const nx = header.NAXIS1, ny = header.NAXIS2 || 1;
  const n = nx * ny;
  const data = new Float32Array(n);
  const bitpix = header.BITPIX;
  const read = {
    8: (i) => buf.readUInt8(offset + i),
    16: (i) => buf.readInt16BE(offset + i * 2),
    32: (i) => buf.readInt32BE(offset + i * 4),
    [-32]: (i) => buf.readFloatBE(offset + i * 4),
    [-64]: (i) => buf.readDoubleBE(offset + i * 8),
  }[bitpix];
  if (!read) throw new Error(`Unsupported FITS BITPIX=${bitpix}`);
  const bzero = header.BZERO ?? 0, bscale = header.BSCALE ?? 1;
  const blank = bitpix > 0 && Number.isFinite(header.BLANK) ? header.BLANK : null;
  // PS1 asinh-compressed images: flux = BOFFSET + BSOFTEN * 2 * sinh(phys * ln(10) / 2.5)
  const asinh = Number.isFinite(header.BSOFTEN) && Number.isFinite(header.BOFFSET);
  const k = Math.LN10 / 2.5;
  for (let i = 0; i < n; i++) {
    const r = read(i);
    if (blank !== null && r === blank) { data[i] = NaN; continue; }
    const phys = bzero + bscale * r;
    data[i] = asinh ? header.BOFFSET + header.BSOFTEN * 2 * Math.sinh(phys * k) : phys;
  }
  return { header, nx, ny, data };
}

export function readFITS(filePath) {
  return parseFITSBuffer(fs.readFileSync(filePath));
}

// Linear WCS matrix [cd11, cd12, cd21, cd22] (deg/px) from CDi_j, or CDELTi * PCi_j (new or legacy PC00i00j keywords).
function wcsCD(h) {
  if (["CD1_1", "CD1_2", "CD2_1", "CD2_2"].some((k) => Number.isFinite(h[k]))) {
    return [h.CD1_1 ?? 0, h.CD1_2 ?? 0, h.CD2_1 ?? 0, h.CD2_2 ?? 0];
  }
  const c1 = h.CDELT1, c2 = h.CDELT2;
  if (!Number.isFinite(c1) || !Number.isFinite(c2) || c1 === 0 || c2 === 0) {
    throw new Error("WCS: header has no CDi_j or CDELTi pixel-scale keywords");
  }
  const pc = (i, j, def) => h[`PC${i}_${j}`] ?? h[`PC00${i}00${j}`] ?? def;
  // ponytail: legacy default kept — positive CDELT1 without PC1_1 is treated as East-left (pc11 = -1), as before.
  return [c1 * pc(1, 1, c1 < 0 ? 1 : -1), c1 * pc(1, 2, 0), c2 * pc(2, 1, 0), c2 * pc(2, 2, 1)];
}

export function wcsSkyToPixel(header, raDeg, decDeg) {
  const ra0 = header.CRVAL1 * DEG, dec0 = header.CRVAL2 * DEG;
  const ra = raDeg * DEG, dec = decDeg * DEG;
  const dRa = ra - ra0;
  const denom = Math.sin(dec0) * Math.sin(dec) + Math.cos(dec0) * Math.cos(dec) * Math.cos(dRa);
  const xi = ((Math.cos(dec) * Math.sin(dRa)) / denom) / DEG;
  const eta = ((Math.cos(dec0) * Math.sin(dec) - Math.sin(dec0) * Math.cos(dec) * Math.cos(dRa)) / denom) / DEG;
  const [a, b, c, d] = wcsCD(header);
  const det = a * d - b * c;
  return {
    x: (header.CRPIX1 - 1) + (d * xi - b * eta) / det,
    y: (header.CRPIX2 - 1) + (a * eta - c * xi) / det,
  };
}

export function wcsPixelToSky(header, x, y) {
  const [a, b, c, d] = wcsCD(header);
  const px = x - (header.CRPIX1 - 1), py = y - (header.CRPIX2 - 1);
  const xi = (a * px + b * py) * DEG;
  const eta = (c * px + d * py) * DEG;
  const ra0 = header.CRVAL1 * DEG, dec0 = header.CRVAL2 * DEG;
  const denom = Math.cos(dec0) - eta * Math.sin(dec0);
  let ra = ((ra0 + Math.atan2(xi, denom)) / DEG % 360 + 360) % 360;
  const dec = Math.atan2(Math.sin(dec0) + eta * Math.cos(dec0), Math.hypot(xi, denom)) / DEG;
  return { ra, dec };
}

// Fast sampled robust MAD stats (samples every stride-th pixel for 960x960 speed!)
function robustStatsFast(arr, stride = 7) {
  const vals = [];
  let validCnt = 0;
  for (let i = 0; i < arr.length; i += stride) {
    const v = arr[i];
    if (Number.isFinite(v)) { vals.push(v); validCnt++; }
  }
  const totalSampled = Math.ceil(arr.length / stride);
  if (vals.length < 20) return { median: 0, sigma: 1, validFrac: validCnt / totalSampled };
  vals.sort((a, b) => a - b);
  const med = vals[Math.floor(vals.length / 2)];
  const dev = vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b);
  return { median: med, sigma: Math.max(1e-9, 1.4826 * dev[Math.floor(dev.length / 2)]), validFrac: validCnt / totalSampled };
}

function sampleBilinear(img, nx, ny, x, y) {
  const x0 = Math.floor(x), y0 = Math.floor(y);
  if (x0 < 0 || y0 < 0 || x0 + 1 >= nx || y0 + 1 >= ny) return NaN;
  const fx = x - x0, fy = y - y0;
  const a = img[y0 * nx + x0], b = img[y0 * nx + x0 + 1];
  const c = img[(y0 + 1) * nx + x0], d = img[(y0 + 1) * nx + x0 + 1];
  if (!Number.isFinite(a) || !Number.isFinite(b) || !Number.isFinite(c) || !Number.isFinite(d)) return NaN;
  return (1 - fy) * ((1 - fx) * a + fx * b) + fy * ((1 - fx) * c + fx * d);
}

// ======================== 3D EARTH EPHEMERIS ========================
// Heliocentric Earth position in ICRS/J2000 equatorial axes (AU): low-precision Sun longitude of date,
// precessed back to J2000 (-1.3969713 deg/century) and rotated with the fixed J2000 obliquity.
export function earthHeliocentricEQ(mjd) {
  const d = (mjd + 2400000.5) - 2451545.0;
  const g = (357.5291092 + 0.98560028 * d) * DEG;
  const q = (280.459 + 0.98564736 * d) * DEG;
  const Lsun = q + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g) - 1.3969713 * (d / 36525)) * DEG;
  const R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const eps = 23.4392911 * DEG;
  return [-R * Math.cos(Lsun), -R * Math.cos(eps) * Math.sin(Lsun), -R * Math.sin(eps) * Math.sin(Lsun)];
}

function skyBasis(raDeg, decDeg) {
  const a = raDeg * DEG, d = decDeg * DEG;
  return {
    u: [Math.cos(d) * Math.cos(a), Math.cos(d) * Math.sin(a), Math.sin(d)],
    eEast: [-Math.sin(a), Math.cos(a), 0],
    eNorth: [-Math.sin(d) * Math.cos(a), -Math.sin(d) * Math.sin(a), Math.cos(d)],
  };
}

export function predictSkyPosition(ra0, dec0, mjd0, D0, vEastAuYr, vNorthAuYr, mjd) {
  const dtYr = (mjd - mjd0) / DAYS_PER_YR;
  const E0 = earthHeliocentricEQ(mjd0);
  const Et = earthHeliocentricEQ(mjd);
  const { u, eEast, eNorth } = skyBasis(ra0, dec0);
  const r0 = [E0[0] + D0 * u[0], E0[1] + D0 * u[1], E0[2] + D0 * u[2]];
  const r0Mag = Math.hypot(r0[0], r0[1], r0[2]);
  const grav = -0.5 * (AU_PER_YR_SQ_GM / (r0Mag * r0Mag * r0Mag)) * dtYr * dtYr;
  const rt = [
    r0[0] + (vEastAuYr * eEast[0] + vNorthAuYr * eNorth[0]) * dtYr + grav * r0[0],
    r0[1] + (vEastAuYr * eEast[1] + vNorthAuYr * eNorth[1]) * dtYr + grav * r0[1],
    r0[2] + (vEastAuYr * eEast[2] + vNorthAuYr * eNorth[2]) * dtYr + grav * r0[2],
  ];
  const dx = rt[0] - Et[0], dy = rt[1] - Et[1], dz = rt[2] - Et[2];
  const dist = Math.hypot(dx, dy, dz);
  return {
    ra: ((Math.atan2(dy, dx) / DEG) % 360 + 360) % 360,
    dec: Math.asin(Math.max(-1, Math.min(1, dz / dist))) / DEG,
  };
}

// ======================== IMAGE CLEANING + GAIA DR4 MASKING + SEPARABLE PSF MATCHED FILTER ========================
function buildCleanFrame(warpFits, stackFits, gaiaStars) {
  const { nx, ny, data: w, header } = warpFits;
  const sw = robustStatsFast(w);
  if (sw.validFrac < 0.25) return { validFrac: sw.validFrac, header, nx, ny, skipped: true, skipReason: `chip gap (valid=${(sw.validFrac * 100).toFixed(0)}%)` };

  const s = stackFits.data;
  const ss = robustStatsFast(s);

  // Fit linear flux scaling alpha from unsaturated bright stationary stars in stack
  let alpha;
  const ratios = [];
  for (let i = 0; i < nx * ny; i += 3) {
    if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) continue;
    const sv = s[i] - ss.median, wv = w[i] - sw.median;
    if (sv > 12 * ss.sigma && sv < 40000 && wv > 5 * sw.sigma) ratios.push(wv / sv);
  }
  if (ratios.length >= 25) {
    ratios.sort((a, b) => a - b);
    alpha = ratios[Math.floor(ratios.length / 2)];
  } else if (Number.isFinite(header.MAGZERO) && Number.isFinite(stackFits.header.MAGZERO)) {
    // Fallback: both images carry an AB zeropoint of their pixel units -> exact unit conversion.
    alpha = 10 ** (0.4 * (header.MAGZERO - stackFits.header.MAGZERO));
  } else {
    // No EXPTIME fallback: template units may differ (e.g. nanomaggies), so an EXPTIME ratio is meaningless.
    return { validFrac: sw.validFrac, header, nx, ny, skipped: true, skipReason: `only ${ratios.length} star flux ratios (<25) and no MAGZERO on both warp and stack` };
  }

  const diff = new Float32Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) {
    if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) { diff[i] = NaN; continue; }
    const sv = s[i] - ss.median;
    // Mask saturated bright cores (>80 sigma in stack) AND negative stack ringing holes (<-6 sigma)
    if (sv > 80 * ss.sigma || sv < -6 * ss.sigma) { diff[i] = NaN; continue; }
    diff[i] = (w[i] - sw.median) - alpha * sv;
  }

  // Dilate raw warp NaN chip-gap boundaries by 5 pixels (kills CCD edge glow)
  const rawNan = new Uint8Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) if (!Number.isFinite(w[i])) rawNan[i] = 1;
  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      if (!rawNan[y * nx + x]) continue;
      // Only dilate boundary pixels (next to a finite pixel) for speed!
      const isEdge =
        (x > 0 && !rawNan[y * nx + x - 1]) ||
        (x + 1 < nx && !rawNan[y * nx + x + 1]) ||
        (y > 0 && !rawNan[(y - 1) * nx + x]) ||
        (y + 1 < ny && !rawNan[(y + 1) * nx + x]);
      if (!isEdge) continue;
      for (let dy = -5; dy <= 5; dy++) {
        const yy = y + dy;
        if (yy < 0 || yy >= ny) continue;
        for (let dx = -5; dx <= 5; dx++) {
          const xx = x + dx;
          if (xx >= 0 && xx < nx) diff[yy * nx + xx] = NaN;
        }
      }
    }
  }

  // Mask all Gaia DR4 stars propagated to observation epoch with realistic bright-star halo + 45-deg diffraction-spike masks!
  const mjd = header["MJD-OBS"];
  const dtGaiaYr = 1858.8795 + mjd / 365.25 - 2017.5;
  // Seeing-adaptive mask expansion for poor-seeing frames (protects against PSF wing leakage; normal/PS1 frames unchanged)
  const seeingPadPx = Number.isFinite(header.FWHM) && header.FWHM > 4.2
    ? Math.min(8, (header.FWHM - 4.0) * 1.5)
    : 0;
  let maskedStars = 0;
  let spikeStarsMasked = 0;
  for (const st of gaiaStars) {
    const g = st.phot_g_mean_mag ?? 21.0;
    if (g > 21.0) continue;
    const cosDec = Math.cos(st.dec * DEG);
    const raE = st.ra + ((st.pmra || 0) * dtGaiaYr) / (3600000 * cosDec);
    const decE = st.dec + ((st.pmdec || 0) * dtGaiaYr) / 3600000;
    const px = wcsSkyToPixel(header, raE, decE);
    if (px.x < -240 || px.x > nx + 240 || px.y < -240 || px.y > ny + 240) continue;
    let radPx = 4.5;
    if (g < 9.5) radPx = 115;       // 29" halo for blazing <9.5 mag stars
    else if (g < 10.5) radPx = 95;  // 24" halo
    else if (g < 11.5) radPx = 88;  // 22" halo
    else if (g < 12.5) radPx = 60;  // 15" halo
    else if (g < 14.0) radPx = 36;  // 9" halo
    else if (g < 15.5) radPx = 22;  // 5.5" halo
    else if (g < 17.5) radPx = 12;  // 3"
    else if (g < 19.5) radPx = 7.5; // 1.9"
    if (seeingPadPx > 0 && g < 20.5) radPx += seeingPadPx;
    maskedStars++;
    const rC = Math.ceil(radPx), r2 = radPx * radPx;
    for (let y = Math.max(0, Math.floor(px.y) - rC); y <= Math.min(ny - 1, Math.ceil(px.y) + rC); y++) {
      for (let x = Math.max(0, Math.floor(px.x) - rC); x <= Math.min(nx - 1, Math.ceil(px.x) + rC); x++) {
        if ((x - px.x) ** 2 + (y - px.y) ** 2 <= r2) diff[y * nx + x] = NaN;
      }
    }
    // Mask 45-degree diagonal diffraction spikes for rare very bright stars (G < 10.5) — zero effect on background grain!
    if (g < 10.5) {
      spikeStarsMasked++;
      const spikeLen = g < 9.5 ? 230 : 160; // up to ~57" along diagonals
      const halfW = g < 9.5 ? 13 : 10;      // ~2.5-3.2" half-width across spike
      for (let y = Math.max(0, Math.floor(px.y - spikeLen)); y <= Math.min(ny - 1, Math.ceil(px.y + spikeLen)); y++) {
        const dy = y - px.y;
        // Two diagonals: x = px.x + dy and x = px.x - dy
        for (const cx of [px.x + dy, px.x - dy]) {
          const x0 = Math.max(0, Math.floor(cx - halfW));
          const x1 = Math.min(nx - 1, Math.ceil(cx + halfW));
          for (let x = x0; x <= x1; x++) diff[y * nx + x] = NaN;
        }
      }
    }
  }

  // Also mask bright static stack wings/diffraction halos (>10 sigma in stack dilated 5 px — catches off-edge & uncataloged stars!)
  for (let y = 5; y < ny - 5; y++) {
    for (let x = 5; x < nx - 5; x++) {
      const sv = s[y * nx + x] - ss.median;
      if (sv > 10 * ss.sigma && Number.isFinite(diff[y * nx + x])) {
        for (let dy = -5; dy <= 5; dy++) {
          for (let dx = -5; dx <= 5; dx++) {
            if (dx * dx + dy * dy <= 25) diff[(y + dy) * nx + (x + dx)] = NaN;
          }
        }
      }
    }
  }

  // Sharp cosmic-ray cleaner (single-pixel / 2-pixel spikes > 7 sigma whose r=2..3 ring is quiet)
  const sdPre = robustStatsFast(diff);
  // r=2 ring/peak of a real Gaussian PSF is exp(-2/sp^2): 0.58 for PS1 (FWHM~4.5 px) but only 0.17-0.29 for CFHT
  // (FWHM 2.5-3 px), so the fixed 0.16 median cut masked bright CFHT point sources as cosmic rays. Narrow PSFs: cut at
  // 40% of the PSF ratio on the ring's 75th percentile (robust to sub-pixel centring); PS1-like PSFs unchanged.
  const crRingCut = Number.isFinite(header.FWHM) && header.FWHM > 0
    ? Math.min(0.16, 0.4 * Math.exp(-2 / (header.FWHM / 2.3548) ** 2)) : 0.16;
  const crRingQ = crRingCut < 0.16 ? 0.75 : 0.5;
  let crCount = 0;
  const crHits = [];
  for (let y = 2; y < ny - 2; y++) {
    for (let x = 2; x < nx - 2; x++) {
      const v = diff[y * nx + x];
      if (!Number.isFinite(v)) continue;
      if (Math.abs(v - sdPre.median) < 7.5 * sdPre.sigma) continue;
      // Check 8 pixels on r=2 ring
      const ring = [
        diff[(y - 2) * nx + x], diff[(y + 2) * nx + x], diff[y * nx + x - 2], diff[y * nx + x + 2],
        diff[(y - 2) * nx + x - 2], diff[(y - 2) * nx + x + 2], diff[(y + 2) * nx + x - 2], diff[(y + 2) * nx + x + 2],
      ].filter((u) => Number.isFinite(u));
      if (ring.length >= 4) {
        ring.sort((a, b) => a - b);
        const rMed = ring[Math.floor(ring.length * crRingQ)];
        if ((rMed - sdPre.median) < crRingCut * (v - sdPre.median)) {
          crHits.push([x, y]);
        }
      }
    }
  }
  for (const [cx, cy] of crHits) {
    crCount++;
    for (let dy = -2; dy <= 2; dy++) {
      for (let dx = -2; dx <= 2; dx++) {
        const yy = cy + dy, xx = cx + dx;
        if (yy >= 0 && yy < ny && xx >= 0 && xx < nx) diff[yy * nx + xx] = NaN;
      }
    }
  }

  const sd = robustStatsFast(diff);
  const zImg = new Float32Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) {
    zImg[i] = Number.isFinite(diff[i]) ? (diff[i] - sd.median) / sd.sigma : NaN;
  }

  // Fast separable 2D Gaussian matched filter (sigma = 1.9 px -> 1D horizontal then 1D vertical!)
  const mf = separableMatchedFilter(zImg, nx, ny, 1.9);
  // Matched-filter peak (sigma units) per unit flux of a Gaussian PSF (FWHM header, px) in MAGZERO units:
  // sum(PSF*k)/sqrt(sum k^2) = F * sk^2 / ((sp^2 + sk^2) * sqrt(pi) * sk), then / pixel sigma / MF MAD renormalization.
  // ponytail: Gaussian PSF, 1.9 px kernel fixed (mismatch loss is inside this factor, so magnitudes stay unbiased).
  const sp = header.FWHM / 2.3548, sk = 1.9;
  const mfPerFlux = Number.isFinite(header.MAGZERO) && Number.isFinite(header.FWHM) && header.FWHM > 0
    ? (sk * sk) / ((sp * sp + sk * sk) * Math.sqrt(Math.PI) * sk) / sd.sigma / mf.normSigma
    : null;
  // 2x downsampled map (480x480, 0.5"/px) using local 2x2 max for fast lossless coarse blind search
  const hx = nx >> 1, hy = ny >> 1;
  const mfHalf = new Float32Array(hx * hy);
  for (let y = 0; y < hy; y++) {
    for (let x = 0; x < hx; x++) {
      const v0 = mf[(2 * y) * nx + (2 * x)];
      const v1 = mf[(2 * y) * nx + (2 * x + 1)];
      const v2 = mf[(2 * y + 1) * nx + (2 * x)];
      const v3 = mf[(2 * y + 1) * nx + (2 * x + 1)];
      let best = -Infinity, ok = false;
      for (const v of [v0, v1, v2, v3]) if (Number.isFinite(v)) { ok = true; if (v > best) best = v; }
      mfHalf[y * hx + x] = ok ? best : NaN;
    }
  }

  return { header, nx, ny, hx, hy, mjd, validFrac: sd.validFrac, sigma: sd.sigma, mfPerFlux, maskedStars, seeingPadPx, crCount, mf, mfHalf, rawNan, skipped: false };
}

// Measure exact CCD NaN-mask dither shift (dx, dy) between two exposures on the same night (for optical-ghost rejection!)
function measureNanDither(nanA, nanB, nx, ny) {
  let best = -1, bx = 0, by = 0;
  for (let dy = -20; dy <= 20; dy += 1) {
    for (let dx = -20; dx <= 20; dx += 1) {
      let m = 0;
      for (let y = 30; y < ny - 30; y += 8) {
        const y2 = y + dy;
        for (let x = 30; x < nx - 30; x += 8) {
          if (nanA[y * nx + x] && nanB[y2 * nx + (x + dx)]) m++;
        }
      }
      if (m > best) { best = m; bx = dx; by = dy; }
    }
  }
  return { dx: bx, dy: by, matches: best };
}

// Check if a single-night candidate's shift vector matches an anti-parallel optical ghost reflection (~ -0.3x to -1.2x CCD dither!)
function isOpticalGhost(shifts, ditherEnd) {
  if (!ditherEnd || ditherEnd.matches < 25) return false;
  const dMag = Math.hypot(ditherEnd.dx, ditherEnd.dy);
  if (dMag < 2.5) return false;
  const last = shifts[shifts.length - 1];
  const sMag = Math.hypot(last.dx, last.dy);
  if (sMag < 1.5) return false;
  const cosAng = (last.dx * ditherEnd.dx + last.dy * ditherEnd.dy) / (sMag * dMag);
  const ratio = sMag / dMag;
  // Optical ghosts reflect opposite to telescope dither (cosAng < -0.75) at ~0.3x..1.25x magnitude!
  return cosAng < -0.75 && ratio >= 0.25 && ratio <= 1.25;
}

function separableMatchedFilter(zImg, nx, ny, sigma = 1.9) {
  const rad = 6;
  const k = new Float32Array(2 * rad + 1);
  let k2 = 0;
  for (let i = -rad; i <= rad; i++) {
    k[i + rad] = Math.exp(-0.5 * (i * i) / (sigma * sigma));
    k2 += k[i + rad] * k[i + rad];
  }
  const tmpVal = new Float32Array(nx * ny);
  const tmpW = new Float32Array(nx * ny);
  for (let y = 0; y < ny; y++) {
    const row = y * nx;
    for (let x = 0; x < nx; x++) {
      let acc = 0, w = 0;
      for (let dx = -rad; dx <= rad; dx++) {
        const xx = x + dx;
        if (xx < 0 || xx >= nx) continue;
        const v = zImg[row + xx];
        if (!Number.isFinite(v)) continue;
        const kv = k[dx + rad];
        acc += v * kv;
        w += kv * kv;
      }
      tmpVal[row + x] = acc;
      tmpW[row + x] = w;
    }
  }
  const out = new Float32Array(nx * ny);
  const minW = 0.35 * k2 * k2;
  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      let acc = 0, w = 0;
      for (let dy = -rad; dy <= rad; dy++) {
        const yy = y + dy;
        if (yy < 0 || yy >= ny) continue;
        const kv = k[dy + rad];
        acc += tmpVal[yy * nx + x] * kv;
        w += tmpW[yy * nx + x] * kv * kv;
      }
      out[y * nx + x] = w > minW ? acc / Math.sqrt(w) : NaN;
    }
  }
  // Empirical MAD normalization
  const st = robustStatsFast(out, 11);
  for (let i = 0; i < nx * ny; i++) if (Number.isFinite(out[i])) out[i] = (out[i] - st.median) / st.sigma;
  out.normSigma = st.sigma; // needed to convert MF sigma back to flux (buildCleanFrame mfPerFlux)
  return out;
}

// Combined track SNR of per-frame matched-filter values: sum/sqrt(n) and leave-one-out (drop the brightest frame).
export function trackSnr(vals) {
  const n = vals.length;
  if (n === 0) return { snr: NaN, looSnr: NaN };
  const sum = vals.reduce((a, b) => a + b, 0);
  return { snr: sum / Math.sqrt(n), looSnr: n > 1 ? (sum - Math.max(...vals)) / Math.sqrt(n - 1) : NaN };
}

// ======================== STRICT 5-GATE VETTER ON FULL 960x960 NATIVE PIXELS ========================
function vetFullRes(frames, shifts, x0, y0, minLoo = 5.5, requireThreeNights = false) {
  const { nx, ny } = frames[0];
  const minReq = frames.length <= 3 ? frames.length : Math.max(3, Math.ceil(frames.length * 0.6));
  // First refine (x0, y0) within +-2 px on full native grid
  let bx = x0, by = y0, bestLoo = -Infinity;
  for (let dy = -2; dy <= 2; dy++) {
    for (let dx = -2; dx <= 2; dx++) {
      const tx = x0 + dx, ty = y0 + dy;
      let sum = 0, cnt = 0, maxV = -Infinity;
      for (let k = 0; k < frames.length; k++) {
        const v = sampleBilinear(frames[k].mf, nx, ny, tx + shifts[k].dx, ty + shifts[k].dy);
        if (Number.isFinite(v)) { sum += v; cnt++; if (v > maxV) maxV = v; }
      }
      if (cnt >= minReq) {
        const loo = (sum - maxV) / Math.sqrt(cnt - 1);
        if (loo > bestLoo) { bestLoo = loo; bx = tx; by = ty; }
      }
    }
  }

  const perFrame = [];
  for (let k = 0; k < frames.length; k++) {
    const v = sampleBilinear(frames[k].mf, nx, ny, bx + shifts[k].dx, by + shifts[k].dy);
    perFrame.push(Number.isFinite(v) ? Number(v.toFixed(2)) : null);
  }
  const valid = perFrame.filter((v) => v != null);
  if (valid.length < minReq) return { pass: false, reason: "too_few_epochs" };

  const { snr, looSnr } = trackSnr(valid);
  const minVal = Math.min(...valid);
  const posFrac = valid.filter((v) => v > 2.0).length / valid.length;
  // Multi-night requirement:
  // - Scan B (>=2 nights): >=2 nights with consistent flux (single-frame night needs >=3.5s; multi-frame night needs >=2.8s & >=45% of peak)
  // - Scan C (>=3 nights): MUST have >=3 distinct observing nights (eliminates under-constrained 2-night accidental linkages!)
  // Use UTC-17:17 (daytime in both Chile W84 & Hawaii F51!) so exposures straddling UTC midnight stay in 1 observing night!
  const obsNight = (mjd) => Math.floor(mjd - 0.72);
  const totalNights = new Set(frames.map((f) => obsNight(f.mjd))).size;
  const nightVals = new Map();
  for (let k = 0; k < frames.length; k++) {
    const n = obsNight(frames[k].mjd);
    if (perFrame[k] != null) {
      if (!nightVals.has(n)) nightVals.set(n, []);
      nightVals.get(n).push(perFrame[k]);
    }
  }
  const nightStats = [...nightVals.values()]
    .map((arr) => ({ mean: arr.reduce((a, b) => a + b, 0) / arr.length, count: arr.length }))
    .sort((a, b) => b.mean - a.mean);
  const nightMeans = nightStats.map((s) => s.mean);
  if (totalNights >= 2) {
    if (nightStats.length < 2) {
      return { pass: false, reason: "inconsistent_multi_night_flux", snr, looSnr, nightMeans };
    }
    const minSecondNight = nightStats[1].count === 1 ? 3.5 : (requireThreeNights ? GATE_NIGHT2_C : 2.8);
    if (nightStats[1].mean < minSecondNight || nightStats[1].mean < 0.45 * nightStats[0].mean) {
      return { pass: false, reason: "inconsistent_multi_night_flux", snr, looSnr, nightMeans };
    }
    if (requireThreeNights) {
      if (nightStats.length < 3) {
        return { pass: false, reason: "needs_three_distinct_nights", snr, looSnr, nightMeans };
      }
      const minThirdNight = nightStats[2].count === 1 ? 2.8 : GATE_NIGHT3_C;
      if (nightStats[2].mean < minThirdNight || nightStats[2].mean < 0.30 * nightStats[0].mean) {
        return { pass: false, reason: "weak_or_vanished_on_third_night", snr, looSnr, nightMeans };
      }
    } else if (nightStats.length >= 3 && nightStats[2].mean < 1.8) {
      return { pass: false, reason: "vanished_on_third_night", snr, looSnr, nightMeans };
    }
  }
  // For 3-frame bursts, require ALL 3 frames > 2.8 sigma so 2-frame coincidences & weak ghosts cannot pass!
  if (looSnr < minLoo || posFrac < MIN_POS_FRAC || (frames.length === 3 && minVal < 2.8)) {
    return { pass: false, reason: "inconsistent_epochs", snr, looSnr, posFrac };
  }

  // Gate 2: Must actually MOVE (>= 7 px = 1.75" total displacement across the burst!)
  const maxShiftPx = Math.max(...shifts.map((s) => Math.hypot(s.dx, s.dy)));
  if (maxShiftPx < 7.0) return { pass: false, reason: "stationary_source", maxShiftPx };

  // Gate 3: Self-vetting Sub-Pixel Centroid Lock (rejects trajectories latching onto off-center noise/edge blips!)
  const offsets = [];
  for (let k = 0; k < frames.length; k++) {
    if (perFrame[k] == null || perFrame[k] < 2.0) continue;
    const cx = bx + shifts[k].dx, cy = by + shifts[k].dy;
    let bestV = -Infinity, pdx = 0, pdy = 0;
    for (let dy = -3; dy <= 3; dy++) {
      for (let dx = -3; dx <= 3; dx++) {
        const v = sampleBilinear(frames[k].mf, nx, ny, cx + dx, cy + dy);
        if (Number.isFinite(v) && v > bestV) { bestV = v; pdx = dx; pdy = dy; }
      }
    }
    offsets.push(Math.hypot(pdx, pdy));
  }
  const rmsOffsetPx = offsets.length > 0 ? Math.sqrt(offsets.reduce((a, r) => a + r * r, 0) / offsets.length) : 99;
  const wellCenteredFrac = offsets.length > 0 ? offsets.filter((r) => r <= 1.8).length / offsets.length : 0;
  if (rmsOffsetPx > 1.65 || wellCenteredFrac < 0.65) {
    return { pass: false, reason: "centroid_jitter_off_track", snr, looSnr, rmsOffsetPx: Number(rmsOffsetPx.toFixed(2)) };
  }

  // Gate 3: Anti-dipole annulus (r = 3.5..7 px)
  let minAnn = Infinity;
  for (let dy = -7; dy <= 7; dy += 2) {
    for (let dx = -7; dx <= 7; dx += 2) {
      const r = Math.hypot(dx, dy);
      if (r < 3.5 || r > 7.2) continue;
      let aS = 0, aC = 0;
      for (let k = 0; k < frames.length; k++) {
        const v = sampleBilinear(frames[k].mf, nx, ny, bx + dx + shifts[k].dx, by + dy + shifts[k].dy);
        if (Number.isFinite(v)) { aS += v; aC++; }
      }
      if (aC >= 3) { const av = aS / Math.sqrt(aC); if (av < minAnn) minAnn = av; }
    }
  }
  if (minAnn < -4.0 && Math.abs(minAnn) / snr > 0.5) return { pass: false, reason: "dipole_artifact", snr, minAnn };

  // Gate 4: PSF ring sharpness (r = 2 px should be 25%..95% of peak)
  let rS = 0, rC = 0;
  for (const [dx, dy] of [[2, 0], [-2, 0], [0, 2], [0, -2]]) {
    let s2 = 0, c2 = 0;
    for (let k = 0; k < frames.length; k++) {
      const v = sampleBilinear(frames[k].mf, nx, ny, bx + dx + shifts[k].dx, by + dy + shifts[k].dy);
      if (Number.isFinite(v)) { s2 += v; c2++; }
    }
    if (c2 >= 3) { rS += s2 / Math.sqrt(c2); rC++; }
  }
  const ringRatio = rC > 0 ? (rS / rC) / snr : 0;
  if (ringRatio < 0.25 || ringRatio > 0.96) return { pass: false, reason: "bad_psf_shape", ringRatio };

  // Gate 5 (v3): Universal 1D Streak / Diffraction-Spike & Elongation Gate (rotation-invariant across ALL camera rotator PAs!)
  // Builds a 17x17 stacked patch around (bx, by) and checks:
  //   (a) Directional outer ridges at r = +-6, +-8 px across 12 angles (0..165 deg) -> kills diffraction spikes at ANY angle!
  //   (b) 2D second-central-moment axis ratio (a/b = sqrt(lambda1/lambda2)) inside r <= 7 px -> kills linear trails/streaks!
  const pRad = 8, pSz = 2 * pRad + 1;
  const patch = new Float32Array(pSz * pSz);
  for (let dy = -pRad; dy <= pRad; dy++) {
    for (let dx = -pRad; dx <= pRad; dx++) {
      let sP = 0, cP = 0;
      for (let k = 0; k < frames.length; k++) {
        const v = sampleBilinear(frames[k].mf, nx, ny, bx + dx + shifts[k].dx, by + dy + shifts[k].dy);
        if (Number.isFinite(v)) { sP += v; cP++; }
      }
      patch[(dy + pRad) * pSz + (dx + pRad)] = cP >= 2 ? sP / Math.sqrt(cP) : NaN;
    }
  }
  const samplePatch = (dx, dy) => {
    const ix = Math.round(dx) + pRad, iy = Math.round(dy) + pRad;
    if (ix < 0 || ix >= pSz || iy < 0 || iy >= pSz) return NaN;
    return patch[iy * pSz + ix];
  };
  let maxSymRidge = 0, maxRidgeContrast = 0;
  for (let aIdx = 0; aIdx < 12; aIdx++) {
    const th = (aIdx * Math.PI) / 12;
    const ct = Math.cos(th), st = Math.sin(th);
    const pVals = [6, 8].map((r) => samplePatch(r * ct, r * st)).filter(Number.isFinite);
    const nVals = [-6, -8].map((r) => samplePatch(r * ct, r * st)).filter(Number.isFinite);
    const perpVals = [-8, -6, 6, 8].map((r) => samplePatch(-r * st, r * ct)).filter(Number.isFinite);
    const posMean = pVals.length > 0 ? pVals.reduce((a, b) => a + b, 0) / pVals.length : 0;
    const negMean = nVals.length > 0 ? nVals.reduce((a, b) => a + b, 0) / nVals.length : 0;
    const perpMean = perpVals.length > 0 ? perpVals.reduce((a, b) => a + b, 0) / perpVals.length : 0;
    const symRidge = Math.min(posMean, negMean) / snr;
    if (symRidge > maxSymRidge) maxSymRidge = symRidge;
    const asymRidge = Math.max(posMean, negMean) / snr;
    const contrast = ((posMean + negMean) * 0.5 - perpMean) / snr;
    if (asymRidge > 0.42 && contrast > maxRidgeContrast) maxRidgeContrast = contrast;
  }
  if (maxSymRidge > 0.25 || maxRidgeContrast > 0.28) {
    return { pass: false, reason: "diffraction_spike_streak", snr, looSnr, maxSymRidge: Number(maxSymRidge.toFixed(2)), maxRidgeContrast: Number(maxRidgeContrast.toFixed(2)) };
  }

  // 2D second moments on positive core/wing pixels (r <= 7 px, v > max(1.8, 0.22 * snr))
  let wSum = 0, mx = 0, my = 0;
  const threshM = Math.max(1.8, 0.22 * snr);
  for (let dy = -7; dy <= 7; dy++) {
    for (let dx = -7; dx <= 7; dx++) {
      if (dx * dx + dy * dy > 49) continue;
      const v = patch[(dy + pRad) * pSz + (dx + pRad)];
      if (Number.isFinite(v) && v > threshM) { wSum += v; mx += v * dx; my += v * dy; }
    }
  }
  let axisRatio = 1.0;
  if (wSum > 0) {
    mx /= wSum; my /= wSum;
    let ixx = 0, iyy = 0, ixy = 0;
    for (let dy = -7; dy <= 7; dy++) {
      for (let dx = -7; dx <= 7; dx++) {
        if (dx * dx + dy * dy > 49) continue;
        const v = patch[(dy + pRad) * pSz + (dx + pRad)];
        if (Number.isFinite(v) && v > threshM) {
          ixx += v * (dx - mx) * (dx - mx);
          iyy += v * (dy - my) * (dy - my);
          ixy += v * (dx - mx) * (dy - my);
        }
      }
    }
    ixx /= wSum; iyy /= wSum; ixy /= wSum;
    const tr = ixx + iyy;
    const disc = Math.sqrt(Math.max(0, (ixx - iyy) * (ixx - iyy) + 4 * ixy * ixy));
    const l1 = Math.max(0.25, 0.5 * (tr + disc));
    const l2 = Math.max(0.25, 0.5 * (tr - disc));
    axisRatio = Math.sqrt(l1 / l2);
  }
  if (axisRatio > 2.4) {
    return { pass: false, reason: "elongated_streak", snr, looSnr, axisRatio: Number(axisRatio.toFixed(2)) };
  }

  // Estimate approximate magnitude calibrated from survey single-exposure 5-sigma depth (PS1 ~ 21.1, DECam ~ 23.0-23.5)
  const medSingle = [...valid].sort((a, b) => a - b)[Math.floor(valid.length / 2)];
  // Unmeasured depth -> no magnitude (never invent a default depth).
  const depth5 = frames[0].depth5Sigma;
  // Preferred: per-frame flux = MF peak / mfPerFlux in MAGZERO units, magnitude of the median flux.
  // Fallback (no MAGZERO/FWHM): single-exposure 5-sigma depth scaling.
  const fluxes = frames.every((f) => f.mfPerFlux)
    ? perFrame.map((v, k) => (v == null ? null : v / frames[k].mfPerFlux)).filter((v) => v != null).sort((a, b) => a - b)
    : null;
  const medFlux = fluxes ? fluxes[fluxes.length >> 1] : null;
  const approxRmag = fluxes ? (medFlux > 0 ? frames[0].header.MAGZERO - 2.5 * Math.log10(medFlux) : null)
    : depth5 == null ? null : depth5 - 2.5 * Math.log10(Math.max(0.2, medSingle) / 5.0);
  // Record anchor position at last frame (for shared-anchor deduplication across different trial distances!)
  const lastShift = shifts[shifts.length - 1];
  return {
    pass: true,
    x: bx,
    y: by,
    endX: Number((bx + lastShift.dx).toFixed(1)),
    endY: Number((by + lastShift.dy).toFixed(1)),
    snr: Number(snr.toFixed(2)),
    looSnr: Number(looSnr.toFixed(2)),
    rmsOffsetPx: Number(rmsOffsetPx.toFixed(2)),
    axisRatio: Number(axisRatio.toFixed(2)),
    maxSymRidge: Number(maxSymRidge.toFixed(2)),
    posFrac: Number(posFrac.toFixed(2)),
    perFrame,
    approxRmag: approxRmag == null ? null : Number(approxRmag.toFixed(2)),
    maxShiftArcsec: Number((maxShiftPx * 0.25).toFixed(2)),
  };
}

// Fast 480x480 coarse shift-and-stack for one shift vector -> collects ALL distinct peaks above coarseLooThresh!
function scanShiftsCoarse(frames, shifts, coarseLooThresh = 6.2) {
  const hx = frames[0].hx, hy = frames[0].hy;
  const hShifts = shifts.map((s) => ({ dx: Math.round(s.dx / 2), dy: Math.round(s.dy / 2) }));
  const minReq = frames.length <= 3 ? frames.length : Math.max(3, Math.ceil(frames.length * 0.6));
  const peaks = [];

  for (let y = 6; y < hy - 6; y++) {
    for (let x = 6; x < hx - 6; x++) {
      let sum = 0, cnt = 0, maxV = -Infinity;
      for (let k = 0; k < frames.length; k++) {
        const ix = x + hShifts[k].dx;
        const iy = y + hShifts[k].dy;
        if (ix < 0 || ix >= hx || iy < 0 || iy >= hy) continue;
        const v = frames[k].mfHalf[iy * hx + ix];
        if (Number.isFinite(v)) { sum += v; cnt++; if (v > maxV) maxV = v; }
      }
      if (cnt >= minReq) {
        const loo = (sum - maxV) / Math.sqrt(cnt - 1);
        if (loo >= coarseLooThresh) {
          peaks.push({ x: x * 2, y: y * 2, loo });
        }
      }
    }
  }
  if (peaks.length === 0) return [];
  // Keep top local maxima separated by >= 12 px. The cap was 6: on real CFHT tiles single-night static residuals
  // (LOO 15-60) filled all 6 slots and crowded out a real LOO~9 mover. They die in vetFullRes, so keep more.
  // ponytail: plain cap raise; a leave-one-night-out coarse statistic would be the principled fix.
  peaks.sort((a, b) => b.loo - a.loo);
  const kept = [];
  for (const p of peaks) {
    if (!kept.some((k) => Math.hypot(k.x - p.x, k.y - p.y) < 12)) {
      kept.push(p);
      if (kept.length >= COARSE_MAX_PEAKS) break;
    }
  }
  return kept;
}

// ======================== STATIC-SOURCE VETO ========================
// Veto radius (arcsec) around a static source of magnitude `mag`: rFaint for mag >= magFaint, rBright for mag <= magBright,
// linear in between; unknown mag -> rFaint.
export function staticVetoRadius(mag, o = STATIC_VETO) {
  if (!Number.isFinite(mag)) return o.rFaint;
  const t = Math.max(0, Math.min(1, (o.magFaint - mag) / (o.magFaint - o.magBright)));
  return o.rFaint + t * (o.rBright - o.rFaint);
}

// track: [{mjd, ra, dec}] per frame (sky position of the candidate in each frame); sources: [{ra, dec, mag, src}].
// Returns per-frame contamination: array (index = frame) of null or { sepArcsec, radiusArcsec, source } for the most
// serious (smallest sep/R) static source closer than R(mag). Night = observing night (UTC-17:17 convention as vetFullRes).
export function staticContamination(track, sources, o = STATIC_VETO) {
  const rMax = Math.max(o.rFaint, o.rBright) / 3600; // deg, cheap prefilter
  return track.map((t) => {
    let hit = null;
    const cosD = Math.cos(t.dec * DEG);
    for (const s of sources) {
      if (Math.abs(s.dec - t.dec) > rMax) continue;
      let dRa = Math.abs(s.ra - t.ra); if (dRa > 180) dRa = 360 - dRa;
      if (dRa * cosD > rMax) continue;
      const sep = Math.hypot(dRa * cosD, s.dec - t.dec) * 3600;
      const R = staticVetoRadius(s.mag, o);
      if (sep < R && (!hit || sep / R < hit.sepArcsec / hit.radiusArcsec)) {
        hit = { sepArcsec: Number(sep.toFixed(2)), radiusArcsec: Number(R.toFixed(2)), source: { ra: s.ra, dec: s.dec, mag: Number.isFinite(s.mag) ? Number(s.mag.toFixed(2)) : null, src: s.src || null } };
      }
    }
    return hit;
  });
}

// Veto decision. Nights with any contaminated frame are dropped; the candidate survives only if >= 2 clean nights remain
// AND the leave-one-out SNR of the clean frames (trackSnr, same statistic/threshold as vetFullRes: minLoo) >= minLoo.
// Returns null (nothing near the track) or { contaminatedNights, cleanNights, cleanSnr, cleanLooSnr, worst, vetoed, vetoReason }.
export function staticVetoCheck(cand, sources, minLoo, o = STATIC_VETO) {
  const track = cand.trackSky.map(([ra, dec, mjd]) => ({ ra, dec, mjd }));
  const con = staticContamination(track, sources, o);
  if (!con.some(Boolean)) return null;
  const nightOf = (k) => Math.floor(track[k].mjd - 0.72);
  const allNights = [...new Set(track.map((_, k) => nightOf(k)))];
  const bad = new Set(con.map((c, k) => (c ? nightOf(k) : null)).filter((n) => n != null));
  const clean = allNights.filter((n) => !bad.has(n));
  const vals = track.map((_, k) => k).filter((k) => !bad.has(nightOf(k)) && cand.perFrame?.[k] != null).map((k) => cand.perFrame[k]);
  const { snr, looSnr } = trackSnr(vals);
  const worstK = con.reduce((b, c, k) => (c && (b < 0 || c.sepArcsec / c.radiusArcsec < con[b].sepArcsec / con[b].radiusArcsec) ? k : b), -1);
  const okSnr = Number.isFinite(looSnr) && looSnr >= minLoo;
  const vetoed = clean.length < 2 || !okSnr;
  return {
    contaminatedNights: [...bad], cleanNights: clean,
    cleanSnr: Number.isFinite(snr) ? Number(snr.toFixed(2)) : null, cleanLooSnr: Number.isFinite(looSnr) ? Number(looSnr.toFixed(2)) : null,
    minLoo, night: nightOf(worstK), frame: worstK, ...con[worstK], vetoed,
    vetoReason: clean.length < 2 ? "fewer_than_2_clean_nights" : !okSnr ? "clean_snr_below_threshold" : null,
  };
}

// Splits candidates into kept / vetoed (vetoed keep all fields + `staticVeto` with the reason; nothing is deleted).
// Kept candidates that touched a source carry `staticContaminated` (diagnostics). No track / no PS1 -> staticVetoUnchecked=true.
export function applyStaticVeto(cands, sources, ps1Ok, minLoo, o = STATIC_VETO) {
  const kept = [], vetoed = [];
  for (const c of cands) {
    if (!sources || !c.trackSky) { kept.push({ ...c, staticVetoUnchecked: true }); continue; }
    const r = staticVetoCheck(c, sources, minLoo, o);
    const flag = ps1Ok ? {} : { staticVetoUnchecked: true };
    if (!r) kept.push({ ...c, ...flag });
    else if (r.vetoed) vetoed.push({ ...c, staticVeto: { reason: r.vetoReason === "fewer_than_2_clean_nights" ? "static_source_on_track" : "static_source_on_track_clean_snr_low", ...r } });
    else kept.push({ ...c, ...flag, staticContaminated: r });
  }
  return { kept, vetoed };
}

function dedupeCandidates(list, radiusPx = 16) {
  list.sort((a, b) => b.looSnr - a.looSnr);
  const out = [];
  for (const c of list) {
    // Deduplicate if EITHER the start position (x,y) OR the end-epoch anchor (endX,endY) matches an already kept candidate!
    const dup = out.some(
      (o) =>
        Math.hypot(o.x - c.x, o.y - c.y) < radiusPx ||
        (o.endX != null && c.endX != null && Math.hypot(o.endX - c.endX, o.endY - c.endY) < radiusPx)
    );
    if (!dup) out.push(c);
  }
  return out;
}

// Cross-match a candidate (ra, dec, mjdRef) against IMCCE SkyBoT known Solar System bodies!
export function crossMatchSkyBoT(cand, skybotList) {
  let best = null;
  let bestSep = Infinity;
  const cosDec = Math.cos(cand.dec * DEG);
  let haveQuery = false;
  for (const night of skybotList || []) {
    if (Math.abs(night.mjd - cand.mjdRef) > 0.5) continue;
    if (night.skybotFailed) continue;
    haveQuery = true;
    const dtHr = (cand.mjdRef - night.mjd) * 24;
    for (const obj of night.objects || []) {
      const predRa = obj.raDeg + (obj.dRaArcsecHr * dtHr) / (3600 * cosDec);
      const predDec = obj.decDeg + (obj.dDecArcsecHr * dtHr) / 3600;
      const sepArcsec = Math.hypot((cand.ra - predRa) * cosDec * 3600, (cand.dec - predDec) * 3600);
      if (sepArcsec < bestSep) {
        bestSep = sepArcsec;
        best = { ...obj, sepArcsec: Number(sepArcsec.toFixed(2)) };
      }
    }
  }
  if (best && bestSep <= 20.0) {
    return { status: "KNOWN_MPC", match: best };
  }
  // No successful SkyBoT result for this night (query failed or night missing) -> cannot claim "unknown".
  if (!haveQuery) return { status: "UNVERIFIED_QUERY_FAILED", match: null };
  return { status: "UNKNOWN_CANDIDATE", match: null };
}

// Velocity half-steps so the worst-case (diagonal half-cell) pointing error over dtYr is <= maxErrPx. No cap.
export function calcNHalf(D, dtYr, maxErrPx = 2.0, pxArcsec = 0.25) {
  const vMax = 1.3 * ((2 * Math.PI) / Math.sqrt(D));
  const dvMax = (Math.SQRT2 * maxErrPx * pxArcsec * D) / (RAD_TO_ARCSEC * Math.max(1e-5, dtYr));
  return Math.max(2, Math.ceil(vMax / dvMax));
}

// Number of (vE, vN) lattice trials runGridScan performs for a given nHalf (same circular cut).
export function trialsForNHalf(nHalf) {
  const r2 = (1.08 * nHalf) ** 2;
  let n = 0;
  for (let ie = -nHalf; ie <= nHalf; ie++) for (let ino = -nHalf; ino <= nHalf; ino++) if (ie * ie + ino * ino <= r2) n++;
  return n;
}

// Tangent-plane projection of Earth's heliocentric motion over the arc: linear rate L (AU/yr, East/North) and the
// worst residual (AU) after removing constant + linear-in-time parts.
function earthArcFit(mjds, raDeg, decDeg) {
  const { eEast, eNorth } = skyBasis(raDeg, decDeg);
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const pts = mjds.map((m) => { const E = earthHeliocentricEQ(m); return { t: m - mjds[0], e: dot(E, eEast), n: dot(E, eNorth) }; });
  const N = pts.length, mt = pts.reduce((a, p) => a + p.t, 0) / N;
  const stt = pts.reduce((a, p) => a + (p.t - mt) ** 2, 0);
  const fit = (k) => {
    const m = pts.reduce((a, p) => a + p[k], 0) / N;
    const b = stt > 0 ? pts.reduce((a, p) => a + (p.t - mt) * (p[k] - m), 0) / stt : 0;
    return { b: b * DAYS_PER_YR, res: pts.map((p) => p[k] - (m + b * (p.t - mt))) };
  };
  const fe = fit("e"), fn = fit("n");
  return { L: [fe.b, fn.b], resAU: Math.max(...fe.res.map((v, i) => Math.hypot(v, fn.res[i]))) };
}

// Short-arc (D, v) degeneracy: the sky track of (D, v) is matched at distance Dg by v_g = L + (v - L) * Dg / D
// (L = Earth's linear tangent-plane rate). Inverting gives the velocity implied at any D for a detection (Dg, v_g).
export function impliedVelocity(L, Dg, vg, D) {
  return [L[0] + (vg[0] - L[0]) * (D / Dg), L[1] + (vg[1] - L[1]) * (D / Dg)];
}

// Distance estimate for a detection found at grid distance Dg with velocity vg: the D in [dMin, dMax] where the
// implied heliocentric tangential speed is smallest (the classic "v=0" short-arc distance), plus the D range on which
// the implied speed stays below the bound-orbit cap 1.3 * 2pi / sqrt(D). ponytail: linear-in-time degeneracy only.
export function distanceFromRate(L, Dg, vg, dMin, dMax) {
  let best = null, lo = null, hi = null;
  for (let inv = 1 / dMin; inv >= 1 / dMax - 1e-12; inv -= (1 / dMin - 1 / dMax) / 400) {
    const D = 1 / inv, v = impliedVelocity(L, Dg, vg, D), sp = Math.hypot(v[0], v[1]);
    if (!best || sp < best.sp) best = { D, v, sp };
    if (sp <= 1.3 * ((2 * Math.PI) / Math.sqrt(D))) { lo = lo == null ? D : Math.min(lo, D); hi = hi == null ? D : Math.max(hi, D); }
  }
  return { D: best.D, v: best.v, range: lo == null ? null : [lo, hi] };
}

// Distance grid uniform in 1/D, computed from the actual epochs: the parallax-trajectory difference between adjacent
// distances is <= maxErrPx after removing its constant+linear-in-time part. The linear part is NOT free: it is
// absorbed only because planScanC widens each distance's velocity set along L (see scanCVelocities).
// ponytail: small-angle tangent-plane model; radial (scale) term and gravity difference between neighbours ignored.
export function distanceGridForArc(mjds, raDeg, decDeg, dMin, dMax, maxErrPx = 2.0, pxArcsec = 0.25, maxRatio = 1.6) {
  const { resAU } = earthArcFit(mjds, raDeg, decDeg);
  const dInvRes = (maxErrPx * pxArcsec) / RAD_TO_ARCSEC / Math.max(resAU, 1e-12);
  const grid = [];
  // maxRatio caps each 1/D cell so the velocity set widening below stays small (short arcs have resAU ~ 0).
  for (let inv = 1 / dMin; inv > 1 / dMax; inv -= Math.min(dInvRes, inv * (1 - 1 / maxRatio))) grid.push(1 / inv);
  grid.push(dMax);
  return grid;
}

// Velocity trials at grid distance grid[i] covering every (D, |v| <= vMax(D)) in its 1/D cell (midpoints to the
// neighbours): lattice step dv, kept if within R of the segment L * s, s = 1 - Dg/D over the cell ("stadium").
export function scanCVelocities(grid, i, L, dtYr) {
  const Dg = grid[i];
  const nHalf = calcNHalf(Dg, dtYr);
  const dv = (1.3 * ((2 * Math.PI) / Math.sqrt(Dg))) / nHalf;
  const dNear = i > 0 ? 2 / (1 / grid[i - 1] + 1 / Dg) : Dg;
  const dFar = i + 1 < grid.length ? 2 / (1 / grid[i + 1] + 1 / Dg) : Dg;
  const s0 = 1 - Dg / dNear, s1 = 1 - Dg / dFar;
  const R = 1.3 * ((2 * Math.PI) / Math.sqrt(dNear)) * (Dg / dNear) + dv;
  const L2 = L[0] * L[0] + L[1] * L[1];
  const vels = [];
  const ext = Math.hypot(L[0], L[1]) * Math.max(Math.abs(s0), Math.abs(s1)) + R;
  const n = Math.ceil(ext / dv);
  for (let ie = -n; ie <= n; ie++) {
    for (let ino = -n; ino <= n; ino++) {
      const vE = ie * dv, vN = ino * dv;
      const s = L2 > 0 ? Math.max(s0, Math.min(s1, (vE * L[0] + vN * L[1]) / L2)) : 0;
      if (Math.hypot(vE - s * L[0], vN - s * L[1]) <= R) vels.push([vE, vN]);
    }
  }
  return { D: Dg, nHalf, dv, vels };
}

// Scan C plan within a trial budget: keep distances from dMax inward (far = cheap) until the budget is hit.
export function planScanC(mjds, raDeg, decDeg, budget, dMin = 130, dMax = 900) {
  const grid = distanceGridForArc(mjds, raDeg, decDeg, dMin, dMax);
  const dtYr = (Math.max(...mjds) - Math.min(...mjds)) / DAYS_PER_YR;
  const { L } = earthArcFit(mjds, raDeg, decDeg);
  const plan = [];
  let trials = 0;
  for (let i = grid.length - 1; i >= 0; i--) {
    const cell = scanCVelocities(grid, i, L, dtYr);
    if (trials + cell.vels.length > budget) break;
    plan.unshift(cell);
    trials += cell.vels.length;
  }
  const complete = plan.length === grid.length;
  // Cell edge actually covered (midpoint to the first dropped distance), not the grid point itself.
  const iCov = grid.length - plan.length;
  const dCov = plan.length ? (iCov > 0 ? 2 / (1 / grid[iCov - 1] + 1 / grid[iCov]) : grid[0]) : null;
  const coverage = {
    dMin: dCov != null ? Number(dCov.toFixed(2)) : null,
    dMax: plan.length ? dMax : null,
    vMax: dCov != null ? Number((1.3 * ((2 * Math.PI) / Math.sqrt(dCov))).toFixed(4)) : null, // AU/yr at dMin
    complete,
    requested: { dMin, dMax },
    gridPointsNeeded: grid.length,
    gridPointsScanned: plan.length,
    trials,
    budget,
    reason: complete ? null
      : plan.length ? `trial budget ${budget} exhausted; D < ${Number(dCov.toFixed(2))} AU NOT searched`
        : `trial budget ${budget} too small for even D=${dMax} AU (needs ${scanCVelocities(grid, grid.length - 1, L, dtYr).vels.length})`,
  };
  return { plan, coverage, L };
}

// Deterministic epoch shuffle for --null-test (mulberry32 + Fisher-Yates); never returns the identity permutation.
function shuffleEpochs(frames, seed) {
  let a = seed >>> 0;
  const rnd = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = Math.imul(a ^ (a >>> 15), a | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const mjds = frames.map((f) => f.mjd);
  for (let i = mjds.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [mjds[i], mjds[j]] = [mjds[j], mjds[i]]; }
  if (mjds.every((m, i) => m === frames[i].mjd)) mjds.push(mjds.shift());
  return frames.map((f, i) => ({ ...f, mjd: mjds[i] }));
}

// Self-test naming contract: insert "_selftest" before a trailing "_catalog" + extension, else before the extension,
// else append. "wild_scan_results.json" -> "wild_scan_results_selftest.json"; "X_catalog.json" -> "X_selftest_catalog.json".
export function selftestName(name) {
  return name.replace(/(_catalog)?(\.[^./]+)?$/, "_selftest$1$2");
}

const skybotTag = (c) => (c.skybot.status === "UNVERIFIED_QUERY_FAILED" ? "UNVERIFIED (SkyBoT query failed)" : "*** POTENTIALLY UNKNOWN ***")
  + (c.synthetic ? " [SYNTHETIC self-test injection]" : "");

function main() {
  fs.mkdirSync(OUT_DIR, { recursive: true });
  const tStart = Date.now();
  const manifest = JSON.parse(fs.readFileSync(path.join(DATA_DIR, "wild_manifest.json"), "utf8"));
  const gaiaFile = path.join(DATA_DIR, "gaia_dr4_wild.json");
  const gaiaStars = fs.existsSync(gaiaFile) ? JSON.parse(fs.readFileSync(gaiaFile, "utf8")).stars : [];
  // Static sources for the veto: hunter's static_sources.json (Gaia + PS1 DR2 stack) or, failing that, Gaia only (-> unchecked).
  const staticFile = path.join(DATA_DIR, "static_sources.json");
  const staticDoc = fs.existsSync(staticFile) ? JSON.parse(fs.readFileSync(staticFile, "utf8")) : null;
  const staticSources = NO_STATIC_VETO ? null : (staticDoc?.sources
    || gaiaStars.filter((s) => Number.isFinite(s.ra) && Number.isFinite(s.dec)).map((s) => ({ ra: s.ra, dec: s.dec, mag: s.phot_g_mean_mag, src: "gaia" })));
  const staticPs1Ok = !!staticDoc?.ps1?.ok;
  const staticVeto = (cands, label, minLoo) => {
    const r = applyStaticVeto(cands, staticSources, staticPs1Ok, minLoo);
    for (const c of r.vetoed) console.log(`   [${label}] STATIC-VETO: D~${c.distAU} AU RA=${c.ra}, Dec=${c.dec} within ${c.staticVeto.sepArcsec}" of ${c.staticVeto.source.src} r=${c.staticVeto.source.mag} (R=${c.staticVeto.radiusArcsec}") on night ${c.staticVeto.night} -> rejected (kept in vetoed list)`);
    if (r.kept.some((c) => c.staticVetoUnchecked)) console.log(`   [${label}] static veto UNCHECKED (${NO_STATIC_VETO ? "disabled by --no-static-veto" : staticPs1Ok ? "no track" : "PS1 catalogue unavailable; Gaia only"}) -> candidates flagged staticVetoUnchecked`);
    return r;
  };

  console.log(`=== WILD BLIND SKY SCAN: RA=${manifest.target.ra}, Dec=${manifest.target.dec} (4' x 4' = 960x960 px) ===`);
  console.log("1) Loading, calibrating, Gaia-masking, and PSF-filtering real PS1 r/i warps...");
  const stacksByFilter = {};
  for (const [flt, fname] of Object.entries(manifest.stacks)) {
    stacksByFilter[flt] = readFITS(path.join(DATA_DIR, fname));
  }

  const frames = [];
  const depth5Sigma = manifest.depth5Sigma ?? null;
  for (const rec of manifest.warps || []) {
    const wf = readFITS(path.join(DATA_DIR, rec.file));
    const st = rec.stack ? readFITS(path.join(DATA_DIR, rec.stack)) : stacksByFilter[rec.filter]; // per-warp template (leave-own-night-out) if given
    if (!st) {
      console.log(`   Skipping warp ${rec.index} (${rec.file}) — no ${rec.filter}-band stack in manifest`);
      continue;
    }
    const cf = buildCleanFrame(wf, st, gaiaStars);
    if (cf.skipped) {
      console.log(`   Skipping warp ${rec.index} (${rec.file}) — ${cf.skipReason}`);
      continue;
    }
    frames.push({ ...cf, depth5Sigma, rec, wf, st });
    const padNote = cf.seeingPadPx > 0 ? ` | FWHM=${cf.header.FWHM.toFixed(2)}px (+${cf.seeingPadPx.toFixed(2)}px Gaia pad)` : "";
    console.log(`   Warp ${rec.index} (${rec.filter}) | MJD ${cf.mjd.toFixed(4)} | valid=${(cf.validFrac * 100).toFixed(1)}% | noise=${cf.sigma.toFixed(1)} ADU | Gaia masked=${cf.maskedStars}${padNote} | CR hits=${cf.crCount}`);
  }

  // Dynamically group frames by observing night:
  const byNight = new Map();
  for (const f of frames) {
    const n = Math.floor(f.mjd - 0.72);
    if (!byNight.has(n)) byNight.set(n, []);
    byNight.get(n).push(f);
  }
  const nightsSorted = [...byNight.keys()].sort((a, b) => a - b);
  // Best single night (>= 3 frames) for Scan A fast movers:
  let bestSingleNight = [];
  for (const n of nightsSorted) {
    if (byNight.get(n).length > bestSingleNight.length) bestSingleNight = byNight.get(n);
  }
  // Best 2-day pair of nights for Scan B KBOs (20-120 AU):
  let bestPairNights = [];
  for (let i = 0; i < nightsSorted.length; i++) {
    const win = frames.filter((f) => f.mjd >= byNight.get(nightsSorted[i])[0].mjd - 0.1 && f.mjd <= byNight.get(nightsSorted[i])[0].mjd + 2.5);
    if (win.length > bestPairNights.length) bestPairNights = win;
  }
  console.log(`\nFrame subsets ready: Single-night fast=${bestSingleNight.length} | 2-day KBO=${bestPairNights.length} | Full 11-day TNO/P9=${frames.length}`);

  // Injected synthetic tracks (self-test only); every detection gets synthetic=true if it lies on one of them.
  const injections = [];
  const markSynthetic = (cands) => {
    for (const c of cands) {
      c.synthetic = injections.some((inj) => {
        const p = predictSkyPosition(inj.ra0, inj.dec0, inj.mjd0, inj.D, inj.vE, inj.vN, c.mjdRef);
        return Math.hypot((c.ra - p.ra) * Math.cos(c.dec * DEG), c.dec - p.dec) * 3600 < 5.0;
      });
    }
  };

  // Optional --self-test mode: inject a synthetic KBO and Planet Nine of TRUE magnitude (MAGZERO units of the warps)
  // as Gaussian PSFs (per-frame FWHM) into the real warp pixels, then re-run the full difference/clean/filter chain.
  // The static template was built before injection, so injected flux never self-subtracts (as for a real mover far
  // from its template positions). No MAGZERO/FWHM -> fallback: matched-filter injection scaled from the 5-sigma depth.
  if (SELF_TEST && frames.length >= 5) {
    const magKbo = CLI["inject-kbo-mag"] !== undefined ? Number(CLI["inject-kbo-mag"]) : 21.3;
    const magP9 = CLI["inject-p9-mag"] !== undefined ? Number(CLI["inject-p9-mag"]) : 21.4;
    console.log(`\n[SELF-TEST] Injecting synthetic 48 AU KBO (r=${magKbo}) and 480 AU Planet Nine (r=${magP9}) into real 4'x4' pixels...`);
    const findCleanStart = (subset, D, vE, vN, preferX, preferY) => {
      const ref = subset[0];
      let best = null, bestDist = Infinity;
      for (let y0 = 120; y0 <= ref.ny - 120; y0 += 20) {
        for (let x0 = 120; x0 <= ref.nx - 120; x0 += 20) {
          const sky0 = wcsPixelToSky(ref.header, x0, y0);
          let allOk = true;
          const trk = [];
          for (const f of subset) {
            const sky = predictSkyPosition(sky0.ra, sky0.dec, ref.mjd, D, vE, vN, f.mjd);
            trk.push({ ra: sky.ra, dec: sky.dec, mjd: f.mjd });
            const px = wcsSkyToPixel(f.header, sky.ra, sky.dec);
            const ix = Math.round(px.x), iy = Math.round(px.y);
            if (ix < 25 || ix >= f.nx - 25 || iy < 25 || iy >= f.ny - 25) { allOk = false; break; }
            if (!Number.isFinite(f.mf[iy * f.nx + ix])) { allOk = false; break; }
          }
          // Honest self-test: do not inject on top of a static source (the veto would rightly reject it).
          if (allOk && staticSources && staticContamination(trk, staticSources).some(Boolean)) allOk = false;
          if (allOk) {
            const d = Math.hypot(x0 - preferX, y0 - preferY);
            if (d < bestDist) { bestDist = d; best = { x0, y0 }; }
          }
        }
      }
      return best;
    };
    const injectIntoSubset = (subset, label, scan, D, vE, vN, mag, preferX, preferY) => {
      const start = findCleanStart(subset, D, vE, vN, preferX, preferY);
      if (!start) { console.log(`   [SELF-TEST] Could not find fully unmasked path for ${label}`); return; }
      const { x0, y0 } = start;
      const ref = subset[0];
      const sky0 = wcsPixelToSky(ref.header, x0, y0);
      const pixelMode = subset.every((f) => f.mfPerFlux);
      if (!pixelMode && depth5Sigma == null) { console.log(`   [SELF-TEST] ${label}: no MAGZERO/FWHM and no depth -> cannot inject an honest magnitude; skipped`); return; }
      injections.push({ label, scan, mag, ra0: sky0.ra, dec0: sky0.dec, mjd0: ref.mjd, D, vE, vN, mode: pixelMode ? "pixel" : "mf-depth" });
      console.log(`   [SELF-TEST] Injected ${label} r=${mag} (${pixelMode ? "PSF into warp pixels" : "MF map, depth-scaled"}) at (x=${x0}, y=${y0}) | RA=${sky0.ra.toFixed(5)}, Dec=${sky0.dec.toFixed(5)} | D=${D} AU, v=(${vE}, ${vN}) AU/yr`);
      for (const f of subset) {
        const sky = predictSkyPosition(sky0.ra, sky0.dec, ref.mjd, D, vE, vN, f.mjd);
        const px = wcsSkyToPixel(f.header, sky.ra, sky.dec);
        // Pixel mode: flux F = 10^(-0.4 (m - MAGZERO)) spread over a unit-sum Gaussian PSF.
        // MF mode: matched-filter response sigma ~ sqrt(sp^2 + 1.9^2) ~ 2.68 px (PS1), peak = 5 * 10^(-0.4 (m - depth5)).
        const img = pixelMode ? f.wf.data : f.mf;
        const sg = pixelMode ? f.header.FWHM / 2.3548 : 2.68;
        const amp = pixelMode ? 10 ** (-0.4 * (mag - f.header.MAGZERO)) / (2 * Math.PI * sg * sg) : 5 * 10 ** (-0.4 * (mag - depth5Sigma));
        for (let dy = -9; dy <= 9; dy++) {
          const yy = Math.round(px.y) + dy;
          if (yy < 0 || yy >= f.ny) continue;
          for (let dx = -9; dx <= 9; dx++) {
            const xx = Math.round(px.x) + dx;
            if (xx < 0 || xx >= f.nx || !Number.isFinite(img[yy * f.nx + xx])) continue;
            img[yy * f.nx + xx] += amp * Math.exp(-0.5 * ((xx - px.x) ** 2 + (yy - px.y) ** 2) / (sg * sg));
          }
        }
        if (pixelMode) continue;
        // Refresh 2x downsampled coarse map around injected path
        for (let y = Math.max(0, Math.floor((px.y - 12) / 2)); y <= Math.min(f.hy - 1, Math.ceil((px.y + 12) / 2)); y++) {
          for (let x = Math.max(0, Math.floor((px.x - 12) / 2)); x <= Math.min(f.hx - 1, Math.ceil((px.x + 12) / 2)); x++) {
            let best = -Infinity, ok = false;
            for (const v of [f.mf[(2 * y) * f.nx + 2 * x], f.mf[(2 * y) * f.nx + 2 * x + 1], f.mf[(2 * y + 1) * f.nx + 2 * x], f.mf[(2 * y + 1) * f.nx + 2 * x + 1]]) {
              if (Number.isFinite(v)) { ok = true; if (v > best) best = v; }
            }
            f.mfHalf[y * f.hx + x] = ok ? best : NaN;
          }
        }
      }
    };
    if (bestPairNights.length >= 4) injectIntoSubset(bestPairNights, "48 AU KBO", "B", 48, 0.35, 0.08, magKbo, 260, 420);
    injectIntoSubset(frames, "480 AU Planet Nine", "C", 480, 0.09, 0.03, magP9, 260, 560);
    // Re-run differencing/cleaning/filtering on warps that received injected pixels (frame identity kept for subsets).
    if (injections.some((i) => i.mode === "pixel")) {
      for (const f of frames) Object.assign(f, buildCleanFrame(f.wf, f.st, gaiaStars));
    }
  }

  // =========================================================================
  // SCAN A: FAST MOVERS (Main Belt Asteroids / Trojans) — OPTIONAL (--include-asteroids)
  // =========================================================================
  const scanARaw = [];
  let countA = 0;
  let ghostsRejectedA = 0;
  const nightADither = bestSingleNight.length >= 3
    ? measureNanDither(bestSingleNight[0].rawNan, bestSingleNight[bestSingleNight.length - 1].rawNan, bestSingleNight[0].nx, bestSingleNight[0].ny)
    : null;

  if (INCLUDE_ASTEROIDS && bestSingleNight.length >= 3) {
    console.log(`\n2) SCAN A (--include-asteroids) — Fast Movers (>=10"/h) on MJD ${bestSingleNight[0]?.mjd.toFixed(2)} (${bestSingleNight.length} frames)...`);
    if (nightADither) {
      console.log(`   Measured single-night CCD NaN dither (first -> last frame): dx=${nightADither.dx} px, dy=${nightADither.dy} px (matches=${nightADither.matches})`);
    }
    const mjd0 = bestSingleNight[0].mjd;
    for (let vRa = -50; vRa <= 10; vRa += 2.0) {
      for (let vDec = -20; vDec <= 20; vDec += 2.0) {
        if (Math.hypot(vRa, vDec) < 10.0) continue;
        countA++;
        const shifts = bestSingleNight.map((f) => {
          const dtHr = (f.mjd - mjd0) * 24;
          return { dx: -(vRa * dtHr) / 0.25, dy: (vDec * dtHr) / 0.25 };
        });
        const coarsePeaks = scanShiftsCoarse(bestSingleNight, shifts, 6.2);
        for (const p of coarsePeaks) {
          const v = vetFullRes(bestSingleNight, shifts, p.x, p.y, 6.0);
          if (v.pass) {
            if (isOpticalGhost(shifts, nightADither)) { ghostsRejectedA++; continue; }
            const sky = wcsPixelToSky(bestSingleNight[0].header, v.x, v.y);
            const cand = {
              scan: "SCAN_A_FAST",
              classGuess: Math.hypot(vRa, vDec) > 22 ? "MAIN BELT ASTEROID" : "TROJAN / OUTER ASTEROID",
              ra: Number(sky.ra.toFixed(6)),
              dec: Number(sky.dec.toFixed(6)),
              mjdRef: Number(mjd0.toFixed(6)),
              vRaArcsecHr: vRa,
              vDecArcsecHr: vDec,
              ...v,
            };
            scanARaw.push({ ...cand, skybot: crossMatchSkyBoT(cand, manifest.skybot) });
          }
        }
      }
    }
  } else {
    console.log("\n2) SCAN A (Fast Asteroids) — skipped (Outer Solar System D >= 30 AU default mode; pass --include-asteroids to enable).");
  }
  const scanACands = dedupeCandidates(scanARaw, 16);
  markSynthetic(scanACands);
  if (INCLUDE_ASTEROIDS) {
    console.log(`   Scan A tested ${countA} velocity vectors -> ${scanACands.length} vetted moving detections (optical ghosts rejected: ${ghostsRejectedA})!`);
    scanACands.forEach((c, i) => {
      const tag = c.skybot.status === "KNOWN_MPC" ? `KNOWN: ${c.skybot.match.name} (${c.skybot.match.objClass}, V=${c.skybot.match.vMag}, sep=${c.skybot.match.sepArcsec}")` : skybotTag(c);
      console.log(`     [A-${i + 1}] ${tag} | RA=${c.ra}, Dec=${c.dec} | rate=(${c.vRaArcsecHr}, ${c.vDecArcsecHr})"/h | SNR=${c.snr}s (LOO=${c.looSnr}s) | r~${c.approxRmag} | rms=${c.rmsOffsetPx}px`);
    });
  }

  // Refine (vE, vN) around a coarse detection peak by +-0.5 dv before final vetting so centroid locks < 0.5 px!
  const refineAndVet3D = (subset, centerSky, mjd0, D, vE0, vN0, dv, px0, py0, minLoo, requireThreeNights = false) => {
    const ref = subset[0];
    let best = null;
    for (const de of [-0.5, 0, 0.5]) {
      for (const dn of [-0.5, 0, 0.5]) {
        const vE = vE0 + de * dv, vN = vN0 + dn * dv;
        const shifts = subset.map((f) => {
          const sky = predictSkyPosition(centerSky.ra, centerSky.dec, mjd0, D, vE, vN, f.mjd);
          const px = wcsSkyToPixel(f.header, sky.ra, sky.dec);
          return { dx: px.x - ref.nx / 2, dy: px.y - ref.ny / 2 };
        });
        const v = vetFullRes(subset, shifts, px0, py0, minLoo, requireThreeNights);
        if (v.pass && (!best || v.looSnr > best.v.looSnr)) {
          best = { v, vE, vN, shifts };
        }
      }
    }
    return best;
  };

  // One 3D shift-and-stack pass over a (D, nHalf) plan. Used by Scan B, Scan C and the --null-test re-runs.
  const runGridScan = (subset, plan, opts) => {
    const raw = [];
    let count = 0;
    const ref = subset[0];
    const mjd0 = ref.mjd;
    const centerSky = wcsPixelToSky(ref.header, ref.nx / 2, ref.ny / 2);
    const L = earthArcFit(subset.map((f) => f.mjd), centerSky.ra, centerSky.dec).L;
    for (const { D, nHalf, vels } of plan) {
      const vMax = 1.3 * ((2 * Math.PI) / Math.sqrt(D));
      const dv = vMax / nHalf;
      const r2 = (1.08 * nHalf) ** 2;
      const trialVels = [];
      if (vels) trialVels.push(...vels); // Scan C: stadium covering the whole 1/D cell (see scanCVelocities)
      else for (let ie = -nHalf; ie <= nHalf; ie++) for (let ino = -nHalf; ino <= nHalf; ino++) if (ie * ie + ino * ino <= r2) trialVels.push([ie * dv, ino * dv]);
      for (const [vE, vN] of trialVels) {
          count++;
          const shifts = subset.map((f) => {
            const sky = predictSkyPosition(centerSky.ra, centerSky.dec, mjd0, D, vE, vN, f.mjd);
            const px = wcsSkyToPixel(f.header, sky.ra, sky.dec);
            return { dx: px.x - ref.nx / 2, dy: px.y - ref.ny / 2 };
          });
          const coarsePeaks = scanShiftsCoarse(subset, shifts, opts.coarseThresh);
          for (const p of coarsePeaks) {
            const best = refineAndVet3D(subset, centerSky, mjd0, D, vE, vN, dv, p.x, p.y, opts.minLoo, opts.requireThreeNights);
            if (best) {
              const sky = wcsPixelToSky(ref.header, best.v.x, best.v.y);
              // Short arcs cannot tell D from v: report the minimum-speed distance and the bound-orbit D range.
              const est = distanceFromRate(L, D, [best.vE, best.vN], opts.dRange[0], opts.dRange[1]);
              const cand = {
                scan: opts.scan,
                trackSky: subset.map((f, k) => { const p = wcsPixelToSky(f.header, best.v.x + best.shifts[k].dx, best.v.y + best.shifts[k].dy); return [Number(p.ra.toFixed(6)), Number(p.dec.toFixed(6)), Number(f.mjd.toFixed(5))]; }),
                classGuess: opts.classGuess(est.D),
                distAU: Number(est.D.toFixed(1)),
                distRangeAU: est.range ? est.range.map((d) => Number(d.toFixed(1))) : null,
                gridDistAU: Number(D.toFixed(2)),
                vEastAuYr: Number(est.v[0].toFixed(3)),
                vNorthAuYr: Number(est.v[1].toFixed(3)),
                ra: Number(sky.ra.toFixed(6)),
                dec: Number(sky.dec.toFixed(6)),
                mjdRef: Number(mjd0.toFixed(6)),
                ...best.v,
              };
              raw.push({ ...cand, skybot: crossMatchSkyBoT(cand, manifest.skybot) });
            }
          }
      }
    }
    return { raw, count };
  };
  const optsB = { scan: "SCAN_B_KBO", classGuess: () => "KBO / KUIPER BELT (30-120 AU)", coarseThresh: 6.3, minLoo: 6.6, requireThreeNights: false, dRange: [30, 120] };
  const optsC = {
    scan: "SCAN_C_EXTREME_TNO_P9",
    classGuess: (D) => (D < 250 ? "EXTREME TNO / DWARF PLANET (130-250 AU)" : "PLANET NINE CANDIDATE (>=250 AU)"),
    coarseThresh: COARSE_THRESH_C, minLoo: MIN_LOO_C, requireThreeNights: true, dRange: [130, 900],
  };
  // Scan B uses the same 2px-complete 1/D grid + stadium velocity sets as Scan C (planScanC), over 30-120 AU.
  const planB = (subset) => {
    const c = wcsPixelToSky(subset[0].header, subset[0].nx / 2, subset[0].ny / 2);
    return planScanC(subset.map((f) => f.mjd), c.ra, c.dec, MAX_TRIALS_B, 30, 120);
  };

  // =========================================================================
  // SCAN B: KUIPER BELT OBJECTS (30-120 AU) — REQUIRES >= 2 DISTINCT NIGHTS!
  // =========================================================================
  const pairNightCount = new Set(bestPairNights.map((f) => Math.floor(f.mjd - 0.72))).size;
  console.log(`\n3) SCAN B — Kuiper Belt Objects (30-120 AU) on ${bestPairNights.length} frames (${pairNightCount} distinct nights)...`);
  let scanBRaw = [];
  let countB = 0;
  let coverageB = { dMin: null, dMax: null, vMax: null, complete: false, reason: "skipped: needs >= 4 frames on >= 2 nights within 2.5 days" };
  const scanBRan = bestPairNights.length >= 4 && pairNightCount >= 2;
  if (scanBRan) {
    const pb = planB(bestPairNights);
    coverageB = pb.coverage;
    if (pb.plan.length === 0) console.log(`   Scan B ABORTED: ${coverageB.reason}`);
    else {
      console.log(`   Scan B grid: ${pb.plan.length}/${coverageB.gridPointsNeeded} distances, D=${coverageB.dMin}-${coverageB.dMax} AU, ${coverageB.trials} trials (budget ${MAX_TRIALS_B})${coverageB.complete ? "" : ` — *** INCOMPLETE: ${coverageB.reason} ***`}`);
      ({ raw: scanBRaw, count: countB } = runGridScan(bestPairNights, pb.plan, optsB));
    }
  } else {
    console.log("   Skipped Scan B: requires >= 2 distinct nights within 2.5 days.");
  }
  const scanBDedup = dedupeCandidates(scanBRaw, 16);
  markSynthetic(scanBDedup);
  const { kept: scanBCands, vetoed: scanBVetoed } = staticVeto(scanBDedup, "B", optsB.minLoo);
  console.log(`   Scan B tested ${countB} PSF-matched 3D orbits -> ${scanBCands.length} vetted moving detections!`);
  scanBCands.forEach((c, i) => {
    const tag = c.skybot.status === "KNOWN_MPC" ? `KNOWN: ${c.skybot.match.name}` : skybotTag(c);
    console.log(`     [B-${i + 1}] ${tag} | D~${c.distAU} AU | RA=${c.ra}, Dec=${c.dec} | SNR=${c.snr}s (LOO=${c.looSnr}s) | rms=${c.rmsOffsetPx}px | r~${c.approxRmag} | perFrame=${JSON.stringify(c.perFrame)}`);
  });

  // =========================================================================
  // SCAN C: EXTREME TNOs, DWARF PLANETS & PLANET NINE (130-900 AU) — REQUIRES >= 3 DISTINCT NIGHTS (v3)!
  // =========================================================================
  const allNightCount = new Set(frames.map((f) => Math.floor(f.mjd - 0.72))).size;
  console.log(`\n4) SCAN C — Extreme TNOs / Dwarf Planets / Planet Nine (130-900 AU) across ${allNightCount} nights (${frames.length} frames)...`);
  let scanCRaw = [];
  let countC = 0;
  let coverageC = { dMin: null, dMax: null, vMax: null, complete: false, reason: "skipped: needs >= 5 frames on >= 3 nights" };
  const scanCPlan = (subset) => {
    const c = wcsPixelToSky(subset[0].header, subset[0].nx / 2, subset[0].ny / 2);
    return planScanC(subset.map((f) => f.mjd), c.ra, c.dec, MAX_TRIALS_C);
  };
  if (frames.length >= 5 && allNightCount >= 3) {
    const pc = scanCPlan(frames);
    coverageC = pc.coverage;
    if (pc.plan.length === 0) {
      console.log(`   Scan C ABORTED: ${coverageC.reason}`);
    } else {
      console.log(`   Scan C grid: ${pc.plan.length}/${coverageC.gridPointsNeeded} distances (1/D-uniform, <=2 px between neighbours), D=${coverageC.dMin}-${coverageC.dMax} AU, ${coverageC.trials} trials (budget ${MAX_TRIALS_C})${coverageC.complete ? "" : ` — INCOMPLETE: ${coverageC.reason}`}`);
      ({ raw: scanCRaw, count: countC } = runGridScan(frames, pc.plan, optsC));
    }
  } else {
    console.log("   Skipped Scan C: requires >= 3 distinct observing nights to prevent under-constrained 2-night linkages.");
  }
  const scanCDedup = dedupeCandidates(scanCRaw, 16);
  markSynthetic(scanCDedup);
  const { kept: scanCCands, vetoed: scanCVetoed } = staticVeto(scanCDedup, "C", optsC.minLoo);
  console.log(`   Scan C tested ${countC} PSF-matched 3D orbits -> ${scanCCands.length} vetted moving detections!`);
  scanCCands.forEach((c, i) => {
    const tag = c.skybot.status === "KNOWN_MPC" ? `KNOWN: ${c.skybot.match.name}` : skybotTag(c);
    console.log(`     [C-${i + 1}] ${tag} | D~${c.distAU} AU | RA=${c.ra}, Dec=${c.dec} | SNR=${c.snr}s (LOO=${c.looSnr}s) | rms=${c.rmsOffsetPx}px | r~${c.approxRmag} | perFrame=${JSON.stringify(c.perFrame)}`);
  });

  // Self-test verdict: each injection must be recovered on its own track in its own scan.
  const selfTestRecovery = injections.map((inj) => {
    const cands = inj.scan === "B" ? scanBCands : scanCCands;
    const hit = cands.find((c) => {
      const p = predictSkyPosition(inj.ra0, inj.dec0, inj.mjd0, inj.D, inj.vE, inj.vN, c.mjdRef);
      return Math.hypot((c.ra - p.ra) * Math.cos(c.dec * DEG), c.dec - p.dec) * 3600 < 5.0;
    });
    return {
      label: inj.label, scan: inj.scan, mode: inj.mode, injectedD: inj.D, injectedMag: inj.mag, recovered: !!hit,
      recoveredD: hit?.distAU ?? null, recoveredDRange: hit?.distRangeAU ?? null, recoveredMag: hit?.approxRmag ?? null,
      snr: hit?.snr ?? null, looSnr: hit?.looSnr ?? null,
    };
  });
  for (const r of selfTestRecovery) {
    console.log(`   [SELF-TEST] ${r.recovered ? "RECOVERED" : "MISSED   "} ${r.label} (Scan ${r.scan}): injected D=${r.injectedD} AU r=${r.injectedMag}`
      + (r.recovered ? ` -> D~${r.recoveredD} AU [${r.recoveredDRange?.join("-") ?? "?"}] r~${r.recoveredMag} SNR=${r.snr} LOO=${r.looSnr}` : ""));
    // Anything brighter than the single-exposure 5-sigma depth must be found in a stack: hard failure.
    if (!r.recovered && depth5Sigma != null && r.injectedMag <= depth5Sigma) process.exitCode = 1;
  }

  // --null-test: identical Scans B/C with epoch timestamps shuffled among frames (seeded). Real movers lose coherence,
  // so every vetted peak here is a false alarm at the production thresholds.
  let nullTest = null;
  if (NULL_TEST) {
    console.log(`\n4b) NULL TEST — re-running Scans B/C with epochs shuffled among frames (seed=${NULL_SEED})...`);
    let nB = 0, nC = 0;
    if (scanBRan) {
      const sh = shuffleEpochs(bestPairNights, NULL_SEED);
      nB = dedupeCandidates(runGridScan(sh, planB(sh).plan, optsB).raw, 16).length;
    }
    if (countC > 0) {
      const sh = shuffleEpochs(frames, NULL_SEED + 1);
      nC = dedupeCandidates(runGridScan(sh, scanCPlan(sh).plan, optsC).raw, 16).length;
    }
    nullTest = { nPeaks: nB + nC, nPeaksB: nB, nPeaksC: nC, seed: NULL_SEED };
    console.log(`   Null test false alarms: B=${nB}, C=${nC} (total ${nB + nC}).`);
  }

  // Bonus Check: Also verify known SkyBoT object 2010 RZ131 on Night 1 (2011-11-25, 2 frames 21 min apart) as a live astrometric sanity check!
  console.log("\n5) Bonus Live Sanity Check: Probing SkyBoT known asteroids inside our 4'x4' box...");
  const skybotChecks = [];
  for (const night of manifest.skybot || []) {
    const nightFrames = frames.filter((f) => Math.floor(f.mjd - 0.72) === Math.floor(night.mjd - 0.72));
    for (const obj of night.objects || []) {
      const cosDec = Math.cos(obj.decDeg * DEG);
      const snrs = nightFrames.map((f) => {
        const dtHr = (f.mjd - night.mjd) * 24;
        const ra = obj.raDeg + (obj.dRaArcsecHr * dtHr) / (3600 * cosDec);
        const dec = obj.decDeg + (obj.dDecArcsecHr * dtHr) / 3600;
        const px = wcsSkyToPixel(f.header, ra, dec);
        if (px.x < 4 || px.x >= f.nx - 4 || px.y < 4 || px.y >= f.ny - 4) return null;
        // Local peak within +-3 px
        let best = -Infinity;
        for (let dy = -3; dy <= 3; dy++) for (let dx = -3; dx <= 3; dx++) {
          const val = sampleBilinear(f.mf, f.nx, f.ny, px.x + dx, px.y + dy);
          if (Number.isFinite(val) && val > best) best = val;
        }
        return Number.isFinite(best) ? Number(best.toFixed(2)) : null;
      });
      if (snrs.some((v) => v != null)) {
        skybotChecks.push({ name: obj.name, objClass: obj.objClass, vMag: obj.vMag, helioDistAU: obj.helioDistAU, snrs });
        console.log(`   SkyBoT in-frame body: ${obj.name.padEnd(12)} (${obj.objClass}, V=${obj.vMag}, ${obj.helioDistAU?.toFixed(2)} AU) -> PS1 single-frame SNRs = ${JSON.stringify(snrs)}`);
      }
    }
  }

  const elapsedSec = ((Date.now() - tStart) / 1000).toFixed(1);
  console.log(`\n=== WILD SCAN COMPLETE in ${elapsedSec}s! Total vetted blind detections: A=${scanACands.length}, B=${scanBCands.length}, C=${scanCCands.length} ===`);

  const summary = {
    generatedAt: new Date().toISOString(),
    field: manifest.target,
    elapsedSeconds: Number(elapsedSec),
    framesUsed: frames.length,
    gaiaStarsMasked: gaiaStars.length,
    ghostsRejectedA,
    nightADither,
    selfTest: SELF_TEST,
    injections: injections.map(({ label, scan, mode, mag, ra0, dec0, mjd0, D, vE, vN }) => ({ label, scan, mode, mag, ra0, dec0, mjd0, D, vE, vN })),
    selfTestRecovery,
    orbitsTested: { scanA: countA, scanB: countB, scanC: countC, total: countA + countB + countC },
    coverage: { scanB: coverageB, scanC: coverageC },
    nullTest,
    skybotTotalInCone: (manifest.skybot || []).reduce((a, n) => a + (n.count || 0), 0),
    skybotInFrameChecks: skybotChecks,
    detections: { scanA_fast: scanACands, scanB_kbo: scanBCands, scanC_extreme_p9: scanCCands },
    staticVeto: { enabled: !NO_STATIC_VETO, params: STATIC_VETO, sources: staticSources?.length ?? 0, ps1Ok: staticPs1Ok, ps1: staticDoc?.ps1 ?? null },
    vetoedDetections: { scanB_kbo: scanBVetoed, scanC_extreme_p9: scanCVetoed },
  };
  const defaultName = `wild_scan_RA${manifest.target.ra.toFixed(3)}_Dec${manifest.target.dec.toFixed(3)}.json`;
  // Self-test output never overwrites the production file: "_selftest" is inserted (see selftestName()).
  const outName = SELF_TEST ? selftestName(OUT_FILE || defaultName) : (OUT_FILE || defaultName);
  fs.writeFileSync(path.join(OUT_DIR, outName), JSON.stringify(summary, null, 2));
  console.log(`Saved: ${path.join(OUT_DIR, outName)}`);
}

// Run only when executed directly (importing for tests must not start a scan).
if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
